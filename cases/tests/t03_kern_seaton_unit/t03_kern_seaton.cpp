// T-03: Kern-Seaton removal term unit test.
//
// Exercises the exact update rule used by src/scaleFoam/fluid/scaleAccumulation.H
// against the closed-form solution of
//
//     dx/dt = phi_d - K_r * tau_w * x
//
// The rule is reproduced here verbatim rather than linked, because it lives in
// an OpenFOAM .H fragment that cannot be compiled standalone. Any change to the
// solver's integrator must be mirrored in updateThickness() below, and U-2
// is what catches a divergence: it checks the rule against the analytic
// solution, not against itself.
//
// Spec: the research repository

#include <cmath>
#include <cstdio>
#include <algorithm>
#include <string>
#include <vector>

// ---- the rule under test (mirror of scaleAccumulation.H) -------------------
static double updateThickness(double x0, double phi_d, double Kr,
                              double tauW, double dt)
{
    const double a = Kr * tauW;
    double xNew;
    if (a * dt < 1e-8) {
        xNew = x0 + phi_d * dt;                 // series limit
    } else {
        const double decay = std::exp(-a * dt);
        xNew = x0 * decay + (phi_d / a) * (1.0 - decay);
    }
    return std::max(xNew, 0.0);
}

// ---- the deposit balance bookkeeping (mirror of scaleAccumulation.H) ------
// Gross deposition this step is phi_d*dt; whatever did not survive to the
// clipped new thickness was detached.  Folding the clip into the removed term
// (rather than applying it to the thickness alone) is what keeps the invariant
// exact even when the update would otherwise go negative.
struct Balance { double thick = 0.0, deposited = 0.0, removed = 0.0; };

static void stepBalance(Balance& b, double phi_d, double Kr,
                        double tauW, double dt)
{
    const double x0 = b.thick;
    const double xClipped = updateThickness(x0, phi_d, Kr, tauW, dt);
    b.thick      = xClipped;
    b.deposited += phi_d * dt;
    b.removed   += (x0 + phi_d * dt) - xClipped;
}

static int g_pass = 0, g_fail = 0;

static void check(const std::string& id, const std::string& what, bool ok,
                  const std::string& detail = "")
{
    std::printf("[%s] %-4s %s", ok ? "PASS" : "FAIL", id.c_str(), what.c_str());
    if (!detail.empty()) std::printf("   %s", detail.c_str());
    std::printf("\n");
    ok ? ++g_pass : ++g_fail;
}

int main()
{
    std::printf("=== T-03: Kern-Seaton removal unit test ===\n\n");

    // Representative scale: phi_d ~ 14 um/day, tau_w ~ 0.07 Pa at Re = 6000.
    const double PHI_D = 14.0e-6 / 86400.0;     // m/s
    const double TAU   = 0.07;                  // Pa

    // Physically relevant K_r. From x_inf = phi_d/(K_r*tau_w), a 50 um
    // asymptote needs K_r = 4.63e-5 m.s/kg and gives a 3.6-day time constant;
    // the plausible band for a 10-500 um asymptote is 5e-6 to 2e-4.
    // Using an arbitrary large K_r here would make every test saturate inside
    // one step and hide exactly the behaviour they exist to check.
    const double KR = 4.63e-5;                  // m.s/kg

    // ---- U-1: analytic asymptote ------------------------------------------
    {
        const double Kr = KR;
        const double a  = Kr * TAU;
        const double xInf = PHI_D / a;
        const double dt = 0.05 / a;             // well-resolved
        double x = 0.0;
        const int n = static_cast<int>(20.0 / (a * dt));   // 20 time constants
        for (int k = 0; k < n; ++k) x = updateThickness(x, PHI_D, Kr, TAU, dt);
        const double relErr = std::fabs(x - xInf) / xInf;
        char buf[128];
        std::snprintf(buf, sizeof buf, "x=%.6e xInf=%.6e relErr=%.2e",
                      x, xInf, relErr);
        check("U-1", "asymptote -> phi_d/(Kr*tau_w) within 0.1%",
              relErr < 1e-3, buf);
    }

    // ---- U-2: one solver step vs independent RK4 sub-stepping -------------
    // Comparing updateThickness() against analytic() would be near-tautological
    // -- they share the formula. RK4 on the ODE itself is an independent route,
    // so this catches an algebra error in the closed form, which is the whole
    // point of the test.
    {
        auto rk4 = [](double x0, double phi_d, double a, double dt, int n) {
            const double h = dt / n;
            double x = x0;
            auto f = [&](double y) { return phi_d - a * y; };
            for (int k = 0; k < n; ++k) {
                const double k1 = f(x);
                const double k2 = f(x + 0.5 * h * k1);
                const double k3 = f(x + 0.5 * h * k2);
                const double k4 = f(x + h * k3);
                x += (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4);
            }
            return x;
        };
        double worst = 0.0, worstAdt = 0.0;
        // a*dt kept <= 10: beyond that RK4 needs impractically many substeps
        // to stay accurate, and U-6 covers the stiff limit separately.
        for (double adt = 1e-6; adt <= 10.0; adt *= 1.7) {
            const double dt = 1.0;
            const double a  = adt / dt;
            const double Kr = a / TAU;
            const double x0 = 3.0e-6;
            const double got  = updateThickness(x0, PHI_D, Kr, TAU, dt);
            const double ref  = rk4(x0, PHI_D, a, dt, 20000);
            const double rel  = std::fabs(got - ref) / std::max(ref, 1e-30);
            if (rel > worst) { worst = rel; worstAdt = adt; }
        }
        char buf[128];
        std::snprintf(buf, sizeof buf, "worst rel err=%.2e at a*dt=%.2e",
                      worst, worstAdt);
        check("U-2", "one step matches independent RK4 to 1e-10",
              worst < 1e-10, buf);
    }

    // ---- U-3: zero-removal regression -------------------------------------
    {
        const double dt = 10.0;
        double x = 0.0;
        for (int k = 0; k < 1000; ++k) x = updateThickness(x, PHI_D, 0.0, TAU, dt);
        const double expct = PHI_D * dt * 1000.0;
        const double rel = std::fabs(x - expct) / expct;
        // Tolerance admits floating-point accumulation over n additions,
        // which is O(n*eps) = 1000 * 2.2e-16 ~ 2e-13. A tighter bound would
        // fail on correct arithmetic.
        char buf[128];
        std::snprintf(buf, sizeof buf, "x=%.6e expected=%.6e rel=%.2e (bound 1e-12)",
                      x, expct, rel);
        check("U-3", "Kr = 0 reproduces x = phi_d * t",
              rel < 1e-12, buf);
    }

    // ---- U-4: clean wall cannot erode; no negative thickness --------------
    {
        bool ok = true;
        double x = updateThickness(0.0, 0.0, 1.0e6, TAU, 1.0e6);
        ok = ok && (x == 0.0);
        // a thick deposit with no deposition must decay towards zero, never past
        for (double dt : {1e-3, 1.0, 1e3, 1e6, 1e9}) {
            const double y = updateThickness(5.0e-6, 0.0, 1.0e4, TAU, dt);
            if (y < 0.0 || y > 5.0e-6) { ok = false; break; }
        }
        check("U-4", "clean wall stays clean; thickness never negative", ok);
    }

    // ---- U-5: tau_w scaling -----------------------------------------------
    {
        const double Kr = KR;
        const double tau1 = 0.07, tau2 = 0.07 * 3.4;   // Re 6000 -> 12000
        auto asymptote = [&](double tau) {
            const double a = Kr * tau;
            double x = 0.0; const double dt = 0.05 / a;
            for (int k = 0; k < static_cast<int>(20.0 / (a * dt)); ++k)
                x = updateThickness(x, PHI_D, Kr, tau, dt);
            return x;
        };
        const double r = asymptote(tau2) / asymptote(tau1);
        const double expct = tau1 / tau2;
        const double rel = std::fabs(r - expct) / expct;
        char buf[128];
        std::snprintf(buf, sizeof buf,
                      "ratio=%.6f expected=%.6f (1/3.4) rel=%.2e",
                      r, expct, rel);
        check("U-5", "asymptote ratio equals inverse tau_w ratio",
              rel < 1e-3, buf);
    }

    // ---- U-6: stability at an absurd step ---------------------------------
    {
        const double Kr = 1.0e6;
        const double dt = 1.0e4;                 // a*dt = 7e8
        const double x = updateThickness(2.0e-6, PHI_D, Kr, TAU, dt);
        const double xInf = PHI_D / (Kr * TAU);
        const bool ok = std::isfinite(x) && x >= 0.0
                        && std::fabs(x - xInf) / xInf < 1e-9;
        char buf[128];
        std::snprintf(buf, sizeof buf, "a*dt=%.1e x=%.6e xInf=%.6e",
                      Kr * TAU * dt, x, xInf);
        check("U-6", "a*dt = 7e8 gives bounded, non-negative, correct limit",
              ok, buf);
    }

    // ---- U-7: deposit mass balance closes ---------------------------------
    // The defect this catches: removal used to reduce the thickness with the
    // detached material tracked nowhere, so
    //     deposited - removed - on_wall
    // could not be evaluated at all.  Note this is the DEPOSIT balance, not
    // the species balance -- the removed CaCO3 leaves as detached solid and is
    // deliberately not returned to solution (the bulk is supersaturated), and
    // PhreeqcRM still holds it as kinetic calcite, so the chemical inventory
    // was never at risk.  See the scaleAccumulation.H header.
    {
        bool ok = true;
        double worst = 0.0;
        const char* worstCase = "";

        struct Case { const char* name; double Kr; double phi; double dt; int n; };
        const Case cases[] = {
            {"Kr=0 (regression)",        0.0,     PHI_D, 3600.0, 480},
            {"nominal Kr, 20 d",         KR,      PHI_D, 3600.0, 480},
            {"stiff a*dt >> 1",          1.0e2,   PHI_D, 1.0e4,  200},
            {"no deposition, decay",     KR,      0.0,   3600.0, 480},
            {"clipping regime",          1.0e6,   PHI_D, 1.0e4,  50},
        };

        for (const auto& c : cases) {
            Balance b;
            // a pre-existing layer, so the decay case has something to erode
            b.thick = 5.0e-6;
            b.deposited = 5.0e-6;      // seed both sides of the invariant
            for (int k = 0; k < c.n; ++k)
                stepBalance(b, c.phi, c.Kr, TAU, c.dt);

            const double resid = b.deposited - b.removed - b.thick;
            const double scale = std::max(b.deposited, 1e-30);
            const double rel = std::fabs(resid) / scale;
            if (rel > worst) { worst = rel; worstCase = c.name; }
            // n additions in double precision carry O(n*eps); n <= 480 here
            if (rel > 1e-12) ok = false;
            if (b.removed < 0.0 || b.thick < 0.0) ok = false;
        }

        char buf[192];
        std::snprintf(buf, sizeof buf,
                      "worst |deposited-removed-onwall|/deposited = %.2e (%s)",
                      worst, worstCase);
        check("U-7", "deposit balance closes across all regimes", ok, buf);
    }

    // ---- reference trajectory, for regression against future changes -----
    // One decade either side of the time constant, at the representative
    // scale. Regenerate only with a deliberate model change, and say so.
    {
        FILE* f = std::fopen("t03_reference.csv", "w");
        if (f) {
            const double Kr = KR, dt = 3600.0;   // 1 h steps
            std::fprintf(f, "# T-03 Kern-Seaton reference trajectory\n");
            std::fprintf(f, "# phi_d=%.9e m/s  tau_w=%.3f Pa  Kr=%.4e m.s/kg"
                            "  dt=%.1f s\n", PHI_D, TAU, Kr, dt);
            std::fprintf(f, "# x_inf = phi_d/(Kr*tau_w) = %.9e m\n",
                         PHI_D / (Kr * TAU));
            std::fprintf(f, "step,t_s,x_m\n");
            // 20 days at 1 h steps -- about 5.6 time constants, so the
            // approach to the asymptote is actually visible in the data.
            double x = 0.0;
            for (int k = 0; k <= 480; ++k) {
                if (k % 24 == 0)
                    std::fprintf(f, "%d,%.1f,%.12e\n", k, k * dt, x);
                x = updateThickness(x, PHI_D, Kr, TAU, dt);
            }
            std::fclose(f);
            std::printf("\nwrote t03_reference.csv\n");
        }
    }

    std::printf("\n=== %d passed, %d failed ===\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
