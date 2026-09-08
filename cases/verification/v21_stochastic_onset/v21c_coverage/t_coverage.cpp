// V-21c: the coverage arithmetic of the stochastic onset closure.
//
// This binary includes the SHIPPED header, src/scaleFoam/fluid/
// stochasticOnset.H, rather than a copy of it, so what is checked here is the
// code the solver runs.  It checks four things and writes a CSV that post.py
// re-checks against its own independent implementation:
//
//   1. the closed form of the step-averaged Avrami coverage for m = 2, against
//      composite Simpson quadrature of the definition;
//   2. the Gauss-Legendre path taken for any other m, against the same;
//   3. the deterministic limit: with a zero coverage time and a face that
//      nucleated before the step, the step average is EXACTLY one, which is
//      what lets the unpack take its untouched code path and keeps the
//      reduction to the deterministic gate bit for bit;
//   4. the threshold draw: unit mean, the right shape, and a value strictly
//      inside (0,1) from the uniform.
//
// Spec: the stochastic-onset specification sections 2.1 and 2.2

#include "fluid/stochasticOnset.H"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using Foam::scalar;

static std::string sci(double v)
{
    char b[32];
    std::snprintf(b, sizeof(b), "%.3e", v);
    return std::string(b);
}

static std::string fix(double v, int nd = 6)
{
    char b[32];
    std::snprintf(b, sizeof(b), "%.*f", nd, v);
    return std::string(b);
}

static int nPass = 0;
static int nFail = 0;

static void check(const std::string& name, bool ok, const std::string& detail)
{
    std::printf("[%s] %s\n       %s\n", ok ? "PASS" : "FAIL",
                name.c_str(), detail.c_str());
    ok ? nPass++ : nFail++;
}


// The definition, integrated by composite Simpson on a fine grid.  This is the
// reference the closed form is judged against; it uses nothing from the header.
static double quadCoverageIntegral(double s, double tauC, double m, int n)
{
    if (s <= 0.0) return 0.0;
    if (n % 2) n++;
    const double h = s/n;
    auto f = [&](double u)
    {
        return 1.0 - std::exp(-std::pow(u/tauC, m));
    };
    double sum = f(0.0) + f(s);
    for (int k = 1; k < n; k++)
    {
        sum += (k % 2 ? 4.0 : 2.0)*f(k*h);
    }
    return sum*h/3.0;
}


int main()
{
    std::printf("=== V-21c: coverage closed form and threshold draw ===\n\n");

    // --- 1 and 2: the integral against quadrature -------------------------
    const double tauC = 600.0;
    std::vector<double> ms = {2.0, 1.0, 3.0, 2.5};
    FILE* csv = std::fopen("t_coverage_reference.csv", "w");
    std::fprintf(csv, "m,tauC,t0,t1,tNuc,coverage_t1,stepAverage\n");

    for (const double m : ms)
    {
        double worst = 0.0;
        double worstAt = 0.0;
        for (int k = 1; k <= 400; k++)
        {
            const double s = 0.01*k*tauC;
            const double got = Foam::socCoverageIntegral(s, tauC, m);
            const double ref = quadCoverageIntegral(s, tauC, m, 200000);
            const double err = std::fabs(got - ref)/tauC;
            if (err > worst) { worst = err; worstAt = s; }
        }
        const bool exact = (std::fabs(m - 2.0) < 1e-12);
        check
        (
            std::string(exact ? "closed form" : "quadrature path")
          + " for m = " + fix(m, 1),
            worst < 1e-9,
            "worst |G(s) - Simpson(s)|/tau_c = " + sci(worst)
          + " at s/tau_c = " + fix(worstAt/tauC, 2)
          + ", over 400 values of s spanning 4 coverage times"
        );
    }

    // The step average itself, over a range of step lengths and offsets.
    {
        const double m = 2.0;
        double worst = 0.0;
        for (int i = 0; i < 60; i++)
        {
            const double tNuc = 100.0;
            const double t0 = tNuc - 50.0 + 20.0*i;
            const double dt = (i % 3 == 0) ? 1.0 : (i % 3 == 1 ? 60.0 : 900.0);
            const double t1 = t0 + dt;
            const double got =
                Foam::socStepAverageCoverage(t0, t1, tNuc, tauC, m);
            const double s1 = std::max(t0 - tNuc, 0.0);
            const double s2 = std::max(t1 - tNuc, 0.0);
            const double ref =
                (quadCoverageIntegral(s2, tauC, m, 200000)
               - quadCoverageIntegral(s1, tauC, m, 200000))/dt;
            worst = std::max(worst, std::fabs(got - ref));
            std::fprintf(csv, "%g,%g,%.10g,%.10g,%.10g,%.16g,%.16g\n",
                         m, tauC, t0, t1, tNuc,
                         Foam::socCoverage(t1, tNuc, tauC, m), got);
        }
        check
        (
            "step-averaged coverage against quadrature",
            worst < 1e-10,
            "worst |mean theta - Simpson| = " + sci(worst)
          + " over 60 steps of 1, 60 and 900 s straddling the nucleation time"
        );
    }
    std::fclose(csv);

    // --- 3: the deterministic limit ---------------------------------------
    {
        bool exactOne = true;
        bool exactFrac = true;
        for (int i = 1; i <= 200; i++)
        {
            const double t0 = 3.7*i;
            const double t1 = t0 + 2.0;
            exactOne = exactOne
                && (Foam::socStepAverageCoverage(t0, t1, t0 - 1e-9, 0.0, 2.0)
                    == 1.0);
            // A face that nucleates a known fraction of the way through the
            // step must give back exactly that fraction, which is the open
            // fraction the deterministic gate forms.
            const double frac = 0.25;
            const double tN = t1 - frac*(t1 - t0);
            const double got =
                Foam::socStepAverageCoverage(t0, t1, tN, 0.0, 2.0);
            exactFrac = exactFrac && (std::fabs(got - frac) < 1e-15);
        }
        check("coverage time zero returns exactly one for a covered face",
              exactOne,
              "200 steps checked; the return is the literal 1.0 the unpack "
              "branches on, so the reduction stays bit for bit");
        check("coverage time zero returns the open fraction on the step "
              "where the face nucleates",
              exactFrac,
              "200 steps checked at a crossing a quarter of the way through, "
              "agreement to 1e-15");
    }

    // --- 4: the threshold draw --------------------------------------------
    {
        const int n = 1000000;
        for (const double kShape : {1.0, 3.0})
        {
            const double lambdaK = 1.0/std::exp(std::lgamma(1.0 + 1.0/kShape));
            double sum = 0.0;
            double lo = 1e30;
            double hi = -1e30;
            bool inRange = true;
            for (int c = 0; c < n; c++)
            {
                const uint64_t base = Foam::socHash
                (
                    uint64_t(20260904)*0x9E3779B97F4A7C15ull
                  ^ (uint64_t(c) + 1ull)
                );
                const double u = Foam::socUniform(Foam::socHash(base ^ 0x1ull));
                inRange = inRange && (u > 0.0) && (u < 1.0);
                const double xi = lambdaK*std::pow(-std::log(u), 1.0/kShape);
                sum += xi;
                lo = std::min(lo, xi);
                hi = std::max(hi, xi);
            }
            const double mean = sum/n;
            // Standard error of the mean of a unit-mean Weibull: the
            // coefficient of variation is 1 for k = 1 and 0.363 for k = 3.
            const double cv = (kShape == 1.0) ? 1.0 : 0.36325;
            const double sem = cv/std::sqrt(double(n));
            check
            (
                "threshold draw has unit mean at k = "
              + std::to_string(int(kShape)),
                std::fabs(mean - 1.0) < 4.0*sem && inRange,
                "mean of " + std::to_string(n) + " draws = "
              + fix(mean, 6) + ", "
              + fix(std::fabs(mean - 1.0)/sem, 2)
              + " standard errors from one; range ["
              + sci(lo) + ", " + fix(hi, 4)
              + "]; every uniform strictly inside (0,1)"
            );
        }

        // The same cell index and seed must always give the same threshold,
        // and two different seeds must not give the same field: that is what
        // makes an ensemble over seeds an ensemble and a rerun a rerun.
        bool repeat = true;
        bool differ = false;
        for (int c = 0; c < 1000; c++)
        {
            const uint64_t a1 = Foam::socHash
                (uint64_t(7)*0x9E3779B97F4A7C15ull ^ (uint64_t(c) + 1ull));
            const uint64_t a2 = Foam::socHash
                (uint64_t(7)*0x9E3779B97F4A7C15ull ^ (uint64_t(c) + 1ull));
            const uint64_t b1 = Foam::socHash
                (uint64_t(8)*0x9E3779B97F4A7C15ull ^ (uint64_t(c) + 1ull));
            repeat = repeat && (a1 == a2);
            differ = differ || (a1 != b1);
        }
        check("the draw is reproducible by seed and changes with it",
              repeat && differ,
              "1000 cell indices: the same seed reproduces every value, and "
              "a different seed changes them");
    }

    std::printf("\n=== summary ===\n  %d/%d passed\n", nPass, nPass + nFail);
    return nFail ? 1 : 0;
}
