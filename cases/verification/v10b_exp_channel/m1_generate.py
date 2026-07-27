#!/usr/bin/env python3
"""M1 mesh-convergence validation sweep — case generator.

Spawns case directories from the fine_full template, per-case editing
blockMeshDict (axial + wall-normal cells, matched-gradient flanking blocks),
changeDictionaryDict (C_Ca inlet), and v10b_fouling.pqi (PHREEQC Ca).

Mesh rules (ADR-047 / ADR-048 / ADR-049):
   Δx_reactive  ≤  δ_c(L) / N_X,        N_X = 3           (uniform axial in coupon)
   Δy₁          ≤  g · δ_c(x_ref) / N_Y, N_Y = 5,  x_ref = 2 mm,  g ∈ [0.3, 1.0]
   block-join cell-size ratio ≤ 2                         (ADR-049)
   axial flanking blocks grade smoothly to the reactive Δx (ADR-049)

δ_c(x) / H = [1.5·(x/H) / (Re·Sc)]^(1/3)  — Lévêque concentration BL, Sc ≫ 1.

Static checks (validate_case) run before each case writes — a hard-fail aborts
generation for that case with a clear message; soft warns proceed.
"""
from __future__ import annotations
import math
import shutil
import subprocess
import sys
from pathlib import Path

ROOT     = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
TEMPLATE = ROOT / "Re367_q52_T70_adr046_fine_full"
OUTDIR   = ROOT / "M1_sweep"
SMOKEDIR = ROOT / "Re367_q52_T70_adr049_smoke"  # P1 smoke test output

H_CHANNEL = 5.08e-3      # m  (0.200")  channel full height
SC        = 340.0        # Schmidt number, Ca²⁺ at 70 °C (Li & Gregory via D = 1.8e-9)
NU_70C    = 4.0e-7       # m²/s  water kinematic viscosity at 70 °C
D_CA_70C  = 1.8e-9       # m²/s  Ca²⁺ molecular diffusivity at 70 °C
N_X       = 3            # ADR-047: axial cells per δ_c(L)
N_Y       = 5            # ADR-047: wall-normal cells per g·δ_c(x_ref)
X_REF     = 2e-3         # m  reference station for Δy₁ rule

# Geometry (from blockMeshDict vertex coords)
L_COUPON       = 0.0762  # m  heated-coupon length (x1 → x2)
L_COUPON_FINE  = 0.0050  # m  coupon-fine block length (x1 → xb)
L_ENTRY_FINE   = 0.0050  # m  entry-fine block length  (xa → x1)
L_ENTRY_COARSE = 0.0712  # m  entry-coarse block length (x0 → xa)
L_EXIT         = 0.0635  # m  exit block length        (x2 → x3)

# ADR-049 flanking-block targets (cell-size at inlet / outlet edge of domain)
H_INLET_DEFAULT  = 2.0e-3  # m  target first-cell at x = 0
H_OUTLET_DEFAULT = 2.0e-3  # m  target last-cell at x = L_domain

# ADR-049 per-cell growth bound (geometric-ratio bound between adjacent cells)
R_CELL_BOUND = 1.10      # ≤ 10 % per-cell change

# ADR-049 rule-1 acceptance: max|ratio| at any block join
BLOCKJOIN_RATIO_MAX = 2.0
BLOCKJOIN_RATIO_WARN = 1.5


# ---------------------------------------------------------------------------
# ADR-047 Lévêque length scale
# ---------------------------------------------------------------------------

def delta_c(x: float, Pe_H: float) -> float:
    """Lévêque concentration boundary-layer thickness at station x.

    δ_c(x) / H = [1.5 · (x/H) / Pe_H]^(1/3),    Pe_H = Re · Sc.
    Valid for Sc ≫ 1 in a developing laminar channel: the concentration BL
    sits inside the viscous sublayer where u ≈ (du/dy)|_wall · y, so the
    similarity solution assumes a linear velocity profile at the wall.
    """
    return H_CHANNEL * (1.5 * (x / H_CHANNEL) / Pe_H) ** (1.0 / 3.0)


# ---------------------------------------------------------------------------
# Wall-normal grading (unchanged from ADR-046 generator)
# ---------------------------------------------------------------------------

def simple_grading_for_first(Ny: int, L: float, dy1_target: float) -> float:
    """Return simpleGrading ratio (last/first) that gives first-cell ≈ dy1_target."""
    from scipy.optimize import brentq
    def h1(N):
        r = N ** (1.0 / (Ny - 1))
        return L * (r - 1.0) / (r ** Ny - 1.0)
    try:
        return brentq(lambda N: h1(N) - dy1_target, 2.0, 500.0)
    except ValueError:
        return 30.0


# ---------------------------------------------------------------------------
# ADR-049 matched-gradient helper
# ---------------------------------------------------------------------------

def matched_grading(L: float, h1_target: float, hN_target: float,
                    r_cell_bound: float = R_CELL_BOUND,
                    h1_tol: float = 0.20) -> dict:
    """Fit a geometric-growth block: N cells h1 → hN over length L.

    Geometric block has per-cell growth ratio r_cell so
        h_i  = h1 · r_cell^(i-1),  i = 1..N
        hN   = h1 · r_cell^(N-1)
        L    = h1 · (r_cell^N - 1) / (r_cell - 1)

    OpenFOAM simpleGrading ratio = hN / h1 = r_cell^(N-1) (end / start).

    Fixed: L, grading_OF = hN_target / h1_target.
    Free:  N (integer). For each N, r_cell = grading_OF^(1/(N-1)) is fixed;
    h1 floats so the block closes L exactly. We choose the smallest N such that
    r_cell satisfies the bound AND h1_actual is within h1_tol of h1_target.

    The bound r_cell ∈ [1/r_cell_bound, r_cell_bound] guarantees smooth
    geometric growth (adjacent cells differ by ≤ bound factor).

    Returns dict with keys: N, grading_OF, h1, hN, r_cell, L_closed.
    Raises ValueError if no N satisfies both conditions.
    """
    if L <= 0 or h1_target <= 0 or hN_target <= 0:
        raise ValueError(f"matched_grading: need positive L, h1, hN "
                         f"(got L={L}, h1={h1_target}, hN={hN_target})")

    grading_OF = hN_target / h1_target

    # Degenerate uniform case
    if abs(grading_OF - 1.0) < 1e-6:
        N = max(4, int(round(L / h1_target)))
        dx = L / N
        return dict(N=N, grading_OF=1.0, h1=dx, hN=dx, r_cell=1.0,
                    L_closed=L, h1_match_err=abs(dx - h1_target) / h1_target)

    # r_cell within bound ⇒ |ln(grading_OF)| / (N-1) ≤ ln(r_cell_bound)
    N_min = int(math.ceil(abs(math.log(grading_OF)) / math.log(r_cell_bound))) + 1
    N_min = max(N_min, 4)

    best = None  # (h1_err, spec-dict)
    for N in range(N_min, 10 * N_min + 200):
        r_cell = grading_OF ** (1.0 / (N - 1))
        # L = h1 * (r^N - 1) / (r - 1)
        denom = (r_cell ** N - 1.0) / (r_cell - 1.0)
        h1_actual = L / denom
        hN_actual = h1_actual * r_cell ** (N - 1)
        h1_err = abs(h1_actual - h1_target) / h1_target
        if h1_err <= h1_tol:
            return dict(N=N, grading_OF=grading_OF, h1=h1_actual, hN=hN_actual,
                        r_cell=r_cell, L_closed=L, h1_match_err=h1_err)
        if best is None or h1_err < best[0]:
            best = (h1_err, dict(N=N, grading_OF=grading_OF, h1=h1_actual,
                                 hN=hN_actual, r_cell=r_cell, L_closed=L,
                                 h1_match_err=h1_err))

    # No N within h1_tol — return best and let validate_case flag the miss.
    raise ValueError(
        f"matched_grading: cannot fit L={L*1e3:.2f} mm, h1={h1_target*1e3:.3f} mm, "
        f"hN={hN_target*1e3:.3f} mm with per-cell r in [1/{r_cell_bound:.2f}, "
        f"{r_cell_bound:.2f}] and h1 within ±{h1_tol*100:.0f}%. "
        f"Best: N={best[1]['N']}, h1_err={best[0]*100:.1f}%."
    )


# ---------------------------------------------------------------------------
# Case sizing
# ---------------------------------------------------------------------------

def size_case(Re: float, Ca: float, qpp: float, tag: str, g: float,
              refine: float = 1.0,
              dx_reactive_override: float | None = None,
              ny_override: int | None = None,
              grad_y_override: float | None = None,
              h_inlet: float = H_INLET_DEFAULT,
              h_outlet: float = H_OUTLET_DEFAULT,
              L_coupon_override: float | None = None) -> dict:
    """Compute all mesh parameters for a single case.

    - refine=1.0 → criterion mesh; refine=0.5 → halved Δx and Δy₁ (convergence).
    - dx_reactive_override: pin reactive-zone Δx (smoke test; bypasses criterion).
    - ny_override / grad_y_override: pin wall-normal count / grading (smoke).
    - L_coupon_override: override the heated-coupon length (m).  Used by
      cavity-mode falsification test (Session 89).  L_COUPON_FINE (entry-length
      refinement) and L_EXIT (post-chemistry) remain unchanged.
    """
    L_coupon_eff = L_coupon_override if L_coupon_override is not None else L_COUPON
    Pe_H = Re * SC
    dc_L   = delta_c(L_coupon_eff, Pe_H)
    dc_ref = delta_c(X_REF,    Pe_H)

    # Reactive-zone axial Δx: ADR-047 criterion, optionally pinned
    if dx_reactive_override is not None:
        dx_reactive = dx_reactive_override
    else:
        dx_reactive = (dc_L / N_X) * refine

    # Wall-normal
    dy1_target = (g * dc_ref / N_Y) * refine
    n_y_criterion = {0.5: 60, 0.3: 80, 1.0: 40}.get(round(g, 1), 60)
    if refine < 1.0:
        n_y_criterion *= 2
    n_y = ny_override if ny_override is not None else n_y_criterion
    grading_y = (grad_y_override if grad_y_override is not None
                 else simple_grading_for_first(n_y, H_CHANNEL, dy1_target))

    # Actual first-cell (from the grading we'll actually write)
    r_y_cell = grading_y ** (1.0 / (n_y - 1)) if abs(grading_y - 1) > 1e-9 else 1.0
    if abs(r_y_cell - 1) < 1e-9:
        dy1_actual = H_CHANNEL / n_y
    else:
        dy1_actual = H_CHANNEL * (r_y_cell - 1.0) / (r_y_cell ** n_y - 1.0)

    # Reactive-zone axial cell counts (uniform Δx).  Use ceil so actual Δx
    # is always ≤ the target (Rule 2 "≤ δ_c(L)/N_X" is preserved).  Smoke
    # case overrides by pinning Δx to an exact divisor of the block lengths.
    if dx_reactive_override is not None:
        n_entry_fine    = max(4, int(round(L_ENTRY_FINE  / dx_reactive)))
        n_coupon_fine   = max(4, int(round(L_COUPON_FINE / dx_reactive)))
        n_coupon_coarse = max(4, int(round((L_coupon_eff - L_COUPON_FINE) / dx_reactive)))
    else:
        n_entry_fine    = max(4, int(math.ceil(L_ENTRY_FINE  / dx_reactive)))
        n_coupon_fine   = max(4, int(math.ceil(L_COUPON_FINE / dx_reactive)))
        n_coupon_coarse = max(4, int(math.ceil((L_coupon_eff - L_COUPON_FINE) / dx_reactive)))

    # Actual reactive Δx after rounding (what blockMesh will produce)
    dx_entry_fine_actual    = L_ENTRY_FINE  / n_entry_fine
    dx_coupon_fine_actual   = L_COUPON_FINE / n_coupon_fine
    dx_coupon_coarse_actual = (L_coupon_eff - L_COUPON_FINE) / n_coupon_coarse

    # ADR-049 flanking blocks — grade smoothly from h_inlet / h_outlet to
    # the reactive Δx at the block join.
    entry = matched_grading(L_ENTRY_COARSE, h_inlet, dx_entry_fine_actual)
    exit_ = matched_grading(L_EXIT,         dx_coupon_coarse_actual, h_outlet)

    return dict(
        tag=tag, Re=Re, Ca=Ca, qpp=qpp, g=g, refine=refine,
        Pe_H=Pe_H, dc_L=dc_L, dc_ref=dc_ref,
        dx_reactive=dx_reactive,
        dx_entry_fine_actual=dx_entry_fine_actual,
        dx_coupon_fine_actual=dx_coupon_fine_actual,
        dx_coupon_coarse_actual=dx_coupon_coarse_actual,
        dy1_target=dy1_target, dy1_actual=dy1_actual,
        n_entry_fine=n_entry_fine,
        n_coupon_fine=n_coupon_fine,
        n_coupon_coarse=n_coupon_coarse,
        n_y=n_y, grading_y=grading_y,
        entry=entry, exit=exit_,
        h_inlet=h_inlet, h_outlet=h_outlet,
        L_coupon_eff=L_coupon_eff,
    )


# ---------------------------------------------------------------------------
# Static mesh checks — ADR-047 rules 1–3, ADR-049 rule 1, rule 6 Pe_c
# (ADR-048 chemistryDepth check — Rule 4 — deferred to P2)
# ---------------------------------------------------------------------------

def validate_case(c: dict, bypass_rules: set | None = None) -> tuple[bool, list, list]:
    """Run static mesh checks on a sized case.

    bypass_rules: set of rule ids (e.g. {"rule2", "rule3"}) to demote from
    error → warning.  Use when a case intentionally violates ADR-047 sizing
    (e.g. the P1 smoke test reproduces pre-ADR-047 fine_full).

    Returns (ok, errors, warnings).
    """
    bypass = bypass_rules or set()
    errors: list[str] = []
    warnings: list[str] = []

    def _flag(rule_id: str, msg: str) -> None:
        if rule_id in bypass:
            warnings.append(f"[bypass] {msg}")
        else:
            errors.append(msg)

    # ---------------- Rule 1: block-join cell-size ratios ≤ 2 ---------------
    # Joins (axial, fluid side):
    #   entry-coarse → entry-fine       (hN_entry_coarse vs dx_entry_fine)
    #   entry-fine → coupon-fine        (both = dx_reactive, ratio 1.0)
    #   coupon-fine → coupon-coarse     (both = dx_reactive, ratio 1.0)
    #   coupon-coarse → exit            (dx_coupon_coarse vs h1_exit)
    joins = [
        ("entry-coarse→entry-fine",
         c["entry"]["hN"], c["dx_entry_fine_actual"]),
        ("entry-fine→coupon-fine",
         c["dx_entry_fine_actual"], c["dx_coupon_fine_actual"]),
        ("coupon-fine→coupon-coarse",
         c["dx_coupon_fine_actual"], c["dx_coupon_coarse_actual"]),
        ("coupon-coarse→exit",
         c["dx_coupon_coarse_actual"], c["exit"]["h1"]),
    ]
    c["joins"] = joins  # for printing
    for name, up, dn in joins:
        ratio = max(up, dn) / min(up, dn)
        if ratio > BLOCKJOIN_RATIO_MAX:
            _flag("rule1",
                  f"Rule 1 FAIL: join '{name}' ratio {ratio:.2f} > {BLOCKJOIN_RATIO_MAX:.1f} "
                  f"(up={up*1e6:.1f} µm, dn={dn*1e6:.1f} µm)")
        elif ratio > BLOCKJOIN_RATIO_WARN:
            warnings.append(
                f"Rule 1 warn: join '{name}' ratio {ratio:.2f} > {BLOCKJOIN_RATIO_WARN:.1f}")

    # ---------------- Rule 2: reactive Δx ≤ δ_c(L) / N_X --------------------
    dx_max = c["dc_L"] / N_X
    dx_react = max(c["dx_entry_fine_actual"], c["dx_coupon_fine_actual"],
                   c["dx_coupon_coarse_actual"])
    if dx_react > dx_max * (1.0 + 1e-3):
        _flag("rule2",
              f"Rule 2 FAIL: reactive Δx = {dx_react*1e6:.1f} µm > "
              f"δ_c(L)/{N_X} = {dx_max*1e6:.1f} µm  "
              f"(δ_c(L)={c['dc_L']*1e6:.1f} µm)")

    # ---------------- Rule 3: Δy₁ ≤ g · δ_c(x_ref) / N_Y --------------------
    dy1_max = c["g"] * c["dc_ref"] / N_Y
    if c["dy1_actual"] > dy1_max * (1.0 + 1e-3):
        _flag("rule3",
              f"Rule 3 FAIL: Δy₁ = {c['dy1_actual']*1e6:.2f} µm > "
              f"g·δ_c(x_ref)/{N_Y} = {dy1_max*1e6:.2f} µm  "
              f"(g={c['g']}, δ_c(x_ref)={c['dc_ref']*1e6:.2f} µm)")

    # ---------------- Rule 6: wall-region Pe_c < 500 (soft) ------------------
    # Near the heated wall, u(y) ≈ 6·u_bulk · (y/H)·(1-y/H)  (Hagen-Poiseuille
    # between plates).  Evaluate at y = Δy₁/2 (wall-cell centre).
    u_bulk = c["Re"] * NU_70C / H_CHANNEL
    y_wall = c["dy1_actual"] / 2.0
    u_wall = 6.0 * u_bulk * (y_wall / H_CHANNEL) * (1.0 - y_wall / H_CHANNEL)
    Pe_c_wall = u_wall * c["dx_reactive"] / D_CA_70C
    c["u_bulk"] = u_bulk
    c["Pe_c_wall"] = Pe_c_wall
    if Pe_c_wall > 500.0:
        warnings.append(
            f"Rule 6 warn: wall-region Pe_c = {Pe_c_wall:.0f} > 500  "
            f"(u_bulk={u_bulk*1e3:.2f} mm/s, u_wall={u_wall*1e6:.1f} µm/s)")

    # ---------------- ADR-049 sanity: per-cell r within bound ---------------
    for name, blk in (("entry-coarse", c["entry"]), ("exit", c["exit"])):
        rc = blk["r_cell"]
        if rc < 1.0 / R_CELL_BOUND - 1e-6 or rc > R_CELL_BOUND + 1e-6:
            _flag("rule-adr049",
                  f"ADR-049 FAIL: {name} per-cell r = {rc:.4f} outside "
                  f"[{1/R_CELL_BOUND:.4f}, {R_CELL_BOUND:.4f}]")
        if blk["h1_match_err"] > 0.20:
            warnings.append(
                f"ADR-049 warn: {name} h1 miss {blk['h1_match_err']*100:.1f}% vs target")

    ok = (len(errors) == 0)
    return ok, errors, warnings


# ---------------------------------------------------------------------------
# blockMeshDict edit — per-block cell counts + grading substitutions
# ---------------------------------------------------------------------------

def edit_blockmesh(path: Path, c: dict) -> None:
    """Replace the 5 fluid + 2 solid axial-block lines with case-specific values.

    Anchor on the vertex list (which is invariant) so the substitution is
    position-insensitive to any other whitespace changes.

    Also edits x2 and x3 variable declarations if L_coupon_eff differs from
    the template's L_COUPON — for the cavity-mode falsification test.
    """
    txt = path.read_text()
    # If L_coupon is overridden, update x2 (TE = x1 + L_coupon) and
    # x3 (outlet = x2 + L_EXIT) variable declarations at the top.
    L_eff = c.get("L_coupon_eff", L_COUPON)
    if abs(L_eff - L_COUPON) > 1e-9:
        import re as _re
        x1_val = 0.0762           # LE (template-fixed)
        x2_val = x1_val + L_eff
        x3_val = x2_val + L_EXIT
        # Replace full lines that start with "x2 " or "x3 " to preserve commentary
        txt = _re.sub(r"^(x2\s+)[\d.eE+-]+(\s*;.*)$",
                      lambda m: f"{m.group(1)}{x2_val:.6g}{m.group(2)}",
                      txt, count=1, flags=_re.MULTILINE)
        txt = _re.sub(r"^(x3\s+)[\d.eE+-]+(\s*;.*)$",
                      lambda m: f"{m.group(1)}{x3_val:.6g}{m.group(2)}",
                      txt, count=1, flags=_re.MULTILINE)
    ny       = c["n_y"]
    grd_y    = f"{c['grading_y']:.4g}"
    nef      = c["n_entry_fine"]
    ncf      = c["n_coupon_fine"]
    ncc      = c["n_coupon_coarse"]
    n_entry  = c["entry"]["N"]
    g_entry  = f"{c['entry']['grading_OF']:.6g}"
    n_exit   = c["exit"]["N"]
    g_exit   = f"{c['exit']['grading_OF']:.6g}"

    # Pattern: "hex (<vertices>) (<Nx Ny Nz>) simpleGrading (<gx gy gz>)"
    # We substitute by matching only the vertex tuple plus the "( ... )
    # simpleGrading ( ... )" block that follows.  Wall-normal cells (ny) and
    # wall-normal grading (grd_y) are unified across all 5 fluid blocks.
    import re
    def replace_fluid(verts: list[int], nx: int, gx_str: str) -> None:
        nonlocal txt
        vpat = r"\s+".join(str(v) for v in verts)
        vlit = " ".join(f"{v:2d}" for v in verts)
        pat = re.compile(
            r"hex\s*\(\s*" + vpat + r"\s*\)\s*"
            r"\(\s*\d+\s+\d+\s+1\s*\)\s*"
            r"simpleGrading\s*\(\s*[\d.eE+-]+\s+[\d.eE+-]+\s+1\s*\)"
        )
        new = (f"hex ({vlit}) ({nx:4d} {ny} 1) "
               f"simpleGrading ({gx_str} {grd_y} 1)")
        (txt, n_sub) = pat.subn(lambda m: new, txt, count=1)
        if n_sub != 1:
            raise RuntimeError(f"blockMesh substitution miss for verts {verts}")

    def replace_solid(verts: list[int], nx: int) -> None:
        nonlocal txt
        vpat = r"\s+".join(str(v) for v in verts)
        vlit = " ".join(f"{v:2d}" for v in verts)
        pat = re.compile(
            r"hex\s*\(\s*" + vpat + r"\s*\)\s*"
            r"\(\s*\d+\s+\d+\s+1\s*\)\s*"
            r"simpleGrading\s*\(\s*[\d.eE+-]+\s+[\d.eE+-]+\s+1\s*\)"
        )
        new = f"hex ({vlit}) ({nx:4d}  6 1) simpleGrading (1 1 1)"
        (txt, n_sub) = pat.subn(lambda m: new, txt, count=1)
        if n_sub != 1:
            raise RuntimeError(f"solid blockMesh substitution miss for verts {verts}")

    # Fluid — wall-normal grading (grd_y) applied uniformly
    replace_fluid([ 0, 20, 21,  4, 10, 24, 25, 14], n_entry, g_entry)   # entry-coarse (graded)
    replace_fluid([20,  1,  5, 21, 24, 11, 15, 25], nef,     "1")        # entry-fine
    replace_fluid([ 1, 22, 23,  5, 11, 26, 27, 15], ncf,     "1")        # coupon-fine
    replace_fluid([22,  2,  6, 23, 26, 12, 16, 27], ncc,     "1")        # coupon-coarse
    replace_fluid([ 2,  3,  7,  6, 12, 13, 17, 16], n_exit,  g_exit)     # exit (graded)

    # Solid — axial must match coupon-fine / coupon-coarse
    replace_solid([ 8, 28, 22,  1, 18, 29, 26, 11], ncf)
    replace_solid([28,  9,  2, 22, 29, 19, 12, 26], ncc)

    path.write_text(txt)


def edit_changedict(path: Path, Ca: float) -> None:
    import re
    txt = path.read_text()
    txt = re.sub(
        r"(C_Ca\s*\{[^}]*inlet\s*\{\s*type\s+fixedValue;\s*value\s+uniform\s+)([\d.eE+-]+)",
        lambda m: f"{m.group(1)}{Ca:.2f}",
        txt, count=1, flags=re.DOTALL,
    )
    path.write_text(txt)


def edit_pqi(path: Path, Ca: float) -> None:
    import re
    txt = path.read_text()
    txt = re.sub(r"^(\s*Ca\s+)[\d.]+", lambda m: f"{m.group(1)}{Ca:.2f}",
                 txt, flags=re.MULTILINE)
    path.write_text(txt)


def make_allrun(case: Path, c: dict, endTime: int = 21605) -> None:
    runner = (
        f"#!/bin/bash\n"
        f"# Auto-generated by m1_generate.py — tag {c['tag']}\n"
        f"set -e\n"
        f"cd \"${{0%/*}}\" || exit 1\n"
        f". ${{WM_PROJECT_DIR:?}}/bin/tools/RunFunctions\n"
        f"./Allclean 2>/dev/null || true\n"
        f"./Allrun_single {int(c['Re'])} 343 {int(c['qpp'])} {endTime}\n"
    )
    (case / "Allrun_m1").write_text(runner)
    (case / "Allrun_m1").chmod(0o755)


def clone_template(dst: Path) -> None:
    if dst.exists():
        shutil.rmtree(dst)
    subprocess.check_call(["cp", "-a", str(TEMPLATE), str(dst)])
    for p in dst.iterdir():
        if p.is_dir() and p.name.isdigit() and p.name != "0":
            shutil.rmtree(p)
    for log in dst.glob("log.*"):
        log.unlink()
    for stale in list(dst.glob("*.log")) + list(dst.glob("*.dat")):
        stale.unlink()
    if (dst / "0").exists() and (dst / "0.orig").exists():
        shutil.rmtree(dst / "0")
    for d in dst.glob("processor*"):
        shutil.rmtree(d)
    for name in ("postProcessing", "VTK"):
        p = dst / name
        if p.exists():
            shutil.rmtree(p)
    for p in list(dst.iterdir()):
        if p.is_dir() and p.name.isdigit():
            shutil.rmtree(p)


# ---------------------------------------------------------------------------
# Case catalogue
# ---------------------------------------------------------------------------

# M1 criterion sweep — ADR-047 validation (rerun after P1 + P2 + P3 land)
CASES_SPEC_M1 = [
    # (tag, Re, Ca, q''[W/m²], g, refine)
    ("M1-0_crit",    367, 3.5, 52000, 0.5, 1.0),
    ("M1-0_ref",     367, 3.5, 52000, 0.5, 0.5),
    ("M1-a_Re200",   200, 3.5, 52000, 0.3, 1.0),
    ("M1-b_Re800",   800, 3.5, 52000, 0.3, 1.0),
    ("M1-c_Ca1p5",   367, 1.5, 52000, 1.0, 1.0),
    ("M1-d_Ca2p5",   367, 2.5, 52000, 0.5, 1.0),
    ("M1-e_q39",     367, 3.5, 39000, 0.5, 1.0),
    ("M1-f_q65",     367, 3.5, 65000, 0.3, 1.0),
]

# P1 smoke case — reproduces fine_full's reactive mesh (Δx = 0.2 mm uniform,
# ny = 40, grading_y = 30) with matched-gradient flanking blocks only.
# Purpose: prove matched-grading leaves the interior δ(ξ) unchanged within 1 %.
#
# The smoke deliberately violates ADR-047 Rule 2 (Δx_reactive ≤ δ_c(L)/3) and
# Rule 3 (Δy₁ ≤ g·δ_c/5) because it reproduces a *pre-ADR-047* reference mesh.
# This is intentional: the smoke tests the ADR-049 fix in isolation, using the
# archived fine_full δ(ξ) interior profile as the known solution.
SMOKE_SPEC = dict(
    tag="adr049_smoke",
    Re=367, Ca=3.5, qpp=52000, g=1.0, refine=1.0,
    dx_reactive_override=0.200e-3,
    ny_override=40,
    grad_y_override=30.0,
    bypass_rules={"rule2", "rule3"},
)

# Cavity-mode falsification test (Session 89).  Two cases at 0.5x and 2x the
# coupon length, identical physics and mesh density otherwise.  If the
# pattern is a finite-cavity standing wave, Fourier peaks shift to
# L_coupon_new / n for integer n.  If peaks stay at the same absolute
# wavelength, the length scale comes from elsewhere (mesh, physics).
CAVITY_SPECS = [
    dict(
        tag="adr049_cavity_0p5L",
        Re=367, Ca=3.5, qpp=52000, g=1.0, refine=1.0,
        dx_reactive_override=0.200e-3,
        ny_override=40,
        grad_y_override=30.0,
        L_coupon_override=0.0381,   # 0.5 × L_COUPON
        bypass_rules={"rule2", "rule3"},
    ),
    dict(
        tag="adr049_cavity_2L",
        Re=367, Ca=3.5, qpp=52000, g=1.0, refine=1.0,
        dx_reactive_override=0.200e-3,
        ny_override=40,
        grad_y_override=30.0,
        L_coupon_override=0.1524,   # 2 × L_COUPON
        bypass_rules={"rule2", "rule3"},
    ),
]


# ---------------------------------------------------------------------------
# Reporting + entry points
# ---------------------------------------------------------------------------

def _fmt_joins(c: dict) -> str:
    out = []
    for name, up, dn in c["joins"]:
        ratio = max(up, dn) / min(up, dn)
        out.append(f"    {name:<28s} {up*1e6:7.1f} µm → {dn*1e6:7.1f} µm  "
                   f"ratio {ratio:5.2f}")
    return "\n".join(out)


def _print_header() -> None:
    print(f"{'tag':<18s} {'Re':>4s} {'Ca':>4s} {'q/kW':>5s} "
          f"{'Pe_H':>7s} {'dc_L':>7s} {'dx_r':>7s} {'dy1':>7s} "
          f"{'N_ef':>4s} {'N_cf':>4s} {'N_cc':>4s} {'N_en':>4s} {'N_ex':>4s} "
          f"{'g_en':>6s} {'g_ex':>6s} {'Pe_c':>6s}")


def _print_summary(c: dict) -> None:
    print(f"{c['tag']:<18s} {c['Re']:>4.0f} {c['Ca']:>4.1f} {c['qpp']/1000:>5.0f} "
          f"{c['Pe_H']:>7.0f} {c['dc_L']*1e3:>7.3f} "
          f"{c['dx_reactive']*1e3:>7.4f} {c['dy1_actual']*1e6:>7.2f} "
          f"{c['n_entry_fine']:>4d} {c['n_coupon_fine']:>4d} {c['n_coupon_coarse']:>4d} "
          f"{c['entry']['N']:>4d} {c['exit']['N']:>4d} "
          f"{c['entry']['grading_OF']:>6.3f} {c['exit']['grading_OF']:>6.3f} "
          f"{c['Pe_c_wall']:>6.1f}")


def generate_one(outdir: Path, spec, endTime: int = 21605) -> dict:
    """Size, validate, clone, and edit one case.  Returns the sized dict."""
    if isinstance(spec, tuple):
        tag, Re, Ca, qpp, g, refine = spec
        c = size_case(Re, Ca, qpp, tag, g, refine)
        bypass = None
    elif isinstance(spec, dict):
        spec_clean = {k: v for k, v in spec.items() if k not in ("tag", "bypass_rules")}
        c = size_case(**spec_clean, tag=spec["tag"])
        bypass = spec.get("bypass_rules")
    else:
        raise TypeError(f"spec must be tuple or dict, got {type(spec)}")

    ok, errors, warnings = validate_case(c, bypass_rules=bypass)
    _print_summary(c)
    if warnings:
        for w in warnings:
            print(f"    ⚠  {w}")
    if not ok:
        for e in errors:
            print(f"    ✗  {e}")
        print(_fmt_joins(c))
        raise RuntimeError(f"validate_case failed for {c['tag']}: {len(errors)} error(s)")

    case = outdir / c["tag"]
    clone_template(case)
    edit_blockmesh(case / "system" / "blockMeshDict", c)
    edit_changedict(case / "system" / "fluid" / "changeDictionaryDict", c["Ca"])
    edit_pqi(case / "v10b_fouling.pqi", c["Ca"])
    if (case / "constant" / "v10b_fouling.pqi").exists():
        edit_pqi(case / "constant" / "v10b_fouling.pqi", c["Ca"])
    make_allrun(case, c, endTime=endTime)
    return c


def main_m1() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    _print_header()
    for spec in CASES_SPEC_M1:
        generate_one(OUTDIR, spec)


def main_smoke() -> None:
    SMOKEDIR.parent.mkdir(parents=True, exist_ok=True)
    _print_header()
    c = generate_one(SMOKEDIR.parent, SMOKE_SPEC)
    # Custom output directory name override (generate_one used spec['tag'])
    actual = SMOKEDIR.parent / c["tag"]
    if actual != SMOKEDIR:
        if SMOKEDIR.exists():
            shutil.rmtree(SMOKEDIR)
        shutil.move(str(actual), str(SMOKEDIR))
    print()
    print(f"Smoke case written to: {SMOKEDIR}")
    print("Block joins:")
    print(_fmt_joins(c))


def main_cavity() -> None:
    """Generate the 0.5L and 2L cavity-mode falsification cases.

    Both use identical physics / mesh density to the ADR-049 smoke case;
    only the heated-coupon length changes.  Runs to t = 86410 s (24 h).
    """
    ROOT.mkdir(parents=True, exist_ok=True)
    _print_header()
    for spec in CAVITY_SPECS:
        c = generate_one(ROOT, spec, endTime=86410)
        case = ROOT / c["tag"]
        print(f"\n  Cavity case written to: {case}")
        print(f"  L_coupon = {c['L_coupon_eff']*1e3:.2f} mm  "
              f"(predictions: n=3 lambda = {c['L_coupon_eff']*1e3/3:.2f} mm, "
              f"n=4 lambda = {c['L_coupon_eff']*1e3/4:.2f} mm)")
        print("  Block joins:")
        print(_fmt_joins(c))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "smoke"
    if mode == "smoke":
        main_smoke()
    elif mode == "m1":
        main_m1()
    elif mode == "cavity":
        main_cavity()
    else:
        print(f"usage: {sys.argv[0]} [smoke|m1|cavity]", file=sys.stderr)
        sys.exit(2)
