#!/usr/bin/env python3
"""
Channel-height peak-location test (D1).

Compare V-10b-Lext (H = 5.08 mm = 0.200") vs D1 (H = 19.05 mm = 3/4") at matched
Re=6000, q''=52 kW/m^2, T_bulk=70 C, L_heat=200 mm, turbulent kOmegaSST.

If the entrance peak at xi~0.5 mm in V-10b-Lext is driven by wall shear / k_m
magnitude (Session 86b hypothesis), D1's 10-14x lower shear should shift the
peak toward the interior.
"""
import re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix")
LEXT = BASE / "Re6000_q52_T70_turb_Lext"
H075 = BASE / "Re6000_q52_T70_turb_Lext_H075"

COUPON_X0 = 0.015
COUPON_X1 = 0.215
L_COUPON  = COUPON_X1 - COUPON_X0

OUT_DIR = Path("/home/andam/Agents/Claude/PhdResearch/knowledge/claims")


def read_scalar(path: Path) -> np.ndarray:
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(', txt)
    if m is None:
        mu = re.search(r'internalField\s+uniform\s+([\deE\.\+\-]+)', txt)
        if mu:
            return np.array([float(mu.group(1))])
        raise RuntimeError(f"cannot parse {path}")
    end = txt.find(')', m.end())
    return np.fromstring(txt[m.end():end], sep=' ')


def read_vector_x(path: Path) -> np.ndarray:
    """First component of nonuniform vector list."""
    txt = path.read_text()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n\d+\s*\n\(', txt)
    if m is None:
        raise RuntimeError(f"cannot parse vector {path}")
    end = txt.find('\n)', m.end())
    body = txt[m.end():end]
    vals = []
    for ln in body.splitlines():
        ln = ln.strip().strip('(').strip(')')
        if not ln:
            continue
        parts = ln.split()
        if len(parts) >= 3:
            vals.append(float(parts[0]))
    return np.asarray(vals)


def read_patch_field(path: Path, patch: str, ftype: str = "scalar"):
    """Parse a boundaryField entry for `patch` and return its value(s)."""
    txt = path.read_text()
    # locate boundaryField { ... patch { ... } ... }
    bf = re.search(r'boundaryField\s*\{', txt)
    if not bf:
        raise RuntimeError("no boundaryField")
    # walk to find matching closing brace for boundaryField
    i = bf.end()
    depth = 1
    while depth > 0 and i < len(txt):
        if txt[i] == '{': depth += 1
        elif txt[i] == '}': depth -= 1
        i += 1
    bf_body = txt[bf.end():i-1]
    pat = re.search(re.escape(patch) + r'\s*\{', bf_body)
    if not pat:
        raise RuntimeError(f"patch {patch} not in boundaryField of {path.name}")
    j = pat.end()
    depth = 1
    while depth > 0 and j < len(bf_body):
        if bf_body[j] == '{': depth += 1
        elif bf_body[j] == '}': depth -= 1
        j += 1
    sub = bf_body[pat.end():j-1]
    # Look for a "value nonuniform List<...>" or "value uniform X"
    m = re.search(r'(value|refValue)\s+nonuniform\s+List<\w+>\s*\n\d+\s*\n\(', sub)
    if m is None:
        mu = re.search(r'(value|refValue)\s+uniform\s+([\deE\.\+\-\(\)\s]+);', sub)
        if mu:
            raw = mu.group(2).strip()
            if ftype == "vector":
                raw = raw.strip('()')
                return np.array([[float(x) for x in raw.split()]])
            return np.array([float(raw)])
        raise RuntimeError(f"cannot parse value for {patch} in {path.name}")
    end = sub.find('\n)', m.end())
    body = sub[m.end():end]
    if ftype == "vector":
        out = []
        for ln in body.splitlines():
            ln = ln.strip().strip('(').strip(')')
            if not ln: continue
            parts = ln.split()
            if len(parts) >= 3:
                out.append([float(parts[0]), float(parts[1]), float(parts[2])])
        return np.asarray(out)
    return np.fromstring(body, sep=' ')


def patch_face_centres(case: Path, patch: str, t: str):
    """Use cell-to-face nearest mapping via Cx/Cy at the first wall row, or pull
    from the patch directly by running postProcess writeCellCentres at time t
    and then using patchInternalField-like trick. Here we approximate: the
    wall-face x-coordinate equals the adjacent cell centre x. Read Cx/Cy volume
    fields, pick cells in coupon x-range with minimum Cy > 0, return their Cx
    sorted."""
    fluid = case / t / "fluid"
    Cx = read_scalar(fluid / "Cx")
    Cy = read_scalar(fluid / "Cy")
    in_coupon = (Cx >= COUPON_X0 - 1e-4) & (Cx <= COUPON_X1 + 1e-4)
    y_wall = Cy[in_coupon].min()
    mask = in_coupon & (Cy < y_wall + 1e-5)
    order = np.argsort(Cx[mask])
    return Cx[mask][order], mask, order


def wall_row(case: Path, t: str):
    """Return xi_mm, T_wall, c_Ca,w, delta at wall-adjacent cells on coupon."""
    fluid = case / t / "fluid"
    x, mask, order = patch_face_centres(case, "fluid_to_solid", t)
    xi_mm = (x - COUPON_X0) * 1e3
    T     = read_scalar(fluid / "T")[mask][order]
    C_Ca  = read_scalar(fluid / "C_Ca")[mask][order]
    delta = read_scalar(fluid / "scaleThickness")[mask][order]
    return xi_mm, T, C_Ca, delta


def wall_tau(case: Path, t: str):
    """x-component of wallShearStress at wall-adjacent cells on coupon.
    wallShearStress is a volVectorField; the internalField is zero everywhere
    except wall-adjacent cells where it gets the patch-face value projected."""
    fluid = case / t / "fluid"
    x, mask, order = patch_face_centres(case, "fluid_to_solid", t)
    xi_mm = (x - COUPON_X0) * 1e3
    # The boundaryField on fluid_to_solid is where the actual tau_w values live.
    # Read them directly and map to x by sorting the patch faces' x-coordinate,
    # which matches order of the wall-adjacent cells above.
    tau = read_patch_field(fluid / "wallShearStress", "fluid_to_solid", ftype="vector")
    # tau shape (nFaces, 3). Sort by x-coord of face (same as wall-adj cells).
    # Patch faces are in blockMesh order, matching adjacent cell order.
    taux = tau[:, 0]
    # Sanity: nFaces should equal len(xi_mm)
    if len(taux) != len(xi_mm):
        print(f"WARN: {case.name} nFaces={len(taux)} vs nCells_wall={len(xi_mm)}")
        n = min(len(taux), len(xi_mm))
        return xi_mm[:n], taux[:n]
    return xi_mm, taux


def summarize(label, xi, delta):
    peak_idx = int(np.argmax(delta))
    peak_um = delta.max() * 1e6
    mean_um = delta.mean() * 1e6
    xi_peak = xi[peak_idx]
    print(f"{label:25s} peak delta = {peak_um:6.1f} um at xi = {xi_peak:6.2f} mm, "
          f"mean = {mean_um:5.1f} um, peak/mean = {peak_um/mean_um:.2f}x")
    return peak_um, mean_um, xi_peak


def main():
    # delta / T / c_Ca at t = 86405 (last write; frozen-flow tau_w regenerated there)
    xi_L, T_L, Ca_L, d_L = wall_row(LEXT, "86405")
    xi_D, T_D, Ca_D, d_D = wall_row(H075, "86405")

    # tau_w at t = 86405 via scaleFoam -postProcess (frozen flow, invariant in Phase 2)
    xit_L, tau_L = wall_tau(LEXT, "86405")
    xit_D, tau_D = wall_tau(H075, "86405")

    # ---- Summary stats ----
    print("=== Deposit at t = 86400 s (24 h) ===")
    pL, mL, xpL = summarize("V-10b-Lext (H=0.200\")", xi_L, d_L)
    pD, mD, xpD = summarize("D1 Lext_H075 (H=3/4\") ", xi_D, d_D)
    print()
    print("=== Wall shear (x-component, magnitude) ===")
    print(f"V-10b-Lext   |tau_w| range = {abs(tau_L).min():.3f} .. {abs(tau_L).max():.3f} Pa")
    print(f"D1 Lext_H075 |tau_w| range = {abs(tau_D).min():.3f} .. {abs(tau_D).max():.3f} Pa")
    if abs(tau_D).mean() > 0:
        print(f"Ratio V-10b/D1 (mean |tau|) = {abs(tau_L).mean()/abs(tau_D).mean():.2f}x")
    print()

    # ---- Figure: 2x2 grid ----
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    c_L = "tab:orange"
    c_D = "tab:blue"

    # (a) deposit
    ax = axes[0, 0]
    ax.plot(xi_L, d_L*1e6, color=c_L, lw=1.6, label=f"V-10b-Lext H=0.200\" (peak {pL:.0f} um @ {xpL:.1f} mm)")
    ax.plot(xi_D, d_D*1e6, color=c_D, lw=1.6, label=f"D1 H=3/4\" (peak {pD:.0f} um @ {xpD:.1f} mm)")
    ax.set_ylabel(r"$\delta$ at $t=24$ h [µm]")
    ax.legend(fontsize=8, loc="best")
    ax.grid(alpha=0.3)
    ax.set_title("(a) Deposit thickness")

    # (b) T_wall
    ax = axes[0, 1]
    ax.plot(xi_L, T_L-273.15, color=c_L, lw=1.6, label="V-10b-Lext")
    ax.plot(xi_D, T_D-273.15, color=c_D, lw=1.6, label="D1 H=3/4\"")
    ax.set_ylabel(r"$T_\mathrm{wall}$ [°C]")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    ax.set_title("(b) Wall temperature")

    # (c) c_Ca,w
    ax = axes[1, 0]
    ax.plot(xi_L, Ca_L, color=c_L, lw=1.6, label="V-10b-Lext")
    ax.plot(xi_D, Ca_D, color=c_D, lw=1.6, label="D1 H=3/4\"")
    ax.axhline(3.5, color="k", ls="--", lw=0.6, alpha=0.4, label=r"inlet $c_\mathrm{Ca,b}$")
    ax.set_ylabel(r"$c_{\mathrm{Ca},w}$ [mol/m³]")
    ax.set_xlabel(r"$\xi$ along coupon [mm]")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)
    ax.set_title("(c) Wall Ca²⁺ concentration")

    # (d) tau_w
    ax = axes[1, 1]
    ax.plot(xit_L, abs(tau_L), color=c_L, lw=1.6, label=f"V-10b-Lext (mean {abs(tau_L).mean():.3f} Pa)")
    ax.plot(xit_D, abs(tau_D), color=c_D, lw=1.6, label=f"D1 H=3/4\" (mean {abs(tau_D).mean():.3f} Pa)")
    ax.set_ylabel(r"$|\tau_w|$ [Pa]")
    ax.set_xlabel(r"$\xi$ along coupon [mm]")
    ax.set_yscale("log")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    ax.set_title("(d) Wall shear stress (log y)")

    for ax in axes.flat:
        ax.set_xlim(0, L_COUPON * 1e3)

    fig.suptitle(
        "D1 test: channel-height peak-location check  (Re=6000, q''=52 kW/m², T_bulk=70 °C, 200 mm heated, turb)",
        fontsize=11,
    )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = OUT_DIR / "channel_height_peak_comparison.png"
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
