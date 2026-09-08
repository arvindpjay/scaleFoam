#!/usr/bin/env python3
"""W-04 fixed power: deposit peak location and the metal-temperature profile
against w04_accel (the A-12 conserving-interface re-run), read-only at
../w04_cht_ref (see README "How to run" for how that reference is obtained).

Programme row B-08 / FIXED-POWER-SOURCE-SPEC.md Sec 7: the prediction is that
the deposit profile and the metal-temperature profile keep their shape and
shift by no more than L_r evaluated at this case's kappa_s = 16.3 W/(m K)
and its own (turbulent) h.
"""

import os
import re
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NX, NY_SOLID, NY_FLUID = 100, 5, 80
L = 0.215
DX = L / NX
KAPPA_S = 16.3
T_S = 0.002


def x_centers():
    return (np.arange(NX) + 0.5) * DX


def latest_time(case_dir):
    times = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            if t > 0:
                times.append((t, d))
        except ValueError:
            pass
    if not times:
        raise RuntimeError(f"No positive time directories under {case_dir}")
    times.sort()
    return times[-1][1]


def cell_index(i, j, nx):
    return i + nx * j


def read_internal_scalar(path):
    with open(path) as f:
        content = f.read()
    m = re.search(
        r'internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(([^)]*)\)',
        content, re.DOTALL,
    )
    if m:
        n = int(m.group(1))
        vals = [float(x) for x in m.group(2).split()]
        assert len(vals) == n, f"{path}: expected {n}, got {len(vals)}"
        return np.array(vals)
    m = re.search(r'internalField\s+uniform\s+([\-0-9.eE+]+)', content)
    if m:
        return np.array([float(m.group(1))])
    raise ValueError(f"Could not parse internalField in {path}")


def read_boundary_value(path, patch_name):
    """Value list on `patch_name` (works for mixed/flux-type BCs that store
    an explicit `value`, e.g. w04_accel's heatedWall). Returns None if the
    patch has no explicit value (e.g. zeroGradient), so the caller falls
    back to the adjacent-cell internal-field row."""
    with open(path) as f:
        content = f.read()
    pat = re.compile(r'\b' + re.escape(patch_name) + r'\s*\{', re.MULTILINE)
    m = pat.search(content)
    if not m:
        raise ValueError(f"Patch '{patch_name}' not found in {path}")
    start = m.end()
    depth = 1
    i = start
    while depth > 0:
        if content[i] == '{':
            depth += 1
        elif content[i] == '}':
            depth -= 1
        i += 1
    block = content[start:i - 1]
    vm = re.search(
        r'value\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(([^)]*)\)',
        block, re.DOTALL,
    )
    if vm:
        n = int(vm.group(1))
        vals = [float(x) for x in vm.group(2).split()]
        assert len(vals) == n
        return np.array(vals)
    vm = re.search(r'value\s+uniform\s+([\-0-9.eE+]+)\s*;', block)
    if vm:
        return np.full(NX, float(vm.group(1)))
    return None


def heatedwall_T(case_dir, t):
    solid_T = os.path.join(case_dir, t, "solid", "T")
    v = read_boundary_value(solid_T, "heatedWall")
    if v is not None:
        return v
    # zeroGradient: adjacent cell, row j=0 (verified in v17 against a
    # written cell-centres field; same single-block-per-region mesh style)
    T = read_internal_scalar(solid_T)
    idx = [cell_index(i, 0, NX) for i in range(NX)]
    return T[idx]


def deposit_profile(case_dir, t):
    st = read_internal_scalar(os.path.join(case_dir, t, "fluid", "scaleThickness"))
    idx = [cell_index(i, 0, NX) for i in range(NX)]
    return st[idx]


def main():
    x = x_centers()

    t_new = latest_time(HERE)
    Tw_new = heatedwall_T(HERE, t_new)
    delta_new = deposit_profile(HERE, t_new)

    ref_dir = os.path.join(HERE, "..", "w04_accel_ref")
    have_ref = os.path.isdir(ref_dir) and len(
        [d for d in os.listdir(ref_dir) if d.replace('.', '', 1).isdigit()]
    ) > 0

    print("=== W-04 fixed power: deposit peak and metal-temperature profile ===")
    print(f"this run: time = {t_new} s")
    ipk = int(np.argmax(delta_new))
    print(f"deposit peak: x = {x[ipk]*1e3:.2f} mm, delta_max = {delta_new[ipk]*1e6:.4f} um")
    print(f"metal T (heatedWall): min = {Tw_new.min()-273.15:.4f} C at x={x[np.argmin(Tw_new)]*1e3:.2f} mm,"
          f" max = {Tw_new.max()-273.15:.4f} C at x={x[np.argmax(Tw_new)]*1e3:.2f} mm")

    if not have_ref:
        print("\nNo w04_accel_ref/ found (read-only copy of the master w04_accel result;"
              " see README \"How to run\"). Shift-against-w04_accel not computed.")
        return

    t_ref = latest_time(ref_dir)
    Tw_ref = heatedwall_T(ref_dir, t_ref)
    delta_ref = deposit_profile(ref_dir, t_ref)
    ipk_ref = int(np.argmax(delta_ref))
    print(f"\nw04_accel reference: time = {t_ref} s")
    print(f"deposit peak: x = {x[ipk_ref]*1e3:.2f} mm, delta_max = {delta_ref[ipk_ref]*1e6:.4f} um")

    shift_mm = abs(x[ipk] - x[ipk_ref]) * 1e3
    corr = np.corrcoef(delta_new, delta_ref)[0, 1]
    print(f"\ndeposit-peak shift: {shift_mm:.3f} mm")
    print(f"profile-shape correlation (Pearson r, deposit thickness): {corr:.5f}")

    # L_r bound: needs a local h; use the case's imposed q'' and the
    # measured (water-side) superheat at the same x as a coarse h estimate,
    # reported as a band because h varies with x in a turbulent case.
    print("\nSee README Results for the L_r bound this shift is judged against"
          " (D2.1: 12-20 mm at kappa_s=16.3 W/(m K), steel/Incoloy h).")


if __name__ == "__main__":
    main()
