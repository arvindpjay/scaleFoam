#!/usr/bin/env python3
"""W-04: the deposit and the temperatures it drives, on whatever basis the run
declared.

Reads the deposit basis from the run's own
constant/fluid/speciesProperties, then reports, at the wall row of the coupled
patch and at the face where the deposit is thickest:

  * the deposit thickness at each write time,
  * the water-side (deposit-surface) and metal-side interface temperatures,
  * their difference against the fixed-flux closed form q'' * delta / kappa_eff,
  * the growth rate between writes and the change in it, which is the
    self-acceleration the case was built to measure.

The summary window starts at the first production write, 21,600 s by default,
because the 5 s write is the flow-development endpoint and the wall is still
warming through it.  Pass a second argument to move the window start.

Usage:  python3 basis_compare.py [case_dir] [window_start_s]
"""
import os
import re
import sys

import numpy as np

QPP = 49000.0        # W/m2 imposed on the heater's outer face
DX = 2.15            # mm, axial cell size (100 cells over 215 mm)
NWALL = 100          # cells in the wall row


def _basis(key, default, case):
    path = os.path.join(case, 'constant/fluid/speciesProperties')
    try:
        t = open(path).read()
    except OSError:
        return default
    m = re.search(rf'^\s*{key}\s+([-\d.eE+]+)\s*;', t, re.M)
    return float(m.group(1)) if m else default


def rd(p):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\((.*?)\n\)',
                  t, re.S)
    if m:
        return np.array([float(x) for x in m.group(1).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    return np.full(1, float(m.group(1)))


def patchvals(p, name):
    t = open(p).read()
    m = re.search(rf'\n    {name}\n    \{{(.*?)\n    \}}', t, re.S)
    if not m:
        return None
    b = m.group(1)
    v = re.search(r'\n        value\s+nonuniform\s+List<scalar>\s*\d*\s*\((.*?)\)',
                  b, re.S)
    if v:
        return np.array([float(x) for x in v.group(1).split()])
    v = re.search(r'\n        value\s+uniform\s+([-\d.eE+]+)\s*;', b)
    return np.full(1, float(v.group(1))) if v else None


def main():
    case = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(
        os.path.abspath(__file__))
    t_start = float(sys.argv[2]) if len(sys.argv) > 2 else 21600.0
    eps = _basis('depositPorosity', 0.0, case)
    ks = _basis('kappaScale', 2.19, case)
    kw = _basis('kappaWater', 0.66, case)
    vm = _basis('molarVolume', 36.93e-6, case)
    keff = eps*kw + (1.0 - eps)*ks
    print(f"deposit basis: eps = {eps:g}, kappa_s = {ks:g}, kappa_w = {kw:g}")
    print(f"  kappa_eff = {keff:.6g} W/(m K)   V_m/(1-eps) = {vm/(1-eps):.6e} m3/mol")

    ts = sorted(float(d) for d in os.listdir(case)
                if re.fullmatch(r'\d+', d) and float(d) > 0
                and os.path.exists(os.path.join(case, d, 'fluid/scaleThickness')))
    if not ts:
        print("no written time directories with a deposit field"); return 1

    print(f"\n{'t (s)':>8} {'t (h)':>6} {'delta (um)':>11} {'cell':>5} {'x (mm)':>7} "
          f"{'T water (C)':>12} {'T metal (C)':>12} {'drop (K)':>9} "
          f"{'q d/keff (K)':>13} {'ratio':>7}")
    rows = []
    for t in ts:
        d = os.path.join(case, f"{t:g}")
        s = rd(f'{d}/fluid/scaleThickness')[:NWALL]
        i = int(np.argmax(s))
        Tf = patchvals(f'{d}/fluid/T', 'fluid_to_solid')
        Tsol = patchvals(f'{d}/solid/T', 'solid_to_fluid')
        if Tf is None or Tsol is None:
            continue
        drop = Tsol[i] - Tf[i]
        pred = QPP*s[i]/keff
        print(f"{t:8.0f} {t/3600:6.1f} {s[i]*1e6:11.4f} {i:5d} {(i+0.5)*DX:7.2f} "
              f"{Tf[i]-273.15:12.4f} {Tsol[i]-273.15:12.4f} {drop:9.4f} "
              f"{pred:13.4f} {drop/pred if pred else float('nan'):7.4f}")
        rows.append((t, s[i], Tf[i], Tsol[i]))

    win = [r for r in rows if r[0] >= t_start]
    print(f"\ngrowth between writes (summary window starts at {t_start:.0f} s):")
    # Windows shorter than an hour are the endTime remainder (the case ends at
    # 86,405 s), not a growth window, and are reported but not compared.
    g = []
    for a, b in zip(win[:-1], win[1:]):
        r = (b[1] - a[1])*1e6/((b[0] - a[0])/86400.0)
        short = (b[0] - a[0]) < 3600.0
        if not short:
            g.append(r)
        print(f"  {a[0]:.0f} -> {b[0]:.0f} s : {r:.4f} um/day"
              f"{'   (short window, not compared)' if short else ''}")
    if len(g) >= 2:
        print(f"\nrate change, last window against first: "
              f"{100*(g[-1]/g[0] - 1):+.4f} %")
    # Report the rise over the growth windows only, so the endTime remainder
    # write does not enter.
    end = win[-2] if (win[-1][0] - win[-2][0]) < 3600.0 and len(win) > 2 else win[-1]
    print(f"metal-side rise across the window "
          f"({win[0][0]:.0f} -> {end[0]:.0f} s): {end[3] - win[0][3]:+.4f} K")
    print(f"water-side rise across the window "
          f"({win[0][0]:.0f} -> {end[0]:.0f} s): {end[2] - win[0][2]:+.4f} K")

    st = rd(os.path.join(case, f"{ts[-1]:g}", 'fluid/scaleThickness'))[:NWALL]
    Tf = patchvals(os.path.join(case, f"{ts[-1]:g}", 'fluid/T'), 'fluid_to_solid')
    print(f"\nat the last write: deposit peak at x = "
          f"{(int(np.argmax(st))+0.5)*DX:.2f} mm, water-side temperature peak at "
          f"x = {(int(np.argmax(Tf))+0.5)*DX:.2f} mm, "
          f"{Tf.max()-273.15:.4f} C")
    return 0


if __name__ == '__main__':
    sys.exit(main())
