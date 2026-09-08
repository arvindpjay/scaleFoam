#!/usr/bin/env python3
"""M1-c (Ca=1.5) — full-channel + boundary-zoom plots in the
v10b_laminar_Re367_full_channel_fineFull.png style."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import plot_laminar_v10b_finefull as base

base.ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/M1_sweep")
base.CASE = ("M1-c_Ca1p5", 1.5)
OUT = base.OUT


def main():
    case_name, ca_val = base.CASE
    case = base.ROOT / case_name
    t = base.latest_time(case); t_h = t / 3600.0
    print(f"case: {case.name}   t = {t} s ({t_h:.2f} h)  Ca = {ca_val}")
    r = base.wall_row(case, t)
    print(f"  cells: {len(r['x'])}   x range: "
          f"{r['x'].min()*1000:.2f}–{r['x'].max()*1000:.2f} mm")
    print(f"  peak delta: {r['scale'].max()*1e6:.2f} µm  at x = "
          f"{r['x'][r['scale'].argmax()]*1000:.2f} mm")
    base.plot_full(r, OUT / "v10b_laminar_Re367_full_channel_M1c.png", ca_val, t_h)
    base.plot_zoom(r, OUT / "v10b_laminar_boundary_zoom_M1c.png",     ca_val, t_h)


if __name__ == "__main__":
    main()
