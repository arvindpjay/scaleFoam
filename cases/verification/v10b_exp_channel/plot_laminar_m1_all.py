#!/usr/bin/env python3
"""Full-channel + boundary-zoom plots for every completed M1 case,
in the v10b_laminar_Re367_full_channel_M1c.png style."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import plot_laminar_v10b_finefull as base

base.ROOT = Path("/home/andam/scaleFoam/cases/verification/v10b_exp_channel/matrix/M1_sweep")
OUT = base.OUT

CASES = [
    ("M1-0_crit",  3.5),
    ("M1-a_Re200", 3.5),
    ("M1-c_Ca1p5", 1.5),
    ("M1-d_Ca2p5", 2.5),
    ("M1-e_q39",   3.5),
]


def plot_one(tag, ca_val):
    case = base.ROOT / tag
    if not case.exists():
        print(f"{tag}: missing"); return
    t = base.latest_time(case); t_h = t / 3600.0
    if t < 1:
        print(f"{tag}: no usable snapshot yet (t={t})"); return
    r = base.wall_row(case, t)
    print(f"{tag:<14s} t={t}s ({t_h:.2f} h)  peak δ={r['scale'].max()*1e6:.2f} µm "
          f"at x={r['x'][r['scale'].argmax()]*1000:.2f} mm")
    full_out = OUT / f"v10b_laminar_full_channel_{tag}.png"
    zoom_out = OUT / f"v10b_laminar_boundary_zoom_{tag}.png"
    base.plot_full(r, full_out, ca_val, t_h)
    base.plot_zoom(r, zoom_out, ca_val, t_h)


def main():
    for tag, ca in CASES:
        plot_one(tag, ca)


if __name__ == "__main__":
    main()
