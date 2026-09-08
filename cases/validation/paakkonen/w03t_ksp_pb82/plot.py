#!/usr/bin/env python3
"""
w03t_ksp_pb82 plot.py

Compares the plate-averaged CaCO3 deposition rate under the four-term
Plummer and Busenberg (1982) calcite expression (this case) against the
solver's own three-term line (the control run, an unmodified copy of
w03t_matched_window's physics, endTime shortened to match). Both were run
to the same endTime under the same solver binary; A_r, Ea, n and every
other setting are byte-identical, so the difference isolates the calcite
Ksp expression.

Method matches post_matched_window.py: areal deposit [kg/m2] =
volIntegrate(calciteMoles) * M_CaCO3 / A_wall; rate = areal / (t - t0).

Usage:
    python3 plot.py [--control PATH]

Saves w03t_ksp_pb82.png and .pdf beside this script.
"""

import argparse
import glob
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

M_CACO3 = 0.1000869  # kg/mol
CASE_DIR = os.path.dirname(os.path.abspath(__file__))
# The control run (unmodified w03t_matched_window physics, endTime shortened
# to match) was executed outside version control; its postProcessing output,
# Allrun log and .pqi are archived here for a reproducible default.
DEFAULT_CONTROL = os.path.join(CASE_DIR, "control_reference")


def read_series(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            try:
                out.append((float(parts[0]), float(parts[-1])))
            except (ValueError, IndexError):
                continue
    return out


def find_dat(case_dir, fo_name):
    pat = os.path.join(case_dir, "postProcessing", "**", fo_name, "*", "*.dat")
    files = sorted(glob.glob(pat, recursive=True))
    if not files:
        sys.exit(f"ERROR: no output for '{fo_name}' under {case_dir}")
    return files


def wall_area(case_dir):
    for f in find_dat(case_dir, "wallArea"):
        with open(f) as fh:
            for line in fh:
                if "Area" in line:
                    try:
                        return float(line.split()[-1])
                    except ValueError:
                        pass
    return 2.15e-4


def load_case(case_dir, label):
    area = wall_area(case_dir)
    series = []
    for f in find_dat(case_dir, "calciteIntegral"):
        series.extend(read_series(f))
    series = sorted(set(series))
    t0 = series[0][0]
    ts = [t for t, _ in series]
    areal = [(m * M_CACO3 / area) for _, m in series]
    rate_avg = [(a / (t - t0)) if t > t0 else float("nan")
                for t, a in zip(ts, areal)]
    print(f"{label}: {len(series)} samples, t0={t0:.0f}s, "
          f"final areal={areal[-1]:.4e} kg/m2, "
          f"final avg rate={rate_avg[-1]:.4e} kg/m2s")
    return ts, areal, rate_avg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--control", default=DEFAULT_CONTROL,
                     help="path to the unmodified control run (default: scratch copy used this session)")
    args = ap.parse_args()

    t_v, areal_v, rate_v = load_case(CASE_DIR, "four-term (this case)")
    t_c, areal_c, rate_c = load_case(args.control, "solver three-term (control)")

    ratio = rate_v[-1] / rate_c[-1]
    print(f"\nFinal plate-averaged rate ratio (four-term / solver three-term): {ratio:.4f}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.3))

    ax1.plot(t_c, [a * 1e6 for a in areal_c], "o-", color="#C0392B", ms=3,
             label="solver three-term (control)")
    ax1.plot(t_v, [a * 1e6 for a in areal_v], "s-", color="#1B7837", ms=3,
             label="four-term (this case)")
    ax1.set_xlabel("t (s)")
    ax1.set_ylabel(r"areal deposit (mg/m$^2$)")
    ax1.set_title("(a) cumulative CaCO$_3$ deposit", fontsize=9, loc="left")
    ax1.legend(fontsize=7.5)
    ax1.grid(alpha=0.25, lw=0.5)

    ax2.plot(t_c[1:], [r * 1e6 for r in rate_c[1:]], "o-", color="#C0392B", ms=3,
             label="solver three-term (control)")
    ax2.plot(t_v[1:], [r * 1e6 for r in rate_v[1:]], "s-", color="#1B7837", ms=3,
             label="four-term (this case)")
    ax2.set_xlabel("t (s)")
    ax2.set_ylabel(r"plate-averaged rate, $10^{-6}$ kg/m$^2$s")
    ax2.set_title(f"(b) rate vs time, final ratio {ratio:.3f}x", fontsize=9, loc="left")
    ax2.legend(fontsize=7.5)
    ax2.grid(alpha=0.25, lw=0.5)

    fig.suptitle("w03t_ksp_pb82: calcite $K_{sp}$ expression, anchor rate comparison (B-05)",
                 fontsize=9.5, y=1.03)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        out = os.path.join(CASE_DIR, f"w03t_ksp_pb82.{ext}")
        fig.savefig(out, dpi=150, bbox_inches="tight")
        print(f"wrote: {out}")


if __name__ == "__main__":
    main()
