#!/usr/bin/env python3
"""S-02: Chemistry interval sensitivity plots."""

import re
import os
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# Configuration definitions
configs = [
    {"tag": "n01", "N": 1},
    {"tag": "n05", "N": 5},
    {"tag": "n10", "N": 10},
    {"tag": "n25", "N": 25},
    {"tag": "n50", "N": 50},
]

DT = 0.02       # flow timestep (s)
TAU_RXN = 0.3   # approximate reaction timescale for boosted V-08 kinetics (s)


def parse_log(logfile):
    """Extract scale thickness and wall clock from solver log."""
    result = {"scale_nm": None, "clock_s": None}

    if not os.path.exists(logfile):
        return result

    with open(logfile) as f:
        lines = f.readlines()

    for line in reversed(lines):
        if "scaleThickness" in line and result["scale_nm"] is None:
            m = re.search(r'\[.*?,\s*([\d.e+-]+)\]', line)
            if m:
                result["scale_nm"] = float(m.group(1)) * 1e9

    for line in reversed(lines):
        if "ClockTime" in line and result["clock_s"] is None:
            m = re.search(r'ClockTime\s*=\s*([\d.]+)', line)
            if m:
                result["clock_s"] = float(m.group(1))

    return result


def main():
    results = []

    for cfg in configs:
        logfile = f"results_{cfg['tag']}/log.scaleFoam_{cfg['tag']}"
        data = parse_log(logfile)
        data["tag"] = cfg["tag"]
        data["N"] = cfg["N"]
        data["Da_c"] = cfg["N"] * DT / TAU_RXN
        results.append(data)

    valid = [r for r in results if r["scale_nm"] is not None]
    if not valid:
        print("S-02: No results found. Run ./Allrun first.")
        return

    # Baseline
    baseline = next((r for r in results if r["N"] == 1), None)
    baseline_scale = baseline["scale_nm"] if baseline and baseline["scale_nm"] else 1.0
    baseline_clock = baseline["clock_s"] if baseline and baseline["clock_s"] else 1.0

    for r in results:
        if r["scale_nm"] is not None:
            r["error_pct"] = abs(r["scale_nm"] - baseline_scale) / baseline_scale * 100
        else:
            r["error_pct"] = None
        if r["clock_s"] is not None and baseline_clock > 0:
            r["speedup"] = baseline_clock / r["clock_s"]
        else:
            r["speedup"] = None

    # Write summary CSV
    with open("s02_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["N_couple", "Da_c", "scale_nm", "error_pct", "clock_s", "speedup"])
        for r in results:
            w.writerow([
                r["N"],
                f"{r['Da_c']:.3f}",
                f"{r['scale_nm']:.1f}" if r["scale_nm"] else "N/A",
                f"{r['error_pct']:.2f}" if r["error_pct"] is not None else "N/A",
                f"{r['clock_s']:.0f}" if r["clock_s"] else "N/A",
                f"{r['speedup']:.1f}x" if r["speedup"] else "N/A",
            ])
    print("Saved: s02_summary.csv")

    # --- 4-panel plot ---
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    N_vals = [r["N"] for r in results]

    # Panel 1: Scale thickness vs N
    ax = axes[0, 0]
    vals = [r["scale_nm"] if r["scale_nm"] else 0 for r in results]
    ax.plot(N_vals, vals, 'o-', color="#2196F3", markersize=8, linewidth=2)
    ax.axhline(y=baseline_scale, color="gray", linestyle="--", alpha=0.5,
               label=f"Baseline: {baseline_scale:.0f} nm")
    ax.set_xlabel("$N_{couple}$")
    ax.set_ylabel("Peak scale thickness (nm)")
    ax.set_title("Scale Thickness vs Chemistry Interval")
    ax.legend()
    ax.set_xscale("log")
    ax.set_xticks(N_vals)
    ax.set_xticklabels([str(n) for n in N_vals])

    # Panel 2: Error vs N (and Da_c on top axis)
    ax = axes[0, 1]
    vals = [r["error_pct"] if r["error_pct"] is not None else 0 for r in results]
    ax.plot(N_vals, vals, 's-', color="#F44336", markersize=8, linewidth=2)
    ax.axhline(y=5.0, color="orange", linestyle="--", alpha=0.7, label="5% threshold")
    ax.set_xlabel("$N_{couple}$")
    ax.set_ylabel("Error vs baseline (%)")
    ax.set_title("Accuracy vs Chemistry Interval")
    ax.legend()
    ax.set_xscale("log")
    ax.set_xticks(N_vals)
    ax.set_xticklabels([str(n) for n in N_vals])

    # Add Da_c on top axis
    ax2 = ax.twiny()
    ax2.set_xscale("log")
    ax2.set_xlim(ax.get_xlim())
    da_ticks = [r["Da_c"] for r in results]
    ax2.set_xticks(N_vals)
    ax2.set_xticklabels([f"{d:.2f}" for d in da_ticks], fontsize=8)
    ax2.set_xlabel("$Da_c = N \\Delta t / \\tau_{rxn}$", fontsize=9)

    # Panel 3: Wall clock time vs N
    ax = axes[1, 0]
    vals = [r["clock_s"] if r["clock_s"] else 0 for r in results]
    ax.plot(N_vals, vals, 'D-', color="#4CAF50", markersize=8, linewidth=2)
    ax.set_xlabel("$N_{couple}$")
    ax.set_ylabel("Wall clock time (s)")
    ax.set_title("Computation Time vs Chemistry Interval")
    ax.set_xscale("log")
    ax.set_xticks(N_vals)
    ax.set_xticklabels([str(n) for n in N_vals])

    # Panel 4: Speedup vs N
    ax = axes[1, 1]
    vals = [r["speedup"] if r["speedup"] else 0 for r in results]
    ax.plot(N_vals, vals, '^-', color="#9C27B0", markersize=8, linewidth=2)
    ax.set_xlabel("$N_{couple}$")
    ax.set_ylabel("Speedup factor")
    ax.set_title("Speedup vs Chemistry Interval")
    ax.set_xscale("log")
    ax.set_xticks(N_vals)
    ax.set_xticklabels([str(n) for n in N_vals])

    fig.suptitle("S-02: Chemistry Interval Sensitivity (V-08 Boosted Kinetics)",
                 fontsize=13, y=1.01)
    plt.tight_layout()
    plt.savefig("s02_sensitivity.png", dpi=150, bbox_inches="tight")
    print("Saved: s02_sensitivity.png")


if __name__ == "__main__":
    main()
