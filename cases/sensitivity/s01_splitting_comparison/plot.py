#!/usr/bin/env python3
"""S-01: Comparative plots for SNIA vs Strang at various N_couple."""

import re
import os
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

# Configuration definitions
configs = [
    {"tag": "snia_n01",    "label": "SNIA\nN=1",    "splitting": "SNIA",   "N": 1},
    {"tag": "strang_n01",  "label": "Strang\nN=1",  "splitting": "Strang", "N": 1},
    {"tag": "snia_n10",    "label": "SNIA\nN=10",   "splitting": "SNIA",   "N": 10},
    {"tag": "strang_n10",  "label": "Strang\nN=10", "splitting": "Strang", "N": 10},
]

def parse_log(logfile):
    """Extract scale thickness, Ca removal, and wall clock from solver log."""
    result = {"scale_nm": None, "ca_mean": None, "clock_s": None}

    if not os.path.exists(logfile):
        return result

    with open(logfile) as f:
        lines = f.readlines()

    # Find last scaleThickness line
    for line in reversed(lines):
        if "scaleThickness" in line:
            m = re.search(r'\[.*?,\s*([\d.e+-]+)\]', line)
            if m:
                result["scale_nm"] = float(m.group(1)) * 1e9
            break

    # Find last ExecutionTime
    for line in reversed(lines):
        if "ClockTime" in line:
            m = re.search(r'ClockTime\s*=\s*([\d.]+)', line)
            if m:
                result["clock_s"] = float(m.group(1))
            break

    # Find Ca removal: look for species summary or compute from last Ca values
    # Parse from log: "C_Ca: min/max = ..."
    ca_values = []
    for line in lines:
        m = re.search(r'C_Ca.*?min.*?=\s*([\d.e+-]+).*?max.*?=\s*([\d.e+-]+)', line)
        if m:
            ca_values.append((float(m.group(1)), float(m.group(2))))

    # Alternative: look for Ca consumption percentage in post output
    for line in reversed(lines):
        if "Ca consumed" in line or "Ca removed" in line:
            m = re.search(r'([\d.]+)%', line)
            if m:
                result["ca_pct"] = float(m.group(1))
            break

    return result


def main():
    results = []

    for cfg in configs:
        logfile = f"results_{cfg['tag']}/log.scaleFoam_{cfg['tag']}"
        data = parse_log(logfile)
        data["tag"] = cfg["tag"]
        data["label"] = cfg["label"]
        data["splitting"] = cfg["splitting"]
        data["N"] = cfg["N"]
        results.append(data)

    # Check we have data
    valid = [r for r in results if r["scale_nm"] is not None]
    if not valid:
        print("S-01: No results found. Run ./Allrun first.")
        return

    # Baseline (SNIA N=1)
    baseline = next((r for r in results if r["tag"] == "snia_n01"), None)
    baseline_scale = baseline["scale_nm"] if baseline and baseline["scale_nm"] else 1.0

    # Compute errors
    for r in results:
        if r["scale_nm"] is not None and baseline_scale > 0:
            r["error_pct"] = abs(r["scale_nm"] - baseline_scale) / baseline_scale * 100
        else:
            r["error_pct"] = None

    # Write summary CSV
    with open("s01_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["tag", "splitting", "N_couple", "scale_nm", "clock_s", "error_pct"])
        for r in results:
            w.writerow([
                r["tag"], r["splitting"], r["N"],
                f"{r['scale_nm']:.1f}" if r["scale_nm"] else "N/A",
                f"{r['clock_s']:.0f}" if r["clock_s"] else "N/A",
                f"{r['error_pct']:.2f}" if r["error_pct"] is not None else "N/A",
            ])
    print("Saved: s01_summary.csv")

    # --- Plot ---
    fig, axes = plt.subplots(1, 3, figsize=(14, 5))

    labels = [r["label"] for r in results]
    x = np.arange(len(results))
    colors = ["#2196F3" if r["splitting"] == "SNIA" else "#FF9800" for r in results]

    # Panel 1: Scale thickness
    ax = axes[0]
    vals = [r["scale_nm"] if r["scale_nm"] else 0 for r in results]
    bars = ax.bar(x, vals, color=colors, edgecolor="black", linewidth=0.5)
    ax.set_ylabel("Peak scale thickness (nm)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_title("Scale Thickness")
    # Add value labels
    for bar, val in zip(bars, vals):
        if val > 0:
            ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 2,
                    f"{val:.0f}", ha="center", va="bottom", fontsize=8)

    # Panel 2: Wall clock time
    ax = axes[1]
    vals = [r["clock_s"] if r["clock_s"] else 0 for r in results]
    bars = ax.bar(x, vals, color=colors, edgecolor="black", linewidth=0.5)
    ax.set_ylabel("Wall clock time (s)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_title("Computation Time")
    for bar, val in zip(bars, vals):
        if val > 0:
            ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
                    f"{val:.0f}", ha="center", va="bottom", fontsize=8)

    # Panel 3: Error vs baseline
    ax = axes[2]
    vals = [r["error_pct"] if r["error_pct"] is not None else 0 for r in results]
    bars = ax.bar(x, vals, color=colors, edgecolor="black", linewidth=0.5)
    ax.set_ylabel("Error vs baseline (%)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_title("Scale Thickness Error")
    for bar, val in zip(bars, vals):
        if val > 0:
            ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.05,
                    f"{val:.1f}%", ha="center", va="bottom", fontsize=8)

    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor="#2196F3", label="SNIA"),
                       Patch(facecolor="#FF9800", label="Strang")]
    fig.legend(handles=legend_elements, loc="upper right", fontsize=10)

    fig.suptitle("S-01: SNIA vs Strang Operator Splitting Comparison", fontsize=13, y=1.02)
    plt.tight_layout()
    plt.savefig("s01_comparison.png", dpi=150, bbox_inches="tight")
    print("Saved: s01_comparison.png")


if __name__ == "__main__":
    main()
