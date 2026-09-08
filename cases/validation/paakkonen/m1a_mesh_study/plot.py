#!/usr/bin/env python3
"""
M1a mesh study figures.

Three panels:
  (a) plate-averaged deposition rate against the first cell height, with the
      Richardson extrapolation drawn only when the family is in the
      asymptotic range;
  (b) the wall-row local deposit profile at every mesh level;
  (c) the chemistry-depth line at level 2, with the reactive-zone cell count
      annotated at each point.

Reads results.csv and profiles.csv, which post.py writes.  Saves
m1a_mesh_study.png and m1a_mesh_study.pdf beside this script.
"""

import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
MESH_LEVELS = ["level1", "level2", "level3", "level4"]
DEPTH_LINE = [("depth_34um", 34.16), ("depth_57um", 57.0),
              ("level2", 114.0), ("depth_228um", 228.0)]
ZONE_CELLS = {"depth_34um": 2, "depth_57um": 3, "level2": 5,
              "depth_228um": 8}


def load(name):
    path = os.path.join(HERE, name)
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        return {r["case"]: r for r in csv.DictReader(fh)}


def load_profiles():
    path = os.path.join(HERE, "profiles.csv")
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out.setdefault(r["case"], ([], []))
            out[r["case"]][0].append(float(r["x_m"]) * 1e3)
            out[r["case"]][1].append(float(r["areal_deposit_kg_m2"]))
    return out


def num(row, key):
    try:
        return float(row[key])
    except (KeyError, ValueError, TypeError):
        return None


def observed_order(h, f):
    e21, e32 = f[1] - f[0], f[2] - f[1]
    if e21 == 0 or e32 == 0:
        return None
    r21, r32 = h[1] / h[0], h[2] / h[1]
    s = 1.0 if e32 / e21 > 0 else -1.0
    p = 2.0
    for _ in range(500):
        try:
            q = math.log((r21 ** p - s) / (r32 ** p - s))
            pn = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        except (ValueError, ZeroDivisionError):
            return None
        if abs(pn - p) < 1e-12:
            return pn
        p = 0.5 * (p + pn)
    return p


def main():
    res = load("results.csv")
    profiles = load_profiles()

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    # ---- (a) rate against first cell height -------------------------------
    ax = axes[0]
    hs, rs, labels = [], [], []
    for c in MESH_LEVELS:
        r = res.get(c)
        if not r or num(r, "rate") is None:
            continue
        hs.append(num(r, "dy1") * 1e6)
        rs.append(num(r, "rate") * 1e9)
        labels.append(c.replace("level", "L"))
    if hs:
        ax.plot(hs, rs, "o-", color="#1f4e79", lw=1.6, ms=7,
                label="plate-averaged rate")
        for x, y, t in zip(hs, rs, labels):
            ax.annotate(t, (x, y), textcoords="offset points",
                        xytext=(6, 6), fontsize=8)
    if len(hs) >= 3:
        order = sorted(range(len(hs)), key=lambda i: hs[i])
        h3 = [hs[i] for i in order[:3]]
        f3 = [rs[i] for i in order[:3]]
        p = observed_order(h3, f3)
        if p is not None and 1.0 <= p <= 2.0:
            r21 = h3[1] / h3[0]
            fext = f3[0] + (f3[0] - f3[1]) / (r21 ** p - 1.0)
            ax.axhline(fext, color="#b03060", ls="--", lw=1.2,
                       label=f"Richardson, p = {p:.2f}")
        elif p is not None:
            ax.set_title(f"(a) observed order {p:.2f}, outside 1 to 2",
                         fontsize=10)
    ax.set_xscale("log")
    ax.set_xlabel(r"first cell height $\Delta y_1$  [$\mu$m]")
    ax.set_ylabel(r"plate-averaged rate  [$10^{-9}$ kg m$^{-2}$ s$^{-1}$]")
    if not ax.get_title():
        ax.set_title("(a) mesh convergence of the plate-averaged rate",
                     fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    # ---- (b) wall-row profiles -------------------------------------------
    ax = axes[1]
    colours = ["#8c8c8c", "#1f4e79", "#2e8b57", "#b03060"]
    for c, col in zip(MESH_LEVELS, colours):
        if c not in profiles:
            continue
        x, g = profiles[c]
        r = res.get(c, {})
        dy = num(r, "dy1")
        lbl = (f"{c.replace('level','L')}"
               + (f", $\\Delta y_1$ = {dy*1e6:.1f} $\\mu$m" if dy else ""))
        ax.plot(x, [v * 1e6 for v in g], color=col, lw=1.5, label=lbl)
    ax.set_xlabel("axial position  [mm]")
    ax.set_ylabel(r"local areal deposit over the window"
                  "\n"
                  r"[mg m$^{-2}$]")
    ax.set_title("(b) wall-row deposit profile", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    # ---- (c) chemistry-depth line ----------------------------------------
    ax = axes[2]
    base = num(res.get("level2", {}), "rate")
    ds, rr = [], []
    for c, dep in DEPTH_LINE:
        r = res.get(c)
        if not r or num(r, "rate") is None or not base:
            continue
        dev = (num(r, "rate") / base - 1.0) * 1e6      # parts per million
        ds.append(dep)
        rr.append(dev)
        ax.annotate(f"{ZONE_CELLS[c]} cells", (dep, dev),
                    textcoords="offset points", xytext=(6, -12), fontsize=8)
    if ds:
        ax.plot(ds, rr, "s-", color="#2e8b57", lw=1.6, ms=7)
        ax.axhline(0.0, color="#8c8c8c", lw=0.8)
        ax.set_ylim(min(rr) - 4, max(rr) + 4)
    ax.axvline(114.0, color="#1f4e79", ls=":", lw=1.2,
               label=r"114 $\mu$m, the calibrated depth")
    ax.axvline(2 * 17.0824, color="#b03060", ls="--", lw=1.2,
               label=r"$2\Delta y_1$")
    ax.set_xscale("log")
    ax.set_xlabel(r"chemistryDepth  [$\mu$m]")
    ax.set_ylabel("departure of the plate-averaged rate\n"
                  "from the 114 $\\mu$m value  [parts per million]")
    ax.set_title("(c) reactive-zone depth line at level 2", fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"m1a_mesh_study.{ext}"), dpi=160)
    print("wrote m1a_mesh_study.png and m1a_mesh_study.pdf")


if __name__ == "__main__":
    main()
