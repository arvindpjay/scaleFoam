#!/usr/bin/env python3
"""V-18 Q2 figure: the bare-face drift and what removes it."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import post

CASE = os.path.dirname(os.path.abspath(__file__))
LEGS = [("base60", "wall 60 degC, reset on, 4 threads", "#C62828", "-"),
        ("hot90", "wall 90 degC", "#6A1B9A", "-"),
        ("match30", "wall 30 degC (no mismatch)", "#1565C0", "-"),
        ("noreset", "kineticsWallOnly false", "#2E7D32", "-"),
        ("thread1", "1 PhreeqcRM thread", "#EF6C00", "--"),
        ("interval10", "chemistryInterval 10", "#00838F", "-."),
        ("soln60", "SOLUTION 60 degC, wall 60 degC", "#AD1457", "--"),
        ("soln60w30", "SOLUTION 60 degC, wall 30 degC", "#827717", "--"),
        ("noh2oreset", "waterInventoryReset false", "#000000", ":")]

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))

for name, label, col, ls in LEGS:
    if not os.path.isdir(os.path.join(CASE, "leg_" + name)):
        continue
    ca = post.series(name, "C_Ca", post.WALL)
    c4 = post.series(name, "C_C4", post.WALL)
    om = post.series(name, "Omega", post.WALL)
    t = [p[0] for p in ca]
    axes[0].plot(t, [p[1] / ca[0][1] for p in ca], ls, color=col, label=label)
    axes[1].plot(t, [p[1] / c4[0][1] for p in c4], ls, color=col, label=label)
    # Omega is not written at t = 0; the first written value is the first one
    # PhreeqcRM produced, so drop anything at or below zero.
    tt = [p[0] for p in om if p[1]]
    vv = [p[1] for p in om if p[1]]
    if vv:
        axes[2].plot(tt, vv, ls, color=col, label=label)

axes[0].set_ylabel(r"$c_{\mathrm{Ca}}(t)\,/\,c_{\mathrm{Ca}}(0)$")
axes[0].set_title("(a) calcium at the wall cell")
axes[1].set_ylabel(r"$c_{\mathrm{C}}(t)\,/\,c_{\mathrm{C}}(0)$")
axes[1].set_title("(b) carbon at the wall cell")
axes[2].set_ylabel(r"$\Omega$")
axes[2].set_title("(c) saturation ratio at the wall cell")
for ax in axes:
    ax.set_xlabel("time / s")
    ax.grid(alpha=0.3)
axes[0].legend(fontsize=7.5, loc="lower left")
fig.suptitle("V-18 Q2: the bare-face drift with zero rate and zero diffusivity",
             fontsize=12)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(CASE, "v18_q2_drift." + ext), dpi=150,
                bbox_inches="tight")
print("wrote v18_q2_drift.png and .pdf")
