#!/usr/bin/env python3
"""V-18 Q3 figure: the near-wall calcium and Omega with and without the reset."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import post

CASE = os.path.dirname(os.path.abspath(__file__))
t1 = post.times("on")[-1]
ROWS = post.ROWS[:8]
ys = [y for y, _ in ROWS]

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
for leg, col, lab in (("on", "#C62828", "waterInventoryReset true"),
                      ("off", "#1565C0", "waterInventoryReset false")):
    for ax, name, ylab in ((axes[0], "C_Ca", r"$c_{\mathrm{Ca}}$ / mol m$^{-3}$"),
                           (axes[1], "Omega", r"$\Omega$"),
                           (axes[2], "T", r"$T$ / K")):
        v = post.field(leg, t1, name)
        prof = [sum(v[i] for i in idx) / len(idx) for _, idx in ROWS]
        # Omega is written only inside the chemistry zone; outside it the field
        # keeps its construction value and means nothing.
        xs = [y * 1e6 for y in ys]
        if name == "Omega":
            keep = [k for k, p in enumerate(prof) if p > 0]
            xs = [xs[k] for k in keep]
            prof = [prof[k] for k in keep]
        ax.plot(xs, prof, "o-", color=col, label=lab)
        ax.set_xlabel(r"cell-centre height above the wall / $\mu$m")
        ax.set_ylabel(ylab)
        ax.grid(alpha=0.3)
axes[0].legend(fontsize=8)
axes[0].set_title("(a) calcium")
axes[1].set_title(r"(b) saturation ratio, chemistry zone only")
axes[2].set_title("(c) temperature")
span = float(post.times("on")[-1]) - float(post.times("on")[0])
fig.suptitle(f"V-18 Q3: the calibration anchor after {span:.0f} further seconds, "
             "with and without the H2O inventory reset", fontsize=11)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(CASE, "v18_q3_anchor." + ext), dpi=150,
                bbox_inches="tight")
print("wrote v18_q3_anchor.png and .pdf")
