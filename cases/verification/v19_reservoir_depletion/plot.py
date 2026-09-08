#!/usr/bin/env python3
"""V-19 figure: the depletion against its closed form, and the circuit ledger."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from post import read_balance, SPECIES

PAR = dict(
    line.split()[0:2] for line in open(".params") if line.strip()
)
VRES = float(PAR["VRES"])
CA0 = float(PAR["CA0"])
SUB = 25                      # marker subsampling; every row is a chemistry step

K, VEFF, TAU, VEFF_C4 = np.loadtxt(".probe")
TAUM = (VRES + VEFF)/(2*K)
CINF = CA0/2.0

fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.2))

# --- panel 1: pass D against the closed form -------------------------------
t, b = read_balance("pass_D/conservationCheck_fluid.dat")
c = b["C_Ca"]["res"]/VRES
tt = np.linspace(0, t[-1], 400)
ax[0].plot(tt, c[0]*np.exp(-(tt - t[0])/TAU), "-", color="0.4", lw=1.6,
           label=r"$c_0\,e^{-t/\tau}$, $\tau$ from the probe pass")
ax[0].plot(t[::SUB], c[::SUB], "o", ms=4.5, mfc="none", color="C0",
           label="solver")
ax[0].set_xlabel("time (s)")
ax[0].set_ylabel(r"reservoir calcium (mol m$^{-3}$)")
ax[0].set_title(f"no make-up: tau = {TAU:.1f} s")
ax[0].legend(frameon=False, fontsize=9)
ax[0].grid(alpha=0.3)

# --- panel 2: pass M, make-up ----------------------------------------------
tm, bm = read_balance("pass_M/conservationCheck_fluid.dat")
cm = bm["C_Ca"]["res"]/VRES
ttm = np.linspace(0, tm[-1], 400)
ax[1].plot(ttm, CINF + (cm[0] - CINF)*np.exp(-(ttm - tm[0])/TAUM), "-", color="0.4",
           lw=1.6, label=r"$c_\infty+(c_0-c_\infty)e^{-t/\tau'}$")
ax[1].plot(tm[::SUB], cm[::SUB], "s", ms=4.5, mfc="none", color="C1",
           label="solver")
ax[1].axhline(CINF, ls=":", color="0.6", lw=1.0)
ax[1].text(tm[-1]*0.55, CINF*1.02, r"$c_\infty=Qc_{mk}/(K+Q)$", fontsize=9,
           color="0.4")
ax[1].set_xlabel("time (s)")
ax[1].set_ylabel(r"reservoir calcium (mol m$^{-3}$)")
ax[1].set_title(f"make-up at Q = K: tau' = {TAUM:.1f} s")
ax[1].legend(frameon=False, fontsize=9)
ax[1].grid(alpha=0.3)

# --- panel 3: the circuit ledger -------------------------------------------
for name, path, mk in (("D", "pass_D", "o"), ("M", "pass_M", "s")):
    tp, bp = read_balance(f"{path}/conservationCheck_fluid.dat")
    for s, col in zip(SPECIES, ["C0", "C1", "C2", "C3"]):
        tot0 = bp[s]["res"][0] + bp[s]["fluid"][0] + bp[s]["dep"][0]
        rel = np.abs(bp[s]["resid"])/abs(tot0)
        ax[2].semilogy(tp[::SUB], np.maximum(rel[::SUB], 1e-20), mk, ms=3,
                       mfc="none", color=col, label=f"{s}, pass {name}")
ax[2].axhline(1e-10, ls="--", color="0.5", lw=1.0)
ax[2].text(0.02, 1.3e-10, "acceptance 1e-10", transform=ax[2].get_yaxis_transform(),
           fontsize=8, color="0.4")
ax[2].set_xlabel("time (s)")
ax[2].set_ylabel(r"$|N_{res}+N_{fluid}+N_{dep}-N_{mk}+N_{bl}-N_{tot}(0)| / N_{tot}(0)$")
ax[2].set_title("circuit ledger residual")
ax[2].legend(frameon=False, fontsize=7, ncol=2)
ax[2].grid(alpha=0.3, which="both")

fig.tight_layout()
fig.savefig("v19_reservoir_depletion.png", dpi=160)
fig.savefig("v19_reservoir_depletion.pdf")
print("wrote v19_reservoir_depletion.png and .pdf")
