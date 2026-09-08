#!/usr/bin/env python3
"""F-18 verification 1: the gypsum and anhydrite saturation of the test water.

    python3 plot.py

Writes si_gypsum.png and .pdf beside this file, from si_gypsum_residuals.csv.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    rows = list(csv.DictReader(
        ln for ln in open(os.path.join(HERE, "si_gypsum_residuals.csv"))
        if not ln.startswith("#")))
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.0))

    for db, col in (("pitzer", "#1f77b4"), ("phreeqc", "#d62728")):
        r = [x for x in rows if x["database"] == db
             and float(x["pressure_atm"]) > 2]
        T = np.array([float(x["T_C"]) for x in r])
        ax[0].plot(T, [float(x["SI_gypsum"]) for x in r], "o-", color=col,
                   label=f"{db}.dat, gypsum")
        ax[0].plot(T, [float(x["SI_anhydrite"]) for x in r], "s--", color=col,
                   label=f"{db}.dat, anhydrite")
        ax[1].plot(T, [float(x["I"]) for x in r], "o-", color=col,
                   label=f"{db}.dat")
        r1 = [x for x in rows if x["database"] == db
              and float(x["pressure_atm"]) < 2]
        T1 = np.array([float(x["T_C"]) for x in r1])
        ax[2].semilogy(T1, [abs(float(x["residual_gypsum"])) + 1e-16
                            for x in r1], "o-", color=col,
                       label=f"{db}.dat, gypsum, 1 atm")
        ax[2].semilogy(T1, [abs(float(x["residual_anhydrite"])) + 1e-16
                            for x in r1], "s--", color=col,
                       label=f"{db}.dat, anhydrite, 1 atm")

    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].set_xlabel("temperature (C)")
    ax[0].set_ylabel("saturation index")
    ax[0].set_title("(a) gypsum and anhydrite, 3400 ppm CaSO$_4$, 653 kPa")
    ax[0].legend(fontsize=7)
    ax[0].grid(alpha=0.3)

    ax[1].axhline(0.1, color="k", ls=":", lw=1.0)
    ax[1].text(30, 0.103, "0.1 mol/kgw", fontsize=7)
    ax[1].set_xlabel("temperature (C)")
    ax[1].set_ylabel("ionic strength (mol/kgw)")
    ax[1].set_title("(b) the ionic strength that chooses the database")
    ax[1].legend(fontsize=7)
    ax[1].grid(alpha=0.3)

    ax[2].axhline(1e-6, color="k", ls=":", lw=1.0)
    ax[2].text(30, 1.3e-6, "acceptance, 1e-6", fontsize=7)
    ax[2].set_xlabel("temperature (C)")
    ax[2].set_ylabel("|log K returned - database line|")
    ax[2].set_title("(c) the saturation index against the database line")
    ax[2].legend(fontsize=7)
    ax[2].grid(alpha=0.3, which="both")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(HERE, f"si_gypsum.{ext}"), dpi=150)
    print("wrote si_gypsum.png and .pdf")


if __name__ == "__main__":
    main()
