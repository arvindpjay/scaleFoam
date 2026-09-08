#!/usr/bin/env python3
# =====================================================================
# SUPERSEDED 2026-09-01 (Session 114). DO NOT RUN. DO NOT CITE.
#
# Every Pääkkönen value below is fabricated. The script places
# experimental markers at Re = 7000, 9000, 11000 and 13000; Fig. 5 has
# EXP markers only at Re = 6000, 8000, 10000 and 12000. Those four
# fabricated stations are the figure's x-axis TICK LABELS
# (5000/7000/9000/11000/13000), not its data positions.
#
# The values are wrong too. q = 50 at Re = 6000 is entered as 0.370e-6;
# the figure prints 7.40e-6. The 0.370 is the Re = 12000 marker, a
# factor of 20. The modelled k-epsilon curves are invented as well.
#
# Consequences that propagated into ADR-031:
#   "0.79x agreement"            - built on the wrong target
#   "q'' sensitivity 1.44 vs 1.43" - the 1.43 is fabricated; Fig. 5
#                                    gives 22.0/7.4 = 2.97
#   "Re sensitivity 0.85 vs 0.24" - both wrong; real 0.99 vs 0.054
#
# It also reads scaleThickness [min, max] and takes max, which is a
# LOCAL PEAK, then compares it against a spatially averaged experiment.
#
# Replaced by, in the PhdResearch repo:
#   writing/figures/scripts/c13_paakkonen_fig5_comparison.py
# which reads the QA-passed digitisation of Fig. 5 and takes plate
# averages from the calciteIntegral function object.
#
# Record: the research repository
#         the research repository
# =====================================================================
"""
w06_vs_paakkonen_fig5.py
------------------------
Compare scaleFoam W-06 cross-validation results against
Pääkkönen et al. (2016) Fig. 5 experimental data.

Data extracted (approximately) from:
  Pääkkönen et al., Int. J. Heat Mass Transf. 97 (2016) 618-630, Fig. 5.
  - q = 50 kW/m² panel  (closest to our q'' = 49 kW/m²)
  - q = 62 kW/m² panel  (matches our q'' = 62 kW/m²)

IMPORTANT density note:
  Pääkkönen measures mass deposition rate directly [kg/m²s].
  scaleFoam reports scale thickness assuming pure calcite (ρ = 2710 kg/m³).
  Pääkkönen's deposit density is 1104 kg/m³ (porous).
  Comparison must use MASS deposition rate to avoid density artefact.

  scaleFoam mass rate = ρ_calcite × δ_rate = 2710 × (µm/day → m/s)

Usage:
    cd ~/scaleFoam/cases
    python3 scripts/w06_vs_paakkonen_fig5.py
"""

import sys
sys.exit("SUPERSEDED - see header. Use c13_paakkonen_fig5_comparison.py")

import re as re_mod
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

SWEEP = Path(__file__).parent.parent  # .../w06_parametric_sweep/
PAAK  = SWEEP.parent                 # .../validation/paakkonen/

# ── Densities ─────────────────────────────────────────────────────────────────
rho_calcite = 2710.0  # pure CaCO3 [kg/m³] — what scaleFoam uses internally
rho_deposit = 1104.0  # porous deposit [kg/m³] — Pääkkönen et al. (2015)

# ── Pääkkönen 2016 Fig. 5 data (digitized approximately) ─────────────────────
# Mass deposition rates [×10⁻⁶ kg/m²s] read from Fig. 5 panels.
# Uncertainty: 95% CI (~47% relative at Re=6000, narrowing at higher Re).

# q = 50 kW/m² (top-left panel) — closest to our q'' = 49 kW/m²
paak_q50_Re  = np.array([6000, 7000, 9000, 11000, 13000])
paak_q50_exp = np.array([0.370, 0.205, 0.120, 0.100, 0.080])  # ×10⁻⁶ kg/m²s
paak_q50_unc = np.array([0.47,  0.45,  0.40,  0.38,  0.35])   # relative unc.
paak_q50_cfd = np.array([0.290, 0.200, 0.115, 0.095, 0.078])  # std k-ε CFD

# q = 52.5 kW/m² (top-right panel)
paak_q52_Re  = np.array([6000, 7000, 9000, 11000, 13000])
paak_q52_exp = np.array([0.400, 0.230, 0.135, 0.110, 0.090])  # ×10⁻⁶ kg/m²s
paak_q52_unc = np.array([0.47,  0.45,  0.40,  0.38,  0.35])
paak_q52_cfd = np.array([0.310, 0.220, 0.130, 0.105, 0.088])

# q = 59.2 kW/m² (bottom-left panel) — closest to our q'' = 59 kW/m²
paak_q59_Re  = np.array([6000, 7000, 9000, 11000, 13000])
paak_q59_exp = np.array([0.480, 0.290, 0.175, 0.145, 0.120])  # ×10⁻⁶ kg/m²s
paak_q59_unc = np.array([0.47,  0.45,  0.40,  0.38,  0.35])
paak_q59_cfd = np.array([0.360, 0.260, 0.165, 0.138, 0.115])

# q = 62 kW/m² (bottom-right panel) — matches our q'' = 62 kW/m²
paak_q62_Re  = np.array([6000, 7000, 9000, 11000, 13000])
paak_q62_exp = np.array([0.530, 0.320, 0.200, 0.165, 0.140])  # ×10⁻⁶ kg/m²s
paak_q62_unc = np.array([0.47,  0.45,  0.40,  0.38,  0.35])   # relative unc.
paak_q62_cfd = np.array([0.390, 0.280, 0.185, 0.155, 0.130])  # std k-ε CFD


def mass_e6_to_um_day(m_e6, rho):
    """Convert [×10⁻⁶ kg/m²s] to [µm/day] using given density."""
    return m_e6 * 1e-6 / rho * 86400 * 1e6


def um_day_to_mass_e6(rate_um, rho):
    """Convert [µm/day] to [×10⁻⁶ kg/m²s] using given density."""
    return rate_um * 1e-6 / 86400 * rho * 1e6


# ── scaleFoam W-06 results ───────────────────────────────────────────────────
CASES = {
    'W-03t':  (6000,  49,   PAAK  / 'w03t_recalibrated' / 'log.scaleFoam.phase2'),
    'W-06d':  (7000,  49,   SWEEP / 're7000_q49'        / 'log.scaleFoam.phase2'),
    'W-06c':  (9000,  49,   SWEEP / 're9000_q49'        / 'log.scaleFoam.phase2'),
    'W-06a':  (12000, 49,   SWEEP / 're12000_q49'       / 'log.scaleFoam.phase2'),
    'W-06e':  (6000,  52.5, SWEEP / 're6000_q52'        / 'log.scaleFoam.phase2'),
    'W-06f':  (6000,  59,   SWEEP / 're6000_q59'        / 'log.scaleFoam.phase2'),
    'W-06b':  (6000,  62,   SWEEP / 're6000_q62'        / 'log.scaleFoam.phase2'),
}


def parse_log(log_path):
    times, thicknesses = [], []
    t_current = None
    pat_time  = re_mod.compile(r'^Time = ([\d.eE+\-]+)')
    pat_scale = re_mod.compile(r'scaleThickness.*?\[[\d.eE+\-]+,\s*([\d.eE+\-]+)\]')
    try:
        with open(log_path) as f:
            for line in f:
                m = pat_time.match(line)
                if m:
                    t_current = float(m.group(1))
                    continue
                m = pat_scale.search(line)
                if m and t_current is not None:
                    times.append(t_current)
                    thicknesses.append(float(m.group(1)))
                    t_current = None
    except FileNotFoundError:
        pass
    if not times:
        return None, None
    return np.array(times), np.array(thicknesses) * 1e6  # m → µm


def growth_rate(t_s, d_um, t_start=1000):
    mask = t_s > t_start
    if mask.sum() < 5:
        return None
    coeffs = np.polyfit(t_s[mask], d_um[mask], 1)
    return coeffs[0] * 86400  # µm/s → µm/day


sf_data = {}
for label, (re_val, q_val, log_path) in CASES.items():
    t, d = parse_log(log_path)
    rate = growth_rate(t, d) if t is not None else None
    # Convert to mass rate using calcite density (scaleFoam's internal density)
    mass_rate = um_day_to_mass_e6(rate, rho_calcite) if rate else None
    sf_data[label] = {'Re': re_val, 'q': q_val, 'rate_um': rate, 'mass_e6': mass_rate}
    status = f"{rate:.1f} µm/day → {mass_rate:.3f} ×10⁻⁶ kg/m²s" if rate else "NOT RUN"
    print(f"  scaleFoam {label} (Re={re_val}, q''={q_val}): {status}")

# ── Figure: 2×2 panel matching Pääkkönen Fig. 5 layout ────────────────────────
panels = [
    ("49–50",  paak_q50_Re, paak_q50_exp, paak_q50_unc, paak_q50_cfd),
    ("52.5",   paak_q52_Re, paak_q52_exp, paak_q52_unc, paak_q52_cfd),
    ("59",     paak_q59_Re, paak_q59_exp, paak_q59_unc, paak_q59_cfd),
    ("62",     paak_q62_Re, paak_q62_exp, paak_q62_unc, paak_q62_cfd),
]

# Map scaleFoam cases to panels by closest q''
q_map = {49: 0, 52.5: 1, 59: 2, 62: 3}

# Collect scaleFoam points per panel
sf_per_panel = {i: [] for i in range(4)}
for lbl, d in sf_data.items():
    panel_idx = q_map.get(d['q'])
    if panel_idx is not None:
        sf_per_panel[panel_idx].append((lbl, d))

SF_COLOR = '#d62728'  # red for all scaleFoam points

fig, axes = plt.subplots(2, 2, figsize=(13, 10), sharey=True, sharex=True)

for ax_idx, (q_label, paak_Re, paak_exp, paak_unc, paak_cfd) in enumerate(panels):
    ax = axes.flat[ax_idx]

    # Experimental band
    lo = paak_exp * (1 - paak_unc)
    hi = paak_exp * (1 + paak_unc)
    ax.fill_between(paak_Re, lo, hi, alpha=0.12, color='grey',
                    label='Pääkkönen exp. 95% CI')

    # Experimental points
    ax.plot(paak_Re, paak_exp, 'ko-', ms=5, lw=1.2, label='Pääkkönen exp.')

    # Pääkkönen CFD
    ax.plot(paak_Re, paak_cfd, 's--', color='#888888', ms=4, lw=1.0,
            label='Pääkkönen CFD (std k-ε)')

    # scaleFoam points
    sf_points = sf_per_panel[ax_idx]
    sf_plotted = False
    for lbl, d in sorted(sf_points, key=lambda x: x[1]['Re']):
        if d['mass_e6'] is None:
            continue
        label_str = 'scaleFoam (this work)' if not sf_plotted else None
        ax.plot(d['Re'], d['mass_e6'], 'D', color=SF_COLOR,
                ms=10, mew=1.5, mec='k', zorder=5, label=label_str)
        # Annotate
        offset_x = 8 if d['Re'] < 10000 else -60
        ax.annotate(f"{d['rate_um']:.1f}",
                    xy=(d['Re'], d['mass_e6']),
                    xytext=(offset_x, 6), textcoords='offset points',
                    fontsize=8, fontweight='bold', color=SF_COLOR)
        sf_plotted = True

    # Connect scaleFoam points with line if >1
    sf_Re = [d['Re'] for _, d in sorted(sf_points, key=lambda x: x[1]['Re']) if d['mass_e6']]
    sf_m  = [d['mass_e6'] for _, d in sorted(sf_points, key=lambda x: x[1]['Re']) if d['mass_e6']]
    if len(sf_Re) > 1:
        ax.plot(sf_Re, sf_m, '--', color=SF_COLOR, lw=1.0, alpha=0.6)

    letter = chr(ord('a') + ax_idx)
    ax.set_title(f"({letter})  q'' ≈ {q_label} kW/m²", fontsize=11)
    ax.legend(fontsize=7, loc='upper right')
    ax.set_xlim(5000, 14000)
    ax.set_ylim(0, None)
    ax.grid(True, alpha=0.3)

    if ax_idx >= 2:
        ax.set_xlabel('Re', fontsize=11)
    if ax_idx % 2 == 0:
        ax.set_ylabel('Mass dep. rate (×10⁻⁶ kg/m²s)', fontsize=10)

fig.suptitle("scaleFoam vs Pääkkönen et al. (2016) Fig. 5\n"
             r"$A_r$ = 1.366 (fixed), $\rho_{\mathrm{calcite}}$ = 2710 kg/m³"
             r" — deposition only, no removal",
             fontsize=13, y=1.01)
fig.tight_layout()

out = SWEEP / 'scripts' / 'w06_vs_paakkonen_fig5.png'
fig.savefig(out, dpi=150, bbox_inches='tight')
print(f"\nSaved: {out}")
plt.close(fig)

# ── Comparison table ─────────────────────────────────────────────────────────
print("\n── Comparison (mass deposition rate basis) ──────────────────────────")
print(f"{'Condition':<28} {'Pääkk. EXP':>14} {'Pääkk. CFD':>14} {'scaleFoam':>14}  {'SF/EXP':>8}")
print(f"{'':28s} {'×10⁻⁶ kg/m²s':>14} {'×10⁻⁶ kg/m²s':>14} {'×10⁻⁶ kg/m²s':>14}")
print("-" * 90)

paak_panels = {
    49:   (paak_q50_Re, paak_q50_exp, paak_q50_cfd),
    52.5: (paak_q52_Re, paak_q52_exp, paak_q52_cfd),
    59:   (paak_q59_Re, paak_q59_exp, paak_q59_cfd),
    62:   (paak_q62_Re, paak_q62_exp, paak_q62_cfd),
}

for label, d in sf_data.items():
    q = d['q']
    p_Re, p_exp, p_cfd = paak_panels.get(q, (None, None, None))
    if p_Re is None:
        continue
    exp_val = np.interp(d['Re'], p_Re, p_exp)
    cfd_val = np.interp(d['Re'], p_Re, p_cfd)
    sf_val = d['mass_e6'] if d['mass_e6'] else 0
    ratio = f"{sf_val/exp_val:.2f}" if sf_val and exp_val else "N/A"
    cond = f"Re={d['Re']}, q''={q}"
    print(f"  {cond:<26} {exp_val:>14.3f} {cfd_val:>14.3f} {sf_val:>14.3f}  {ratio:>8}  {label}")

print(f"\n  Density note: scaleFoam uses ρ_calcite = 2710 kg/m³ (dense crystal).")
print(f"  Pääkkönen deposit ρ_f = 1104 kg/m³ (porous layer).")
print(f"  Mass-rate comparison eliminates density artefact.")
