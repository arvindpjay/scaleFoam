#!/usr/bin/env python3
"""Comprehensive Phase 2 analysis: scale growth, T_wall, Ca depletion, Omega, rate profiles."""
import re, sys, subprocess
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

CASE = Path(__file__).parent

def read_scalar(fpath):
    with open(fpath) as f: txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find(')', start)
        return np.array([float(x) for x in txt[start:end].split()][:n])
    # Try uniform
    m2 = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)', txt)
    if m2:
        return None  # can't determine size for uniform
    return None

def read_vector(fpath):
    with open(fpath) as f: txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        vecs = re.findall(r'\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)', txt[start:])
        return np.array([[float(a),float(b),float(c)] for a,b,c in vecs[:n]])
    return None

def read_boundary_scalar(fpath, patch_name):
    """Read scalar values from a boundary patch."""
    with open(fpath) as f: txt = f.read()
    # Find the patch
    pat = re.compile(rf'{patch_name}\s*\{{[^}}]*nonuniform\s+List<scalar>\s*\n\s*(\d+)\s*\n\s*\(([^)]+)\)', re.DOTALL)
    m = pat.search(txt)
    if m:
        n = int(m.group(1))
        vals = [float(x) for x in m.group(2).split()][:n]
        return np.array(vals)
    # Try uniform value on patch
    pat2 = re.compile(rf'{patch_name}\s*\{{[^}}]*uniform\s+([-\d.eE+]+)', re.DOTALL)
    m2 = pat2.search(txt)
    if m2:
        return float(m2.group(1))
    return None

# ============================================================
# Load cell centres
# ============================================================
cx = read_scalar(CASE / '0/fluid/Cx')
cy = read_scalar(CASE / '0/fluid/Cy')

if cx is None or cy is None:
    print("Missing cell centres")
    sys.exit(1)

# Wall-adjacent cells (first cell layer)
mask_wall = (cy > 0) & (cy < 5e-6) & (cx < 0.016)
r_w = cx[mask_wall] * 1000  # mm
idx = np.argsort(r_w)
r_sorted = r_w[idx]

# Deduplicate wall cells (wedge front/back)
r_uniq, inv_idx = np.unique(np.round(r_sorted, 6), return_inverse=True)

def wall_profile(field_vals):
    """Extract wall profile, deduplicating wedge faces."""
    vals = field_vals[mask_wall][idx]
    out = np.zeros(len(r_uniq))
    for k in range(len(r_uniq)):
        out[k] = vals[inv_idx == k].mean()
    return out

# ============================================================
# Collect snapshots
# ============================================================
phase2_times = []
phase2_dirs = {}
for d in sorted(CASE.iterdir()):
    if d.is_dir() and (d / 'fluid' / 'T').exists():
        try:
            t = float(d.name)
            if t >= 300:  # Phase 2 starts at 300
                phase2_times.append(t)
                phase2_dirs[t] = d.name  # preserve actual dir name
        except ValueError:
            continue

phase2_times.sort()
print(f"Phase 2 snapshots: {phase2_times}")

if len(phase2_times) < 2:
    print("Need at least 2 Phase 2 snapshots")
    sys.exit(1)

# ============================================================
# Figure 1: 2x2 — Wall T, Scale thickness, Ca_wall, Omega_wall
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(14, 10))
colors = plt.cm.plasma(np.linspace(0.1, 0.9, len(phase2_times)))

# --- Panel 1: Wall T evolution ---
ax = axes[0, 0]
for t, c in zip(phase2_times, colors):
    T = read_scalar(CASE / phase2_dirs[t] / 'fluid' / 'T')
    if T is None: continue
    T_w = wall_profile(T) - 273.15
    ax.plot(r_uniq, T_w, '-', color=c, lw=1.2, label=f't={t:.0f}s')
ax.axhline(70, color='k', ls='--', alpha=0.3, label='T_heater=70°C')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Wall Temperature Evolution (Phase 2)')
ax.legend(fontsize=7, ncol=2)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# --- Panel 2: Scale thickness evolution ---
ax = axes[0, 1]
max_scales = []
mean_scales = []
for t, c in zip(phase2_times, colors):
    st = read_scalar(CASE / phase2_dirs[t] / 'fluid' / 'scaleThickness')
    if st is None: continue
    st_w = wall_profile(st) * 1e6  # to µm
    ax.plot(r_uniq, st_w, '-', color=c, lw=1.2, label=f't={t:.0f}s')
    max_scales.append((t, st_w.max()))
    mean_scales.append((t, st_w.mean()))
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale Thickness (µm)')
ax.set_title('Scale Growth Profile')
ax.legend(fontsize=7, ncol=2)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# --- Panel 3: Ca concentration at wall ---
ax = axes[1, 0]
for t, c in zip(phase2_times, colors):
    Ca = read_scalar(CASE / phase2_dirs[t] / 'fluid' / 'C_Ca')
    if Ca is None: continue
    Ca_w = wall_profile(Ca)
    ax.plot(r_uniq, Ca_w, '-', color=c, lw=1.2, label=f't={t:.0f}s')
# Bulk Ca reference
Ca_0 = read_scalar(CASE / phase2_dirs[phase2_times[0]] / 'fluid' / 'C_Ca')
if Ca_0 is not None:
    Ca_bulk = np.median(Ca_0[cy > 0.1])  # far from wall
    ax.axhline(Ca_bulk, color='k', ls='--', alpha=0.3, label=f'Bulk={Ca_bulk:.2f}')
ax.set_xlabel('r (mm)')
ax.set_ylabel('C_Ca (mol/m³)')
ax.set_title('Ca Concentration at Wall')
ax.legend(fontsize=7, ncol=2)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# --- Panel 4: Omega (saturation ratio) at wall ---
ax = axes[1, 1]
for t, c in zip(phase2_times, colors):
    Om = read_scalar(CASE / phase2_dirs[t] / 'fluid' / 'Omega')
    if Om is None: continue
    Om_w = wall_profile(Om)
    ax.plot(r_uniq, Om_w, '-', color=c, lw=1.2, label=f't={t:.0f}s')
ax.axhline(1.0, color='k', ls='--', alpha=0.3, label='Ω=1 (equilibrium)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('Ω (saturation ratio)')
ax.set_title('Saturation Ratio at Wall')
ax.legend(fontsize=7, ncol=2)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

plt.suptitle('W-07 Pool: Phase 2 Wall Profiles', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_phase2_wall_profiles.png', dpi=150, bbox_inches='tight')
print('Saved: w07_phase2_wall_profiles.png')

# ============================================================
# Figure 2: Scale growth history + rate
# ============================================================
fig2, axes2 = plt.subplots(1, 3, figsize=(16, 5))

# --- Panel 1: Max and mean scale vs time ---
ax = axes2[0]
if max_scales:
    ts, maxs = zip(*max_scales)
    ax.plot(ts, maxs, 'rs-', lw=1.5, markersize=5, label='Max')
if mean_scales:
    ts, means = zip(*mean_scales)
    ax.plot(ts, means, 'bo-', lw=1.5, markersize=5, label='Mean (wall cells)')
ax.set_xlabel('Time (s)')
ax.set_ylabel('Scale Thickness (µm)')
ax.set_title('Scale Growth vs Time')
ax.legend()
ax.grid(True, alpha=0.3)

# --- Panel 2: Log-parsed scale history (finer resolution) ---
ax = axes2[1]
log_file = CASE / 'log.scaleFoam.phase2d'
if log_file.exists():
    result = subprocess.run(['grep', '-E', 'scaleThickness|^Time = ', str(log_file)],
                          capture_output=True, text=True, timeout=30)
    lines = result.stdout.strip().split('\n')
    times_log, scales_log = [], []
    current_t = None
    for line in lines:
        if line.startswith('Time = '):
            current_t = float(line.split('=')[1])
        elif 'scaleThickness' in line and current_t is not None:
            m = re.search(r'\[([^,]+),\s*([^\]]+)\]', line)
            if m:
                times_log.append(current_t)
                scales_log.append(float(m.group(2)) * 1e6)  # µm
    if times_log:
        # Subsample for plotting (every 50th point)
        step = max(1, len(times_log) // 200)
        ax.plot(times_log[::step], scales_log[::step], 'k-', lw=0.8)
        ax.set_xlabel('Time (s)')
        ax.set_ylabel('Max Scale Thickness (µm)')
        ax.set_title('Scale Growth from Log (continuous)')
        ax.grid(True, alpha=0.3)

        # Print growth rate
        if len(times_log) > 100:
            dt = times_log[-1] - times_log[0]
            ds = scales_log[-1] - scales_log[0]
            print(f"Scale growth rate: {ds/dt*3600:.3f} µm/hr")
            print(f"Current max scale: {scales_log[-1]:.4f} µm")

# --- Panel 3: Precipitation rate profile at latest time ---
ax = axes2[2]
t_last = phase2_times[-1]
pRate = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'precipitationRate')
if pRate is not None:
    pR_w = wall_profile(pRate)
    ax.plot(r_uniq, pR_w, 'r-', lw=1.5)
    ax.set_xlabel('r (mm)')
    ax.set_ylabel('Precipitation Rate (mol/m²/s)')
    ax.set_title(f'Precipitation Rate at t={t_last:.0f}s')
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0, 15.5)
    print(f"Max precipitation rate: {pR_w.max():.2e} mol/m²/s")
    print(f"Mean precipitation rate: {pR_w.mean():.2e} mol/m²/s")

plt.suptitle('W-07 Pool: Scale Growth Analysis', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_phase2_scale_growth.png', dpi=150, bbox_inches='tight')
print('Saved: w07_phase2_scale_growth.png')

# ============================================================
# Figure 3: Vertical profiles at latest time (T, Ca, Omega, pH)
# ============================================================
fig3, axes3 = plt.subplots(1, 4, figsize=(18, 6))

r_targets = [(0.001, 'r', 'r≈1mm'), (0.003, 'b', 'r≈3mm'),
             (0.007, 'g', 'r≈7mm'), (0.012, 'm', 'r≈12mm')]

fields = [
    ('T', 'T (°C)', -273.15, None),
    ('C_Ca', 'C_Ca (mol/m³)', 0, None),
    ('Omega', 'Ω', 0, None),
    ('pH', 'pH', 0, None),
]

for ax_idx, (fname, ylabel, offset, _) in enumerate(fields):
    ax = axes3[ax_idx]
    fdata = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / fname)
    if fdata is None:
        ax.text(0.5, 0.5, f'No {fname} data', transform=ax.transAxes, ha='center')
        continue

    for r_target, color, label in r_targets:
        dr = 0.0003
        mask = (cx > r_target - dr) & (cx < r_target + dr)
        if mask.sum() == 0:
            continue
        y_v = cy[mask]
        f_v = fdata[mask] + offset
        ii = np.argsort(y_v)
        y_s, f_s = y_v[ii], f_v[ii]
        # Deduplicate
        y_uniq_v, idx_inv = np.unique(np.round(y_s, 8), return_inverse=True)
        f_uniq = np.zeros_like(y_uniq_v)
        for k in range(len(y_uniq_v)):
            f_uniq[k] = f_s[idx_inv == k].mean()
        ax.plot(f_uniq, y_uniq_v * 1000, f'{color}-', lw=1.2, label=label)

    ax.set_xlabel(ylabel)
    ax.set_ylabel('y (mm)')
    ax.set_title(f'{fname} at t={t_last:.0f}s')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.set_ylim(0, 50)

plt.suptitle(f'W-07 Pool: Vertical Profiles at t={t_last:.0f}s', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_phase2_vertical_profiles.png', dpi=150, bbox_inches='tight')
print('Saved: w07_phase2_vertical_profiles.png')

# ============================================================
# Figure 4: Stagnation zone detail (r < 5mm) — scale + rate + Omega
# ============================================================
fig4, axes4 = plt.subplots(1, 3, figsize=(16, 5))

mask_stag = r_uniq < 5.0

# Scale profiles in stagnation zone
ax = axes4[0]
for t, c in zip(phase2_times, colors):
    st = read_scalar(CASE / phase2_dirs[t] / 'fluid' / 'scaleThickness')
    if st is None: continue
    st_w = wall_profile(st) * 1e6
    ax.plot(r_uniq[mask_stag], st_w[mask_stag], '-', color=c, lw=1.2, label=f't={t:.0f}s')
ax.set_xlabel('r (mm)')
ax.set_ylabel('Scale Thickness (µm)')
ax.set_title('Stagnation Zone Scale')
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)

# Omega in stagnation zone
ax = axes4[1]
for t, c in zip(phase2_times, colors):
    Om = read_scalar(CASE / phase2_dirs[t] / 'fluid' / 'Omega')
    if Om is None: continue
    Om_w = wall_profile(Om)
    ax.plot(r_uniq[mask_stag], Om_w[mask_stag], '-', color=c, lw=1.2, label=f't={t:.0f}s')
ax.axhline(1.0, color='k', ls='--', alpha=0.3)
ax.set_xlabel('r (mm)')
ax.set_ylabel('Ω')
ax.set_title('Stagnation Zone Ω')
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)

# Precipitation rate in stagnation zone
ax = axes4[2]
for t, c in zip(phase2_times, colors):
    pR = read_scalar(CASE / phase2_dirs[t] / 'fluid' / 'precipitationRate')
    if pR is None: continue
    pR_w = wall_profile(pR)
    ax.plot(r_uniq[mask_stag], pR_w[mask_stag], '-', color=c, lw=1.2, label=f't={t:.0f}s')
ax.set_xlabel('r (mm)')
ax.set_ylabel('Rate (mol/m²/s)')
ax.set_title('Stagnation Zone Rate')
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)

plt.suptitle('W-07 Pool: Stagnation Zone Detail (r < 5mm)', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_phase2_stagnation.png', dpi=150, bbox_inches='tight')
print('Saved: w07_phase2_stagnation.png')

# ============================================================
# Summary statistics
# ============================================================
print(f'\n{"="*60}')
print(f'W-07 Phase 2 Summary (snapshots: {[f"{t:.0f}" for t in phase2_times]})')
print(f'{"="*60}')

T_last = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'T')
Ca_last = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'C_Ca')
Om_last = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'Omega')
st_last = read_scalar(CASE / phase2_dirs[t_last] / 'fluid' / 'scaleThickness')

if T_last is not None:
    T_w = wall_profile(T_last) - 273.15
    print(f'T_wall: {T_w.min():.1f} to {T_w.max():.1f} °C (mean {T_w.mean():.1f}°C)')

if Ca_last is not None:
    Ca_w = wall_profile(Ca_last)
    Ca_bulk = np.median(Ca_last[cy > 0.1])
    depletion = (Ca_bulk - Ca_w.min()) / Ca_bulk * 100
    print(f'Ca_wall: {Ca_w.min():.3f} to {Ca_w.max():.3f} mol/m³ (bulk={Ca_bulk:.3f})')
    print(f'Ca depletion at stagnation: {depletion:.1f}%')

if Om_last is not None:
    Om_w = wall_profile(Om_last)
    print(f'Omega_wall: {Om_w.min():.2f} to {Om_w.max():.2f}')

if st_last is not None:
    st_w = wall_profile(st_last) * 1e6
    print(f'Scale thickness: {st_w.min():.4f} to {st_w.max():.4f} µm (mean {st_w.mean():.4f})')

# Da_m estimate
U_last = read_vector(CASE / phase2_dirs[t_last] / 'fluid' / 'U')
if U_last is not None and pRate is not None:
    Umag = np.sqrt(U_last[:,0]**2 + U_last[:,1]**2)
    Umag_wall = Umag[mask_wall][idx]
    print(f'Max |U| near wall: {Umag[cy < 0.005].max()*1000:.2f} mm/s')
