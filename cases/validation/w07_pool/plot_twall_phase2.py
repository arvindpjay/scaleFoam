#!/usr/bin/env python3
"""Plot wall T and scale thickness profiles during Phase 2."""
import re, sys, glob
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
    return None

def read_boundary_scalar(fpath, patch_name):
    """Read a scalar field from a specific boundary patch."""
    with open(fpath) as f: txt = f.read()
    # Find the patch
    pat = re.compile(rf'{patch_name}\s*\{{[^}}]*nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(([\s\S]*?)\)', re.MULTILINE)
    m = pat.search(txt)
    if m:
        n = int(m.group(1))
        vals = [float(x) for x in m.group(2).split()][:n]
        return np.array(vals)
    return None

# Cell centres
cx = read_scalar(CASE / '0/fluid/Cx')
cy = read_scalar(CASE / '0/fluid/Cy')

# First cell layer mask
mask_wall = (cy > 0) & (cy < 5e-6) & (cx < 0.016)
r_w = cx[mask_wall] * 1000
idx = np.argsort(r_w)
r_sorted = r_w[idx]

# Find all available time directories with T field
time_dirs = []
for d in CASE.iterdir():
    if d.is_dir():
        try:
            t = float(d.name)
            if t >= 300 and (d / 'fluid' / 'T').exists():
                time_dirs.append((t, d))
        except ValueError:
            pass
time_dirs.sort()
print(f"Phase 2 snapshots: {[f't={t:.1f}' for t,_ in time_dirs]}")

if len(time_dirs) < 1:
    print("No Phase 2 snapshots yet.")
    sys.exit(0)

# ============================================================
# Figure: Wall T profiles at available Phase 2 times
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# Panel 1: Wall T at all snapshots
ax = axes[0, 0]
colors = plt.cm.viridis(np.linspace(0, 1, len(time_dirs)))
for (t, d), c in zip(time_dirs, colors):
    T = read_scalar(d / 'fluid' / 'T')
    if T is None: continue
    T_w = T[mask_wall][idx] - 273.15
    ax.plot(r_sorted, T_w, '-', color=c, linewidth=1.2, label=f't={t:.0f}s')
ax.axhline(70, color='k', ls='--', alpha=0.4, label='T_heater=70°C')
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Wall Temperature (Phase 2)')
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

# Panel 2: Stagnation zone zoom
ax = axes[0, 1]
for (t, d), c in zip(time_dirs, colors):
    T = read_scalar(d / 'fluid' / 'T')
    if T is None: continue
    T_w = T[mask_wall][idx] - 273.15
    m = r_sorted < 5
    ax.plot(r_sorted[m], T_w[m], '-', color=c, linewidth=1.2, label=f't={t:.0f}s')
ax.axhline(70, color='k', ls='--', alpha=0.4)
ax.set_xlabel('r (mm)')
ax.set_ylabel('T_wall (°C)')
ax.set_title('Stagnation Zone T_wall')
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)

# Panel 3: Scale thickness if available
ax = axes[1, 0]
has_scale = False
for (t, d), c in zip(time_dirs, colors):
    st_file = d / 'fluid' / 'scaleThickness'
    if st_file.exists():
        st = read_boundary_scalar(st_file, 'fluid_to_solid')
        if st is not None and len(st) > 0:
            has_scale = True
            # scaleThickness is on boundary faces — need face centres
            # For now read from log
if not has_scale:
    # Parse from log instead
    import subprocess
    result = subprocess.run(['grep', '-E', 'scaleThickness|^Time = ',
                           str(CASE / 'log.scaleFoam.phase2')],
                          capture_output=True, text=True)
    lines = result.stdout.strip().split('\n')
    times_log = []
    scales_log = []
    current_t = None
    for line in lines:
        if line.startswith('Time = '):
            current_t = float(line.split('=')[1])
        elif 'scaleThickness' in line and current_t is not None:
            m = re.search(r'\[([^,]+),\s*([^\]]+)\]', line)
            if m:
                times_log.append(current_t)
                scales_log.append(float(m.group(2)) * 1e6)  # to µm
    if times_log:
        ax.plot(times_log, scales_log, 'b-', lw=1)
        ax.set_xlabel('Time (s)')
        ax.set_ylabel('Max scale thickness (µm)')
        ax.set_title('Scale Growth (max on coupon)')
        ax.grid(True, alpha=0.3)
    else:
        ax.text(0.5, 0.5, 'No scale data yet', ha='center', va='center', transform=ax.transAxes)

# Panel 4: Ca concentration at wall
ax = axes[1, 1]
for (t, d), c in zip(time_dirs, colors):
    Ca = read_scalar(d / 'fluid' / 'C_Ca')
    if Ca is None: continue
    Ca_w = Ca[mask_wall][idx]
    ax.plot(r_sorted, Ca_w, '-', color=c, linewidth=1.2, label=f't={t:.0f}s')
ax.set_xlabel('r (mm)')
ax.set_ylabel('C_Ca (mol/m³)')
ax.set_title('Wall Ca Concentration (Phase 2)')
ax.legend(fontsize=7)
ax.grid(True, alpha=0.3)
ax.set_xlim(0, 15.5)

plt.suptitle('W-07 Pool: Phase 2 Diagnostics', fontsize=14)
plt.tight_layout()
plt.savefig(CASE / 'w07_phase2_profiles.png', dpi=150, bbox_inches='tight')
print('Saved: w07_phase2_profiles.png')
