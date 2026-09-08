#!/usr/bin/env python3
"""
W-07 Pool: Post-process Phase 1 flow development.
Creates contour plots and line plots to verify natural convection establishment.
"""
import re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from pathlib import Path

CASE = Path(__file__).parent

def read_scalar_field(fpath):
    """Read an OpenFOAM volScalarField internal field."""
    with open(fpath) as f:
        txt = f.read()
    # Try nonuniform first
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = txt.find(')', start)
        vals = [float(x) for x in txt[start:end].split()]
        return np.array(vals[:n])
    # Try uniform
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)', txt)
    if m:
        return None  # uniform field, need ncells to expand
    raise ValueError(f"Cannot parse {fpath}")

def read_vector_field(fpath):
    """Read an OpenFOAM volVectorField internal field."""
    with open(fpath) as f:
        txt = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\(', txt)
    if m:
        n = int(m.group(1))
        start = m.end()
        # Find closing ) on its own line (not inside a vector entry)
        end = txt.find('\n)', start)
        if end == -1:
            end = txt.find('\n;\n', start)
        # Extract all vectors
        vectors = re.findall(r'\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)', txt[start:end])
        vx = np.array([float(v[0]) for v in vectors[:n]])
        vy = np.array([float(v[1]) for v in vectors[:n]])
        vz = np.array([float(v[2]) for v in vectors[:n]])
        return vx, vy, vz
    # Uniform
    m = re.search(r'internalField\s+uniform\s+\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)', txt)
    if m:
        return None
    raise ValueError(f"Cannot parse {fpath}")

# ============================================================
# 1. Read cell centres (from postProcess writeCellCentres)
# ============================================================
print("Reading cell centres...")
# Check if we already have Cx/Cy from the postProcess step
cx_path = CASE / '0' / 'fluid' / 'Cx'
if not cx_path.exists():
    import subprocess
    subprocess.run(['bash', '-c',
        f'cd {CASE} && source /usr/lib/openfoam/openfoam2312/etc/bashrc 2>/dev/null && '
        'postProcess -func writeCellCentres -region fluid -time 0 > /dev/null 2>&1'],
        check=True)

cx = read_scalar_field(CASE / '0' / 'fluid' / 'Cx')
cy = read_scalar_field(CASE / '0' / 'fluid' / 'Cy')
r = cx  # radial coordinate
y = cy  # height coordinate
ncells = len(r)
print(f"  Fluid cells: {ncells}")
print(f"  r range: [{r.min()*1000:.2f}, {r.max()*1000:.2f}] mm")
print(f"  y range: [{y.min()*1000:.2f}, {y.max()*1000:.2f}] mm")

# ============================================================
# 2. Read fields at multiple time steps
# ============================================================
times = [10, 60, 120, 180, 240, 300]
data = {}
for t in times:
    tdir = CASE / str(t) / 'fluid'
    if not tdir.exists():
        print(f"  Skipping t={t} (not found)")
        continue
    T = read_scalar_field(tdir / 'T')
    U = read_vector_field(tdir / 'U')
    if T is not None and U is not None:
        Ux, Uy, Uz = U
        Umag = np.sqrt(Ux**2 + Uy**2 + Uz**2)
        data[t] = {'T': T, 'Ux': Ux, 'Uy': Uy, 'Umag': Umag}
        print(f"  t={t}s: T=[{T.min():.1f}, {T.max():.1f}] K, "
              f"|U|=[{Umag.min():.4f}, {Umag.max():.4f}] m/s")

# ============================================================
# 3. Create triangulation for contour plots
# ============================================================
tri = Triangulation(r * 1000, y * 1000)  # convert to mm

# ============================================================
# 4. Figure 1: Temperature + Velocity contours at t=60s
# ============================================================
t_final = max(data.keys())
d = data[t_final]

fig, axes = plt.subplots(1, 3, figsize=(16, 8))

# Temperature contour
ax = axes[0]
cf = ax.tricontourf(tri, d['T'] - 273.15, levels=20, cmap='hot')
plt.colorbar(cf, ax=ax, label='T (°C)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Temperature at t={t_final}s')
ax.set_aspect('equal')
ax.set_xlim(0, 72)
ax.set_ylim(-2, 340)

# Velocity magnitude contour
ax = axes[1]
cf = ax.tricontourf(tri, d['Umag'] * 1000, levels=20, cmap='viridis')
plt.colorbar(cf, ax=ax, label='|U| (mm/s)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Velocity magnitude at t={t_final}s')
ax.set_aspect('equal')
ax.set_xlim(0, 72)
ax.set_ylim(-2, 340)

# Velocity vectors (subsampled)
ax = axes[2]
# Subsample for readability
skip = max(1, ncells // 400)
idx = np.arange(0, ncells, skip)
ax.quiver(r[idx]*1000, y[idx]*1000, d['Ux'][idx], d['Uy'][idx],
          d['Umag'][idx]*1000, cmap='viridis', scale=0.5, width=0.003)
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Velocity vectors at t={t_final}s')
ax.set_aspect('equal')
ax.set_xlim(0, 72)
ax.set_ylim(-2, 340)

plt.suptitle(f'W-07 Pool: Natural Convection at t={t_final}s (T_coupon_bottom=343K)', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_flow_contours.png', dpi=150, bbox_inches='tight')
print(f"\nSaved: w07_flow_contours.png")

# ============================================================
# 5. Figure 2: Near-coupon detail (bottom 20 mm)
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(12, 6))

mask_near = y < 0.020  # below 20 mm
r_near = r[mask_near] * 1000
y_near = y[mask_near] * 1000
tri_near = Triangulation(r_near, y_near)

# Temperature near coupon
ax = axes[0]
cf = ax.tricontourf(tri_near, d['T'][mask_near] - 273.15, levels=20, cmap='hot')
plt.colorbar(cf, ax=ax, label='T (°C)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Temperature (near coupon)')
ax.set_aspect('equal')

# Velocity near coupon
ax = axes[1]
cf = ax.tricontourf(tri_near, d['Umag'][mask_near] * 1000, levels=20, cmap='viridis')
plt.colorbar(cf, ax=ax, label='|U| (mm/s)')
ax.set_xlabel('r (mm)')
ax.set_ylabel('y (mm)')
ax.set_title(f'Velocity magnitude (near coupon)')
ax.set_aspect('equal')

plt.suptitle(f'W-07 Pool: Near-coupon detail at t={t_final}s', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_flow_near_coupon.png', dpi=150, bbox_inches='tight')
print(f"Saved: w07_flow_near_coupon.png")

# ============================================================
# 6. Figure 3: Radial profiles at different heights
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(12, 10))

# Extract radial profiles at specified heights
heights_mm = [1, 5, 20, 100]  # mm above coupon

for ih, h_mm in enumerate(heights_mm):
    h_m = h_mm / 1000.0
    tol = 0.001 if h_mm >= 10 else 0.0005  # m tolerance
    mask = np.abs(y - h_m) < tol
    if mask.sum() < 3:
        # Widen tolerance
        tol *= 3
        mask = np.abs(y - h_m) < tol

    r_prof = r[mask] * 1000
    sort_idx = np.argsort(r_prof)
    r_prof = r_prof[sort_idx]

    ax_row = ih // 2
    ax_col = ih % 2
    ax = axes[ax_row, ax_col]

    for t_key in sorted(data.keys()):
        T_prof = data[t_key]['T'][mask][sort_idx] - 273.15
        ax.plot(r_prof, T_prof, label=f't={t_key}s')

    ax.set_xlabel('r (mm)')
    ax.set_ylabel('T (°C)')
    ax.set_title(f'Temperature at y = {h_mm} mm')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

plt.suptitle('W-07 Pool: Radial temperature profiles (time evolution)', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_radial_profiles.png', dpi=150, bbox_inches='tight')
print(f"Saved: w07_radial_profiles.png")

# ============================================================
# 7. Figure 4: Velocity radial profiles
# ============================================================
fig, axes = plt.subplots(2, 2, figsize=(12, 10))

for ih, h_mm in enumerate(heights_mm):
    h_m = h_mm / 1000.0
    tol = 0.001 if h_mm >= 10 else 0.0005
    mask = np.abs(y - h_m) < tol
    if mask.sum() < 3:
        tol *= 3
        mask = np.abs(y - h_m) < tol

    r_prof = r[mask] * 1000
    sort_idx = np.argsort(r_prof)
    r_prof = r_prof[sort_idx]

    ax_row = ih // 2
    ax_col = ih % 2
    ax = axes[ax_row, ax_col]

    for t_key in sorted(data.keys()):
        Uy_prof = data[t_key]['Uy'][mask][sort_idx] * 1000  # mm/s
        ax.plot(r_prof, Uy_prof, label=f't={t_key}s')

    ax.set_xlabel('r (mm)')
    ax.set_ylabel('Uy (mm/s)')
    ax.set_title(f'Vertical velocity at y = {h_mm} mm')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)
    ax.axhline(0, color='k', linewidth=0.5)

plt.suptitle('W-07 Pool: Radial velocity profiles (time evolution)', fontsize=13)
plt.tight_layout()
plt.savefig(CASE / 'w07_velocity_profiles.png', dpi=150, bbox_inches='tight')
print(f"Saved: w07_velocity_profiles.png")

# ============================================================
# 8. Summary statistics
# ============================================================
print(f"\n=== Flow Development Summary at t={t_final}s ===")
print(f"  Fluid T range: [{d['T'].min()-273.15:.1f}, {d['T'].max()-273.15:.1f}] °C")
print(f"  |U| max: {d['Umag'].max()*1000:.2f} mm/s")
print(f"  Uy max (upward): {d['Uy'].max()*1000:.2f} mm/s")
print(f"  Uy min (downward): {d['Uy'].min()*1000:.2f} mm/s")

# Coupon surface temperature (cells just above y=0, r < 15mm)
mask_coupon = (y < 0.001) & (r < 0.016)
if mask_coupon.sum() > 0:
    T_surface = d['T'][mask_coupon].mean() - 273.15
    print(f"  Coupon surface T (mean): {T_surface:.1f} °C")
    print(f"  ΔT through coupon: {70 - T_surface:.1f} °C (T_bottom=70°C)")

# Bulk temperature (cells above 50mm)
mask_bulk = y > 0.050
if mask_bulk.sum() > 0:
    T_bulk = d['T'][mask_bulk].mean() - 273.15
    print(f"  Bulk T (y>50mm, mean): {T_bulk:.1f} °C")

# ============================================================
# 9. Figure 5: T_ave and T_wall vs time (from function objects in logs)
# ============================================================
def parse_log_funcobj(logpath):
    """Parse function object output from scaleFoam log."""
    with open(logpath) as f:
        lines = f.readlines()
    t_list, ta_list, tw_list, twn_list, twx_list = [], [], [], [], []
    cur_t = None
    for line in lines:
        m = re.match(r'^Time = ([\d.]+)', line)
        if m:
            cur_t = float(m.group(1))
        if 'volAverage(fluid) of T' in line:
            t_list.append(cur_t)
            ta_list.append(float(line.strip().split('=')[-1]) - 273.15)
        if 'areaAverage(solid_to_fluid) of T' in line:
            tw_list.append(float(line.strip().split('=')[-1]) - 273.15)
        if 'min(solid_to_fluid) of T' in line:
            twn_list.append(float(line.strip().split('=')[-1]) - 273.15)
        if 'max(solid_to_fluid) of T' in line:
            twx_list.append(float(line.strip().split('=')[-1]) - 273.15)
    return (np.array(t_list), np.array(ta_list),
            np.array(tw_list[:len(t_list)]),
            np.array(twn_list[:len(t_list)]),
            np.array(twx_list[:len(t_list)]))

log_p1b = CASE / 'log.scaleFoam.phase1b'
if log_p1b.exists():
    t_fo, ta_fo, tw_fo, twn_fo, twx_fo = parse_log_funcobj(log_p1b)
    if len(t_fo) > 0:
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

        ax1.plot(t_fo, ta_fo, 'b-', linewidth=1)
        ax1.set_ylabel('T_ave (fluid, vol-avg) [C]')
        ax1.set_title('Bulk water temperature')
        ax1.grid(True, alpha=0.3)
        # Linear fit for rate
        if len(t_fo) > 2:
            p = np.polyfit(t_fo, ta_fo, 1)
            ax1.plot(t_fo, np.polyval(p, t_fo), 'r--', alpha=0.7,
                     label='%.2f C/hr' % (p[0]*3600))
            ax1.legend()

        ax2.plot(t_fo, tw_fo, 'r-', linewidth=1, label='T_wall (avg)')
        ax2.fill_between(t_fo, twn_fo, twx_fo, alpha=0.2, color='red',
                         label='min-max range')
        ax2.set_xlabel('Time (s)')
        ax2.set_ylabel('T_wall (coupon surface) [C]')
        ax2.set_title('Coupon surface temperature (solid_to_fluid)')
        ax2.legend()
        ax2.grid(True, alpha=0.3)

        plt.suptitle('W-07 Pool: T_ave and T_wall vs time (OpenFOAM function objects)',
                     fontsize=13)
        plt.tight_layout()
        plt.savefig(CASE / 'w07_Tave_Twall_history.png', dpi=150, bbox_inches='tight')
        print(f"Saved: w07_Tave_Twall_history.png")

print("\nDone.")
