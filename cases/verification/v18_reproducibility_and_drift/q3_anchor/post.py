#!/usr/bin/env python3
"""
V-18 Q3: what the H2O inventory reset costs the calibration anchor.

Compares two 600 s restarts of the anchor that differ only in
waterInventoryReset, on the near-wall calcium, the saturation ratio, the
deposition rate and the deposit thickness.
"""
import os
import re

CASE = os.path.dirname(os.path.abspath(__file__))
NUM = re.compile(r"^[0-9]+(\.[0-9]+)?$")


def read_internal(path):
    with open(path) as f:
        txt = f.read()
    m = re.search(r"internalField\s+uniform\s+([-0-9.eE+]+)\s*;", txt)
    if m:
        return None, float(m.group(1))
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*\s*(\d+)\s*\(",
                  txt)
    if not m:
        return None, None
    kind = m.group(1)
    start = txt.index("(", m.end() - 1) + 1
    depth, i = 1, start
    while depth and i < len(txt):
        if txt[i] == "(":
            depth += 1
        elif txt[i] == ")":
            depth -= 1
        i += 1
    body = txt[start:i - 1]
    if kind == "vector":
        return [tuple(float(v) for v in g.split())
                for g in re.findall(r"\(([^()]*)\)", body)], None
    return [float(v) for v in body.split()], None


def times(leg):
    d = os.path.join(CASE, "leg_" + leg)
    out = [x for x in os.listdir(d)
           if NUM.match(x) and os.path.isdir(os.path.join(d, x))]
    return sorted(out, key=float)


def field(leg, t, name):
    v, u = read_internal(os.path.join(CASE, "leg_" + leg, t, "fluid", name))
    return v


CC, _ = read_internal(os.path.join(CASE, "leg_on", times("on")[0],
                                   "fluid", "C"))
# Group cells into wall-normal rows with a tolerance: the cell-centre y of a
# structured graded mesh differs in the last bits between axial positions.
def rows_by_y(cc, tol=1e-9):
    order = sorted(range(len(cc)), key=lambda i: cc[i][1])
    groups, cur = [], [order[0]]
    for i in order[1:]:
        if abs(cc[i][1] - cc[cur[0]][1]) <= tol:
            cur.append(i)
        else:
            groups.append(cur)
            cur = [i]
    groups.append(cur)
    return [(sum(cc[i][1] for i in g) / len(g), g) for g in groups]


ROWS = rows_by_y(CC)
ys = [y for y, _ in ROWS]
ywall = ys[0]
wall_cells = ROWS[0][1]
zone_ys = ys[:5]

print("=" * 78)
print("V-18 Q3: the H2O inventory reset at the calibration anchor")
print("=" * 78)
print()
print(f"fluid cells {len(CC)}; wall row {len(wall_cells)} cells at "
      f"y = {ywall * 1e6:.2f} um; first five cell-centre heights "
      + ", ".join(f"{y * 1e6:.2f}" for y in zone_ys) + " um")

t0, t1 = times("on")[0], times("on")[-1]
print(f"restarted at t = {t0} s, compared at t = {t1} s "
      f"({float(t1) - float(t0):.0f} s = "
      f"{(float(t1) - float(t0)) / 1.0:.0f} chemistry calls at 1 s per call)")
print()

FIELDS = ["C_Ca", "C_C4", "Omega", "SI_calcite", "precipitationRate",
          "scaleThickness", "T"]


def wall_mean(leg, t, name):
    v = field(leg, t, name)
    if v is None:
        return None
    return sum(v[i] for i in wall_cells) / len(wall_cells)


print("Wall-row average, reset on against reset off, at the end of the window:")
print()
hdr = ("field", "reset on", "reset off", "on/off", "difference")
print("| " + " | ".join(hdr) + " |")
print("|" + "---|" * len(hdr))
for name in FIELDS:
    a, b = wall_mean("on", t1, name), wall_mean("off", t1, name)
    if a is None or b is None:
        continue
    rat = a / b if b else float("nan")
    print(f"| {name} | {a:.7e} | {b:.7e} | {rat:.6f} | "
          f"{100.0 * (rat - 1.0):+.3f} % |")

print()
print("Wall-normal profile of calcium through the chemistry zone, at the end")
print("of the window, averaged over the 100 axial positions of each row:")
print()
print("| row | cells | y /um | reset on /mol m-3 | reset off /mol m-3 | on/off |")
print("|---|---|---|---|---|---|")
for k, (y, idx) in enumerate(ROWS[:8]):
    va = field("on", t1, "C_Ca")
    vb = field("off", t1, "C_Ca")
    a = sum(va[i] for i in idx) / len(idx)
    b = sum(vb[i] for i in idx) / len(idx)
    print(f"| {k + 1} | {len(idx)} | {y * 1e6:.3f} | {a:.7e} | {b:.7e} | "
          f"{a / b:.6f} |")

print()
print("Growth of the deposit over the window (wall-row average):")
d0a = wall_mean("on", t0, "scaleThickness")
d1a = wall_mean("on", t1, "scaleThickness")
d0b = wall_mean("off", t0, "scaleThickness")
d1b = wall_mean("off", t1, "scaleThickness")
dt = float(t1) - float(t0)
ra = (d1a - d0a) / dt * 86400e6
rb = (d1b - d0b) / dt * 86400e6
print(f"  reset on : {d0a:.7e} -> {d1a:.7e} m, {ra:.4f} um/day")
print(f"  reset off: {d0b:.7e} -> {d1b:.7e} m, {rb:.4f} um/day")
print(f"  ratio off/on = {rb / ra:.4f}")
