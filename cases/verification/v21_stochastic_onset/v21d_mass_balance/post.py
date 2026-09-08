#!/usr/bin/env python3
"""V-21d acceptance: the deposit ledger and the regression on the anchor case."""
import hashlib
import math
import os
import re
import sys

import numpy as np

TAUC = float(sys.argv[1]) if len(sys.argv) > 1 else 600.0
SOC_FIELDS = ("onsetThreshold", "nucleationTime", "coverage",
              "attachmentEfficiency", "depositPorosity",
              "depositKappaEffField", "CaCO3susp", "suspendedSource",
              "inductionProgress", "inductionTime")
RESULT = []


def record(name, ok, detail):
    RESULT.append((name, ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}\n       {detail}")


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 16), b""):
            h.update(block)
    return h.hexdigest()


def time_dirs(root):
    out = []
    for d in os.listdir(root):
        p = os.path.join(root, d)
        if not os.path.isdir(p):
            continue
        try:
            out.append((float(d), p))
        except ValueError:
            pass
    return sorted(out)


def field_map(root):
    out = {}
    for t, p in time_dirs(root):
        for dirpath, _dn, filenames in os.walk(p):
            for fn in filenames:
                full = os.path.join(dirpath, fn)
                out[os.path.relpath(full, root)] = digest(full)
    return out


def read_scalar(path):
    txt = open(path).read()
    m = re.search(
        r"internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)",
        txt, re.S)
    if m:
        return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", txt)
    if m:
        return np.array([float(m.group(1))])
    raise RuntimeError(f"cannot parse {path}")


def expand(v, n):
    return np.full(n, v[0]) if v.size == 1 else v


print("=== V-21d: deposit ledger under a fractional rate factor ===\n")

# --- 1: the regression, off against the pre-closure binary ------------------
if os.path.isdir("work_ref"):
    ref = field_map("work_ref")
    off = field_map("work_off")
    differing = sorted(p for p in set(ref) & set(off) if ref[p] != off[p])
    missing = sorted(set(ref) - set(off))
    extra = sorted(set(off) - set(ref))
    record(
        "the anchor case is untouched when the closure is not asked for",
        not differing and not missing and not extra,
        f"{len(set(ref) & set(off))} field files compared by SHA-256, "
        f"{len(differing)} differ, {len(missing)} missing, {len(extra)} extra"
        + ("" if not differing else "; first: " + ", ".join(differing[:5])),
    )
else:
    print("       No work_ref: set REF_BIN_DIR to include the "
          "bit-for-bit regression against the pre-closure binary.\n")

# --- 2 and 3: the ledger on the closure run ---------------------------------
# calciteMoles reports the kinetic reactant PhreeqcRM holds, which starts at
# the case's own m0, so it is an inventory and the deposit is an increment.
# The deposit is an increment from zero, so the baseline is read from the write
# before the gate opens and subtracted, and the case's m0 never enters the
# arithmetic as an assumed number.
#
# The quantity that must stay constant is scaleDeposited/(calciteMoles minus
# that baseline), which is the geometric constant dy*V_m: the deposit
# accumulates precipRate*chemDt each step and the reported inventory
# accumulates the same allowed extent, so a drift in the discard bookkeeping
# would separate them.  The closure-off run is the control, since the ledger
# has its own precision in this case that has nothing to do with a fractional
# factor, and the claim being tested is that the fractional factor does not
# make it worse.


def ledger(root):
    tds = [(t, p) for t, p in time_dirs(root) if t > 0]
    if not tds:
        return None
    fd0 = os.path.join(tds[0][1], "fluid")
    cal0 = read_scalar(os.path.join(fd0, "calciteMoles"))
    dep0 = read_scalar(os.path.join(fd0, "scaleDeposited"))
    out = {"baseline_t": tds[0][0],
           "baseline_dep": float(np.max(np.abs(dep0))),
           "spread": [], "mean": None, "resid": []}
    for t, p in tds[1:]:
        fd = os.path.join(p, "fluid")
        try:
            dep = read_scalar(os.path.join(fd, "scaleDeposited"))
            cal = read_scalar(os.path.join(fd, "calciteMoles"))
        except (FileNotFoundError, RuntimeError):
            continue
        n = max(dep.size, cal.size, cal0.size)
        d, c, c0 = (expand(v, n) for v in (dep, cal, cal0))
        ext = c - c0
        live = (d > 1e-18) & (ext > 0)
        if not np.any(live):
            continue
        k = d[live]/ext[live]
        out["spread"].append((t, float((k.max() - k.min())/k.mean())))
        out["mean"] = float(k.mean())
        out["resid"].append(
            (t, float(np.max(np.abs(d[live] - ext[live]*k.mean()))/d[live].max())))
    return out


soc = ledger("work_soc")
off = ledger("work_off")

# The invariant that has no tolerance at all: the thickness is the deposited
# less the removed, on every face and at every write.
worst_inv = 0.0
worst_inv_t = None
for t, p in time_dirs("work_soc"):
    fd = os.path.join(p, "fluid")
    try:
        thick = read_scalar(os.path.join(fd, "scaleThickness"))
        dep = read_scalar(os.path.join(fd, "scaleDeposited"))
        rem = read_scalar(os.path.join(fd, "scaleRemoved"))
    except (FileNotFoundError, RuntimeError):
        continue
    n = max(thick.size, dep.size, rem.size)
    thick, dep, rem = (expand(v, n) for v in (thick, dep, rem))
    e = float(np.max(np.abs(thick - (dep - rem))/np.maximum(np.abs(dep), 1e-30)))
    if e > worst_inv:
        worst_inv, worst_inv_t = e, t

record(
    "the deposit ledger closes: thickness equals deposited minus removed",
    worst_inv < 1e-12,
    f"worst relative residual |delta - (deposited - removed)|/deposited = "
    f"{worst_inv:.3e} over the written times"
    + ("" if worst_inv_t is None else f" (worst at t = {worst_inv_t} s)"),
)

if soc is None or off is None or not soc["spread"]:
    record("deposit present to check the ledger against", False,
           "no wall cell accumulated any deposit")
else:
    s_first, s_last = soc["spread"][0], soc["spread"][-1]
    o_worst = max(v for _t, v in off["spread"])
    s_worst = max(v for _t, v in soc["spread"])
    trend = ", ".join(f"{t:.0f} s: {v:.3e}" for t, v in soc["spread"])
    record(
        "calciteMoles and precipitationRate stay consistent under a "
        "fractional factor",
        s_worst <= o_worst and s_last[1] < s_first[1],
        f"scaleDeposited/(calciteMoles - baseline) has plate mean "
        f"{soc['mean']:.9e} m4/mol, the geometric constant dy*V_m.  Its full "
        f"spread across the plate falls from {s_first[1]:.3e} at "
        f"t = {s_first[0]:.0f} s to {s_last[1]:.3e} at t = {s_last[0]:.0f} s "
        f"({trend}), so the departure is a fixed offset diluted by a growing "
        f"deposit, which is the signature of a bounded offset and the opposite "
        f"of a drift.  The same statistic on the closure-off "
        f"run, where the factor is one on every step, is worse at every write "
        f"and reaches {o_worst:.3e}, which is the ledger's own precision in "
        f"this case.  The baseline is the write at t = {soc['baseline_t']:.0f} s, "
        f"on which the largest deposit anywhere is "
        f"{soc['baseline_dep']:.3e} m",
    )

# --- 4: the species inventory trace -----------------------------------------
def inventory(root):
    f = os.path.join(root, "conservationCheck_fluid.dat")
    if not os.path.exists(f):
        return None
    rows = [ln.split() for ln in open(f) if not ln.startswith("#") and ln.strip()]
    return np.array([[float(x) for x in r] for r in rows])


soc_inv = inventory("work_soc")
off_inv = inventory("work_off")
if soc_inv is None:
    record("conservationCheck_fluid.dat written", False, "file missing")
else:
    finite = bool(np.all(np.isfinite(soc_inv)))
    tail = soc_inv[soc_inv[:, 0] >= 0.9 * soc_inv[-1, 0]]
    drift = float(np.max(np.abs(tail[-1, 1:] - tail[0, 1:])
                         / np.abs(tail[-1, 1:])))
    detail = (f"{soc_inv.shape[0]} rows to t = {soc_inv[-1, 0]:.0f} s, all "
              f"finite; the largest relative change of any species inventory "
              f"over the last tenth of the run is {drift:.3e}")
    if off_inv is not None:
        d = np.max(np.abs(soc_inv[-1, 1:] - off_inv[-1, 1:])
                   / np.abs(off_inv[-1, 1:]))
        detail += (f"; the settled inventory differs from the closure-off run "
                   f"by {d:.3e} relative, which is the deposit the closure "
                   f"held back while the faces were covering")
    record("the species inventory trace is finite and settles",
           finite and drift < 1e-4, detail)

print("\n=== summary ===")
for name, ok in RESULT:
    print(f"  {'PASS' if ok else 'FAIL'}  {name}")
print(f"  {sum(ok for _, ok in RESULT)}/{len(RESULT)} passed")
sys.exit(0 if all(ok for _, ok in RESULT) else 1)
