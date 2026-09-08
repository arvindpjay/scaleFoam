#!/usr/bin/env python3
"""Read the seed pass's equilibrated composition and write seed.json.

PhreeqcRM reports mol/L and the solver scales by 1000, so a hand-written
mol/kgw initial value leaves a step at the edge of the chemistry zone worth the
water-mass-per-litre factor, and the transported excess species C_Hex and C_Oex
have no hand-written value at all.  The seed pass runs once with a zero rate
coefficient and chemistry over the whole domain; whatever the library produces
is the initial and inlet composition of every production run.
"""
import json
import os
import re
import sys

d = os.path.join(sys.argv[1] if len(sys.argv) > 1 else "seed", "1e-06", "fluid")
out = {}
for f in ("C_Ca", "C_C4", "C_Na", "C_Cl", "C_Hex", "C_Oex"):
    t = open(os.path.join(d, f)).read()
    m = re.search(
        r"internalField\s+nonuniform\s+List<scalar>\s*\n?\d+\s*\n?\(\s*([-\d.eE+]+)", t
    )
    if not m:
        m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)\s*;", t)
    if not m:
        raise SystemExit(f"cannot read internalField from {f}")
    out[f] = float(m.group(1))
    print(f"  seed {f} = {out[f]:.12e} mol/m3")
json.dump(out, open("seed.json", "w"), indent=1)
