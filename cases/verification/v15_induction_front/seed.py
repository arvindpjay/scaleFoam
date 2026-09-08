#!/usr/bin/env python3
"""Write PhreeqcRM's equilibrated composition into 0.orig, so that the chemistry
zone and the rest of the domain start from the same solution and nothing
diffuses across the zone edge for the length of the run."""
import os
import re

for f in ('C_Ca', 'C_C4', 'C_Na', 'C_Cl'):
    t = open(os.path.join('4', 'fluid', f)).read()
    m = (re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\(\s*([-\d.eE+]+)', t)
         or re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t))
    v = float(m.group(1))
    p = f'0.orig/{f}'
    s = open(p).read()
    open(p, 'w').write(re.sub(r'internalField\s+uniform\s+\S+;',
                              f'internalField   uniform {v:.12e};', s))
    print(f"    seed {f} = {v:.12e} mol/m3")
