#!/usr/bin/env python3
"""V-15 pass 0.  Read the wall-row temperature and Omega the case actually
produces, evaluate the induction law on them, and choose the end time for the
front pass so that the front crosses the whole plate inside the run."""
import sys
import numpy as np
import foamio

TD = sys.argv[1]
A, B = float(sys.argv[2]), float(sys.argv[3])

T = foamio.read_scalar(f'{TD}/fluid/T')
Om = foamio.read_scalar(f'{TD}/fluid/Omega')
C = foamio.read_vector_x('0/fluid/C')
n = T.size
Om = foamio.expand(Om, n)

y = C[:, 1]
wall = np.isclose(y, y.min())
x = C[wall, 0]
o = np.argsort(x)
x, Tw, Ow = x[o], T[wall][o], Om[wall][o]

tind = 10.0 ** (A + B / (Tw**3 * np.log(Ow)**2))

print(f"    wall row: {wall.sum()} cells, x from {x.min()*1e3:.2f} to "
      f"{x.max()*1e3:.2f} mm")
print(f"    T_cell   {Tw.min()-273.15:8.3f} to {Tw.max()-273.15:8.3f} degC")
print(f"    Omega    {Ow.min():8.3f} to {Ow.max():8.3f}")
print(f"    t_ind    {tind.min():.4g} to {tind.max():.4g} s "
      f"({tind.min()/3600:.3f} to {tind.max()/3600:.3f} h)")
if not (np.all(np.diff(tind) > 0) or np.all(np.diff(tind) < 0)):
    print("    WARNING: t_ind(x) is not monotone; the front is not a level set")

# Run to 1.15 x the longest induction so the last face opens and grows.
end = float(np.ceil(1.15 * tind.max() / 100.0) * 100.0)
open('.endTimeB', 'w').write(f"{end:.0f}\n")
print(f"    longest t_ind = {tind.max():.1f} s -> endTime {end:.0f} s")
