#!/usr/bin/env python3
"""Set Gaussian initial condition for C_Ca field."""

import numpy as np
import os

case_dir = os.path.dirname(os.path.abspath(__file__))
nx = 400
L = 1.0
dx = L / nx
x = np.linspace(dx/2, L - dx/2, nx)

# Gaussian: centered at x=0.5, sigma_0 = 0.02 m, amplitude = 1.0
x0 = 0.5
sigma0 = 0.02
C = np.exp(-0.5 * ((x - x0) / sigma0)**2)

# Write OpenFOAM field
field_path = os.path.join(case_dir, '0', 'fluid', 'C_Ca')

header = """FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      C_Ca;
}

dimensions      [0 -3 0 0 1 0 0];

"""

with open(field_path, 'w') as f:
    f.write(header)
    f.write(f"internalField   nonuniform List<scalar>\n{nx}\n(\n")
    for val in C:
        f.write(f"{val:.15e}\n")
    f.write(");\n\n")
    f.write("boundaryField\n{\n")
    f.write("    inlet\n    {\n        type            zeroGradient;\n    }\n")
    f.write("    outlet\n    {\n        type            zeroGradient;\n    }\n")
    f.write("    topAndBottom\n    {\n        type            symmetry;\n    }\n")
    f.write("    frontAndBack\n    {\n        type            empty;\n    }\n")
    f.write("}\n")

print(f"Wrote Gaussian IC to {field_path}")
print(f"  x0 = {x0}, sigma0 = {sigma0}, max(C) = {np.max(C):.6f}")
print(f"  integral = {np.sum(C)*dx:.10e}")
