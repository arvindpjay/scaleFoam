"""Small, dependency-free readers for the OpenFOAM field files V-17 needs.

Only what this case's post-processing uses: a named patch's boundary values
(handles both `uniform` and `nonuniform List<scalar>` boundaryField entries)
and the latest written time directory. No PyFoam, no paraview.
"""

import os
import re


def find_time_dirs(case_dir):
    times = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
            times.append((t, d))
        except ValueError:
            pass
    times.sort()
    return times


def latest_time(case_dir):
    times = find_time_dirs(case_dir)
    if not times:
        raise RuntimeError(f"No time directories under {case_dir}")
    return times[-1][1]


def read_boundary_patch(field_file, patch_name):
    """Return the boundary values on `patch_name` in `field_file`, as a
    list of floats, in face order (== x order for every mesh this case
    builds: single uniform-x hex block per region, confirmed against
    blockMesh's own patch listing before any topoSet/split)."""
    with open(field_file) as f:
        content = f.read()

    # Isolate the named patch's sub-dictionary inside boundaryField.
    pat = re.compile(
        r'\b' + re.escape(patch_name) + r'\s*\{', re.MULTILINE
    )
    m = pat.search(content)
    if not m:
        raise ValueError(f"Patch '{patch_name}' not found in {field_file}")
    start = m.end()
    depth = 1
    i = start
    while depth > 0:
        if content[i] == '{':
            depth += 1
        elif content[i] == '}':
            depth -= 1
        i += 1
    block = content[start:i - 1]

    vm = re.search(r'value\s+uniform\s+([\-0-9.eE+]+)\s*;', block)
    if vm:
        return [float(vm.group(1))]

    vm = re.search(
        r'value\s+nonuniform\s+List<scalar>\s*\n?\s*(\d+)\s*\(([^)]*)\)',
        block, re.DOTALL,
    )
    if vm:
        n = int(vm.group(1))
        vals = [float(x) for x in vm.group(2).split()]
        assert len(vals) == n, f"{field_file}:{patch_name}: expected {n}, got {len(vals)}"
        return vals

    raise ValueError(f"Could not parse 'value' for patch '{patch_name}' in {field_file}")


def read_internal_vector_field(field_file):
    """Return the internalField of a volVectorField as an (N,3) array.
    Handles `nonuniform List<vector>` (one '(x y z)' per line) and
    `uniform (x y z)`."""
    with open(field_file) as f:
        content = f.read()
    m = re.search(
        r'internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\(\n(.*?)\n\)\n',
        content, re.DOTALL,
    )
    if m:
        n = int(m.group(1))
        triples = re.findall(r'\(([^()]*)\)', m.group(2))
        assert len(triples) == n, f"{field_file}: expected {n}, got {len(triples)}"
        return [[float(x) for x in t.split()] for t in triples]
    m = re.search(r'internalField\s+uniform\s+\(([^)]*)\)', content)
    if m:
        return [[float(x) for x in m.group(1).split()]]
    raise ValueError(f"Could not parse vector internalField in {field_file}")


def cell_index(i, j, nx):
    """Structured single-block-per-region index, x fastest (verified
    against a written cell-centres field: Cx/Cy confirm i + nx*j)."""
    return i + nx * j


def read_internal_field(field_file):
    """Return the internalField as a list of floats (uniform -> length-1)."""
    with open(field_file) as f:
        content = f.read()
    idx = content.find('internalField')
    if idx == -1:
        raise ValueError(f"No internalField in {field_file}")
    rest = content[idx:]
    head = rest.split('boundaryField')[0]
    if 'nonuniform' in head:
        i0 = head.find('(')
        i1 = head.rfind(')')
        return [float(v) for v in head[i0 + 1:i1].split()]
    mo = re.search(r'internalField\s+uniform\s+([\-0-9.eE+]+)\s*;', head)
    if mo:
        return [float(mo.group(1))]
    raise ValueError(f"Could not parse internalField in {field_file}")
