"""Minimal readers for the OpenFOAM ascii fields V-15 needs."""
import re
import numpy as np


def read_scalar(path):
    """internalField of a volScalarField, uniform or nonuniform."""
    t = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n(\d+)\s*\n\((.*?)\n\)',
                  t, re.S)
    if m:
        return np.array([float(x) for x in m.group(2).split()])
    m = re.search(r'internalField\s+uniform\s+([-\d.eE+]+)\s*;', t)
    if m:
        return np.array([float(m.group(1))])
    raise RuntimeError(f"cannot parse internalField in {path}")


def read_vector_x(path):
    t = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n(\d+)\s*\n\((.*?)\n\)',
                  t, re.S)
    if not m:
        raise RuntimeError(f"cannot parse vector internalField in {path}")
    trip = re.findall(r'\(([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\)', m.group(2))
    return np.array([[float(a), float(b), float(c)] for a, b, c in trip])


def expand(v, n):
    """A uniform field read as one value becomes n copies."""
    return np.full(n, v[0]) if v.size == 1 else v
