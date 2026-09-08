"""Dependency-free readers for the OpenFOAM field files this case needs.

The mesh is one structured block per region, so every axial profile is built
from the written cell-centre fields (Cx radial, Cy axial) rather than from an
assumed cell ordering.
"""

import os
import re

import numpy as np


def time_dirs(case_dir, positive_only=False):
    out = []
    for d in os.listdir(case_dir):
        try:
            t = float(d)
        except ValueError:
            continue
        if positive_only and t <= 0:
            continue
        out.append((t, d))
    out.sort()
    return out


def latest_time(case_dir, positive_only=True):
    ts = time_dirs(case_dir, positive_only)
    if not ts:
        raise RuntimeError(f"no time directories under {case_dir}")
    return ts[-1][1]


def _block(content, name):
    m = re.search(r'(?m)^\s*' + re.escape(name) + r'\s*\n?\s*\{', content)
    if m is None:
        m = re.search(r'\b' + re.escape(name) + r'\s*\{', content)
    if m is None:
        return None
    i = m.end()
    depth = 1
    while depth:
        if content[i] == '{':
            depth += 1
        elif content[i] == '}':
            depth -= 1
        i += 1
    return content[m.end():i - 1]


def read_internal(path):
    """internalField of a volScalarField, as a 1-D array."""
    with open(path) as f:
        c = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(',
                  c, re.DOTALL)
    if m:
        n = int(m.group(1))
        start = m.end()
        end = c.index(')', start)
        vals = np.array([float(x) for x in c[start:end].split()])
        assert vals.size == n, f"{path}: expected {n}, got {vals.size}"
        return vals
    m = re.search(r'internalField\s+uniform\s+([\-0-9.eE+]+)', c)
    if m:
        return np.array([float(m.group(1))])
    raise ValueError(f"cannot parse internalField in {path}")


def read_internal_vector(path):
    with open(path) as f:
        c = f.read()
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\n?(\d+)\s*\n?\(',
                  c, re.DOTALL)
    if not m:
        m2 = re.search(r'internalField\s+uniform\s*\(([^)]*)\)', c)
        if m2:
            return np.array([[float(x) for x in m2.group(1).split()]])
        raise ValueError(f"cannot parse vector internalField in {path}")
    n = int(m.group(1))
    start = m.end()
    depth = 1
    i = start
    while depth:
        if c[i] == '(':
            depth += 1
        elif c[i] == ')':
            depth -= 1
        i += 1
    body = c[start:i - 1]
    vals = [[float(x) for x in row.split()]
            for row in re.findall(r'\(([^()]*)\)', body)]
    assert len(vals) == n, f"{path}: expected {n} vectors, got {len(vals)}"
    return np.array(vals)


def read_patch(path, patch):
    """`value` list on a named patch; None if the patch stores no value."""
    with open(path) as f:
        c = f.read()
    bf = _block(c, "boundaryField")
    if bf is None:
        raise ValueError(f"no boundaryField in {path}")
    b = _block(bf, patch)
    if b is None:
        for name in re.findall(r'(?m)^\s*("?[^\s"{}]+"?)\s*\n?\s*\{', bf):
            plain = name.strip('"')
            if plain == patch:
                b = _block(bf, name)
                break
            if any(ch in plain for ch in '|().*'):
                if re.fullmatch(plain, patch):
                    b = _block(bf, name)
                    break
    if b is None:
        return None
    m = re.search(r'value\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\n?\(', b, re.DOTALL)
    if m:
        start = m.end()
        end = b.index(')', start)
        return np.array([float(x) for x in b[start:end].split()])
    m = re.search(r'value\s+uniform\s+([\-0-9.eE+]+)\s*;', b)
    if m:
        return np.array([float(m.group(1))])
    return None
