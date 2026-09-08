"""
Shared field-reading and correlation helpers for the V-20 post-processing.
No dependency beyond numpy. Field files are ASCII (writeFormat ascii), so
plain text parsing is sufficient; the same approach V-09's post.py uses.
"""
import re
import numpy as np

KAPPA = 0.41
B_LOG = 5.0


def _read_internal_block(text):
    idx = text.find('internalField')
    if idx == -1:
        raise ValueError("no internalField")
    rest = text[idx:]
    paren_start = rest.find('(')
    before = rest[:paren_start]
    n = int(before.strip().split('\n')[-1].strip())
    paren_end_search = rest[paren_start:]
    # find the matching top-level close paren for the internalField list by
    # counting; simplest robust approach: take n tokens/tuples starting here
    return rest[paren_start + 1:], n


def read_scalar_field(path):
    with open(path) as fh:
        text = fh.read()
    body, n = _read_internal_block(text)
    nums = re.findall(r'[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?', body)
    vals = np.array([float(v) for v in nums[:n]])
    if len(vals) != n:
        raise ValueError(f"{path}: expected {n} scalars, got {len(vals)}")
    return vals


def read_vector_field(path):
    with open(path) as fh:
        text = fh.read()
    body, n = _read_internal_block(text)
    tuples = re.findall(r'\(([^()]+)\)', body)
    vecs = np.array([[float(c) for c in t.split()] for t in tuples[:n]])
    if len(vecs) != n:
        raise ValueError(f"{path}: expected {n} vectors, got {len(vecs)}")
    return vecs


def read_patch_scalar(path, patch_name):
    """Boundary-field value for one named patch (nonuniform List<scalar>)."""
    with open(path) as fh:
        text = fh.read()
    bidx = text.find('boundaryField')
    rest = text[bidx:]
    pidx = rest.find(patch_name)
    if pidx == -1:
        raise ValueError(f"patch {patch_name} not found in {path}")
    sub = rest[pidx:]
    # "value" only, as a standalone key -- NOT "refValue"/"valueFraction",
    # both of which contain "value" as a substring and would otherwise be
    # matched first (found and fixed 2026-09-03: valueFraction's own
    # "uniform 0" was being read back as the wall temperature).
    vm = re.search(r'(?<![A-Za-z])value(?![A-Za-z])', sub)
    if vm is None:
        raise ValueError(f"no standalone 'value' entry for patch {patch_name} in {path}")
    sub2 = sub[vm.start():]
    if re.match(r'\s*(non)?uniform', sub2) and 'nonuniform' not in sub2[:30]:
        m = re.search(r'uniform\s+([-+0-9.eE]+)', sub2)
        return float(m.group(1))
    paren_start = sub2.find('(')
    before = sub2[:paren_start]
    n = int(before.strip().split('\n')[-1].strip())
    paren_body = sub2[paren_start + 1:]
    nums = re.findall(r'[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?', paren_body)
    return np.array([float(v) for v in nums[:n]])


def build_grid(Cx, Cy, nx, ny):
    """
    Return (x_unique, y_unique, index_grid) where index_grid[j, i] is the
    flat cell index at row j (y), column i (x).

    blockMesh numbers the cells of a single hex block with the first
    index (x here) fastest, so a plain reshape(ny, nx) recovers the grid
    exactly; this is checked (not assumed) below. Matching by rounding
    the cell-centre coordinates instead is NOT used because column-to-
    column floating point noise at the 1e-9 m level (well below any mesh
    length scale here) makes a small number of rows collide under
    rounding and split what is actually one row into two -- confirmed
    against this exact field on 2026-09-03.
    """
    grid_x = Cx.reshape(ny, nx)
    grid_y = Cy.reshape(ny, nx)
    row_spread = np.max(np.abs(grid_x - grid_x[0:1, :]))
    col_spread = np.max(np.abs(grid_y - grid_y[:, 0:1]))
    assert row_spread < 1e-6, f"x is not constant along rows: spread {row_spread}"
    assert col_spread < 1e-6, f"y is not constant along columns: spread {col_spread}"
    x_unique = grid_x[0, :].copy()
    y_unique = grid_y[:, 0].copy()
    grid = np.arange(nx * ny).reshape(ny, nx)
    return x_unique, y_unique, grid


def petukhov_fD(Re):
    return (0.790 * np.log(Re) - 1.64) ** -2


def blasius_fD(Re):
    return 0.316 * Re ** -0.25


def gnielinski_Nu_fd(Re, Pr, fD=None):
    if fD is None:
        fD = petukhov_fD(Re)
    return (fD / 8.0) * (Re - 1000.0) * Pr / (
        1.0 + 12.7 * np.sqrt(fD / 8.0) * (Pr ** (2.0 / 3.0) - 1.0))


def gnielinski_Nu_x(x, Re, Pr, Dh, fD=None):
    Nu_fd = gnielinski_Nu_fd(Re, Pr, fD)
    return Nu_fd * (1.0 + (Dh / np.maximum(x, 1e-9)) ** (2.0 / 3.0))


def dittus_boelter(Re, Pr):
    return 0.023 * Re ** 0.8 * Pr ** 0.4


def log_law(yplus):
    yplus = np.asarray(yplus, dtype=float)
    out = np.where(yplus < 5, yplus, (1.0 / KAPPA) * np.log(np.maximum(yplus, 1e-9)) + B_LOG)
    return out


def kader_Tplus(yplus, Pr):
    yplus = np.asarray(yplus, dtype=float)
    Gamma = 0.01 * (Pr * yplus) ** 4 / (1.0 + 5.0 * Pr ** 3 * yplus)
    beta = (3.85 * Pr ** (1.0 / 3.0) - 1.3) ** 2 + 2.12 * np.log(Pr)
    return Pr * yplus * np.exp(-Gamma) + (2.12 * np.log(np.maximum(yplus, 1e-9)) + beta) * np.exp(-1.0 / np.maximum(Gamma, 1e-12))
