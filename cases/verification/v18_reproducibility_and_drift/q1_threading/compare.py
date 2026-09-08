#!/usr/bin/env python3
"""
V-18 Q1: run-to-run reproducibility of V-08 at one and at four PhreeqcRM
threads.

Compares every written field of every written time directory of every pair of
runs, twice: byte for byte, and by the largest absolute difference normalised
on the field's own range in the reference run.  The second measure is the one
the B-03 note quoted, so it is reported on the same basis.

Usage: compare.py <run_dir> [<run_dir> ...]
"""
import os
import re
import sys
import hashlib
import itertools
import json

NUM = re.compile(r"^[0-9]+(\.[0-9]+)?$")


def time_dirs(run):
    out = []
    for d in os.listdir(run):
        if NUM.match(d) and os.path.isdir(os.path.join(run, d)):
            out.append(d)
    return sorted(out, key=float)


def region_fields(run, t):
    """(region, field) -> path, for every readable field file."""
    out = {}
    tdir = os.path.join(run, t)
    for region in sorted(os.listdir(tdir)):
        rdir = os.path.join(tdir, region)
        if not os.path.isdir(rdir) or region == "uniform":
            continue
        for f in sorted(os.listdir(rdir)):
            p = os.path.join(rdir, f)
            if os.path.isfile(p):
                out[(region, f)] = p
    return out


def md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def internal(path):
    """internalField values, or None if the file has no scalar list."""
    with open(path) as fh:
        txt = fh.read()
    m = re.search(r"internalField\s+uniform\s+([-0-9.eE+]+)\s*;", txt)
    if m:
        return [float(m.group(1))]
    m = re.search(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*\s*(\d+)\s*\(",
                  txt)
    if not m:
        return None
    start = txt.index("(", m.end() - 1) + 1
    depth = 1
    i = start
    while depth and i < len(txt):
        if txt[i] == "(":
            depth += 1
        elif txt[i] == ")":
            depth -= 1
        i += 1
    body = txt[start:i - 1].replace("(", " ").replace(")", " ")
    return [float(v) for v in body.split()]


def compare(a, b):
    ta, tb = time_dirs(a), time_dirs(b)
    common = [t for t in ta if t in tb]
    n_files = 0
    n_byte_diff = 0
    worst = []          # (rel_range, region, field, time)
    for t in common:
        fa, fb = region_fields(a, t), region_fields(b, t)
        for key in sorted(set(fa) & set(fb)):
            n_files += 1
            if md5(fa[key]) == md5(fb[key]):
                continue
            n_byte_diff += 1
            va, vb = internal(fa[key]), internal(fb[key])
            if va is None or vb is None or len(va) != len(vb):
                worst.append((float("nan"), key[0], key[1], t))
                continue
            rng = max(va) - min(va)
            dmax = max(abs(x - y) for x, y in zip(va, vb))
            rel = dmax / rng if rng > 0 else float("inf") if dmax else 0.0
            worst.append((rel, key[0], key[1], t))
    worst.sort(reverse=True, key=lambda r: (-1 if r[0] != r[0] else r[0]))
    return n_files, n_byte_diff, worst


runs = sys.argv[1:]
print("=" * 78)
print("V-18 Q1: run-to-run reproducibility of V-08")
print("=" * 78)
for a, b in itertools.combinations(runs, 2):
    na, nb = os.path.basename(a.rstrip("/")), os.path.basename(b.rstrip("/"))
    n_files, n_diff, worst = compare(a, b)
    print()
    print(f"--- {na} against {nb} ---")
    print(f"    files compared: {n_files}     byte-identical: "
          f"{n_files - n_diff}     differing: {n_diff}")
    if not n_diff:
        print("    IDENTICAL byte for byte")
        continue
    print("    largest differences as a fraction of the field range:")
    for rel, region, field, t in worst[:8]:
        print(f"      {rel:.4e}   {region}/{field}  at t = {t}")
