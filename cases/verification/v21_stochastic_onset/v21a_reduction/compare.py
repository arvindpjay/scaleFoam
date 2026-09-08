#!/usr/bin/env python3
"""V-21a acceptance: every field the reference run writes must be identical,
byte for byte, to the field the closure writes at its deterministic limits.

The comparison walks the written time directories of every V-15 pass and
checksums each field file.  The fields the closure adds of its own are listed
separately: a reference run could not have written them, so they are excluded
from the identity and reported as new output.
"""
import hashlib
import os
import sys

SOC_FIELDS = ("onsetThreshold", "nucleationTime", "coverage",
              "attachmentEfficiency", "depositPorosity",
              "depositKappaEffField", "CaCO3susp", "suspendedSource")
SKIP_PREFIX = ("log.", "allrun")


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 16), b""):
            h.update(block)
    return h.hexdigest()


def field_map(root):
    """Relative path -> checksum for every field file under a work directory's
    saved passes.  Time directories are the numeric ones; 0.orig is not one."""
    out = {}
    for pas in sorted(os.listdir(root)):
        if not pas.startswith("pass_"):
            continue
        pdir = os.path.join(root, pas)
        for dirpath, _dirnames, filenames in os.walk(pdir):
            for fn in filenames:
                if fn.startswith(SKIP_PREFIX):
                    continue
                full = os.path.join(dirpath, fn)
                rel = os.path.relpath(full, root)
                out[rel] = digest(full)
    return out


def compare(a_name, a, b_name, b):
    """b is the run under test, a the reference."""
    only_a = sorted(set(a) - set(b))
    only_b = sorted(set(b) - set(a))
    new_soc = [p for p in only_b if os.path.basename(p) in SOC_FIELDS]
    unexpected_b = [p for p in only_b if os.path.basename(p) not in SOC_FIELDS]
    differing = sorted(p for p in set(a) & set(b) if a[p] != b[p])
    common = len(set(a) & set(b))

    ok = not differing and not only_a and not unexpected_b
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {b_name} against {a_name}")
    print(f"       {common} field files compared by SHA-256, "
          f"{len(differing)} differ")
    if differing:
        for p in differing[:20]:
            print(f"       DIFFERS: {p}")
    if only_a:
        for p in only_a[:20]:
            print(f"       MISSING from {b_name}: {p}")
    if unexpected_b:
        for p in unexpected_b[:20]:
            print(f"       UNEXPECTED in {b_name}: {p}")
    if new_soc:
        print(f"       {len(new_soc)} new diagnostic files the closure writes "
              f"({', '.join(sorted(set(os.path.basename(p) for p in new_soc)))})"
              ", excluded from the identity")
    return ok


print("=== V-21a: the closure at its deterministic limits ===\n")

if not os.path.isdir("work_off") or not os.path.isdir("work_lim"):
    print("work_off or work_lim missing; run ./Allrun first")
    sys.exit(1)

off = field_map("work_off")
lim = field_map("work_lim")
results = [compare("closure off", off, "closure at its limits", lim)]

if os.path.isdir("work_ref"):
    ref = field_map("work_ref")
    results.append(compare("pre-closure binary", ref, "closure off", off))
    results.append(
        compare("pre-closure binary", ref, "closure at its limits", lim))
else:
    print("\n       No work_ref: set REF_BIN_DIR to compare against the "
          "binary built before the closure existed.")

print("\n=== summary ===")
for r, name in zip(results, ["limits vs off", "off vs pre-closure",
                             "limits vs pre-closure"]):
    print(f"  {'PASS' if r else 'FAIL'}  {name}")
print(f"  {sum(results)}/{len(results)} passed")
sys.exit(0 if all(results) else 1)
