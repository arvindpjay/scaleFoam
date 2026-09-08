#!/usr/bin/env python3
"""
Correct two descriptions in the anchor family's case files, changing no
executed value.

Defect 1, the heated length.  Fifty-eight tracked mesh dictionaries carry the
line

    //   Length:   0 < x < 0.215 m  (15 mm unheated inlet + 200 mm heated)

while the heatedWall patch in each is faces (0 1 7 6), the entire bottom face
of the solid, and the solid's changeDictionaryDict applies the flux over all of
it.  There is no unheated inlet in any of them.  The comment is replaced by a
statement of what the mesh does; six READMEs that repeat it as fact are
corrected with them.

Defect 2, the retired calibration in the input-file headers.  Every
w03_fouling.pqi of the family states Ea = 48000 J/mol and a target of 29 um/day
in its header.  ADR-065 replaced the activation energy and ADR-067 retired the
target.  The correction is per file: each header is made to state the values
that file's own -parms line executes.  A blanket substitution would be wrong,
because the executed values genuinely differ across the family: the legacy
cases run 48000, the mesh-study family runs 54000, and the activation-energy
pairs run 147700.

Nothing outside a comment is touched.  Verify with

    git diff -U0 | grep '^[+-]' | grep -v '^[+-][+-]' | grep -v '^[+-][[:space:]]*#' \\
        | grep -v '^[+-][[:space:]]*//'

which must print nothing.

    python3 fix_record_defects.py --dry-run
    python3 fix_record_defects.py
"""

import argparse
import os
import re
import subprocess
import sys

ROOT = subprocess.run(["git", "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True,
                      cwd=os.path.dirname(os.path.abspath(__file__))
                      ).stdout.strip()

MESH_OLD = ("//   Length:   0 < x < 0.215 m  "
            "(15 mm unheated inlet + 200 mm heated)")
MESH_NEW = ("//   Length:   0 < x < 0.215 m  (heated over the whole length:\n"
            "//             patch heatedWall is faces (0 1 7 6), the entire\n"
            "//             bottom face of the solid, and the flux is applied\n"
            "//             over all of it)")

TARGET_CACO3 = "1.3468e-06"
TARGET_UMDAY = "42.9"
TARGET_WET = "7.38e-06"

TARGET_BLOCK = (
    "# TARGET (ADR-067 Decision 1, unrounded): "
    f"{TARGET_CACO3} kg/(m2 s) on the\n"
    f"# CaCO3 basis, which is {TARGET_UMDAY} um/day of dense calcite at 2710 "
    "kg/m3 and\n"
    f"# {TARGET_WET} kg/(m2 s) on the wet-layer basis of Paakkonen 2016 "
    "Fig. 5.\n")

# READMEs that state the unheated inlet as fact, and the replacement text.
README_SUBS = [
    ("cases/validation/paakkonen/m1a_mesh_study/README.md",
     "substrate 2 mm of stainless steel, 15 mm unheated inlet then a 200 mm heated",
     "substrate 2 mm of stainless steel, heated over the whole 215 mm"),
    ("cases/validation/paakkonen/ea147t_pair/README.md",
     "substrate, 15 mm unheated inlet then a 200 mm heated plate, one cell in the",
     "substrate, heated over the whole 215 mm, one cell in the"),
    ("cases/validation/paakkonen/w03_isothermal/README.md",
     "| Channel length | 215 mm (15 mm unheated + 200 mm heated) |",
     "| Channel length | 215 mm, heated over its whole length |"),
    ("cases/validation/paakkonen/w03t_baseline/README.md",
     "| Channel length | 215 mm (15 mm unheated + 200 mm heated) |",
     "| Channel length | 215 mm, heated over its whole length |"),
    ("cases/validation/paakkonen/w04_cht/README.md",
     "| Channel length | 215 mm (15 mm unheated + 200 mm heated) |",
     "| Channel length | 215 mm, heated over its whole length |"),
    ("cases/validation/paakkonen/w04_cht/README.md",
     "6. **Geometry corrected**: 215 mm domain matches Paakkonen thesis "
     "geometry (H=19 mm, L=200 mm heated + 15 mm unheated).",
     "6. **Geometry corrected**: 215 mm domain, H = 19 mm, heated over its "
     "whole length; the test section's own plate is 200 mm after a 540 mm approach.",),
    ("cases/validation/paakkonen/w04_cht_recheck/README.md",
     "| Channel length | 215 mm (15 mm unheated + 200 mm heated) |",
     "| Channel length | 215 mm, heated over its whole length |"),
    ("cases/validation/paakkonen/w04_cht_recheck/README.md",
     "6. **Geometry corrected**: 215 mm domain matches Paakkonen thesis "
     "geometry (H=19 mm, L=200 mm heated + 15 mm unheated).",
     "6. **Geometry corrected**: 215 mm domain, H = 19 mm, heated over its "
     "whole length; the test section's own plate is 200 mm after a 540 mm approach."),
]


def tracked(pattern):
    out = subprocess.run(["git", "ls-files"], capture_output=True, text=True,
                         cwd=ROOT).stdout.splitlines()
    return [p for p in out if re.search(pattern, p)]


def executed_parms(text):
    """The A_r, Ea, n and a_v the file's own -parms line runs."""
    m = re.search(r"^\s*-parms\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$",
                  text, re.M)
    return m.groups() if m else None


def fix_mesh(path, dry):
    p = os.path.join(ROOT, path)
    txt = open(p).read()
    if MESH_OLD not in txt:
        return False
    if not dry:
        open(p, "w").write(txt.replace(MESH_OLD, MESH_NEW))
    return True


def fix_pqi(path, dry):
    p = os.path.join(ROOT, path)
    txt = open(p).read()
    parms = executed_parms(txt)
    if parms is None:
        return "no -parms line"
    a_r, e_a, n, a_v = parms
    orig = txt

    # The activation-energy line, with the attribution kept only where the
    # file still executes the value it attributes.
    def ea_line(m):
        tail = m.group(1) or ""
        if e_a == "48000":
            return f"#   Ea   = {e_a} J/mol (Inskeep & Bloom 1985){tail}"
        return f"#   Ea   = {e_a} J/mol{tail}"

    txt = re.sub(r"#\s+Ea\s+=\s+\d+\s+J/mol\s*\(Inskeep & Bloom \d+\)"
                 r"( \(\S+ only\))?", ea_line, txt)
    txt = re.sub(r"#\s+A_r\s+=\s+\S+\s+mol/\(m2 s\)(\s+\[[^\]]*\])?",
                 f"#   A_r  = {a_r} mol/(m2 s)", txt)
    txt = re.sub(r"#\s+a_v\s+=\s+\S+\s+1/m", f"#   a_v  = {a_v} 1/m", txt)
    txt = re.sub(r"#\s+n\s+=\s+\S+\s+\(Nancollas & Reddy \d+\)",
                 f"#   n    = {n} (Nancollas & Reddy 1971)", txt)

    # The retired target, wherever it is stated.
    txt = re.sub(r"# target 29 um/day from Paakkonen Re=6000, q''=49 kW/m2\):",
                 "# against the target below):", txt)
    txt = re.sub(r"# at A_r=[\d.]+, target 29 um/day from Paakkonen Re=6000, "
                 r"q''=49 kW/m2\):",
                 "# against the target below):", txt)
    txt = re.sub(r"# simulation steady state of [\d.]+ um/day against a "
                 r"then-target of 29 um/day at\n"
                 r"# Re = 6000, q'' = 49 kW/m2; Ea was 48000 J/mol "
                 r"\(Inskeep and Bloom 1985\)\.",
                 "# simulation steady state against a then-current target; the "
                 "values this file\n# executes are stated above and the "
                 "current target below.", txt)

    # Drop the Inskeep and Bloom reference where the file no longer runs its
    # value; keep it where it does.
    if e_a != "48000":
        txt = re.sub(r"#\s+Inskeep & Bloom \(1985\), Geochim\. Cosmochim\. "
                     r"Acta 49\(10\), 2165-2180\n", "", txt)

    # State the current target once, immediately before the RATES block.
    if "TARGET (ADR-067" not in txt:
        m = re.search(r"^RATES\s*$", txt, re.M)
        if m:
            txt = txt[:m.start()] + TARGET_BLOCK + "\n" + txt[m.start():]

    if txt == orig:
        return "unchanged"
    if not dry:
        open(p, "w").write(txt)
    return f"A_r {a_r}, Ea {e_a}, n {n}, a_v {a_v}"


def fix_readmes(dry):
    done = []
    for path, old, new in README_SUBS:
        p = os.path.join(ROOT, path)
        if not os.path.exists(p):
            continue
        txt = open(p).read()
        if old not in txt:
            continue
        if not dry:
            open(p, "w").write(txt.replace(old, new))
        done.append(path)
    return done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    dry = args.dry_run

    meshes = [p for p in tracked(r"system/blockMeshDict$")
              if MESH_OLD in open(os.path.join(ROOT, p)).read()]
    print(f"mesh dictionaries with the false heated-length comment: "
          f"{len(meshes)}")
    by_area = {}
    for p in meshes:
        by_area["/".join(p.split("/")[:3])] = \
            by_area.get("/".join(p.split("/")[:3]), 0) + 1
    for k in sorted(by_area):
        print(f"    {by_area[k]:3d}  {k}")
    for p in meshes:
        fix_mesh(p, dry)

    # pm_anchor is excluded: its own generator already writes headers that
    # state the values each file executes.
    pqis = [p for p in tracked(r"(cases/(validation/paakkonen|sensitivity"
                               r"|tests)/.*|chemistry/scaleFoam_fouling)"
                               r"\.pqi$")
            if "/pm_anchor/" not in p]
    print(f"\ninput files whose header is set to their own executed values: "
          f"{len(pqis)}")
    counts = {}
    for p in pqis:
        r = fix_pqi(p, dry)
        counts[r] = counts.get(r, 0) + 1
    for k in sorted(counts, key=lambda s: -counts[s]):
        print(f"    {counts[k]:3d}  {k}")

    rd = fix_readmes(dry)
    print(f"\nREADMEs corrected: {len(rd)}")
    for p in sorted(set(rd)):
        print(f"    {p}")

    if dry:
        print("\ndry run: nothing written")


if __name__ == "__main__":
    main()
