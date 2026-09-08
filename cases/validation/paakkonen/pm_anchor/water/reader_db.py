#!/usr/bin/env python3
"""
Build a standalone-reader copy of the project's PHREEQC database.

The solver reads chemistry/phreeqc.dat unmodified through PhreeqcRM.  Reading
the same thermodynamics from a standalone IPhreeqc needs two blocks removed,
because the older parser bundled with the reader rejects them:

    GAS_BINARY_PARAMETERS   binary interaction parameters for high-pressure
                            gas mixtures
    MEAN_GAMMAS             mean ionic activity coefficients of salts

Neither is consulted for a dilute calcium-carbonate solution at one
atmosphere, so the calcite and carbon-dioxide constants the precursor uses are
the file's own.  Nothing else is changed, and the file is transcoded from
Latin-1 to UTF-8 so the degree sign in the calcite comment survives.

    python3 reader_db.py                 # writes phreeqc_reader.dat here
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..",
                                   "chemistry", "phreeqc.dat"))
DST = os.path.join(HERE, "phreeqc_reader.dat")

DROP = ("GAS_BINARY_PARAMETERS", "MEAN_GAMMAS")

# Top-level PHREEQC data-block keywords.  A removed block ends at the next one
# of these; matching against a fixed list keeps a salt formula such as KOH
# or H2SO4, which have the shape of a keyword, from ending a block early.
KEYWORDS = {
    "SOLUTION_MASTER_SPECIES", "SOLUTION_SPECIES", "PHASES",
    "EXCHANGE_MASTER_SPECIES", "EXCHANGE_SPECIES",
    "SURFACE_MASTER_SPECIES", "SURFACE_SPECIES",
    "GAS_BINARY_PARAMETERS", "MEAN_GAMMAS", "RATES", "LLNL_AQUEOUS_MODEL_PARAMETERS",
    "PITZER", "SIT", "ISOTOPES", "CALCULATE_VALUES", "NAMED_EXPRESSIONS",
    "END",
}


def main():
    if not os.path.exists(SRC):
        sys.exit(f"database not found: {SRC}")
    lines = open(SRC, encoding="latin-1").read().splitlines()
    out, skipping = [], False
    for line in lines:
        head = line.split()[0] if line.split() else ""
        if head in DROP:
            skipping = True
            out.append(f"# {line}   (block removed for the standalone reader)")
            continue
        if skipping:
            if head in KEYWORDS and not line[:1].isspace():
                skipping = False
            else:
                continue
        out.append(line)
    with open(DST, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    print(f"wrote {DST}: {len(out)} lines from {len(lines)}")


if __name__ == "__main__":
    main()
