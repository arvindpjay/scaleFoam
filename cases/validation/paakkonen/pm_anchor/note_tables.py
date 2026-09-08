"""Render the results tables of the rebuilt-anchor evidence note from results.csv.

Reads results.csv in this directory and prints the markdown tables that
the research repository carries. Kept beside post.py so the
note and the table cannot drift apart.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def sci(x, sig=6):
    """LaTeX scientific notation, safe for Obsidian inline math."""
    if x == 0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10 ** e
    return f"{m:.{sig - 1}f}\\times10^{{{e}}}"


def main():
    ar147 = sys.argv[1] if len(sys.argv) > 1 else "3.6914e14"
    ar147_tex = sci(float(ar147), 5)

    rows = {r["case"]: r for r in csv.DictReader(open(os.path.join(HERE, "results.csv")))}

    meta = [
        ("d54_v020", "0.20", "6000", "base", "54", "1.366", "one wall"),
        ("d54_v027", "0.27", "8000", "base", "54", "1.366", "one wall"),
        ("d54_v033", "0.33", "10000", "base", "54", "1.366", "one wall"),
        ("d54_v040", "0.40", "12000", "base", "54", "1.366", "one wall"),
        ("f147_v020", "0.20", "6000", "base", "147.7", ar147_tex, "one wall"),
        ("f147_v027", "0.27", "8000", "base", "147.7", ar147_tex, "one wall"),
        ("f147_v033", "0.33", "10000", "base", "147.7", ar147_tex, "one wall"),
        ("f147_v040", "0.40", "12000", "base", "147.7", ar147_tex, "one wall"),
        ("sym54_v020", "0.20", "6000", "base", "54", "1.366", "both walls"),
        ("sym54_v027", "0.27", "8000", "base", "54", "1.366", "both walls"),
        ("sym54_v033", "0.33", "10000", "base", "54", "1.366", "both walls"),
        ("sym54_v040", "0.40", "12000", "base", "54", "1.366", "both walls"),
        ("w1_v020", "0.20", "6000", "closed", "54", "1.366", "one wall"),
        ("w2_v020", "0.20", "6000", "open air", "54", "1.366", "one wall"),
        ("d54_v018", "0.18", "-", "base", "54", "1.366", "one wall"),
        ("d54_v024", "0.24", "-", "base", "54", "1.366", "one wall"),
        ("d54_v029", "0.29", "-", "base", "54", "1.366", "one wall"),
        ("d54_v035", "0.35", "-", "base", "54", "1.366", "one wall"),
        ("oldgeom_ref", "0.127", "-", "base", "54", "1.366", "one wall"),
    ]

    head = ("| leg | $v$, m/s | test section label | water | heated | $E_a$, kJ/mol | "
            "$A_r$, mol/(m² s) | rate, kg/(m² s) CaCO₃ | µm/day | of target | "
            "plate-mean $T_w$, °C | $\\Omega_w$ | drift |")
    print(head)
    print("|" + "---|" * 13)
    for case, v, label, water, ea, ar, heated in meta:
        r = rows.get(case)
        if r is None:
            continue
        drift = max(abs(float(r[k])) for k in
                    ("cons_C_Ca_pct", "cons_C_C4_pct", "cons_C_Na_pct", "cons_C_Cl_pct"))
        arcell = f"${ar}$" if "times" in ar else ar
        print(f"| `{case}` | {v} | {label} | {water} | {heated} | {ea} | {arcell} | "
              f"${sci(float(r['rate']))}$ | {float(r['um_day']):.3f} | "
              f"{float(r['ratio_target']):.4f} | {float(r['T_mean']) - 273.15:.3f} | "
              f"{float(r['omega_wall_mean']):.3f} | {drift:.4f} % |")

    print()
    print(f"largest conservation drift over any leg: "
          f"{max(max(abs(float(r[k])) for k in ('cons_C_Ca_pct','cons_C_C4_pct','cons_C_Na_pct','cons_C_Cl_pct')) for r in rows.values()):.4f} %")


if __name__ == "__main__":
    main()
