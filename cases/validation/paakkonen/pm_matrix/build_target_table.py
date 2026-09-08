#!/usr/bin/env python3
"""
Merge track M0's velocity legs and this track's flux and calcium legs into
one target table, one row per measured target point.

Every rate is reported on the wet-layer basis (x 5.48 over CaCO3, ADR-067),
which is the basis every source figure this track compares against is drawn
on. Ratio columns are model/measured.

    python3 build_target_table.py            # writes target_table.csv
"""
import csv
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))
WET_FACTOR = 5.48

RES_ANCHOR = os.path.join(ANCHOR, "results.csv")
RES_MATRIX = os.path.join(HERE, "results.csv")


def commit(path):
    try:
        return subprocess.check_output(
            ["git", "-C", path, "log", "-1", "--format=%h"],
            text=True).strip()
    except Exception:
        return "?"


def read_results(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            out[r["case"]] = r
    return out


def rate_wet(res, case):
    r = res.get(case)
    if not r or r.get("status") != "ok" or not r.get("rate"):
        return None
    return float(r["rate"]) * WET_FACTOR * 1e6   # 1e-6 kg/(m2 s)


# target_id, condition, measured, bound, declared_case, af_case, source
ROWS = [
    ("T1a", "0.27 m/s (worked example 0.267), 57.6 kW/m2, base water",
     5.60, 1.00, "matrix",
     "d54_v027_q576", "f147_v027_q576",
     "Paakkonen 2015 sec 4.1.2; 2012 Fig. 6/Table 1"),
    ("T1b", "0.20 m/s, 49.3 kW/m2, base water",
     7.40, 1.10, "anchor_family",
     "d54_v020", "f147_v020",
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel"),
    ("T2", "0.27 m/s, 49.3 kW/m2 (test section label 8000)",
     0.90, 0.30, "anchor_family",
     "d54_v027", "f147_v027",
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel"),
    ("T2", "0.33 m/s, 49.3 kW/m2 (test section label 10000)",
     0.65, 0.35, "anchor_family",
     "d54_v033", "f147_v033",
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel"),
    ("T2", "0.40 m/s, 49.3 kW/m2 (test section label 12000)",
     0.40, 0.20, "anchor_family",
     "d54_v040", "f147_v040",
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel"),
    ("T3", "0.20 m/s, 52.5 kW/m2",
     5.30, 1.20, "matrix",
     "q525_d54", "q525_f147",
     "Paakkonen 2016 Fig. 5, 52.5 kW/m2 panel"),
    ("T3", "0.20 m/s, 59.2 kW/m2",
     8.10, 1.60, "matrix",
     "q592_d54", "q592_f147",
     "Paakkonen 2016 Fig. 5, 59.2 kW/m2 panel (primary Re-6000 point)"),
    ("T3", "0.20 m/s, 61.8 kW/m2",
     22.00, 1.20, "matrix",
     "q618_d54", "q618_f147",
     "Paakkonen 2016 Fig. 5, 62 kW/m2 panel"),
    # --- T3 re-based to the test section's Re 8000 column (0.27 m/s), the primary
    # comparison per PAAKKONEN-MATCH-EXECUTION.md section 2; mutually
    # consistent with 2012 Fig. 9. The 49.3 kW/m2 point is the same leg
    # already cited under T2 above (d54_v027 / f147_v027, pm_anchor). ---
    ("T3", "0.27 m/s, 49.3 kW/m2 (test section label 8000)",
     0.90, 0.30, "anchor_family",
     "d54_v027", "f147_v027",
     "Paakkonen 2016 Fig. 5, 50 kW/m2 panel, Re 8000"),
    ("T3", "0.27 m/s, 52.5 kW/m2 (test section label 8000)",
     0.95, 0.30, "matrix",
     "q525_d54_v027", "q525_f147_v027",
     "Paakkonen 2016 Fig. 5, 52.5 kW/m2 panel, Re 8000 "
     "(second of two digitised EXP points; the panel also carries "
     "1.80 +/- 0.90)"),
    ("T3", "0.27 m/s, 59.2 kW/m2 (test section label 8000)",
     2.90, 0.60, "matrix",
     "q592_d54_v027", "q592_f147_v027",
     "Paakkonen 2016 Fig. 5, 59.2 kW/m2 panel, Re 8000"),
]

# T5 rows are appended by the caller once the measured slopes are known
# (they come from the figure script's own regression, not a single digitised
# point), via append_t5().


def main():
    res_anchor = read_results(RES_ANCHOR)
    res_matrix = read_results(RES_MATRIX)
    c_anchor = commit(ANCHOR)
    c_matrix = commit(HERE)

    out_rows = []
    for tid, cond, meas, bound, fam, d54c, f147c, src in ROWS:
        res = res_anchor if fam == "anchor_family" else res_matrix
        commit_hash = c_anchor if fam == "anchor_family" else c_matrix
        rd = rate_wet(res, d54c)
        rf = rate_wet(res, f147c)
        lo, hi = meas - bound, meas + bound
        out_rows.append(dict(
            target=tid, condition=cond,
            measured_wet_e6=meas, bound_e6=bound,
            declared_case=d54c, declared_wet_e6=(f"{rd:.4f}" if rd else ""),
            declared_ratio=(f"{rd/meas:.4f}" if rd else ""),
            declared_inside=("yes" if rd and lo <= rd <= hi else "no"),
            anchor_fitted_case=f147c,
            anchor_fitted_wet_e6=(f"{rf:.4f}" if rf else ""),
            anchor_fitted_ratio=(f"{rf/meas:.4f}" if rf else ""),
            anchor_fitted_inside=("yes" if rf and lo <= rf <= hi else "no"),
            commit=commit_hash, window="605-1205 s", basis="wet-layer 1e-6 kg/(m2 s)",
            source=src))
    return out_rows, res_matrix, c_matrix


def append_t5(out_rows, res_matrix, c_matrix, measured_by_ca):
    """measured_by_ca: {2.0: rate_wet_e6, 3.4: ..., 4.8: ...}, plus bound=None
    (T5 has no single-point 95% bound; the comparison is the slope itself)."""
    sim = {2.0: ("ca20_d54", "ca20_f147"),
           3.4: ("ca34_d54", "ca34_f147"),
           4.8: ("ca48_d54", "ca48_f147")}
    for ca, meas in measured_by_ca.items():
        d54c, f147c = sim[ca]
        rd = rate_wet(res_matrix, d54c)
        rf = rate_wet(res_matrix, f147c)
        out_rows.append(dict(
            target="T5", condition=f"0.20 m/s, 55 kW/m2, Ca {ca} mmol/L",
            measured_wet_e6=f"{meas:.4f}", bound_e6="n/a (slope fit, no 95% bound reported)",
            declared_case=d54c, declared_wet_e6=(f"{rd:.4f}" if rd else ""),
            declared_ratio=(f"{rd/meas:.4f}" if rd else ""),
            declared_inside="n/a",
            anchor_fitted_case=f147c,
            anchor_fitted_wet_e6=(f"{rf:.4f}" if rf else ""),
            anchor_fitted_ratio=(f"{rf/meas:.4f}" if rf else ""),
            anchor_fitted_inside="n/a",
            commit=c_matrix, window="605-1205 s", basis="wet-layer 1e-6 kg/(m2 s)",
            source="Paakkonen 2016 Fig. 8, Rf(t) slope converted "
                   "(lambda_f*rho_f=1067, /5.48)"))


COLS = ["target", "condition", "measured_wet_e6", "bound_e6",
        "declared_case", "declared_wet_e6", "declared_ratio", "declared_inside",
        "anchor_fitted_case", "anchor_fitted_wet_e6", "anchor_fitted_ratio",
        "anchor_fitted_inside", "commit", "window", "basis", "source"]


def write_csv(rows, path):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"wrote {path}: {len(rows)} rows")


if __name__ == "__main__":
    rows, res_matrix, c_matrix = main()
    # T5 measured slopes are filled in by note_tables / the figure script's
    # own regression; if results.csv already has the calcium legs, run
    # pm04_rate_vs_calcium.py first and paste its printed measured rates here,
    # or import it directly:
    try:
        phd = os.environ.get("PHD_REPO", os.path.dirname(os.path.abspath(__file__)))
        sys.path.insert(0, os.path.join(phd, "writing", "figures", "scripts"))
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "pm04", os.path.join(phd, "writing", "figures", "scripts",
                                 "pm04_rate_vs_calcium.py"))
        pm04 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(pm04)
        curves = pm04.read_curves()
        measured_by_ca = {}
        for ca in pm04.CA_LEVELS:
            slope_h, intercept, r2, n = pm04.fit_slope(
                curves[ca], pm04.FIT_T0, pm04.FIT_T1)
            slope_s = slope_h / 3600.0
            rate_wet_ = slope_s * pm04.LAMBDA_RHO_F * 1e6   # 1e-6 kg/(m2 s)
            measured_by_ca[ca] = rate_wet_
        append_t5(rows, res_matrix, c_matrix, measured_by_ca)
    except Exception as e:
        print(f"warning: could not compute T5 measured rates: {e}",
              file=sys.stderr)

    write_csv(rows, os.path.join(HERE, "target_table.csv"))
