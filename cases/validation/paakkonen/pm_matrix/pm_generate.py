#!/usr/bin/env python3
"""
Generate the flux and calcium matrix (track M2 of the Paakkonen match
programme) from M0's own generator.

Reuses ../pm_anchor/pm_generate.py unmodified except for four path
constants, monkey-patched here so that every run directory lands under
pm_matrix/ instead of pm_anchor/: the mesh-study template
(../m1a_mesh_study/level2) is shared and untouched; the inlet precursor
profiles are M0's own (every leg in this track runs at 0.20 m/s, the
precursor pm_anchor/precursor/oneside_v200 already supplies that profile,
so none is regenerated); the water table and the seed table are this
track's own, water/compositions.csv and water/seeds.csv.

Eighteen legs: three heat fluxes (52.5, 59.2, 61.8 kW/m2) at 0.20 m/s on the
base water, the 2015 worked-example condition (0.267 m/s, 57.6 kW/m2), T3
re-based to the test section's Re 8000 column at 0.27 m/s (52.5 and 59.2 kW/m2), and
three calcium levels (2.0, 3.4, 4.8 mmol/L) at 55 kW/m2 -- each at both the
declared calibration (Ea 54 kJ/mol, A_r 1.366) and the anchor-fitted
calibration (Ea 147.7 kJ/mol, A_r landed by M0 at 3.6914e14).

    python3 pm_generate.py --all
    python3 pm_generate.py --only q525_d54 q525_f147
"""
import argparse
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))

_spec = importlib.util.spec_from_file_location(
    "pm_anchor_generate", os.path.join(ANCHOR, "pm_generate.py"))
mg = importlib.util.module_from_spec(_spec)
sys.modules["pm_anchor_generate"] = mg
_spec.loader.exec_module(mg)

# Point the generator's own path constants at this track instead of pm_anchor.
# mg.TEMPLATE (../m1a_mesh_study/level2) is unchanged: both tracks share it.
mg.HERE = HERE
mg.PRECURSOR = os.path.join(ANCHOR, "precursor")
mg.WATER_CSV = os.path.join(HERE, "water", "compositions.csv")
mg.SEED_CSV = os.path.join(HERE, "water", "seeds.csv")

AR_147 = "3.6914e14"   # landed by M0 at 0.20 m/s, base water, 49.3 kW/m2

# name, velocity, flux [W/m2], water key, Ea [J/mol], A_r [mol/(m2 s)]
FAMILY = [
    # --- T3: heat-flux dependence at 0.20 m/s, base water ---
    ("q525_d54",  0.20, 52500.0, "base", 54000,  "1.366"),
    ("q525_f147", 0.20, 52500.0, "base", 147700, AR_147),
    ("q592_d54",  0.20, 59200.0, "base", 54000,  "1.366"),
    ("q592_f147", 0.20, 59200.0, "base", 147700, AR_147),
    ("q618_d54",  0.20, 61800.0, "base", 54000,  "1.366"),
    ("q618_f147", 0.20, 61800.0, "base", 147700, AR_147),
    # --- T1a: the 2015 worked example, 0.267 m/s, 57.6 kW/m2. Run at 0.27
    # m/s (1.1 % high, inside the test section's own +/-10 % velocity uncertainty,
    # REBUILT-ANCHOR-SPEC.md section 11) so the leg reuses M0's own v270
    # inlet precursor rather than needing a fifth one at 0.267 exactly. ---
    ("d54_v027_q576",  0.27, 57600.0, "base", 54000,  "1.366"),
    ("f147_v027_q576", 0.27, 57600.0, "base", 147700, AR_147),
    # --- T3 re-based to the test section's Re 8000 column (0.27 m/s): 52.5 and 59.2
    # kW/m2, alongside the already-run 49.3 kW/m2 pair in pm_anchor
    # (d54_v027 / f147_v027). Reuses the same oneside_v270 precursor as the
    # T1a pair above. ---
    ("q525_d54_v027",  0.27, 52500.0, "base", 54000,  "1.366"),
    ("q525_f147_v027", 0.27, 52500.0, "base", 147700, AR_147),
    ("q592_d54_v027",  0.27, 59200.0, "base", 54000,  "1.366"),
    ("q592_f147_v027", 0.27, 59200.0, "base", 147700, AR_147),
    # --- T5: calcium dependence at 0.20 m/s, 55 kW/m2 ---
    ("ca20_d54",  0.20, 55000.0, "ca20", 54000,  "1.366"),
    ("ca20_f147", 0.20, 55000.0, "ca20", 147700, AR_147),
    ("ca34_d54",  0.20, 55000.0, "ca34", 54000,  "1.366"),
    ("ca34_f147", 0.20, 55000.0, "ca34", 147700, AR_147),
    ("ca48_d54",  0.20, 55000.0, "ca48", 54000,  "1.366"),
    ("ca48_f147", 0.20, 55000.0, "ca48", 147700, AR_147),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--endtime", type=float, default=1205.0)
    args = ap.parse_args()

    if not os.path.isdir(mg.TEMPLATE):
        sys.exit(f"template case not found: {mg.TEMPLATE}")
    if not os.path.exists(mg.WATER_CSV):
        sys.exit(f"water table not found: {mg.WATER_CSV}\n"
                 f"run water/reader_db.py then water/run_precursor.py")

    if not (args.all or args.only):
        sys.exit("pass --all or --only <names>")
    want = set(args.only) if args.only else None

    rows = []
    for name, vel, flux, water, ea, ar in FAMILY:
        if want is not None and name not in want:
            continue
        rows.append(mg.make_run(
            name, vel, ea, ar, "oneside", water, "on",
            flux=flux, endtime=args.endtime, threads=args.threads,
            purpose=(f"Track M2 leg: v={vel} m/s, q={flux/1000:.1f} kW/m2, "
                     f"water {water}, Ea {ea} J/mol.")))

    print(f"{'run':16s} {'U':>6s} {'water':>6s} {'Ea':>7s} {'A_r':>11s} "
          f"{'Ny':>4s} {'cells':>7s} {'dy1 [um]':>9s} {'endTime':>8s}")
    for r in rows:
        print(f"{r['name']:16s} {r['velocity']:6.3f} {r['water']:>6s} "
              f"{r['e_a']:7d} {r['a_r']:>11s} {r['ny']:4d} {r['cells']:7d} "
              f"{r['dy1']*1e6:9.4f} {r['endtime']:8.1f}")


if __name__ == "__main__":
    main()
