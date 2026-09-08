#!/usr/bin/env python3
"""
Batch D: land the pre-exponential on the 0.27, 0.33 and 0.40 m/s series.

The matrix track found every Reynolds-6000 point of Paakkonen 2016 Fig. 5
sitting three to four times above the test section's own Fig. 8 resistance slope at
0.20 m/s and 55 kW/m2 (1.95e-6 wet), while the 0.27 m/s column and the 2012
Fig. 9 points agree with one another.  The 0.20 m/s column is therefore treated
as suspect and the anchor-fitted pre-exponential is landed on the series.

The landing criterion is that the geometric mean of the three ratios
ours/measured over 0.27, 0.33 and 0.40 m/s at 49.3 kW/m2 equals one, to within
3 per cent.  The free parameter is A_r at a fixed activation energy of
147,700 J/mol.

The step is taken on the locally measured elasticity

    eps = d ln(rate) / d ln(A_r),

read between the two most recent attempts, the way track M0 landed the 0.20 m/s
point.  The elasticity is the transport damping and it is not a constant, so no
single slope is carried across the family.

    python3 land_d.py --legs f147_v027 f147_v033 f147_v040 --source anchor
    python3 land_d.py --legs d1a1_v027 d1a1_v033 d1a1_v040 --ar 1.40e15 \
                      --prev-legs f147_v027 f147_v033 f147_v040 \
                      --prev-ar 3.6914e14 --prev-source anchor
"""

import argparse
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHOR = os.path.abspath(os.path.join(HERE, "..", "pm_anchor"))

_spec = importlib.util.spec_from_file_location(
    "pmc_post", os.path.join(HERE, "post.py"))
pmc = importlib.util.module_from_spec(_spec)
sys.modules["pmc_post"] = pmc
_spec.loader.exec_module(pmc)

# Paakkonen 2016 Fig. 5, the 50 kW/m2 panel, wet-layer basis in 1e-6 kg/(m2 s),
# with the bounds as plotted.  The 0.20 m/s point is deliberately absent.
SERIES = [(0.27, 0.90, 0.30), (0.33, 0.65, 0.35), (0.40, 0.40, 0.20)]


def rate_wet(case, source):
    if source == "anchor":
        pmc.load_m0()
        d = pmc.M0.get(case)
        if not d:
            sys.exit(f"{case} not in pm_anchor/results.csv")
        return d["rate_wet"], d["rate"]
    d = pmc.collect(case)
    if d.get("status") != "ok":
        sys.exit(f"{case}: {d.get('status')}")
    return d["rate_wet"], d["rate"]


def read_set(legs, source):
    out = []
    for (u, meas, bnd), case in zip(SERIES, legs):
        wet, caco3 = rate_wet(case, source)
        out.append(dict(u=u, case=case, meas=meas, bound=bnd,
                        wet=wet * 1e6, caco3=caco3,
                        ratio=wet * 1e6 / meas,
                        inside=abs(wet * 1e6 - meas) <= bnd))
    return out


def geomean(rows):
    return math.exp(sum(math.log(r["ratio"]) for r in rows) / len(rows))


def report(rows, label):
    g = geomean(rows)
    print(f"\n{label}")
    print(f"  {'U m/s':>6s} {'case':>18s} {'measured':>9s} {'bound':>7s} "
          f"{'ours wet':>9s} {'ratio':>7s}  verdict")
    for r in rows:
        print(f"  {r['u']:6.2f} {r['case']:>18s} {r['meas']:9.2f} "
              f"{r['bound']:7.2f} {r['wet']:9.4f} {r['ratio']:7.4f}  "
              f"{'inside the bound' if r['inside'] else 'outside the bound'}")
    print(f"  geometric mean of the three ratios: {g:.4f}"
          f"   ({(g-1)*100:+.2f} % from the landing criterion)")
    return g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--legs", nargs=3, required=True)
    ap.add_argument("--source", default="ceiling",
                    choices=["ceiling", "anchor"])
    ap.add_argument("--ar", type=float, default=None,
                    help="the pre-exponential these legs ran")
    ap.add_argument("--prev-legs", nargs=3, default=None)
    ap.add_argument("--prev-source", default="ceiling",
                    choices=["ceiling", "anchor"])
    ap.add_argument("--prev-ar", type=float, default=None)
    ap.add_argument("--elasticity", type=float, default=None,
                    help="use this slope instead of measuring one, for the "
                         "first step of a set that has no earlier attempt")
    args = ap.parse_args()

    rows = read_set(args.legs, args.source)
    g = report(rows, "This attempt")
    if abs(g - 1.0) <= 0.03:
        print("\n  LANDED: the geometric mean is inside 3 per cent.")

    eps = args.elasticity
    if args.prev_legs and args.prev_ar and args.ar:
        prev = read_set(args.prev_legs, args.prev_source)
        gp = report(prev, "The previous attempt")
        eps = math.log(g / gp) / math.log(args.ar / args.prev_ar)
        print(f"\n  locally measured elasticity "
              f"d ln(rate) / d ln(A_r) = {eps:.4f}")
    if eps is None or args.ar is None:
        return
    nxt = args.ar * (1.0 / g) ** (1.0 / eps)
    print(f"  next pre-exponential: {args.ar:.4e} * {1.0/g:.5f} "
          f"** (1/{eps:.4f}) = {nxt:.4e} mol/(m2 s)")


if __name__ == "__main__":
    main()
