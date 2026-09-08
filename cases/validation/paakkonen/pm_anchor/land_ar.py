#!/usr/bin/env python3
"""
Land the pre-exponential of the anchor-fitted calibration on the declared
calibration's own rate at the base velocity.

Both parameter sets have to sit on the same 0.20 m/s rate, or the velocity
comparison of target T2 carries an absolute offset between them and stops being
a comparison of shape.  The activation energy is fixed at 147,700 J/mol, so the
free parameter is A_r, and the rate does not move with it one for one: the
ea147t_pair landing measured

    d ln(mass deposition rate) / d ln(A_r) = 0.366

at this rate law and this operating class, which says that most of a change in
the intrinsic rate coefficient is absorbed by the near-wall calcium the reaction
removes.  One measured leg is therefore enough to place the next attempt:

    A_r' = A_r * (target rate / measured rate) ** (1 / elasticity)

    python3 land_ar.py                       # from d54_v020 and f147_v020
    python3 land_ar.py --elasticity 0.366
"""

import argparse
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "pm_post", os.path.join(HERE, "post.py"))
pp = importlib.util.module_from_spec(spec)
sys.modules["pm_post"] = pp
spec.loader.exec_module(pp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target-case", default="d54_v020")
    ap.add_argument("--case", default="f147_v020")
    ap.add_argument("--ar", type=float, default=4.9520e13)
    ap.add_argument("--elasticity", type=float, default=0.366)
    args = ap.parse_args()

    t = pp.collect(args.target_case)
    m = pp.collect(args.case)
    for name, d in ((args.target_case, t), (args.case, m)):
        if d.get("status") != "ok":
            sys.exit(f"{name}: {d.get('status')}")

    ratio = t["rate"] / m["rate"]
    new = args.ar * ratio ** (1.0 / args.elasticity)
    print(f"target  {args.target_case:12s} {t['rate']:.6e} kg/(m2 s) "
          f"({t['um_day']:.4f} um/day)")
    print(f"current {args.case:12s} {m['rate']:.6e} kg/(m2 s) "
          f"({m['um_day']:.4f} um/day)  at A_r = {args.ar:.4e}")
    print(f"ratio   target / current = {ratio:.5f}, "
          f"{(1.0/ratio - 1.0)*100:+.2f} % against the target")
    print(f"elasticity {args.elasticity}")
    print()
    print(f"A_r' = {args.ar:.4e} * {ratio:.5f} ** (1/{args.elasticity}) "
          f"= {new:.4e} mol/(m2 s)")
    print()
    print(f"python3 pm_generate.py --name f147_v020 --velocity 0.20 "
          f"--ea 147700 --ar {new:.4e}")


if __name__ == "__main__":
    main()
