#!/usr/bin/env python3
"""V-21b acceptance: the distribution of onset times against its closed form.

Every number here is read from a written field.  The onset time of a face is
the nucleationTime the solver wrote for it, which is placed inside the
chemistry step by the crossing fraction, so the sample is continuous rather
than quantised to the write interval.
"""
import math
import os
import sys

import numpy as np

import foamio

TU = float(sys.argv[1])
ENDT = float(sys.argv[2])
RESULT = []


def record(name, ok, detail):
    RESULT.append((name, ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}\n       {detail}")


def wall_row(pdir):
    """Indices of the fluid cells on the heated wall, ordered along x."""
    C = foamio.read_vector_x(os.path.join(pdir, "0/fluid/C"))
    y = C[:, 1]
    w = np.isclose(y, y.min())
    return w, C[w, 0]


def onset_times(pdir):
    w, x = wall_row(pdir)
    tdirs = sorted(
        (float(d), d) for d in os.listdir(pdir)
        if d.replace(".", "", 1).isdigit()
    )
    last = os.path.join(pdir, tdirs[-1][1], "fluid/nucleationTime")
    tn = foamio.expand(foamio.read_scalar(last), w.size)[w]
    # -1 marks a face that has not nucleated by the end of the run.  It is
    # kept in the sample as a right-censored observation at +infinity, which
    # is exactly how the empirical distribution should treat it.
    tn = np.where(tn < 0, np.inf, tn)
    return tn[np.argsort(x)]


def weibull_lambda(k):
    return 1.0 / math.gamma(1.0 + 1.0 / k)


def cdf(t, k, tu):
    lam = weibull_lambda(k)
    return 1.0 - np.exp(-np.power(np.asarray(t, dtype=float) / (lam * tu), k))


def ks_distance(sample, k, tu):
    """Two-sided one-sample Kolmogorov-Smirnov statistic.  Censored entries
    sit at +infinity and so contribute to the count without ever exceeding
    a finite threshold, which is the correct treatment."""
    n = sample.size
    finite = np.sort(sample[np.isfinite(sample)])
    if finite.size == 0:
        return 1.0
    i = np.arange(1, finite.size + 1)
    F = cdf(finite, k, tu)
    d_plus = np.max(i / n - F)
    d_minus = np.max(F - (i - 1) / n)
    return max(d_plus, d_minus)


print("=== V-21b: onset statistics against the closed form ===\n")

for k in (1, 3):
    pdir = f"pass_k{k}"
    if not os.path.isdir(pdir):
        record(f"k = {k}: pass present", False, f"{pdir} missing")
        continue

    tn = onset_times(pdir)
    n = tn.size
    ncens = int(np.sum(~np.isfinite(tn)))
    finite = tn[np.isfinite(tn)]
    bound = 1.36 / math.sqrt(n)
    d = ks_distance(tn, k, TU)

    record(
        f"k = {k}: onset distribution matches the closed form",
        d < bound,
        f"Kolmogorov-Smirnov distance D = {d:.4f} against the 95 % bound "
        f"{bound:.4f} for N = {n} faces "
        f"({ncens} still bare at {ENDT:.0f} s, kept as censored). "
        f"Closed form F(t) = 1 - exp(-((t/{TU:.0f})/"
        f"{weibull_lambda(k):.6f})^{k}).",
    )

    # The mean is the property that protects the calibration: the closure
    # changes the spread of the onset time and leaves its mean at t_ind.
    # Reported with the standard error of the mean of the sample.
    mean = float(np.mean(finite))
    sem = float(np.std(finite, ddof=1) / math.sqrt(finite.size))
    within = abs(mean - TU) < 3.0 * sem
    record(
        f"k = {k}: mean onset time is the deterministic induction time",
        within,
        f"sample mean {mean:.3f} s against t_ind = {TU:.3f} s, "
        f"standard error {sem:.3f} s "
        f"({abs(mean - TU) / sem:.2f} standard errors; "
        f"the {ncens} censored faces are excluded from this mean and pull "
        f"it low)",
    )

    q = np.quantile(finite, [0.05, 0.5, 0.95])
    print(f"       spread: 5 % {q[0]:.2f} s, median {q[1]:.2f} s, "
          f"95 % {q[2]:.2f} s, min {finite.min():.3f} s, "
          f"max {finite.max():.2f} s")

print("\n=== summary ===")
for name, ok in RESULT:
    print(f"  {'PASS' if ok else 'FAIL'}  {name}")
print(f"  {sum(ok for _, ok in RESULT)}/{len(RESULT)} passed")
sys.exit(0 if all(ok for _, ok in RESULT) else 1)
