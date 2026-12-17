"""Recompute finite-size necessary QSP call counts for a 0.10 signed contrast.

Run python weighted_bound.py [PATH_TO_EXTRACTED_EXPERIMENT] [--out table.csv].
Uses only the fixed-grid diagnostics. Does not fit trajectories or modify inputs.
"""
import argparse
import os
from pathlib import Path
import sys
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"
import numpy as np
import pandas as pd

TARGET = .10
HERE = Path(__file__).resolve().parent


def couple(theta0, p0, theta1, p1):
    """Match equal quantiles of two discrete measures. No optimality assumed."""
    q0, q1 = np.cumsum(p0), np.cumsum(p1)
    q0, q1 = q0/q0[-1], q1/q1[-1]
    edges = np.unique(np.r_[0., q0, q1])
    right = edges[1:]
    i0, i1 = np.searchsorted(q0, right), np.searchsorted(q1, right)
    return np.diff(edges), theta1[i1], np.abs(theta0[i0]-theta1[i1])


def cap(degrees, weights, theta, separation):
    """Upper bound on reference minus offset response for a common filter."""
    d = np.asarray(degrees)[..., None]
    loss = np.sin(np.minimum(d*theta, np.pi/2))**2
    distance = np.sin(np.minimum(d*separation, np.pi/2))
    return np.minimum(loss, distance) @ weights


def first_degree(data):
    lo, hi = 0, 1
    while cap(hi, *data) < TARGET:
        hi *= 2
        if hi > 2**55:
            raise ValueError("No crossing found in the floating-point range")
    while lo+1 < hi:
        mid = (lo+hi)//2
        if cap(mid, *data) < TARGET:
            lo = mid
        else:
            hi = mid
    assert cap(hi-1, *data) < TARGET <= cap(hi, *data)
    return hi


def evaluate(experiment):
    sys.path.insert(0, str(experiment))
    from compare import reference
    from basis import operator
    from modal.modal import mat
    from operators import angular
    source = experiment / "data"
    f = pd.read_csv(source / "contrast.csv.gz")
    weights = pd.read_csv(source / "weights.csv").set_index(
        ["spin", "sign", "n", "method", "shift"])
    refs = reference()
    rows = []
    for (a, sign, n, method), cell in f.groupby(["spin", "sign", "n", "method"]):
        zref = refs[a, sign][0]
        pair = []
        for shift in (0., .01):
            z = zref*(1+shift)
            lam = angular(z, a, .4, -1, sign, 13)
            T = mat(z, a, lam, n) if method == "modal" else operator(method, z, a, lam, n)
            np.testing.assert_allclose(np.linalg.norm(T, axis=1), 1., atol=1e-12, rtol=0)
            _, sv, vh = np.linalg.svd(T)
            v = np.ones(n)/np.sqrt(n) if method == "nodal" else np.eye(n)[0]
            probs = abs(vh @ v)**2
            assert abs(sum(probs)-1) < 1e-12
            prev = weights.loc[(a, sign, n, method, shift)]
            np.testing.assert_allclose([sv[-1], sv[-2]], [prev.sv1, prev.sv2],
                                       rtol=2e-6, atol=1e-11)
            np.testing.assert_allclose(probs[-1], prev.weight1, rtol=2e-5, atol=1e-7)
            theta = np.arcsin(np.clip(sv[::-1]/np.sqrt(n), 0., 1.))
            pair.extend([theta, probs[::-1]])
        data = couple(*pair)
        assert abs(sum(data[0])-1) < 1e-12
        lower = first_degree(data)
        degrees = cell.degree.to_numpy()
        contrast = cell.contrast.to_numpy()
        slack = cap(degrees, *data)-contrast
        assert np.min(slack) > -1e-8
        passing = degrees[contrast >= TARGET]
        first = int(min(passing)) if len(passing) else None
        assert first is None or first >= lower
        rows.append(dict(spin=a, sign=sign, n=n, method=method, target=TARGET,
                         necessary_calls=lower, encoder_cx_floor=2*n*(n-1)*lower,
                         cap_previous=cap(lower-1, *data), cap_at_floor=cap(lower, *data),
                         first_passing_scan=first, tested_degrees=len(degrees),
                         min_slack=float(min(slack))))
    out = pd.DataFrame(rows)
    out["first_passing_scan"] = out.first_passing_scan.astype("Int64")
    assert len(out) == 288 and out.tested_degrees.sum() == 6912
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", nargs="?", type=Path, default=HERE / "crosscheck")
    parser.add_argument("--out", type=Path, default=HERE / "weighted_bound_recomputed.csv")
    args = parser.parse_args()
    table = evaluate(args.experiment.resolve())
    table.to_csv(args.out, index=False)
    print(table.groupby(["n","method"]).agg(
        median_floor=("necessary_calls", "median"), median_cx=("encoder_cx_floor", "median"),
        median_first=("first_passing_scan","median"), crossings=("first_passing_scan","count")))
    print("Checked", table.tested_degrees.sum(), "signed contrasts, minimum numerical slack",
          table.min_slack.min())
