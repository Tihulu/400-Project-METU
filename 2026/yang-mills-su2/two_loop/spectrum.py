"""Independent two-square SU(2) spin-network calculation using reduced 6j weights.

Run as a script to rebuild spectra.csv. Importing this module does no work on
disk. Public cutoffs use physical spins. The triples in basis() are doubled.
"""
from __future__ import annotations

import argparse
import csv
from math import isfinite, sqrt
import os
from pathlib import Path
from typing import NamedTuple

if __name__ == "__main__":
    for _key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[_key] = "1"

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh

COUPLINGS = (0.0625, 0.125, 0.25, 0.5, 0.75, 1., 1.25, 1.5, 2., 3., 4., 6.)
CUTOFFS = (0.5, 1., 2., 4., 8., 12., 16.)
TABLE = Path(__file__).with_name("spectra.csv")


class Row(NamedTuple):
    x: float
    jmax: float
    states: int
    aE0: float
    aE1: float
    aE0_shifted: float
    aE1_shifted: float
    aGap: float
    residual0: float
    residual1: float


def basis(jmax):
    """Allowed (left, shared, right) labels, in units of half a spin."""
    cap = 2 * float(jmax)
    if not isfinite(cap) or cap < 1 or not cap.is_integer():
        raise ValueError("jmax must be a positive half-integer or integer")
    m = int(cap)
    return tuple((j, r, k)
                 for j in range(m + 1)
                 for k in range(m + 1)
                 for r in range(abs(j - k), min(j + k, m) + 1, 2))


def _left_trace(triples, index):
    """Reduced fundamental trace on the left face in a real phase convention."""
    rows, cols, values = [], [], []
    for i, (j, r, k) in enumerate(triples):
        # j and r each change by one half-spin. k is a spectator.
        s = (j + r + k) // 2
        terms = ((j + 1, r + 1, (s + 2) * (s - k + 1)),
                 (j - 1, r - 1, (s + 1) * (s - k)),
                 (j + 1, r - 1, (s - j) * (s - r + 1)),
                 (j - 1, r + 1, (s - j + 1) * (s - r)))
        for u, v, numerator in terms:
            out = index.get((u, v, k))
            if out is not None:
                rows.append(out)
                cols.append(i)
                denom = sqrt((j + 1) * (u + 1) * (r + 1) * (v + 1))
                values.append(numerator / denom)
    n = len(triples)
    return coo_matrix((values, (rows, cols)), shape=(n, n)).tocsr()


def operators(jmax):
    """Return the Casimir sum diagonal and both projected traces separately."""
    triples = basis(jmax)
    index = {state: i for i, state in enumerate(triples)}
    # Each outer path uses three edges. The central edge is counted once.
    casimir = np.array([(3*j*(j+2) + r*(r+2) + 3*k*(k+2))/4
                        for j, r, k in triples])
    left = _left_trace(triples, index)
    if (left - left.T).nnz:
        raise ArithmeticError("non-Hermitian plaquette trace")
    swap = np.array([index[k, r, j] for j, r, k in triples])
    right = left[swap, :][:, swap].tocsr()
    return casimir, left, right


def levels(x, jmax, casimir, traces):
    """Solve h=x*C/2−(TrL+TrR)/x. The shifted columns restore +4/x."""
    if not isfinite(x) or x <= 0:
        raise ValueError("x must be positive and finite")
    h = diags((x / 2) * casimir, format="csr") - traces / x
    n = len(casimir)
    if n <= 128:
        e, v = np.linalg.eigh(h.toarray())
    else:
        # Resolve the lowest nearly degenerate doublet along with the vacuum.
        # The random start includes both parities under left-right reflection.
        start = np.random.default_rng(24301).standard_normal(n)
        e, v = eigsh(h, which="SA", k=3, v0=start, ncv=40, tol=5e-13)
    e, v = e[:2], v[:, :2]
    residuals = np.linalg.norm(h @ v - v*e, axis=0)
    if (not np.isfinite(residuals).all() or max(residuals) > 1e-8
            or np.linalg.norm(v.T @ v - np.eye(2)) > 1e-9):
        raise ArithmeticError(f"unreliable Ritz pair at x={x}, J={jmax}")
    e0, e1 = map(float, e)
    return Row(x, jmax, n, e0, e1, e0 + 4/x, e1 + 4/x,
               e1 - e0, *map(float, residuals))


def scan(cutoffs=CUTOFFS, couplings=COUPLINGS):
    """Yield one row per combination, reusing the matrix at each cutoff."""
    couplings = tuple(couplings)
    for jmax in cutoffs:
        casimir, left, right = operators(jmax)
        traces = left + right
        for x in couplings:
            yield levels(x, jmax, casimir, traces)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=TABLE)
    args = parser.parse_args()
    rows = list(scan())
    with args.output.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(Row._fields)
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows to {args.output}")
    print(f"Largest absolute Ritz residual: {max(max(r[-2:]) for r in rows):.3g}")


if __name__ == "__main__":
    main()
