"""Open SU(2) chains at J=1/2 in their exact 2**N-dimensional projected basis.

Running this file regenerates length.csv. No spin or length extrapolation.
"""
from __future__ import annotations

import csv
from math import isfinite
import os
from pathlib import Path
from typing import NamedTuple

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh


TABLE = Path(__file__).with_name("length.csv")
LENGTHS = tuple(range(1, 19))
COUPLINGS = (.5, .75, 1., 1.125, 1.25, 1.5, 2.)


class Row(NamedTuple):
    plaquettes: int
    jmax: float
    x: float
    states: int
    aE0: float
    aE1: float
    aGap: float
    residual0: float
    residual1: float


def bit_operators(n):
    """Return Casimir sum and projected plaquette trace sum in bit order."""
    if not isinstance(n, int) or isinstance(n, bool) or not 1 <= n <= 20:
        raise ValueError("This sparse solver supports integer chain lengths 1 to 20")
    dim = 1 << n
    rows = np.arange(dim, dtype=np.int32)
    # Binary word s has N occupied-face indicators. The two exterior bits
    # are zero. s XOR (s << 1) has the N+1 rung occupations including ends.
    casimir = .75*(2*np.bitwise_count(rows) + np.bitwise_count(rows ^ (rows << 1)))
    cols = np.empty((dim, n), dtype=np.int32)
    weights = np.empty_like(cols, dtype=np.float64)
    for p in range(n):
        cols[:, p] = rows ^ (1 << p)
        left = ((rows >> (p-1)) & 1) if p else 0
        right = (rows >> (p+1)) & 1
        weights[:, p] = np.ldexp(1., -(left+right))
    # Insert one entry per flip and row. The weights ignore the flipped bit.
    loops = csr_matrix((weights.ravel(), cols.ravel(),
                        np.arange(dim+1, dtype=np.int32)*n), shape=(dim, dim))
    return casimir, loops


def solve(n, x, operators=None, seed=20261226):
    """Lowest two eigenpairs of h=(x/2)D−W/x. Preserve both reflection sectors."""
    if not isfinite(x) or x <= 0:
        raise ValueError("x=g0^2 must be finite and positive")
    d, w = bit_operators(n) if operators is None else operators
    h = w*(-1/x)
    h.setdiag(x*d/2)
    dim = len(d)
    if dim <= 64:
        e, v = np.linalg.eigh(h.toarray())
    else:
        v0 = np.random.default_rng(seed+n).standard_normal(dim)
        e, v = eigsh(h, k=2, which="SA", v0=v0, ncv=26, tol=2e-12)
    order = np.argsort(e)[:2]
    e, v = e[order], v[:,order]
    errors = np.linalg.norm(h@v-v*e, axis=0)
    if (not np.isfinite(errors).all() or max(errors) > 1e-8
            or np.linalg.norm(v.T@v-np.eye(2)) > 1e-9):
        raise ArithmeticError("unreliable projected eigenpair")
    return Row(n, .5, x, dim, float(e[0]), float(e[1]), float(e[1]-e[0]),
               float(errors[0]), float(errors[1]))


def scan(lengths=LENGTHS, couplings=COUPLINGS):
    for n in lengths:
        ops = bit_operators(n)
        for x in couplings:
            yield solve(n, x, ops)


if __name__ == "__main__":
    with TABLE.open("w", encoding="utf-8", newline="") as f:
        out = csv.writer(f)
        out.writerow(Row._fields)
        for row in scan():
            out.writerow(row)
            f.flush()
            print(row.plaquettes, row.x, f"{row.aGap:.10f}", flush=True)
