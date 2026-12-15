# SPDX-License-Identifier: AGPL-3.0-only
"""Ground energy of the overlapping Fourier model by matrix-free Lanczos.

From the repository root, in the Python environment used by the notebooks:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python further/lanczos.py --out my-results.csv

The default sweep covers q = 4 through 16. Here q specifies the number of bits
used to index the 2**q amplitudes of a classical vector. Each width changes the
grid and the operator. Values are in model units. For the radial Hamiltonian,
multiply the reported energy of K by s = (1 + M/(2*r))**0.25 / 2.

Lanczos (1950) https://doi.org/10.6028/jres.045.026
SciPy's implicitly restarted implementation via ARPACK
https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html
"""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.fft import fft, ifft
from scipy.linalg import matmul_toeplitz
from scipy.sparse.linalg import LinearOperator, eigsh


def kinetic(q):
    """Return K_q as a real symmetric LinearOperator in left-to-right bit order.

    With n = 2**(q-2), each of the three overlapping blocks acts on n entries
    at a time. A matrix-vector product takes O(2**q log n) work and O(2**q)
    workspace. Lanczos additionally stores several vectors of length 2**q.
    """
    if not isinstance(q, (int, np.integer)) or q < 4:
        raise ValueError("This sweep starts at four qubits. Use an integer q >= 4.")
    size = 1 << int(q)
    n = size // 4
    d2 = (np.pi / (2*n) * (np.arange(n) - n/2)**2)[None, :, None]

    def apply(x):
        y = np.zeros(size, dtype=np.complex128)
        # C-order shapes place the n-point block at the left, middle and right.
        # F has the positive exponential. Thus F = ifft and F† = fft in
        # orthonormal units. B = F† diag(d²) F acts along the middle axis.
        for left, right in ((1, 4), (2, 2), (4, 1)):
            amplitudes = x.reshape(left, n, right)
            modes = ifft(amplitudes, axis=1, norm="ortho", workers=1)
            y += fft(d2 * modes, axis=1, norm="ortho", workers=1).ravel()
        # d² is even modulo n, so B has real entries. Preserve complex inputs.
        return 0.5 * (y.real if np.isrealobj(x) else y)

    return LinearOperator((size, size), matvec=apply, rmatvec=apply, dtype=np.float64)


def _check_action(x):
    """Apply K independently using closed-form entries and strided slices.

    B is circulant. For a displacement h, its entries are the finite sum
    π/(2n²) Σ_j (j − n/2)² z^j with z = exp(2πi h/n). At h = 0 the sum
    without the prefactor is n(n²+2)/12. For z ≠ 1, differentiating the
    geometric series before substituting z gives −2nz/(1−z)².
    SciPy multiplies the resulting Toeplitz matrix using a padded FFT.
    """
    n = x.size // 4
    h = np.arange(1, n)
    distance = np.minimum(h, n-h)
    column = np.empty(n)
    column[0] = np.pi * (n*n + 2) / (24*n)
    column[1:] = np.pi / (4*n * np.sin(np.pi * distance / n)**2)
    y = np.zeros_like(x)
    for stride in (1, 2, 4):
        for start in range(0, x.size, stride*n):
            for lane in range(stride):
                indices = slice(start + lane, start + stride*n, stride)
                y[indices] += matmul_toeplitz(column, x[indices], workers=1)
    return 0.5 * y


@dataclass(frozen=True)
class Result:
    """A normalized Ritz vector and the diagnostics for one start."""

    q: int
    energy: float
    state: np.ndarray
    residual: float
    matvecs: int


def solve(q, *, seed=50, tol=1e-13):
    """Target the smallest algebraic eigenvalue of K_q from a seeded start.

    residual = ||K state − energy state||₂, evaluated using _check_action.
    matvecs counts only the operator calls inside eigsh. A small residual
    shows proximity to the spectrum. It cannot certify the minimum by itself.
    """
    op = kinetic(q)
    size = op.shape[0]
    calls = 0

    def counted(x):
        nonlocal calls
        calls += 1
        return op @ x

    start = np.random.default_rng(seed).standard_normal(size)
    values, vectors = eigsh(
        LinearOperator(op.shape, matvec=counted, dtype=np.float64),
        k=1, which="SA", v0=start, tol=tol, ncv=min(36, size-1), maxiter=500,
    )
    energy = float(values[0])
    state = vectors[:, 0] / np.linalg.norm(vectors[:, 0])
    residual = float(np.linalg.norm(_check_action(state) - energy * state))
    if not np.isfinite(residual) or residual > max(1e-11, 10*tol)*max(1, abs(energy)):
        raise ArithmeticError(f"q={q} failed the independent residual check ({residual:g})")
    return Result(int(q), energy, state, residual, calls)


def _dense_reference(q):
    """Small-width check against the construction in variable-width.ipynb."""
    n = 1 << (q-2)
    j = np.arange(n)
    d = np.sqrt(np.pi / (2*n)) * (j - n/2)
    F = np.exp(2j*np.pi * np.outer(j, j) / n) / np.sqrt(n)
    B = F.conj().T @ ((d*d)[:, None] * F)
    K = (np.kron(B, np.eye(4)) + np.kron(np.eye(4), B)
         + np.kron(np.kron(np.eye(2), B), np.eye(2))) / 2
    # Compare every column of the linear operator with the dense construction.
    assert_allclose(kinetic(q) @ np.eye(4*n), K, rtol=0, atol=1e-12)
    return float(np.linalg.eigvalsh(K.real)[0])


def benchmark(q):
    """Check a second start at every width, plus full diagonalization at q ≤ 8."""
    run = solve(q)
    repeat = solve(q, seed=51)
    assert_allclose(run.energy, repeat.energy, rtol=1e-11, atol=1e-12)
    if q == 4:
        assert_allclose(run.energy, np.pi / 16, rtol=0, atol=1e-12)
    dense = error = None
    if q <= 8:
        dense = _dense_reference(int(q))
        error = abs(dense - run.energy)
        assert_allclose(run.energy, dense, rtol=0, atol=1e-12)
    return dict(q=run.q, grid_points=run.state.size//4, dimension=run.state.size,
                energy=run.energy, residual=run.residual,
                relative_residual=run.residual/abs(run.energy), matvecs=run.matvecs,
                dense_energy=dense, dense_abs_error=error,
                repeat_abs_error=abs(repeat.energy - run.energy))


def main():
    parser = argparse.ArgumentParser(description="Check the Fourier model by Lanczos.")
    parser.add_argument("--max-q", type=int, default=16, help="Last width, inclusive")
    parser.add_argument("--out", type=Path, help="Optional CSV destination")
    args = parser.parse_args()
    if args.max_q < 4:
        parser.error("--max-q must be at least 4")
    rows = []
    print(" q        states          E₀(K)        residual   matvecs")
    for q in range(4, args.max_q + 1):
        row = benchmark(q)
        rows.append(row)
        print(f"{q:2d} {row['dimension']:13d} {row['energy']:15.9f}"
              f" {row['residual']:14.3e} {row['matvecs']:9d}", flush=True)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    main()
