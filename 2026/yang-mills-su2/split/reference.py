"""Measure a fitted single-plaquette exponential on the gauge-singlet open cube."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh, expm_multiply

HERE = Path(__file__).resolve().parent
if str(HERE.parent) not in sys.path:
    sys.path.insert(0, str(HERE.parent))
from cube_reference import cube

X_VALUES = (0.5, 1., 2., 4., 6., 10.)


def subspace(n, bigger_rows, bigger_ops):
    """Extract the compressed matrix and its outgoing plaquette connections."""
    # The extra half-spin shell covers the entire image of each trial under h.
    # Selection keeps the lexicographic ordering of spin labels at cutoff n.
    keep = bigger_rows.max(axis=1) <= n
    electric, magnetic = bigger_ops
    columns = magnetic[:, keep]
    return electric[keep], columns[keep, :].tocsr(), columns[~keep, :].tocsr()


def normalized_exp(B, alpha):
    """Exponentiate B=P_J sum_p chi_p P_J on the constant electric vacuum."""
    vac = np.zeros(B.shape[0])
    vac[0] = 1.
    if alpha == 0.:
        return vac
    # Every elementary loop changes the doubled spin on each of four links,
    # hence B has zero trace. Supplying it also avoids any trace estimation.
    raw = expm_multiply(alpha * B, vac, traceA=0.)
    return raw / np.linalg.norm(raw)


def slope(H, B, alpha):
    """Derivative of the normalized Rayleigh quotient with respect to alpha."""
    z = normalized_exp(B, alpha)
    Hz = H @ z
    return 2 * ((B @ z) @ (Hz - z * (z @ Hz)))


def fit(H, B, t):
    """Bracket a minimum by a sign change of dE/dalpha. No exact state is used."""
    hi = t
    for _ in range(8):
        if slope(H, B, hi) > 0:
            break
        hi *= 1.5
    else:
        raise ValueError("No derivative sign change found on the search interval")
    return brentq(lambda a: slope(H, B, a), 0., hi, xtol=2e-14, rtol=1e-13)


def solve(blocks, n, x):
    """Compute four rows for doubled cutoff n and bare coupling x=g0^2."""
    electric, B, escape = blocks
    H = diags(x * electric) - B / x
    t = 2 / (3 * x**2)
    optimum = fit(H, B, t)
    # Compute reference eigenpairs only after fitting. Start outside any
    # deliberately imposed spatial-symmetry sector so all excitations can enter.
    start = np.random.default_rng(916).normal(size=len(electric))
    E, U = eigsh(H, k=3, which='SA', v0=start, tol=1e-13, ncv=28)
    err = np.max(np.linalg.norm(H @ U - U * E, axis=0))
    if err > 1e-8:
        raise ArithmeticError(f"Large eigensolver residual {err}")
    ground = U[:, 0]
    trials = [('electric', 0.), ('leading', t), ('fitted', optimum), ('ritz', None)]
    rows = []
    for label, alpha in trials:
        z = ground if alpha is None else normalized_exp(B, alpha)
        Hz = H @ z
        value = float(z @ Hz)
        # Full-space residual is evaluated on the same finite-support vector.
        # This does not assume that the true ground state has finite support.
        inside = np.linalg.norm(Hz - value * z)
        outside = np.linalg.norm(escape @ z) / x
        fidelity = float((z @ ground)**2)
        if abs(fidelity - 1) < 1e-14:
            fidelity = 1.
        rows.append(dict(jmax=n/2, dimension=len(electric), x=x, trial=label,
                         alpha=alpha, E0_J=E[0], E1_J=E[1], gap_J=E[1]-E[0],
                         eigen_residual_max=err, energy=value, error_J=value-E[0],
                         fidelity_J=fidelity, residual_J=inside, leakage=outside,
                         residual_full=np.hypot(inside, outside)))
    if rows[2]['energy'] > min(r['energy'] for r in rows[:2]) + 1e-11:
        raise ArithmeticError("Fit did not improve both starting energies")
    return rows


def scan(cutoffs, xs):
    for n in cutoffs:
        expanded = cube.states(n+1)
        blocks = subspace(n, expanded, cube.operators(n+1))
        for x in xs:
            yield from solve(blocks, n, x)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cutoffs', type=int, nargs='+', choices=(1, 2, 3),
                        default=(1, 2, 3), help='Doubled maximum link spin, 2J')
    parser.add_argument('--x', type=float, nargs='+', default=X_VALUES)
    parser.add_argument('--output', type=Path, default=HERE/'reference.csv')
    args = parser.parse_args()
    if any(not np.isfinite(x) or x < .5 for x in args.x):
        parser.error('Use finite x >= 0.5 for the calibrated search range')
    rows = list(scan(args.cutoffs, args.x))
    with args.output.open('w', newline='') as dest:
        writer = csv.DictWriter(dest, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print('Wrote', len(rows), 'rows to', args.output)


if __name__ == '__main__':
    main()
