"""Five-qubit SU(2) cube benchmark, exact state vectors, no shots or hardware."""
import argparse
import csv
from itertools import product
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'cube_reference'))
import cube  # shared construction of the physical Hamiltonian, needs SymPy

Q = 5
N = 1 << Q


def encode():
    """Use five face boundaries as generators of the cube's binary cycle space."""
    faces = np.zeros((Q, 12), dtype=int)
    for k, face in enumerate(cube.FACES[:Q]):
        for a, b in zip(face, face[1:] + face[:1]):
            faces[k, cube.e(a, b)] = 1
    bits = (np.arange(N)[:, None] >> np.arange(Q)) & 1
    rows = (bits @ faces) % 2
    physical = cube.states(1)
    weights = 1 << np.arange(12)
    ix = np.searchsorted(physical @ weights, rows @ weights)
    assert np.unique(ix).size == N and np.array_equal(physical[ix], rows)
    d, w = cube.operators(1)
    return d[ix], w.toarray()[np.ix_(ix, ix)]


def pauli_terms(h):
    """Expand a real symmetric operator. Words are printed most significant bit first."""
    p = {'I': np.eye(2), 'X': np.array([[0, 1], [1, 0]]),
         'Y': np.array([[0, -1j], [1j, 0]]), 'Z': np.diag([1, -1])}
    for letters in product(p, repeat=Q):
        if letters.count('Y') % 2:
            continue  # zero coefficient for any real symmetric Hamiltonian
        mat = np.ones((1, 1))
        for letter in letters:
            mat = np.kron(mat, p[letter])
        mat = mat.real
        coeff = float(np.sum(h * mat) / N)
        if abs(coeff) > 1e-13:
            yield ''.join(letters), coeff, mat


def forward(theta, anchor):
    """Rotate successively between the reference bitstring and each other bitstring."""
    other = np.delete(np.arange(N), anchor)
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    a = np.r_[1., np.cumprod(c)]  # amplitude remaining at reference after each gate
    psi = np.empty(N)
    psi[anchor], psi[other] = a[-1], a[:-1] * s
    return psi, (other, c, s, a)


def cost(theta, anchor, op):
    """Reverse-mode derivatives through two-level rotations."""
    psi, (other, c, s, a) = forward(theta, anchor)
    adj = op @ psi
    energy = psi @ adj
    da = adj[anchor]
    grad = np.empty_like(theta)
    for i in reversed(range(N - 1)):
        db = adj[other[i]]
        # 2 from d<psi|op|psi> cancels 1/2 from the rotation angle.
        grad[i] = a[i] * (-da * s[i] + db * c[i])
        da = da * c[i] + db * s[i]
    return float(energy), grad


def optimize(op, anchors, rng):
    """Minimize independently from multiple circuit initializations."""
    attempts = []
    for anchor in anchors:
        theta = rng.normal(0., 0.13, N - 1)
        # Shift by a fixed scalar to keep small variations resolvable.
        shifted = op - op[anchor, anchor] * np.eye(N)
        res = minimize(cost, theta, args=(anchor, shifted), method='BFGS',
                       jac=True, options=dict(gtol=5e-8, maxiter=1200))
        psi, _ = forward(res.x, anchor)
        attempts.append((float(psi @ op @ psi), psi, anchor, res))
    return min(attempts, key=lambda a: a[0])


def solve(x, ops, seed=743):
    d, w = ops
    h = np.diag(x * d) - w / x
    terms = list(pauli_terms(h))
    # Cache the sum of Pauli matrices once, so each gradient uses one real matvec.
    op = sum(coef * mat for _, coef, mat in terms)
    assert np.max(np.abs(op - h)) < 1e-11
    rng = np.random.default_rng(seed)
    _, p0, a0, r0 = optimize(op, [0, 0, 0], rng)
    # Twice the maximum absolute row sum bounds the spectral width.
    beta = 2 * np.linalg.norm(op, np.inf) + 1
    deflated = op + beta * np.outer(p0, p0)
    _, p1, a1, r1 = optimize(deflated, [1, 2, 4, 8, 16, 31], rng)
    e0, e1 = float(p0 @ op @ p0), float(p1 @ op @ p1)
    # Dense diagonalization enters only after both variational optimizations.
    ref = np.linalg.eigvalsh(h)[:2]
    gap = e1 - e0
    row = dict(x=x, pauli_terms=len(terms), e0_vqe=e0, e1_vqd=e1, gap=gap,
               e0_ed=ref[0], e1_ed=ref[1], gap_ed=ref[1] - ref[0],
               abs_err_e0=abs(e0 - ref[0]), abs_err_e1=abs(e1 - ref[1]),
               abs_err_gap=abs(gap - (ref[1] - ref[0])),
               residual0=np.linalg.norm(h @ p0 - e0 * p0),
               residual1=np.linalg.norm(h @ p1 - e1 * p1),
               overlap_sq=float((p0 @ p1)**2), beta=beta,
               anchor0=a0, anchor1=a1, niter0=r0.nit, niter1=r1.nit,
               bfgs_status0=r0.status, bfgs_status1=r1.status, seed=seed)
    return row, [(x, word, coef) for word, coef, _ in terms], [r0.x, r1.x]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--x', nargs='+', type=float, default=[1., 2., 4., 10.])
    parser.add_argument('--out', type=Path, default=HERE)
    args = parser.parse_args()
    if any(not np.isfinite(x) or x <= 0 for x in args.x):
        parser.error('x must be finite and positive')
    args.out.mkdir(exist_ok=True, parents=True)
    ops = encode()
    rows, words, angles = [], [], []
    for x in args.x:
        row, decomposition, ts = solve(x, ops)
        print(row)
        rows.append(row)
        words.extend(decomposition)
        for k, theta in enumerate(ts):
            angles.append([x, k, row[f'anchor{k}'], *theta])
    for name, keys, data in [
            ('vqe.csv', rows[0].keys(), [row.values() for row in rows]),
            ('pauli.csv', ['x', 'word', 'coefficient'], words),
            ('angles.csv', ['x', 'level', 'anchor', *[f'theta{i}' for i in range(N-1)]], angles)]:
        with (args.out / name).open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(keys)
            writer.writerows(data)


if __name__ == '__main__':
    main()
