# SPDX-License-Identifier: AGPL-3.0-only
"""Try sample-based diagonalization on the 16-site exterior shell.

From the checkout run python further/modern.py --out results
Local Qiskit statevectors provide ideal measurement samples. All projected
eigensolves and adaptive basis additions run classically. See modern.md.
"""
import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector

if __package__:
    from . import hamiltonian as h
else:
    import hamiltonian as h


SHOTS = (8, 16, 32, 64, 128, 256, 512, 1024, 2048)
SEED = 400
REPEATS = 64
N = 16


def shell_problem():
    """H in the site basis, orthogonal sine transform and reference energy."""
    _, _, diagonal, coupling = h.shell(N)
    H = np.diag(diagonal) + np.diag(coupling, 1) + np.diag(coupling, -1)
    j = np.arange(1, N + 1)
    sine = np.sqrt(2 / (N + 1)) * np.sin(np.pi * np.outer(j, j) / (N + 1))
    return H, sine, h.lowest(diagonal, coupling)


def sample_sites(state, shots, seed):
    """Read Qiskit's q3 q2 q1 q0 as a zero-based site index on this grid."""
    state.seed(seed)
    return np.array([int(bits, 2) for bits in state.sample_memory(shots)])


@dataclass
class Ritz:
    indices: np.ndarray
    energy: float
    vector: np.ndarray
    residual: np.ndarray

    @property
    def dimension(self):
        return len(self.indices)


def project(H, indices):
    """Diagonalize H on the distinct indices, then pad its lowest vector."""
    selected = np.unique(indices)
    if (selected.size == 0 or selected.dtype.kind not in 'iu'
            or selected.min() < 0 or selected.max() >= len(H)):
        raise ValueError('Choose at least one valid integer basis index')
    block = H[np.ix_(selected, selected)]
    values, vectors = np.linalg.eigh(block)
    u = np.zeros(len(H), dtype=vectors.dtype)
    u[selected] = vectors[:, 0]
    # The residual inside the block vanishes even for a poor approximation.
    # Measure it in the full space to detect omitted couplings.
    energy = float(values[0])
    return Ritz(selected, energy, u, H @ u - energy * u)


def expand(H, indices, additions=2):
    """Yield the sampled Ritz pair and each adaptive update.

    Adaptation of Miura, arXiv:2603.13536, Algorithm 1. Keep all distinct
    samples, use the whole coefficient vector and add one index per solve.
    """
    fit = project(H, indices)
    yield fit
    for _ in range(additions):
        if fit.dimension == len(H):
            break
        # Outside the chosen support r_k equals <k|H|u>. The denominator
        # regularizes the ranking near a degeneracy. Never shift the energy.
        gap = np.maximum(abs(H.diagonal() - fit.energy), 1e-12)
        score = abs(fit.residual)**2 / gap
        score[fit.indices] = 0
        k = int(np.argmax(score))
        if score[k] == 0:
            break
        fit = project(H, np.append(fit.indices, k))
        yield fit


def summarize(prefix, fits, exact):
    sizes = [f.dimension for f in fits]
    errors = [abs(f.energy - exact) for f in fits]
    residuals = [np.linalg.norm(f.residual) for f in fits]
    return {
        prefix + '_dim': np.median(sizes),
        prefix + '_full': sizes.count(N),
        prefix + '_err': np.median(errors),
        prefix + '_p90': np.quantile(errors, 0.9),
        prefix + '_res': np.median(residuals),
    }


def experiment(shots=SHOTS, repeats=REPEATS, seed=SEED):
    """Summarize nested shot budgets across independent seeds.

    The raw and adaptive estimates share the same samples. Exact energies
    enter only the final error report, never the subspace selection.
    """
    if not shots or min(shots) < 1 or repeats < 1:
        raise ValueError('Use positive shot counts and at least one repeat')
    H, sine, exact = shell_problem()
    # Same ideal four-qubit circuit as the shell VQE at angle zero. Its
    # position probabilities are |sine[:, 0]|**2.
    state = h.trial(0, sine)
    samples = [sample_sites(state, max(shots), seed + i) for i in range(repeats)]
    for count in shots:
        raw, active = [], []
        for history in samples:
            path = list(expand(H, history[:count]))
            raw.append(path[0])
            active.append(path[-1])
        yield dict(shots=count, repeats=repeats, seed=seed,
                   **summarize('sqd', raw, exact),
                   **summarize('active', active, exact))


def mode_check():
    """An entirely classical control. The same seed is mode 1 in this basis."""
    H, sine, exact = shell_problem()
    for fit in expand(sine.T @ H @ sine, [0], additions=3):
        yield dict(modes=(fit.indices + 1).tolist(), energy=fit.energy,
                   error=abs(fit.energy - exact),
                   residual=float(np.linalg.norm(fit.residual)))


def four_mode_circuit():
    """Reconstruct a real projected matrix from ten ideal energy evaluations.

    Choose the first four sine modes a priori. Unlike the position-sampling
    experiment, this calculation uses exact statevector Pauli expectations.
    """
    H, sine, _ = shell_problem()
    op = SparsePauliOp.from_operator(Operator(H), atol=1e-13, rtol=0)

    def energy(weights):
        # q0 and q1 encode mode labels 0...3. The other qubits start in |0>.
        qc = QuantumCircuit(4)
        qc.prepare_state(weights.tolist(), [0, 1])
        qc.unitary(sine, range(4), label='sine')
        return float(Statevector.from_instruction(qc).expectation_value(op).real)

    basis = np.eye(4)
    block = np.diag([energy(v) for v in basis])
    for i in range(4):
        for j in range(i):
            # Polarization identity for a real symmetric operator.
            plus = energy((basis[i] + basis[j]) / np.sqrt(2))
            block[i, j] = block[j, i] = plus - (block[i, i] + block[j, j]) / 2
    return block


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('results'))
    output = parser.parse_args().out
    output.mkdir(exist_ok=True, parents=True)
    h.save(output / 'modern.csv', experiment())
    print('Ideal two-mode VQE', h.shell_vqe())
    for row in mode_check():
        print('Sine basis', row)
    print('Four modes, ten ideal expectations', np.linalg.eigvalsh(four_mode_circuit())[0])
    print('Sampled site basis', output / 'modern.csv')
