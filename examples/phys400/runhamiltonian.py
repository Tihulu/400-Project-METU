# SPDX-License-Identifier: AGPL-3.0-only
"""Four-qubit oscillator exercise from the PHYS 400 project.

Run with Python and the packages pinned in reproduction/requirements.txt.
The historical runhamiltonian.py used Aer and ungrouped Pauli measurements.
Here a local Qiskit statevector gives either exact probabilities or samples
in the one basis shared by every term. No device or account is involved.

Try: python examples/phys400/runhamiltonian.py --steps 100 --seed 50
The 2022 script used raw traces, so its operator was 16 times too large.
Training here uses the normalized H. The 16H column is a comparison.
"""

import argparse
from itertools import product

import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit.library import n_local
from qiskit.quantum_info import Pauli, SparsePauliOp, Statevector


def oscillator() -> np.ndarray:
    """Return H = (p² + x²)/2 in oscillator units (ℏ = m = ω = 1).

    Truncate the ladder operators *before* squaring. At the top of the
    basis a†|15⟩ vanishes, giving H[15, 15] = 15/2 instead of 15 + 1/2.
    """
    a = np.diag(np.sqrt(np.arange(1, 16)), k=1)
    x = (a + a.T) / np.sqrt(2)
    p = (a - a.T) / (1j * np.sqrt(2))
    return ((x @ x + p @ p) / 2).real


def pauli_operator(legacy: bool = False) -> SparsePauliOp:
    """Use Tr(P†H)/16, or the raw traces printed in the original script."""
    h = oscillator()
    # H is diagonal, so any word containing X or Y has zero trace against H.
    terms = []
    for letters in product("IZ", repeat=4):
        label = "".join(letters)
        raw = np.trace(Pauli(label).to_matrix() @ h).real
        # Tr(S† S) = 2**4 for each four-qubit Pauli word S. For example,
        # the identity contributes 120/16 = 7.5 in the normalized sum.
        if abs(raw) > 1e-12:
            terms.append((label, raw if legacy else raw / len(h)))
    return SparsePauliOp.from_list(terms)


def ansatz() -> QuantumCircuit:
    """Rebuild the original TwoLocal circuit with its final RY layer."""
    return n_local(4, "ry", "cz", entanglement="full", reps=3)


def fit(steps: int = 100, shots: int = 0, seed: int = 50) -> dict:
    """Minimize the normalized energy with two-sided SPSA.

    The starting distribution and fixed gain schedules below are choices for
    this example. They do not reconstruct an old optimizer trajectory.
    Each energy evaluation uses its own batch of shots, or the exact mean
    when shots=0. History includes the initial point and each updated point.
    A fresh final readout is kept separate from that training history.
    """
    if steps < 1 or shots < 0:
        raise ValueError("steps must be positive and shots must be nonnegative")
    # Separate random streams let us vary shots while keeping the same
    # starting angles and the same sequence of SPSA perturbations.
    rng, sampler = (np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2))
    circuit = ansatz()
    # Integer index i is the computational basis state |q3 q2 q1 q0⟩.
    energies = pauli_operator().to_matrix().diagonal().real

    def probabilities(theta):
        bound = circuit.assign_parameters(theta)
        return Statevector.from_instruction(bound).probabilities()

    def measure(probs):
        if shots:
            # Each sampled string labels one diagonal entry. Weight that
            # energy by its observed frequency, then sum over strings.
            counts = sampler.multinomial(shots, probs)
            return float(counts @ energies / shots), counts
        return float(probs @ energies), None

    def cost(theta):
        return measure(probabilities(theta))[0]

    angles = rng.normal(0, 0.5, circuit.num_parameters)
    history = [cost(angles)]
    for k in range(1, steps + 1):
        gain = 0.18 / (k + 10) ** 0.602
        c = 0.1 / k**0.101
        delta = rng.choice([-1, 1], size=angles.size)
        # Two energy evaluations estimate the slope along one random
        # direction. Multiplying by its signs updates all angles together.
        slope = (cost(angles + c * delta) - cost(angles - c * delta)) / (2 * c)
        angles -= gain * slope * delta
        history.append(cost(angles))  # Diagnostics only. SPSA uses the pair above.

    probs = probabilities(angles)
    readout, counts = measure(probs)
    return {
        "angles": angles,
        "energy": float(probs @ energies),
        "readout": readout,
        "history": np.asarray(history),
        "counts": {} if counts is None else {
            f"{i:04b}": int(n) for i, n in enumerate(counts) if n
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--steps", type=int, default=100)
    parser.add_argument("--shots", type=int, default=0, help="shots per evaluation, 0 for exact")
    parser.add_argument("--seed", type=int, default=50)
    args = parser.parse_args()
    if args.steps < 1 or args.shots < 0 or args.seed < 0:
        parser.error("use positive steps and nonnegative shots and seed")

    result = fit(args.steps, args.shots, args.seed)
    ground = np.linalg.eigvalsh(oscillator())[0]
    print(f"Local SPSA, {args.steps} steps, seed {args.seed}, shots {args.shots}")
    print(f"Ground energy         H = {ground:.8f}   legacy 16H = {16 * ground:.8f}")
    energy = result["energy"]
    print(f"Final state mean      H = {energy:.8f}   legacy 16H = {16 * energy:.8f}")
    if args.shots:
        print(f"Fresh sample mean     H = {result['readout']:.8f}")
        print("Z counts", result["counts"])


if __name__ == "__main__":
    main()
