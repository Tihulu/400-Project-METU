# SPDX-License-Identifier: AGPL-3.0-only
# Çağıl Benibol · University of Cologne · Noiseless four-qubit example
# Run in the project's Python 3.12 notebook environment.
# %% Oscillator
import numpy as np
from numpy.testing import assert_allclose

a = np.diag(np.sqrt(np.arange(1, 16)), 1)
Q = (a + a.T) / np.sqrt(2)
P = (a - a.T) / (1j * np.sqrt(2))
H1 = (Q @ Q + P @ P) / 2
print("Oscillator", np.linalg.eigvalsh(H1)[0])

# %% Fourier
j = np.arange(4)
D = np.sqrt(np.pi / 8) * np.diag(j - 2)
F = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
Pd = F.conj().T @ D @ F
psi_x = np.array([0, 1, 0, 0], dtype=complex)
psi_p = F @ psi_x
assert_allclose(F @ Pd @ F.conj().T, D, atol=1e-12)
assert_allclose(F.conj().T @ psi_p, psi_x, atol=1e-12)
print("Momentum probabilities", abs(psi_p)**2)

# %% Hamiltonian
B = Pd @ Pd
I2, I4 = np.eye(2), np.eye(4)
K = (np.kron(B, I4) + np.kron(I4, B)
     + np.kron(np.kron(I2, B), I2)) / 2
M, r = 5.0, 1.0
s = 0.5 * (1 + M / (2*r))**0.25
H = s * K
k0 = np.linalg.eigvalsh(K)[0]
assert_allclose(k0, np.pi / 16, atol=1e-12)
print("Minimum", np.linalg.eigvalsh(H)[0])

# %% Pauli
from itertools import product
from qiskit.quantum_info import Pauli, SparsePauliOp

terms = {}
for letters in product("IXYZ", repeat=4):
    word = "".join(letters)
    c = np.trace(Pauli(word).to_matrix() @ K) / 16
    if abs(c) > 1e-12:
        terms[word] = float(c.real)
op = SparsePauliOp.from_list(list(terms.items()))
assert_allclose(op.to_matrix(), K, atol=1e-12)
assert len(terms) == 8
print("Coefficients of K", terms)

# %% Variational
from qiskit.circuit.library import n_local
from qiskit.primitives import StatevectorEstimator
from qiskit_algorithms import VQE
from qiskit_algorithms.optimizers import SLSQP

ansatz = n_local(4, "ry", "cz", reps=3,
                 entanglement="full")
rng = np.random.default_rng(50)
start = rng.uniform(-np.pi, np.pi, ansatz.num_parameters)
solver = VQE(StatevectorEstimator(), ansatz,
             SLSQP(maxiter=1000, ftol=1e-12),
             initial_point=start)
fit = solver.compute_minimum_eigenvalue(op)
bound = ansatz.assign_parameters(fit.optimal_point)
print("VQE", s * fit.eigenvalue.real)

# %% Readout
from qiskit.primitives import StatevectorSampler

measured = bound.copy()
measured.h(range(4))
measured.measure_all()

def energy(counts):
    total = sum(counts.values())
    def parity(bits, word):
        n = sum(b == "1" and p == "X"
                for b, p in zip(bits, word))
        return (-1)**n
    assert all(set(w) <= {"I", "X"} for w in terms)
    return s * sum(c * count * parity(bits, w)
                   for w, c in terms.items()
                   for bits, count in counts.items()) / total

out = StatevectorSampler(seed=50).run(
    [measured], shots=4096).result()
counts = out[0].data.meas.get_counts()
print(counts, energy(counts))

# %% Device
# Opt-in only. Configure an IBM account outside the script.
RUN_ON_QPU = False
if RUN_ON_QPU:
    from qiskit.transpiler import generate_preset_pass_manager
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2

    service = QiskitRuntimeService()
    qpu = service.least_busy(
        operational=True, simulator=False, min_num_qubits=4)
    pm = generate_preset_pass_manager(
        backend=qpu, optimization_level=1, seed_transpiler=50)
    isa = pm.run(measured)
    print(qpu.name, isa.layout.final_index_layout())
    job = SamplerV2(mode=qpu).run([isa], shots=4096)
    print("Job", job.job_id())
    hw_counts = job.result()[0].data.meas.get_counts()
    print("QPU energy", energy(hw_counts))
