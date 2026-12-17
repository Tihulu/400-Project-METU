# %% [markdown]
# # Pauli decomposition, measurement and evolution
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](Qiskit-Pauli_decomposing.ipynb) · [Python source](Qiskit-Pauli_decomposing.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · PHYS 400, METU (2022) · Offline reconstruction
#
# This exercise revisits the operator algebra in Qiskit-Pauli_decomposing.ipynb
# and the tensor loops in tensor const.py. We use explicit NumPy matrices to
# show the calculations behind the old Qiskit operator expressions. The five
# two-qubit Hamiltonian coefficients come from the historical notebook.
# The sampling and evolution tests below are new simulations.
#
# ## 1 · Keep composition distinct from tensor products
#
# $XY=iZ$ acts on one qubit. $X\otimes Y$ acts on two qubits. In the label
# $P_1P_0$, the left letter acts on the most significant bit. Thus
# $XI|00\rangle=|10\rangle$ and $IX|00\rangle=|01\rangle$.
# %%
from itertools import product
import numpy as np
import matplotlib.pyplot as plt

# Store the imaginary entries of Y explicitly to prevent real-valued casts.
basis = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]),
         "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}


def word(label):
    """Expand a Pauli string, in order, as a dense matrix."""
    matrix = np.ones((1, 1), dtype=complex)
    for letter in label:
        matrix = np.kron(matrix, basis[letter])
    return matrix


# A reversed tensor order would swap these two basis vectors.
vectors = np.eye(4, dtype=complex)
np.testing.assert_allclose(word("X") @ word("Y"), 1j * word("Z"))
np.testing.assert_allclose(word("XI") @ vectors[0], vectors[2])
np.testing.assert_allclose(word("IX") @ vectors[0], vectors[1])
print("X ⊗ Y\n", word("XY"))

# %% [markdown]
# ## 2 · Recover the coefficients from a dense Hamiltonian
#
# The trace inner product obeys $\operatorname{Tr}(P^\dagger Q)=2^n\delta_{PQ}$.
# To invert $H=\sum_P c_P P$ we need the denominator
# $c_P=2^{-n}\operatorname{Tr}(P^\dagger H)$. For the two-qubit hydrogen
# example, evaluate all 16 traces, including those expected to vanish.
# %%
# Build the dense test input first. The inverse routine gets only this matrix.
terms = {"II": -1.0523732, "IZ": 0.39793742, "ZI": -0.3979374,
         "ZZ": -0.0112801, "XX": 0.18093119}
H = sum(c * word(label) for label, c in terms.items())


def expand(operator):
    dim = len(operator)
    n = dim.bit_length() - 1
    if operator.shape != (2**n, 2**n):
        raise ValueError("Expected a square matrix of dimension 2**n.")
    # vdot conjugates the first matrix and sums over matching entries.
    coeff = {}
    for letters in product(basis, repeat=n):
        label = "".join(letters)
        value = np.vdot(word(label), operator) / dim
        if abs(value) > 1e-12:
            coeff[label] = value
    return coeff


coeff = expand(H)
rebuilt = sum(c * word(label) for label, c in coeff.items())
np.testing.assert_allclose(rebuilt, H, atol=1e-13)
assert set(coeff) == set(terms)
for label, value in coeff.items():
    print(label, f"{value.real:+.8f}")

# %% [markdown]
# ## 3 · Check an entangled state
#
# A Hadamard on qubit 1 followed by a controlled flip of qubit 0 prepares
# $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$. Both $ZZ$ and $XX$
# have eigenvalue $+1$ on this state. The individual $Z$ means vanish.
# We can evaluate $\langle H\rangle=\sum_P c_P\langle P\rangle$ two ways.
# %%
hadamard = (word("X") + word("Z")) / np.sqrt(2)
# CNOT swaps rows 10 and 11 when the first bit is one.
cnot = vectors[[0, 1, 3, 2]]
bell = cnot @ np.kron(hadamard, basis["I"]) @ vectors[0]


def mean(state, operator):
    return float(np.vdot(state, operator @ state).real)


np.testing.assert_allclose(bell, (vectors[0] + vectors[3]) / np.sqrt(2))
means = {label: mean(bell, word(label)) for label in terms}
energy = sum(terms[label] * means[label] for label in terms)
np.testing.assert_allclose(energy, mean(bell, H))
print("Bell-state means", {p: round(v, 5) for p, v in means.items()})
print(f"Energy {energy:.9f}")

# %% [markdown]
# ## 4 · Estimate the energy in two measurement settings
#
# One bit string $b_1b_0$ gives $z_j=(-1)^{b_j}$ and $z_1z_0$.
# Applying a Hadamard to each qubit before readout gives the analogous
# $x_1x_0$. Use $|01\rangle$ to get stochastic $XX$ counts. The variance
# of the entire diagonal contribution includes correlations among its terms.
# For independent batches the standard error is
# $\sqrt{\widehat{\mathrm{Var}}(D)/S_Z+\widehat{\mathrm{Var}}(A)/S_X}$.
# %%
rng = np.random.default_rng(2022)
initial = vectors[1]
shots = 4096


def readout(state):
    # Draw once per register, then derive both signs from the same outcome.
    ids = rng.choice(4, size=shots, p=abs(state)**2)
    print("Counts in order 00, 01, 10, 11", np.bincount(ids, minlength=4))
    return 1 - 2 * (ids >> 1), 1 - 2 * (ids & 1)


z1, z0 = readout(initial)
x1, x0 = readout(np.kron(hadamard, hadamard) @ initial)
diag = terms["II"] + terms["ZI"]*z1 + terms["IZ"]*z0 + terms["ZZ"]*z1*z0
offdiag = terms["XX"] * x1 * x0
se = np.sqrt((diag.var(ddof=1) + offdiag.var(ddof=1)) / shots)
print(f"{2*shots} simulated shots, estimate {diag.mean()+offdiag.mean():.7f}, "
      f"SE {se:.7f}, exact {mean(initial,H):.7f}")

# %% [markdown]
# ## 5 · Compare exact and split evolution
#
# Split $H=D+A$, with $D$ diagonal and $A=c_{XX}XX$. Because $(XX)^2=I$,
# $e^{-ihA}=\cos(hc_{XX})I-i\sin(hc_{XX})XX$.
# A symmetric second-order step is $S(h)=e^{-ihD/2}e^{-ihA}e^{-ihD/2}$.
# Its accumulated error at fixed $t$ is generally $O((t/m)^2)$ after
# $m$ steps. Compare with the eigensystem of the full matrix.
# %%
D = np.diag(H).real
values, states = np.linalg.eigh(H)
time = 1.7
# Project into the energy basis, phase each amplitude, and transform back.
exact = states @ (np.exp(-1j*time*values) * (states.conj().T @ initial))


def evolve(m):
    h = time / m
    half = np.diag(np.exp(-0.5j*h*D))
    angle = h * terms["XX"]
    middle = np.cos(angle)*word("II") - 1j*np.sin(angle)*word("XX")
    step = half @ middle @ half
    np.testing.assert_allclose(step.conj().T @ step, word("II"), atol=1e-13)
    return np.linalg.matrix_power(step, m) @ initial


steps = 2**np.arange(7)
errors = np.array([np.linalg.norm(evolve(m) - exact) for m in steps])
print("Steps     State error")
for m, error in zip(steps, errors):
    print(f"{m:5d}     {error:.6e}")
assert 3.9 < errors[-2]/errors[-1] < 4.1

# %% [markdown]
# ## 6 · Separate the two errors
#
# A slope of $-2$ in $\log\|\psi_m-\psi\|_2$ versus $\log m$ is a check
# of product-formula convergence. The energy estimator in step 4 has an
# independent $S^{-1/2}$ sampling scale. No sampling enters this plot.
# %%
# Anchor the comparison line to the last computed point.
fig, ax = plt.subplots(figsize=(6.3, 3.3), layout="constrained")
ax.loglog(steps, errors, "o-", label="Symmetric split")
ax.loglog(steps, errors[-1]*(steps[-1]/steps)**2, "--", label=r"$m^{-2}$ guide")
ax.set(xlabel="Number of steps m", ylabel="State error (2-norm)",
       title="Two qubits · NumPy unitary evolution · t = 1.7")
ax.legend()
plt.show()

# %% [markdown]
# The Pauli trace formula is exact in this finite basis. Exhaustively
# evaluating $4^n$ traces only serves as a check for small registers.
# The two measurement settings exploit the special terms of this Hamiltonian.
