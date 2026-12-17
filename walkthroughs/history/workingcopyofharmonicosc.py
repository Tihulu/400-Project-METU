# %% [markdown]
# # A finite harmonic oscillator and its four-qubit encoding
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](workingcopyofharmonicosc.ipynb) · [Python source](workingcopyofharmonicosc.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · PHYS 400, METU (2022) · Offline reconstruction
#
# This walkthrough revisits workingcopyofharmonicosc.ipynb and the related
# 2022 Python experiments. We distinguish the effect of truncating the
# oscillator from the effect of normalizing a Pauli expansion. We finish with
# the coupled and exponential potentials from the exploratory scripts.
# All numerical results below are fresh NumPy calculations.
#
# ## 1 · Build the ladder operators
#
# In units $\hbar=m=\omega=1$, the truncated lowering matrix has
# $a_{j-1,j}=\sqrt j$ for $1\le j<N$. Set $N=16=2^4$ and construct
# $$Q=(a+a^\dagger)/\sqrt2,\qquad P=(a-a^\dagger)/(i\sqrt2).$$
# %%
from itertools import product
import numpy as np
import matplotlib.pyplot as plt

# The upper diagonal maps |j⟩ onto |j−1⟩ in ascending occupation order.
N = 16
I = np.eye(N)
a = np.diag(np.sqrt(np.arange(1, N)), 1)
ad = a.conj().T
Q = (a + ad) / np.sqrt(2)
P = (a - ad) / (1j*np.sqrt(2))
for operator in (P, Q):
    np.testing.assert_allclose(operator, operator.conj().T)
np.testing.assert_allclose((Q + 1j*P)/np.sqrt(2), a, atol=1e-14)
print("First three transitions", np.diag(a, 1)[:3])

# %% [markdown]
# ## 2 · Track the cutoff exactly
#
# The finite commutator is $[a,a^\dagger]=I-N|N-1\rangle\langle N-1|$.
# Consequently, squaring after truncation yields
# $$H_{\rm cut}=\tfrac12(P^2+Q^2)=
# \underbrace{a^\dagger a+I/2}_{H_{\rm projected}}
# -\tfrac N2|N-1\rangle\langle N-1|.$$
# The alternative $aa^\dagger+I/2$ in harmonicoscilatordeneme.py and
# untitled4.py reverses the order of the number operator. Sorting its
# eigenvalues hides a permutation of the basis states.
# %%
top = np.outer(I[-1], I[-1])
np.testing.assert_allclose(a @ ad - ad @ a, I - N*top, atol=1e-13)
cut = np.real_if_close((P @ P + Q @ Q) / 2)
projected = ad @ a + I/2
reversed_order = a @ ad + I/2
np.testing.assert_allclose(cut, projected - N*top/2, atol=1e-13)
np.testing.assert_allclose(np.linalg.eigvalsh(projected),
                           np.linalg.eigvalsh(reversed_order))
# Keep the basis indices visible. The top-level shift is 8 energy units.
print(" j    cut    projected   reversed")
for j in [0, 1, 7, 14, 15]:
    print(f"{j:2d}  {cut[j,j]:5.1f}    {projected[j,j]:5.1f}       "
          f"{reversed_order[j,j]:5.1f}")

# %% [markdown]
# ## 3 · Reconstruct the historical Pauli coefficient scale
#
# Each diagonal Pauli word $W$ consists of $I$ and $Z$. Any $X$ or $Y$
# factor would make all diagonal entries vanish. The historical notebook
# uses $c_W=\operatorname{Tr}(W^\dagger H_{\rm cut})/16$. The unnormalized
# traces used in the older script sum to $16H_{\rm cut}$, as illustrated
# by the operator in runhamiltonian.py. The factor affects every energy.
# %%
Z = np.diag([1, -1])
raw = np.zeros_like(cut)
words = {}
for letters in product("IZ", repeat=4):
    # Kronecker order follows the bits from most to least significant.
    W = np.array([[1]])
    for letter in letters:
        W = np.kron(W, Z if letter == "Z" else np.eye(2))
    numerator = np.vdot(W, cut)
    words["".join(letters)] = numerator / N
    raw += numerator * W

normalized = raw / N
np.testing.assert_allclose(normalized, cut, atol=1e-13)
print("Pauli word      raw      normalized")
for label, coeff in words.items():
    print(f"{label:>8}      {N*coeff:6.1f}      {coeff:6.1f}")
for name, matrix in [("raw", raw), ("normalized", normalized)]:
    print(name, "ground energy", round(np.linalg.eigvalsh(matrix)[0], 9))

# %% [markdown]
# ## 4 · Run a four-angle variational check
#
# For the product circuit $\bigotimes_j R_y(\theta_j)|0\rangle$, the bit
# probabilities are $\cos^2(\theta_j/2)$ and $\sin^2(\theta_j/2)$. The
# objective $E=\sum_b p_b(H_{\rm cut})_{bb}$ is affine in each
# $\cos\theta_j$. Try $0,\pi$ per coordinate and keep the lower energy.
# This transparent exact-expectation optimizer replaces the historical
# execution setup. A discrete local minimum need not be the ground state.
# %%
def distribution(angles):
    p = np.ones(1)
    for angle in angles:
        p = np.kron(p, [np.cos(angle/2)**2, np.sin(angle/2)**2])
    return p


def expectation(angles):
    return distribution(angles) @ np.diag(normalized)


def optimize(seed):
    rng = np.random.default_rng(seed)
    angles = rng.uniform(-np.pi, np.pi, 4)
    history = [expectation(angles)]
    for _ in range(8):
        previous = angles.copy()
        for bit in rng.permutation(4):
            # Neither the exact minimum nor its bit string enters this decision.
            angles[bit] = 0
            e0 = expectation(angles)
            angles[bit] = np.pi
            e1 = expectation(angles)
            if e0 <= e1 + 1e-13:
                angles[bit] = 0
            history.append(expectation(angles))
        if np.array_equal(previous, angles):
            break
    return np.array(history)


runs = [optimize(seed) for seed in range(64)]
ground = np.linalg.eigvalsh(cut)[0]
assert all(np.all(np.diff(trace) <= 1e-12) for trace in runs)
hits = sum(np.isclose(trace[-1], ground) for trace in runs)
print(f"Hits within NumPy's default tolerance {hits}/{len(runs)}")
print("Final energies and counts", np.unique(np.round([r[-1] for r in runs], 9),
                                            return_counts=True))

# %% [markdown]
# ## 5 · Explain an optimizer trap
#
# For $|1111\rangle$ the energy is $7.5$. Flipping the highest bit
# gives $|0111\rangle$ at the same energy. The other three single flips
# raise the energy. The rule in step 4 chooses the zero bit in a tie.
# Compare the level diagram with the traces to see where the cutoff enters.
# %%
# Classify this degeneracy using exact mathematical ties up to roundoff.
neighbours = [15 ^ (1 << bit) for bit in range(4)]
print("One-bit neighbours", [(format(i, "04b"), round(cut[i,i], 6))
                             for i in neighbours])
fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.5), layout="constrained")
axes[0].plot(np.diag(projected), label="Projected", lw=1.6)
axes[0].plot(np.diag(cut), "o", ms=4, label="Truncate first")
axes[0].set(xlabel="Occupation index", ylabel="Energy", title="Finite matrix")
axes[0].legend()
for trace in runs:
    axes[1].plot(trace, color="#19547d", alpha=0.22, lw=1.1)
axes[1].axhline(ground, ls="--", color="#993d21")
axes[1].set(xlabel="Coordinate updates", ylabel="Expected energy",
            title="64 starts · 4 qubits · exact NumPy")
plt.show()

# %% [markdown]
# ## 6 · Add a second oscillator and a mixed term
#
# With $x=Q\otimes I$ and $y=I\otimes Q$, the uncoupled Hamiltonian
# $H_2=H_{\rm cut}\otimes I+I\otimes H_{\rm cut}$ has pairwise sums as
# eigenvalues. In untitled4.py the exploratory interaction uses an
# elementwise product of $x^4$ and $y^4$. For an operator interaction
# $V=0.005(x^4+y^4)+0.001 x^4y^4$ the final product is matrix composition,
# equal to $Q^4\otimes Q^4$. Keep both calculations for comparison.
# %%
H2 = np.kron(cut, I) + np.kron(I, cut)
single = np.linalg.eigvalsh(cut)
np.testing.assert_allclose(np.linalg.eigvalsh(H2),
                           np.sort(np.add.outer(single, single).ravel()))
Q4 = np.linalg.matrix_power(Q, 4)
x4, y4 = np.kron(Q4, I), np.kron(I, Q4)
base = H2 + 0.005*(x4 + y4)
np.testing.assert_allclose(x4 @ y4, np.kron(Q4, Q4))
# Use Hermitian eigensolvers so the output is ordered and real.
for name, matrix in [("Uncoupled", H2), ("Elementwise", base + 0.001*(x4*y4)),
                     ("Operator product", base + 0.001*(x4 @ y4))]:
    print(f"{name:18s}", np.linalg.eigvalsh(matrix)[:4])

# %% [markdown]
# ## 7 · Implement the exploratory exponential potentials
#
# In targethamiltonian.py and tensor const.py the oscillator-basis
# expressions combine elementwise powers, products and exponentials.
# For a function of the position operator, diagonalize $Q=U\Lambda U^\dagger$
# and evaluate $V(Q)=U\,V(\Lambda)U^\dagger$. The two scalar functions are
# $$V_1(q)=29.167(1-e^{q/7.638})^2,\quad
# V_2(q)=e^{-4q/45.84}[(29.166-58.33)e^{-8q/45.84}+34.55].$$
# These retain the historical constants and signs. The numerical comparison
# concerns finite matrices only. In particular $V_2$ is unbounded below as
# $q\to-\infty$, so its lowest finite eigenvalue has no continuum
# ground-state interpretation.
# %%
grid, U = np.linalg.eigh(Q)
v1 = 29.167 * (1 - np.exp(grid/7.638))**2
v2 = np.exp(-4*grid/45.84)*((29.166 - 58.33)*np.exp(-8*grid/45.84) + 34.55)
# Keep the original entrywise computations separate from the operator model.
old1 = 29.167 * (1 - np.exp(Q/7.638))**2
old2 = np.exp(-4*Q/45.84)*((29.166 - 58.33)*np.exp(-8*Q/45.84) + 34.55*I)
for name, old_values, values in [("V1", old1, v1), ("V2", old2, v2)]:
    potential = (U * values) @ U.conj().T
    # A true function of Q commutes with Q, even away from the position basis.
    np.testing.assert_allclose(Q @ potential, potential @ Q, atol=1e-10)
    archived = (P*P)/2 + old_values
    corrected = (P @ P)/2 + potential
    print(f"{name}, lowest finite eigenvalue, entrywise "
          f"{np.linalg.eigvalsh(archived)[0]:.7f}, "
          f"matrix {np.linalg.eigvalsh(corrected)[0]:.7f}")

# %% [markdown]
# The trace normalization fixes the overall energy scale. Only the cutoff
# prescription changes the last level relative to the projected oscillator.
# For the exploratory interactions, changing the product rule changes the
# operator itself. These are separate effects that a ground energy alone
# cannot distinguish.
