# %% [markdown]
# # A four-qubit radial Hamiltonian and a repeat-visit test
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](hawkingradipytsim.ipynb) · [Python source](hawkingradipytsim.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · PHYS 400, METU (2022) · Offline reconstruction
#
# This study revisits hawkingradipytsim.ipynb and hawkingrad.py. Despite the
# filenames, the observable is a finite test-particle ground energy. The model
# has no dynamical quantum field, particle emission or Hawking spectrum.
# We reconstruct the old operator analytically and run new local simulations.
#
# ## 1 · Compute the momentum block
#
# On the four-point grid, $Q_{jj}=\sqrt{\pi/8}(j-2)$ and
# $F_{jk}=e^{2\pi i j k/4}/2$ for $j,k=0,\ldots,3$.
# With $P=F^\dagger QF$, matrix multiplication gives $B=P^2$.
# %%
import numpy as np
import matplotlib.pyplot as plt

# The factor 1/sqrt(4) keeps F unitary.
indices = np.arange(4)
Q = np.sqrt(np.pi / 8) * np.diag(indices - 2)
F = np.exp(2j * np.pi * np.outer(indices, indices) / 4) / 2
P = F.conj().T @ Q @ F
B = P @ P
np.testing.assert_allclose(F.conj().T @ F, np.eye(4), atol=1e-14)
np.testing.assert_allclose(P, P.conj().T, atol=1e-14)
print("Momentum squared in units of π/16\n", np.real_if_close(16*B/np.pi))

# %% [markdown]
# ## 2 · Embed three overlapping blocks
#
# The four-qubit register orders bits as $q_3q_2q_1q_0$.
# The historical dense kinetic operator is
# $$K=\tfrac12(B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B).$$
# Adjacent blocks share a qubit. Three independent four-point axes would
# require $4^3=64$ basis states. Here the dimension is 16.
# %%
# Build the overlap explicitly. The central block touches the two middle bits.
I = np.eye(2)
left = np.kron(B, np.eye(4))
centre = np.kron(I, np.kron(B, I))
right = np.kron(np.eye(4), B)
K = (left + centre + right) / 2
spectrum = np.linalg.eigvalsh(K)
E0 = spectrum[0]
print(f"Dimension {len(K)}, lowest energy {E0:.10f}")
np.testing.assert_allclose(E0, np.pi/16)

# %% [markdown]
# ## 3 · Derive the Pauli operator independently
#
# $B=\frac{\pi}{16}(3II+XI+2IX+2XX)$, so collecting identical words gives
# $$K=\frac{\pi}{32}(9IIII+XIII+3IXII+3IIXI+2IIIX+2XXII+2IXXI+2IIXX).$$
# The factor $1/2$ in step 2 matters. Omitting it doubles every eigenvalue.
# All words commute and a single local $X$ basis suffices.
# %%
# Keep the string order fixed so XII... flips the most significant bit.
X = np.array([[0, 1], [1, 0]])
weights = {"IIII": 9, "XIII": 1, "IXII": 3, "IIXI": 3,
           "IIIX": 2, "XXII": 2, "IXXI": 2, "IIXX": 2}


def tensor(label):
    matrix = np.ones((1, 1))
    for symbol in label:
        matrix = np.kron(matrix, X if symbol == "X" else I)
    return matrix


pauli = np.pi/32 * sum(w * tensor(label) for label, w in weights.items())
np.testing.assert_allclose(pauli, K, atol=1e-14)
print(f"Maximum entrywise error {np.max(abs(pauli-K)):.3e}")

# %% [markdown]
# ## 4 · Use a repeat visit to isolate the scaling errors
#
# In the project's units $M=5$ and $s(r)=\tfrac12(1+M/(2r))^{1/4}$.
# The dense target at visit $i$ is $H_i=s(r_i)K$. Applying each new
# factor to the previous, already doubled operator gives instead
# $H_i^{\rm old}=2K\prod_{j=1}^i s(r_j)$. Compare the two with a third
# calculation that keeps only the factor-of-two error.
# %%
def scale(r, mass=5.0):
    r = np.asarray(r, dtype=float)
    if np.any(~np.isfinite(r)) or np.any(r <= 0):
        raise ValueError("Radius must be finite and positive.")
    return 0.5 * (1 + mass/(2*r))**0.25


def sweep(radii):
    factors = scale(radii)
    # Broadcast the immutable K over radii. Only the diagnostic accumulates.
    fixed = np.linalg.eigvalsh(factors[:, None, None] * K)[:, 0]
    return fixed, 2 * fixed, 2 * E0 * np.cumprod(factors)


visits = np.array([1.0, 0.1, 1.0])
fixed, doubled, old = sweep(visits)
print("   r       fresh K       doubled       old loop")
for row in zip(visits, fixed, doubled, old):
    print("%4.1f   %11.9f   %11.9f   %11.9f" % row)
np.testing.assert_allclose(fixed[0], fixed[-1])
assert not np.isclose(old[0], old[-1])

# %% [markdown]
# ## 5 · Run a fresh variational search
#
# For $|\psi\rangle=\bigotimes_j R_y(\theta_j)|0\rangle$,
# $\langle X_j\rangle=\sin\theta_j$. The objective is linear in each
# $\sin\theta_j$ separately. With the other angles fixed, evaluations at
# $\pm\pi/2$ therefore suffice for a coordinate minimum. We run 24 seeded
# starts. A coordinate minimum can be local and we keep every result.
# These are exact NumPy expectations. No measured counts guide this search.
# %%
def state(angles):
    # The first angle acts on q3, matching the first letter of each Pauli word.
    psi = np.array([1.0])
    for angle in angles:
        psi = np.kron(psi, [np.cos(angle/2), np.sin(angle/2)])
    return psi


def energy(angles):
    psi = state(angles)
    return float(np.vdot(psi, pauli @ psi).real)


def fit(seed):
    rng = np.random.default_rng(seed)
    angles = rng.uniform(-np.pi, np.pi, 4)
    for _ in range(12):
        before = angles.copy()
        for j in rng.permutation(4):
            # Compare two energy evaluations without using a reference eigenvalue.
            angles[j] = -np.pi/2
            minus = energy(angles)
            angles[j] = np.pi/2
            plus = energy(angles)
            if minus <= plus + 1e-13:
                angles[j] = -np.pi/2
        if np.array_equal(before, angles):
            break
    return energy(angles), angles


trials = [fit(seed) for seed in range(24)]
best, angles = min(trials, key=lambda pair: pair[0])
# Diagonalization enters only after optimization for a check and a success count.
success = sum(abs(e - E0) < 1e-10 for e, _ in trials)
print(f"Best {best:.10f}, ground-state hits {success}/{len(trials)}")
print("Energies and multiplicities", np.unique(np.round([e for e, _ in trials], 9),
                                                return_counts=True))
np.testing.assert_allclose(best, E0, atol=1e-12)

# %% [markdown]
# ## 6 · Estimate the energy in the common measurement basis
#
# The probability of string $b$ is $|\langle b|H_{\rm Had}^{\otimes4}
# |\psi\rangle|^2$. Its energy is the weighted sum of Pauli signs
# $(-1)^{\sum_{j\in P} b_j}$ over all words. One shot gives all signs.
# Compare the fitted state with an intentionally perturbed preparation.
# %%
had = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
rotate = np.kron(np.kron(had, had), np.kron(had, had))
# Diagonal entries after the common basis rotation are the per-string energies.
outcomes = np.diag(rotate @ pauli @ rotate.T)
np.testing.assert_allclose(np.sort(outcomes), spectrum, atol=1e-13)
rng = np.random.default_rng(2022)
shots = 4096
for offset in (0.0, 0.3):
    probabilities = abs(rotate @ state(angles + offset))**2
    counts = rng.multinomial(shots, probabilities)
    estimate = counts @ outcomes / shots
    se = np.sqrt(counts @ ((outcomes-estimate)**2) / ((shots-1)*shots))
    print(f"Offset {offset:.1f} rad, {shots} shots, E {estimate:.7f}, "
          f"SE {se:.7f}, exact {energy(angles + offset):.7f}")
    print("Counts from 0000 to 1111", counts)

# %% [markdown]
# ## 7 · Recover the radius dependence
#
# Positive scaling preserves the minimizing state. A single fitted energy
# yields $E_{\rm fit}(r)=s(r)E_{\rm fit}(K)$ for the 39 radii.
# The historical curve $a(b+c/r)^{1/4}$ has a parameter degeneracy.
# Raising it to the fourth power gives only two identifiable combinations,
# $a^4b$ and $a^4c$. A noiseless linear check gives $M=2\,{\rm slope}/{\rm intercept}$.
# This recovers a model input and supplies no independent mass measurement.
# %%
radii = np.arange(1, 40) / 10
fresh, double_only, cumulative = sweep(radii)
predicted = scale(radii) * best
np.testing.assert_allclose(predicted, fresh, atol=1e-12)
# Use the dense energies to check the scaling relation on an independent grid.
slope, intercept = np.polyfit(1/radii, fresh**4, deg=1)
np.testing.assert_allclose(2*slope/intercept, 5)
print(f"Recovered input mass {2*slope/intercept:.8f}")

fig, ax = plt.subplots(figsize=(7.1, 4.0), layout="constrained")
ax.plot(radii, fresh, label="Dense minimum", lw=2.2)
ax.scatter(radii[::3], predicted[::3], facecolors="none", edgecolors="#142b44",
           label="Scaled variational fit", zorder=3)
ax.plot(radii, double_only, "--", label="Doubled operator")
ax.plot(radii, cumulative, ":", lw=2.5, label="Historical loop minimum")
ax.set(xlabel="Radius (project units)", ylabel="Energy (project units)",
       title="4 qubits · NumPy expectations · one fit scaled across radii")
ax.legend(fontsize=9)
plt.show()

# %% [markdown]
# The repeat visit isolates a memory effect in the historical loop. The
# corrected trend follows entirely from a positive scalar multiplier.
# The common eigenbasis makes direct classical enumeration inexpensive.
