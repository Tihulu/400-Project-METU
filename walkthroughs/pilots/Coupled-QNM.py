# %% [markdown]
# # Coupled perturbations and the residual flag
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](Coupled-QNM.ipynb) · [Python source](Coupled-QNM.py) · [Environment](../requirements.txt) · [Full pilot code and data](archives/Coupled-QNM-Pilot.zip)
#
#
# **Çağıl Benibol · Department of Physics, University of Cologne, Germany**
#
# This small replay follows the coupled-field pilot. It uses a charged
# Einstein–Maxwell control and a modified-gravity example to ask when
# coupling survives a constant change of basis. The last cells reproduce
# four of the original fair-start searches with ideal binomial sampling.
# All equations and samples are dimensionless. No detector data enter.
#
# [Leaver (1990)](https://doi.org/10.1103/PhysRevD.41.2986) and
# [Molina et al. (2010)](https://doi.org/10.1103/PhysRevD.81.124021)
# specify the physical models.
#
# ## Test whether one rotation decouples both radii
#
# For axial Reissner–Nordström perturbations at $\ell=2$, the potential
# after removing scalar factors has the form $a(r)I+b(r)C$.
# Consequently $[V(r_1),V(r_2)]=0$. A nonzero commutator for dCS rules
# out a single constant transformation diagonalizing both matrices.
#
# %%
# Take Q/M = 0.4 and b = 100. In R = r/(2M) the matrix multiplying
# the common radial factor has a constant eigenbasis in the charged case.
import numpy as np


def charged(R, q=0.4):
    C = np.array([[3., 2*q], [2*q, 0.]])
    return (6 + q**2 / R**2) * np.eye(2) - C / R


def parity_violating(R, b=100.):
    # The R^-3 mixing and R^-6 scalar term vary independently.
    coupling = np.sqrt(216*np.pi / b) / R**3
    return np.array([[6 - 3/R, coupling],
                     [coupling, 6 + 1/R + 54*np.pi/(b*R**6)]])


def commutator_norm(model):
    a, b = model(1.5), model(4.)
    return np.linalg.norm(a @ b - b @ a)


print("Commutator norms", commutator_norm(charged), commutator_norm(parity_violating))
assert commutator_norm(charged) < 1e-12
assert commutator_norm(parity_violating) > 1e-3

# %% [markdown]
# ## Construct the two-field recurrence
#
# Use $G=c=M=1$, $e^{-i\omega t}$, $z=M\omega$, $R=r/(2M)$ and $x=1-1/R$.
# Factor the ingoing horizon and outgoing infinity terms as
# $Z=e^{-\rho R}R^{-\rho}x^\rho \sum_j w_j x^j$, with $\rho=-2iz$.
# Each $w_j$ contains one gravitational and one scalar coefficient.
# Multiplying the series by $(1-x)^k$ adds $k+1$ lower diagonals.
# In dynamical Chern–Simons gravity (dCS) the extra potential terms give
#
# $$P=(1-x)\operatorname{diag}(3,-1)-\sqrt{216\pi/b}(1-x)^3 X
# -54\pi(1-x)^6\operatorname{diag}(0,1)/b,$$
#
# where $X$ interchanges the fields, $\ell=2$ and $b=M^4\beta=100$.
# The finite matrix sets the omitted coefficients to zero. A converged
# optimizer can still be wrong if the series is truncated too early.
#
# %%
# Build the potential once per basis size. Frequency changes affect only
# three diagonals, so caching this stencil does not store a target root.
from functools import lru_cache
from math import comb
import numpy as np
from scipy import sparse
from scipy.optimize import root
from scipy.sparse.linalg import splu


@lru_cache(maxsize=8)
def potential(n, b):
    # Kronecker products interleave coefficients as g0, s0, g1, s1, ...
    def power(k):
        shifts = list(range(min(n, k + 1)))
        diagonals = [(-1)**j * comb(k, j) * np.ones(n - j) for j in shifts]
        return sparse.diags(diagonals, [-j for j in shifts], format="csc")

    swap = np.array([[0, 1], [1, 0]])
    return (sparse.kron(power(1), np.diag([3., -1.]))
            - np.sqrt(216 * np.pi / b) * sparse.kron(power(3), swap)
            - 54 * np.pi / b * sparse.kron(power(6), np.diag([0., 1.]))).tocsc()


def recurrence(z, n, b=100.):
    # Set the horizon radii of the Schwarzschild background to 1 and 0.
    # These are the q=0 coefficients in the r/(2M) convention, before P.
    j = np.arange(n)
    rho = -2j * z
    upper = j**2 + 2*(rho + 1)*j + 2*rho + 1
    main = -2*j**2 - (2 + 8*rho)*j - 8*rho**2 - 4*rho - 6
    lower = j**2 + 4*rho*j + 4*rho**2 - 1
    base = sparse.diags([upper[:-1], main, lower[1:]], [1, 0, -1])
    return sparse.kron(base, sparse.eye(2), format="csc") + potential(n, b)


starts = (0.38 - 0.09j, 0.48 - 0.10j)
sample = recurrence(starts[0], 32)
print("Rows, columns and stored entries", sample.shape, sample.nnz)
assert sample.shape == (64, 64)

# %% [markdown]
# ## Prepare a state with a single active residual
#
# Normalize the rows and split off the first two unknowns in
# $T=\left(\begin{smallmatrix}B&C\\D&E\end{smallmatrix}\right)$.
# Solve $EY=-D$ and form $S=B+CY$. Locally $E$ must be invertible.
# Fix the pivot $v_i=1$ and enforce the other head equation.
# Then $\psi=(v,Yv)/\|(v,Yv)\|$ leaves only the pivot residual
# $F=(T\psi)_i$. This **classical** preparation already solves most
# of the problem. It also fixes a phase convention for the next pilot.
#
# %%
# Use sparse LU for two right-hand sides, never a dense inverse.
def schur(z, n):
    raw = recurrence(z, n)
    norms = np.sqrt(np.asarray(abs(raw).power(2).sum(axis=1)).ravel())
    T = sparse.diags(1 / norms, format="csc") @ raw
    Y = -splu(T[2:, 2:].tocsc()).solve(T[2:, :2].toarray())
    S = T[:2, :2].toarray() + T[:2, 2:] @ Y
    return S, Y, T


def overlap(z, n, pivot):
    # Pivot 0 selects a gravity-led input and pivot 1 a scalar-led input.
    S, Y, T = schur(z, n)
    other = 1 - pivot
    if abs(S[other, other]) < 1e-14:
        raise ArithmeticError("Switch the imposed normalization at this point.")
    v = np.ones(2, dtype=complex)
    v[other] = -S[other, pivot] / S[other, other]
    psi = np.r_[v, Y @ v]
    psi /= np.linalg.norm(psi)
    residual = T @ psi
    # The discarded equations must still hold after normalization.
    assert np.linalg.norm(np.delete(residual, pivot)) < 1e-10
    return residual[pivot]


print("Initial complex overlaps", [complex(overlap(z, 32, i)) for i, z in enumerate(starts)])

# %% [markdown]
# ## Establish a classical reference for scoring
#
# At a physical root we expect $\det S(z)=0$ if the tail solve is regular.
# Resolve real and imaginary parts together. Compare two cutoffs to
# separate truncation error from the effect of finite counts.
#
# %%
# The feedback functions below take only their own starts and counts.
# Higher-resolution roots are reserved for the final error calculation.
def classical(start, n):
    def equations(pair):
        determinant = np.linalg.det(schur(complex(*pair), n)[0])
        return (determinant.real, determinant.imag)

    fit = root(equations, [start.real, start.imag], tol=1e-10)
    assert fit.success and np.linalg.norm(fit.fun) < 1e-9
    return complex(*fit.x)


references = [classical(z, 512) for z in starts]
for i, z in enumerate(starts):
    relative = abs(classical(z, 32) / references[i] - 1)
    print(f"Branch {i}   z = {references[i]:.8f}   relative cutoff change {relative:.3g}")
    assert references[i].imag < 0 and relative < 1e-6
assert abs(references[0] - references[1]) > 0.1

# %% [markdown]
# ## Count the rare event and test ideal coherent amplification
#
# Every row has unit norm. Cauchy–Schwarz bounds $\|T\|^2$ by the maximum
# column support. At most 12 rows use a given coefficient, so $\alpha=4$
# is conservative. The block $T/4$ gives $p=|F|^2/16$. An odd multiplier
# $m$ changes the ideal flag probability to $\sin^2(m\arcsin\sqrt{p})$.
# The amplified test uses $m$ oracle calls per shot, plus reflections
# and state preparation. The unamplified probability is used in the search.
#
# %%
# The confidence calculation here assumes independent identical trials.
from math import ceil, log, log1p


def calls_for_detection(p, m):
    amplified = np.sin(m * np.arcsin(np.sqrt(p)))**2
    return m * ceil(log(0.05) / log1p(-amplified))


T = schur(starts[0], 32)[2].tocsc()
assert np.diff(T.indptr).max() <= 12
p0 = abs(overlap(starts[0], 32, 0) / 4)**2
print(f"Unamplified p = {p0:.7g}")
for m in (1, 15, 31):
    print(f"Multiplier {m:2d}   oracle calls for at least 95% detection {calls_for_detection(p0, m)}")

# %% [markdown]
# ## Allocate the same total shots in two ways
#
# At round $j$ the center and its eight neighbors are separated by
# $h_j=0.012(0.78)^j$ along each axis. A fixed schedule uses
# 17,408 shots per candidate. A staged schedule increases proportional
# to $1.5^j$ with integer rounding. Both spend 1,566,720 shots per run.
# The staged policy is predetermined.
#
# %%
# List the center first so the first minimum also resolves a count tie.
offsets = [0j] + [complex(x, y) for x in (-1, 0, 1)
                  for y in (-1, 0, 1) if (x, y) != (0, 0)]
radii = 0.012 * 0.78**np.arange(10)
budget = 1_566_720
fixed = np.full(10, budget // 90)
weights = 1.5**np.arange(10)
staged = np.floor((budget / 9) * weights / weights.sum()).astype(int)
staged[-1] += budget // 9 - staged.sum()
assert fixed.sum() * 9 == staged.sum() * 9 == budget
print("Staged shots per point", staged)

# %% [markdown]
# ## Use only the observed counts to move
#
# For a common per-round budget $S_j$, draw $k\sim\mathrm{Bin}(S_j,p)$
# and choose the smallest $k$. The model knows $p$ to generate a draw.
# The selection rule sees only nine integer counts.
#
# %%
# Retain the trajectory to make every choice auditable.
def search(pivot, schedule, policy_id, seed=1001):
    stream = np.random.SeedSequence([72619, pivot, 32, policy_id, seed])
    rng = np.random.default_rng(stream)
    z = starts[pivot]
    history = []
    for h, shots in zip(radii, schedule):
        points = [z + h*w for w in offsets]
        counts = [rng.binomial(shots, abs(overlap(w, 32, pivot) / 4)**2)
                  for w in points]
        winner = int(np.argmin(counts))
        history.append((z, counts, winner))
        z = points[winner]
    return z, history


results = {(i, j): search(i, plan, j)
           for i in range(2) for j, plan in enumerate((fixed, staged))}
print("Gravity, fixed schedule, first round", results[0, 0][1][0])

# %% [markdown]
# ## Score successes and failures
#
# A hit requires $|z-z_\star|/|z_\star|\leq0.01$ and a frequency
# nearer the intended branch. A low count can result from statistical
# fluctuations. One stream cannot estimate the population success rate.
#
# %%
# These regression values come from fair_endpoints.csv, 32 blocks, seed 1001.
# They are first introduced after the search has returned.
for (i, j), (z, history) in results.items():
    err = abs(z/references[i] - 1)
    right = abs(z-references[i]) < abs(z-references[1-i])
    print(f"{['gravity', 'scalar'][i]:7s} {['fixed', 'staged'][j]:6s}   "
          f"z = {z:.7f}   error {err:.3%}   hit {err <= 0.01 and right}")
    assert all(winner == np.argmin(counts) for _, counts, winner in history)

assert abs(results[0, 0][0] - (0.36324983894167806-0.10674703629255941j)) < 1e-11
print("State preparation includes a classical tail solve at every trial.")

