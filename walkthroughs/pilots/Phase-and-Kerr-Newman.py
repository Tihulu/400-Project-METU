# %% [markdown]
# # Phase feedback, adaptive amplification and a charged rotating reference
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](Phase-and-Kerr-Newman.ipynb) · [Python source](Phase-and-Kerr-Newman.py) · [Environment](../requirements.txt) · [Full pilot code and data](archives/Coupled-QNM-Phase-KN.zip)
#
#
# **Çağıl Benibol · Department of Physics, University of Cologne, Germany**
#
# The phase pilot compares five feedback laws on the coupled
# Schwarzschild dCS recurrence at a common oracle-call budget.
# A separate classical continuation then introduces the separated
# Kerr–Newman equations for the next experiment. All counts below
# come from ideal NumPy simulations.
#
# [Molina et al. (2010)](https://doi.org/10.1103/PhysRevD.81.124021)
# give the dCS equations. The rotating charged calculation follows
# [Destounis, Cardoso and Hintz](https://arxiv.org/abs/2610.07142).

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
# ## Recover the missing quadrature
#
# Start with the block-encoded amplitude $a=F/4$. For an odd multiplier
# $m$, the ideal amplified amplitude is
# $u=e^{i\arg a}\sin(m\arcsin|a|)$. Power uses $|u|^2$.
# Two phase tests use $(1+\Re u)/2$ and $(1+\Im u)/2$. The positive
# pivot fixed earlier matters because a global phase would rotate the
# quadratures. The inverse uses the principal branch, which folds beyond
# $|a|=\sin(\pi/(2m))$.
#
# %%
# Each setting spends 65,280 oracle calls per point. Splitting between
# quadratures halves the number of independent shots for each component.
def amplify(a, m):
    if abs(a) == 0:
        return 0j
    return (a / abs(a)) * np.sin(m * np.arcsin(abs(a)))


def phase_estimate(x, y, shots_per_part, m):
    # A finite pair of estimates can give a radius slightly above one.
    w = (2*x/shots_per_part - 1) + 1j*(2*y/shots_per_part - 1)
    if m == 1 or abs(w) == 0:
        return w
    return (w / abs(w)) * np.sin(np.arcsin(min(1., abs(w))) / m)


def power_estimate(k, shots, m):
    # This recovers an estimate of the original power, with finite-shot bias.
    return np.sin(np.arcsin(np.sqrt(k/shots)) / m)**2


print("Largest unfolded amplitude at m=15", np.sin(np.pi/30))

# %% [markdown]
# ## Select an amplification multiplier from a pilot count
#
# The adaptive projected-row variant measures $F$ directly, since only
# one row remains active. Its 960 pilot shots bound $p=|F|^2$ from above
# using the one-sided 99.9% Clopper–Pearson limit $p_U$. Keep a 10% margin
# below the folding threshold. Exclude the pilot counts from the next
# estimate but charge them to the call budget.
#
# %%
# The amplitude oracle already performed a Schur solve for this state.
from scipy.stats import beta


def choose_multiplier(k):
    bound = np.sqrt(beta.ppf(0.999, k+1, 960-k)) if k < 960 else 1.
    for m in (15, 5, 3):
        if bound < 0.9 * np.sin(np.pi/(2*m)):
            return m
    return 1


def measure(F, mode, rng):
    # In the classical simulator the continuous value is private to the
    # sampler. Return the observed clicks and the known resource settings.
    if mode == "adaptive":
        pilot = int(rng.binomial(960, abs(F)**2))
        m = choose_multiplier(pilot)
        shots = 64_320 // m
        k = rng.binomial(shots, abs(amplify(F, m))**2)
        return k, None, m, shots, pilot
    m = 15 if mode in ("amplified", "power15") else 1
    shots = 65_280 // m
    u = amplify(F/4, m)
    if mode.startswith("power"):
        return rng.binomial(shots, abs(u)**2), None, m, shots, None
    x = rng.binomial(shots//2, (1 + u.real)/2)
    y = rng.binomial(shots//2, (1 + u.imag)/2)
    return x, y, m, shots, None


print("Pilot clicks and chosen multiplier", [(k, choose_multiplier(k)) for k in (0, 10, 100, 960)])

# %% [markdown]
# ## Fit the local complex response
#
# Probe at $z+h d_j$ with $d=(1,-1,i,-i)$. A complex linear fit gives
# $s=\sum_j\overline{d_j}a_j/(4h)$ and $\delta=-\bar a_{\rm mean}/s$,
# where the bar with “mean” denotes the sample mean. This approximates a
# holomorphic function even though normalization need not be holomorphic.
# For powers, approximate $p(z)=C|z-z_*|^2$ and take the root inside the
# probe circle. Cap both moves at $h$.
#
# %%
# Keep the radius policy independent of the exact state and target.
directions = np.array([1., -1., 1j, -1j])
radii = (0.024, 0.018, 0.014, 0.010, 0.008, 0.006)


def update(records, h):
    if records[0][1] is not None:
        amplitudes = [phase_estimate(x, y, shots//2, m)
                      for x, y, m, shots, _ in records]
        slope = np.vdot(directions, amplitudes) / (4*h)
        step = -np.mean(amplitudes) / slope if abs(slope) > 1e-14 else 0j
    else:
        p, q, r, s = [power_estimate(k, shots, m)
                      for k, _, m, shots, _ in records]
        t = (p+q+r+s) / 4
        v = (p-q + 1j*(r-s)) / 2
        # The discriminant can become negative because counts fluctuate.
        denominator = t + np.sqrt(max(0., t*t - abs(v)**2))
        step = -h*v / denominator if denominator else 0j
    return step * min(1., h/abs(step)) if abs(step) else 0j


print("Probe directions", directions)

# %% [markdown]
# ## Compare the five policies for the same starts
#
# With $6\times4$ points per trial, the total budget is 1,566,720 calls.
# This is an oracle comparison. Controlled operations, state preparation,
# reflections and hardware errors are outside the model.
#
# %%
# The streams reproduce the first seed from the 32-block phase and adaptive
# studies. Record every count so the feedback can be checked separately.
modes = ("power", "phase", "amplified", "power15", "adaptive")


def phase_run(branch, mode, seed=1001):
    stream = ([72622, 32, branch, seed] if mode == "adaptive"
              else [72620, 32, branch, modes.index(mode), seed])
    rng = np.random.default_rng(np.random.SeedSequence(stream))
    z = starts[branch]
    records = []
    for h in radii:
        trials = [measure(overlap(w, 32, branch), mode, rng)
                  for w in z + h*directions]
        z += update(trials, h)
        records.extend(trials)
    shots = sum(s + 960*(pilot is not None) for _, _, _, s, pilot in records)
    calls = sum(m*s + 960*(pilot is not None) for _, _, m, s, pilot in records)
    assert calls == 1_566_720
    return z, shots, records


phase_results = {(i, arm): phase_run(i, arm) for i in range(2) for arm in modes}
print("Branch     policy       measured shots     relative error")
for (i, arm), (z, shots, records) in phase_results.items():
    print(f"{i:6d}     {arm:11s} {shots:14,d}      {abs(z/references[i]-1):.4%}")
# Independent archived endpoint, used only after all count-driven updates.
assert abs(phase_results[0, "adaptive"][0] - (0.3667771065813692-0.09214126894449416j)) < 1e-10
print("One seed per cell illustrates the loop. It cannot rank the policies.")

# %% [markdown]
# ## Discretize the angular problem for Kerr–Newman
#
# Start a separate calculation with $M=1$, $Q/M=0.4$, $\ell=m=2$,
# spin description $s=-1$ and variable spin $a/M$. The two angular
# components satisfy $(A-\lambda I)v=0$. Remove pole factors before
# interpolation to keep both regular components smooth at the ends.
# For $x_j=\cos[(j+1/2)\pi/n]$ use the first-kind barycentric rule
# $D_{ij}=w_j/[w_i(x_i-x_j)]$ for $i\ne j$ and $D\boldsymbol1=0$.
#
# %%
# Endpoints never coincide with nodes, so the pole factors stay finite.
from functools import lru_cache
import numpy as np

q, s = 0.4, -1


@lru_cache(maxsize=12)
def nodes(n):
    j = np.arange(n)
    theta = np.pi * (j+0.5) / n
    x = np.cos(theta)
    weights = (-1.)**j * np.sin(theta)
    # The identity protects only the temporary diagonal from division by zero.
    D = (weights[None, :] / weights[:, None]) / (x[:, None]-x[None, :]+np.eye(n))
    D -= np.diag(D.sum(axis=1))
    return x, D


def angular(z, spin, points):
    x, D = nodes(points)
    u = np.sqrt(1-x*x)
    diagonal = -1.5/q - s*2*spin*z*q*x/(1-q*q)
    W = 1.5*x/u + s*(2/u - spin*z*(1+q*q)*u/(1-q*q))
    off = []
    for j, sign in ((2, 1), (1, -1)):
        # p and v are the pole exponents of the differentiated component.
        p = (abs(s*2+j)+0.5)/2
        v = (abs(s*2-j)+0.5)/2
        ratio = ((1-x)/(1+x))**(s*sign*0.5)
        correction = u*(p/(1-x) - v/(1+x)) + sign*W
        off.append(1j*ratio[:, None]*(-u[:, None]*D + np.diag(correction)))
    return np.block([[np.diag(diagonal), off[0]], [off[1], -np.diag(diagonal)]])


x_test, D_test = nodes(8)
np.testing.assert_allclose(D_test @ x_test**3, 3*x_test**2, atol=1e-12)
print("Angular shape with four nodes per component", angular(0.44-0.09j, 0.4, 4).shape)

# %% [markdown]
# ## Map the radial contour onto a finite interval
#
# Let $r_\pm=1\pm\sqrt{1-a^2-q^2}$ and set
# $r=r_++c(1-t)/t$, $c=r_+(1+0.85i)$, $t=(1+x)/2$.
# This contour runs from the outer horizon to complex infinity.
# The wave is regularized by extracting $e^{i(2z+\xi)r}(r-r_-)^{4iz}$
# with $\xi=2zq^2/(1-q^2)$ in the horizon-regular representation.
# Write $g$ for the logarithmic derivative of this factor.
# For a row $A\partial_r^2+B\partial_r+C$ the product rule replaces
# $B$ by $B+2Ag$ and $C$ by $C+Bg+A(g^2+g')$.
#
# %%
# Use the chain rule before normalizing each equation. Row normalization
# preserves a null vector and can change the singular values away from a root.
def normalize_rows(matrix):
    norms = np.linalg.norm(matrix, axis=1)
    if np.any(norms == 0):
        raise ArithmeticError("A zero row needs a separate boundary treatment.")
    return matrix / norms[:, None]


def radial(z, lam, spin, n):
    x, D = nodes(n)
    t = (1+x)/2
    rp = 1 + np.sqrt(1-spin**2-q**2)
    c = rp * (1+0.85j)
    r = rp + c*(1-t)/t
    dt, ddt = -t*t/c, 2*t**3/c**2
    delta = (r-rp)*(r-2+rp)
    xi = 2*z*q*q/(1-q*q)
    K = 2*spin - (r*r+spin**2)*z - xi*delta
    derivative = -s*2*z*q/(1-q*q)
    R = derivative*(r-q*q) + 1.5j/q
    h = R + 1j*s*lam
    A = delta*h
    B = ((1-3*s)*(r-1)+2j*K)*h - delta*derivative
    C = -h*(R*R+lam*lam)
    # x=2t-1 accounts for the factors of 2 and 4 multiplying D and D².
    y = r-2+rp
    g = 1j*(2*z+xi) + 4j*z/y
    T = ((4*A*dt**2)[:, None]*(D @ D)
         + (2*(A*ddt+(2*A*g+B)*dt))[:, None]*D
         + np.diag(A*(g**2-4j*z/y**2)+B*g+C))
    return normalize_rows(T)


R_test = radial(0.44-0.09j, 4.25, 0.4, 8)
np.testing.assert_allclose(np.linalg.norm(R_test, axis=1), 1)
print("Radial shape and squared Frobenius norm", R_test.shape, np.linalg.norm(R_test)**2)

# %% [markdown]
# ## Solve a higher-resolution classical reference
#
# Use 13 angular nodes per component and 64 radial nodes. Select the
# angular eigenvalue nearest its spherical limit
# $\lambda_0=\pm\sqrt{4+2.25/q^2}=\pm4.25$ at moderate spins.
# Temporarily replace one radial equation with $y_j=1$. The dropped
# row, evaluated on that constrained solution, supplies a complex
# residual for a two-real-variable root solve. This procedure assumes
# that the imposed normalization is admissible along the continuation.
#
# %%
# Follow each branch from the spherical limit to a/M=0.4 in small steps.
from scipy.linalg import eigvals, solve
from scipy.optimize import root


def continuation(branch):
    guess = 0.38-0.09j if branch == 1 else 0.48-0.095j
    path = []
    for spin in (0., 0.1, 0.2, 0.3, 0.4):
        def eigenvalue(z):
            values = eigvals(angular(z, spin, 13))
            return min(values, key=lambda value: abs(value-branch*4.25))

        def residual(pair):
            z = complex(*pair)
            T = radial(z, eigenvalue(z), spin, 64)
            # Retain the original row for the residual calculation.
            row = T[32].copy()
            e = np.eye(64)[32]
            T[32] = e
            value = row @ solve(T, e)
            return value.real, value.imag

        result = root(residual, [guess.real, guess.imag], tol=1e-10)
        assert result.success and np.linalg.norm(result.fun) < 1e-8
        guess = complex(*result.x)
        path.append((guess, eigenvalue(guess)))
    return path


kn_paths = {b: continuation(b) for b in (1, -1)}
for b, track in kn_paths.items():
    assert abs(track[0][1] - b*4.25) < 1e-10
    print(f"Branch {b:+d} at spin 0.4   z = {track[-1][0]:.9f}   λ = {track[-1][1]:.9f}")
# Archived negative-spin continuation at 64 radial nodes, rounded for testing.
np.testing.assert_allclose([kn_paths[b][-1][0] for b in (1, -1)],
                           [0.452910136-0.086811062j, 0.560994-0.093295j],
                           atol=9e-7, rtol=0)

