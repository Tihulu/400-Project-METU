# %% [markdown]
# # Kerr ringdown with two real search variables
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](Kerr-Advantage.ipynb) · [Python source](Kerr-Advantage.py) · [Environment](../requirements.txt) · [Full pilot code and data](archives/Kerr-Advantage-Pilot.zip)
#
#
# **Çağıl Benibol · Department of Physics, University of Cologne, Germany**
#
# In a reduced search, can measuring a residual save work when state
# preparation already imposes the recurrence? Reconstruct the model,
# run a seeded slice of the original pilot, and separate the full radial
# cutoff from the dimension encoded on qubits.
#
# The calculation follows [Leaver (1985)](https://doi.org/10.1098/rspa.1985.0119)
# and [Cook and Zalutskiy (2014)](https://doi.org/10.1103/PhysRevD.90.124021).
# We use ideal simulated measurement counts. No strain samples or
# processor jobs are required.
#
# ## Convert a dimensionless root to observable units
#
# Set $\chi=0.68$, $M_{\rm det}=68.4M_\odot$ and
# $t_M=GM_{\rm det}/c^3$. For $e^{-i\omega t}$ and $z=M\omega$
# in geometric units, the physical frequency and damping time are
# $f=\Re(z)/(2\pi t_M)$ and $\tau=-t_M/\Im(z)$.
#
# %%
# Start each search from a rounded guess. No exact frequency sets the start.
from math import ceil, log, log1p, sqrt
from functools import lru_cache

import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import root

spin = 0.68
mass_time = 68.4 * 4.9254909476412675e-6
starts = {220: 0.50-0.08j, 221: 0.50-0.24j}


def units(z):
    if z.imag >= 0:
        raise ValueError("This conversion assumes a decaying mode.")
    return z.real/(2*np.pi*mass_time), -1000*mass_time/z.imag


print(f"One geometric time unit is {mass_time*1000:.7f} ms")

# %% [markdown]
# ## Project the spheroidal angular equation
#
# With $s=-2$, $\ell=m=2$ and $c_\theta=\chi z$, solve the angular
# matrix $A_0-4c_\theta X-c_\theta^2 X^2$ in a spin-weighted spherical
# basis. Here $X$ represents $\cos\theta$. Keep the eigenvalue closest
# to its spherical value 4. This prescription is local to the branch
# and frequency range under study.
#
# %%
# Include an extra row before squaring X, then project. This retains
# paths from the last kept harmonic through the first omitted one.
@lru_cache(maxsize=4)
def angular_basis(cutoff=12):
    ell = np.arange(2, cutoff+2, dtype=float)
    diagonal = 4/(ell*(ell+1))
    j = ell[1:]
    off = np.sqrt((j*j-4)**2 / (j*j*(4*j*j-1)))
    X = np.diag(diagonal) + np.diag(off, 1) + np.diag(off, -1)
    A0 = np.diag(ell[:-1]*(ell[:-1]+1)-2)
    return A0, X[:-1, :-1], (X @ X)[:-1, :-1]


def separation(z):
    A0, X, X2 = angular_basis()
    c = spin*z
    values = eigvals(A0 - 4*c*X - c*c*X2)
    return values[np.argmin(abs(values-4))]


assert abs(separation(0)-4) < 1e-14
print("Separation constant at the 220 start", separation(starts[220]))

# %% [markdown]
# ## Assemble the Leaver recurrence
#
# Extract the ingoing horizon and outgoing infinity factors. In the
# remaining series the coefficients obey
# $a_j w_{j+1}+b_j w_j+c_j w_{j-1}=0$. The radial band entries use
# five combinations of the confluent Heun parameters. $N$ is the
# **last index**, so the full recurrence has $N+1$ rows.
#
# %%
# Calculate every frequency-dependent coefficient at the trial z.
def parameters(z):
    h = sqrt(1-spin**2)
    zeta = 1j*z
    xi = 2 - 1j*(2*z*(1+h)-2*spin)/(2*h)
    eta = -1j*(2*z*(1-h)-2*spin)/(2*h)
    p = h*zeta
    alpha = -3+xi+eta-2*zeta
    gamma, delta = -1+2*eta, -1+2*xi
    sigma = (separation(z) + (spin**2-8)*z*z + p*(2*alpha+gamma-delta)
             + (-1-(gamma+delta)/2)*(-2+(gamma+delta)/2))
    return (delta, 4*p-2*alpha+gamma-delta-2, 2*alpha-gamma+2,
            alpha*(4*p-delta)-sigma, alpha*(alpha-gamma+1))


def bands(z, N):
    D0, D1, D2, D3, D4 = parameters(z)
    j = np.arange(N+1)
    a = (j+1)*(j+D0)
    b = j*(-2*j+D1+2)+D3
    c = (j-1)*(j+D2-2)+D4
    return a, b, c


print("Full radial rows", len(bands(starts[220], 192)[1]))

# %% [markdown]
# ## Construct the constrained state
#
# Terminate the recurrence with $w_{N+1}=0$. Sweep backward using
# $p_N=b_N$ and $p_j=b_j-a_j c_{j+1}/p_{j+1}$. Inversion row
# $n=0$ for the fundamental and $n=1$ for the first overtone.
# Set $w_n=1$ and enforce every other equation. Eliminating the tail
# changes only the last retained diagonal. This is classical preprocessing.
#
# %%
# Require at least one row after the pivot. Check nonzero pivots locally.
def setup(z, mode, d, N=192):
    n = mode-220
    assert n in (0, 1) and n+2 <= d <= N+1
    a, b, c = bands(z, N)
    pivots = b.copy()
    for j in range(N-1, n-1, -1):
        if abs(pivots[j+1]) < 1e-14:
            raise ArithmeticError("The chosen elimination pivot is singular.")
        pivots[j] -= a[j]*c[j+1]/pivots[j+1]
    a, b, c = a[:d].copy(), b[:d].copy(), c[:d].copy()
    a[-1], b[-1], c[0] = 0, pivots[d-1], 0
    scales = np.sqrt(abs(a)**2 + abs(b)**2 + abs(c)**2)
    w = np.zeros(d, dtype=complex)
    w[n] = 1
    if n == 1:
        w[0] = -a[0]/b[0]
    for j in range(n+1, d):
        w[j] = -c[j]*w[j-1]/pivots[j]
    # The n=1 residual also contains a contribution from the head row.
    F = pivots[n] - (a[0]*c[1]/b[0] if n else 0)
    T = (np.diag(b/scales) + np.diag(a[:-1]/scales[:-1], 1)
         + np.diag(c[1:]/scales[1:], -1))
    return T, w/np.linalg.norm(w), F/(scales[n]*np.linalg.norm(w))


print("Eight retained rows, 221 residual", setup(starts[221], 221, 8)[2])

# %% [markdown]
# ## Check the measurement identity before sampling
#
# For each tridiagonal row of $T$ the norm is one and each coefficient
# appears in at most three rows, so $\|T\|\le\sqrt3<2$. The encoded
# block $T/2$ has probability $p=\|T\psi\|^2/4$. The constrained state
# leaves only the inversion row active. Thus we can compute the same
# probability directly from its residual inside the classical simulator.
#
# %%
# Exercise both modes and several retained dimensions at nonsolutions.
def flag(z, mode, d):
    _, _, residual = setup(z, mode, d)
    return abs(residual)**2/4


for mode, start in starts.items():
    for d in (4, 8, 16, 32, 64):
        T, psi, residual = setup(start, mode, d)
        vector = np.zeros(d, dtype=complex)
        vector[mode-220] = residual
        np.testing.assert_allclose(T @ psi, vector, atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(T @ psi)**2/4, flag(start, mode, d))
    print(mode, "initial flag probability at d=4", flag(start, mode, 4))

# %% [markdown]
# ## Search with equal shot budgets
#
# Test a nine-point square at each of ten radii $0.012(0.78)^j$.
# Minimize $k\sim\mathrm{Bin}(S,p)$ among points sharing the same $S$.
# Both plans use 1,566,720 shots per run. Staging increases the budget
# deterministically as the radius falls. It does not react to outcomes.
#
# %%
# The center comes first, so an equal number of clicks favors no change.
offsets = [0j] + [complex(x, y) for x in (-1, 0, 1)
                  for y in (-1, 0, 1) if (x, y) != (0, 0)]
radii = 0.012 * 0.78**np.arange(10)
fixed = np.full(10, 17_408)
weights = 1.5**np.arange(10)
staged = np.floor(174_080 * weights/weights.sum()).astype(int)
staged[-1] += 174_080 - staged.sum()
assert 9*fixed.sum() == 9*staged.sum() == 1_566_720


def search(mode, d, plan, seed=1001):
    stream = np.random.SeedSequence([72617, mode, d, plan, seed])
    rng = np.random.default_rng(stream)
    z = starts[mode]
    records = []
    for h, shots in zip(radii, (fixed, staged)[plan]):
        points = [z+h*offset for offset in offsets]
        # Only the integer counts reach the decision rule.
        counts = [int(rng.binomial(shots, flag(w, mode, d))) for w in points]
        winner = int(np.argmin(counts))
        records.append((z, h, int(shots), counts, winner))
        z = points[winner]
    return z, records


results = {(mode, d, plan): search(mode, d, plan)
           for mode in starts for d in (4, 8, 16, 32, 64) for plan in (0, 1)}
print("Replayed searches", len(results))
print("First fixed-budget probe group", results[220, 4, 0][1][0])

# %% [markdown]
# ## Compare with a streaming scalar continued fraction
#
# For the same $N$ the scalar solver needs only the current tail pivot.
# Its residual is $F_0=p_0$ or $F_1=p_1-a_0c_1/b_0$. Keeping the phase
# supplies two real equations for the two real components of $z$.
#
# %%
# Evaluate the radial part in O(N) work and O(1) auxiliary radial storage.
def scalar(z, mode, N):
    D0, D1, D2, D3, D4 = parameters(z)
    pivot = N*(-2*N+D1+2)+D3
    for j in range(N-1, mode-221, -1):
        coupling = (j+1)*(j+D0)*(j*(j+D2-1)+D4)
        pivot = j*(-2*j+D1+2)+D3-coupling/pivot
    return pivot if mode == 220 else pivot-D0*D4/D3


def solve(mode, N):
    def equations(pair):
        F = scalar(complex(*pair), mode, N)
        return F.real, F.imag

    z0 = starts[mode]
    result = root(equations, [z0.real, z0.imag], tol=1e-11)
    assert result.success and np.linalg.norm(result.fun) < 1e-7
    return complex(*result.x)


reference = {mode: solve(mode, 192) for mode in starts}
for mode, z in reference.items():
    frequency, tau = units(z)
    print(f"{mode}   f = {frequency:.6f} Hz   τ = {tau:.6f} ms")
# Rounded archived qnm cross-check, separate from the sampled searches.
np.testing.assert_allclose(list(reference.values()),
                           [0.523975104290084-0.0815126236312j,
                            0.511941147203940-0.2465285750630j], atol=1e-10, rtol=0)

# %% [markdown]
# ## Measure the errors and the rare-event cost
#
# For a known nonzero offset, independent trials have no-click
# probability $(1-p)^S$. Hence $S_{95}=\lceil\log(0.05)/\log(1-p)\rceil$
# shots give at least a 95% chance of one click. This test assumes zero
# background. It does not bound the cost of every frequency estimator.
#
# %%
# Print all 20 outcomes. The sampled slice uses one seed per cell.
for (mode, d, plan), (z, history) in results.items():
    err = abs(z/reference[mode]-1)
    hz, tau = units(z)
    f0, tau0 = units(reference[mode])
    print(f"{mode} d={d:2d} {['fixed', 'staged'][plan]:6s}   "
          f"error {err:7.3%}   Δf {hz-f0:+.3f} Hz   Δτ {tau-tau0:+.3f} ms")
    assert sum(9*row[2] for row in history) == 1_566_720
for mode, z in reference.items():
    p = flag(z+0.001*abs(z), mode, 4)
    print(f"{mode}   95% detection at +0.1% of |z| along Re z   {ceil(log(0.05)/log1p(-p)):,} shots")
assert abs(results[220, 4, 0][0]-(0.5196138419312709-0.08128242705095942j)) < 1e-10

# %% [markdown]
# ## Distinguish the two notions of increasing size
#
# At fixed $N=192$, increasing the retained size $d$ leaves the finite
# root unchanged in exact arithmetic. Setting $N=d-1$ changes the
# boundary truncation. Measure the second-smallest singular value at
# the corresponding root, where one singular direction should vanish.
#
# %%
# Offline spectral diagnostics have no influence on the count-driven search.
for d in (4, 8, 16, 32, 64):
    z_truncated = solve(220, d-1)
    direct = setup(z_truncated, 220, d, d-1)[0]
    retained = setup(reference[220], 220, d, 192)[0]
    sv = np.linalg.svd(direct, compute_uv=False)
    sv_fixed = np.linalg.svd(retained, compute_uv=False)
    assert sv[-1] < 1e-8 and sv_fixed[-1] < 1e-8
    print(f"d={d:2d}   change in z {abs(z_truncated/reference[220]-1):.3g}   "
          f"next σ (direct, fixed tail) = {sv[-2]:.4g}, {sv_fixed[-2]:.4g}")
print("The constrained-state preparation already computes the complex residual.")
print("This implementation provides no evidence of end-to-end quantum advantage.")

