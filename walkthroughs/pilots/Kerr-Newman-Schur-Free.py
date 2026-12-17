# %% [markdown]
# # Kerr–Newman search without a classical Schur state
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](Kerr-Newman-Schur-Free.ipynb) · [Python source](Kerr-Newman-Schur-Free.py) · [Environment](../requirements.txt) · [Full pilot code and data](archives/Kerr-Newman-Schur-Free.zip)
#
#
# **Çağıl Benibol · Department of Physics, University of Cologne, Germany**
#
# Can the optimizer find a mode without solving for the trial amplitudes
# at every step? This pilot replays four count-driven searches on the
# separated equations of [Destounis, Cardoso and Hintz](https://arxiv.org/abs/2610.07142).
# The search simulator uses matrix multiplication and ideal binomial draws.
# A separate classical solver checks the recovered pair $(z,\lambda)$
# only after the trajectories are complete. No coupled two-dimensional
# PDE solver or physical quantum processor is involved.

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
# ## Convert a singular value into a probability
#
# With a dense block $B=T/8$ define $\sin\theta_j=\sigma_j(B)$.
# A uniform superposition over $L$ powers of the walk followed by a
# projection onto the same clock state has acceptance
# $p_j=[\sin(L\theta_j)/(L\sin\theta_j)]^2$, with $p_j=1$ at zero.
# This function has sidelobes. A high count alone cannot identify a mode.
# Each doubling multiplies the response by $\cos^2(L\theta)$.
# Starting from $C=I-2B^\dagger B$ gives the matrix recurrence below.
#
# %%
# Positive powers of two allow an exact doubling sequence in exact arithmetic.
def clock_effect(T, length):
    assert length >= 2 and length & (length-1) == 0
    eye = np.eye(8)
    C = eye - 2*(T.conj().T @ T)/64
    Y = eye
    for _ in range(length.bit_length()-1):
        Y = (Y + Y @ C)/2
        C = 2*(C @ C) - eye
    return Y


# Cross-check the initial probe using a separate singular-value calculation.
# This decomposition is a test. It is absent from the search functions.
_, singular, vh = np.linalg.svd(R_test)
theta = np.arcsin(singular / 8)
expected = (np.sinc(512*theta/np.pi) / np.sinc(theta/np.pi))**2
Y_test = clock_effect(R_test, 512)
np.testing.assert_allclose(Y_test, vh.conj().T @ np.diag(expected) @ vh, atol=2e-9)
print("Initial radial acceptance for uniform input", Y_test.sum().real/8)

# %% [markdown]
# ## Choose the preparation independently of the solution
#
# A random basis input averages the angular response to $\mathrm{tr}(Y)/8$.
# Alternatively prepare equal amplitudes on four coordinates of one
# angular component. Both use a uniform radial state. This choice changes
# the weights $|\langle v_j|\psi\rangle|^2$ of the right singular vectors.
#
# %%
# States are fixed by the desired family, with no trial eigensolve.
def probability(T, op, branch, component, length):
    Y = clock_effect(T, length)
    if op == "angular" and not component:
        value = Y.trace().real / 8
    elif op == "angular":
        begin = 4 if branch == 1 else 0
        value = Y[begin:begin+4, begin:begin+4].sum().real / 4
    else:
        value = Y.sum().real / 8
    assert -1e-6 <= value <= 1+1e-6
    return np.clip(value, 0., 1.)


A_test = normalize_rows(angular(0.44-0.09j, 0.4, 4) - 4.25*np.eye(8))
for flag in (0, 1):
    print("Component input", flag, "angular acceptance", probability(A_test, "angular", 1, flag, 128))

# %% [markdown]
# ## Update from five integer counts
#
# The candidate offsets are $0,h,-h,ih,-ih$. A winning side moves
# a full radius. A central win fits a parabola on each axis with vertex
# $\delta = h(k_+-k_-)/[2(2k_0-k_+-k_-)]$. Ties follow the listed order.
# After each move the radius shrinks by a factor of 0.68.
#
# %%
# This function knows only the counts, their order and the trial radius.
directions = np.array([0, 1, -1, 1j, -1j])


def move(counts, h):
    winner = int(np.argmax(counts))
    if winner:
        return h*directions[winner]

    def vertex(plus, minus):
        curvature = 2*counts[0] - plus - minus
        return (plus-minus)/(2*curvature) if curvature else 0.

    return h * complex(vertex(*counts[1:3]), vertex(*counts[3:5]))


def length_for(op, branch, step):
    # The archived schedules resolve finer structure as the radius falls.
    initial = (128, 512) if branch == 1 else (512, 256)
    return initial[int(op == "radial")] * 2**(step//2)


def trial_matrix(op, z, lam):
    # During both searches a/M and Q/M equal 0.40.
    if op == "angular":
        return normalize_rows(angular(z, 0.4, 4) - lam*np.eye(8))
    return radial(z, lam, 0.4, 8)


assert move([1, 3, 3, 2, 1], 0.04) == 0.04
assert move([5, 5, 5, 5, 5], 0.04) == 0j
print("Clock lengths in the first two rounds",
      [length_for(op, 1, 0) for op in ("angular", "radial")])

# %% [markdown]
# ## Run a small slice of the input sweep
#
# Use $S=64$ shots per probe, ten rounds and two operators. Start from
# the analytic spherical $\lambda$ and a rounded complex frequency.
# The angular update must precede the radial probes within each round.
# A clock shot costs $2(L-1)$ encoder or inverse calls in this model.
#
# %%
# Each record contains the starting coordinates and the five click counts.
# Directions, length and radius let a reader reconstruct all probe locations.
def clock_search(branch, component, seed=7001, shots=64):
    stream = np.random.SeedSequence([7316, 40, branch+1, component, seed, shots])
    rng = np.random.default_rng(stream)
    z = 0.44-0.09j if branch == 1 else 0.54-0.09j
    lam = complex(branch*4.25)
    history = []
    calls = 0
    for step in range(10):
        for op, radius in (("angular", 0.16), ("radial", 0.04)):
            h = radius * 0.68**step
            length = length_for(op, branch, step)
            counts = []
            for direction in directions:
                w = z + h*direction if op == "radial" else z
                u = lam + h*direction if op == "angular" else lam
                T = trial_matrix(op, w, u)
                p = probability(T, op, branch, component, length)
                counts.append(int(rng.binomial(shots, p)))
                calls += 2*(length-1)*shots
            history.append((op, z, lam, h, length, counts))
            if op == "angular":
                lam += move(counts, h)
            else:
                z += move(counts, h)
    return z, lam, history, calls


results = {(b, c): clock_search(b, c) for b in (1, -1) for c in (0, 1)}
for (b, c), (z, lam, steps, calls) in results.items():
    assert sum(len(record[-1]) for record in steps)*64 == 6400
    print(f"Branch {b:+d}   component {c}   calls {calls:,}   initial clicks {steps[0][-1]}")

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

# %% [markdown]
# ## Score the two complex quantities jointly
#
# With a high-resolution reference $z_\star,\lambda_\star$, use
# $\epsilon=\max(|z/z_\star-1|,|\lambda/\lambda_\star-1|)$.
# Require $\epsilon\leq0.01$ and a frequency closer to the requested
# family than the opposite one. This local criterion cannot identify
# every overtone. These few streams illustrate failures as well as hits.
#
# %%
# Keep the scoring operation separate from the trajectory generator.
def score(z, lam, branch):
    target, angular_target = kn_paths[branch][-1]
    opposite = kn_paths[-branch][-1][0]
    ez, el = abs(z/target-1), abs(lam/angular_target-1)
    right = abs(z-target) <= abs(z-opposite)
    return ez, el, right and max(ez, el) <= 0.01


for (b, label), record in results.items():
    ez, el, hit = score(*record[:2], b)
    print(f"{b:+d} {str(label):15s}   z error {ez:8.3%}   λ error {el:8.3%}   hit {hit}")

# These two fixed endpoints are from sweep_runs.csv, seed 7001, component=1.
# Check the gravity miss and the electromagnetic hit after both are measured.
np.testing.assert_allclose([results[b, 1][0] for b in (1, -1)],
                           [0.415688-0.177064j, 0.560417-0.093030j], atol=1e-6, rtol=0)
print("Removing Schur preparation still leaves large clock lengths.")

