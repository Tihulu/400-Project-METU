# %% [markdown]
# # Kerr–Newman filter cost at matched shot counts
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](Kerr-Newman-Filters.ipynb) · [Python source](Kerr-Newman-Filters.py) · [Environment](../requirements.txt) · [Full pilot code and data](archives/Kerr-Newman-Filters.zip)
#
#
# **Çağıl Benibol · Department of Physics, University of Cologne, Germany**
#
# Compare a zero-phase clock, quantum signal processing (QSP) and a
# randomized rational filter on two encodings of the same matrix. Each
# of the twelve replayed trials is an ideal count simulation. We retain
# successes and failures. The counts come from matrix recurrences and
# NumPy's binomial sampler. Gate costs are logical resource estimates.
#
# The operators follow [Destounis, Cardoso and Hintz](https://arxiv.org/abs/2610.07142).
# The fixed-point response follows
# [Yoder, Low and Chuang (2014)](https://doi.org/10.1103/PhysRevLett.113.210501).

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
# ## Choose a signal normalization and a filter length
#
# The dense map encodes $T/8$. Unpreparing normalized rows encodes
# $T/\sqrt8$ up to irrelevant left phases. For a clock we pad to $T/4$
# and halve the length. For $x=\sigma/\alpha$, match the near-zero
# response to $1-Kx^2$ with $K=(L^2-1)(\alpha/8)^2/3$.
# Odd-degree rounding and the half clock make matching approximate.
#
# %%
# The ordering is part of the pseudorandom stream identifier.
from math import ceil, cosh, log2, sqrt, tanh

arms = ("clock_dense", "clock_row", "qsp_dense", "qsp_row",
        "rational_dense", "rational_row")
c_filter = 2.5


def settings(arm, L):
    kind, encoding = arm.split("_")
    alpha = 8 if encoding == "dense" else (4 if kind == "clock" else sqrt(8))
    K = (L**2-1)*(alpha/8)**2/3
    if kind == "clock":
        parameter = L if encoding == "dense" else L//2
    elif kind == "qsp":
        # Pick an odd degree nearest the curvature-matched continuous value.
        degree = sqrt(K*c_filter/tanh(c_filter))
        parameter = max(1, 2*round((degree-1)/2)+1)
    else:
        # The parameter is a geometric success probability, not a degree.
        parameter = 2 / (1 + sqrt(1+2*K))
    return kind, alpha, parameter


for arm in arms:
    print(arm, settings(arm, 512))

# %% [markdown]
# ## Evaluate the response by matrix multiplication
#
# Write $G=T^\dagger T/\alpha^2$, so an eigenvalue of $G$ is $x^2$.
# The clock probability is $[\sin(m\theta)/(m\sin\theta)]^2$ with
# $\theta=\arcsin x$. For QSP evaluate
# $[T_m(\sqrt{1-x^2}\cosh(c/m))/\cosh c]^2$ using
# $2T_m(y)^2-1=T_m(2y^2-1)$.
#
# For the rational variant draw two geometric lengths with success
# probability $u$. If $k$ is their absolute difference, averaging
# $\cos^2(k\theta)$ gives $[1+1/(1+4(1-u)x^2/u^2)]/2$.
# Compute this marginal response by a doubling Neumann series.
# The simulator draws aggregate counts directly from this law.
#
# %%
# Each matrix is only 8 by 8. This fast simulation is classical.
def effect(T, arm, L):
    kind, alpha, m = settings(arm, L)
    eye = np.eye(8)
    G = (T.conj().T @ T)/alpha**2
    if kind == "clock":
        C, Y = eye-2*G, eye
        for _ in range(m.bit_length()-1):
            # Double the clock length using the squared cosine factor.
            Y = (Y + Y @ C)/2
            C = 2*(C @ C) - eye
        return Y
    if kind == "qsp":
        X = 2*cosh(c_filter/m)**2*(eye-G) - eye
        first, second = eye, X
        # The pair holds neighboring Chebyshev polynomials (T_j, T_{j+1}).
        # Each binary digit sends j to 2j or 2j+1.
        for bit in bin(m)[2:]:
            mixed = 2*(first @ second) - X
            if bit == "0":
                first, second = 2*(first @ first)-eye, mixed
            else:
                first, second = mixed, 2*(second @ second)-eye
        return (eye+first)/(2*cosh(c_filter)**2)

    # After t doublings, the remainder is bounded by exp(-2^t/(1+scale)).
    scale = 4*(1-m)/m**2
    ratio = (eye-G)*(scale/(1+scale))
    Y = eye/(1+scale)
    for _ in range(ceil(log2(40*(1+scale)))):
        Y = Y + Y @ ratio
        ratio = ratio @ ratio
    return (eye+Y)/2


# Curvature matching makes the two ideal rational laws coincide at fixed T.
np.testing.assert_allclose(effect(R_test, "rational_dense", 512),
                           effect(R_test, "rational_row", 512), atol=1e-8)
print("Rational response agrees across encodings.")

# %% [markdown]
# ## Count the logical gates per shot
#
# The two encoders cost 128 and 112 CNOTs per call. Each address phase
# contributes $2^d-2$ CNOTs for a $d$-bit selection. With $r=1-u$
# the rational filter has mean walk length $2r/(1-r^2)$ and mean
# phase count $E[k]-2r/(1+r)$. Random lengths have unbounded tails.
#
# %%
# Apply the same phase decomposition across all comparisons.
def logical_cost(arm, L):
    kind, alpha, m = settings(arm, L)
    encoder = 128 if arm.endswith("dense") else 112
    bits = 4 if alpha >= 4 else 3
    if kind == "clock":
        calls = phases = 2*(m-1)
        bits += 1
        qubits = 7 + int(log2(m))
    else:
        qubits = 7 if alpha == 8 else 6
        if kind == "qsp":
            calls, phases = m, m-1
        else:
            r = 1-m
            calls = 2*r/(1-r*r)
            phases = calls - 2*r/(1+r)
    return encoder*calls + (2**bits-2)*phases, qubits


print("Row QSP example (CNOTs per shot, qubits)", logical_cost("qsp_row", 512))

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
# ## Sample the responses and record the cost
#
# Prepare a uniform radial state and a uniform angular state on the
# chosen four-component block. The measured probability is
# $v^\dagger Yv$, where $Y$ is the filter effect. Each 64-shot
# simulated probe generates one integer aggregate. Both operators
# receive five probes per round in ten rounds.
#
# %%
# No high-resolution reference or exact probability enters the move function.
def filter_search(branch, arm, seed=9001, shots=64):
    stream = np.random.SeedSequence([7317, arms.index(arm), 40, branch+1, seed, shots])
    rng = np.random.default_rng(stream)
    z = 0.44-0.09j if branch == 1 else 0.54-0.09j
    lam = complex(branch*4.25)
    angular_state = np.zeros(8)
    start = 4 if branch == 1 else 0
    angular_state[start:start+4] = 0.5
    radial_state = np.ones(8) / sqrt(8)
    records, cx, peak = [], 0, 0
    for step in range(10):
        for op, radius in (("angular", 0.16), ("radial", 0.04)):
            h = radius * 0.68**step
            v = angular_state if op == "angular" else radial_state
            L = length_for(op, branch, step)
            cost, qubits = logical_cost(arm, L)
            peak = max(peak, qubits)
            counts = []
            for direction in directions:
                w = z + h*direction if op == "radial" else z
                u = lam + h*direction if op == "angular" else lam
                T = trial_matrix(op, w, u)
                p = (v @ effect(T, arm, L) @ v).real
                assert -3e-6 <= p <= 1+3e-6
                counts.append(int(rng.binomial(shots, np.clip(p, 0., 1.))))
                cx += shots * cost
            records.append((op, z, lam, h, L, counts))
            if op == "angular":
                lam += move(counts, h)
            else:
                z += move(counts, h)
    return z, lam, records, cx, peak


results = {(b, arm): filter_search(b, arm) for b in (1, -1) for arm in arms}
for arm in arms:
    records = [results[b, arm] for b in (1, -1)]
    assert all(len(trial[2])*5*64 == 6400 for trial in records)
    mean_cx = np.mean([trial[3] for trial in records])
    qubits = max(trial[4] for trial in records)
    print(f"{arm:15s} {qubits:2d} qubits   mean logical CNOTs {mean_cx:,.1f}")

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

# Verify one resource total and two endpoints against main_runs.csv.
# The rational row cost is an expectation. It need not be an integer.
assert results[1, "qsp_row"][3] == 486_763_520
np.testing.assert_allclose([results[b, "qsp_row"][0] for b in (1, -1)],
                           [0.452218-0.087236j, 0.557032-0.098441j], atol=1e-6, rtol=0)
print("The cost model excludes loading, routing, noise and fault tolerance.")
print("A reduction relative to another circuit does not establish a classical speedup.")

