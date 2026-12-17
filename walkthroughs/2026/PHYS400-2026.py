# %% [markdown]
# # Can a spherical cavity's vibrations reveal its geometry?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](PHYS400-2026.ipynb) · [Python source](PHYS400-2026.py) · [Environment](../requirements.txt)
#
#
# *Annotated teaching edition · 17 December 2026 · AGPL-3.0-only. This edition adds code comments, local checks and a script equivalent to the notebook.*
#
# **English** · [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/2026/PHYS400-2026.tr.ipynb) · [Study guide](https://github.com/Tihulu/400-Project-METU/blob/main/2026/README.md) · [Paper](https://github.com/Tihulu/400-Project-METU/blob/main/2026/paper/Matched-Cavities.pdf)
#
# **Çağıl Benibol** · University of Cologne · 2026
#
# From a Klein–Gordon field to a quantum circuit
#
# Imagine a wave trapped between two concentric spherical mirrors. You cannot see the wave directly, but you can measure the frequencies at which it forms standing waves. Can those frequencies tell you where the mirrors are or which geometry describes the space between them?
#
# | Experiment | What changes | What we ask |
# |---|---|---|
# | A · Schwarzschild | The inner wall position and how we define the distance between the walls | How far is the second frequency from twice the first? |
# | B · Position | Two inner radii in the same geometry | Can the third mode tell the two positions apart? |
# | C · Geometry | Schwarzschild and Damour–Solodukhin exteriors | Which tells the two geometries apart more clearly, the fourth radial mode or the first dipole mode? |
#
# In the first six sections, we solve the wave equation and compare the results across cavities.
# Then we use VQE, SSVQE and VQD to solve a small matrix approximation of the same equation.
# We also test how many gates it takes to prepare a state on a 4–12 qubit grid and how the number of measurements affects the results.
#
# All numerical data come from the model. The experiments run on a classical computer using numerical solvers and a quantum circuit simulator.
#
# ### Running this tutorial
#
# Use the shared Python environment. Each table is kept in the dictionary `tables`. The figures and data are generated locally. No credentials are required.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "2026").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "2026"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Step 01 · Prepare a reproducible local calculation. Keep generated data separate from the
# published results.
import sys, csv, io
from pathlib import Path
from importlib.metadata import version
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from IPython.display import display, Image

tables = {}
print("Python", sys.version.split()[0])
for package in ("numpy", "scipy", "matplotlib", "qiskit", "qiskit-aer"):
    print(package, version(package))


def save_table(name, rows):
    """Keep the calculated rows separate from the archived CSV files."""
    tables[name] = list(rows)


plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.labelcolor": "#192e42",
        "text.color": "#192e42",
        "axes.titleweight": "bold",
        "legend.frameon": False,
        "lines.linewidth": 2,
    }
)
navy, sea, rust, grey = "#1b4578", "#00796c", "#ba4b27", "#768496"


# Render each figure to memory so the executed notebook keeps the plot even when the runtime is
# offline.
def show_figure(fig, name):
    buffer = io.BytesIO()
    fig.savefig(buffer, format="png", dpi=123, bbox_inches="tight")
    from IPython import get_ipython

    if get_ipython() is not None:
        display(Image(data=buffer.getvalue()))
    else:
        print(name, "figure computed")
    plt.close(fig)

# %% [markdown]
# ## 1 · Which length do we hold fixed?
#
# We use units with $G=c=\hbar=1$. The areal radius $R$ tells us that the sphere has area $4\pi R^2$.
# Our unit of length is $M$. We define $x=R/M$ and $d=x_{\rm in}-2>0$. A stationary clock at infinity sets our time scale.
#
# $$ds^2=-A(x)\,dt^2+\frac{dR^2}{B(x)}+R^2d\Omega^2,\quad
# B=1-\frac2x,\qquad A=1-\frac{2p}{x}.$$
#
# - With $p=1$ we obtain the Schwarzschild exterior.
# - With $p=1/(1+\lambda^2)$ we obtain the Damour–Solodukhin exterior, with the time factor normalized to one at infinity. We hold the spatial scale $M$ fixed across both models. The mass inferred from distant orbits can be $pM$.
# - With $p=0$ we have $A=1$. All stationary clocks now run at the same rate, while the spatial geometry stays the same.
#
# The **proper width** is the distance we would measure with radial rulers, in units of our length scale.
# It is $w=L/M=\int_{x_i}^{x_o}dx/\sqrt B$. The code uses `L` for this dimensionless number.
# Let $b=x_o-2$. Evaluating the integral gives $F(z)=\sqrt{z(z+2)}+2\,\mathrm{arsinh}\sqrt{z/2}$ and $F(b)-F(d)=w$.
# Once we choose the inner wall, we solve this equation for the outer wall.

# %%
# Step 02 · Convert the chosen proper width into an outer wall position.
from functools import lru_cache
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp


# d=R_in/M-2 > 0.  Metric = -A dt^2 + dR^2/B + R^2 dΩ², x=R/M.
# A=1-2p/x, B=1-2/x. p=1 Schwarzschild, p=0 unit lapse.
# DS exterior: p=1/(1+lambda**2), time at infinity normalized.
def proper(d):
    return np.sqrt(d * (d + 2.0)) + 2 * np.arcsinh(np.sqrt(d / 2))


@lru_cache(maxsize=16384)
def outside(d, L):
    if not (d > 0 and L > 0):
        raise ValueError("Both d and L/M must be positive")
    # The radial line element exceeds dx for x > 2. Hence a coordinate increment L contains
    # at least L of proper distance and brackets the unique root.
    return brentq(lambda b: proper(b) - proper(d) - L, d, d + L + 1.0e-10, xtol=1.0e-14)

# %% [markdown]
# ## 2 · From the field equation to the Hamiltonian
#
# **Step 1.** A massless scalar field with no direct coupling to curvature obeys $\Box\Phi=0$.
# The metric determinant gives $\sqrt{-g}=R^2\sin\theta\sqrt{A/B}$. The wave equation becomes
#
# $$-\frac{1}{A}\partial_t^2\Phi+
# \frac{\sqrt{B/A}}{R^2}\partial_R(R^2\sqrt{AB}\,\partial_R\Phi)
# +\frac{\Delta_\Omega\Phi}{R^2}=0.$$
#
# **Step 2.** Write $\Phi=e^{-i\omega t}Y_{\ell m}(\theta,\phi)u(R)/R$.
# The second time derivative contributes $-\omega^2$ and the angular Laplacian contributes $-\ell(\ell+1)$.
# For $\ell=0$ the field is constant over each sphere. The dipole sector has $\ell=1$.
#
# **Step 3.** Choose the optical coordinate so that $d\xi=dx/\sqrt{AB}$. Set $\xi=0$ at the inner wall and $\xi=X$ at the outer wall.
# The optical length $X$ is the coordinate time a light ray takes to travel radially between the walls, measured in units of $M$.
# Since $dx/d\xi=\sqrt{AB}$, differentiating once more gives $d^2x/d\xi^2=(AB)'/2$. The prime denotes a derivative with respect to $x$.
# In $u/R$ the factor $1/R$ cancels the first derivative term. This leaves
#
# $$\underbrace{\left[-\frac{d^2}{d\xi^2}+U_\ell(x)\right]}_{H_\ell}u=k^2u,\quad
# U_\ell=\frac{A\ell(\ell+1)}{x^2}+\frac{(AB)'}{2x},\quad k=M\omega.$$
#
# **Step 4.** For our two perfectly reflecting walls we impose $u(0)=u(X)=0$.
# Each eigenvalue is a squared dimensionless frequency. To get the frequency, take the positive square root.
# Setting $p=1$ gives $U_0=2(1-2/x)/x^3$. For $p=0$ we obtain $U_0=1/x^3$.
#
# **Numerical detail.** With $s=x-2$ we have $d\xi=(s+2)ds/\sqrt{s(s+a)}$, where $a=2(1-p)$.
# For $a=0$ an antiderivative is $s+2\log s$. For $a>0$ the substitution $s=a\sinh^2 z$ gives $(4-a)z+a\sinh z\cosh z$.
# We use Newton's method to find the radii that correspond to equally spaced optical coordinates. We check the residual after each inversion.

# %%
# Step 03 · Place the interior nodes uniformly in optical length, where the second-derivative
# coefficient is constant.
def grid(d, L, p, N, ell=0):
    """N interior points equally spaced in optical coordinate. Return X/M and U=M²V."""
    if not 0 <= p <= 1:
        raise ValueError("p outside [0,1]")
    b = outside(d, L)
    a = 2 * (1 - p)
    # At p = 1 the primitive has a logarithmic limit. Use it directly to avoid division by
    # zero.
    if a == 0.0:
        zi, zo = 0.5 * np.log([d, b])

        def prim(z):
            return 4 * z + np.exp(2 * z)

        def delta(z):
            return np.exp(2 * z)

    else:
        zi, zo = np.arcsinh(np.sqrt(np.array([d, b]) / a))

        def prim(z):
            return (4 - a) * z + a * np.sinh(z) * np.cosh(z)

        def delta(z):
            return a * np.sinh(z) ** 2

    D = prim(zo) - prim(zi)
    xi = prim(zi) + D * np.arange(1, N + 1) / (N + 1)
    z = np.full(N, zo)
    # Invert the optical primitive at all nodes together using Newton updates. Verify the
    # residual before building the potential.
    for _ in range(32):
        dz = (prim(z) - xi) / (4 + 2 * delta(z))
        z -= dz
        if np.max(abs(dz)) < 2e-14:
            break
    if np.max(abs(prim(z) - xi)) > 2e-11:
        raise ArithmeticError("optical coordinate inversion")
    delta_x = delta(z)
    x = 2 + delta_x
    # The centrifugal barrier enters separately and vanishes in the monopole sector.
    U = (2 * (1 - p) + (1 + p) * delta_x) / x**4 + ell * (ell + 1) * (x - 2 * p) / x**3
    return D, U

# %% [markdown]
# ## 3 · Checking the same frequency three ways
#
# **Grid.** With $N$ interior points the spacing is $h=X/(N+1)$. We approximate the second derivative by
# $(u_{j+1}-2u_j+u_{j-1})/h^2$. Including the minus sign from the Hamiltonian gives $2/h^2+U_j$ on the main diagonal and $-1/h^2$ on the two adjacent diagonals.
# We already know the wave vanishes at the walls, so only the interior values are unknown.
# We calculate the frequencies at spacings $h$ and $h/2$, then combine them as $(4k_{h/2}-k_h)/3$ to cancel the leading error proportional to $h^2$.
#
# **Phase.** Write $u=r\sin\theta$ and $du/d\xi=kr\cos\theta$. The phase then satisfies $d\theta/d\xi=k-(U/k)\sin^2\theta$.
# It starts at zero at the first wall and must reach $n\pi$ at the second. We can find the frequency that meets this condition without building a matrix.
# The code integrates the equation using $y=\log(x-2)$.
#
# **Sine basis.** We approximate $u$ by a weighted sum of the first $K$ sine functions that vanish at both walls.
# We evaluate the derivative term exactly and the potential term by numerical summation. We will use this approach in the quantum circuit.
#
# To compare frequencies we define $q_n=k_{n0}/(n k_{10})$ and $D=1-q_2$.
# In a continuous cavity with zero potential, $q_n=1$ and $D=0$.

# %%
# Step 04 · Solve the tridiagonal Dirichlet problem and convert its eigenvalues k² to frequencies
# k.
def fd(d, L=4.0, p=1.0, N=511, free=False, nmax=3, ell=0):
    """Second-order finite differences with Dirichlet walls; first 3 frequencies."""
    D, U = grid(d, L, p, N, ell)
    t = ((N + 1) / D) ** 2
    k2 = eigh_tridiagonal(
        2 * t + U * (not free),
        np.full(N - 1, -t),
        eigvals_only=True,
        select="i",
        select_range=(0, nmax - 1),
    )
    return np.sqrt(k2)


def modes(d, L=4.0, p=1.0, N=511):
    """Richardson extrapolate k on nested grids N,2N+1."""
    # A nested grid halves the spacing. Richardson extrapolation cancels the leading
    # quadratic error.
    return (4 * fd(d, L, p, 2 * N + 1) - fd(d, L, p, N)) / 3

# %% [markdown]
# Now follow the phase to find the eigenvalues independently of the matrix calculation.

# %%
# Step 05 · Obtain an independent frequency reference by integrating the Prüfer phase.
def phase(d, L=4.0, p=1.0, nmax=3, ell=0):
    """Continuum check: integrate the Prüfer equation in y=ln(x-2).
    No optical grid, discretized matrix or finite-difference eigenvalue is used.
    """
    ylo, yhi = np.log([d, outside(d, L)])
    a = 2 * (1 - p)

    # Use log(x − 2) to resolve the rapidly varying radial coordinate close to the horizon.
    def rhs(y, th, k):
        e = np.exp(y)
        x = 2 + e
        v = (a + (1 + p) * e) / x**4 + ell * (ell + 1) * (e + a) / x**3
        return x * np.sqrt(e / (e + a)) * (k - (v / k) * np.sin(th) ** 2)

    def end(k):
        res = solve_ivp(
            rhs,
            (ylo, yhi),
            [0.0],
            args=(k,),
            method="DOP853",
            rtol=2e-12,
            atol=2.0e-13,
            max_step=(yhi - ylo) / 28,
        )
        if not res.success:
            raise ArithmeticError(res.message)
        return res.y[0, -1]

    # The nth mode reaches nπ at the outer wall. Bracket each root independently in
    # frequency.
    return np.array(
        [
            brentq(
                lambda k: end(k) - n * np.pi, 1.0e-4, 1.05 * n * np.pi / L + 0.5, xtol=5.0e-13
            )
            for n in range(1, nmax + 1)
        ]
    )


def ratios(k):
    return k[..., 1:] / (np.arange(2, k.shape[-1] + 1) * k[..., :1])

# %% [markdown]
# A logarithmic search samples the interval even where $d$ is very small. To find a second position, we look for the same ratio on the other side of the peak.

# %%
# Step 06 · Locate the strongest departure from equal spacing by minimizing the second frequency
# ratio.
def peak(L, N=511):
    def f(t):
        return ratios(modes(np.exp(t), L, 1.0, N))[0]

    # First locate the deepest q2 minimum on a log grid, then refine it.
    ts = np.linspace(-20, np.log(8.0), 121)
    i = int(np.argmin([f(t) for t in ts]))
    if i == 0 or i == len(ts) - 1:
        raise ArithmeticError("extend scan")
    result = minimize_scalar(
        f, method="bounded", bounds=ts[[i - 1, i + 1]], options={"xatol": 3e-7}
    )
    if not result.success:
        raise ArithmeticError("peak fit")
    d = np.exp(result.x)
    return d, modes(d, L, 1.0, N)


def paired(d1=0.001, L=4.0):
    dp, _ = peak(L)
    q = ratios(modes(d1, L))[0]
    if not d1 < dp:
        raise ValueError("select a point to the left of the peak")
    # Restrict the second root to the opposite side of the extremum to avoid rediscovering
    # the first radius.
    return brentq(lambda d: ratios(modes(d, L))[0] - q, dp, 8.0, xtol=1e-12)

# %% [markdown]
# The functions below build the small matrix in the sine basis and let us hold the optical length fixed.
# Given $X$ in Schwarzschild, we solve $b-d+2\log(b/d)=X$ for the outer wall.

# %%
# Step 07 · Use a sine expansion to separate the analytic kinetic matrix from the sampled
# potential.
def basis(d, L=4.0, p=1.0, K=4, N=256, ell=0):
    """Continuum sine kinetic matrix with quadrature for potential only."""
    D, V = grid(d, L, p, N, ell)
    j = np.arange(1, K + 1)
    S = np.sqrt(2 / (N + 1)) * np.sin(np.pi * np.outer(j, np.arange(1, N + 1)) / (N + 1))
    # Dirichlet sines diagonalize the kinetic term exactly. Quadrature is needed only for
    # potential matrix elements.
    T = (np.pi * j / D) ** 2
    return S, T, V


def ritz(d, L=4.0, p=1.0, K=4, N=256, nmax=3, ell=0):
    S, T, V = basis(d, L, p, K, N, ell)
    return np.sqrt(np.linalg.eigvalsh(np.diag(T) + (S * V) @ S.T)[:nmax])


def matchX(d, X):
    """Proper width L/M of a Schwarzschild shell with optical length X."""
    # b-d+2 log(b/d)=X. Solve in the logarithm for accuracy near the horizon.
    # Find the wall ratio first, then recover the proper width corresponding to the chosen
    # optical length.
    s = brentq(lambda z: d * np.expm1(z) + 2 * z - X, 0, X / 2, xtol=5e-15)
    return proper(d * np.exp(s)) - proper(d)


def peakX(X, N=511):
    def f(t):
        d = np.exp(t)
        return ratios(modes(d, matchX(d, X), 1.0, N))[0]

    ts = np.linspace(-16, np.log(8.0), 121)
    i = int(np.argmin([f(t) for t in ts]))
    if i == 0 or i == len(ts) - 1:
        raise ArithmeticError("extend scan")
    res = minimize_scalar(
        f, method="bounded", bounds=ts[[i - 1, i + 1]], options={"xatol": 3e-7}
    )
    if not res.success:
        raise ArithmeticError("peak fit")
    d = np.exp(res.x)
    return d, modes(d, matchX(d, X), 1.0, N)

# %% [markdown]
# ### Two quick checks
#
# For a cavity with zero potential the exact grid frequencies are $k_n=2\sin[n\pi/(2(N+1))]/h$.
# Reproducing them checks the boundary conditions and the signs in the matrix.
#
# The second check connects this calculation to the 2022 test-particle calculation. When $A=1$ and $\ell=0$, the spatial Schrödinger Hamiltonian $-\Delta_\Sigma/(2m)$ gives $E=k^2/(2mM^2)$.
# The original example used $m=1,M=5$ and $w=4$. The factor $1/2$ comes from the particle's kinetic energy.
# For the Klein–Gordon frequency we simply take the positive square root of the eigenvalue.

# %%
# Step 08 · Test the free discrete spectrum and the unit-lapse limit before trusting the wall
# scan.
X0 = grid(0.2, 4.0, 1.0, 16)[0]
free_k = fd(0.2, N=16, free=True, nmax=4)
formula = 34 / X0 * np.sin(np.arange(1, 5) * np.pi / 34)
assert np.allclose(free_k, formula, rtol=0.0, atol=2e-13)
assert abs(grid(0.2, 4.0, 0.0, 16)[0] - 4.0) < 1e-12
# Cross-check the earlier shell energy after restoring its mass and length conventions.
for d, old in [(0.2, 0.0130380469), (8.0, 0.0123492286)]:
    energy = fd(d, 4.0, 0.0, 256)[0] ** 2 / (2 * 1 * 5**2)
    assert abs(energy - old) < 1.0e-10
    print(f"xᵢ = {2+d:4.1f}    E = {energy:.10f}")
print("Optical length X =", round(X0, 9))

# %% [markdown]
# ## 4 · Experiment A — Moving the Schwarzschild cavity
#
# In the first scan we keep $w=4$. In the second, we fix the optical length at its value for $x_i=2.2$ and let the proper width vary as we move the walls.
# In the third scan we make all stationary clocks run at the same rate.
#
# We first locate the peak on a logarithmic grid and then refine the search around it. The numerical search covers a finite interval.

# %%
# Step 09 · Repeat the search at four proper widths and one fixed optical length.
peaks = []
for w in (1.0, 2.0, 4.0, 8.0, None):
    d, k = peak(w) if w else peakX(X0)
    width = w or matchX(d, X0)
    optical, _ = grid(d, width, 1.0, 8)
    # Confirm each optimum with the independent continuous phase solver.
    kphase = phase(d, width, 1.0)
    assert max(abs(k - kphase)) < 1e-8
    peaks.append(
        dict(
            fixed="w" if w else "X",
            d=d,
            Rin_M=2 + d,
            width=width,
            optical=optical,
            D_percent=100 * (1 - ratios(kphase)[0]),
            k1=kphase[0],
        )
    )
    print(
        f"{peaks[-1]['fixed']} fixed   w={width:.5f}   X={optical:.6f}   "
        f"xᵢ={2+d:.7f}   D={peaks[-1]['D_percent']:.6f}%"
    )
save_table("peaks", peaks)
scan = []
# Keep the three constraints distinct when collecting data for the comparison plot.
for label, p in [("proper", 1.0), ("optical", 1.0), ("unit", 0.0)]:
    for d in np.geomspace(1e-7, 50, 175):
        w = matchX(d, X0) if label == "optical" else 4.0
        k = modes(d, w, p, 255)
        q2, q3 = ratios(k)
        scan.append(
            dict(
                control=label,
                d=d,
                width=w,
                X=grid(d, w, p, 4)[0],
                k1=k[0],
                k2=k[1],
                k3=k[2],
                q2=q2,
                q3=q3,
                D_percent=100 * (1 - q2),
            )
        )
save_table("scan", scan)

# %% [markdown]
# **Why is the peak between the two extremes?** Far away, $U_0$ approaches zero.
# As the inner wall approaches $2M$ at fixed $w$, the optical length grows. The potential remains strongest near the outer wall, where standing waves must vanish.
# In both limits the frequency ratio approaches its value for a cavity with zero potential.
# The paper gives an upper bound that supports this argument. This also helps explain why two different inner wall positions can give the same $D$.

# %%
# Step 10 · Visualize the different peak positions and the two radii that reproduce one ratio.
fig, ax = plt.subplots(1, 2, figsize=(9, 3.55), layout="constrained")
for label, desc, col, ls in [
    ("proper", r"$w=4$", navy, "-"),
    ("optical", r"$X=7.3605$", rust, "--"),
    ("unit", r"$A=1,\ w=4$", sea, ":"),
]:
    rows = [r for r in scan if r["control"] == label]
    ax[0].semilogx(
        [r["d"] for r in rows], [r["D_percent"] for r in rows], ls, c=col, label=desc
    )
for r, c in zip([peaks[2], peaks[4]], [navy, rust]):
    ax[0].scatter(r["d"], r["D_percent"], color=c, zorder=3)
ax[0].set(
    xlabel=r"Inner offset $d=R_{\rm in}/M-2$", ylabel=r"$100(1-q_2)$  [%]", ylim=(-0.25, 8.35)
)
ax[0].set_title("a   Moving the walls", loc="left")
ax[0].legend(loc="upper left", fontsize=9)
da, db = 0.001, paired()
ds = np.geomspace(0.0001, 0.35, 121)
# The third mode can distinguish two radii that share the same second-mode ratio.
qs = np.array([ratios(modes(d, N=255)) for d in ds])
for j, col in enumerate((navy, rust)):
    ax[1].semilogx(ds, qs[:, j], color=col, label="$q_" + str(j + 2) + "$")
    y = [ratios(modes(d))[j] for d in (da, db)]
    ax[1].plot([da, db], y, "o--", color=col, lw=1)
for d, t in [(da, "A"), (db, "B")]:
    ax[1].axvline(d, c=grey, ls=":", lw=1)
    ax[1].text(d, 0.967, t, ha="center", weight="bold")
ax[1].set(
    xlabel=r"Inner offset $d$ at $w=4$", ylabel="Normalized frequency", ylim=(0.90, 0.974)
)
ax[1].set_title("b   Two positions, one ratio", loc="left")
ax[1].legend(loc="lower right", fontsize=9)
for a in ax:
    a.grid(axis="y", alpha=0.18)
show_figure(fig, "spectrum")

# %% [markdown]
# The blue and orange curves on the left peak at different positions. The result depends on which length we hold fixed when moving the cavity.
# On the right the blue points at A and B have the same height, while the orange points differ. Experiment B measures that difference.

# %% [markdown]
# ### The first four standing waves between the walls
#
# Let's look closely at the example with the inner wall at $2.2M$.
# The blue curve shows the potential for a mode that is uniform over each sphere. The orange curve shows the dipole potential.
# The right panel shows the amplitudes of the radial modes on separate rows.
# The first mode has no interior zero. The second has one, the third has two and the fourth has three.
# These zeros are called nodes. The horizontal axis shows the fraction of the optical path from the inner wall to the outer wall.

# %%
# Step 11 · Construct the monopole and dipole effective potentials on the same optical grid.
N_wave = 255
X_wave, V0 = grid(0.2, 4.0, 1.0, N_wave, 0)
_, V1 = grid(0.2, 4.0, 1.0, N_wave, 1)
a_wave = ((N_wave + 1) / X_wave) ** 2
# Use the monopole operator for the four plotted standing waves. Its eigenvectors are columns.
vals, waves = eigh_tridiagonal(
    2 * a_wave + V0, np.full(N_wave - 1, -a_wave), select="i", select_range=(0, 3)
)
z_wave = np.linspace(0, 1, N_wave + 2)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.35), layout="constrained")
ax[0].plot(z_wave[1:-1], V0, color=navy, label=r"$\ell=0$")
ax[0].plot(z_wave[1:-1], V1, color=rust, label=r"$\ell=1$")
ax[0].set(xlim=(0, 1), ylim=(0, 0.12), xlabel=r"$\xi/X$", ylabel=r"$U_\ell$")
ax[0].set_title("a   Effective potential", loc="left")
ax[0].legend(loc="upper left", ncol=2)
ax[0].grid(axis="y", alpha=0.15)
for j, color in enumerate([navy, sea, rust, "#724d89"]):
    mode = waves[:, j] * np.sign(waves[0, j])
    assert np.count_nonzero(np.diff(np.signbit(mode))) == j
    ax[1].axhline(4 - j, color=grey, lw=0.6, ls=":")
    ax[1].plot(z_wave, 4 - j + 0.36 * np.pad(mode / max(abs(mode)), 1), color=color)
ax[1].set_yticks([4, 3, 2, 1], labels=["n = 1", "n = 2", "n = 3", "n = 4"])
ax[1].set(xlim=(0, 1), ylim=(0.5, 4.5), xlabel=r"$\xi/X$")
ax[1].set_title("b   Radial standing waves", loc="left")
show_figure(fig, "modes")
print("First four frequencies on this grid", np.sqrt(vals).round(7))

# %% [markdown]
# ## 5 · Encoding the grid Hamiltonian on qubits

# %% [markdown]
# ### From grid points to Pauli operators
#
# The field vanishes at both walls. We give each of the $N=2^q$ interior points a $q$-bit address.
# The optical grid spacing is $h=X/(N+1)$. Write $t=1/h^2$. Approximating the second derivative with three adjacent points gives
#
# $$ (Hu)_j = -t u_{j-1} + (2t+U_j)u_j - t u_{j+1}. $$
#
# Each eigenvalue is $k^2=(M\omega)^2$. We take its positive square root to find the dimensionless frequency.
# Start with two qubits, which label four interior points in the order $|00\rangle,|01\rangle,|10\rangle,|11\rangle$.
# The rightmost bit is the least significant bit. The first and last points have no neighbors beyond the walls.

# %%
# Step 12 · Assign one interior grid site to each computational basis label.
from itertools import product
from pathlib import Path
import csv


def fd_parts(q, d=0.2, L=4.0, p=1.0, ell=0):
    X, U = grid(d, L, p, 2**q, ell)
    return ((2**q + 1) / X) ** 2, U


def small_fd_matrix(t, U):
    # A nearest-neighbour second derivative produces equal upper and lower bands, with
    # boundary values fixed to zero.
    off = np.full(len(U) - 1, -t)
    return np.diag(2 * t + U) + np.diag(off, 1) + np.diag(off, -1)


t2, U2 = fd_parts(2)
H2 = small_fd_matrix(t2, U2)
print("Hamiltonian for four grid points")
print(H2.round(6))

# %% [markdown]
# Each Pauli string $P$ is a tensor product of matrices drawn from $I,X,Y,Z$. For example, on two qubits
# $IX=I\otimes X$ flips the rightmost bit. The identity $\mathrm{Tr}(P Q)=2^q\delta_{PQ}$ gives
#
# $$ H=\sum_P c_P P, \qquad c_P=\frac{\mathrm{Tr}(P H)}{2^q}. $$
#
# Here we divide by four. For $IX$, four entries of $-t$ contribute to the trace.
# For $XX$ and $YY$, only the link $01\leftrightarrow10$ contributes.
# The terms that connect neighboring points therefore add up to $-t(IX+(XX+YY)/2)$.
# The contributions from $XX$ and $YY$ cancel on the unwanted link $00\leftrightarrow11$.

# %%
# Step 13 · Expand the smallest Hamiltonian in all two-qubit Pauli words.
sigma_grid = {
    "I": np.eye(2),
    "X": np.array([[0, 1], [1, 0]]),
    "Y": np.array([[0, -1j], [1j, 0]]),
    "Z": np.diag([1, -1]),
}


def pauli_matrix(word):
    P = np.array([[1.0]])
    for letter in word:
        P = np.kron(P, sigma_grid[letter])
    return P


def trace_terms(H, q):
    out = {}
    for letters in product("IXYZ", repeat=q):
        word = "".join(letters)
        # Normalize each trace by 2^q and keep only the real component for a Hermitian
        # operator.
        out[word] = np.trace(pauli_matrix(word) @ H).real / 2**q
    return out


terms2 = trace_terms(H2, 2)
for word, value in terms2.items():
    if abs(value) > 1e-14:
        print(f"{word}  {value:+.9f}")
# Check the three hopping coefficients explicitly before moving to a larger register.
assert np.allclose([terms2[w] for w in ("IX", "XX", "YY")], [-t2, -t2 / 2, -t2 / 2])

# %% [markdown]
# ### Which terms do we need on a larger grid?
#
# We can narrow down the $4^q$ possible strings by looking at which bits change.
# Moving from address $j$ to $j+1$ flips a consecutive group of bits at the right end.
# For instance, the move $011\to100$ flips all three bits, giving the mask $111$.
# The only possible masks $a$ are $0,1,3,7,\ldots,2^q-1$. The zero mask picks out the diagonal.
#
# A second mask $b$ determines the signs. At each bit position the pairs $(a,b)=(0,0),(0,1),(1,0),(1,1)$
# represent $I,Z,X,Y$, respectively. Let $n_Y$ count the $Y$ matrices in the string.
# Substituting $P|j\rangle=i^{n_Y}(-1)^{b\cdot j}|j\oplus a\rangle$ into the trace formula gives
#
# $$ c_{a,b}=\frac{(-i)^{n_Y}}{N}\sum_j(-1)^{b\cdot j} H_{j\oplus a,j} . $$
#
# Here $\oplus$ means bitwise XOR, and $b\cdot j$ counts positions where both bits are 1.
# The Walsh–Hadamard transform evaluates these sums together. We add the large constant term $2tI$ at the end.

# %%
# Step 14 · Generate only the bit patterns that can occur in a tridiagonal operator.
def walsh_sum(v):
    z = np.array(v, dtype=float, copy=True)
    s = 1
    while s < len(z):
        # Each Walsh butterfly produces the coefficient sums for the two possible sign
        # choices.
        pairs = z.reshape(-1, 2 * s)
        left, right = pairs[:, :s].copy(), pairs[:, s:].copy()
        pairs[:, :s], pairs[:, s:] = left + right, left - right
        s *= 2
    return z


def grid_paulis(q, d=0.2, L=4.0, p=1.0, ell=0):
    t, U = fd_parts(q, d, L, p, ell)
    N = 2**q
    j = np.arange(N)
    out = {}
    for m in range(q + 1):
        # Adjacent integers differ by a run of low-order bit flips. The mask a = 0
        # represents the diagonal.
        a = 2**m - 1
        v = U if a == 0 else -t * (abs((j ^ a) - j) == 1)
        coeff = walsh_sum(v) / N
        if a == 0:
            coeff[0] += 2 * t
        for b in np.flatnonzero(coeff):
            # The intersection of the X and Z masks counts the Y letters and fixes
            # their total phase.
            ny = (a & int(b)).bit_count()
            assert (
                ny % 2 == 0
            )  # A real symmetric H has no terms with an odd number of Y factors.
            word = "".join(
                "IZXY"[2 * ((a >> k) & 1) + ((b >> k) & 1)] for k in reversed(range(q))
            )
            out[word] = (-1) ** (ny // 2) * coeff[b]
    return out


# Check the four-qubit matrix using both the trace formula and the fast transform.
H4 = small_fd_matrix(*fd_parts(4))
terms4 = grid_paulis(4)
# Validate the sparse construction against all 256 direct trace projections on four qubits.
ref4 = trace_terms(H4, 4)
assert max(abs(c - terms4.get(w, 0.0)) for w, c in ref4.items()) < 2e-13
assert np.max(abs(sum(c * pauli_matrix(w) for w, c in terms4.items()) - H4)) < 2e-13
print("Pauli strings checked on four qubits", len(ref4))

# %% [markdown]
# ### Qubit count and grid error
#
# For a Schwarzschild cavity with $R_{\rm in}/M=2.2$, $L/M=4$ and $\ell=0$, we compare the first four frequencies with the independent phase solution.
# There are at most $N$ diagonal terms and $N-1$ terms connecting neighbors.
# If a move between neighbors flips $m$ bits, the last $m$ positions allow $2^{m-1}$ different $X,Y$ strings containing an even number of $Y$ matrices.
#
# To show how many coefficients are very small, the table also counts terms with $|c_P|>10^{-12}$.
# This threshold affects only the count. We calculate the eigenvalues from the full tridiagonal matrix.

# %%
# Step 15 · Track coefficient counts and frequency errors from four through twelve grid qubits.
def grid_benchmark():
    k_ref = phase(0.2, 4.0, 1.0, nmax=4)
    rows = []
    print("q    N       bound   above 1e-12   max. relative frequency error")
    for q in range(4, 13):
        N = 2**q
        terms = grid_paulis(q)
        n_off = sum("X" in w or "Y" in w for w in terms)
        assert n_off == N - 1 and len(terms) <= 2 * N - 1
        # Separate numerical nonzeros from terms that survive the displayed absolute
        # threshold.
        visible = sum(abs(c) > 1e-12 for c in terms.values())
        k = fd(0.2, 4.0, 1.0, N, nmax=4)
        # Compare against the same continuum reference at every grid resolution.
        err = max(abs(k / k_ref - 1))
        print(f"{q:2d} {N:5d} {2*N-1:9d} {visible:11d} {err:18.4e}")
        rows.append([q, N, 2 * N - 1, len(terms), visible, *k, *k_ref, err])
    fields = [
        "qubits",
        "N",
        "term_bound",
        "floating_nonzero",
        "above_1e-12",
        "k1",
        "k2",
        "k3",
        "k4",
        "ref1",
        "ref2",
        "ref3",
        "ref4",
        "max_rel_error",
    ]
    save_table("grid_pauli", [dict(zip(fields, row, strict=True)) for row in rows])


grid_benchmark()

# %% [markdown]
# Finally, we apply the tridiagonal operator and its Pauli expansion to the same complex vector on a 12-qubit grid.
# We can do this without storing the full matrix. This is a classical check. The qubit count gives the number of bits in a grid address.
# The number of Pauli terms alone cannot tell us how many circuits or measurements we need.

# %%
# Step 16 · Check the full operator action on a seeded complex vector at 4,096 sites.
def vector_check(q=12):
    j = np.arange(2**q)
    rng = np.random.default_rng(2026)
    v = rng.normal(size=j.size) + 1j * rng.normal(size=j.size)
    v /= np.linalg.norm(v)
    t, U = fd_parts(q)
    exact = (2 * t + U) * v
    # Apply the finite-difference stencil directly without forming a dense matrix.
    exact[1:] -= t * v[:-1]
    exact[:-1] -= t * v[1:]
    trial = np.zeros_like(v)
    signs = np.array([(-1) ** i.bit_count() for i in range(len(j))])
    for word, c in grid_paulis(q).items():
        a = int("".join("1" if l in "XY" else "0" for l in word), 2)
        b = int("".join("1" if l in "ZY" else "0" for l in word), 2)
        # The X mask permutes sites, the Z mask contributes parity, and Y carries an
        # additional phase.
        trial[j ^ a] += c * (1j ** word.count("Y")) * signs[j & b] * v
    return np.linalg.norm(trial - exact) / np.linalg.norm(exact)


mv_error = vector_check()
assert mv_error < 1e-11
print(f"Relative error in the 12-qubit matrix-vector product = {mv_error:.3e}")

# %% [markdown]
# ## 6 · Experiments B and C — Inferring position and geometry from frequency ratios

# %% [markdown]
# ### The same $q_2$ at two different wall positions
#
# Suppose we do not know how the observer's clock is calibrated.
# Multiplying all frequencies by the same factor leaves $q_n=\omega_{n,0}/(n\omega_{1,0})$ unchanged.
# The ratios $q_2$ and $q_3$ compare radial modes. Let's hold $q_2$ fixed and look for another position that gives the same value.
# Here $d=R_{\rm in}/M-2$, and the code uses $L$ for the dimensionless proper width.

# %%
# Step 17 · Select two distinct radii in the same exterior that share q₂.
import csv
from pathlib import Path
from scipy.optimize import root, least_squares

inv_dA = 0.001
inv_dB = paired(inv_dA, 4.0)
inv_AB = []
for inv_tag, inv_d in zip("AB", [inv_dA, inv_dB]):
    # Measure both ratios with the phase solver so the agreement can be checked outside the
    # grid search.
    inv_k = phase(inv_d, 4.0, 1.0)
    inv_q2, inv_q3 = ratios(inv_k)
    inv_AB.append(dict(case=inv_tag, Rin_M=2 + inv_d, w1=inv_k[0], q2=inv_q2, q3=inv_q3))
    print(
        f"{inv_tag}   R/M={2+inv_d:.8f}   Mω₁={inv_k[0]:.7f}   q₂={inv_q2:.8f}   q₃={inv_q3:.8f}"
    )
assert abs(inv_AB[0]["q2"] - inv_AB[1]["q2"]) < 1e-8
save_table("positions", inv_AB)

# %% [markdown]
# The third mode distinguishes these two positions. If we knew the absolute frequency scale, the first mode alone would suffice.
#
# ### Matching ratios across two geometries
#
# For Schwarzschild (S), $p=1$. For the Damour–Solodukhin (DS) exterior, $p=1/(1+\lambda^2)$.
# Both models share $B=1-2/x$, while $A=1-2p/x$ varies between them.
# We keep the same proper width in both models and choose each inner radius independently.
# This gives us two unknown radii and two conditions. The models must agree on both $q_2$ and $q_3$.
#
# We first match the two curves at equal $q_2$ and locate intervals where the difference in $q_3$ changes sign.
# This local search can miss some roots. We refine the candidate matches using a sine basis and check the default cases with the independent phase solution.

# %%
# Step 18 · Find candidate crossings in the (q₂,q₃) plane for the two competing metrics.
def inv_features(d, L, p, K=24, N=384):
    k = ritz(d, L, p, K=K, N=N, nmax=4)
    dipole = ritz(d, L, p, K=K, N=N, nmax=1, ell=1)[0]
    return np.r_[ratios(k), dipole / k[0]]  # q2, q3, q4, χ


def inv_crossings():
    ds = np.geomspace(0.04, 0.8, 180)
    s, t = [np.array([inv_features(d, 4.0, p)[:2] for d in ds]) for p in (1.0, 1 / 1.01)]
    assert np.all(np.diff(s[:, 0]) > 0)
    # Interpolate the Schwarzschild curve at the competing q₂ values. A sign change in q₃
    # brackets a crossing.
    gap = t[:, 1] - np.interp(t[:, 0], s[:, 0], s[:, 1], left=np.nan, right=np.nan)
    return [
        (np.interp(t[i, 0], s[:, 0], ds), ds[i])
        for i in np.flatnonzero(gap[1:] * gap[:-1] < 0)
    ]


def inv_match(start, L, lam):
    p = 1 / (1 + lam**2)

    def residual(z):
        return (inv_features(z[0], L, 1.0, 36, 768) - inv_features(z[1], L, p, 36, 768))[:2]

    # Refine both radii jointly and reject apparent matches with large residuals.
    z = root(residual, start, tol=1e-10).x
    assert np.all((z > 0.04) & (z < 0.8)) and max(abs(residual(z))) < 1e-10
    return z


inv_start = inv_crossings()
assert len(inv_start) >= 2
inv_pairs = np.array([inv_match(s, 4.0, 0.1) for s in inv_start[:2]])
print("Inner radii (S, DS) / M")
print(2 + inv_pairs)

# %% [markdown]
# ### The fourth radial mode or the first angular mode?
#
# In the ratio $\chi=\omega_{1,1}/\omega_{1,0}$, the numerator is the frequency of the lowest dipole mode.
# This mode varies across the sphere, and its equation includes an extra term $2A/x^2$.
# A separate experiment comparing clocks at the two walls could also measure
# $Z=d\tau_{\rm in}/d\tau_{\rm out}=\sqrt{A_{\rm in}/A_{\rm out}}$.

# %%
# Step 19 · Check every matched pair independently and compute candidate observables for breaking
# the degeneracy.
def inv_Z(d, L, p):
    b = outside(d, L)
    return np.sqrt((1 - 2 * p / (2 + d)) / (1 - 2 * p / (2 + b)))


inv_checks = []
for inv_i, inv_pair in enumerate(inv_pairs, 1):
    for inv_name, inv_d, inv_p in zip(("S", "DS"), inv_pair, (1.0, 1 / 1.01)):
        inv_k = phase(inv_d, 4.0, inv_p, nmax=4)
        # The dipole ratio shares the monopole fundamental in its denominator with the
        # radial ratios.
        inv_chi = phase(inv_d, 4.0, inv_p, nmax=1, ell=1)[0] / inv_k[0]
        inv_f = np.r_[ratios(inv_k), inv_chi]
        # Bound the disagreement between independent phase and sine-basis solutions
        # before comparing the metrics.
        inv_err = max(abs(inv_f - inv_features(inv_d, 4.0, inv_p, 36, 768)))
        assert inv_err < 1e-9
        inv_checks.append(
            dict(
                pair=inv_i,
                model=inv_name,
                Rin_M=2 + inv_d,
                w1=inv_k[0],
                q2=inv_f[0],
                q3=inv_f[1],
                q4=inv_f[2],
                chi=inv_chi,
                Z=inv_Z(inv_d, 4.0, inv_p),
                max_error=inv_err,
            )
        )
        print(
            inv_i,
            inv_name,
            "q₂, q₃, q₄, χ, Z =",
            " ".join(f"{x:.9f}" for x in [*inv_f, inv_checks[-1]["Z"]]),
        )
save_table("matched_modes", inv_checks)

# %% [markdown]
# Let's repeat the search at nearby values of the width and $\lambda$. We adjust both inner radii again for each row.
# Each fit still assumes a known width. We will test the effect of an unknown width separately.

# %%
# Step 20 · Test whether the matching survives small changes in proper width and the deformation
# parameter.
def inv_sweep():
    rows = []
    for L in (3.8, 4.0, 4.2):
        for lam in (0.08, 0.10, 0.12):
            p = 1 / (1 + lam**2)
            for i, guess in enumerate(inv_pairs, 1):
                a, b = inv_match(guess, L, lam)
                diff = abs(inv_features(a, L, 1.0, 36, 768) - inv_features(b, L, p, 36, 768))
                # Richardson-extrapolated finite differences, independent of the sine basis
                # Repeat the ratio comparison with finite differences to guard
                # against a shared basis artifact.
                check = abs(ratios(modes(a, L, 1.0)) - ratios(modes(b, L, p)))
                assert max(check) < 2e-9 and diff[3] > diff[2]
                rows.append(
                    dict(
                        L_M=L,
                        lam=lam,
                        pair=i,
                        Rin_S=2 + a,
                        Rin_DS=2 + b,
                        fd_error=max(check),
                        gap_q4=diff[2],
                        gap_chi=diff[3],
                        gap_Z=abs(inv_Z(a, L, 1.0) - inv_Z(b, L, p)),
                    )
                )
            assert abs(rows[-1]["Rin_S"] - rows[-2]["Rin_S"]) > 0.02
    return rows


inv_robust = inv_sweep()
save_table("matched_sweep", inv_robust)
print(len(inv_robust), "matched pairs")
for inv_key in ("gap_q4", "gap_chi", "gap_Z", "fd_error"):
    inv_vals = [r[inv_key] for r in inv_robust]
    print(f"{inv_key:10s} {min(inv_vals):.4g} … {max(inv_vals):.4g}")

# %% [markdown]
# ### Measurement error and uncertainty in wall separation
#
# We measure four frequencies. The first three are radial. For the last measurement we choose either the fourth radial mode or the lowest dipole mode.
# We add independent Gaussian errors with mean zero and standard deviation $\sigma$ to the logarithm of each frequency.
# For small errors, $\sigma$ approximates the typical relative frequency error.
# This experiment simulates errors in measured frequencies. We test circuit readout noise separately.
#
# All three ratios share the same fundamental frequency $\omega_1$ in the denominator, so their logarithmic errors are correlated.
# Their covariance is $C=\sigma^2(I+\mathbf{1}\mathbf{1}^{T})$. For each vector of three log ratios, we subtract one sixth of the sum of its components from each component.
# This makes the covariance $\sigma^2 I$. We apply the same transformation to the predictions and the observations.
#
# For each true position, we fit the other model twice. First we vary only the position, then we vary both position and width.
# We measure the distance $\rho$ between the transformed log ratios. The quantity $\rho/\sigma$ tells us how large the separation is relative to the noise.
# It cannot establish statistical significance or a discovery on its own.

# %%
# Step 21 · Whiten the correlated log-frequency ratios and profile over nuisance parameters.
def inv_white(v):
    # The common fundamental induces positive covariance. This rank-one correction applies
    # its inverse square root.
    return v - v.sum(axis=-1, keepdims=True) / 6


def inv_y(d, L, p, last):
    return inv_white(np.log(inv_features(d, L, p)[[0, 1, last]]))


def inv_refit():
    rows = []
    ps = [1.0, 1 / 1.01]
    for i, pair in enumerate(inv_pairs, 1):
        for t in (0, 1):
            for last in (2, 3):
                truth = inv_y(pair[t], 4.0, ps[t], last)
                for free in (False, True):

                    def residual(z):
                        # Refit the position in both cases. Allow the
                        # width to vary only in the second fit.
                        L = z[1] if free else 4.0
                        return 1e5 * (inv_y(z[0], L, ps[1 - t], last) - truth)

                    start = [pair[1 - t], 4.0][: 1 + free]
                    bounds = ([0.04, 3.8][: 1 + free], [0.8, 4.2][: 1 + free])
                    # Scale the small residual by 10⁵ during fitting and undo
                    # that factor when reporting the norm.
                    fit = least_squares(residual, start, bounds=bounds)
                    assert fit.success
                    rows.append(
                        dict(
                            pair=i,
                            truth=["S", "DS"][t],
                            readout=["q4", "chi"][last - 2],
                            free_width=free,
                            fitted_Rin_M=2 + fit.x[0],
                            fitted_L_M=fit.x[1] if free else 4.0,
                            rho=np.linalg.norm(fit.fun) / 1e5,
                        )
                    )
    return rows


inv_fit = inv_refit()
save_table("profile_fit", inv_fit)
for inv_row in inv_fit:
    if inv_row["truth"] == "S":
        print(
            inv_row["pair"],
            inv_row["readout"],
            "L/M =",
            round(inv_row["fitted_L_M"], 6),
            "ρ =",
            format(inv_row["rho"], ".5g"),
        )

# %% [markdown]
# ### Choosing a model from noisy ratios
#
# In this frequency test we know that $L/M=4$. We fit each simulated measurement separately to both model curves and choose the model with the smaller distance.
# We generate 2,000 trials for each true model and restrict the position to $0.04\le d\le0.8$.
# We approximate each curve with 512 straight segments and look for the closest point on every candidate segment.
# We repeat the calculation with 1,024 segments to check the result. Both choices of the fourth mode use the same random error samples.

# %%
# Step 22 · Classify noisy synthetic data against both model curves with their wall positions
# refitted.
from scipy.spatial import cKDTree


def inv_dist(y, curve):
    # The distance to the nearest vertex bounds the distance to the curve from above.
    # Use the triangle inequality to exclude segments that are too far away.
    a = curve[:-1]
    u = np.diff(curve, axis=0)
    r = cKDTree(curve).query(y)[0] + np.linalg.norm(u, axis=1).max() / 2
    candidates = cKDTree(a + u / 2).query_ball_point(y, r)
    i = np.repeat(np.arange(len(y)), [len(js) for js in candidates])
    j = np.concatenate(candidates).astype(int)
    v, w = y[i] - a[j], u[j]
    # Project each datum onto the candidate line segments, clipping the parameter to each
    # finite segment.
    t = np.clip((v * w).sum(axis=1) / (w * w).sum(axis=1), 0, 1)
    result = np.full(len(y), np.inf)
    np.minimum.at(result, i, ((v - t[:, None] * w) ** 2).sum(axis=1))
    return result


def inv_trials(n=2000):
    rng = np.random.default_rng(20261216)
    ps = [1.0, 1 / 1.01]
    ds = np.geomspace(0.04, 0.8, 1025)
    curves = np.log([[inv_features(d, 4.0, p) for d in ds] for p in ps])
    rows = []
    for i, pair in enumerate(inv_pairs, 1):
        # The first n rows describe S and the last n describe DS.
        labels = np.repeat([0, 1], n)
        e = rng.standard_normal((2 * n, 4))
        # Reuse Gaussian residuals across both candidate fourth observables for a matched
        # comparison.
        noise = inv_white(e[:, 1:] - e[:, :1])
        for last in (2, 3):
            paths = inv_white(curves[:, :, [0, 1, last]])
            targets = np.array([inv_y(d, 4.0, p, last) for d, p in zip(pair, ps)])
            for sigma in (1e-4, 3e-4, 1e-3):
                y = targets[labels] + sigma * noise
                rates = []
                # Repeat at two curve resolutions to isolate errors from the
                # piecewise-linear approximation.
                for stride in (2, 1):
                    err = [inv_dist(y, c[::stride]) for c in paths]
                    rates.append((np.argmin(err, axis=0) == labels).reshape(2, n).mean(axis=1))
                rows.append(
                    dict(
                        pair=i,
                        readout=["q4", "chi"][last - 2],
                        sigma=sigma,
                        n_per_class=n,
                        S=rates[1][0],
                        DS=rates[1][1],
                        balanced=rates[1].mean(),
                        coarse=rates[0].mean(),
                    )
                )
    return rows


inv_mc = inv_trials()
save_table("frequency_noise", inv_mc)
for inv_row in inv_mc:
    print(
        inv_row["pair"],
        inv_row["readout"],
        inv_row["sigma"],
        f"balanced accuracy {100*inv_row['balanced']:.3f}%",
    )

# %% [markdown]
# At fixed width the dipole distinguishes the two models more reliably in both pairs.
# When we allow the width to vary, the other geometry can fit the data much more closely.
# We deliberately selected pairs that match two ratios. These results apply to the two models and the error assumptions tested here.

# %% [markdown]
# ## 7 · Encoding four sine modes on two qubits
#
# We now use the two bits to label sine functions. $|00\rangle$ represents the first sine, $|01\rangle$ the second, $|10\rangle$ the third and $|11\rangle$ the fourth. Each sine vanishes at both walls, so every trial wave we build from them satisfies the boundary conditions.
#
# $$H^{(K)}_{ij}=\delta_{ij}(i\pi/X)^2+\sum_a S_{ia}U_a S_{ja},\qquad
# S_{ia}=\sqrt{\frac{2}{N+1}}\sin\frac{i\pi a}{N+1}.$$
#
# $N$ counts the points where we sample the potential, and $K$ counts the sine functions we keep. We will also try larger bases to measure the error from stopping at $K=4$. Changing from grid points to sine functions changes the Pauli coefficients. The trace formula still applies.

# %%
# Step 23 · Encode four sine coefficients on two qubits and check the Pauli reconstruction.
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, Statevector, SparsePauliOp
from scipy.optimize import minimize


def compact(d, p=1.0, ell=0, K=4):
    S, T, V = basis(d, 4.0, p, K, 768, ell)
    # The size of the variational matrix depends on K, while the 768 quadrature samples
    # control potential integration.
    return np.diag(T) + (S * V) @ S.T


def encode(H):
    op = SparsePauliOp.from_operator(Operator(H), atol=1e-14, rtol=0)
    assert np.max(abs(op.to_matrix() - H)) < 1e-12
    return op


Hc = compact(0.2)
print("H in the sine basis\n", Hc.round(7))
print(encode(Hc))
for word, value in encode(Hc).to_list():
    assert abs(value - trace_terms(Hc, 2)[word]) < 1e-12

# %% [markdown]
# ### What does one angle do?
#
# A real rotation mixes two amplitudes. The components $i,j$ become
# $(a_i\cos\theta-a_j\sin\theta,\ a_i\sin\theta+a_j\cos\theta)$. This preserves the norm.
#
# Four basis states give us six distinct pairs. We assign one angle to each pair and apply the rotations in sequence. The controlled $R_y$ gate uses half of its input angle in the rotation matrix, so we pass $2\theta$ to the gate. If the two labels differ in both bits, we first use a CNOT to make them differ in just one bit. We undo that CNOT after the rotation. In this example the rightmost bit is Qiskit’s qubit 0.

# %%
# Step 24 · Compose six plane rotations to prepare any column of a real orthogonal basis.
from itertools import combinations

planes = list(combinations(range(4), 2))


def rotation_circuit(theta, column=0):
    qc = QuantumCircuit(2)
    for bit in (0, 1):
        if (column >> bit) & 1:
            qc.x(bit)
    for (i, j), angle in zip(planes, theta):
        # Determine which bits differ between the two basis labels.
        mask = i ^ j
        t = 0 if mask & 1 else 1
        c = 1 - t
        flip = (i >> t) & 1
        control = ((i >> c) & 1) ^ (flip if mask == 3 else 0)
        # A temporary CNOT makes a two-bit difference addressable by a single controlled
        # rotation. Undo it afterwards.
        if mask == 3:
            qc.cx(t, c)
        if not control:
            qc.x(c)
        qc.cry(2 * angle * (-1) ** flip, c, t)
        if not control:
            qc.x(c)
        if mask == 3:
            qc.cx(t, c)
    return qc


def rotation(theta):
    # Simulate all four inputs to the same circuit in a single matrix.
    U = np.eye(4)
    for (i, j), a in zip(planes, theta):
        c, s = np.cos(a), np.sin(a)
        U[[i, j]] = np.array([[c, -s], [s, c]]) @ U[[i, j]]
    return U


angles_test = np.linspace(-0.2, 0.3, 6)
# Verify the entire circuit unitary against direct plane rotations, including signs and column
# order.
assert np.allclose(Operator(rotation_circuit(angles_test)).data, rotation(angles_test))
print(rotation_circuit(angles_test).draw(output="text", fold=94))

# %% [markdown]
# ### Three variational methods
#
# For input state $|j\rangle$, the circuit gives $E_j=\langle j|U^\dagger H^{(4)} U|j\rangle$. The lowest possible value is $k^2$ for the fundamental mode. All three methods start with every angle set to zero. The search uses no information from the exact eigenvectors.
#
# 1. **VQE** minimizes $E_0$ alone. Taking the square root gives the fundamental frequency.
# 2. **SSVQE** applies the same circuit to four orthogonal inputs. Minimizing $4E_0+3E_1+2E_2+E_3$ assigns lower energies to larger weights. The shared circuit preserves orthogonality.
# 3. **VQD** finds one mode at a time. It discourages overlap with earlier states by adding the penalty $\beta\sum_{m<j}|\langle\psi_m|\psi_j\rangle|^2$. We choose $\beta=2\sum_P|c_P|+1$, which exceeds the difference between the largest and smallest eigenvalues.
#
# BFGS is a classical optimizer. To evaluate its objective, we use the matrix reconstructed from the Pauli sum and the fast circuit simulation above. We then prepare each optimized state again in Qiskit and check the expectation value of the Pauli sum. In the next experiment we limit the number of measurements.

# %%
# Step 25 · Minimize the same compact Hamiltonian with VQE, weighted SSVQE and sequential VQD.
def solve_variational(H):
    op = encode(H)
    A = op.to_matrix().real
    # A penalty larger than a spectral-width bound discourages overlap with previous VQD
    # solutions.
    beta = 2 * np.abs(op.coeffs).sum() + 1

    def optimize(fun):
        fit = minimize(
            fun,
            np.zeros(6),
            method="BFGS",
            jac="3-point",
            options={"gtol": 1e-9, "maxiter": 350},
        )
        assert np.linalg.norm(fit.jac, np.inf) < 2e-6
        return fit

    def state(fit, j):
        # The optimizer evaluates real vectors. Validate the final state and energy with
        # the corresponding circuit.
        sv = Statevector.from_instruction(rotation_circuit(fit.x, j))
        assert np.max(abs(sv.data - rotation(fit.x)[:, j])) < 1e-12
        val = sv.expectation_value(op).real
        return sv.data.real, np.sqrt(val)

    def energy(x, j):
        v = rotation(x)[:, j]
        return v @ A @ v

    vqe = optimize(lambda x: energy(x, 0))

    def weighted(x):
        U = rotation(x)
        # Distinct decreasing weights encourage the lower eigenvalues to appear in the
        # earlier columns.
        return np.dot(np.diag(U.T @ A @ U), [4.0, 3.0, 2.0, 1.0])

    ss = optimize(weighted)
    states, ks = zip(*(state(ss, j) for j in range(4)))
    previous, vd, calls = [], [], []
    for j in range(4):

        def cost(x):
            v = rotation(x)[:, j]
            return v @ A @ v + beta * sum((v @ w) ** 2 for w in previous)

        fit = optimize(cost)
        vec, k = state(fit, j)
        previous.append(vec)
        vd.append(k)
        calls.append(fit.nfev)
    # Measure loss of orthogonality independently of the estimated energies.
    overlap = max(abs((np.array(previous) @ np.array(previous).T - np.eye(4)).ravel()))
    assert overlap < 2e-5
    return dict(
        op=op,
        theta=ss.x,
        vectors=np.column_stack(states),
        overlap=overlap,
        results={
            "VQE": ([state(vqe, 0)[1]], vqe.nfev),
            "SSVQE": (ks, ss.nfev),
            "VQD": (vd, sum(calls)),
        },
    )

# %% [markdown]
# We now solve 11 Hamiltonians. We have one reference case, two positions and two angular sectors for each of the four matched cavities. Each row records the optimization error, the basis truncation error and the total error separately.

# %%
# Step 26 · Run all three variational methods on eleven radial and angular problems.
cases = {"anchor": (0.2, 1.0, 0), "A": (inv_dA, 1.0, 0), "B": (inv_dB, 1.0, 0)}
for i, pair in enumerate(inv_pairs, 1):
    for name, d, p in zip(("S", "DS"), pair, (1.0, 1 / 1.01)):
        for ell in (0, 1):
            cases[f"P{i}_{name}_{ell}"] = (d, p, ell)

solutions, objective_rows, trunc_rows = {}, [], []
for name, (d, p, ell) in cases.items():
    H = compact(d, p, ell)
    sol = solutions[name] = solve_variational(H)
    ref = phase(d, 4.0, p, nmax=4, ell=ell)
    # Use exact diagonalization of the four-mode matrix to separate optimization error from
    # basis error.
    small = np.sqrt(np.linalg.eigvalsh(H))
    for method, (freq, nfev) in sol["results"].items():
        for j, k in enumerate(freq):
            objective_rows.append(
                dict(
                    case=name,
                    d=d,
                    p=p,
                    ell=ell,
                    method=method,
                    n=j + 1,
                    k=k,
                    k4_exact=small[j],
                    k_phase=ref[j],
                    opt_abs=abs(k - small[j]),
                    trunc_abs=abs(small[j] - ref[j]),
                    total_abs=abs(k - ref[j]),
                    total_nfev=nfev,
                )
            )
    # Increase the basis size while retaining the same target frequencies and phase
    # reference.
    for K in (4, 8, 16, 36):
        fk = np.sqrt(np.linalg.eigvalsh(compact(d, p, ell, K))[:4])
        trunc_rows.append(
            dict(
                case=name,
                K=K,
                k1=fk[0],
                k2=fk[1],
                k3=fk[2],
                k4=fk[3],
                max_relative=max(abs(fk / ref - 1)),
            )
        )
save_table("algorithms", objective_rows)
save_table("basis_size", trunc_rows)
compact_vectors = solutions["anchor"]["vectors"]
for method, (freq, calls) in solutions["anchor"]["results"].items():
    print(method, np.round(freq, 9), "objective evaluations", calls)
for method in ("VQE", "SSVQE", "VQD"):
    err = max(row["opt_abs"] for row in objective_rows if row["method"] == method)
    print(method, "maximum absolute optimization error", f"{err:.3e}")
    assert err < 2e-7
for K in (4, 8, 16, 36):
    print(
        "K =",
        K,
        "maximum relative frequency error",
        f"{max(row['max_relative'] for row in trunc_rows if row['K']==K):.3e}",
    )

# %% [markdown]
# Even if the optimizer finds the best solution in a small basis, that solution can still differ from the continuous one. To compare $q_4$ between the two models, we need to check the approximation error in each. Below we compare the **signed difference** at each basis size. A change of sign would reverse which model predicts the larger value.

# %%
# Step 27 · Quantify the bias in the difference between competing model predictions.
bias_rows = []
for i, (ds, dt) in enumerate(inv_pairs, 1):
    target = np.array([[a["q4"], a["chi"]] for a in inv_checks if a["pair"] == i])
    dq, dc = target[1] - target[0]
    for K in (4, 8, 16, 36):
        # Compare signed differences so that basis truncation cannot silently reverse
        # which model predicts the larger ratio.
        gap = (inv_features(dt, 4.0, 1 / 1.01, K, 768) - inv_features(ds, 4.0, 1.0, K, 768))[
            2:
        ]
        bias_rows.append(
            dict(pair=i, K=K, delta_q4=gap[0], delta_chi=gap[1], ref_q4=dq, ref_chi=dc)
        )
        print(f"{i}  K={K:2d}   Δq₄={gap[0]:+.4e}   Δχ={gap[1]:+.4e}")
save_table("gap_bias", bias_rows)

# %% [markdown]
# ### Loading four sine coefficients onto a 4–12 qubit position grid
#
# Two qubits can encode the four coefficients. How many gates do we need to prepare the same wave in the position basis? We return to our Schwarzschild example with $R_{\rm in}/M=2.2$, $L/M=4$ and $\ell=0$. We use the same ground-state coefficients $c_a$ on every grid.
#
# $$ v_j=\sqrt{\frac{2}{N+1}}\sum_{a=1}^4 c_a\sin\frac{a\pi(j+1)}{N+1},
# \qquad 0\le j<N=2^q. $$
#
# We compute the amplitudes on a classical computer and load them with the general-purpose `prepare_state` routine. We compile the circuit into U and CX gates and calculate its ideal state vector. The fidelity $|\langle v|\psi\rangle|^2$ measures how closely the prepared state matches the target wave. We also compare $\sqrt{\langle\psi|H|\psi\rangle}$ with the fundamental frequency on that grid.

# %%
# Step 28 · Lift four already optimized sine coefficients onto an extended position register.
from time import perf_counter
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import SparsePauliOp, Statevector


def embed_ground(q, weights):
    N = 2**q
    sines, _, _ = basis(0.2, 4.0, 1.0, K=4, N=N)
    # Normalize the sampled position vector before loading its amplitudes.
    v = sines.T @ weights
    v = v / np.linalg.norm(v)

    circuit = QuantumCircuit(q)
    circuit.prepare_state(v, circuit.qubits)
    start = perf_counter()
    # Fix the gate basis and transpiler seed. The elapsed times describe this CPU and
    # software environment.
    compiled = transpile(
        circuit, basis_gates=["u", "cx"], optimization_level=0, seed_transpiler=2026
    )
    middle = perf_counter()
    state = Statevector.from_instruction(compiled)
    stop = perf_counter()
    y = state.data / np.linalg.norm(state.data)
    fidelity = abs(np.vdot(v, y)) ** 2
    assert abs(1 - fidelity) < 1e-10
    fidelity = min(1.0, float(fidelity))  # Clip small overshoots above one due to rounding.

    # Apply the finite-difference matrix using its three diagonals.
    t, U = fd_parts(q)
    # Apply the original grid Hamiltonian to the prepared state to measure the cost of the
    # basis restriction.
    Hy = (2 * t + U) * y
    Hy[1:] -= t * y[:-1]
    Hy[:-1] -= t * y[1:]
    mean = np.vdot(y, Hy).real
    if q == 4:
        op = SparsePauliOp.from_list(list(grid_paulis(q).items()))
        assert abs(state.expectation_value(op) - mean) < 1e-10

    k_est = np.sqrt(mean)
    k_grid = fd(0.2, 4.0, 1.0, N, nmax=1)[0]
    assert k_est >= k_grid - 1e-9
    gates = compiled.count_ops()
    return dict(
        q=q,
        N=N,
        U=gates.get("u", 0),
        CX=gates.get("cx", 0),
        depth=compiled.depth(),
        fidelity=fidelity,
        k_est=k_est,
        k_grid=k_grid,
        delta_k=k_est - k_grid,
        compile_s=middle - start,
        simulate_s=stop - middle,
    )

# %% [markdown]
# The compilation and simulation times are elapsed times on the local computer. We assume unrestricted qubit connectivity and an ideal device. $\Delta k$ is the difference from the fundamental frequency on the same grid. We compute it from the full state vector, so it has no sampling error.

# %%
# Step 29 · Measure circuit cost for grids from 16 to 4,096 sites while keeping the four-mode
# state fixed.
embedding = [embed_ground(q, compact_vectors[:, 0]) for q in range(4, 13)]
# Keep gate counts and fidelity separate from environment-dependent timing columns.
save_table("embedding", embedding)
print("q      N     U    CX       Depth     Δk         Compile (s)  Simulate (s)")
for rec in embedding:
    print(
        f"{rec['q']:2d} {rec['N']:5d} {rec['U']:5d} {rec['CX']:5d} {rec['depth']:9d}"
        f" {rec['delta_k']:12.3e} {rec['compile_s']:11.3f} {rec['simulate_s']:12.3f}"
    )

# %% [markdown]
# More qubits allow us to represent more positions. The loading routine takes every amplitude as input, so the gate counts measure the cost of this particular preparation method. We reused the optimized coefficients at every grid size. This experiment does not establish a quantum speedup.

# %% [markdown]
# ## 8 · From two measured bits to a frequency ratio
#
# Each circuit run returns two bits. To measure $Z$, we read the bit directly. For $X$, we first apply a Hadamard gate. For $Y$, we apply $S^\dagger$ followed by a Hadamard. We assign $+1$ to bit 0 and $-1$ to bit 1. For example, the outcome $01$ gives $-1$ for $ZZ$ and $+1$ for $ZI$.
#
# We assign each Pauli term to the first compatible setting and count it once. Terms in the same setting use the same two measured bits. This preserves the statistical correlations between them.
#
# We need five settings per state and two states per ratio. If each setting gets $s$ shots, one ratio costs $10s$ shots. When two ratios share a ground state, we can reuse its measurements. We keep the optimized angles fixed and sample only the final readout.

# %%
# Step 30 · Group compatible Pauli terms under five measurement bases.
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, ReadoutError
from qiskit import transpile

settings = ["ZZ", "XX", "XZ", "ZX", "YY"]
bits = ["00", "01", "10", "11"]


def read_circuits(name, j):
    circuits = []
    for axes in settings:
        qc = rotation_circuit(solutions[name]["theta"], j)
        # Map the rightmost letter to qubit zero and rotate the measured basis into Z.
        for t, axis in enumerate(axes[::-1]):
            if axis == "Y":
                qc.sdg(t)
            if axis != "Z":
                qc.h(t)
        qc.measure_all()
        circuits.append(qc)
    return circuits


def score_table(name, correction=0.0):
    # Rows give measurement settings. Columns give the 00, 01, 10 and 11 outcomes.
    score = np.zeros((5, 4))
    for word, c in solutions[name]["op"].to_list():
        # Assign each term to its first compatible setting so it contributes exactly
        # once.
        g = next(
            i
            for i, axes in enumerate(settings)
            if all(w in ("I", a) for w, a in zip(word, axes))
        )
        support = [i for i, w in enumerate(word) if w != "I"]
        for b, s in enumerate(bits):
            # Evaluate the bit parity only where the word acts. Symmetric independent
            # flips attenuate it by one factor per supported qubit.
            parity = (-1) ** sum(int(s[i]) for i in support)
            score[g, b] += c.real * parity / (1 - 2 * correction) ** len(support)
    return score

# %% [markdown]
# For A and B we need the first and third radial frequencies. For each matched cavity we prepare the first and fourth radial modes and the first dipole mode. Before sampling any counts, we check that the Pauli expectation values give the correct $k^2$.

# %%
# Step 31 · Build a unique set of state preparations shared by all requested ratios.
requests = {"A": (("A", 0), ("A", 2), 3.0), "B": (("B", 0), ("B", 2), 3.0)}
for pair in (1, 2):
    for model in ("S", "DS"):
        tag = f"P{pair}_{model}"
        base = (tag + "_0", 0)
        requests[tag + "_q4"] = (base, (tag + "_0", 3), 4.0)
        requests[tag + "_chi"] = (base, (tag + "_1", 0), 1.0)

keys = list(dict.fromkeys(key for a, b, _ in requests.values() for key in [a, b]))
circuits = [qc for key in keys for qc in read_circuits(*key)]
# Reference probabilities come from the simulated circuits before their final projective
# measurements.
prob = np.array(
    [
        Statevector.from_instruction(
            qc.remove_final_measurements(inplace=False)
        ).probabilities()
        for qc in circuits
    ]
).reshape(len(keys), 5, 4)


def energies(data, correction=0.0):
    scores = np.array([score_table(name, correction) for name, _ in keys])
    E = (data * scores).sum(axis=(-1, -2))
    return {key: E[..., i] for i, key in enumerate(keys)}


def get_ratios(E):
    out = {}
    for label, (a, b, divisor) in requests.items():
        # A negative estimated squared frequency has no real positive square root.
        # Preserve it as a missing ratio for failure accounting.
        valid = (E[a] > 0) & (E[b] > 0)
        out[label] = np.sqrt(np.where(valid, E[b] / E[a], np.nan)) / divisor
    return out


exact_E = energies(prob)
for name, j in keys:
    assert abs(exact_E[name, j] - solutions[name]["results"]["SSVQE"][0][j] ** 2) < 1e-12
print(
    len(circuits),
    "measurement circuits. Contributions of the four possible outcomes for the ground state at A",
)
print(score_table("A").round(6))

# %% [markdown]
# ### Sampling directly with Qiskit Aer
#
# First we sample an ideal device. Then we give each bit an independent 1% chance of being read incorrectly. We also correct the same counts as if we knew the error probability exactly.
#
# For a bit-flip probability $e$, the expected product of $m$ measured signs is multiplied by $(1-2e)^m$. Dividing by this factor removes the average bias in the product, though it can increase the uncertainty of an individual estimate. This model leaves out gate errors, relaxation and drift over time.

# %%
# Step 32 · Sample all 80 fixed circuits in Aer with ideal and 1% symmetric readout flips.
def count_tensor(counts):
    return np.array(
        [[row.get(b, 0) / sum(row.values()) for b in bits] for row in counts]
    ).reshape(len(keys), 5, 4)


def aer_sample(error, shots=4096):
    noise = NoiseModel()
    if error:
        noise.add_all_qubit_readout_error(
            ReadoutError([[1 - error, error], [error, 1 - error]])
        )
    sim = AerSimulator(noise_model=noise, max_parallel_threads=1)
    # Fix both transpilation and sampling seeds. Only the readout model changes between runs.
    jobs = transpile(
        circuits, sim, optimization_level=0, seed_transpiler=2026, num_processes=1
    )
    return sim.run(jobs, shots=shots, seed_simulator=8626).result().get_counts()


aer_rows = []
for e in (0.0, 0.01):
    counts = aer_sample(e)
    for u, row in enumerate(counts):
        tag, j = keys[u // 5]
        aer_rows.append(
            dict(
                error=e,
                case=tag,
                mode=j + 1,
                axes=settings[u % 5],
                **{"b" + s: row.get(s, 0) for s in bits},
            )
        )
        assert sum(row.values()) == 4096
    # Re-score the same noisy counts with and without the known readout correction.
    for correction in ([0.0, e] if e else [0.0]):
        sample = get_ratios(energies(count_tensor(counts), correction))
        print(
            f"e={e}, correction={correction}    q₃(A)={sample['A']:.6f}    q₃(B)={sample['B']:.6f}"
        )
save_table("aer_counts", aer_rows)

# %% [markdown]
# ### Thousands of independent trials
#
# One set of counts can be misleading. We use the exact circuit probabilities to draw 2,000 new trials per class from a multinomial distribution. Before drawing the samples, we set the threshold halfway between the two predictions from the continuous equation. We assign each sample to the closer prediction and count invalid square roots as incorrect.
#
# This tests how well **ratios produced by two known Hamiltonians** withstand sampling noise. All data are synthetic. The positions stay fixed here. In the earlier frequency-error experiment we fitted the position again for each model.

# %%
# Step 33 · Estimate balanced classification accuracy over repeated independent multinomial
# trials.
comparisons = [("AB", "A", "B", inv_AB[0]["q3"], inv_AB[1]["q3"])]
for pair in (1, 2):
    for feature in ("q4", "chi"):
        a, b = [row[feature] for row in inv_checks if row["pair"] == pair]
        comparisons.append(
            (f"P{pair}_{feature}", f"P{pair}_S_{feature}", f"P{pair}_DS_{feature}", a, b)
        )


def shot_trials(n=2000):
    rng = np.random.default_rng(20261216)
    rows = []
    for e in [0.0, 0.01]:
        bit = np.array([[1 - e, e], [e, 1 - e]])
        # Apply the independent bit-flip channel to the four ideal two-bit probabilities
        # in each setting.
        pr = prob @ np.kron(bit, bit)
        pr = pr / pr.sum(axis=-1, keepdims=True)
        for shots in (256, 1024, 4096, 16384):
            # Sample full histograms at four budgets. This is equivalent to
            # independent ideal draws after the specified classical channel.
            draws = np.array([rng.multinomial(shots, s, size=n) for s in pr.reshape(-1, 4)])
            draws = draws.reshape(len(keys), 5, n, 4).transpose(2, 0, 1, 3) / shots
            for correction in ([0.0, e] if e else [0.0]):
                est = get_ratios(energies(draws, correction))
                for label, a, b, ra, rb in comparisons:
                    ta, tb = est[a], est[b]
                    # The midpoint rule assumes both candidate predictions
                    # are known. An invalid ratio fails either comparison.
                    mid = (ra + rb) / 2
                    ca = ((ta - mid) * (ra - rb) > 0).mean()
                    cb = ((tb - mid) * (rb - ra) > 0).mean()
                    rows.append(
                        dict(
                            test=label,
                            error=e,
                            correction=correction,
                            shots=shots,
                            per_class=n,
                            threshold=mid,
                            left=ca,
                            right=cb,
                            balanced=(ca + cb) / 2,
                            invalid=int((~np.isfinite(np.r_[ta, tb])).sum()),
                            mean_left=np.nanmean(ta),
                            mean_right=np.nanmean(tb),
                            sd_left=np.nanstd(ta),
                            sd_right=np.nanstd(tb),
                        )
                    )
    return rows


shot_rows = shot_trials()
save_table("shot_trials", shot_rows)
for row in shot_rows:
    if row["shots"] == 4096:
        print(
            f"{row['test']:8s} e={row['error']:.2f} correction={row['correction']:.2f}  "
            f"first {100*row['left']:5.1f}%  second {100*row['right']:5.1f}%  "
            f"balanced {100*row['balanced']:5.1f}%"
        )

# %% [markdown]
# ## 9 · Comparing two sources of error
#
# In the left panel, we add noise to the logarithm of each frequency and refit the position for each model. In the right panel, we repeat measurements of the SSVQE circuits at fixed positions. The dotted horizontal line shows the success rate of random guessing for two equally represented classes.
#
# The horizontal axes measure different quantities. The first gives the size of the frequency error and the second gives the number of shots per setting. There is no direct conversion between them.

# %%
# Step 34 · Keep the log-frequency perturbation experiment and finite-shot experiment on distinct
# horizontal axes.
fig, ax = plt.subplots(1, 2, figsize=(9.25, 3.55), layout="constrained", sharey=True)
for pair, col in [(1, navy), (2, rust)]:
    for label, read, ls in [("dipole", "chi", "o-"), ("radial", "q4", "s--")]:
        rr = [r for r in inv_mc if r["readout"] == read and r["pair"] == pair]
        ax[0].semilogx(
            [r["sigma"] * 1e4 for r in rr],
            [100 * r["balanced"] for r in rr],
            ls,
            color=col,
            label=f"Pair {pair}  {label}",
            ms=4,
        )
for label, read, e, corr, col, ls in [
    ("Dipole, ideal", "chi", 0, 0, navy, "o-"),
    ("Radial, ideal", "q4", 0, 0, grey, "s--"),
    ("Dipole, 1%", "chi", 0.01, 0, rust, "^:"),
    ("Dipole, corrected", "chi", 0.01, 0.01, sea, "D-."),
]:
    rr = [
        r
        for r in shot_rows
        if r["test"] == "P1_" + read and r["error"] == e and r["correction"] == corr
    ]
    ax[1].semilogx(
        [r["shots"] for r in rr],
        [100 * r["balanced"] for r in rr],
        ls,
        color=col,
        label=label,
        ms=4,
    )
ax[0].set_xticks([1, 3, 10], labels=["1", "3", "10"])
ax[1].set_xticks([256, 1024, 4096, 16384], labels=["256", "1,024", "4,096", "16,384"])
for a in ax:
    a.minorticks_off()
    a.set_ylim(44, 103)
    # Random guessing has 50% balanced accuracy for two classes, independent of the number of
    # trials.
    a.axhline(50, c=grey, lw=0.8, ls=":", zorder=0)
    a.grid(axis="y", alpha=0.15)
    a.legend(
        fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.51), ncol=2, columnspacing=1.1
    )
ax[0].set(xlabel=r"Log-frequency error $\sigma$  [$10^{-4}$]", ylabel="Balanced accuracy [%]")
ax[1].set_xlabel("Shots per setting")
ax[0].set_title("a   Radius fitted, width known", loc="left")
ax[1].set_title("b   Pair 1, fixed circuits", loc="left")
show_figure(fig, "accuracy")

# %% [markdown]
# **What the plots tell us**
#
# When we fit the position, the angular information in the dipole helps. At $\sigma=0.0003$, we select the correct model in about 91.5% of trials for the first pair and 73% for the second. The fourth radial mode gives about 50% for both. If we also let the width vary, the competing model can fit the same data much more closely.
#
# In the circuit experiment, even a 1% readout error per bit can hide the dipole signal. Knowing the error rate alone cannot guarantee a precise measurement.
#
# ## 10 · Check the measurement budget
#
# We compiled $16$ state preparations in five Pauli settings each. One pass over those circuits with $4{,}096$ shots per setting requires $16\times5\times4096=327{,}680$ samples. Count the two simulated readout conditions separately. The repeated multinomial trials have their own budget. No hardware job is submitted.

# %%
# Step 35 · Reconcile all simulator shot budgets from the retained counts.
assert len(keys) == 16 and len(circuits) == 5 * len(keys)
for error in (0.0, 0.01):
    subset = [row for row in aer_rows if row["error"] == error]
    # Sum the four bit-string counts per circuit, then compare with the nominal total for
    # this readout condition.
    budget = sum(row["b" + bits_i] for row in subset for bits_i in bits)
    assert budget == len(circuits) * 4096
    print(f"Readout flips {error:.0%} · {len(subset)} circuits · {budget:,} simulated shots")
print("Generated tables and row counts")
for name, rows in tables.items():
    print(name, len(rows))

# %% [markdown]
# ## 11 · What did we learn?
#
# - **A** · With the proper width fixed at $w=4$, the deviation peaks near $R_i/M\simeq2.00842$. Fixing the optical length moves the peak to about $2.14074$.
# - **B** · Two positions give the same $q_2$. In our example $q_3$ distinguishes them.
# - **C** · Two exterior geometries can give the same $q_2,q_3$. When we know the width, the dipole separates the models more effectively. A follow-up study should report an independent estimate of the uncertainty in the width.
#
# Both walls lie at $R>2M$. The normal modes of this closed cavity cannot establish whether an event horizon or a throat lies inside the inner wall. The calculation does not cover Hawking flux, damped black-hole modes or telescope data. A classical solver is inexpensive at these sizes.
#
# **Further reading**
#
# For the field boundary conditions, see Ertuğrul et al. (2025). For the exterior metric, see Damour and Solodukhin (2007). The three variational methods are described by Peruzzo et al. (2014) for VQE, Nakanishi et al. (2019) for SSVQE and Higgott et al. (2019) for VQD. The paper includes the full references and methodological details. The dictionary `tables` holds the numerical results.
