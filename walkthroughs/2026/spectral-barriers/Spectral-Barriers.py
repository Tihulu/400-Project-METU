# %% [markdown]
# # Spectral Resolution and State Overlap as Barriers to Quantum Advantage in Black Hole Quasinormal Mode Computations
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../../README.md) · [Notebook](Spectral-Barriers.ipynb) · [Python source](Spectral-Barriers.py) · [Environment](../../requirements.txt)
#
#
# **Çağıl Benibol** · Department of Physics, University of Cologne, Germany  
# Computational companion · 17 December 2026
#
# Does making a singular value easier to resolve make a black hole mode easier to find? We change the radial basis, follow the input state's weight on each singular direction, and replay a finite-shot search. The key distinction is between resolving a single spectral component and identifying a frequency from all of them.
#
#
# This worked example and its matching Python script are designed to run in a complete project checkout. The scientific inputs live in `2026/spectral-barriers/`. The original records are read-only inputs. Run the cells in order. Matrix assembly and an independent 100-probe search are shown explicitly. The replay checks the original runs without treating them as additional independent experiments.
#
# **Road map.** Sections 1–3 build the equations and change the radial basis. Sections 4–6 evaluate the polynomial filter, derive cost bounds and test circuits. Sections 7–8 reconstruct the decisions and then draw fresh counts from fixed seeds. Sections 9–13 score the searches and check a classical solver. No network connection or quantum account is needed after setup.
#
# ## 1 · What is being tested?
#
#
# A quasinormal mode obeys ingoing behavior at the future horizon and outgoing behavior at infinity. For time dependence $e^{-i\omega t}$ a damped mode has $\operatorname{Im}\omega<0$. Use $G=c=M=1$, $z=M\omega$, $q=Q/M=0.4$, dimensionless spin $a$, and $\ell=m=2$. In the separated model the two unknowns are the complex frequency and separation constant,
#
# $$
# [A(z)-\lambda I]u=0,\qquad R(z,\lambda)y=0,\qquad (z,\lambda)\in\mathbb C^2 .
# $$
#
# The spin description is fixed at $s=-1$. The independent branch label $b=+1$ denotes gravity-led modes and $b=-1$ electromagnetic-led modes. The classical angular routine selects the eigenvalue nearest $\lambda_{\rm sph}=b\sqrt{4+9/(4q^2)}$. The count-based optimizer starts from this limit and varies $\lambda$ itself. Neither a detector observation nor a Kerr ringdown frequency is used as a target.
#
# We first check the archive and read the numerical environment. SHA-256 comparisons refer to the unmodified data package and can change after local regeneration.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "2026/spectral-barriers").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "2026/spectral-barriers"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Keep the tiny matrix kernels single-threaded when running many trials.
from pathlib import Path
import sys, os, hashlib, io
for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np
import pandas as pd
import scipy
import matplotlib
from matplotlib.figure import Figure

# The path setup above locates the original study in a checkout.
src = Path.cwd() / 'crosscheck'

# Check hashes before importing code from this snapshot. No data are regenerated in place.
manifest = (src / 'SHA256SUMS').read_text().splitlines()
changed = []
for item in manifest:
    digest, filename = item.split('  ', 1)
    item_path = src / filename
    if not item_path.exists() or hashlib.sha256(item_path.read_bytes()).hexdigest() != digest:
        changed.append(filename)
print(f'Original files verified: {len(manifest) - len(changed)}/{len(manifest)}')
if changed:
    print('Check locally changed files before comparing results:', changed)

# Read long decimal strings without introducing a second rounding step.
sys.path.insert(0, str(src))
def read(name):
    return pd.read_csv(src / 'data' / name, float_precision='round_trip')

print('Python', sys.version.split()[0], '• NumPy', np.__version__, '• SciPy', scipy.__version__)
print('pandas', pd.__version__, '• Matplotlib', matplotlib.__version__)

# %% [markdown]
# ### 1.1 · Build the first derivative at interior nodes
#
# Write $x_j=\cos\theta_j$, $\theta_j=(j+1/2)\pi/n$. The barycentric weights $w_j=(-1)^j\sin\theta_j$ determine the first derivative of the interpolating polynomial.
#
# $$D_{ij}=\frac{w_j}{w_i(x_i-x_j)}\quad (i\ne j),\qquad D_{ii}=-\sum_{j\ne i} D_{ij}.$$
#
# At least four points are needed to differentiate a cubic exactly in exact arithmetic. The diagonal must annihilate constants. These tests also catch a reversed sign in the denominator.

# %%
from functools import lru_cache

@lru_cache(None)
def grid(size):
    # First-kind nodes avoid the two singular physical endpoints.
    j = np.arange(size)
    theta = np.pi * (j + 0.5) / size
    x = np.cos(theta)
    weights = (-1.)**j * np.sin(theta)

    # Fill off-diagonal entries by broadcasting. The identity only guards division by zero.
    spacing = x[:, None] - x[None, :]
    derivative = (weights[None, :] / weights[:, None]) / (spacing + np.eye(size))
    derivative -= np.diag(derivative.sum(axis=1))
    return x, derivative

# For later comparisons use one representative rotating, charged configuration.
a, q, b, n = 0.4, 0.4, 1, 32
z0, lam0 = 0.44 - 0.09j, b * 4.25 + 0j
nodes, derivative = grid(n)
np.testing.assert_allclose(derivative @ np.ones(n), 0, atol=1e-12)
np.testing.assert_allclose(derivative @ nodes**3, 3 * nodes**2, atol=1e-12)
print('Maximum cubic derivative error:', f'{abs(derivative @ nodes**3 - 3*nodes**2).max():.2e}')

# %% [markdown]
# ### 1.2 · Assemble the two angular components
#
# Let $u=\sqrt{1-x^2}$ with $x=\cos\theta$. After removing the regular polar factors, the separated first-order system has the form
#
# $$A(z)=\begin{pmatrix} t & B_2 \\ B_1 & -t \end{pmatrix},\qquad
# t=-\frac{3}{2q}-\frac{2sazqx}{1-q^2}.$$
#
# The off-diagonal matrices carry the angular derivative $-uD$ and the corrections from differentiating those polar factors. Four nodes for each component give an $8\times8$ system. The branch affects the initial state and trial $\lambda$, while the angular matrix itself is the same on both branches. An eigensolver is used here as a check at zero spin, outside the count-based optimizer.

# %%
from operators import angular_matrix, angular

def angular_pair(z, spin, points, charge=0.4, s=-1):
    # Fix m = 2 and compute the diagonal and common angular potential.
    x, D = grid(points)
    u = np.sqrt(1 - x*x)
    t = -1.5 / charge - s * 2 * spin * z * charge * x / (1 - charge**2)
    W = 1.5*x/u + s*(2/u - spin*z*(1 + charge**2)*u/(1 - charge**2))

    # Each component has a different polar exponent. The ratio couples the two remainders.
    blocks = []
    for order, orientation in ((2, 1), (1, -1)):
        p = (abs(s*2 + order) + 0.5) / 2
        v = (abs(s*2 - order) + 0.5) / 2
        ratio = ((1-x)/(1+x))**(s * orientation * 0.5)
        correction = u*(p/(1-x) - v/(1+x)) + orientation*W
        blocks.append(1j*ratio[:, None]*(-u[:, None]*D + np.diag(correction)))
    return np.block([[np.diag(t), blocks[0]], [blocks[1], -np.diag(t)]])

# Compare the explicit angular matrix against the production code and the spherical limit.
A8 = angular_pair(z0, a, 4)
np.testing.assert_allclose(A8, angular_matrix(z0, a, q, -1, b, 4), atol=1e-13)
spherical = np.linalg.eigvals(angular_pair(z0, 0., 4))
for sign in [1, -1]:
    expected = sign * np.sqrt(4 + 9/(4*q*q))
    deviation = abs(spherical - expected).min()
    assert deviation < 1e-11
    print(f'Spherical branch {sign:+d}   λ = {expected:+.3f}   |error| = {deviation:.2e}')

# %% [markdown]
# ## 2 · Two radial descriptions of the same physical target
#
# For $t=(1+x)/2$ use the exterior contour
# $$
# r_\pm=1\pm\sqrt{1-a^2-q^2},\quad
# r=r_++r_+(1+0.85i)(1-t)/t,\quad \xi=2zq^2/(1-q^2).
# $$
# The variable already accounts for horizon behavior. After removing $e^{i(2z+\xi)r}(r-r_-)^{4iz}$ at infinity, the spectral approximation seeks a regular remainder. Multiplying the residual by $t^2(r-r_-)$ on interior nodes gives $a_2y''+a_1y'+a_0y$ with polynomial coefficients of degrees at most $(6,5,2)$. See `crosscheck/modal/MODAL.md` and `crosscheck/auditproof.md` for the cancellations.
#
#
# To see the transformation in code, write the radial variable as $f(r)y(x)$ and use $g=f'/f=i(2z+\xi)+4iz/(r-r_-)$. Before the optional polynomial multiplier, the transformed coefficients are
#
# $$a_2=A x_r^2,\quad a_1=A x_{rr}+(2Ag+B)x_r,\quad a_0=A(g'+g^2)+Bg+C.$$
#
# Multiplication by a nonsingular scalar at each interior node only introduces a row factor. We leave that factor out for nodal assembly. Unit row normalization fixes the magnitude of each row. Remaining phases cancel from $T^\dagger T$.

# %%
from basis import operator, tables
from modal.modal import mat, poly
from search import start
from compare import reference
from trial import trajectory

def unit_rows(T):
    # Row normalization gives the scale required by the dense row encoder.
    lengths = np.linalg.norm(T, axis=1)
    assert np.all(np.isfinite(lengths)) and np.all(lengths > 0)
    return T / lengths[:, None]

def radial_coefficients(z, spin, lam, size, charge=0.4, tilt=0.85):
    # Map interior nodes to the complex exterior ray. Its start is the outer horizon.
    s = -1
    x, _ = grid(size)
    t = (1 + x) / 2
    outer = 1 + np.sqrt(1 - spin**2 - charge**2)
    inner = 2 - outer
    ray = outer * (1 + 1j*tilt)
    r = outer + ray * (1-t) / t
    delta = (r-outer) * (r-inner)
    xi = 2*z*charge**2 / (1-charge**2)

    # Coefficients of the separated radial equation for m = 2.
    K = 2*spin - (r*r + spin**2)*z - xi*delta
    slope = -s*2*z*charge / (1-charge**2)
    R = slope*(r-charge**2) + 1.5j/charge
    h = R + 1j*s*lam
    A = delta*h
    B = ((1-3*s)*(r-1) + 2j*K)*h - delta*slope
    C = -h*(R*R+lam*lam)

    # Apply the chain rule and the logarithmic derivative of the outgoing factor.
    dx = -2*t*t/ray
    d2x = 4*t**3/ray**2
    g = 1j*(2*z + xi) + 4j*z/(r-inner)
    dg = -4j*z/(r-inner)**2
    return A*dx**2, A*d2x + (2*A*g+B)*dx, A*(dg+g**2)+B*g+C

def radial_values(z, spin, lam, size):
    # Multiplication by a coefficient at a node scales a row, not a column.
    _, D = grid(size)
    a2, a1, a0 = radial_coefficients(z, spin, lam, size)
    return unit_rows(a2[:, None]*(D @ D) + a1[:, None]*D + np.diag(a0))

# Build the operator from scratch, then compare against the original implementation.
A = radial_values(z0, a, lam0, n)
np.testing.assert_allclose(A, operator('nodal', z0, a, lam0, n), atol=2e-10, rtol=0)
print('Radial matrix shape', A.shape, '  polynomial degrees', tuple(len(v)-1 for v in poly(z0, a, lam0)))

# %% [markdown]
# ### 2.1 · Change trial coordinates or change the test functions?
#
# The nodal matrix collocates this expression at $x_j=\cos[\pi(j+1/2)/n]$. Replacing values by Chebyshev trial coefficients with an invertible matrix $B$ gives $\widetilde R=D R B$, where $D$ restores unit row norms. The finite roots agree if $D$ is nonsingular. An orthonormal cosine transform preserves singular values, too. Degree scaling divides column $k$ by $\max(1,k)^2$ and changes those values. The modal method instead tests the residual in the Gegenbauer basis $C_j^{(2)}$, which can shift finite roots.
#
# Check these statements at one off-root trial point. The modal matrix has at most four lower and eight upper diagonals.

# %%
from numpy.polynomial import chebyshev as cheb

def trial_coordinates(size, method):
    # Columns store each new trial function in the original Chebyshev expansion.
    x, _ = grid(size)
    coeff = np.eye(size)
    if method == 'orthogonal':
        # The constant cosine has twice the squared discrete norm of the others.
        coeff *= np.sqrt(2 / size)
        coeff[0, 0] = 1 / np.sqrt(size)
    elif method == 'scaled':
        # Suppress the high-degree derivative growth by rescaling each column.
        coeff /= np.maximum(1, np.arange(size))**2
    elif method == 'integral':
        # Keep the two integration constants as independent basis functions.
        coeff[:, 2:] = cheb.chebint(np.eye(size-2), m=2, axis=0)
        coeff[:2, 2:] = 0
    else:
        raise ValueError(method)
    return cheb.chebvander(x, size-1) @ coeff

def svals(T):
    return np.linalg.svd(T, compute_uv=False)

for method in ('orthogonal', 'scaled', 'integral'):
    B = trial_coordinates(n, method)
    assert np.linalg.matrix_rank(B) == n
    np.testing.assert_allclose(B, tables(n, method)[0], atol=2e-13)
    # A change of coordinates leaves finite roots intact, up to numerical roundoff.
    T = operator(method, z0, a, lam0, n)
    np.testing.assert_allclose(T, unit_rows(A @ B), atol=2e-10)
    if method == 'orthogonal':
        np.testing.assert_allclose(svals(T), svals(A), atol=2e-12)
    print(f'{method:12s}   smallest singular value / nodal value = {svals(T)[-1]/svals(A)[-1]:.5g}')

# Residual projection yields a different finite operator. Inspect its occupied diagonals.
i, j = np.nonzero(mat(z0, a, lam0, n))
assert (i-j).max() <= 4 and (j-i).max() <= 8
print('Modal lower and upper bandwidths:', (i-j).max(), (j-i).max())

# %% [markdown]
# ## 3 · Why spectral resolution alone can mislead
#
# For unit rows, the dense row encoder presents $T/\sqrt n$. Write $T=U\Sigma V^\dagger$ with $\sigma_1\le\dots\le\sigma_n$. A constant physical input has normalized coordinates $v=\mathbf{1}/\sqrt{n}$ at nodes and $v=e_0$ in coefficient space. For its least singular component,
# $$
# x_1=\sigma_1/\sqrt{n},\qquad w_1=|V_1^\dagger v|^2,\qquad \sum_jw_j=1.
# $$
# The plotted diagnostics use $z=1.01z_\star$, scaling **both** real and imaginary parts, with $\lambda$ re-evaluated at 13 angular nodes per component. Each marker is a median across six exploratory spins and both families. Lines connect sampled sizes only. We repeat one SVD calculation for each method and compare with the stored rows. These offline calculations do not supply a solution to the search.

# %%
from PIL import Image as PILImage

def show(fig, alt):
    # Store a compact PNG with a text fallback. Figure is independent of the GUI backend.
    stream = io.BytesIO()
    fig.savefig(stream, format='png', dpi=115, facecolor='white', bbox_inches='tight')
    stream.seek(0)
    png = io.BytesIO()
    PILImage.open(stream).convert('RGB').quantize(192).save(png, 'PNG', optimize=True)
    import base64
    # In a terminal, retain the text summary instead of printing base64 data.
    from IPython import get_ipython
    if get_ipython() is None:
        print(alt)
        return
    from IPython.display import display
    display({'image/png': base64.b64encode(png.getvalue()).decode('ascii'),
             'text/plain': alt}, raw=True)

def style(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['left', 'bottom']].set_color('#9caaba')
    ax.tick_params(colors='#34445a', labelsize=9)
    ax.grid(axis='y', color='#dbe4eb', linewidth=.7)
    ax.set_axisbelow(True)

# Select only trials where both parts of the complex frequency are 1% high.
weights = read('weights.csv')
offset = weights[weights['shift'] == .01].copy()
offset['x1'] = offset.sv1 / np.sqrt(offset.n)
# Use a classical angular solve only in this offline spectral diagnostic.
off = 1.01 * reference()[a,b][0]
lam = angular(off, a, q, -1, b, 13)
colors = {'nodal':'#174d82', 'scaled':'#b54a0b', 'integral':'#7552a7', 'modal':'#008272'}
fig = Figure(figsize=(9, 3.9), layout='constrained')
axes = fig.subplots(1, 2)
for (method, color), marker in zip(colors.items(), ['o','s','^','D']):
    T = mat(off, a, lam, n) if method == 'modal' else operator(method, off, a, lam, n)
    # NumPy sorts singular values in descending order. The weakest direction is last.
    _, s, Vh = np.linalg.svd(T)
    # Represent a constant function in the coordinates of the chosen basis.
    v = np.ones(n)/np.sqrt(n) if method=='nodal' else np.eye(n)[0]
    w = abs(Vh @ v)**2
    # Check one directly reconstructed matrix against the stored overlap and normalize.
    data = offset[offset.method==method]
    row = data[(data.n==n) & (data.spin==a) & (data.sign==b)].iloc[0]
    np.testing.assert_allclose([s[-1], w[-1], w.sum()], [row.sv1, row.weight1, 1], atol=2e-10)
    # Combine the six spins and two branches with equal weight at each size.
    curves = data.groupby('n')[['x1','weight1']].median()
    for ax, key in zip(axes, ['x1','weight1']):
        ax.semilogy(curves[key].to_numpy(), marker=marker, color=color, label=method.title(), lw=1.8, ms=5)
for ax, title in zip(axes, [r'Encoded value  $\sigma_1 / \sqrt{n}$', r'Input weight  $|V_1^\dagger v|^2$']):
    style(ax)
    ax.set_xticks(range(len(curves)), curves.index)
    ax.set_xlabel('Radial dimension n')
    ax.set_title(title, fontsize=11, loc='left')
axes[0].legend(frameon=False, fontsize=8, loc='lower left')
fig.suptitle('1% complex offset  ·  12 cases  ·  offline SVD, no shots', fontsize=12, weight='bold')
print(offset[offset.n==256].groupby('method')[['x1','weight1']].median().to_string())
show(fig, 'At n=256 the degree-scaled signal rises while the input weight on that direction nearly vanishes.')

# %% [markdown]
# ## 4 · A conditional lower bound for one filter
#
# For fixed polynomial coefficients with $a_2\not\equiv0$ and no zero rows, the unnormalized first-kind nodal matrix $M$ satisfies $\|M_{i,:}\|_2\ge c n^2|a_2(x_i)|$. One way to see the cancellation of the first derivative is to subtract $M_{ij}/D_{ij}$ and $M_{ik}/D_{ik}$ for two nearby nodes. Here $D$ denotes the nodal differentiation matrix. The difference is $-2a_2(x_i)[1/(x_i-x_j)-1/(x_i-x_k)]$. Both derivative entries and the reciprocal difference are at least of order $n$ in magnitude for suitable neighbors.
#
# For each fixed $j$, the polynomial subspace $y=a_2^2P$, $\deg P<j$, gives a residual divisible by $a_2$. After unit row scaling the ratio of residual to input norm is $O(n^{-2})$. Min–max therefore gives $\sigma_j^{\uparrow}=O(n^{-2})$ for each fixed index counted from the bottom. The proof supplement states the endpoint and fixed-parameter assumptions.
#
# Fix one singular plane and hold the input, basis, phases and projector fixed. An interleaved sequence of $d$ signal rotations has path speed at most $d$ with respect to $\theta=\arcsin x$. A probability drop from 1 to $\le1/2$ requires angular distance at least $\pi/4$. For $x>0$ the unpruned power-of-two dense circuit then satisfies
# $$
# d\ge\frac{\pi}{4\arcsin x},\qquad
# N_{\rm CX}\ge 2n(n-1)\frac{\pi}{4\arcsin x}=\Omega(n^{9/2}).
# $$
# The last scaling uses $x=\sigma_j^{\uparrow}/\sqrt n$. These are continuous lower bounds before integer rounding and phase synthesis. They apply only to that contrast requirement with separately executed row encoders. A full frequency search can use other information. At the reference, use $\sigma_2$ because $\sigma_1$ can be dominated by rounding. At the offset, use $\sigma_1$.

# %%
# The diagnostic changes the tested singular index between the two shifts.
scan = read('basis_scan.csv')
nodal = scan[scan.method=='nodal'].copy()
x = np.where(nodal['shift']==0, nodal.next_sv, nodal.smallest) / np.sqrt(nodal.n)
assert (x>0).all()
# Multiply the minimum rotation count by the CNOT cost of one row encoding.
nodal['bound'] = 2*nodal.n*(nodal.n-1)*np.pi/(4*np.arcsin(x))
np.testing.assert_allclose(nodal.bound, nodal.cx_floor, rtol=2e-14)
print('Median logical CNOT floor per fixed-contrast filter')
print(nodal.pivot_table(index='n', columns='shift', values='bound', aggfunc='median')
      .rename(columns={0:'reference (second)', .01:'offset (smallest)'}).to_string(float_format='%.4e'))
# The higher-precision comparison was run separately on the indicated subset.
precision = pd.read_csv(src/'precision/results.csv')
print(f'55-digit cross-check at a = 0.4 only, n ≤ 64: {len(precision)} probes')
print(f'Maximum relative discrepancy: {precision.rel_probe_difference.max():.3e}')

# %% [markdown]
# ## 5 · The full quantum signal processing response
#
# For odd degree $d$ and $c=2.5$, the fixed-point Chebyshev response summed over right singular vectors is
# $$
# p_d(z,\lambda;v)=\sum_j |V_j^\dagger v|^2
# \left[\frac{T_d(\cosh(c/d)\sqrt{1-\sigma_j^2/n})}{\cosh c}\right]^2.
# $$
# $T_d$ is the Chebyshev polynomial of the first kind. The simulator used in the search evaluates the corresponding matrix polynomial by doubling. This offline comparison instead uses an SVD and a stable half-angle evaluation. For $y=\cosh(c/d)\sqrt{1-x^2}$, evaluate $1-y=[x^2\cosh^2(c/d)-\sinh^2(c/d)]/(1+y)$ to reduce cancellation.
#
# Compare $p_d(z_\star)-p_d(1.01z_\star)$ with $\lambda$ recomputed separately at each point. The first tested degree clearing 0.10 is a two-point diagnostic on known frequencies. The tested sequence $d=2^k-1$, $2\le k\le25$, skips many degrees, and the contrast may oscillate. A weight close to zero can make a tiny singular value almost irrelevant to this comparison.
#
# For the matrix calculation, define $G=T^\dagger T/n$ and $X=2\cosh^2(c/d)(I-G)-I$. The Chebyshev doubling identity $2T_d(y)^2-1=T_d(2y^2-1)$ yields the observable $(I+T_d(X))/(2\cosh^2 c)$. The loop maintains the pair $(T_k,T_{k+1})$ and consumes one binary digit of $d$ per iteration. Its cost describes a **classical simulator**. A physical implementation would still need the signal calls counted in Section 4.

# %%
from compare import effect, settings
from search import length
from math import cosh, tanh, sqrt

def odd_degree(L, c=2.5):
    # Round to the nearest positive odd degree for eight-dimensional row encoding.
    estimate = sqrt((L*L-1) * c / (24*tanh(c)))
    return max(1, 2*round((estimate-1)/2) + 1)

def filter_probability(T, state, degree, c=2.5):
    # The matrix polynomial does not need a singular-value decomposition.
    size = len(T)
    identity = np.eye(size)
    gram = (T.conj().T @ T) / size
    X = 2*cosh(c/degree)**2 * (identity-gram) - identity
    left, right = identity, X
    for bit in bin(degree)[2:]:
        # Choose (2k, 2k+1) or (2k+1, 2k+2) using Chebyshev identities.
        middle = 2*left @ right - X
        if bit == '0':
            left, right = 2*left @ left - identity, middle
        else:
            left, right = middle, 2*right @ right - identity
    observable = (identity + left)/(2*cosh(c)**2)
    p = float(np.vdot(state, observable @ state).real)
    # Reject large excursions. Clip roundoff before drawing binomial counts.
    assert -1e-6 <= p <= 1+1e-6
    return np.clip(p, 0., 1.)

def spectrum_probability(T, state, degree, c=2.5):
    # An independent evaluation on the full singular basis checks the recurrence.
    _, singular, vh = np.linalg.svd(T)
    weight = abs(vh @ state)**2
    x2 = singular**2 / len(T)
    y = np.sqrt(np.clip(1-x2, 0, 1))*np.cosh(c/degree)
    gap = (x2*np.cosh(c/degree)**2 - np.sinh(c/degree)**2)/(1+y)
    # A negative gap represents y > 1, where the Chebyshev function is hyperbolic.
    phase = 2*np.arcsin(np.sqrt((gap/2).astype(complex)))
    return (np.cos(degree*phase).real/np.cosh(c))**2 @ weight

# At the recorded initial point require agreement of the two derivations and the archive code.
T = radial_values(z0, a, lam0, 8)
L = length('R', b, 0)
degree = odd_degree(L)
assert degree == settings('qsp_row', L)[2]
v = np.ones(8)/np.sqrt(8)
p_svd = spectrum_probability(T, v, degree)
p_poly = filter_probability(T, v, degree)
np.testing.assert_allclose([p_poly, np.vdot(v, effect(T, 'qsp_row', L) @ v).real], p_svd, atol=1e-9, rtol=0)
print(f'Initial nodal probe, degree {degree}   SVD {p_svd:.10f}   recurrence {p_poly:.10f}')

# Summarize only the parameter pairs that first pass the signed contrast test.
contrast = read('contrast.csv.gz')
assert np.allclose(contrast.ref_p - contrast.offset_p, contrast.contrast)
passing = contrast[(contrast.n==256) & (contrast.contrast>=.1)]
first = passing.groupby(['method','spin','sign']).degree.min()
print('Cases clearing the threshold out of 12 and median first tested degree')
print(first.groupby('method').agg(['size','median']).to_string())

# %% [markdown]
# ### 5.1 · A bound for the whole input, even when individual overlaps vanish
#
# For the uniform nodal input $v_n$ and two fixed trial operators, suppose the filter accepts a zero singular signal with probability one. Let $P_n$ denote the weighted acceptance. The angle bound from Section 4 gives, for any approximant $w_n$,
# $$
# \sqrt{1-P_n(v_n)}\le\|v_n-w_n\|_2+
# \frac{\pi d}{2\sqrt n}\|T_n w_n\|_2.
# $$
# Choose $w_n$ as samples of $1-(1-|a_2|^4/A^4)^L$ divided by $\sqrt n$, with $A>\max|a_2|$. This polynomial is divisible by $a_2^2$ on the real interval. For any fixed $\epsilon>0$ choose a fixed $L$ large enough that the first term is at most $\epsilon$ for large $n$. The residual norm is then $O_\epsilon(n^{-2})$. A fixed nonzero probability difference $\delta$ forces a loss of at least $\delta$ on one trial. Taking $\epsilon=\sqrt\delta/2$ gives $d=\Omega(n^{5/2})$ and the same dense-encoder CNOT exponent as Section 4. This extension concerns the nodal constant input. It does not impose this scaling on arbitrary representations or weak probes.
#
# **Finite sizes.** For a common scalar response, pair equal quantiles of the two overlap-weighted spectra at angles $\theta_{0i}$ and $\theta_{1j}$. With coupled mass $\pi_{ij}$ and $s(x)=\sin(\min\{x,\pi/2\})$, the offset loss and angular separation jointly bound each signed difference.
# $$
# P_0-P_1\le U(d)=\sum_{ij}\pi_{ij}\min\{s(d\theta_{1j})^2,\,s(d|\theta_{0i}-\theta_{1j}|)\}.
# $$
# The first integer with $U(d)\ge0.10$ is a necessary call count. We first calculate that count from scratch at one spin and then check the full scan. Floating-point comparisons here have no interval certification. The proof supplement gives the derivation.

# %%
def angle_distribution(T):
    # Sort angles and probabilities together. The prepared vector is uniform at nodes.
    _, sv, vh = np.linalg.svd(T)
    v = np.ones(len(T))/np.sqrt(len(T))
    probability = abs(vh[::-1] @ v)**2
    angle = np.arcsin(np.clip(sv[::-1]/np.sqrt(len(T)), 0., 1.))
    cdf = np.cumsum(probability)
    return angle, cdf / cdf[-1]

def coupled_cap(ref, displaced):
    # Partition [0,1] at every jump in either cumulative distribution.
    theta0, F0 = angle_distribution(ref)
    theta1, F1 = angle_distribution(displaced)
    edges = np.unique(np.r_[0., F0, F1])
    mass = np.diff(edges)
    i = np.searchsorted(F0, edges[1:])
    j = np.searchsorted(F1, edges[1:])
    separation = abs(theta0[i] - theta1[j])

    # The smaller of two upper bounds still bounds each signed difference.
    def cap(d):
        loss = np.sin(np.minimum(d*theta1[j], np.pi/2))**2
        distance = np.sin(np.minimum(d*separation, np.pi/2))
        return mass @ np.minimum(loss, distance)
    return cap

def necessary_calls(cap, target=0.10):
    # This envelope is monotone. The measured contrast itself need not be.
    lo, hi = 0, 1
    while cap(hi) < target:
        hi *= 2
        if hi > 2**55:
            raise ValueError('No contrast crossing resolved within the numerical range.')
    while lo+1 < hi:
        mid = (lo + hi)//2
        if cap(mid) < target:
            lo = mid
        else:
            hi = mid
    return hi

# Recompute λ at each frequency before forming the two nodal operators.
z_ref = reference()[a,b][0]
matrices = []
for z_trial in (z_ref, 1.01*z_ref):
    lam_trial = angular(z_trial, a, q, -1, b, 13)
    matrices.append(radial_values(z_trial, a, lam_trial, n))
cap = coupled_cap(*matrices)
floor = necessary_calls(cap)
assert cap(floor-1) < .10 <= cap(floor)
print(f'n = {n}, a = {a}, branch {b:+d}   necessary calls ≥ {floor:,}')
print(f'Contrast caps at d−1 and d   {cap(floor-1):.9f}, {cap(floor):.9f}')

# %% [markdown]
# ### 5.2 · Verify all 288 spectral pairs
#
# Now check $U(d)-\Delta P_d\ge0$ at the 24 tested degrees for each pair. The production implementation in the accompanying Python file extends the previous calculation to four bases, with $v=e_0$ when using trial coefficients. This step runs in a temporary directory to keep the archived results unchanged. A median over an even number of trials may lie between two tested degrees.

# %%
import tempfile, subprocess

# The independent implementation also verifies the saved singular values and weights.
helper = src.parent/'weighted_bound.py'
with tempfile.TemporaryDirectory() as work:
    table = Path(work)/'bounds.csv'
    subprocess.run([sys.executable, str(helper), str(src), '--out', str(table)],
                   check=True, stdout=subprocess.PIPE, text=True)
    bounds = pd.read_csv(table)
# Require agreement on the integer crossing computed above before pooling the grid.
same = bounds[(bounds.spin==a) & (bounds.sign==b) & (bounds.n==n) & (bounds.method=='nodal')]
assert len(same)==1 and same.necessary_calls.iloc[0] == floor

# Test the bound on every sampled degree, including trials below the target.
assert len(bounds)==288 and bounds.tested_degrees.sum()==6912
assert (bounds.cap_previous < .10).all() and (bounds.cap_at_floor >= .10).all()
assert bounds.min_slack.min() > -1e-8
print('n = 256  •  medians across 12 cases  •  scan median excludes missed thresholds')
print(bounds[bounds.n==256].groupby('method').agg(
    call_floor=('necessary_calls','median'), encoder_CX=('encoder_cx_floor','median'),
    scan_hits=('first_passing_scan','count'), scan_median=('first_passing_scan','median')).to_string())
print('Scaled first crossings by branch (the pooled median 575 was never tested)')
print(first.loc['scaled'].groupby('sign').unique().to_string())

# %% [markdown]
# ## 6 · Circuit check and resource accounting
#
# Two three-qubit registers encode an $8\times8$ unit-row matrix. Preparing a uniform row index and unpreparing each conjugate row embeds $T/\sqrt8$ up to harmless row phases. A nonzero three-bit readout marks the selected response. With the archived compiler each encoder costs $2n(n-1)=112$ logical CNOTs. The intermediate phases each cost six. A probe with $S$ shots is therefore charged
# $$
# N_{\rm CX}(d,S) = S[112d+6(d-1)] .
# $$
# We now simulate the twelve representative OpenQASM circuits gate by gate and compare each ideal probability with the recorded polynomial prediction. These examples fix $a=0.4$ and the initial $\lambda$. In a search, $\lambda$ is updated first. The examples validate a circuit model, while the full searches below use simulated binomial counts. No routing, synthesis of arbitrary-angle rotations, fault tolerance or hardware noise is priced.

# %%
from exports import parse

def example_probability(gates):
    # Six qubits give 64 basis amplitudes. Use little-endian qubit indices.
    psi = np.zeros(64, dtype=complex)
    psi[0] = 1
    indices = np.arange(64)
    for gate, qubits, angle in gates:
        target = 1 << qubits[-1]
        lower = indices[(indices & target)==0]
        if gate == 'cx':
            # Act only when the control bit is one.
            lower = lower[(lower & (1 << qubits[0])) != 0]
        upper = lower + target
        left, right = psi[lower], psi[upper]

        # Each pair of amplitudes differs only in the target bit.
        if gate in ('x', 'cx'):
            psi[lower], psi[upper] = right, left
        elif gate == 'h':
            psi[lower], psi[upper] = (left+right)/np.sqrt(2), (left-right)/np.sqrt(2)
        elif gate == 'ry':
            c, s = np.cos(angle/2), np.sin(angle/2)
            psi[lower], psi[upper] = c*left-s*right, s*left+c*right
        elif gate == 'rz':
            psi[lower] *= np.exp(-0.5j*angle)
            psi[upper] *= np.exp(0.5j*angle)
        else:
            raise ValueError(f'Unsupported instruction {gate}')

    # Sum Born weights over the seven accepted readout patterns.
    np.testing.assert_allclose(np.vdot(psi,psi), 1., atol=1e-9, rtol=0)
    return np.linalg.norm(psi[indices % 8 != 0])**2

# Parse each QASM example, count controlled gates and compare probabilities.
examples = read('examples.csv')
deltas = []
for r in examples.itertuples():
    gates = parse(src/'circuits'/f'{r.name}.qasm')
    assert sum(gate[0]=='cx' for gate in gates) == r.cx == 118*r.degree-6
    deltas.append(abs(example_probability(gates)-r.model_probability))
assert len(deltas)==12 and max(deltas)<1e-8
print(f'{len(deltas)} six-qubit examples checked • largest absolute probability difference {max(deltas):.3g}')
print(examples[['name','degree','cx','model_probability']].to_string(index=False))

# %% [markdown]
# ## 7 · Replaying every search using the recorded clicks
#
# Each search starts at $z=0.44-0.09i$ for gravity or $0.54-0.09i$ for electromagnetism and $\lambda=b\,4.25$. At each of ten rounds, update the angular variable first and the radial variable second. For each variable, probe the center and the displacements $+h,-h,+ih,-ih$. The radii start at 0.16 and 0.04 and shrink by 0.68 per round. Each click count follows $K\sim\mathrm{Binomial}(64,p_d)$. The optimizer receives the counts only.
#
# On a side win take that step. On a center win, interpolate each axis using the center and its two neighbors,
# $$
# \delta_{\rm axis}=h\frac{K_+-K_-}{2(2K_0-K_+-K_-)},
# $$
# using zero if the denominator vanishes. The first maximum in the listed order wins ties. The following independent vectorized replay uses the counts and initial conditions, checks every probe location and all final coordinates, and retains all failures. The two batches have separate run identifiers.

# %%
# The order sets the tie rule. A tied centre has priority.
directions = np.array([0, 1, -1, 1j, -1j])

def replay(prefix):
    # Align each search with a contiguous block of 100 probes.
    runs = read(prefix + '_runs.csv').sort_values('id').reset_index(drop=True)
    records = read(prefix + '_counts.csv.gz').sort_values(['id','step','op','index'])
    assert records.shots.eq(64).all() and records.clicks.between(0,64).all()
    assert np.array_equal(records.id, np.repeat(runs.id,100))
    # Independently account for the per-probe and total logical CNOT budgets.
    assert np.array_equal(records.cx, (118*records.degree-6)*64)
    assert np.array_equal(records.groupby('id').cx.sum(), runs.cx)
    # Axes are run, completed round, operator (angular or radial), stencil point.
    shape = (len(runs), 10, 2, 5)
    K = records.clicks.to_numpy().reshape(shape)
    Z = (records.re + 1j*records.im).to_numpy().reshape(shape)
    U = (records.lr + 1j*records.li).to_numpy().reshape(shape)
    # All spins use the same fixed initial guesses on a given branch.
    z = np.where(runs.sign==1, .44-.09j, .54-.09j)
    u = runs.sign.to_numpy()*4.25+0j
    trace = [np.stack((z,u), axis=1)]
    for j in range(10):
        for op, initial in enumerate((.16,.04)):
            h = initial * .68**j
            # Check coordinates before reading the counts at this location.
            np.testing.assert_allclose(Z[:,j,op], z[:,None] + h*directions*op, atol=2e-14, rtol=0)
            np.testing.assert_allclose(U[:,j,op], u[:,None] + h*directions*(1-op), atol=2e-14, rtol=0)
            k = K[:,j,op]
            best = k.argmax(axis=1)
            # Interpolate only the central win and guard the flat-axis case.
            def axis(p, m):
                den = 2*(2*k[:,0]-p-m)
                return np.divide(p-m, den, out=np.zeros(len(k)), where=den!=0)
            peak = axis(k[:,1],k[:,2]) + 1j*axis(k[:,3],k[:,4])
            delta = h*np.where(best==0, peak, directions[best])
            # The radial update uses the new angular constant from the same round.
            if op==0:
                u += delta
            else:
                z += delta
        trace.append(np.stack((z,u),axis=1))
    # Every reconstructed terminal pair must agree, including wrong-family endings.
    np.testing.assert_allclose(z, runs.re+1j*runs.im, atol=2e-14, rtol=0)
    np.testing.assert_allclose(u, runs.lr+1j*runs.li, atol=2e-14, rtol=0)
    print(f'{prefix:9s} {len(runs):,} searches | {len(records):,} probes | {records.shots.sum():,} shots')
    return runs, np.stack(trace,axis=1), K

explore, exploration_path, _ = replay('main')
transfer, path, clicks = replay('transfer')
print(f'Total simulated shots: {(len(explore)+len(transfer))*6400:,}')

# %% [markdown]
# ### 7.1 · Generate a new trajectory from the equations
#
# The previous replay checked the choice of each update **conditional on the stored counts**. We now generate all 100 probe counts for one archived stream directly from the matrices. For the gravity-led, degree-scaled policy the filter length parameters at round $r=0,\ldots,9$ are
#
# $$L_A(r)=128\;2^{\lfloor r/2\rfloor},\qquad L_R(r)=\frac{512}{8}\;2^{\lfloor r/2\rfloor}.$$
#
# At every point the simulator computes $p$ and independently samples $K\sim\mathrm{Binomial}(64,p)$. Only $K$ reaches the update function. The seed contains the trial code, arm index 4, spin in hundredths, shifted branch label, replicate number and shot count. All six fields matter.

# %%
def choose_step(k, radius):
    # The optimizer sees only the five integer counts and the current search radius.
    winner = int(np.argmax(k))
    if winner:
        return radius * directions[winner]

    # At a centre win fit the real and imaginary axes separately.
    def shift(plus, minus):
        curvature = 2*k[0] - plus - minus
        return radius*(plus-minus)/(2*curvature) if curvature else 0.
    return shift(k[1], k[2]) + 1j*shift(k[3], k[4])

def scaled_gravity_run(spin, seed):
    # Use the same stream convention as the transfer experiment and a fixed initial guess.
    rng = np.random.default_rng(np.random.SeedSequence([7321, 4, round(100*spin), 2, seed, 64]))
    z, separation = 0.44-0.09j, 4.25 + 0j
    changes = trial_coordinates(8, 'scaled')
    angular_input = np.r_[np.zeros(4), np.ones(4)/2]
    radial_input = np.eye(8)[0]
    count_log, history, cx = [], [], 0
    for r in range(10):
        for op, initial, L0 in [('A', 0.16, 128), ('R', 0.04, 64)]:
            # Angular probes vary λ at fixed z. Radial probes use the updated λ.
            radius = initial * 0.68**r
            degree = odd_degree(L0 * 2**(r//2))
            counts = []
            for direction in directions:
                if op == 'A':
                    trial_lambda = separation + radius*direction
                    T = unit_rows(angular_pair(z, spin, 4) - trial_lambda*np.eye(8))
                    state = angular_input
                else:
                    trial_z = z + radius*direction
                    T = unit_rows(radial_values(trial_z, spin, separation, 8) @ changes)
                    state = radial_input

                # Recover the probability by matrix doubling. No root solve occurs here.
                p = filter_probability(T, state, degree)
                counts.append(int(rng.binomial(64, p)))
                cx += 64 * (112*degree + 6*(degree-1))
            count_log.append(counts)
            # Do not evaluate an exact cost when choosing between moves.
            if op == 'A':
                separation += choose_step(counts, radius)
            else:
                z += choose_step(counts, radius)
        history.append([z, separation])
    return np.array(history), np.array(count_log).reshape(10,2,5), cx

# Run first. Only afterwards locate the saved trajectory and compare all decisions.
states, fresh_counts, total_cx = scaled_gravity_run(0.32, 13001)
example = transfer[(transfer.spin==0.32) & (transfer.seed==13001) &
                   (transfer.arm=='scaled_short') & (transfer.sign==1)].iloc[0]
np.testing.assert_array_equal(fresh_counts, clicks[example.id])
np.testing.assert_allclose(states, path[example.id,1:], atol=2e-14, rtol=0)
assert total_cx == example.cx
print('First angular and radial stencils in order [centre, +Re, −Re, +Im, −Im]')
print(fresh_counts[0])
print('Round    z                        λ')
for index, (z_step, lambda_step) in enumerate(states, 1):
    print(f'{index:>5}    {z_step:.7f}    {lambda_step:.7f}')
print(f'100 counts and 10 states matched • {total_cx:,} logical CNOTs')

# %% [markdown]
# ## 8 · Recreate four streams from scratch
#
# The exploratory grid used seeds 12001 through 12024 for each arm, branch and spin. The transfer grid used seeds 13001 through 13048. The simulator combines the seed with the experiment tag, arm identifier, spin, branch and shot count in a NumPy `SeedSequence`. Reusing a seed number across different policies still generates separate streams.
#
# At $a=0.32$ we run the first seed in each of the four policy–branch combinations and compare its $10\times2\times5$ click counts with the archive. During these trajectories we block the usual linear solves, eigenvalue computations and SVD calls. This check targets those code paths. Classical matrix construction and evaluation of the ideal response remain part of the simulator. The exact random draws can be sensitive to package versions.

# %%
from unittest.mock import patch
from trial import pzero
import operators

# Select one stream per policy and branch at a new spin.
subset = transfer[(transfer.spin==.32) & (transfer.seed==13001)]
assert len(subset)==4
# Clear cached probabilities so the test actually executes the simulator.
pzero.cache_clear()
# Forbid common classical spectral and linear solves during the trajectory.
with (patch.object(operators,'eigvals',side_effect=AssertionError),
      patch.object(operators,'solve',side_effect=AssertionError),
      patch.object(np.linalg,'svd',side_effect=AssertionError),
      patch.object(np.linalg,'solve',side_effect=AssertionError),
      patch.object(np.linalg,'inv',side_effect=AssertionError)):
    for r in subset.itertuples():
        z, lam, ca, cr, history = trajectory(r.arm, r.spin, r.sign, r.seed, 64, 7321)
        # Test every sampled count before checking the complete gate bill.
        np.testing.assert_array_equal([h[-3] for h in history], clicks[r.id].ravel())
        assert ca + cr == r.cx
        print(f'{r.arm:13s}  b={r.sign:+d}  100/100 counts match   final z = {z:.6f}')

# %% [markdown]
# ## 9 · Score after the last update
#
# The scorer uses 64-node radial collocation with 13 angular nodes per component. For each branch $b$ define
# $$
# e_z=|z-z_b|/|z_b|,\quad e_\lambda=|\lambda-\lambda_b|/|\lambda_b|,\quad
# H_\varepsilon=\mathbf{1}\{\max(e_z,e_\lambda)\le\varepsilon,\ |z-z_b|\le |z-z_{-b}|\}.
# $$
# The second test flags proximity to the opposite reference. It cannot classify every possible unintended overtone. We reconstruct both tolerances and the error history from the recorded trajectories. The exploratory grid $a\in\{0.20,0.30,0.35,0.40,0.45,0.50\}$ has 24 streams per cell. The six exploratory arms vary the radial representation or its filter schedule. The full-length and shortened variants use the same angular schedule.

# %%
# Read the numerical reference computed on a finer radial grid.
ref_table = read('transfer_ref.csv')
ref_new = {(r.spin,r.sign):(complex(r.re,r.im),complex(r.lr,r.li))
           for r in ref_table[ref_table.n==64].itertuples()}

def rescore(runs, traces, refs):
    # Align both reference roots with every run, including failed attempts.
    target = np.array([refs[r.spin,r.sign] for r in runs.itertuples()])
    other = np.array([refs[r.spin,-r.sign][0] for r in runs.itertuples()])
    # Compute the two relative errors at the initial point and all ten updates.
    rel = abs(traces - target[:,None,:]) / abs(target[:,None,:])
    z = traces[:,-1,0]
    # Distance to the other family is a frequency-only diagnostic.
    opposite = abs(z-other)<abs(z-target[:,0])
    joint = rel.max(axis=-1)
    np.testing.assert_allclose(rel[:,-1],runs[['freq_err','lambda_err']], atol=1e-12)
    np.testing.assert_array_equal(opposite, runs.opposite)
    # Reject the opposite family even if the numerical tolerance was met.
    for tolerance, column in [(.01,'hit'),(.001,'strict')]:
        np.testing.assert_array_equal((joint[:,-1]<=tolerance) & ~opposite, runs[column])
    return joint

# Each experiment has its own grid of reference roots and run identifiers.
explore_error = rescore(explore, exploration_path, reference())
error = rescore(transfer, path, ref_new)
summary = explore.groupby('arm').agg(runs=('id','size'), primary=('hit','sum'),
                                    strict=('strict','sum'), opposite=('opposite','sum'))
print(summary.astype(int).to_string())
print('Exploratory primary hits by branch, each out of 144')
print(explore.groupby(['arm','sign']).hit.sum().unstack().astype(int)
      .rename(columns={-1:'EM',1:'gravity'}).to_string())

# %% [markdown]
# ## 10 · A frozen policy on new spins
#
# The transfer comparison uses spins $0.22,0.25,0.32,0.38,0.42,0.48$ and 48 independent streams per cell. The baseline uses the original nodal schedule. The branch-specific policy, recorded as `hybrid`, uses degree scaling with radial length parameter $L/8$ for gravity and a full-length modal projection for electromagnetism. Both retain the original angular schedule. The baseline length doubles every second round. The odd polynomial degree is chosen near
# $$
# d\simeq\sqrt{\frac{(L^2-1)c}{24\tanh c}},\qquad c=2.5 .
# $$
# The shorter schedule was chosen after exploration. It is an empirical design, with neither a proof of optimality nor tuning on the transfer grid. Each search uses 6,400 shots. For an equally weighted branch mixture the fractional logical gate reduction is $1-\overline N_{\rm hybrid}/\overline N_{\rm baseline}$. The plot shows the observed distribution of joint error at each round, including unsuccessful runs.

# %%
# Separate the branches first. Pooling alone would conceal the gravity trade-off.
policy = {'baseline':('Nodal','#174d82','o'), 'hybrid':('Branch-specific','#b54a0b','s')}
groups = transfer.groupby(['policy','sign'])
summary = groups.agg(runs=('id','size'), primary=('hit','sum'), strict=('strict','sum'),
                     opposite=('opposite','sum'), logical_CX=('cx','mean'))
print(summary.astype(int).to_string())
# The balanced design assigns the same number of runs to each branch.
pooled = transfer.groupby('policy').agg(runs=('id','size'), primary=('hit','sum'),
                                        strict=('strict','sum'), logical_CX=('cx','mean'))
print(pooled.astype(int).to_string())
# Use the ratio of mean costs because we average over the two families.
reduction = 1 - pooled.loc['hybrid','logical_CX']/pooled.loc['baseline','logical_CX']
print(f'Mean logical CNOT reduction per search: {reduction:.2%}')

fig = Figure(figsize=(9,4.2), layout='constrained')
axes = fig.subplots(1,2,sharey=True)
rounds = np.arange(11)
for ax, (sign, name) in zip(axes, [(1,'Gravity-led'),(-1,'Electromagnetic-led')]):
    style(ax)
    for key, (title, color, marker) in policy.items():
        subset = (transfer.policy==key) & (transfer.sign==sign)
        # Plot empirical quantiles over all seeds and spins, including the worst tails.
        lo, med, hi = np.quantile(100*error[subset], [.1,.5,.9], axis=0)
        ax.fill_between(rounds, lo, hi, color=color, alpha=.12, linewidth=0)
        ax.semilogy(rounds, med, color=color, marker=marker, label=title, lw=1.8, ms=4)
    # Dashed lines give joint-error thresholds before the branch check.
    for threshold in (1, .1):
        ax.axhline(threshold, color='#4f6270', ls='--', lw=1)
    ax.set_xticks(rounds)
    ax.set_title(name, loc='left', fontsize=11, weight='bold')
    ax.set_xlabel('Completed rounds')
axes[0].set_ylabel('Larger of the two relative errors (%)')
axes[1].legend(loc='upper right', frameon=False, fontsize=8)
fig.suptitle('Count-based axial search  ·  6 qubits  ·  NumPy simulation  ·  64 shots/probe\n'
             'Median and 10th–90th percentiles over 288 runs per curve  ·  dashed targets at 1% and 0.1%',
             fontsize=10.5)
show(fig, 'Both median errors decrease. The upper tail remains above the 1% target on several curves.')

# %% [markdown]
# ## 11 · What do the seed differences support?
#
# For each tolerance compute the average change in hit probability across $J=12$ fixed configurations, with independent sample variances $s^2_{p,j}$ of the binary outcomes and $N_{p,j}=48$,
# $$
# \widehat\Delta=\frac1J\sum_j(\bar H_{\rm hybrid,j}-\bar H_{\rm baseline,j}),\qquad
# \widehat{\rm SE}=\frac1J\sqrt{\sum_{p,j}s^2_{p,j}/N_{p,j}}.
# $$
# The descriptive normal intervals $\widehat\Delta\pm1.96\widehat{\rm SE}$ measure seed variability on the selected grid. They are approximate, especially at saturated cells, and have no correction for exploratory comparisons. They do not model variation over new spins, systematics in the physics or real device errors.

# %%
# Use independent-stream uncertainty. Matching seed labels do not imply paired draws.
differences = []
for key, label in [('hit','1% target'), ('strict','0.1% target')]:
    scores = transfer.groupby(['policy','spin','sign'])[key]
    assert scores.size().eq(48).all()
    # First obtain a mean within each spin and family.
    means = scores.mean().unstack('policy')
    delta = (means.hybrid - means.baseline).mean()
    # Combine the independent variances before dividing by the cell count.
    half = 1.96*np.sqrt((scores.var()/scores.size()).sum())/len(means)
    differences.append((label, 100*delta, 100*half))
    print(f'{label:13s} {100*delta:+.2f} pp   95% interval [{100*(delta-half):+.2f}, {100*(delta+half):+.2f}] pp')
# Subtract raw success counts separately to find the family paying for the savings.
for sign, name in [(1,'Gravity-led'),(-1,'Electromagnetic-led')]:
    rows = summary.xs(sign,level='sign')
    change = rows.loc['hybrid'] - rows.loc['baseline']
    print(f'{name:20s} {change.primary:+.0f} primary hits / 288, {change.logical_CX:+,.0f} CNOTs per search')

# %% [markdown]
# ### 11.1 · A conservative simultaneous check
#
# A cell with 48 successes contributes zero estimated variance to the normal approximation. To check sensitivity, apply Hoeffding's inequality to the signed sum of $2N$ independent binary outcomes, each scaled by $1/N$, where $N$ counts runs **per policy**. With six comparisons (pooled and two branches, each at two tolerances), a union bound gives
# $$
# \Pr\left(\exists j:\ |\widehat\Delta_j-\Delta_j|>h_j\right)\le0.05,\qquad
# h_j=\sqrt{\log(240)/N_j}.
# $$
# This accommodates dependence between the six comparisons. The coverage statement assumes independent runs within each comparison and applies only to the six displayed fixed-grid contrasts.

# %%
print('Branch-specific minus nodal, percentage points with simultaneous ≥95% intervals')
# The pooled interval has twice as many trials per policy as a family interval.
for group, df in [('Pooled',transfer),('Gravity',transfer[transfer.sign==1]),
                  ('EM',transfer[transfer.sign==-1])]:
    sizes = df.groupby('policy').size()
    assert sizes.nunique()==1
    # Apply the union bound to three groups and two tolerances.
    half = 100*np.sqrt(np.log(240)/sizes.iloc[0])
    for key, threshold in [('hit','1%'),('strict','0.1%')]:
        # Keep percentage points throughout the comparison.
        rates = df.groupby('policy')[key].mean()
        delta = 100*(rates.hybrid - rates.baseline)
        print(f'{group:9s} {threshold:5s} {delta:+6.2f}   [{delta-half:+6.2f}, {delta+half:+6.2f}]')

# %% [markdown]
# ## 12 · Compare with a structured classical solver
#
# A modal radial residual with lower and upper bandwidths $4$ and $8$ costs $O(n)$ arithmetic operations at fixed precision. Angular eigenvalue computations and nonlinear iterations add work. The classical solve replaces the first row by the normalization $y_0=1$, solves the remaining system, and zeros the displaced row residual. This assumes a nonzero constant coefficient.
#
# We repeat the $n=8$ solve for every transfer configuration from the fixed initial guesses, with four angular nodes per component. The reported timing below comes from the original five timed repetitions per configuration after a warm-up. It measures a complete classical solve on the original CPU. We also inspect the $n=32$ modal versus $n=64$ nodal cross-check and retain the earlier failed nodal attempts.
#
# For row index $i$ and column $j$, the band-storage array contains $R_{ij}$ at position $(8+i-j,j)$. We can therefore remove the original first row and later evaluate its complex residual without ever expanding a dense matrix.

# %%
from modal.modal import band
from scipy.linalg import solve_banded
from scipy.optimize import root

def band_residual(z, spin, branch, nrad, nang):
    # Solve the angular eigenproblem classically for this trial z.
    separation = angular(z, spin, 0.4, -1, branch, nang)
    packed = band(z, spin, separation, nrad)
    lower, upper = 4, 8

    # Store only occupied columns of row zero before fixing its free amplitude.
    columns = np.arange(min(nrad, upper+1))
    first_row = packed[upper-columns, columns].copy()
    packed[upper-columns, columns] = 0
    packed[upper, 0] = 1
    rhs = np.zeros(nrad)
    rhs[0] = 1

    # The removed equation provides a scalar complex condition on z.
    y = solve_banded((lower, upper), packed, rhs)
    return first_row @ y[columns]

def classical_root(z_guess, spin, branch):
    # Convert the scalar complex condition to two coupled real equations.
    def objective(point):
        value = band_residual(complex(*point), spin, branch, 8, 4)
        return value.real, value.imag
    solution = root(objective, [z_guess.real, z_guess.imag], tol=1e-10)
    return complex(*solution.x), solution.success

# Use identical fixed initial guesses and score only after each solve.
fresh = []
for a, b in sorted(set(zip(transfer.spin, transfer.sign))):
    z, ok = classical_root(start('K', b)[0], a, b)
    lam = angular(z, a, q, -1, b, 4)
    Z, U = ref_new[a,b]
    dz, du = abs(z-Z)/abs(Z), abs(lam-U)/abs(U)
    right = abs(z-Z) <= abs(z-ref_new[a,-b][0])
    fresh.append((ok and right and max(dz,du)<=.001, dz, du))
fresh = np.array(fresh)

# Reuse archived times rather than substituting notebook startup or plot time.
cpu = read('classical.csv')
timed = cpu[cpu.n==8]
assert len(timed)==60 and len(fresh)==12
assert fresh[:,0].sum()==12
print(f'Fresh classical solves: {fresh[:,0].sum():.0f}/12 strict joint hits')
print(f'Maximum relative errors: z {fresh[:,1].max():.4g}, λ {fresh[:,2].max():.4g}')
print(f'Archive median time across 60 complete solves: {timed.ms.median():.2f} ms')

# The two formulations share the physics. Compare numerical resolution and root selection.
modal_refs = ref_table[ref_table.method=='modal']
print(f'Largest absolute difference in z, modal 32 vs nodal 64: {modal_refs.ref_diff.max():.3e}')
old = read('basis_roots.csv')
old = old[old.method=='nodal']
print('Earlier grid, nodal fixed starts, frequency-only 1% criterion')
print(old.groupby('n').agg(attempts=('spin','size'), converged=('ok','sum'), hits=('hit','sum')).to_string())

# %% [markdown]
# ## 13 · An external numerical table check
#
# Use Table 5, cases 1 and 2, of [Destounis, Cardoso and Hintz](https://arxiv.org/abs/2610.07142), taking the $s=-1$ values for $q=0.4$, $\ell=m=2$, $a=0.2$ and $0.6$. Classical continuation starts at zero spin and proceeds through eight points for each family. Compare with the printed values only after solving,
# $$
# \delta_z=|z_{64}-z_{\rm table}|,\qquad
# \delta_\lambda=|\lambda_{13}-\lambda_{\rm table}|.
# $$
# The table is rounded. The two calculations share the same separated equations. The $a=0.6$ comparison extends beyond the shot-based grid and says nothing about search performance at that spin.

# %%
from operators import knroot
# Follow each branch from its zero-spin seed without importing the printed target.
def continued_roots():
    values = {}
    for branch, guess in ((1,.38-.09j),(-1,.48-.095j)):
        # Advance by continuation, retaining the intermediate a = 0.55 point.
        for spin in (0., .1, .2, .3, .4, .5, .55, .6):
            guess, calls, ok, residual = knroot(spin, .4, -1, branch, 64, 13, .85, guess)
            assert ok
            values[spin,branch] = (guess, angular(guess, spin, .4, -1, branch, 13))
    return values

computed = continued_roots()
# Printed frequencies and angular constants come from the table cited above.
printed = {
    (.2, 1): (.409918268-.088613263j, 4.167148221+.017880575j),
    (.2,-1): (.515048591-.095571407j, -4.179676202-.012800451j),
    (.6, 1): (.5182791234-.0825427610j, 3.9370634668+.049552657j),
    (.6,-1): (.6267598372-.0878857714j, -4.0059969837-.0315888614j),
}
# Compare complex absolute distances, allowing for rounding in the source.
for key, values in printed.items():
    dz, du = abs(np.subtract(computed[key],values))
    print(f'a = {key[0]:.2f}, b = {key[1]:+d}    |Δz| = {dz:.3e}    |Δλ| = {du:.3e}')
    assert max(dz,du)<1e-9

# %% [markdown]
# ## Discussion · What changed, and what remains open?
#
# - **Resolution and overlap move separately.** Degree scaling widens the encoded offset signal on the fine grid, yet the least singular direction carries almost no input weight there. The weighted filter can respond to other components. The single-plane bound alone cannot predict a noisy search.
# - **The two branches respond differently.** Under the transfer policy, all gate savings come from gravity-led searches, which lose 15 primary hits. The electromagnetic-led searches gain 27 at unchanged cost. The pooled primary interval includes zero, leaving both superiority and equivalence unestablished. The strict improvement survives the simultaneous six-contrast check on this grid.
# - **Classical structure matters.** The modal projection allows a narrow-banded residual solve. All twelve small transfer cases already meet the 1% criterion classically. The logical gate estimate is a resource model and has no direct conversion into elapsed CPU time.
# - **No quantum advantage has been established.** This implementation faces a conditional resolution barrier for fixed-contrast filters under the stated assumptions. The tests do not rule out other observables, encoders or preconditioners. The measurements are simulations. The table check concerns separated numerical equations only. No detector strain, coupled two-dimensional field solve or physical quantum processor entered this work.
#
# ### Further reading and replication
#
# See the [study and accompanying paper](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/) for the full argument and prior work. The archive contains the raw click counts, fixed seeds, circuits, classical timings, test scripts and underlying equations. For a held-out test of a future method, choose new physical settings before tuning the representation or shot schedule.
#
# - [Destounis, Cardoso and Hintz, separated Kerr–Newman equations](https://arxiv.org/abs/2610.07142)
# - [Olver and Townsend, ultraspherical spectral methods](https://doi.org/10.1137/120865458)
# - [Yoder, Low and Chuang, fixed-point polynomial search](https://doi.org/10.1103/PhysRevLett.113.210501)
