# %% [markdown]
# # A particle in Kerr spacetime
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../../README.md) · [Notebook](Kerr-VQE.ipynb) · [Python source](Kerr-VQE.py) · [Environment](../../requirements.txt)
#
#
# *Annotated teaching edition · 17 December 2026 · AGPL-3.0-only. This edition adds code comments, local checks and a script equivalent to the notebook.*
# ### Çağıl Benibol · University of Cologne · 2026
#
# [Interactive guide](https://tihulu.github.io/400-Project-METU/2026/) · [Paper](https://github.com/Tihulu/400-Project-METU/blob/main/2026/kerr/paper/Kerr-VQE.pdf) · [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/2026/kerr/Kerr-VQE.tr.ipynb)
#
# **Can an optimizer find the right answer to the wrong question?** I put a test particle between two reflecting walls. I first compute its lowest energy using every radial site, then restrict the trial states to four modes. Only then do I ask a quantum circuit to find the best combination of those modes.
#
# The first twelve sections reproduce the paper. Sections 13–15 examine the distinction between particle energy, wave flux and astronomical observations. The notebook runs locally with Python 3.12. Use the shared project environment. By default the code leaves the published tables and figures untouched.
#
# ## 1 · What is being measured?
#
# I use the equator and model units $G=c=M=\mu=\hbar=1$. The black hole mass $M$ and spin $a=J/M^2$ stay fixed during a run. The particle has mass $\mu$, angular momentum $L=p_\phi$ and radial momentum $p_r$. The conserved energy $E=-p_t$ refers to the clock at infinity. The outer horizon $r_+=1+\sqrt{1-a^2}$ lies inside the wall at $r=4$. The second wall is at $r=16$.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "2026/kerr").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "2026/kerr"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Step 01 · Choose a 16-site radial grid, a = 0.9 and L = 3 in geometric units. Record library
# versions.
from pathlib import Path
from itertools import product
import csv, math
import numpy as np
import scipy, matplotlib, qiskit, qiskit_aer
import matplotlib.pyplot as plt
from scipy.optimize import minimize, brentq
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, Statevector, SparsePauliOp
from qiskit_aer import AerSimulator

# Keep exports optional and separate from the archived CSV and figure directories.
SAVE = False


def write_table(name, rows):
    if SAVE:
        Path("walkthrough-output/kerr-results").mkdir(parents=True, exist_ok=True)
        with open(
            f"walkthrough-output/kerr-results/{name}.csv", "w", newline="", encoding="utf-8"
        ) as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


def show_plot(fig, name):
    fig.tight_layout()
    if SAVE:
        Path("walkthrough-output/kerr-figures").mkdir(parents=True, exist_ok=True)
        fig.savefig(f"walkthrough-output/kerr-figures/{name}.pdf", bbox_inches="tight")
    plt.show()


blue, rust, teal = "#205582", "#be501f", "#008370"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "font.size": 10.5,
        "figure.dpi": 125,
        "pdf.fonttype": 42,
        "axes.labelcolor": "#213142",
    }
)
np.set_printoptions(precision=7, suppress=True, linewidth=90)
# Both reflecting walls must be outside the outer horizon so the stationary radial operator
# applies.
a, L, N = 0.9, 3, 16
print(
    "NumPy, SciPy, Qiskit, Aer",
    np.__version__,
    scipy.__version__,
    qiskit.__version__,
    qiskit_aer.__version__,
)
print(f"Outer horizon = {1+np.sqrt(1-a*a):.6f} M, inner wall = 4 M")

# %% [markdown]
# ## 2 · Derive the Hamiltonian
#
# At the equator, define the lapse $\alpha$, frame angular velocity $\omega_d$ and azimuthal metric component $g_{\phi\phi}$.
#
# $$
# \Delta=r^2-2r+a^2,\qquad A=(r^2+a^2)^2-a^2\Delta,
# \qquad \alpha^2=\frac{r^2\Delta}{A},\quad
# \omega_d=\frac{2ar}{A},\quad g_{\phi\phi}=\frac{A}{r^2}.
# $$
#
# The line element in Boyer–Lindquist coordinates is
#
# $$ds^2=-\alpha^2dt^2+\frac{r^2}{\Delta}dr^2+g_{\phi\phi}(d\phi-\omega_d\,dt)^2.$$
#
# Invert the time and angular part of the metric, then insert $p_t=-E$ and $p_\phi=L$ into $g^{ij}p_i p_j=-\mu^2$. The terms involving $E$ form a square.
#
# $$-\frac{(E-\omega_d L)^2}{\alpha^2}+\frac{\Delta}{r^2}p_r^2+\frac{L^2}{g_{\phi\phi}}=-\mu^2.$$
#
# Future-directed motion selects the positive root outside the horizon.
#
# $$\boxed{H_t=\omega_d L+\sqrt{V+B p_r^2}},\qquad
# V=\frac{r^2\Delta}{A}\left(\mu^2+\frac{r^2 L^2}{A}\right),\quad B=\frac{\Delta^2}{A}.$$
#
# I check its sign at $r=6$, $p_r=0.2$ by solving the original metric system directly.

# %%
# Step 02 · Compute the local lapse, angular shift and radial kinetic coefficient at the equator.
def geometry(r, a, L, mu=1.0):
    delta = r * r - 2 * r + a * a
    A = (r * r + a * a) ** 2 - a * a * delta
    alpha2, omega, gpp = r * r * delta / A, 2 * a * r / A, A / r**2
    # Separate the mass and azimuthal contributions from the term proportional to the squared
    # radial momentum.
    V = alpha2 * (mu**2 + L**2 / gpp)
    B = delta**2 / A
    return omega, V, B, alpha2, gpp, delta


r0, pr = 6.0, 0.2
w, V, B, alpha2, gpp, delta = geometry(r0, a, L)
E = w * L + np.sqrt(V + B * pr**2)
# Use the inverse of the covariant metric to verify the positive-energy branch of the mass shell
# independently.
g = np.array(
    [[-alpha2 + w * w * gpp, 0, -w * gpp], [0, r0 * r0 / delta, 0], [-w * gpp, 0, gpp]]
)
p = np.array([-E, pr, L])
control = p @ np.linalg.solve(g, p)
print(f"ωL = {w*L:.8f}, root = {E-w*L:.8f}, E = {E:.8f}")
print(f"Mass shell = {control:.12f}")
assert abs(control + 1) < 1e-12

# %% [markdown]
# ### Where does the kinetic factor of one half enter?
#
# In flat space at small momentum $\sqrt{\mu^2+p^2}-\mu=p^2/(2\mu)+O(p^4)$. Here I keep the entire square root. Later, the factor $1/4$ comes from a matrix trace.

# %%
# Step 03 · Recover the nonrelativistic kinetic factor by decreasing the momentum.
for momentum in (0.2, 0.02, 0.002):
    # Rationalizing √(1+p²) − 1 avoids subtracting nearly equal floating-point numbers.
    kinetic = momentum**2 / (np.sqrt(1 + momentum**2) + 1)
    print(f"p = {momentum:.3f}   (E−1)/p² = {kinetic/momentum**2:.8f}")

# %% [markdown]
# ## 3 · Build the radial grid
#
# The wave function vanishes at the walls. With $N$ interior points, $h=12/(N+1)$ and $r_j=4+jh$. I use the flat measure $dr$ and a symmetric ordering of the kinetic term.
#
# $$B p_r^2 \ \longrightarrow\ -\partial_r(B\partial_r),\qquad
# K=V-\partial_r(B\partial_r).$$
#
# Evaluate $B$ between sites, multiply it by the slope across each interval and subtract the two fluxes.
#
# $$(Ku)_j=V_j u_j-\frac{B_{j+1/2}(u_{j+1}-u_j)-B_{j-1/2}(u_j-u_{j-1})}{h^2}.$$
#
# The ordering and the walls are model choices. Here `ell` carries the signed particle momentum $L$. In the later wave calculation $\ell$ denotes the angular mode.

# %%
# Step 04 · Apply a symmetric flux stencil between two fixed walls at r/M = 4 and 16.
def grid(n, spin, ell):
    assert 0 <= spin < 1 and n >= 4
    h = 12 / (n + 1)
    r = 4 + h * np.arange(1, n + 1)
    # The kinetic coefficient is a flux coefficient on faces. The scalar potential lives at
    # interior grid sites.
    midpoints = 4 + h * (np.arange(n + 1) + 0.5)
    w, V = geometry(r, spin, ell)[:2]
    b = geometry(midpoints, spin, ell)[2] / h**2
    # Each face contributes to both adjacent diagonal entries and couples its two neighbours.
    K = np.diag(V + b[:-1] + b[1:]) - np.diag(b[1:-1], 1) - np.diag(b[1:-1], -1)
    return r, w, K


r, w, K = grid(N, a, L)
print("First four sites", r[:4])
print("Top left of K")
print(K[:4, :4])
assert np.allclose(K, K.T) and np.linalg.eigvalsh(K)[0] > 0

# %% [markdown]
# ## 4 · Take the positive matrix square root
#
# First write $K=Q\,\mathrm{diag}(\lambda_j)Q^T$. Take the square roots of its eigenvalues, then transform back.
#
# $$R=Q\,\mathrm{diag}(\sqrt{\lambda_j})Q^T,\quad R^2=K,\qquad
# H_N=L\,\mathrm{diag}(\omega_d)+R.$$
#
# I verify $R^2=K$. The reference $E_N=\lambda_{\min}(H_N)$ is exact for this finite grid.

# %%
# Step 05 · Construct the positive square root of the radial matrix from its eigenpairs.
def box(n, spin, ell):
    r, w, K = grid(n, spin, ell)
    d, Q = np.linalg.eigh(K)
    assert d[0] > 0
    # Scale the columns of Q by the square roots of the positive eigenvalues, then transform
    # back.
    R = (Q * np.sqrt(d)) @ Q.T
    return r, np.diag(ell * w) + R


r, H = box(N, a, L)
R = H - np.diag(L * w)
# Only after adding frame dragging does the lowest eigenvalue give the grid reference energy.
EN, U = np.linalg.eigh(H)
Egrid = EN[0]
print("Matrix shape", H.shape)
print(f"Maximum |R²−K| = {np.max(abs(R@R-K)):.2e}")
print("Four lowest energies", EN[:4])
assert np.max(abs(R @ R - K)) < 1e-12

# %% [markdown]
# ## 5 · Keep four sine waves
#
# I use a sine basis because each mode vanishes at the walls. I keep four columns.
#
# $$ S_{jk}=\sqrt{\frac{2}{N+1}}\sin\frac{jk\pi}{N+1},\quad
# k=1,2,3,4,\quad S^TS=I_4,\quad H_{\rm red}=S^TH_NS.$$
#
# A trial vector $c$ maps to the normalized spatial state $Sc$. Minimizing over fewer states gives $E_{\rm red}\ge E_N$. In order, the four modes map to $00,01,10,11$. The original sixteen sites would need four qubits for their labels. The variational circuit below needs only two. The square root is computed before projection.

# %%
# Step 06 · Project the full operator onto four normalized sine modes that obey the wall
# conditions.
def sine(n, m):
    assert 1 <= m <= n
    jk = np.outer(np.arange(1, n + 1), np.arange(1, m + 1))
    return np.sqrt(2 / (n + 1)) * np.sin(np.pi * jk / (n + 1))


S = sine(N, 4)
# The Ritz principle makes the projected minimum an upper bound on the full-grid minimum.
Hred = S.T @ H @ S
er, C = np.linalg.eigh(Hred)
Ered = er[0]
print("H_red")
print(Hred)
print(f"E_N = {Egrid:.10f}, E_red = {Ered:.10f}, gap = {Ered-Egrid:.4e}")
assert np.max(abs(S.T @ S - np.eye(4))) < 1e-12 and Ered >= Egrid - 1e-12
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.9))
for j, col in enumerate([blue, rust, teal, "#7259a1"]):
    ax[0].plot(np.r_[4, r, 16], np.r_[0, S[:, j], 0], ".-", color=col, label=f"k={j+1}")
ax[0].set(xlabel="Radius  r / M", ylabel="Amplitude", title="A   Retained sine modes")
ax[0].legend(ncol=2, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.42))
for ell, col in [(3, blue), (-3, rust)]:
    _, H1 = box(N, a, ell)
    u = np.linalg.eigh(H1)[1][:, 0]
    # Map the reduced state back to the original sites before comparing probability
    # densities.
    v = S @ np.linalg.eigh(S.T @ H1 @ S)[1][:, 0]
    ax[1].plot(r, u**2, "o-", ms=3, color=col, label=f"L={ell:+d}  grid")
    ax[1].plot(r, v**2, "--", color=col, label=f"L={ell:+d}  4 modes")
    print(f"L = {ell:+d}   ⟨r⟩ = {r@u**2:.4f}")
ax[1].set(
    xlabel="Radius  r / M", ylabel="Probability per site", title="B   Ground state at a = 0.9"
)
ax[1].legend(ncol=2, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.42))
show_plot(fig, "modes")

# %% [markdown]
# ## 6 · Compute the Pauli coefficients
#
# A single qubit has four basis matrices.
#
# $$I=\begin{pmatrix}1&0\\0&1\end{pmatrix},\
# X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\
# Y=\begin{pmatrix}0&-i\\ i&0\end{pmatrix},\
# Z=\begin{pmatrix}1&0\\0&-1\end{pmatrix}.$$
#
# Their pairwise tensor products span the two-qubit operators. For example $IZ=I\otimes Z=\mathrm{diag}(1,-1,1,-1)$. The right symbol acts on qubit zero. In $H_{\rm red}=\sum_Q c_Q Q$, multiply by $P^\dagger$ and take a trace. Orthogonality $\mathrm{Tr}(P^\dagger Q)=4\delta_{PQ}$ leaves one coefficient.
#
# $$\boxed{c_P=\frac{\mathrm{Tr}(P^\dagger H_{\rm red})}{2^n}},\quad n=2.$$
#
# For the first check use zero-based diagonal indices.
#
# $$c_{IZ}=(H_{00}-H_{11}+H_{22}-H_{33})/4.$$

# %%
# Step 07 · Construct every two-qubit Pauli word and work out IZ by hand.
tek = {
    "I": np.eye(2),
    "X": np.array([[0, 1], [1, 0]]),
    "Y": np.array([[0, -1j], [1j, 0]]),
    "Z": np.diag([1, -1]),
}
P = {i + j: np.kron(tek[i], tek[j]) for i, j in product(tek, repeat=2)}
# IZ alternates the sign of consecutive diagonal entries. The trace normalization is four.
manual = (Hred[0, 0] - Hred[1, 1] + Hred[2, 2] - Hred[3, 3]) / 4
print("IZ matrix")
print(P["IZ"])
print(f"({Hred[0,0]:.7f} − {Hred[1,1]:.7f} + {Hred[2,2]:.7f} − {Hred[3,3]:.7f}) / 4")
print(f"By hand {manual:.10f}, by trace {np.trace(P['IZ']@Hred)/4:.10f}")

# %% [markdown]
# ### Which products survive?
#
# The six products with one $Y$ are imaginary and antisymmetric, so their traces against this real symmetric matrix vanish. $YY$ can survive. I compare the reconstruction with $H_{\rm red}$ entry by entry and also check Qiskit's decomposition.

# %%
# Step 08 · Compute the Hilbert–Schmidt coefficients and remove terms at roundoff scale.
def decompose(Hred):
    exact = {s: np.trace(p.conj().T @ Hred) / 4 for s, p in P.items()}
    assert max(abs(c.imag) for c in exact.values()) < 1e-12
    return {s: float(c.real) for s, c in exact.items() if abs(c) > 1e-14}


coefficients = decompose(Hred)
# Compare the explicit reconstruction against both the dense projection and Qiskit.
reconstructed = sum(c * P[s] for s, c in coefficients.items())
op = SparsePauliOp.from_operator(Operator(Hred), atol=1e-14, rtol=0.0)
for s, c in coefficients.items():
    print(f"{s}   {c:+.10f}")
print(f"Reconstruction error = {np.max(abs(reconstructed-Hred)):.3e}")
assert abs(manual - coefficients["IZ"]) < 1e-14
assert np.max(abs(reconstructed - Hred)) < 1e-12 and np.max(abs(op.to_matrix() - Hred)) < 1e-12
write_table("pauli", [dict(P=s, c=c) for s, c in coefficients.items()])

# %% [markdown]
# ## 7 · Prepare four amplitudes
#
# The first rotation and controlled X prepare $\cos(\theta_0/2)|00\rangle+\sin(\theta_0/2)|11\rangle$. Two local rotations then change the basis on each qubit.
#
# $$|\psi\rangle=[R_y(\theta_1)\otimes R_y(\theta_2)]\,\mathrm{CX}_{0\to1}
# [I\otimes R_y(\theta_0)]|00\rangle.$$
#
# A singular value decomposition of a real two-by-two amplitude matrix gives two rotations and a pair of signed weights. This circuit can represent the real ground state. I compare the short amplitude calculation with Qiskit.

# %%
# Step 09 · Prepare a two-qubit real trial state with three angles.
def circuit(t):
    qc = QuantumCircuit(2)
    qc.ry(float(t[0]), 0)
    # The first rotation sets Schmidt weights. Entangle the bits before rotating the local
    # bases.
    qc.cx(0, 1)
    qc.ry(float(t[1]), 1)
    qc.ry(float(t[2]), 0)
    return qc


def amplitudes(t):
    x, y, z = np.asarray(t) / 2

    def rot(s):
        return np.array([[np.cos(s), -np.sin(s)], [np.sin(s), np.cos(s)]])

    # Flatten the coefficient matrix in the same q₁,q₀ order as the simulator.
    return (rot(y) @ np.diag([np.cos(x), np.sin(x)]) @ rot(z).T).ravel()


example = [0.3, -0.4, 0.8]
print(circuit(example).draw(output="text"))
psi = Statevector.from_instruction(circuit(example))
print("Amplitudes", psi.data.real)
assert np.allclose(psi.data, amplitudes(example))

# %% [markdown]
# ## 8 · Evaluate the objective
#
# The circuit proposes a state. I add the weighted Pauli expectations to obtain its energy.
#
# $$E(\theta)=\langle\psi|H_{\rm red}|\psi\rangle
# =\sum_P c_P\langle P\rangle_\theta,\qquad
# \langle P\rangle_\theta=\langle\psi|P|\psi\rangle.$$
#
# The identity always contributes $c_{II}$ and requires no shots.

# %%
# Step 10 · Add the Pauli contributions for one trial state.
total = 0.0
print("P       ⟨P⟩          c_P ⟨P⟩")
for s, c in coefficients.items():
    # Multiply by the coefficient only after evaluating the dimensionless expectation of each
    # Pauli word.
    mean = psi.expectation_value(Operator(P[s])).real
    total += c * mean
    print(f"{s}   {mean:+.7f}   {c*mean:+.9f}")
print(f"Total = {total:.10f}, Qiskit = {psi.expectation_value(op).real:.10f}")
assert abs(total - psi.expectation_value(op).real) < 1e-12

# %% [markdown]
# ### Rotosolve and SLSQP
#
# Each angle occurs once. If one angle changes by $x$, the cost is $C+D\cos x+F\sin x$. I call the energies at $0,+\pi/2,-\pi/2$ shifts $z,p,m$.
#
# $$D=z-(p+m)/2,\quad F=(p-m)/2,\quad
# x_{\min}=\mathrm{atan2}(m-p,p+m-2z).$$
#
# Rotosolve visits angles $2,1,0$ for twelve sweeps, using 108 calls. SLSQP starts at the same zero vector, estimates derivatives by finite differences and uses its own stopping rule. Neither solver sees the reference eigenvalue. I evaluate the returned angles with a state vector and the Pauli sum.

# %%
# Step 11 · Compare coordinate-wise sinusoidal minimization with SLSQP using the same initial
# angles.
def rotosolve(energy, start, sweeps):
    t = np.array(start, dtype=float)
    for _ in range(sweeps):
        for j in (2, 1, 0):
            step = np.eye(3)[j] * np.pi / 2
            # Sample one angle at its centre and ±π/2. Their differences determine
            # the sine and cosine components.
            z, p, m = energy(t), energy(t + step), energy(t - step)
            t[j] += np.arctan2(m - p, p + m - 2 * z)
    return t


def ideal(Hred, method):
    values = []

    def energy(t):
        v = amplitudes(t)
        values.append(float(v @ Hred @ v))
        return values[-1]

    t0 = np.zeros(3)
    if method == "Rotosolve":
        t = rotosolve(energy, t0, 12)
    elif method == "SLSQP":
        res = minimize(energy, t0, method="SLSQP", options={"ftol": 1e-13, "maxiter": 80})
        if not res.success:
            raise RuntimeError(res.message)
        t = res.x
    else:
        raise ValueError(method)
    # Validate the optimized amplitudes and energy with an independently assembled circuit.
    h_op = SparsePauliOp.from_operator(Operator(Hred), atol=1e-14, rtol=0.0)
    sv = Statevector.from_instruction(circuit(t))
    E = sv.expectation_value(h_op).real
    assert abs(E - amplitudes(t) @ Hred @ amplitudes(t)) < 1e-12
    return t, E, np.array(values)


methods = ["Rotosolve", "SLSQP"]
for method in methods:
    t, Ev, sequence = ideal(Hred, method)
    print(f"{method:10}  E = {Ev:.12f}   calls = {len(sequence)}   gap = {Ev-Ered:+.2e}")
    print("Angles (rad)", t)
tstar = ideal(Hred, "Rotosolve")[0]
print(f"Ground-state fidelity = {abs(C[:,0]@amplitudes(tstar))**2:.12f}")

# %% [markdown]
# ## 9 · Separate projection from optimization
#
# $$E_{\rm VQE}-E_N=
# \underbrace{E_{\rm red}-E_N}_{\text{projection}}+
# \underbrace{E_{\rm VQE}-E_{\rm red}}_{\text{optimization}}.$$
#
# I use $N=8,16,32,64$ sites, six spins, both signs of $L$ and two optimizers. All 96 runs use **two active qubits**.

# %%
# Step 12 · Cross four spatial resolutions with six spins, both momentum signs and both
# optimizers.
spins = [0, 0.25, 0.5, 0.75, 0.9, 0.99]
scan = []
for q, spin, ell in product((3, 4, 5, 6), spins, (-3, 3)):
    n = 2**q
    _, Hn = box(n, spin, ell)
    Sn = sine(n, 4)
    An = Sn.T @ Hn @ Sn
    # The two exact minima measure truncation bias before any optimization error enters.
    eg, ep = np.linalg.eigvalsh(Hn)[0], np.linalg.eigvalsh(An)[0]
    for method in methods:
        angles, ev, trace = ideal(An, method)
        # Store the full grid size separately from the two active qubits used for each
        # optimization.
        scan.append(
            dict(
                q=q,
                active=2,
                spin=spin,
                L=ell,
                method=method,
                grid=eg,
                projected=ep,
                vqe=ev,
                basis_gap=ep - eg,
                optimization_gap=ev - ep,
                calls=len(trace),
                t0=angles[0],
                t1=angles[1],
                t2=angles[2],
            )
        )
write_table("scan", scan)
print("Number of runs", len(scan))
for method in methods:
    group = [x for x in scan if x["method"] == method]
    print(
        method,
        "median calls",
        np.median([x["calls"] for x in group]),
        "max |optimization gap|",
        f"{max(abs(x['optimization_gap']) for x in group):.2e}",
    )
axis = np.array([x["basis_gap"] for x in scan])
print(f"Projection gap {axis.min():.3e} to {axis.max():.3e}")
assert (
    len(scan) == 96
    and axis.min() > 0
    and max(abs(x["optimization_gap"]) for x in scan) < 1e-10
)

# %% [markdown]
# ### Why does the direction matter?
#
# The scalar $V$ and the coefficient $B$ are unchanged when $L$ reverses. Only frame dragging contributes to the difference.
#
# $$H_N(+3)-H_N(-3)=6\,\mathrm{diag}(\omega_d).$$
#
# The curves should coincide at zero spin. This comparison fixes $|L|$ and the walls. It does not impose a circular orbit.

# %%
# Step 13 · Compare energies and projection gaps at fixed N across the six spins.
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.55))
for ell, col in [(3, blue), (-3, rust)]:
    gr = [x for x in scan if x["q"] == 4 and x["L"] == ell and x["method"] == "Rotosolve"]
    ax[0].plot(spins, [x["grid"] for x in gr], color=col, label=f"Grid, L={ell:+d}")
    ax[0].plot(
        spins,
        [x["vqe"] for x in gr],
        "o",
        ms=5,
        color=col,
        mfc="white",
        label=f"VQE, L={ell:+d}",
    )
    ax[1].semilogy(
        spins, [x["basis_gap"] for x in gr], "o-", ms=4, color=col, label=f"L={ell:+d}"
    )
ax[0].set(xlabel="Spin  a", ylabel="Energy", title="A   Full grid and two-qubit VQE")
ax[1].set(xlabel="Spin  a", ylabel="Energy difference", title="B   Four-mode projection error")
for b in ax:
    b.legend(fontsize=8, loc="best")
    b.grid(axis="y", alpha=0.22)
ax[1].set_yticks(
    [2e-5, 5e-5, 1e-4, 2e-4, 5e-4, 1e-3],
    labels=["0.00002", "0.00005", "0.0001", "0.0002", "0.0005", "0.001"],
)
show_plot(fig, "spin")
for spin in spins:
    # Reversing L cancels every even term. The remaining matrix is exactly 6 times the local
    # angular velocity.
    Hp, Hm = (box(N, spin, j)[1] for j in (3, -3))
    assert np.max(abs(Hp - Hm - 6 * np.diag(geometry(r, spin, 3)[0]))) < 1e-12
print("Frame dragging checked for all six spins.")

# %% [markdown]
# ## 10 · Add sites or add modes?
#
# $N$ controls spatial resolution. The number of retained modes $m$ controls the variational space. At fixed $N$, nested subspaces imply $E_{m+1}\le E_m$. Direct diagonalization isolates this effect.

# %%
# Step 14 · Refine the radial grid and the retained basis independently.
study = []
for n, ell in product((8, 16, 32, 64, 128, 256, 512), (3, -3)):
    _, Hn = box(n, a, ell)
    eg = np.linalg.eigvalsh(Hn)[0]
    previous = np.inf
    for m in (1, 2, 4, 8, 16):
        if m > n:
            continue
        Sn = sine(n, m)
        em = np.linalg.eigvalsh(Sn.T @ Hn @ Sn)[0]
        # Every larger sine space contains the preceding one, so its minimum can only
        # fall up to numerical noise.
        assert eg - 2e-12 <= em <= previous + 2e-12
        if n == m:
            assert abs(em - eg) < 2e-12
        previous = em
        study.append(dict(N=n, L=ell, m=m, grid=eg, ritz=em, gap=em - eg))
write_table("basis", study)
print("  N    L       E_grid       Δ(4 modes)      Δ(8 modes)")
for x in study:
    if x["m"] == 4:
        y = next(z for z in study if z["N"] == x["N"] and z["L"] == x["L"] and z["m"] == 8)
        print(f"{x['N']:3}   {x['L']:+}    {x['grid']:.9f}    {x['gap']:.5e}   {y['gap']:.5e}")

# %% [markdown]
# For $N=16$ and $L=-3$ the projection error falls from $7.92\times10^{-4}$ with four modes to $6.64\times10^{-5}$ with eight. Resolving the state closer to the inner wall requires more spatial detail.

# %% [markdown]
# ## 11 · Which bits enter the measurement?
#
# Measure $Z$ directly. Apply a Hadamard before measuring $X$. For $Y$, apply $S^\dagger$ then a Hadamard. Each occupied bit under a nonidentity operator contributes a factor of $-1$.
#
# $XX$ also yields $XI,IX$. Similarly $ZZ$ yields $ZI,IZ$. The remaining settings are $XZ,ZX,YY$. One outcome $v_g(b)$ per group preserves the covariance between terms obtained from the same bits.
#
# $$v_g(b)=\sum_{P\in g} c_P(-1)^{\sum_{j:P_j\ne I}b_j},\qquad
# \widehat E=c_{II}+\sum_g\sum_{b=0}^3 \frac{n_g(b)}{n_g}v_g(b).$$
#
# For a fixed ideal solution I run the five Qiskit Aer circuits with 4,096 shots each.

# %%
# Step 15 · Group compatible Pauli terms so one bit-string histogram supplies several
# observables.
groups = {
    "XX": ["XI", "IX", "XX"],
    "ZZ": ["ZI", "IZ", "ZZ"],
    "XZ": ["XZ"],
    "ZX": ["ZX"],
    "YY": ["YY"],
}


def rotation(axis):
    qc = QuantumCircuit(2)
    # Reverse the word to address Qiskit qubit zero first. Apply S† before H for a Y
    # measurement.
    for j, letter in enumerate(axis[::-1]):
        if letter == "Y":
            qc.sdg(j)
        if letter != "Z":
            qc.h(j)
    return qc


def measurement_matrix(Hred):
    c = decompose(Hred)
    v = np.zeros((5, 4))
    for g, terms in enumerate(groups.values()):
        for s in terms:
            # Count set bits only under the supported letters. Odd parity contributes
            # −1 and even parity +1.
            mask = int("".join("0" if x == "I" else "1" for x in s), 2)
            v[g] += c.get(s, 0) * np.array(
                [(-1) ** ((b & mask).bit_count()) for b in range(4)]
            )
    return c["II"], v


rot = np.array([Operator(rotation(b)).data for b in groups])


def probabilities(t):
    p = abs(rot @ amplitudes(t)) ** 2
    return p / p.sum(axis=1, keepdims=True)


c0, v = measurement_matrix(Hred)
pstar = probabilities(tstar)
assert abs(c0 + (v * pstar).sum() - Ered) < 1e-11
circuits = []
for axis in groups:
    qc = circuit(tstar).compose(rotation(axis))
    qc.measure_all()
    circuits.append(qc)
shots = 4096
# Simulate five separate settings in Aer. Each receives the full per-setting budget.
job = AerSimulator(max_parallel_threads=1).run(circuits, shots=shots, seed_simulator=400)
result = job.result()
readout = []
print("Basis    00     01     10     11     contribution")
for g, axis in enumerate(groups):
    counts = result.get_counts(g)
    n = np.array([counts.get(f"{b:02b}", 0) for b in range(4)])
    assert sum(n) == shots
    readout.append(
        dict(basis=axis, n00=n[0], n01=n[1], n10=n[2], n11=n[3], term=n @ v[g] / shots)
    )
    print(axis, " ".join(f"{x:6d}" for x in n), f"  {n@v[g]/shots:+.7f}")
write_table("aer", readout)
Eaer = c0 + sum(x["term"] for x in readout)
# Compute the variance of the joint score in each setting to retain covariance between terms.
std = np.sqrt(np.sum(pstar * (v - (pstar * v).sum(1, keepdims=True)) ** 2) / shots)
print(
    f"Total {5*shots} shots, Aer = {Eaer:.8f}, ideal = {Ered:.8f}, predicted std = {std:.6f}"
)

# %% [markdown]
# ## 12 · Allocate a fixed budget
#
# I transfer the question from the earlier shell experiment to the Kerr matrix. At $N=16$, $a=0.9$, $L=\pm3$, each call has 2,048 shots.
#
# $$\mathrm{Var}(\widehat E\mid n_g)=\sum_g\frac{\sigma_g^2}{n_g},\qquad
# n_g\propto \sigma_g,\quad \sigma_g^2=\sum_b p_g(b)(v_g(b)-\bar v_g)^2.$$
#
# 1. **Equal** splits shots as evenly as possible.
# 2. **Range** uses weights $\max v_g-\min v_g$.
# 3. **Adaptive** spends 24 pilot shots per group to estimate the standard deviation. Smoothing gives $\tilde p_b=(n_b+1/2)/26$. I allocate the 1,928 remaining shots in proportion to these spreads. Only fresh counts contribute to energy.
#
# Every group receives at least two fresh shots. I round the remaining shares by largest remainder. The training loop draws multinomial counts from ideal circuit probabilities.

# %%
# Step 16 · Compare three rules that distribute the same 2,048 shots across five settings.
plans = ["uniform", "range", "adaptive"]


def allocate(total, weight):
    assert total >= 10
    w = np.asarray(weight, dtype=float)
    if w.sum() == 0:
        w = np.ones(5)
    share = (total - 10) * w / w.sum()
    n = np.floor(share).astype(int) + 2
    # Use largest remainders after the two-shot minimum so the budget is spent exactly.
    order = np.argsort(-(share - np.floor(share)), kind="stable")
    n[order[: total - n.sum()]] += 1
    assert n.sum() == total and min(n) >= 2
    return n


def sample(t, base, v, plan, rng, budget=2048):
    p = probabilities(t)
    cost = 0
    if plan == "adaptive":
        pilot = np.array([rng.multinomial(24, row) for row in p])
        cost = int(pilot.sum())
        # Half a pseudo-count per outcome stabilizes variance estimates from the 24-shot
        # pilots.
        pt = (pilot + 0.5) / 26
        mean = (pt * v).sum(1, keepdims=True)
        w = np.sqrt((pt * (v - mean) ** 2).sum(1))
    elif plan == "range":
        w = np.ptp(v, axis=1)
    else:
        assert plan == "uniform"
        w = np.ones(5)
    # Charge pilot shots against the budget, then draw fresh counts for the final estimate.
    n = allocate(budget - cost, w)
    e = base + sum(rng.multinomial(int(ng), pg) @ vg / ng for ng, pg, vg in zip(n, p, v))
    return e, n, cost


for plan in plans:
    e, n, cost = sample(tstar, c0, v, plan, np.random.default_rng(2026))
    print(f"{plan:10}  pilot = {cost:3d}  new = {n}  total = {cost+sum(n)}")

# %% [markdown]
# ### Train, then read out independently
#
# I reuse the same 32 starting triples drawn uniformly from $[-0.5,0.5]^3$ radians. The sampling streams are independent. Three Rotosolve sweeps need 27 calls, followed by one independent readout. Each fit therefore uses $28\times2048=57\,344$ shots.
#
# $$\widehat E-E_N=(E_{\rm red}-E_N)+
# (\langle H_{\rm red}\rangle_{\hat\theta}-E_{\rm red})+
# (\widehat E-\langle H_{\rm red}\rangle_{\hat\theta}).$$
#
# Only the last term can be negative, apart from roundoff. For comparison I also perform three sweeps from the same starts with exact expectations.

# %%
# Step 17 · Reuse the same 32 starts across methods with independent random sampling streams.
starts = np.random.default_rng(2026).uniform(-0.5, 0.5, (32, 3))
trials = []
for ell in (-3, 3):
    _, Hn = box(16, 0.9, ell)
    An = S.T @ Hn @ S
    ep = np.linalg.eigvalsh(An)[0]
    base, vn = measurement_matrix(An)

    def exact(t):
        u = amplitudes(t)
        return u @ An @ u

    for j, first in enumerate(starts):
        control = exact(rotosolve(exact, first, 3)) - ep
        for k, plan in enumerate(plans):
            rng = np.random.default_rng([400, ell + 3, j, k])

            def read_energy(t):
                # Only finite counts reach the noisy optimizer. The exact cost is
                # reserved for a control and terminal scoring.
                return sample(t, base, vn, plan, rng)[0]

            t = rotosolve(read_energy, first, 3)
            # Three sweeps use 27 calls. Reserve call 28 for a fresh readout
            # independent of training.
            last = read_energy(t)
            actual = exact(t)
            sv = Statevector.from_instruction(circuit(t))
            assert abs(sv.expectation_value(Operator(An)).real - actual) < 1e-12
            trials.append(
                dict(
                    L=ell,
                    plan=plan,
                    start=j,
                    ref=ep,
                    control=control,
                    theta0=t[0],
                    theta1=t[1],
                    theta2=t[2],
                    exact=actual,
                    estimate=last,
                    training=actual - ep,
                    readout=last - actual,
                    shots=28 * 2048,
                )
            )
write_table("trials", trials)
print(len(trials), "training,", sum(x["shots"] for x in trials), "sampled shots")
assert len(trials) == 192 and min(x["training"] for x in trials) > -1e-12

# %% [markdown]
# ### Compare the plans
#
# I report the median training gap and $\mathrm{RMSE}=\sqrt{\sum_i(\widehat E_i-E_i)^2/32}$ for independent readout. Bars span the middle half of the training errors. I resample the starting indices together for 10,000 paired bootstrap replicates. A ratio above one favours adaptive allocation.

# %%
# Step 18 · Separate training bias from the root-mean-square error of the terminal readout.
def series(ell, plan, key):
    return np.array([x[key] for x in trials if x["L"] == ell and x["plan"] == plan])


# Resample matched starting indices together across methods so the bootstrap retains the pairing.
boot = np.random.default_rng(71).integers(0, 32, (10000, 32))
summary = []
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.05), sharex=True)
for b, ell in zip(ax, (3, -3)):
    adaptive_errors = series(ell, "adaptive", "training")
    print(
        f"L = {ell:+d}, three-sweep ideal median = {np.median(series(ell,'uniform','control')):.3e}"
    )
    for k, (plan, col) in enumerate(zip(plans, (blue, rust, teal))):
        x = series(ell, plan, "training")
        error = series(ell, plan, "readout")
        rmse = np.sqrt(np.mean(error**2))
        q1, med, q3 = np.quantile(x, [0.25, 0.5, 0.75])
        ratio = med / np.median(adaptive_errors)
        # Form the ratio again within each bootstrap replicate. The interval quantifies
        # variation across these starts.
        lo, hi = np.quantile(
            np.median(x[boot], 1) / np.median(adaptive_errors[boot], 1), [0.025, 0.975]
        )
        summary.append(
            dict(
                L=ell,
                method=plan,
                median=med,
                q1=q1,
                q3=q3,
                rmse=rmse,
                ratio=ratio,
                lo=lo,
                hi=hi,
            )
        )
        print(
            f"  {plan:10}  training {med:.4e}   readout {rmse:.4e}   ratio {ratio:.2f} [{lo:.2f}, {hi:.2f}]"
        )
        b.plot([1e6 * q1, 1e6 * q3], [k, k], lw=3, color=col)
        b.plot(1e6 * med, k, "o", ms=7, color=col, mec="white")
    b.set(
        xscale="log",
        yticks=[0, 1, 2],
        yticklabels=["Uniform", "Range", "Adaptive"],
        title=f"L = {ell:+d}",
        xlabel="Training error  (×10⁻⁶)",
        ylim=(2.65, -0.65),
    )
    b.set_xticks([25, 50, 100, 200], labels=["25", "50", "100", "200"])
    b.grid(axis="x", alpha=0.2, which="both")
write_table("summary", summary)
show_plot(fig, "shots")

# %% [markdown]
# At $L=+3$ the median error fell from $1.24\times10^{-4}$ to $3.53\times10^{-5}$. At $L=-3$ range had the smallest observed median. Its ratio to adaptive had a 95% interval spanning one, so I cannot confidently rank them. Readout RMSE exceeds the typical training error. I would reserve more shots for the final estimate.
#
# ### A separate shell benchmark
#
# The older shell uses $M=5$, $R_{\rm in}=2.2M$ and proper width 20. Here $d\ell=dR/\sqrt{1-2M/R}$ and $H=-\partial_\ell^2/2+M/(2R^3)$. I rebuild this reference and compare two saved local simulations with the FakeManilaV2 calibration model.

# %%
# Step 19 · Rebuild the earlier shell as a separate benchmark with equal proper-distance spacing.
def distance(R):
    return np.sqrt(R * (R - 10)) + 10 * np.arccosh(np.sqrt(R / 10))


# Invert the proper distance for every site. The saved readout means below belong to the earlier
# study.
Rk = np.array(
    [brentq(lambda R: distance(R) - distance(11) - 20 * j / 17, 11, 31) for j in range(1, 17)]
)
hk = 20 / 17
Hk = np.diag(1 / hk**2 + 5 / (2 * Rk**3)) - (np.eye(16, k=1) + np.eye(16, k=-1)) / (2 * hk**2)
Ek = np.linalg.eigvalsh(S.T @ Hk @ S)[0]
print(f"Shell grid = {np.linalg.eigvalsh(Hk)[0]:.10f}, four modes = {Ek:.10f}")
# Saved mean of 24 fixed-angle adaptive repetitions
for q, depth, budget, average in [
    (2, 12, 10240, 0.01541261065),
    (4, 378, 18432, 0.61362132765),
]:
    print(f"{q} qubits, depth {depth:3d}, {budget} shots, shell energy gap {average-Ek:.6f}")

# %% [markdown]
# The four-qubit circuit also implements the sine transformation using gates. Depths and budgets differ. There was no hardware submission.
#
# ## 13 · Remove the walls and scatter a wave
#
# For a massless scalar field with time and angular dependence $e^{-i\omega t+im\phi}$ I impose an ingoing wave at the horizon.
#
# $$\Omega_H=\frac{a}{2r_+},\quad k_H=\omega-m\Omega_H,\quad
# \mathcal R=\frac{F_{\rm geri}}{F_{\rm gelen}},\quad
# \mathcal T=\frac{F_H}{F_{\rm gelen}},\quad \mathcal R+\mathcal T=1.$$
#
# For $0<\omega<m\Omega_H$ the signed horizon flux can be negative. Define $D=r^2+a^2$, $dx/dr=D/\Delta$, $G_1=r\Delta/D^2$, $u=\sqrt{D}R$.
#
# $$u_{xx}+Q u=0,\qquad
# Q=\left(\omega-\frac{am}{D}\right)^2-\frac{\lambda\Delta}{D^2}-G_1^2-\frac{dG_1}{dx},\quad
# \lambda=A_{\ell m}(a\omega)+(a\omega)^2-2am\omega.$$
#
# The angular eigenvalue is oblate. I integrate outwards with $u=1$ and $u_x=-ik_H$ just outside the horizon. At the outer matching point the incident and reflected fluxes are $p|u\pm i u_x/p|^2/4$, with $p=\sqrt Q$.

# %%
# Step 20 · Test energy conservation and amplification for scalar scattering in the Kerr
# exterior.
from scipy.integrate import solve_ivp
from scipy.special import obl_cv, wrightomega


def scatter(a, w, ell=1, m=1, eps=1e-6, distance=165.0, tol=2e-10):
    # Integrate u and its x derivative with r as independent variable.
    if not (0 <= a < 1 and 0 < w and 0 <= ell and abs(m) <= ell):
        raise ValueError("invalid mode")
    rp = 1 + math.sqrt(1 - a * a)
    rm = 2 - rp
    # The horizon-frame frequency determines the sign of the transmitted flux.
    k = w - m * a / (2 * rp)
    lam = float(obl_cv(abs(m), ell, a * w)) + a * a * w * w - 2 * a * m * w

    def coeff(r):
        B = r * r + a * a
        D = (r - rp) * (r - rm)
        F = D / B
        G = r * D / B**2
        dG = (D + 2 * r * (r - 1)) / B**2 - 4 * r * r * D / B**3
        return F, (w - a * m / B) ** 2 - D * lam / B**2 - G * G - F * dG

    def rhs(r, y):
        f, Q = coeff(r)
        return y[1] / f, -Q * y[0] / f

    outer = max(350.0, distance / w)
    # Start with unit ingoing amplitude near the horizon and integrate to a finite wave zone.
    sol = solve_ivp(
        rhs,
        (rp + eps, outer),
        [1.0 + 0j, -1j * k],
        method="DOP853",
        rtol=tol,
        atol=tol * 0.01,
        t_eval=[outer],
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    u, du = sol.y[:, -1]
    p = math.sqrt(coeff(outer)[1])
    # Separate the asymptotic field and derivative into incoming and reflected fluxes.
    inc = p * abs(u + 1j * du / p) ** 2 / 4
    refl = p * abs(u - 1j * du / p) ** 2 / 4
    R, T = refl / inc, k / inc
    return dict(
        spin=a,
        w=w,
        ell=ell,
        m=m,
        lambda_radial=lam,
        kH=k,
        reflection=R,
        transmission=T,
        gain=R - 1,
        flux_error=abs(R + T - 1),
        outer=outer,
    )


kerr_test = [scatter(0.9, 0.2, 1, m) for m in (1, -1)]
for x in kerr_test:
    print(
        f"m={x['m']:+d}   R={x['reflection']:.9f}   T={x['transmission']:+.9f}   R+T={x['reflection']+x['transmission']:.10f}"
    )
    assert x["flux_error"] < 1e-8
write_table("scattering", kerr_test)

# %% [markdown]
# At $\omega=0.2$ and $m=1$ the gain is about 0.1344%. This is superradiant scattering of an incoming wave. Spontaneous Hawking emission would require a quantum field state.
#
# ### A wave packet in physical time
#
# Now set $a=\ell=0$ and use the tortoise coordinate $x=r+2\log(r/2-1)$.
#
# $$u_{tt}=u_{xx}-V_0u,\quad V_0=(1-2/r)2/r^3,\quad
# u(0,x)=e^{-(x-250)^2/(2\cdot40^2)}\cos[0.12(x-250)],\quad
# u_t(0,x)=u_x(0,x).$$
#
# I use a centred leapfrog update with $\Delta t=\Delta x/2$. I compute the fraction of initial energy in $x<-80$ at $t=540$. The conserved discrete energy pairs values on adjacent time levels.

# %%
# Step 21 · Propagate a Schwarzschild wave packet and compare it with the separate stationary
# Kerr gain scan.
def wave_packet(h=0.2):
    dt = h / 2
    x = np.linspace(-560.0, 900.0, round(1460 / h) + 1)
    z = wrightomega(x / 2 - 1)
    V0 = z / (1 + z) * 2 / (2 * (1 + z)) ** 3
    y = x - 250
    u = np.exp(-0.5 * (y / 40) ** 2) * np.cos(0.12 * y)
    v = -u * y / 40**2 - 0.12 * np.exp(-0.5 * (y / 40) ** 2) * np.sin(0.12 * y)
    u[[0, -1]] = v[[0, -1]] = 0.0

    def acceleration(u):
        return (u[2:] + u[:-2] - 2 * u[1:-1]) / h**2 - V0[1:-1] * u[1:-1]

    # Initialize the first backward time level with a second-order Taylor expansion.
    old = u - dt * v
    old[1:-1] += 0.5 * dt**2 * acceleration(u)
    new = np.zeros_like(u)
    frames = []
    for i in range(round(540 / dt) + 1):
        new[1:-1] = 2 * u[1:-1] - old[1:-1] + dt**2 * acceleration(u)
        if i in (0, round(250 / dt), round(540 / dt)):
            frames.append(u.copy())
            e = h / 2 * (((new - u) / dt) ** 2 + V0 * new * u)
            # Split the discrete gradient contribution between neighbours to
            # integrate the transmitted energy.
            bond = np.diff(new) * np.diff(u) / (4 * h)
            e[1:] += bond
            e[:-1] += bond
            if i == 0:
                first = e.sum()
        old, u, new = u, new, old
    return x, frames, e[x < -80].sum() / first, e.sum() / first


x, frames, transmitted, balance = wave_packet()
print(f"Δx=0.2 transmitted fraction = {transmitted:.8f}, energy balance = {balance:.10f}")
assert abs(transmitted - 0.5183952584) < 1e-8 and abs(balance - 1) < 1e-9
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.55))
# Previous scan at a=0.9, m=1
frequency = np.array(
    [
        [0.04, 2.079926829856582e-05],
        [0.08, 0.0001389707728827183],
        [0.12, 0.0003976676777903698],
        [0.16, 0.0008057250086217493],
        [0.2, 0.0013440923603931232],
        [0.24, 0.0019244631363459774],
        [0.28, 0.0020712986073532225],
        [0.3, 0.001341412226984362],
        [0.32, -0.0011114700975169978],
        [0.34, -0.007822450342160114],
        [0.36, -0.02470085481523565],
        [0.38, -0.06441248305079106],
    ]
)
# Only the matching frequency of the archived Kerr scan is recomputed in this example.
assert abs(frequency[np.argmin(abs(frequency[:, 0] - 0.2)), 1] - kerr_test[0]["gain"]) < 1e-8
ax[0].plot(frequency[:, 0], 100 * frequency[:, 1], "o-", color=blue)
ax[0].axhline(0, color="grey", lw=0.8)
ax[0].axvline(0.9 / (2 * (1 + np.sqrt(0.19))), color=rust, ls="--", label="mΩH")
ax[0].set(xlabel="Mω", ylabel="Gain (%)", title="Kerr, m = 1")
ax[0].legend()
for u, t, col in zip(frames, (0, 250, 540), (blue, teal, rust)):
    ax[1].plot(x, u, lw=1, color=col, label=f"t = {t}")
ax[1].set(xlim=(-430, 430), xlabel="x / M", ylabel="Field", title="Schwarzschild, ℓ = 0")
ax[1].legend(fontsize=8, loc="upper left")
show_plot(fig, "waves")

# %% [markdown]
# The first plot shows monochromatic Kerr gain. The second shows a Schwarzschild packet. I integrate energy because field height alone does not give the transmitted fraction.
#
# ## 14 · An observational comparison
#
# ### Gaia BH3
#
# I use four published velocities and hold the combined orbit fixed at $P=4253.1$ days, $e=0.7291$, $i=110.580^\circ$, $\omega_p=77.34^\circ$ and $t_p=2458177.39$.
#
# $$\mathcal M=2\pi(t-t_p)/P,\qquad u-e\sin u=\mathcal M,\qquad
# \nu=\mathrm{atan2}(\sqrt{1-e^2}\sin u,\cos u-e).$$
#
# $$v(t)=\gamma+K_v[\cos(\nu+\omega_p)+e\cos\omega_p],\qquad
# \frac{M_{\rm BH}^3\sin^3 i}{(M_{\rm BH}+M_\star)^2}
# =\frac{P K_v^3(1-e^2)^{3/2}}{2\pi G}.$$
#
# I assume a common zero-point uncertainty of 0.3 km/s per instrument and fix the luminous star at $0.76$ solar masses. The velocity fit uses generalized least squares. The resulting mass interval is conditional on these choices.

# %%
# Step 22 · Fit the radial-velocity offsets and semi-amplitude of Gaia BH3 with the orbital shape
# fixed.
from scipy.stats import norm

# Panuzzo et al., Table C.1. Days and km/s.
times = np.array([2459158.5333, 2460143.4948, 2460192.4359, 2460193.4833])
velocities = np.array([-383.20, -364.05, -363.15, -363.24])
sig = np.array([0.30, 0.20, 0.02, 0.20])
instruments = np.array(["UVES", "HERMES", "SOPHIE", "HERMES"])
Pgun, ecc = 4253.1, 0.7291


def design(t):
    M = 2 * np.pi * (t - 2458177.39) / Pgun
    u = M.copy()
    for _ in range(20):
        # Newton iteration solves Kepler’s equation for the eccentric anomaly.
        u -= (u - ecc * np.sin(u) - M) / (1 - ecc * np.cos(u))
    nu = np.arctan2(np.sqrt(1 - ecc**2) * np.sin(u), np.cos(u) - ecc)
    om = np.deg2rad(77.34)
    return np.column_stack((np.ones_like(t), np.cos(nu + om) + ecc * np.cos(om)))


X = design(times)
# Include a shared calibration offset for velocities taken by the same instrument.
cov = np.diag(sig**2) + 0.3**2 * (instruments[:, None] == instruments[None, :])
W = np.linalg.inv(cov)
cov_b = np.linalg.inv(X.T @ W @ X)
gamma, Kv = cov_b @ X.T @ W @ velocities


def mass(k):
    F = Pgun * 86400 * (1000 * k) ** 3 * (1 - ecc**2) ** 1.5 / (2 * np.pi * 1.3271244e20)
    return brentq(
        lambda m: m**3 * np.sin(np.deg2rad(110.58)) ** 3 / (m + 0.76) ** 2 - F, 0, 5000
    )


# Convert the semi-amplitude quantiles to masses with inclination and visible mass held fixed.
interval = [mass(v) for v in Kv + np.sqrt(cov_b[1, 1]) * norm.ppf([0.025, 0.5, 0.975])]
print(f"Semi-amplitude = {Kv:.3f} km/s")
print("Solar-mass percentiles 2.5, 50 and 97.5", np.round(interval, 3))
assert abs(interval[1] - 28.858) < 0.001

# %% [markdown]
# ### An independent temperature scale
#
# For a nonrotating black hole $T_H=\hbar c^3/(8\pi G M k_B)$. A velocity-based mass can set a temperature scale. The velocities alone provide no radiation measurement.

# %%
# Step 23 · Evaluate the Hawking temperature separately from the particle Hamiltonian.
from scipy.constants import hbar, c, G, k, electron_volt

Msun = 1.3271244e20 / G


def temperature(Mkg):
    # Mass must be in kilograms here. Multiplication by Boltzmann’s constant converts kelvin
    # to an energy.
    return hbar * c**3 / (8 * np.pi * G * Mkg * k)


for name, mkg in [
    ("10 solar masses", 10 * Msun),
    ("Conditional BH3", interval[1] * Msun),
    ("Primordial example", 2e12),
]:
    T = temperature(mkg)
    print(f"{name:20} T = {T:.3e} K    kT = {k*T/electron_volt:.3e} eV")

# %% [markdown]
# ### How robust is the gamma-ray constraint?
#
# I now consider a separate population of primordial black holes of mass $2\times10^{12}$ kg. The data are EGRET residuals. The archived primary photon template $s_i$ has a free dark matter fraction $f$. I use a power law $b_i(p)$ normalized in the 100–150 MeV band.
#
# $$d_i=A_b b_i(p)+f s_i+\epsilon_i,\qquad
# \mathcal L\propto\exp[-(d-A_b b-fs)^T C^{-1}(d-A_b b-fs)/2].$$
#
# Combine statistical and systematic errors in quadrature, assume independent bins and use flat priors on $A_b\ge0$, $1.8\le p\le2.7$ and $0\le f\le1$. With $y=d-fs$, $u=y^TC^{-1}b$, $z=b^TC^{-1}b$, $q=y^TC^{-1}y$, the log integral over the amplitude is, up to a constant,
#
# $$-\tfrac12(q-u^2/z)-\tfrac12\log z+\log\Phi(u/\sqrt z).$$
#
# I integrate over slope and read off the 95th percentile in $f$. Then I omit the lowest energy bin.

# %%
# Step 24 · Test the sensitivity of an assumed primordial-black-hole abundance limit to the first
# EGRET band.
from scipy.special import log_ndtr, logsumexp
from scipy.integrate import cumulative_trapezoid

# Energy edges (MeV), intensity, statistical error, fractional systematic, f=10⁻⁷ template
# Photons per cm² s sr in each band
sky = np.array(
    [
        [30.0, 50.0, 1.68e-05, 6.6e-07, 0.3, 3.3926276979260755e-07],
        [50.0, 70.0, 1.06e-05, 1.9e-07, 0.15, 1.121269434626908e-08],
        [70.0, 100.0, 6.66e-06, 1e-07, 0.1, 3.558888356859083e-10],
        [100.0, 150.0, 4.48e-06, 7e-08, 0.1, 1.7027107422323628e-12],
        [150.0, 300.0, 3.92e-06, 6e-08, 0.1, 1.944176509872812e-16],
        [300.0, 500.0, 1.2e-06, 4e-08, 0.1, 1.8055550788997327e-28],
        [500.0, 1000.0, 7.6e-07, 4e-08, 0.1, 1.0635527869996243e-44],
        [1000.0, 2000.0, 3.2e-07, 3e-08, 0.1, 0.0],
        [2000.0, 4000.0, 2.4e-07, 2e-08, 0.1, 0.0],
        [4000.0, 10000.0, 1.17e-07, 2e-08, 0.1, 0.0],
    ]
)


def limit(data):
    lo, hi, d, stat, sys, s = data.T
    # Rescale the stored model template from f = 10⁻⁷ to unit fraction.
    s = s / 1e-7
    W = np.diag(1 / (stat**2 + (sys * d) ** 2))
    t = 1 - np.linspace(1.8, 2.7, 181)[:, None]
    b = ((lo / 100) ** t - (hi / 100) ** t) / (1 - 1.5**t)
    last = min(1.0, (abs(s @ W @ d) + 24 * np.sqrt(s @ W @ s)) / (s @ W @ s))
    f = np.linspace(0, last, 1201)
    y = d - f[:, None] * s
    u = y @ W @ b.T
    z = ((b @ W) * b).sum(1)
    q = ((y @ W) * y).sum(1)
    # Integrate the nonnegative background amplitude analytically at each spectral slope.
    logL = -0.5 * (q[:, None] - u * u / z) - 0.5 * np.log(z) + log_ndtr(u / np.sqrt(z))
    logL[:, [0, -1]] -= np.log(2)
    # Apply trapezoid weights in slope and normalize the distribution on the fraction grid.
    lp = logsumexp(logL, axis=1)
    pdf = np.exp(lp - lp.max())
    assert last == 1.0 or pdf[-1] < 1e-14
    cdf = cumulative_trapezoid(pdf, f, initial=0)
    return np.interp(0.95, cdf / cdf[-1], f), f, cdf / cdf[-1]


# Repeat the same fit after dropping the lowest-energy bin. Compare the 95th percentiles.
all_bins, limited = limit(sky), limit(sky[1:])
print(f"f95 all bands {all_bins[0]:.4e}, omit first bin {limited[0]:.4e}")
print(f"Change {limited[0]/all_bins[0]:.2f} times")
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
tt = np.linspace(times.min() - 120, times.max() + 120, 300)
ax[0].plot(tt - 2459000, design(tt) @ [gamma, Kv], color=blue)
ax[0].errorbar(
    times - 2459000, velocities, yerr=np.sqrt(np.diag(cov)), fmt="o", color=rust, capsize=3
)
ax[0].set(xlabel="BJD − 2459000", ylabel="Velocity (km/s)", title="Gaia BH3   /   fixed orbit")
for (f95, f, cdf), name, col in zip(
    [all_bins, limited], ["10 bands", "9 bands"], [blue, rust]
):
    ax[1].semilogx(f[1:], cdf[1:], color=col, label=name)
    ax[1].plot(f95, 0.95, "o", color=col)
ax[1].axhline(0.95, lw=0.8, ls="--", color="grey")
ax[1].set(
    xlabel="Assumed fraction f",
    ylabel="Cumulative probability",
    title="EGRET   /   band selection",
)
ax[1].legend()
show_plot(fig, "observations")
write_table(
    "checks",
    [
        dict(
            wave=transmitted,
            mass=interval[1],
            low=interval[0],
            high=interval[2],
            f95=all_bins[0],
            omit=limited[0],
        )
    ],
)
assert abs(all_bins[0] / 2.257488e-6 - 1) < 1e-4 and abs(limited[0] / 4.60433e-5 - 1) < 1e-4

# %% [markdown]
# ## 15 · Discussion and conclusions
#
# The particle's full grid minimum is 0.95896832 at 16 sites, spin 0.9 and $L=+3$. The four-mode minimum is 0.95900625. The two-qubit circuit reaches this second value. Additional optimizer calls cannot restore missing modes.
#
# The classical matrix square root and projection are substantial steps. This experiment provides a small benchmark with a known answer. It demonstrates no quantum speedup. Scattering uses open boundaries. Gaia velocities and diffuse gamma-ray data each probe different observables. Dropping one gamma-ray band weakens the conditional upper limit by a factor of about twenty. A robust exclusion would need foreground and instrument-response tests.
#
# **Try it.** Change the spin, direction and mode count below. Four modes trigger the two-qubit VQE check. For other dimensions the calculation compares classical projections.

# %%
# Step 25 · Change the spin, orbital direction or retained basis size in this final exercise.
test_spin, direction, mode = 0.9, -3, 4
_, Hd = box(16, test_spin, direction)
Sd = sine(16, mode)
Ad = Sd.T @ Hd @ Sd
e0, em = np.linalg.eigvalsh(Hd)[0], np.linalg.eigvalsh(Ad)[0]
print(f"Grid {e0:.10f}   {mode} modes {em:.10f}   gap {em-e0:.4e}")
# Only the four-mode matrix has the dimension of this two-qubit circuit.
if mode == 4:
    print(f"Two-qubit Rotosolve {ideal(Ad,'Rotosolve')[1]:.10f}")

# %% [markdown]
# ### References and data
#
# - [Kerr (1963)](https://doi.org/10.1103/PhysRevLett.11.237) and [Bardeen, Press & Teukolsky (1972)](https://doi.org/10.1086/151796) for the geometry. The radial ordering and walls are choices of this study.
# - [Peruzzo et al. (2014)](https://doi.org/10.1038/ncomms5213), [Ostaszewski, Grant & Benedetti (2021)](https://doi.org/10.22331/q-2021-01-28-391) and [Zhu et al. (2024)](https://doi.org/10.1021/acs.jctc.3c01113) for VQE, Rotosolve and shot assignment.
# - Brito, Cardoso & Pani, *Superradiance*, second edition (2020). Gaia Collaboration, Panuzzo et al., *Astronomy & Astrophysics* 686, L2 (2024), tables 2 and C.1. Strong, Moskalenko & Reimer, *Astrophysical Journal* 613, 956 (2004), table 2.
# - [Original project](https://github.com/Tihulu/400-Project-METU/tree/f62e7f82e09e676eaf451ec4b7d8259803386943/further). The two shell readout means, the scattering plot samples and the [photon template](https://github.com/Tihulu/400-Project-METU/blob/f62e7f82e09e676eaf451ec4b7d8259803386943/further/sky.csv) are saved inputs. All core Kerr VQE calculations run from first principles.
