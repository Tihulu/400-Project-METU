# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](VQE.ipynb) · [Python source](VQE.py) · [Environment](../requirements.txt)
#
#
# ## Four qubits and a changing radius
#
# **METU · Physics 400** &nbsp; / &nbsp; Çağıl Benibol · 2022 &nbsp; / &nbsp; Advisor · Dr. Osman Barış Malcıoğlu
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/VQE.tr.ipynb) · [Poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) · [Slides](https://github.com/Tihulu/400-Project-METU/blob/main/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Theory notes](https://github.com/Tihulu/400-Project-METU/blob/main/docs/model.md)
#
# **What I measure here.** For my 39-point curve I optimize the unscaled kinetic matrix $K$ once with each optimizer. I then scale both the fitted and the exact energies. Here $s_i$ is the multiplier in Eq. 5. The separate normalization notebook restarts VQE 39 times.
#
# $$
# E_i^{\mathrm{fit}}=s_i\langle K\rangle_{\theta_*},\quad E_i^{\mathrm{exact}}=s_i\lambda_{\min}(K)
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# **If a quantum circuit gives the right energy at one radius, must I train it again at the next?** My poster used four qubits to estimate the lowest kinetic energy of a test particle in a finite model inspired by the Schwarzschild metric. I set the source mass $M$ and the radius $r$ before each calculation. Each point is a separate, static energy estimate. The 2022 circuit had no radiation field from which to compute a Hawking flux.
#
# I solve the same model three ways at 39 radii, then return to the crossing of the red and blue curves on slide 14.
#
# | Stage | Question | Experiment |
# |---|---|---|
# | 1–2 | What does the circuit minimize? | A harmonic oscillator with a known answer |
# | 3–5 | How do four qubits represent the model? | Fourier grid, Pauli expansion and exact spectrum |
# | 6–7 | Can a variational circuit reach the ground state? | Two Qiskit optimizers from the same angles |
# | 8–10 | Why did the original curves separate? | A radius sweep, a reversal test and a fit check |
#
# > **Warning about the 2022 scan.** In [the original script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py) my Pauli coefficients represented twice the reference kinetic matrix. Each step of the loop inherited the scale factors from all earlier radii. In [the corrected code](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/hawkingrad.py) I start from the same matrix at every radius and multiply it once by that radius’s scale factor. [Compare both results](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/two-scripts.ipynb).
#
# **Run the notebook.** Outputs are saved. With the project downloaded, run `python -m pip install -r walkthroughs/requirements.txt` in a Python 3.12 environment at the repository root, then `python -m jupyterlab walkthroughs/notebooks/VQE.ipynb`. Choose **Restart Kernel and Run All Cells**. After installation, the calculation runs locally without data files, network access or an IBM account.
#
# This is a new, noiseless reproduction of the poster model. The 2022 Aer plots remain in the [original notebook](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingradipytsim.ipynb). The new calculation uses exact statevector expectations, so the individual random samples from 2022 are outside its scope.

# %% [markdown]
# ### Set up the experiment
# The random seed fixes the starting angles and SPSA perturbations. The checks use absolute tolerances because some matrix entries should be zero. Decimal points in tables follow Python notation.
#
# Run the cells in order. The script follows the same sequence, with the original data files in the project tree.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "notebooks").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "notebooks"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Step 01. Pin the initial seed and the numerical tolerance. Print library versions so a change
# of optimizer can be traced.
# SPDX-License-Identifier: AGPL-3.0-only
import sys
from html import escape
from itertools import product
from importlib.metadata import version
import numpy as np
import matplotlib.pyplot as plt
from numpy.testing import assert_allclose
from IPython.display import HTML, display
from qiskit.circuit.library import n_local
from qiskit.primitives import StatevectorEstimator
from qiskit.quantum_info import Operator, Pauli, SparsePauliOp, Statevector
from qiskit_algorithms import VQE
from qiskit_algorithms.optimizers import SLSQP, SPSA
from qiskit_algorithms.utils import algorithm_globals

SEED, TOL = 50, 1e-12
print("Python", sys.version.split()[0])
for name in ("numpy", "scipy", "matplotlib", "qiskit", "qiskit-algorithms"):
    print(f"{name:18s} {version(name)}")

# %% [markdown]
# ### Keep the table format independent of the calculation

# %%
# Step 02. Keep the table format independent of the calculation. Labels preserve units and the
# ordering of the measured register.
def table(headers, rows):
    def row(values, tag):
        cells = "".join(f"<{tag}>{escape(str(v))}</{tag}>" for v in values)
        return f"<tr>{cells}</tr>"
    body = "".join(row(values, "td") for values in rows)
    display(HTML(f"<table><thead>{row(headers, 'th')}</thead><tbody>{body}</tbody></table>"))

teal, blue, rust, ink = "#007867", "#3856a6", "#b74721", "#18344b"
plt.rcParams.update({
    "figure.figsize": (9, 3.5), "figure.dpi": 112, "figure.facecolor": "white",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titleweight": "bold", "axes.titlepad": 11, "axes.titlesize": 12,
    "axes.labelcolor": ink, "text.color": ink, "axes.edgecolor": "#9cacb8",
    "axes.axisbelow": True, "grid.color": "#e1e9ed", "legend.frameon": False,
    "xtick.color": ink, "ytick.color": ink, "lines.linewidth": 2.2
})

# %% [markdown]
# ## 1 · Calibrate with the harmonic oscillator
#
# A finite model is easier to trust if it first reproduces a known number. The [oscillator notebook](https://github.com/Tihulu/400-Project-METU/blob/main/workingcopyofharmonicosc.ipynb) uses 16 basis states, which fit into four qubits. In units $\hbar=m=\omega=1$, the lowering operator has entries $a_{n-1,n}=\sqrt n$.
#
# $$
# Q=\frac{a+a^\dagger}{\sqrt{2}},\qquad
# P=\frac{a-a^\dagger}{i\sqrt{2}},\qquad
# H_1=\frac{P^2+Q^2}{2}.
# $$
#
# For the continuous oscillator $E_n=n+1/2$. We expect ground energy $1/2$ in one dimension and $1$ for two independent oscillators. The symbol `@` below denotes matrix multiplication. `np.kron` combines independent factors.

# %%
# Step 03. Calibrate with the truncated ladder matrix. Form the one-axis energy before adding
# independent axes by tensor products.
N = 16
a = np.diag(np.sqrt(np.arange(1, N)), 1)
Q = (a + a.T) / np.sqrt(2)
P = (a - a.T) / (1j * np.sqrt(2))
H1 = (Q @ Q + P @ P) / 2
H2 = np.kron(H1, np.eye(N)) + np.kron(np.eye(N), H1)
minima = [np.linalg.eigvalsh(H)[0] for H in (H1, H2)]
assert_allclose(minima, [0.5, 1], atol=TOL, rtol=0)
table(["Oscillator", "Matrix", "E₀"],
      [("1D", "16 × 16", f"{minima[0]:.6f}"), ("2D", "256 × 256", f"{minima[1]:.6f}")])

# %% [markdown]
# ### Plot the diagonal against the untruncated oscillator levels

# %%
# Step 04. Plot the diagonal against the untruncated oscillator levels. Inspect the last basis
# vector, where truncation removes the raising transition.
n = np.arange(N)
fig, ax = plt.subplots(figsize=(8.5, 2.85))
ax.plot(n, n + 0.5, "--", color=blue, label="Ideal  n + ½")
ax.scatter(n[:-1], H1.diagonal().real[:-1], color=teal, zorder=3,
           label="Truncated basis")
ax.scatter(15, H1[15, 15].real, color=rust, s=60, zorder=4)
ax.annotate("15.5 → 7.5", xy=(15, 7.5), xytext=(10.8, 4), color=rust,
            arrowprops={"arrowstyle": "->", "color": rust})
ax.set(title="What happens at the cutoff?",
       xlabel="Basis index  n", ylabel="⟨n|H₁|n⟩", xticks=n)
ax.legend(loc="upper left")
ax.grid(axis="y")
plt.show()

# %% [markdown]
# The last point is the clue. Truncating $a$ before squaring removes the transition from level 15 to 16. The last **diagonal element** becomes 7.5. The horizontal axis gives the basis index. The minimum remains 0.5.
#
# ## 2 · What VQE actually minimizes
#
# For a normalized state $|\psi\rangle=\sum_n c_n|E_n\rangle$, the mean energy is a weighted average of eigenvalues.
#
# $$
# \langle H\rangle=\sum_n |c_n|^2 E_n \geq E_0 .
# $$
#
# A circuit prepares a **trial state** and a classical optimizer adjusts its angles. To see the principle before using Qiskit, mix the two lowest oscillator levels with a single angle. Predict the minimum before running the cell.

# %%
# Step 05. Rotate between the two lowest levels. Weight their energies by probabilities rather
# than signed amplitudes.
theta = np.linspace(0, np.pi, 5)
trial = np.array([np.cos(theta / 2), np.sin(theta / 2)]).T
mean_E = np.array([np.vdot(v, H1[:2, :2] @ v).real for v in trial])
assert_allclose(mean_E, 0.5 + np.sin(theta / 2)**2, atol=TOL, rtol=0)
table(["θ / π", "P(0)", "P(1)", "⟨H₁⟩"],
      [[f"{x:.4f}" for x in (t/np.pi, *v**2, e)] for t, v, e in zip(theta, trial, mean_E)])

# %% [markdown]
# At $\theta=0$ the state occupies only the ground level. The angle changes the weights in the average, while the two eigenvalues stay fixed.
#
# ## 3 · From Schwarzschild geometry to a model parameter
#
# Slides 7–9 motivate the calculation with a static spatial slice. In units $G=c=1$ the isotropic radius $\rho$ and the areal radius $R$ obey
#
# $$
# \psi=1+\frac{M}{2\rho},\qquad \gamma_{ij}=\psi^4\delta_{ij},\qquad R=\rho\psi^2 .
# $$
#
# At $\rho=M/2$, the area of a sphere is $4\pi(2M)^2$. The two isotropic branches cover the same range $R\geq2M$. A small scan parameter alone tells us nothing about entering the interior.
#
# **Model choice.** Following the [poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) and [Eq. 5 of Dhaulakhandi & Behera](https://arxiv.org/pdf/2112.15508#page=2), take
#
# $$
# \begin{aligned}
# s(r)&=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\\
# H(r)=H_5(r)&=s(r)\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=s(r)K .
# \end{aligned}
# $$
#
# Here $K$ is a fixed kinetic operator. The fourth root is an assumption of this model. Inverting the spatial metric gives $\psi^{-4}$, which by itself cannot justify that fourth root. The code treats $r$ as a positive external parameter and $M=5$ as a number in model units. No solar-mass conversion enters the calculation.

# %%
# Step 06. Hold the mass fixed and construct a fresh positive scalar at every radius. A scalar
# multiplier cannot rotate an eigenvector.
M = 5.0
radii = np.arange(1, 40) / 10

def scale(r, mass=M):
    r = np.asarray(r, dtype=float)
    if np.any(~np.isfinite(r)) or np.any(r <= 0):
        raise ValueError("Use finite positive radii.")
    return 0.5 * (1 + mass / (2 * r)) ** 0.25

rho = M * np.geomspace(0.06, 3.0, 250)
R = rho * (1 + M / (2 * rho))**2
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.4, 3.15), layout="constrained")
ax.plot(rho/M, R/M, color=blue)
ax.scatter([0.5], [2], s=40, color=rust, zorder=3)
ax.annotate("R = 2M", (0.5, 2), xytext=(0.85, 2.45), color=rust,
            arrowprops={"arrowstyle": "->", "color": rust})
ax.set(title="Spatial geometry", xlabel="ρ / M", ylabel="R / M")
bx.plot(radii, scale(radii), "o-", color=teal, ms=3.5)
bx.axhline(0.5, ls="--", lw=1.4, color=ink, label="s(∞) = ½")
bx.set(title="Model factor", xlabel="r", ylabel="s(r)")
bx.legend()
for panel in (ax, bx):
    panel.grid(axis="y")
plt.show()

# %% [markdown]
# The left panel is a coordinate relation. The right panel is the scalar used in our numerical experiment. They answer different questions.
#
# ## 4 · Build momentum on a four-point grid
#
# Start with positions $j-2$ scaled by $\sqrt{\pi/8}$. The discrete Fourier transform moves us between two bases. Following slide 12, define
#
# $$
# Q_d=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1),\qquad
# F_{jk}=\tfrac12 e^{2\pi i jk/4},\qquad P_d=F^\dagger Q_d F .
# $$
#
# We need $B=P_d^2$. The two checks below verify that $F$ preserves norms and that $P_d$ is Hermitian.

# %%
# Step 07. Transform the diagonal grid with a unitary Fourier matrix. Square the momentum matrix
# by matrix multiplication.
j = np.arange(4)
Qd = np.sqrt(np.pi / 8) * np.diag(j - 2)
F = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
Pd = F.conj().T @ Qd @ F
B = Pd @ Pd
assert_allclose(F.conj().T @ F, np.eye(4), atol=TOL, rtol=0)
assert_allclose(Pd, Pd.conj().T, atol=TOL, rtol=0)
print("B / (π/16)")
print(np.round(np.real_if_close(B * 16 / np.pi), 6))

# %% [markdown]
# $B$ has four rows, so it acts on two qubits. Embed it three times on overlapping pairs, with $I$ the $2\times2$ identity.
#
# $$
# K=\frac12(B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B).
# $$
#
# The result has 16 states. Three independent four-point axes would need 64 states and six qubits. Retaining the overlaps is essential to reproduce the project.

# %%
# Step 08. Embed the two-qubit block at three overlapping positions. Diagonalize their sum to
# get the variational reference.
I = np.eye(2)
left  = np.kron(B, np.eye(4))
mid   = np.kron(np.kron(I, B), I)
right = np.kron(np.eye(4), B)
K = (left + mid + right) / 2
assert K.shape == (16, 16)
assert_allclose(K, K.conj().T, atol=TOL, rtol=0)
spectrum = np.linalg.eigvalsh(K)
k0 = spectrum[0]

fig, panels = plt.subplots(1, 4, figsize=(10, 2.65), layout="constrained")
titles = ["B ⊗ I ⊗ I", "I ⊗ B ⊗ I", "I ⊗ I ⊗ B", "K"]
for ax, matrix, title in zip(panels, (left/2, mid/2, right/2, K), titles):
    im = ax.imshow(matrix.real * 32/np.pi, cmap="Blues", vmin=0, vmax=9)
    ax.set(title=f"({title}) / 2" if title != "K" else title, xticks=[], yticks=[])
    ax.set_frame_on(False)
fig.colorbar(im, ax=panels, shrink=.82, ticks=[0, 3, 6, 9], label="× π/32")
plt.show()
print(f"Smallest eigenvalue = {k0:.12f}")

# %% [markdown]
# ## 5 · Which measurements determine the energy?
#
# Write $K$ as a sum of Pauli strings. Orthogonality under the trace gives
#
# $$
# K=\sum_{S\in\{I,X,Y,Z\}^{\otimes 4}}c_S S,\qquad c_S=\frac{\mathrm{Tr}(SK)}{16}.
# $$
#
# For example `XIII` flips the leftmost qubit. The factor $1/16$ divides by the dimension of the space. We will recompute each retained coefficient from the trace, then reconstruct the full matrix. Agreement tests the coefficients **and** the ordering.

# %%
# Step 09. Filter coefficients at the stated tolerance. Reconstruct the matrix before using the
# shortened Pauli list for estimation.
op = SparsePauliOp.from_operator(Operator(K), atol=TOL, rtol=0)
terms = {}
for word, c in op.to_list():
    c_trace = np.trace(Pauli(word).to_matrix() @ K) / 16
    assert_allclose(c, c_trace, atol=TOL, rtol=0)
    terms[word] = c.real
assert len(terms) == 8 and all(set(w) <= {"I", "X"} for w in terms)
assert_allclose(op.to_matrix(), K, atol=TOL, rtol=0)
table(["q₃ q₂ q₁ q₀", "c", "32c / π"],
      [(s, f"{c:.9f}", f"{32*c/np.pi:.0f}") for s, c in terms.items()])

# %% [markdown]
# **Only eight of the 256 strings survive.** Each contains only $I$ and $X$, so all commute. Measuring every qubit in the $X$ basis would let us estimate every term from the same collection of samples. To solve this case exactly, try all 16 sign patterns with $X|\pm\rangle=\pm|\pm\rangle$. For `IXXI` multiply the middle two signs.
#
# We use Qiskit's displayed order $q_3q_2q_1q_0$, left to right. A plus or minus labels an $X$ eigenstate.

# %%
# Step 10. Enumerate all sixteen X eigenstates. A minus sign on a qubit contributes a factor of
# minus one for every X on that qubit.
# For an X eigenstate every Pauli string reduces to the product of its occupied signs.
def energy_x(word):
    signs = [1 if sign == "+" else -1 for sign in word]
    return sum(c * np.prod([s for p, s in zip(term, signs) if p == "X"])
               for term, c in terms.items())

labels = ["".join(w) for w in product("+-", repeat=4)]
values = np.array([energy_x(w) for w in labels])
best = labels[np.argmin(values)]
ground = Statevector.from_label(best)
assert_allclose(np.sort(values), spectrum, atol=TOL, rtol=0)
assert_allclose(K @ ground.data, k0 * ground.data, atol=TOL, rtol=0)
assert best == "+-+-" and spectrum[1] - k0 > TOL
assert_allclose(k0, np.pi / 16, atol=TOL, rtol=0)

fig, ax = plt.subplots(figsize=(9.4, 3))
ax.bar(labels, values * 32/np.pi, color=[rust if w == best else blue for w in labels])
ax.set(ylabel="32 E / π", title="All 16 X-basis energies")
ax.tick_params(axis="x", labelrotation=50)
for tick in ax.get_xticklabels():
    tick.set_fontfamily("monospace")
ax.grid(axis="y")
plt.show()
print(f"|{best}⟩    E₀(K) = π/16 = {k0:.12f}")

# %% [markdown]
# ## 6 · Can the circuit prepare the exact answer?
#
# Read the signs from the left. The four single-qubit terms contribute $1-3+3-2$ in units of $\pi/32$. All three neighboring pairs contribute $-2$ each. Including the identity gives $9+1-3+3-2-6=2$, so the minimum is $\pi/16$.
#
# The state $|{+}{-}{+}{-}\rangle$ is a product of four one-qubit states. The [2022 experiment](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingradipytsim.ipynb) used a more general circuit. We will build its four layers of $R_y$ rotations with a controlled-Z gate on each pair between successive layers.
#
# **First, solve it by hand.** Leave all angles at zero except the last four. The CZ gates then act on $|0000\rangle$. Since $R_y(\pm\pi/2)|0\rangle=|\pm\rangle$, the last layer can prepare the answer without entanglement. Qiskit assigns these four angles starting at $q_0$, the rightmost sign. We check the squared overlap $F=|\langle\psi_0|\psi\rangle|^2$. A value of 1 means the states agree up to a global phase.

# %%
# Step 11. Bind an explicit ground-state preparation to check expressibility independently of
# convergence.
circuit = n_local(4, "ry", "cz", entanglement="full", reps=3)
assert circuit.num_parameters == 16 and circuit.count_ops()["cz"] == 18
angles = np.zeros(circuit.num_parameters)
angles[-4:] = np.array([-1, 1, -1, 1]) * np.pi / 2
prepared = Statevector(circuit.assign_parameters(angles))
fidelity = abs(ground.inner(prepared))**2
assert_allclose(fidelity, 1, atol=TOL, rtol=0)
print(f"Manual angles    F = {fidelity:.10f}")
display(circuit.draw("mpl", fold=-1, scale=0.63))

# %% [markdown]
# ## 7 · Let the optimizers find their own angles
#
# Now set the manual solution aside. We give both methods the same 16 pseudorandom angles. The variational quantum eigensolver (VQE) asks the simulator for $\langle K\rangle$ at each trial point, then the optimizer uses these values to pick its next move.
#
# - **SLSQP** uses local gradient information. Here the gradient is estimated by small changes in the angles.
# - **SPSA** perturbs all angles together in a random direction and compares two opposite displacements. The direction is random even when the energy evaluation is exact.
#
# Both methods get up to 1,000 iterations. One iteration may require many evaluations. We record all of them, including SPSA calibration. The table uses the **returned angles**, and we independently recompute their energy from the final state.

# %%
# Step 12. Give both optimizers the same starting vector. Recalculate the final expectation and
# fidelity from the returned angles.
start = np.random.default_rng(SEED).uniform(-np.pi, np.pi, circuit.num_parameters)

# The callback records objective evaluations, including those used for gradient estimates.
def minimize_energy(optimizer):
    algorithm_globals.random_seed = SEED
    trace = []

    def record(count, parameters, energy, metadata):
        trace.append(float(energy))

    solver = VQE(StatevectorEstimator(), circuit, optimizer,
                 initial_point=start.copy(), callback=record)
    solution = solver.compute_minimum_eigenvalue(op)
    state = Statevector(circuit.assign_parameters(solution.optimal_point))
    value = float(state.expectation_value(op).real)
    assert_allclose(value, solution.eigenvalue, atol=1e-11, rtol=0)
    assert value >= k0 - TOL
    return value, np.asarray(trace), abs(ground.inner(state))**2

estimates, histories, overlaps = {}, {}, {}
for method, optimizer in [("SLSQP", SLSQP(maxiter=1000, ftol=1e-12)),
                          ("SPSA", SPSA(maxiter=1000))]:
    estimates[method], histories[method], overlaps[method] = minimize_energy(optimizer)
table(["Method", "⟨K⟩", "⟨K⟩ − E₀", "F", "Evaluations"],
      [(m, f"{e:.12f}", f"{e-k0:.4g}", f"{overlaps[m]:.8f}", len(histories[m]))
       for m, e in estimates.items()])

# %% [markdown]
# ### Take a running minimum for each history

# %%
# Step 13. Take a running minimum for each history. Count energy evaluations because an
# iteration can call a cost function several times.
palette = {"SLSQP": blue, "SPSA": rust}
fig, ax = plt.subplots(figsize=(8.8, 3.45), layout="constrained")
for m, history in histories.items():
    best_error = np.minimum.accumulate(history) - k0
    ax.semilogy(np.arange(1, len(history)+1), np.maximum(best_error, 1e-14),
                label=m, color=palette[m])
ax.set(title="Best energy error seen so far",
       xlabel="Energy evaluations", ylabel="min ⟨K⟩ − E₀")
ax.grid(axis="y")
ax.legend()
plt.show()

# %% [markdown]
# The vertical axis is logarithmic. Each curve keeps the best trial point so far, even if the optimizer later moves away from it. The table above measures the returned state. With this seed SLSQP approaches the exact energy more closely. One noiseless run cannot establish how the methods rank on hardware.
#
# ## 8 · One solution, 39 radii
#
# If $K|u\rangle=k|u\rangle$, then $H(r)|u\rangle=s(r)k|u\rangle$. Because $s(r)>0$, the ordering of the energies stays the same. **The same angles minimize the energy at every radius.** We can reuse each variational state and test the prediction with 39 separate diagonalizations.
#
# $$
# E_0(r)=\frac{\pi}{32}\left(1+\frac{5}{2r}\right)^{1/4},
# \qquad \lim_{r\to\infty}E_0(r)=\frac{\pi}{32}.
# $$

# %%
# Step 14. Use the known scalar dependence to predict all 39 minima and test the prediction with
# direct diagonalization.
factors = scale(radii)
exact = np.linalg.eigvalsh(factors[:, None, None] * K)[:, 0]
prediction = np.pi/32 * (1 + 5/(2*radii))**0.25
assert len(exact) == 39
assert_allclose(exact, prediction, atol=TOL, rtol=0)
scaled = {m: factors * e for m, e in estimates.items()}
for series in scaled.values():
    assert np.all(series >= exact - TOL)
sample = [0, 9, 19, 38]
table(["r", "Exact", "SLSQP", "SPSA"],
      [(f"{radii[i]:.1f}", f"{exact[i]:.10f}", *(f"{v[i]:.10f}" for v in scaled.values()))
       for i in sample])
print(f"Largest discrepancy  |E₀ − E(formula)| = "
      f"{np.max(np.abs(exact - prediction)):.2e}")

# %% [markdown]
# ### Overlay the optimized estimates and the reference

# %%
# Step 15. Overlay the optimized estimates and the reference. The second panel separates small
# residuals hidden by the main energy scale.
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.7, 3.25), layout="constrained")
ax.plot(radii, exact, color=teal, lw=3, label="Exact")
for m, curve in scaled.items():
    ax.plot(radii, curve, "o" if m == "SLSQP" else "^", ms=5, mfc="none",
            markevery=(0 if m == "SLSQP" else 1, 3), color=palette[m], label=m)
    bx.semilogy(radii, np.maximum(np.abs(curve - exact), 1e-16), color=palette[m], label=m)
ax.axhline(np.pi/32, color=ink, ls=":", lw=1.5, label="π / 32")
ax.set(title="Ground energy", ylabel="E₀(r)")
bx.set(title="Absolute error", ylabel="|⟨H(r)⟩ − E₀(r)|")
for panel in (ax, bx):
    panel.set_xlabel("r")
    panel.grid(axis="y")
    panel.legend(fontsize=9)
plt.show()

# %% [markdown]
# At $r=1$ the exact value is about 0.134282 in model units. On the left the estimates nearly coincide. The right panel resolves their different errors.
#
# ## 9 · Why can the red points on slide 14 fall below the blue curve?
#
# The variational bound compares states of **the same Hamiltonian**. Follow the [original Pauli coefficients](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L82-L89) and [the loop](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L116-L121) separately.
#
# 1. The eight hard-coded coefficients represent $2K$. Applied once per radius, they double every energy and preserve every eigenstate. [Comparing Eqs. 5, 11 and 12](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian-check.ipynb) shows where the extra factor enters.
# 2. After scaling, the loop assigns the new operator back to `Hp`. Starting with $2K$ and scanning from $0.1$, the operator at step $i$ is $2K\prod_{j=1}^i s(r_j)$. The blue reference starts from $K$ each time.
#
# I use the paper’s equation numbers as subscripts. $M$ is the source mass and $r$ is my scan parameter. With $G=1$ the same multiplier $s$ appears throughout. Each $B_i$ is the matrix for $P_i^2$ on the grid.
#
# $$
# s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad K=\tfrac12(B_x+B_y+B_z).
# $$
#
# $$
# \begin{aligned}
# H_5&=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK,\\[4pt]
# H_{11}&=s(B_x+B_y+B_z)=2sK.
# \end{aligned}
# $$
#
# **Equation 12.** I collected the twelve terms into eight distinct strings. Read from $q_3$ to $q_0$, $I$ leaves a bit alone and $X$ flips it. For instance, $\mathrm{XXII}=X\otimes X\otimes I\otimes I$.
#
# $$
# \begin{aligned}
# H_{12}=\frac{s\pi}{16}\big[&9\,\mathrm{IIII}+\mathrm{XIII}\\
# &+3\,\mathrm{IXII}+3\,\mathrm{IIXI}\\
# &+2\,\mathrm{IIIX}+2\,\mathrm{XXII}\\
# &+2\,\mathrm{IXXI}+2\,\mathrm{IIXX}\big].
# \end{aligned}
# $$
#
# To reproduce the poster with this same Pauli sum, halve every coefficient, including that of the identity. For example, $c_{\mathrm{IIII}}(H_5)=9\pi s/32$.
#
# **Try reversing the order.** Compare energies at the same radius after putting both scans back in ascending order. The curves below show the exact minima of the respective matrices. The archived Aer points also contain sampling and optimization errors.

# %%
# Step 16. Reverse the input order to detect state leaking from one radius to the next. Align
# the reverse series before comparing it.
# Keep the fresh and cumulative Hamiltonians in separate variables.
def sweep(grid):
    # Reset the operator at every radius, then compare with repeated scaling.
    local = scale(grid) * k0
    accumulated = 2 * k0 * np.cumprod(scale(grid))
    return local, accumulated

fresh, cumulative = sweep(radii)
backward, cumulative_back = sweep(radii[::-1])
backward, cumulative_back = backward[::-1], cumulative_back[::-1]
assert_allclose(fresh, exact, atol=TOL, rtol=0)
assert_allclose(backward, exact, atol=TOL, rtol=0)
assert not np.allclose(cumulative, cumulative_back)
table(["r", "Poster", "Doubled", "Cumulative →", "Cumulative ←"],
      [(f"{radii[i]:.1f}", f"{exact[i]:.8f}", f"{2*exact[i]:.8f}",
        f"{cumulative[i]:.6g}", f"{cumulative_back[i]:.6g}") for i in sample])

# %% [markdown]
# ### Plot the order-dependent minima separately

# %%
# Step 17. Plot the order-dependent minima separately. A crossing of the accumulated and fresh
# energies diagnoses the update rule.
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.7, 3.45), layout="constrained")
ax.plot(radii, exact, color=teal, label="s(r) K")
ax.plot(radii, 2*exact, "--", color=blue, label="2 s(r) K")
ax.plot(radii, cumulative, color=rust, label="Cumulative")
ax.set(title="Changing the operator", ylabel="E₀")
bx.semilogy(radii, fresh, color=teal, label="Reset each time")
bx.semilogy(radii, cumulative, color=rust, label="0.1 → 3.9")
bx.semilogy(radii, cumulative_back, "--", color=blue, label="3.9 → 0.1")
bx.set(title="Changing the order", ylabel="E₀")
for panel in (ax, bx):
    panel.set_xlabel("r")
    panel.grid(axis="y")
    panel.legend(fontsize=9)
plt.show()

# %% [markdown]
# Near the end of the forward scan the accumulated minimum approaches zero, while the poster value stays above $\pi/32$. Reversing the grid changes only the accumulated result. This explains how the curves can cross without violating the variational bound. It also shows why the old curves alone cannot measure optimizer accuracy.
#
# ## 10 · What can we infer from the fit on slide 15?
#
# The [archived fit](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingradipytsim.ipynb) used three coefficients for one Aer run. Raising its curve to the fourth power exposes a redundancy.
#
# $$
# E=a(b+c/r)^{1/4}\quad\Longrightarrow\quad E^4=a^4b+a^4c/r.
# $$
#
# For positive $a$, the curve determines just two combinations. Double $a$ and divide $b,c$ by 16 to get the same curve. The saved fit has $b<0$, so beyond $r=-c/b$ its fourth root has no real value. We use the coefficients printed in the saved figure to test this directly.
#
# For the **poster model**, plotting $E_0^4$ against $1/r$ should give a straight line. The ratio of slope to intercept is $M/2$. Can we recover the mass parameter that we put into the calculation?

# %%
# Step 18. Use the historical fit only in its fitted range. Compare the inferred scale to the
# analytic mass dependence.
a_fit, b_fit, c_fit = 0.8084019009231255, -0.06532242932811083, 0.25475747448117625
limit = -c_fit / b_fit
valid = radii[radii <= limit]

def fitted_energy(r, a, b, c):
    return a * (b + c/r)**0.25

assert_allclose(fitted_energy(valid, a_fit, b_fit, c_fit),
                fitted_energy(valid, 2*a_fit, b_fit/16, c_fit/16), atol=TOL, rtol=0)
# The fourth power makes the model affine in 1/r. Recover the mass from slope and intercept.
x = 1 / radii
slope, intercept = np.polyfit(x, exact**4, deg=1)
recovered = 2 * slope / intercept
assert_allclose(recovered, M, atol=1e-10, rtol=0)
print(f"Real-valued fit ends at  r = {limit:.6f}")
print(f"Poster model    M = {recovered:.8f}")

fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.7, 3.25), layout="constrained")
r_plot = np.linspace(0.1, limit, 500, endpoint=False)
ax.plot(r_plot, fitted_energy(r_plot, a_fit, b_fit, c_fit), color=rust)
ax.scatter([limit], [0], color=rust)
ax.axvspan(limit, 5, color=rust, alpha=0.1, label="No real root")
ax.set(title="Archived fit", xlabel="r", ylabel="E", xlim=(0, 5))
ax.legend(fontsize=9)
bx.plot([0, 10], 1e4 * np.array([intercept, intercept+10*slope]), color=blue,
        label="Linear fit")
bx.scatter(x, 1e4 * exact**4, facecolor="white", edgecolor=teal, zorder=3,
           label="Diagonalization")
bx.set(title="Poster model", xlabel="1 / r", ylabel=r"$10^4\,E_0^4$")
bx.legend(fontsize=9)
for panel in (ax, bx):
    panel.grid(axis="y")
plt.show()

# %% [markdown]
# Recovering $M=5$ checks the internal consistency of our equations. The inputs were generated by the model itself, so this is not an observational estimate of a black hole's mass.
#
# ### Try a different mass and radius
#
# Edit only `test_mass` and `test_radius` in the next cell. First change the mass while keeping the radius fixed. Then double both. Can you explain which change leaves the energy unchanged? The cell also checks whether our original four-qubit ground state remains an eigenstate.

# %%
# Step 19. Change the mass while fixing the radius, then compare pairs with identical mass-to-
# radius ratio.
test_mass = 8.0
test_radius = 1.0

if not np.isfinite(test_mass) or test_mass < 0:
    raise ValueError("Use a finite nonnegative mass.")
rows = []
for mass, r in [(M, 1.0), (test_mass, test_radius), (2*test_mass, 2*test_radius)]:
    H = scale(r, mass) * K
    eigenvalue = np.linalg.eigvalsh(H)[0]
    assert_allclose(H @ ground.data, eigenvalue * ground.data, atol=TOL, rtol=1e-12)
    rows.append((mass, r, f"{mass/r:.5g}", f"{eigenvalue:.10f}"))
table(["M", "r", "M / r", "E₀"], rows)

# %% [markdown]
# Only the ratio $M/r$ enters the scale factor. Doubling both parameters leaves the matrix unchanged. The following dictionary records the main run independently of your experiment. Compare it with the [reference sweep](https://github.com/Tihulu/400-Project-METU/blob/main/reproduction/reference/radius.csv) and [optimization history](https://github.com/Tihulu/400-Project-METU/blob/main/reproduction/reference/evaluations.csv).

# %%
# Step 20. Collect the computed ground energy and optimizer outcomes. These numbers characterize
# the finite test Hamiltonian.
report = dict(k0=float(k0), slsqp=estimates["SLSQP"], spsa=estimates["SPSA"],
              r1=float(exact[9]), r39=float(exact[-1]), n=len(radii))
print(report)

# %% [markdown]
# ### Answer to the opening question
#
# **One optimization per method is enough.** The positive factor changes the energy without changing which state minimizes it. In this example we can even write down the winning state because all eight Pauli terms commute and share the same product basis. This makes the model useful for checking a VQE implementation.
#
# The calculation concerns a finite, static Hamiltonian. It contains no evolving quantum field, particle detector or energy flux from which one could infer Hawking radiation. The exact solution, order test and new optimizer comparison are retrospective checks of the 2022 project.
#
# In the separate [Hawking radiation notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I supply the temperature $T_H=1/(8\pi M)$ and use VQE to prepare a truncated thermal state. I measure the mean occupation of a scalar field mode and include its transmission probability to estimate the flux at infinity.
#
# [Project and licensing](https://github.com/Tihulu/400-Project-METU/blob/main/README.md#license) · [Derivation and archive guide](https://github.com/Tihulu/400-Project-METU/blob/main/docs/model.md) · [VQE · Peruzzo et al.](https://arxiv.org/abs/1304.3061) · [Spatial geometry · Brügmann, section 2](https://arxiv.org/abs/gr-qc/9608050) · [Model · Dhaulakhandi & Behera](https://arxiv.org/abs/2112.15508)
