# %% [markdown]
# # How many qubits does this VQE experiment use?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](variable-width.ipynb) · [Python source](variable-width.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](variable-width.py) · Run the cells in order. The numbered comments match the Python file.
#
# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/variable-width.tr.ipynb) · [Poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) · [Slides 13–14](https://github.com/Tihulu/400-Project-METU/blob/main/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Four-qubit walkthrough](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/VQE.ipynb)
#
# **What I measure here.** I vary the grid and compare VQE with diagonalization at each width $q$. The reported $K_q$ energies precede the multiplier in Eq. 5. The eight Pauli strings in Eq. 12 apply to the four-qubit example only.
#
# $$
# E_{0,q}(r)=s(r)\lambda_{\min}(K_q)
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# I used **four qubits** on the poster. What changes if I give the test particle a larger momentum grid? In the 2022 calculation I varied the external radius $r$ at fixed source mass $M$. Here I change the number of amplitudes available to represent the particle. In both cases I look for the lowest kinetic energy in a static, Schwarzschild-inspired model. A larger register alone adds no field modes for Hawking emission.
#
# I start with the archived oscillator and run a variational quantum eigensolver (VQE) on **4, 5, 6, 7 and 8 qubits**. Two quite different problems will use eight qubits.
#
# > **Warning about the 2022 scan.** In [the original script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py) my Pauli coefficients represented twice the reference kinetic matrix. Each step of the loop inherited the scale factors from all earlier radii. In [the corrected code](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/hawkingrad.py) I start from the same matrix at every radius and multiply it once by that radius’s scale factor. [Compare both results](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/two-scripts.ipynb).
#
# **Run locally.** Outputs are saved. In a Python 3.12 environment at the project root, run `python -m pip install -r walkthroughs/requirements.txt` and `python -m jupyterlab walkthroughs/notebooks/variable-width.ipynb`. Choose **Kernel → Restart Kernel and Run All Cells**. The calculation uses an ideal statevector on a CPU. It reads no external data, needs no account and submits no hardware jobs.
#
# ## 1 · What the original files establish
#
# | Record | What it shows |
# |---|---|
# | [Poster](https://github.com/Tihulu/400-Project-METU/blob/main/Project%20poster%20400.pdf) and [slide 13](https://github.com/Tihulu/400-Project-METU/blob/main/Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) | Four qubits illustrate Pauli decomposition and the oscillator circuit. Slide 14 identifies the plotted results as Aer simulations. |
# | [Oscillator notebook](https://github.com/Tihulu/400-Project-METU/blob/main/workingcopyofharmonicosc.ipynb) | `eig` computes both the 1D and 2D spectra. The VQE cells `In [27]` and `In [33]` use the four-factor operator `Hp` for the 1D oscillator. |
# | [Radial notebook](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingradipytsim.ipynb) | The VQE cells use `aer_simulator` and `statevector_simulator`. The four-factor Pauli strings fix the operator width. |
#
# A matrix dimension tells us how many logical qubits an encoding would need. A device's capacity, the number of logical wires in a submitted circuit and the physical qubits used after compilation are separate quantities. These archived cells do not establish the circuit width of a physical processor run. The new experiments below make no assumptions about other runs.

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

# Computation 01 · Record the numerical environment, optimizer seed and absolute test tolerance.
# SPDX-License-Identifier: AGPL-3.0-only
import sys
from html import escape
from importlib.metadata import version
import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import minimize
import matplotlib.pyplot as plt
from IPython.display import HTML, display
from qiskit.circuit.library import n_local
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector

# Keep identical table values in a terminal and a Jupyter display.
def table(headers, rows):
    from IPython import get_ipython
    if get_ipython() is None:
        print(" | ".join(headers))
        for values in rows:
            print(" | ".join(map(str, values)))
        return
    def row(items, tag):
        return "<tr>" + "".join(f"<{tag}>{escape(str(v))}</{tag}>" for v in items) + "</tr>"
    body = "".join(row(items, "td") for items in rows)
    display(HTML(f"<table><thead>{row(headers, 'th')}</thead><tbody>{body}</tbody></table>"))

teal, blue, rust = "#007867", "#3856a6", "#b74721"
plt.rcParams.update({"figure.dpi": 112, "figure.facecolor": "white", "axes.titleweight": "bold",
                     "axes.spines.right": False, "axes.spines.top": False, "axes.titlepad": 12,
                     "axes.axisbelow": True, "grid.color": "#dfe8ef"})
# Use one seed for all starts so equal-width comparisons share initial parameters.
SEED, TOL = 50, 1e-12
print("Python", sys.version.split()[0])
for name in ("numpy", "scipy", "qiskit", "matplotlib"):
    print(name, version(name))

# %% [markdown]
# ## 2 · Two oscillators, eight qubits
#
# In a direct binary encoding a $D$-dimensional basis needs $\lceil\log_2 D\rceil$ qubits. The [original code](https://github.com/Tihulu/400-Project-METU/blob/main/harmonicoscilatordeneme.py#L18-L79) keeps 16 levels per axis. In oscillator units, with $a_{j-1,j}=\sqrt j$,
#
# $$
# Q=\frac{a+a^\dagger}{\sqrt 2},\qquad P=\frac{a-a^\dagger}{i\sqrt 2},\qquad H_1=\tfrac12(P^2+Q^2).
# $$
#
# For two independent oscillators $H_2=H_1\otimes I_{16}+I_{16}\otimes H_1$. A basis state now needs two level indices, each stored in four bits. The space grows to $16^2=256=2^8$. We can test every eigenvalue by adding pairs of 1D energies.

# %%
# Computation 02 · Construct the oscillator comparison in a finite Fock basis.
levels = 16
# The raising and lowering entries are square roots of occupation numbers.
a = np.diag(np.sqrt(np.arange(1, levels)), 1)
Q, P = (a+a.T)/np.sqrt(2), (a-a.T)/(1j*np.sqrt(2))
H1 = np.real_if_close((P @ P + Q @ Q)/2)
# A Kronecker sum acts on independent oscillators. Each two-mode energy must be a sum.
H2 = np.kron(H1, np.eye(levels)) + np.kron(np.eye(levels), H1)
e1, e2 = np.linalg.eigvalsh(H1), np.linalg.eigvalsh(H2)
# Check the full finite spectrum, including the boundary of the truncated ladder.
assert_allclose(e2, np.sort(np.add.outer(e1, e1).ravel()), atol=TOL, rtol=0)
assert_allclose([e1[0], e2[0]], [0.5, 1], atol=TOL, rtol=0)
assert H2.shape == (256, 256)
table(["Oscillator", "States", "Qubits", "E₀"],
      [(f"{i}D", len(e), int(np.ceil(np.log2(len(e)))), f"{e[0]:.6f}")
       for i, e in enumerate((e1, e2), 1)])

# %% [markdown]
# ## 3 · Change the width of the radial model
#
# There are several ways to use more qubits. Here we retain the overlapping placement in [the project script](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L32-L63) and vary the number of points $n$ on the Fourier grid. For $j,k=0,\ldots,n-1$,
#
# $$
# d_j=\sqrt{\frac{\pi}{2n}}(j-n/2),\qquad F_{jk}=\frac{e^{2\pi i jk/n}}{\sqrt n},\qquad B_n=F^\dagger\operatorname{diag}(d_j^2)F .
# $$
#
# $B_n$ is the squared momentum, since $F$ is unitary. With $I_d$ the $d$-dimensional identity, the new family is
#
# $$
# K_q=\tfrac12\left(B_n\otimes I_4 + I_2\otimes B_n\otimes I_2 + I_4\otimes B_n\right),
# \qquad 2^q=4n.
# $$
#
# Choosing $n=2^{q-2}$ gives us a $q$-qubit operator. At $q=4$ we recover the poster example. At $q=5$ the three copies of $B_n$ occupy wires 1–3, 2–4 and 3–5, counted from the left. Three **independent** registers of $n$ states would instead require $3\log_2 n$ qubits. Changing $q$ here changes the grid and the overlaps. Comparing the resulting energies does not measure convergence to a continuum theory.

# %%
# Computation 03 · Generalize the overlapping-register kinetic matrix to q qubits.
def kinetic(q):
    if not isinstance(q, (int, np.integer)) or q < 3:
        raise ValueError("Use an integer q ≥ 3.")
    # Reserve two bits for the identity factors in each translated term.
    n = 2**(int(q) - 2)
    j = np.arange(n)
    d = np.sqrt(np.pi/(2*n)) * (j - n/2)
    F = np.exp(2j*np.pi * np.outer(j, j)/n) / np.sqrt(n)
    # Use Fourier conjugation to represent the squared diagonal grid in the other basis.
    B = F.conj().T @ ((d*d)[:, None] * F)
    I2, I4 = np.eye(2), np.eye(4)
    # Add the three placements of B and apply the common kinetic factor 1/2 exactly once.
    K = (np.kron(B, I4) + np.kron(np.kron(I2, B), I2) + np.kron(I4, B))/2
    assert K.shape == (2**q, 2**q)
    assert_allclose(K, K.conj().T, atol=TOL, rtol=0)
    assert_allclose(K.imag, 0, atol=TOL, rtol=0)
    return K.real.copy()

widths = (4, 5, 6, 7, 8)
matrices = {q: kinetic(q) for q in widths}
# The four-qubit check is specific to the poster.
assert_allclose(np.linalg.eigvalsh(kinetic(4))[0], np.pi/16, atol=TOL, rtol=0)

# %% [markdown]
# ## 4 · Does the four-qubit shortcut survive?
#
# Recompute the Pauli coefficients for each matrix. At four qubits only $I$ and $X$ occur, so testing $X$ eigenstates finds the exact product ground state. At larger widths we will check commutation and entanglement separately.
#
# Split the state vector into two groups of qubits. Reshape the amplitudes into a matrix with one index for each group. A product state across this cut gives an outer product of two vectors and thus has rank one. The number of nonzero singular values is the [Schmidt rank](https://cs.uwaterloo.ca/~watrous/TQI/TQI.1.pdf#page=31). More than one certifies entanglement across the cut. We count singular values above $10^{-10}$.
#
# I write $W$ for a Pauli string on the $q$ qubits and $A$ for the matrix of amplitudes across this cut. Its singular values are $\sigma_j$.
#
# $$
# \begin{aligned}
# c_W&=2^{-q}\operatorname{Tr}(WK_q),\qquad K_q=\sum_W c_W W,\\
# A_{ab}&=\langle a,b|\psi\rangle,\qquad A=U\,\mathrm{diag}(\sigma_j)V^\dagger,\\
# r_{\mathrm{Schmidt}}&\simeq\#\{j:\sigma_j>10^{-10}\}.
# \end{aligned}
# $$

# %%
# Computation 04 · Compare Pauli commutation and ground-state entanglement across register widths.
def analyze(H):
    op = SparsePauliOp.from_operator(Operator(H), atol=TOL, rtol=0)
    q = op.num_qubits
    # Verify that the Pauli expansion reconstructs the source matrix before using it.
    assert_allclose(op.to_matrix(), H, atol=TOL, rtol=0)
    eig, vec = np.linalg.eigh(H)
    assert eig[1] - eig[0] > TOL
    psi = vec[:, 0]
    # Split the qubits at the middle cut. The singular values are the Schmidt coefficients.
    s = np.linalg.svd(psi.reshape(2**(q//2), -1), compute_uv=False)
    assert_allclose(s @ s, 1, atol=TOL, rtol=0)
    groups = op.group_commuting()
    return dict(op=op, q=q, e0=float(eig[0]), psi=psi, s=s,
                rank=int(np.count_nonzero(s > 1e-10)), commute=len(groups)==1)

data = {q: analyze(H) for q, H in matrices.items()}
for q, d in data.items():
    assert d["q"] == q
table(["q", "n", "2^q", "Pauli terms", "All commute?",
       "Schmidt rank", "E₀(K)"],
      [(q, 2**(q-2), 2**q, len(d["op"]), "Yes" if d["commute"] else "No",
        d["rank"], f"{d['e0']:.9f}") for q, d in data.items()])

# At four qubits the analytic product state is a check on the computed eigenvector.
if 4 in data:
    assert data[4]["rank"] == 1 and data[4]["commute"] and len(data[4]["op"]) == 8
    overlap = abs(np.vdot(Statevector.from_label("+-+-").data, data[4]["psi"]))**2
    assert_allclose(overlap, 1, atol=TOL, rtol=0)
# The same factorization fails at the very next width.
if 5 in data:
    assert data[5]["rank"] == 2 and not data[5]["commute"]
    print("q = 5   Schmidt coefficients", data[5]["s"][:2].round(6))

# %% [markdown]
# **Operator and state diagnostics.** A Pauli term counts a nonzero expansion coefficient. The Schmidt rank $r=\#\{i:s_i>10^{-10}\}$ counts retained singular values of the reshaped eigenvector. The two diagnostics answer different questions.

# %%
# Computation 05 · Plot operator complexity and state complexity as separate diagnostics.
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.4, 3.3), layout="constrained")
for panel, heights, title, tint in [
    (ax, [len(d["op"]) for d in data.values()], "Nonzero Pauli terms", blue),
    (bx, [d["rank"] for d in data.values()], "Schmidt rank at the middle cut", teal),
]:
    # Show the actual counts above each bar so even small ranks remain visible.
    bars = panel.bar(widths, heights, width=.62, color=tint)
    panel.bar_label(bars, padding=3)
    panel.set(xticks=widths, ylim=(0, max(heights)*1.2), xlabel="Qubits  q")
    panel.set_title(title, fontsize=11)
    panel.grid(axis="y")
plt.show()

# %% [markdown]
# At five qubits the two largest Schmidt coefficients are about 0.920 and 0.393. No product of single-qubit states can reach this nondegenerate ground state. We will therefore keep entangling gates in the trial circuit.
#
# ## 5 · Run VQE with a circuit built for each operator
#
# Each layer rotates all $q$ qubits about $y$. Between successive layers a CZ gate connects every pair. Three rounds of CZ gates give four rotation layers, $4q$ angles and $3q(q-1)/2$ CZ gates. The circuit width comes from the operator. **Neither the numerical minimum nor its eigenvector is supplied to the optimizer.**
#
# The loop uses a Qiskit statevector and SciPy's SLSQP. At every trial we evaluate $\langle\psi(\theta)|H|\psi(\theta)\rangle$ directly. At the final angles we recompute it using the Pauli expansion. Agreement checks the encoding independently of whether the optimizer found the lowest possible energy. The seed fixes one starting point per width.

# %%
# Computation 06 · Optimize a repeated Ry–CZ ansatz and independently check the final Pauli energy.
def run_vqe(H, op, seed=SEED, maxiter=250):
    q = op.num_qubits
    # Each of three entangling layers covers every pair. A final rotation layer gives 4q
    # parameters.
    circuit = n_local(q, "ry", "cz", entanglement="full", reps=3)
    assert circuit.num_qubits == q and circuit.num_parameters == 4*q
    assert circuit.count_ops()["cz"] == 3*q*(q-1)//2
    start = np.random.default_rng(seed).uniform(-np.pi, np.pi, circuit.num_parameters)
    trace = []

    def energy(theta):
        psi = Statevector(circuit.assign_parameters(theta)).data
        # Contract the dense quadratic form on the statevector and retain every call for
        # convergence.
        value = np.einsum("i,ij,j->", psi.conj(), H, psi).real
        trace.append(float(value))
        return float(value)

    # SLSQP receives exact statevector costs. These trials do not sample a noisy backend.
    fit = minimize(energy, start, method="SLSQP",
                   options={"maxiter": maxiter, "ftol": 1e-11})
    state = Statevector(circuit.assign_parameters(fit.x))
    # Recheck the final parameters using the Pauli representation rather than the dense
    # objective.
    pauli_energy = state.expectation_value(op)
    assert_allclose(pauli_energy, fit.fun, atol=1e-10, rtol=0)
    assert fit.nfev == len(trace)
    return dict(q=q, energy=float(fit.fun), trace=np.asarray(trace),
                psi=state.data, status=int(fit.status), iterations=fit.nit)

# %% [markdown]
# This is the longest cell. The saved run uses all five widths and the 2D oscillator. Set `run_widths = (4, 5)` for a shorter radial comparison. The exact calculations above are inexpensive at these sizes. A dense $q$-qubit matrix stores $4^q$ entries, so increasing $q$ quickly increases memory use.

# %%
# Computation 07 · Run each width and the oscillator control, retaining diagnostics for every fit.
run_widths = widths
osc = analyze(H2)
assert osc["q"] == 8
systems = {f"K{q}": (matrices[q], data[q]) for q in run_widths}
systems["H2"] = (H2, osc)
results = {}
for key, (H, d) in systems.items():
    result = run_vqe(H, d["op"])
    # Subtract the exact ground energy only for scoring. Fidelity also checks the final state.
    result["gap"] = result["energy"] - d["e0"]
    result["fidelity"] = float(abs(np.vdot(d["psi"], result["psi"]))**2)
    assert result["gap"] >= -1e-10 and result["fidelity"] <= 1 + TOL
    results[key] = result
    print(f"{key:3s}   q = {result['q']}   evaluations = {len(result['trace']):5d}"
          f"   status = {result['status']}")

# %% [markdown]
# **Score the fitted state.** Compare $\Delta E=\langle H\rangle-E_0$ with $F=|\langle\psi_0|\psi_{\rm fit}\rangle|^2$. A successful numerical exit code tells us the optimizer stopped according to its criterion. The two scores then tell us what it found.

# %%
# Computation 08 · Compare final energies with the eigensolver and flag nonzero termination statuses.
table(["Model", "q", "Exact", "VQE", "VQE − E₀", "F", "Iterations"],
      [(key, r["q"], f"{systems[key][1]['e0']:.9f}", f"{r['energy']:.9f}",
        f"{r['gap']:.3g}", f"{r['fidelity']:.6f}", r["iterations"])
       for key, r in results.items()])
# Always inspect the return status, even when the energy looks plausible.
for key, r in results.items():
    if r["status"] != 0:
        print(key, "Review the optimizer status.", r["status"])

# %% [markdown]
# `K8` and `H2` both use 8 qubits and 32 parameters, yet the same initial angles lead to different errors. The two-dimensional oscillator has a product ground state. The eight-qubit momentum operator couples overlapping groups of qubits. Width alone tells us little about optimization difficulty. In the saved run the absolute error for $H_2$ is about $1.8\times10^{-10}$. For $K_8$ it is about $0.105$, or 3.2% of the exact energy.
#
# Status 0 means SLSQP met its stopping criterion. Fidelity $F=|\langle\psi_0|\psi_{\rm VQE}\rangle|^2$ compares the returned state to the exact ground state. The graph tracks the best energy error seen up to each evaluation, while the table uses the returned parameters. This is one seed and one choice of circuit.

# %%
# Computation 09 · Plot the best energy error reached after each objective call.
fig, ax = plt.subplots(figsize=(9, 3.6), layout="constrained")
for key, r in results.items():
    # Count all function evaluations, including those used for numerical gradients.
    gaps = np.minimum.accumulate(r["trace"]) - systems[key][1]["e0"]
    # Apply the floor only for the log display. Keep the unmodified errors in results.
    ax.semilogy(np.arange(1, len(gaps)+1), np.maximum(gaps, 1e-14), lw=1.8,
                ls="--" if key == "H2" else "-", label=key)
ax.set(title="Best energy error so far",
       xlabel="Energy evaluations", ylabel="min ⟨H⟩ − E₀")
ax.grid(axis="y")
ax.legend(ncols=2, fontsize=9)
plt.show()

# %% [markdown]
# ## 6 · What survives at every width?
#
# Return to the poster prescription $H_q(r)=s(r)K_q$, with $s(r)=\tfrac12(1+M/(2r))^{1/4}$, $M=5$ and $r>0$ in model units. I keep the [poster normalization and its assumed fourth root](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian-check.ipynb) at every width. **At fixed width**, a positive scale preserves the energy ordering and all eigenvectors. The same optimized state can be reused at 39 radii. The number $\pi/16$ belongs only to $K_4$.
#
# We verify the scaling with an independent diagonalization at $r=1$ for each width. Divide each curve by its own $E_0(K_q)$ to see all five curves collapse onto $s(r)$.

# %%
# Computation 10 · Factor the radius dependence out of the eigensystem for each register width.
radii = np.arange(1, 40)/10
factors = 0.5 * (1 + 5/(2*radii))**0.25
fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.35), layout="constrained")
radial = {}
for q, d in data.items():
    # The positive common multiplier rescales the energy without rotating eigenvectors.
    curve = factors * d["e0"]
    # Diagonalize one rescaled matrix at r = 1 to test the identity.
    check = np.linalg.eigvalsh(factors[9]*matrices[q])[0]
    assert_allclose(check, curve[9], atol=1e-10, rtol=0)
    radial[q] = curve
    if q in run_widths:
        state = results[f"K{q}"]["psi"]
        # Test the same scaling on a fixed variational state, even when its fidelity is
        # imperfect.
        measured = np.vdot(state, (factors[9]*matrices[q]) @ state)
        assert_allclose(measured, factors[9]*results[f"K{q}"]["energy"], atol=1e-10, rtol=0)
    ax.plot(radii, curve, lw=2, label=f"q = {q}")
    bx.plot(radii, curve/d["e0"], "o", ms=4, markevery=(widths.index(q), len(widths)))
bx.plot(radii, factors, color="#18344b", lw=1.2, zorder=0, label="s(r)")
ax.set(title="Exact energy", ylabel=r"$E_0(H_q(r))$", yscale="log")
bx.set(title="After normalization", ylabel=r"$E_0(H_q(r))/E_0(K_q)$")
for panel in (ax,bx):
    panel.set_xlabel("r")
    panel.grid(axis="y")
    panel.legend(fontsize=9)
plt.show()

# %% [markdown]
# ## 7 · Choose your own width
#
# Change `q_test` and `r_test` below. The example uses a dense matrix for the exact reference, so try 4 through 8 first. Set `optimize_again = True` to run a fresh variational search with a second seed. At fixed $q$, try changing only $r$ and predict how the exact energy and VQE error scale.

# %%
# Computation 11 · Explore one radius and optionally repeat the fit from an independent seed.
q_test, r_test = 6, 1.0
optimize_again = False
# Reject the singular radius and unsupported values before building the matrix.
if not np.isfinite(r_test) or r_test <= 0:
    raise ValueError("Use a positive finite radius.")
matrix = kinetic(q_test)
test = analyze(matrix)
factor = 0.5 * (1 + 5/(2*r_test))**0.25
print(f"q = {q_test}   r = {r_test}   E₀(H) = {factor*test['e0']:.10f}")
# Reuse a completed fit by default. Change the flag to probe sensitivity to a new start.
if optimize_again:
    trial = run_vqe(matrix, test["op"], seed=SEED+1)
else:
    trial = results.get(f"K{q_test}")
if trial is not None:
    print(f"VQE = {factor*trial['energy']:.10f}   ΔE = {factor*(trial['energy']-test['e0']):.5g}")

# %% [markdown]
# **Conclusion.** The poster illustrates one encoding. This experiment extends the same matrix construction to more qubits. The separable solution changes as early as five qubits, while the radius dependence survives. The model describes a static spectrum in model units. It provides no measurement of a radiation flux or a hardware performance advantage.
#
# What would six qubits represent in a radiation calculation? In the [Hawking radiation notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I use three bits for a mode occupancy from 0 to 7, and three more to prepare a thermal state at a prescribed temperature.
#
# [Archive and run guide](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md) · [Theory](https://github.com/Tihulu/400-Project-METU/blob/main/docs/model.md) · [Project license](https://github.com/Tihulu/400-Project-METU/blob/main/README.md#license)
