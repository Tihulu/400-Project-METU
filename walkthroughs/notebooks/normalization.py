# %% [markdown]
# # What changes if I halve the Pauli coefficients?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](normalization.ipynb) · [Python source](normalization.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne
#
# In [my original script](https://github.com/Tihulu/400-Project-METU/blob/064e80fc738c0896bbe84aa4b6a245f77558c98d/hawkingrad.py#L59-L89) and [the notebook](https://github.com/Tihulu/400-Project-METU/blob/064e80fc738c0896bbe84aa4b6a245f77558c98d/hawkingradipytsim.ipynb) I used two starting operators for the same radius. I take the matrix I diagonalized, `HmtrxP`, as my reference. First I halve only the Pauli coefficients. Then I repeat the scan, starting from the same unscaled matrix at every radius.
#
# **What I measure here.** Eq. 5 sets the kinetic energy I want. Eq. 12 measures the matrix in Eq. 11, twice that energy on this grid. I diagonalize all four controls. Only the corrected $s_iK$ goes through a new VQE optimization at every radius. The loop minimum is a reconstruction of the operator in the archive.
#
# $$
# H_5^{(d)}=s_iK=H_{12}/2,\qquad H_i^{\rm loop}=2K\prod_{j=1}^i s_j
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# The energy belongs to a finite test-particle model with an external radius parameter. Matching the two implementations does not establish a relativistic derivation of the fourth root.
#
# **Run locally.** In a Python 3.12 environment use `python -m pip install -r walkthroughs/requirements.txt` and run all cells in order. The notebook runs independently, without a hardware job.
#
# ## 1 · Which numbers went into the circuit?
#
# Lines 82–89 assign eight coefficients to `Hp`. A quoted block near the end of the file also lists half of each coefficient. Python never assigns that string to `Hp`. The letters in a Pauli string run from $q_3$ to $q_0$. $X$ flips a bit and $I$ leaves it unchanged.
#
# $$
# H_{p,\mathrm{old}}=\sum_W a_W W,\qquad
# H_{p,\mathrm{fixed}}=\sum_W \frac{a_W}{2}W,\qquad
# s(r)=\frac12\left(1+\frac{M}{2r}\right)^{1/4}.
# $$
#
# [**Five separate VQE targets**](radial-targets.ipynb) · [Compare them online](https://tihulu.github.io/400-Project-METU/#check)
#
# With $\psi_i=1+M/(2r_i)$, $s_i=\psi_i^{1/4}/2$ and $A_i=\prod_{j=1}^i s_j$, my original loop gave $2A_iK$. I now build $s_iK$ each time. The linked experiment also fits $2s_iK$, $A_iK$ and the spatial kinetic term $K/\psi_i^4$ at $m=1$. Each target has its own exact reference and independent sampled fit.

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

# Step 01. Copy the active eight Pauli terms from the historical script and verify their order
# against the source before halving.
from pathlib import Path
import csv
import re
import numpy as np
from scipy.optimize import minimize
from qiskit.circuit.library import n_local
from qiskit.quantum_info import SparsePauliOp, Statevector

MASS = 5.0
RADII = np.arange(1, 40, dtype=float) / 10
SEED = 50
# Left to right, q3 through q0. Active Hp from lines 82–89.
ORIGINAL = {
    "XIII": 0.19634954084936204,
    "IIIX": 0.3926990816987241,
    "IIXX": 0.3926990816987241,
    "IXXI": 0.39269908169872414,
    "XXII": 0.39269908169872414,
    "IIXI": 0.5890486225480861,
    "IXII": 0.5890486225480861,
    "IIII": 1.7671458676442584,
}


def read_original(path):
    # Read the source as text to avoid importing legacy Qiskit.
    src = Path(path).read_text(encoding="utf-8")
    block = src.split("Hp = ((", 1)[1].split("\n\n", 1)[0]
    terms = re.findall(r"\(([0-9.]+)\)\s*\*\s*([IX](?:\s*\^\s*[IX]){3})", "((" + block)
    active = {re.sub("[^IX]", "", w): float(a) for a, w in terms}
    if len(terms) != 8 or active != ORIGINAL:
        raise ValueError("The active Hp differs from the eight archived coefficients.")
    return active


# Reject nonphysical inputs before applying the fractional power.
def scale(r, mass=MASS):
    r = np.asarray(r, dtype=float)
    if not np.all(np.isfinite(r)) or np.any(r <= 0) or not np.isfinite(mass) or mass < 0:
        raise ValueError("Require finite r > 0 and M >= 0.")
    return 0.5 * (1 + mass / (2 * r)) ** 0.25



# To verify the archive, replace None with the path to the original script.
source = None
terms = read_original(source) if source else ORIGINAL
print("W        active      corrected")
for label, coeff in terms.items():
    print(f"{label}  {coeff:.9f}   {coeff/2:.9f}")

# %% [markdown]
# ## 2 · Build the matrix independently
#
# For $j,k=0,1,2,3$ on my position grid, the squared momentum block has no factor of ½.
#
# $$
# Q_{jj}=\sqrt{\pi/8}\,(j-2),\quad F_{jk}=\tfrac12 e^{2\pi i jk/4},\quad
# P=F^\dagger QF,\quad B=P^2 .
# $$
#
# I place the block on three adjacent pairs of qubits. The two middle qubits each belong to two pairs.
#
# $$
# \begin{aligned}
# B_x&=B\otimes I_2\otimes I_2,\\
# B_y&=I_2\otimes B\otimes I_2,\\
# B_z&=I_2\otimes I_2\otimes B,\\
# K&=\frac{B_x+B_y+B_z}{2},\qquad H(r)=s(r)K .
# \end{aligned}
# $$
#
# The scale $s$ stays outside. The dense matrix $K$ already includes the inner half. Dividing $K$ again would undershoot by a factor of two. I check the Pauli coefficients independently with $c_W=\operatorname{Tr}(WK)/16$. For instance, $c_{XXII}=\pi/16$.

# %%
# Step 02. Build the kinetic matrix directly from the grid. Compare this independent reference
# with both Pauli reconstructions.
def make_operators(terms):
    # Original HmtrxP with four points and three overlapping pairs.
    j = np.arange(4)
    Q = np.diag((j - 2) * np.sqrt(np.pi / 8))
    F = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
    P = F.conj().T @ Q @ F
    B = P @ P
    Bx = np.kron(B, np.eye(4))
    By = np.kron(np.kron(np.eye(2), B), np.eye(2))
    Bz = np.kron(np.eye(4), B)
    K = (Bx + By + Bz) / 2

    # Pauli expansion. Halve the coefficients just once.
    Hp_old = SparsePauliOp.from_list(list(terms.items()))
    Hp_fixed = 0.5 * Hp_old
    np.testing.assert_allclose(Hp_fixed.to_matrix(), K, atol=1e-14, rtol=0)
    # Verify all coefficients independently using the trace.
    for label, value in terms.items():
        W = SparsePauliOp.from_list([(label, 1)]).to_matrix()
        np.testing.assert_allclose(np.trace(W @ K) / 16, value / 2, atol=1e-14, rtol=0)
    return K, Hp_old, Hp_fixed


# Start with the unscaled operator every time. Never write into the shared reference.
def hamiltonian(r, Hp_fixed, mass=MASS):
    # Return a new operator on every call.
    return float(scale(r, mass)) * Hp_fixed



K, old, fixed = make_operators(terms)
print("max |Hp_old − 2K| =", np.max(abs(old.to_matrix()-2*K)))
print("max |Hp_fixed − K|  =", np.max(abs(fixed.to_matrix()-K)))
print("Minimum of K          =", np.linalg.eigvalsh(K)[0])

# %% [markdown]
# ## 3 · Change one thing at a time
#
# Let $s_i=s(r_i)$ and $k_0=\lambda_{\min}(K)=\pi/16$. I use $k_0$ as a check. The code diagonalizes the 16-dimensional matrices for every row.
#
# | Experiment | Exact minimum at step $i$ | CSV |
# |---|---|---|
# | Original loop | $2k_0\prod_{j=1}^i s_j$ | `old_loop` |
# | Halve the coefficients only | $k_0\prod_{j=1}^i s_j$ | `half_only` |
# | Rebuild at every radius only | $2s_i k_0$ | `reset_only` |
# | Both changes | $s_i k_0$ | `fixed` |
# | Original dense reference | $\lambda_{\min}(s_i K)$ | `dense` |
#
# The first point has no history. I have to look beyond it to see whether I rebuilt the matrix. I also reverse the sweep and repeat the same radius. At $M=0$, $s=1/2$ everywhere, so I should find $\pi/32$ at every radius.

# %%
# Step 03. Cross the two changes in a factorial control. Reversing the grid and repeating radii
# detect any unintended cumulative product.
def controls(radii, mass, K, Hp_old, Hp_fixed):
    # Use history only to reconstruct the old loop.
    old_history = Hp_old.to_matrix()
    half_history = Hp_fixed.to_matrix()
    rows = []
    for r in radii:
        s = float(scale(r, mass))
        old_history = s * old_history
        half_history = s * half_history
        reset_only = s * Hp_old.to_matrix()
        corrected = hamiltonian(r, Hp_fixed, mass).to_matrix()
        dense = s * K
        np.testing.assert_allclose(corrected, dense, atol=1e-14, rtol=0)
        np.testing.assert_allclose(old_history, 2 * half_history, atol=1e-14, rtol=0)
        eig = np.linalg.eigvalsh
        np.testing.assert_allclose(eig(reset_only), 2 * eig(dense), atol=2e-14, rtol=0)
        np.testing.assert_allclose(eig(dense)[0], s * np.pi / 16, atol=3e-15, rtol=0)
        rows.append(dict(r=float(r), s=s,
                         old_loop=eig(old_history)[0],
                         half_only=eig(half_history)[0],
                         reset_only=eig(reset_only)[0],
                         fixed=eig(corrected)[0], dense=eig(dense)[0]))
    return rows


# A repeated radius should give the same energy regardless of previous steps.
def verify_order(rows, K, old, fixed):
    reverse = controls(RADII[::-1], MASS, K, old, fixed)[::-1]
    repeated = controls([1.0, 1.0], MASS, K, old, fixed)
    flat = controls(RADII, 0.0, K, old, fixed)
    for a, b, c in zip(rows, reverse, flat, strict=True):
        np.testing.assert_allclose(a["fixed"], b["fixed"], atol=1e-14, rtol=0)
        np.testing.assert_allclose(c["fixed"], np.pi / 32, atol=1e-14, rtol=0)
    np.testing.assert_allclose(repeated[0]["fixed"], repeated[1]["fixed"], atol=1e-14, rtol=0)
    factors = np.cumprod(scale(RADII))
    np.testing.assert_allclose([row["half_only"] for row in rows],
                               np.pi / 16 * factors, rtol=1e-12, atol=0)



rows = controls(RADII, MASS, K, old, fixed)
verify_order(rows, K, old, fixed)
print("r = 1, scan starts at 0.1")
for name, value in rows[9].items():
    print(f"{name:12s}  {value:.12g}")
print("Reverse order, repeated radius and zero mass checks passed.")

# %% [markdown]
# ## 4 · Optimize the corrected Pauli operator
#
# I start each independent optimization at the same 16 angles. The circuit uses the $R_y$ rotations and three layers of fully connected CZ gates from my 2022 notebook. These are new noiseless Qiskit statevector calculations. The historical random starts and sampled Aer data are not reconstructed.
#
# $$
# E_i(\theta)=\langle 0000|U^\dagger(\theta)H(r_i)U(\theta)|0000\rangle,\qquad
# \epsilon_i=\left|E_i(\theta_i^\ast)-\lambda_{\min}(s_iK)\right|.
# $$
#
# I draw the initial angles from $[-\pi,\pi]$ with seed 50. SLSQP uses a function tolerance of $10^{-12}$ and at most 1,000 iterations. Only the corrected Pauli matrix enters the objective.

# %%
# Step 04. Initialize each fit independently so a preceding solution cannot hide the radius
# dependence of the cost.
def run_vqe(rows, Hp_fixed):
    # The Ry and fully connected CZ pattern from the old notebook.
    # Three entangling layers and a final rotation layer give 16 angles.
    circuit = n_local(4, "ry", "cz", entanglement="full", reps=3)
    x0 = np.random.default_rng(SEED).uniform(-np.pi, np.pi, circuit.num_parameters)
    for row in rows:
        # Same start, independent SLSQP optimization for each radius.
        H = hamiltonian(row["r"], Hp_fixed, MASS).to_matrix()

        def objective(theta):
            psi = Statevector.from_instruction(circuit.assign_parameters(theta)).data
            return float(np.vdot(psi, H @ psi).real)

        result = minimize(objective, x0.copy(), method="SLSQP",
                          options={"ftol": 1e-12, "maxiter": 1000})
        if not result.success:
            raise RuntimeError(f"r={row['r']}: {result.message}")
        err = abs(float(result.fun) - row["dense"])
        row.update(vqe=float(result.fun), abs_error=err, evaluations=int(result.nfev))
    return rows



rows = run_vqe(rows, fixed)
print("Independent VQE runs", len(rows))

# %% [markdown]
# ## 5 · Compare the energies
#
# The four controls give exact minima. The last column gives the new VQE estimate. I also report $\max_i\epsilon_i$, the largest absolute error across the scan.

# %%
# Step 05. Summarize six representative radii and the worst error over all 39. The optional
# writer stays disabled to protect the archive.
def save_csv(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".16g") for k, v in row.items()})


# Report one comparison per radius while taking the maximum over the entire scan.
def summary(rows):
    print("r       old loop       /2 only     rebuild only   both changes    VQE")
    for i in [0, 1, 4, 9, 19, 38]:
        a = rows[i]
        print(f"{a['r']:.1f} {a['old_loop']:14.8g} {a['half_only']:13.8g} "
              f"{a['reset_only']:15.8f} {a['fixed']:14.8f} {a['vqe']:14.8f}")
    print("Largest absolute VQE error", format(max(r["abs_error"] for r in rows), ".3e"))
    print("Total energy evaluations", sum(r["evaluations"] for r in rows))



summary(rows)
print("Largest dense versus Pauli energy difference", max(abs(x["dense"] - x["fixed"]) for x in rows))
# Uncomment the next line to save a new CSV.
# save_csv(rows, "results/PHYS400-39-radius.csv")

# %% [markdown]
# ## 6 · What fixed the shape of the curve?
#
# On the left, a logarithmic energy axis reveals the decay in the old loop. On the right, the three ways of estimating the same energy coincide. The analytical curve is $E_0(r)=\pi(1+M/(2r))^{1/4}/32$.
#
# Halving the coefficients halves every energy on the old curve. I also have to start from the same $K$ at each step to remove the influence of all previous radii.

# %%
# Step 06. Compare the shape after each intervention. Halving the coefficients alone cannot
# remove the history dependence.
import matplotlib.pyplot as plt
def values(name):
    return np.array([a[name] for a in rows])

fig, (a, b) = plt.subplots(1, 2, figsize=(11.8, 4.5), layout="constrained")
r = values("r")
for col, text, color, ls in [
    ("old_loop", "Old loop", "#ad4933", "-"),
    ("half_only", "Halve coefficients only", "#97651e", "--"),
    ("reset_only", "Rebuild only", "#6860a6", ":"),
    ("fixed", "Both changes", "#057768", "-")]:
    a.plot(r, values(col), label=text, lw=2.2, color=color, ls=ls)
a.set_yscale("log")
a.set_title("Exact minima of the four operators")
a.set_ylabel("Energy in model units")
b.plot(r, values("dense"), color="#193860", lw=2.7, label="Dense matrix")
b.scatter(r, values("fixed"), color="#057768", s=27, label="Corrected Pauli")
b.scatter(r, values("vqe"), s=57, facecolors="none", edgecolors="#cc5a25", label="VQE · SLSQP")
b.set_title("Independent runs at each radius")
for axis in [a, b]:
    axis.set_xlabel("Radius parameter r")
    axis.grid(alpha=0.18)
    axis.spines[["top", "right"]].set_visible(False)
    axis.legend(frameon=False, fontsize=9)
plt.show()

# %% [markdown]
# ### What I found
#
# I kept the grid and momentum convention of my poster. At $r=1$, halving only the Pauli coefficients gives about 0.022320 in a scan starting at 0.1. Applying both changes gives 0.134282. The difference comes from the earlier radii.
#
# I reconstructed the operator minima mathematically. The sampled results from 2022 remain in the archive. This check alone says nothing about Hawking radiation or information loss.
#
# [Project and license](https://github.com/Tihulu/400-Project-METU/tree/064e80fc738c0896bbe84aa4b6a245f77558c98d) · [Original loop](https://github.com/Tihulu/400-Project-METU/blob/064e80fc738c0896bbe84aa4b6a245f77558c98d/hawkingrad.py#L115-L121) · [Dense matrix](https://github.com/Tihulu/400-Project-METU/blob/064e80fc738c0896bbe84aa4b6a245f77558c98d/hawkingrad.py#L164-L170) · AGPL-3.0-only
