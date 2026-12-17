# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](modes.ipynb) · [Python source](modes.py) · [Environment](../requirements.txt)
#
#
# ## What happens when a measurement misses a site?
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/modes.tr.ipynb) · [Guide](https://github.com/Tihulu/400-Project-METU/blob/main/further/modern.md) · [Python](https://github.com/Tihulu/400-Project-METU/blob/main/further/modern.py) · [CSV](https://github.com/Tihulu/400-Project-METU/blob/main/further/modern.csv)
#
# **What I measure here.** I approximate the lowest eigenvalue of a 16-site radial shell. The second derivative uses proper distance. I compare projection onto sine modes with selection of sites from samples. Here four qubits label positions. In Eq. 12 the same number of qubits carried three overlapping momentum blocks.
#
# $$
# H_{\rm shell}u=\frac{-u^{\prime\prime}+(M/R^3)u}{2m}
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# I’ll use four qubits in two ways. First I’ll reconstruct a Hamiltonian in four smooth spatial modes. Then I’ll measure positions and see how much of the same wavefunction I can recover from the sites that turn up. Both use a local Qiskit simulator.
#
# Open the [full repository](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md) with its notebook environment, then run all cells. This is the exterior shell extension. The [2022 radius scan and its corrections](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/two-scripts.ipynb) use a different Hamiltonian.

# %% [markdown]
# ## 1 · Set the reference energy
#
# On a fixed spatial slice, a spinless probe of mass $m=1$ moves between walls at areal radii $2.5M$ and $6M$, with $M=5$ and $G=c=\hbar=1$. The [s-wave derivation](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian.ipynb) gives the radial operator below for the reduced wavefunction $u$, zero at both walls. The coordinate $s$ measures proper radial distance.
#
# $$
# ds=\frac{dR}{\sqrt{1-2M/R}},\qquad
# Hu=\frac1{2m}\left(-\frac{d^2u}{ds^2}+\frac{M}{R^3}u\right).
# $$
#
# With 16 interior sites, spacing $h$ is the proper width divided by 17. I check the matrix entries and find the minimum $E_0$ on this grid. The columns of $S$ are the normalized flat-box modes.
#
# $$
# \begin{aligned}
# H_{jj}&=\frac{2/h^2+M/R_j^3}{2m},\quad H_{j,j+1}=H_{j+1,j}=-\frac1{2mh^2},\\
# S_{jk}&=\sqrt{2/17}\sin(\pi jk/17),\qquad j,k=1,\ldots,16 .
# \end{aligned}
# $$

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

# Step 01. Assemble a radial reference on the fixed shell and solve the full grid before
# selecting a trial space.
from pathlib import Path
import csv
import sys
import numpy as np
from numpy.testing import assert_allclose
import matplotlib.pyplot as plt
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector

root = next(d for d in (Path.cwd(), *Path.cwd().parents)
            if (d / "further/modern.py").is_file())
sys.path.insert(0, str(root))
from further import hamiltonian, modern

H, S, E0 = modern.shell_problem()
s, R, _, _ = hamiltonian.shell(16)
h = s[0]
assert_allclose(H.diagonal(), (2 / h**2 + 5 / R**3) / 2)
assert_allclose(H.diagonal(1), -1 / (2 * h**2))
assert_allclose(S.T @ S, np.eye(16), atol=1e-14)
assert_allclose(E0, np.linalg.eigvalsh(H)[0], rtol=0, atol=1e-14)
print(f"E₀ = {E0:.12f}")

# %% [markdown]
# ## 2 · Reconstruct a four-mode Hamiltonian
#
# For each Pauli string $P$, the coefficient is $c_P=\mathrm{Tr}(PH)/16$. I evaluate the energy $E(v)=\sum_P c_P\langle v\vert P\vert v\rangle$ on ideal statevectors. First prepare the amplitudes on the two lowest bits, then apply $S$ to all four qubits.
#
# The trick is interference. For a real symmetric block $B$ an equal superposition exposes an off-diagonal entry. Four modes and six pairs suffice. This adapts a [contracted VQE idea](https://arxiv.org/abs/1901.01234) to a fixed basis.
#
# $$
# B_{ii}=E(S_i),\qquad
# B_{ij}=E\!\left(\frac{S_i+S_j}{\sqrt2}\right)-\frac{B_{ii}+B_{jj}}2 .
# $$

# %%
# Step 02. Project onto the first four sine modes. Express that smaller matrix in Pauli
# operators and evaluate a trial state.
op = SparsePauliOp.from_operator(Operator(H), atol=1e-13, rtol=0)

def energy(weights):
    circuit = QuantumCircuit(4)
    circuit.prepare_state(weights.tolist(), [0, 1])
    circuit.unitary(S, range(4), label="sine")
    return Statevector.from_instruction(circuit).expectation_value(op).real

basis = np.eye(4)
B = np.diag([energy(v) for v in basis])
for i in range(4):
    for j in range(i):
        plus = energy((basis[i] + basis[j]) / np.sqrt(2))
        B[i, j] = B[j, i] = plus - (B[i, i] + B[j, j]) / 2

# Check every entry against a direct change of basis.
assert_allclose(B, S[:, :4].T @ H @ S[:, :4], atol=1e-13, rtol=0)
print(f"{len(op)} Pauli terms")
print(np.array2string(B, precision=8, suppress_small=True))

# %% [markdown]
# ## 3 · What did the extra modes buy?
#
# The earlier shell VQE varies one angle. The new block lets all four real coefficients vary. I compare both minima with the same exact grid energy.
#
# $$
# \begin{aligned}
# u_\theta &= \cos(\theta/2)S_1+\sin(\theta/2)S_2,\qquad
# E_2=\min_\theta E(u_\theta),\\
# E_4 &= \min_{\lVert c\rVert=1}c^\mathsf{T}Bc=\lambda_{\min}(B),\quad
# E_0\le E_4\le E_2 .
# \end{aligned}
# $$

# %%
# Step 03. Separate the improvement from extra modes from the optimizer error by comparing both
# variational spaces to their exact minima.
vqe = hamiltonian.shell_vqe()
E2 = vqe["vqe"]
E4 = np.linalg.eigvalsh(B)[0]
assert_allclose(E2, np.linalg.eigvalsh(B[:2, :2])[0], atol=1e-12, rtol=0)
assert E0 <= E4 <= E2
for label, value in [("VQE", E2), ("B", E4), ("H", E0)]:
    print(f"{label:>3}   E = {value:.12f}   |E − E₀| = {abs(value-E0):.3e}")
print(f"Error ratio = {(E2-E0)/(E4-E0):.1f}")
print(f"Energy evaluations    VQE: {vqe['evaluations']}    B: 10")

# %% [markdown]
# ## 4 · Let the measurements pick the sites
#
# For [sample-based quantum diagonalization](https://arxiv.org/abs/2405.05068) I start from the first sine mode, the same VQE circuit at $\theta=0$. Each measurement returns a four-bit site label. I chose 32 shots and seed 404 to show a run with a gap in the middle. In Python the first interior site has index 0.
#
# $$
# p_j=|S_{j1}|^2,\qquad A=\{j\mid n_j>0\}.
# $$
#
# Keep the distinct sites $A$ with nonzero counts $n_j$. Diagonalize the corresponding submatrix and fill the missing components with zeros. The full residual $r$ tells us where the discarded sites couple to the solution.
#
# $$
# H_{AA}c=E_Ac,\qquad u_A=c,\qquad u_{\bar A}=0,\qquad r=Hu-E_Au .
# $$
#
# I adapt [Miura’s selection rule](https://arxiv.org/abs/2603.13536) to add the highest-scoring missing site and solve again, up to twice. This costs extra classical work without further measurements.
#
# $$
# a_k=\frac{|r_k|^2}{\max(|H_{kk}-E_A|,10^{-12})},\qquad k\notin A.
# $$

# %%
# Step 04. Sample candidate sites and diagonalize only on their span. Expanding nested sets
# cannot increase the Ritz minimum.
shots, seed = 32, 404
state = hamiltonian.trial(0, S)
sites = modern.sample_sites(state, shots, seed)
counts = np.bincount(sites, minlength=16)
fits = list(modern.expand(H, sites, additions=2))
print("Counts per site", counts)
for fit in fits:
    missing = np.setdiff1d(np.arange(16), fit.indices)
    print(f"E = {fit.energy:.9f}    ‖r‖ = {np.linalg.norm(fit.residual):.5f}    "
          f"missing = {missing.tolist()}")
assert np.all(np.diff([fit.energy for fit in fits]) <= 1e-13)

# %% [markdown]
# ## 5 · See the missing site
#
# I plot the probabilities of the normalized projected solutions and of the exact 16-site eigenvector. The bars above show raw measurements. The curves below come from the eigenvectors, so their heights can change even at sites we measured.
#
# $$
# P_j^{(A)}=|u_j|^2,\qquad \sum_j P_j^{(A)}=1 .
# $$

# %%
# Step 05. Compare ground-state amplitudes and sampled support. A missing site can interrupt the
# coupling between neighbouring sites.
x = np.arange(16)
ground = np.linalg.eigh(H)[1][:, 0]
fig, (top, ax) = plt.subplots(2, 1, figsize=(8.6, 5.2), sharex=True,
                              height_ratios=(1, 2.5), layout="constrained")
top.bar(x, counts, color="#607d94", width=.68)
top.set_ylabel("Counts")
top.set_title(f"Position samples   ·   {shots} shots   ·   seed {seed}")
ax.plot(x, abs(ground)**2, "--", color="#273451", label="Exact")
ax.plot(x, abs(fits[0].vector)**2, "o-", color="#b84a28", label="Sampled sites")
ax.plot(x, abs(fits[-1].vector)**2, "s-", color="#007d76", label="After selection")
ax.set(xticks=x, xlabel="Site index", ylabel="Probability")
ax.set_ylim(bottom=-.006)
ax.legend(frameon=False, loc="upper right", fontsize=9)
for axis in (top, ax):
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", alpha=.2)
plt.show()

# %% [markdown]
# ## 6 · Was that one run typical?
#
# In the example above, a missing interior site splits the tridiagonal matrix into disconnected pieces. To see the spread across runs, I read the [saved experiment](https://github.com/Tihulu/400-Project-METU/blob/main/further/modern.csv) with 64 seeds, 400 through 463. Each smaller shot budget uses the first measurements of that seed’s sequence. I also repeat the 64-shot row from scratch.
#
# $$
# \epsilon_i=|E_{A_i}-E_0|,\quad
# \epsilon_{50}=\mathrm{median}_i\,\epsilon_i,\quad
# N_{\mathrm{full}}=\sum_i\mathbf{1}(|A_i|=16).
# $$

# %%
# Step 06. Read the distribution over repeated seeds to put the selected realization in context.
# Keep the percentile labels explicit.
with (root / "further/modern.csv").open(encoding="utf-8") as file:
    rows = {int(row["shots"]): row for row in csv.DictReader(file)}

repeat = next(modern.experiment(shots=(64,)))
for key, value in repeat.items():
    assert_allclose(float(rows[64][key]), value, atol=1e-13, rtol=1e-8)

print("Shots     Median error          Full basis")
print("          raw       active      raw    active")
for n, row in rows.items():
    print(f"{n:>5}   {float(row['sqd_err']):.2e}  {float(row['active_err']):.2e}   "
          f"{row['sqd_full']:>2}/64   {row['active_full']:>2}/64")
print(f"90th percentile after selection (64 shots) = "
      f"{float(rows[64]['active_p90']):.6f}")

# %% [markdown]
# ## What I take from the comparison
#
# At 64 shots the median after selection is essentially zero because 35 of 64 runs recovered all 16 sites. Those runs solved the full matrix. The 90th percentile still carries an error of 0.002075. Try changing the example above to 64 shots and seed 400 to see how the two missing endpoints return.
#
# For this smooth shell I would start with the sine modes. Four of them reduced the two-mode energy error by about a factor of 50. The 10 and 33 ideal energy evaluations tell us little about hardware cost. The next limitation is the [grid](https://github.com/Tihulu/400-Project-METU/blob/main/further/shell.csv). Going from 16 to 1,024 sites shifts the reference by about $2.15\times10^{-5}$, far above the remaining four-mode error of $1.08\times10^{-9}$.
