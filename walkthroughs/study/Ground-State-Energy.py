# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](Ground-State-Energy.ipynb) · [Python source](Ground-State-Energy.py) · [Environment](../requirements.txt)
#
#
# *Annotated teaching edition · 17 December 2026 · AGPL-3.0-only. This edition adds code comments, local checks and a script equivalent to the notebook.*
#
# **Çağıl Benibol** · University of Cologne
#
# **English** · [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/study/Ground-State-Energy.tr.ipynb) · [Paper (PDF)](https://github.com/Tihulu/400-Project-METU/blob/main/study/paper/Ground-State-Energy.pdf)
#
# **When we change the radius, does the particle settle into a different quantum state?** A graph of energy against radius leaves this question open. We will calculate both the energy and the state, first on paper and then with a simulated four-qubit circuit.
#
# Each radius defines a separate, static problem. We keep the source mass fixed at $M=5$ and compare 39 radii from $0.1$ to $3.9$. All quantities are in model units.
#
# Use the common Python environment in the source guide. We fit all 39 radii first and load the reference energies only afterwards.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "study").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "study"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Step 01 · Set up the matrix calculations, Qiskit statevectors and a constrained optimizer.
import numpy as np
import scipy
import qiskit
from itertools import product
from scipy.optimize import minimize
from qiskit.circuit.library import n_local
from qiskit.quantum_info import Pauli, SparsePauliOp, Statevector

# Record versions so small floating-point changes can be traced to the environment.
print("NumPy", np.__version__, "· SciPy", scipy.__version__, "· Qiskit", qiskit.__version__)

# %% [markdown]
# ## 1 · What energy are we minimizing?
#
# The Hamiltonian $H$ assigns a mean energy $\langle\psi|H|\psi\rangle$ to each normalized state. Its smallest eigenvalue is the lowest possible energy. A state that reaches this value is a **ground state**.
#
# We use the kinetic model of Dhaulakhandi and Behera, Eq. (5), with $G=1$ and unit particle mass. We neglect the particle’s influence on the source. Each $B_i$ represents a squared momentum.
#
# $$
# H(r,M)=s(r,M)K,\qquad
# s(r,M)=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad
# K=\frac{B_x+B_y+B_z}{2}.
# $$
#
# The fourth root is an assumption of this model. One factor of $1/2$ belongs to the radial scale $s$. The other converts the sum of squared momenta into the kinetic operator $K$. For $r=1$, the next cell computes the factor that multiplies each eigenvalue of $K$.

# %%
# Step 02 · Fix the mass and scan 39 positive radii. Keep the radius outside the Hilbert space.
M = 5.0
radii = np.arange(1, 40) / 10


def scale(r, mass):
    r = np.asarray(r, dtype=float)
    if np.any(~np.isfinite(r)) or np.any(r <= 0) or not np.isfinite(mass) or mass < 0:
        raise ValueError("r > 0, M ≥ 0")
    # This fourth-root factor is an assumption of the original model. It stays positive,
    # preserving the eigenvectors.
    return 0.5 * (1 + mass / (2 * r)) ** 0.25


print(f"s(1, 5) = {scale(1, M):.10f}")

# %% [markdown]
# ## 2 · Build one squared momentum
#
# Two qubits give four basis states, ordered $00,01,10,11$. Assign four momentum values to the diagonal of $D$. The discrete Fourier transform $F$ changes the basis. We transform back with its conjugate transpose $F^\dagger$.
#
# $$
# D_{jj}=(j-2)\sqrt{\pi/8},\qquad F_{jk}=\tfrac12 e^{2\pi i jk/4},\qquad j,k=0,1,2,3.
# $$
#
# The momentum matrix is $P=F^\dagger D F$. To get its square $B$, we multiply matrices. Dividing by $\pi/16$ makes the pattern easy to read.

# %%
# Step 03 · Represent the same four grid eigenvalues in a momentum basis.
j = np.arange(4)
D = np.diag((j - 2) * np.sqrt(np.pi / 8))
F = np.exp(2j * np.pi * np.outer(j, j) / 4) / 2
P = F.conj().T @ D @ F
# Matrix multiplication squares the operator. Elementwise squaring would change its spectrum.
B = P @ P

# Check unitarity and the basis transformation independently.
np.testing.assert_allclose(F.conj().T @ F, np.eye(4), atol=1e-14)
np.testing.assert_allclose(B, F.conj().T @ (D @ D) @ F, atol=1e-14)
print("B / (π/16)")
print(np.real_if_close(B * 16 / np.pi).round(8))

# %% [markdown]
# ## 3 · Fit three pairs on four qubits
#
# Read qubits from left to right as $q_3,q_2,q_1,q_0$. Apply $B_x$ to the first two, $B_y$ to the middle two and $B_z$ to the last two. The identity $I$ leaves the remaining qubits alone. The symbol $\otimes$ combines operators acting on different qubits.
#
# $$
#  B_x=B\otimes I\otimes I,\qquad
#  B_y=I\otimes B\otimes I,\qquad
#  B_z=I\otimes I\otimes B.
# $$
#
# The middle pair shares a qubit with each neighbor. This choice reduces the space to $2^4=16$ amplitudes. Three independent four-point axes would need $4^3=64$ amplitudes. We will see the physical consequence of this encoding in step 5.

# %%
# Step 04 · Embed three two-qubit operators in a shared four-qubit register.
I = np.eye(2)
Bx = np.kron(B, np.eye(4))
By = np.kron(np.kron(I, B), I)
Bz = np.kron(np.eye(4), B)
# Keep the kinetic factor 1/2 inside K, in addition to the factor in scale().
K = (Bx + By + Bz) / 2
np.testing.assert_allclose(K, K.conj().T, atol=1e-14)
print("K", K.shape)

# %% [markdown]
# ## 4 · Translate the matrix into Pauli operators
#
# Read the first row of the printed matrix. Its diagonal weight is 3. Flipping the right bit has weight 2, flipping the left has weight 1, and flipping both has weight 2. The Pauli matrix $X$ flips a bit, so the same four operations reproduce every row.
#
# $$
# B=\frac{\pi}{16}(3II+2IX+XI+2XX),\qquad IX=I\otimes X.
# $$
#
# To find the expansion of $K$ directly, we check all $4^4=256$ strings built from $I,X,Y,Z$. Distinct strings are orthogonal under the trace, and $\mathrm{Tr}(W^2)=16$. The coefficient of $W$ is therefore $c_W=\mathrm{Tr}(WK)/16$. We print the weights in units of $\pi/32$, then check the full matrix without rounding.

# %%
# Step 05 · Decompose the matrix using the Hilbert–Schmidt inner product.
terms = []
for letters in product("IXYZ", repeat=4):
    label = "".join(letters)
    W = Pauli(label).to_matrix()
    # Every Pauli word has squared norm 2⁴, so its trace projection must be divided by 16.
    coeff = np.trace(W @ K) / 16
    if abs(coeff) > 1e-13:
        terms.append((label, float(coeff.real)))
        print(label, f"{coeff.real * 32 / np.pi:.0f}")

# Reconstruct all matrix entries to catch a normalization or qubit-ordering error.
K_pauli = SparsePauliOp.from_list(terms)
assert len(terms) == 8
np.testing.assert_allclose(K_pauli.to_matrix(), K, atol=1e-14, rtol=0)

# %% [markdown]
# ## 5 · Find the ground state by hand
#
# Every surviving Pauli term contains only $I$ and $X$. All share the same eigenbasis. The states $|\pm\rangle=(|0\rangle\pm|1\rangle)/\sqrt2$ have $X$ eigenvalues $+1$ and $-1$. Substitute signs $a,b$ into the expansion of $B$. In units of $\pi/8$, a pair contributes
#
# $$
# f(a,b)=\frac{3+a+2b+2ab}{2}.
# $$
#
# | Pair | $++$ | $+-$ | $-+$ | $--$ |
# |---|---|---|---|---|
# | $f$ | 4 | 0 | 1 | 1 |
#
# Only $+-$ gives zero. Two adjacent pairs cannot both be $+-$ because their shared sign would have to be both negative and positive. The sum of the three integer contributions is at least 1. Reaching 1 requires two zeros. Only the two outer pairs can both vanish, so the unique ground state is $|{+}{-}{+}{-}\rangle$ with contributions $(0,1,0)$. Including the factor of $1/2$ in $K$ gives
#
# $$
# k_0=\frac{\pi}{16},\qquad E_0(r,M)=s(r,M)k_0=\frac{\pi}{32}\left(1+\frac{M}{2r}\right)^{1/4}.
# $$
#
# We can now check the state against the matrix and compare the formula with direct diagonalization at every radius.

# %%
# Step 06 · Use the simultaneous X eigenbasis as a reference before optimizing.
ground = Statevector.from_label("+-+-").data
k0 = np.pi / 16
np.testing.assert_allclose(K @ ground, k0 * ground, atol=1e-14)
# Compute each pair energy separately to see where the nonzero minimum comes from.
pair_costs = [np.vdot(ground, A @ ground).real * 8 / np.pi for A in (Bx, By, Bz)]
print("(fₓ, fᵧ, f_z) =", np.round(pair_costs, 8))


def exact_energy(r, mass):
    return scale(r, mass) * k0


def diagonalize(r, mass):
    return np.linalg.eigvalsh(scale(r, mass) * K)[0]


exact = exact_energy(radii, M)
# A separate Hermitian eigensolve checks the analytical minimum at every radius.
dense = np.array([diagonalize(r, M) for r in radii])
np.testing.assert_allclose(dense, exact, atol=1e-14, rtol=0)
print(f"E₀(1, 5) = {diagonalize(1, M):.10f}")

# %% [markdown]
# ## 6 · Ask a quantum circuit to find the minimum
#
# The variational quantum eigensolver (VQE) starts from $|0000\rangle$. Single-qubit $R_y$ rotations change amplitudes. A controlled $Z$ gate changes the sign of the $11$ component of a pair. We connect every pair in each of three rounds and end with four more rotations. That gives 16 adjustable angles.
#
# For each choice of angles, Qiskit simulates a state vector $|\psi(\theta)\rangle$. We evaluate its mean energy directly, without sampling or device noise. The mean energy is an average of the eigenvalues, so it cannot fall below the lowest one. The classical optimizer SLSQP adjusts the angles to approach that lower bound. We reserve the exact state for a check **after** the optimization.

# %%
# Step 07 · Build real trial states with rotations and CZ gates. Hold the random start fixed.
circuit = n_local(4, "ry", "cz", entanglement="full", reps=3)
start = np.random.default_rng(50).uniform(-np.pi, np.pi, circuit.num_parameters)
print(dict(circuit.count_ops()))


def state(theta):
    return Statevector.from_instruction(circuit.assign_parameters(theta)).data


def fit(r, mass):
    # Rebuild from the unscaled Pauli sum for each radius. Reusing the preceding scaled
    # operator would make the energies depend on visit order.
    H = (float(scale(r, mass)) * K_pauli).to_matrix()

    def mean_energy(theta):
        psi = state(theta)
        return float(np.vdot(psi, H @ psi).real)

    # SLSQP sees only the trial expectation. Keep the known ground energy outside the
    # objective.
    result = minimize(
        mean_energy, start.copy(), method="SLSQP", options={"ftol": 1e-12, "maxiter": 1000}
    )
    if not result.success:
        raise RuntimeError(f"r={r} · {result.message}")
    return result

# %% [markdown]
# ### Run 39 independent fits
#
# We give every radius the same starting angles and construct its Hamiltonian directly from $K$. Each fit starts from scratch. Afterward we calculate the squared overlap $|\langle {+}{-}{+}{-}|\psi\rangle|^2$. A value of 1 means the two states coincide up to a global phase.

# %%
# Step 08 · Run all 39 local fits, restarting the optimizer each time.
fits = [fit(r, M) for r in radii]
vqe = np.array([result.fun for result in fits])
# A small energy error alone need not imply high fidelity. Check the squared overlap as well.
overlap = np.array([abs(np.vdot(ground, state(result.x))) ** 2 for result in fits])
errors = np.abs(vqe - dense)
print("  r      E₀         VQE       |VQE − E_dense|")
for i in [0, 4, 9, 19, 29, 38]:
    print(f"{radii[i]:3.1f}   {dense[i]:.8f}  {vqe[i]:.8f}    {errors[i]:.2e}")
print(f"max |ΔE| = {errors.max():.3e}   ·   r = {radii[errors.argmax()]:.1f}")
print(f"min F = {overlap.min():.12f}   ·   Σ n_eval = {sum(f.nfev for f in fits)}")
# Use a worst-case test so the displayed subset cannot hide a failed fit.
assert errors.max() < 1e-9 and overlap.min() > 1 - 1e-8

# %% [markdown]
# ## 7 · Check the curve against the recorded run
#
# The [reference table](https://github.com/Tihulu/400-Project-METU/blob/main/further/PHYS400-39-radius.csv) gives a maximum absolute VQE error of $4.59\times10^{-13}$ at $r=0.8$. We compare all 39 energies. Rounding and library versions can change the optimizer's last steps, so we allow $10^{-9}$ model units between runs.
#
# The cell reads the CSV in a repository checkout. A standalone copy uses the same 39 recorded VQE values embedded below. Neither source enters the optimization.

# %%
# Step 09 · Audit the computed energies against the archived run after all fits have finished.
from pathlib import Path

table = Path("further/PHYS400-39-radius.csv")
csv_file = next((p for p in (table, Path("..") / table) if p.is_file()), None)
if csv_file is not None:
    data = np.genfromtxt(csv_file, delimiter=",", names=True)
    np.testing.assert_allclose(data["r"], radii, atol=1e-14, rtol=0)
    np.testing.assert_allclose(data["dense"], dense, atol=1e-14, rtol=0)
    np.testing.assert_allclose(abs(data["vqe"] - data["dense"]), data["abs_error"], atol=2e-16)
    recorded = data["vqe"]
else:
    # The embedded fallback is the same historical table for readers working without the CSV.
    recorded = np.array(
        [
            0.2216885339536888,
            0.1881842777214409,
            0.1715967619994395,
            0.1610958660764996,
            0.153651819343971,
            0.148013901120942,
            0.1435532003252037,
            0.1399122956952104,
            0.1368702297541174,
            0.1342817230979733,
            0.1320466380108146,
            0.1300933250300404,
            0.1283689401176554,
            0.1268335175623303,
            0.1254561851477075,
            0.1242126601835173,
            0.1230835423102568,
            0.1220531189839668,
            0.1211085106210593,
            0.1202390465777569,
            0.1194358015778011,
            0.1186912459016584,
            0.1179989776891918,
            0.1173535154685953,
            0.1167501355028774,
            0.1161847429296961,
            0.115653768690127,
            0.1151540863558117,
            0.1146829444655806,
            0.114237911064967,
            0.1138168279285375,
            0.1134177725330006,
            0.1130390262692218,
            0.1126790477280033,
            0.1123364501245343,
            0.112009982127417,
            0.1116985115020901,
            0.1114010110938387,
            0.1111165467655781,
        ]
    )

np.testing.assert_allclose(recorded, vqe, atol=1e-9, rtol=0)
print(f"max |E_VQE − E_ref| = {np.max(abs(vqe - recorded)):.3e}")

# %% [markdown]
# ### Separate the energy scale from the state
#
# On the left, check whether the circuit follows the exact energy. On the right, divide out $s$ at every radius. If the entire energy shift comes from this factor, every point must fall on $\pi/16$.

# %%
# Step 10 · Plot the analytic curve and independent fits side by side with their rescaled
# energies.
import matplotlib.pyplot as plt

r = np.linspace(radii.min(), radii.max(), 401)
fig, (left, right) = plt.subplots(1, 2, figsize=(9.4, 3.5), layout="constrained")
line = dict(color="#18475D", linewidth=2)
dots = dict(s=21, facecolors="#fffbf6", edgecolors="#B2461B", linewidths=1.2, zorder=3)
left.plot(r, exact_energy(r, M), label="Exact", **line)
left.scatter(radii, vqe, label="VQE", **dots)
left.set(ylabel="E₀ (model units)", title="A   Ground-state energy")
# Dividing by the known positive factor should collapse every point onto π/16.
right.axhline(k0, label="π/16", **line)
right.scatter(radii, vqe / scale(radii, M), label="VQE / s", **dots)
right.set(ylabel="E₀ / s", title="B   Energy divided by the scale", ylim=(0.17, 0.22))
for ax in (left, right):
    ax.set_xlabel("Radius r")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dde6ea")
    ax.legend(frameon=False, loc="upper right", ncol=2)
plt.show()

# %% [markdown]
# ## 8 · What changes with radius?
#
# **The ground energy changes. The ground state stays the same.** Multiplication by a positive scalar preserves all eigenvectors and the order of the eigenvalues. The large overlaps in step 6 check this directly. One optimized state would therefore be enough for the entire curve. The 39 independent fits test the solver at different energy scales.
#
# Two simple checks isolate the reasons for the result.
#
# - Set $M=0$. The radial dependence vanishes and the energy stays at $\pi/32$.
# - Give each momentum its own pair of qubits. All three pairs can then use $+-$, so their combined minimum is zero. The nonzero minimum on four qubits comes from sharing qubits. Values near $10^{-15}$ in the six-qubit calculation are numerical roundoff.

# %%
# Step 11 · Test two controls, first the zero-mass limit and then independent qubit pairs.
flat = np.array([diagonalize(r, 0) for r in radii])
np.testing.assert_allclose(flat, np.pi / 32, atol=1e-14, rtol=0)

I4 = np.eye(4)
# Six qubits give each dimension a separate pair. Their zero-energy eigenstates can then coexist.
K6 = (np.kron(B, np.eye(16)) + np.kron(I4, np.kron(B, I4)) + np.kron(np.eye(16), B)) / 2
k6 = np.linalg.eigvalsh(K6)[0]
np.testing.assert_allclose(k6, 0, atol=1e-14)
print(f"E₀(r, 0) = {flat[0]:.10f}   ·   min K₄ = {k0:.10f}   ·   min K₆ ≈ {k6:.2e}")

# %% [markdown]
# ### Is the input radius a physical distance?
#
# An isotropic coordinate $r$ labels a sphere whose area is $4\pi R^2$. On a Schwarzschild spatial slice, its **areal radius** is
#
# $$
# R=r\left(1+\frac{M}{2r}\right)^2.
# $$
#
# At $M=5$, $R$ reaches its minimum at $r=2.5$. The two sides of this minimum describe two exterior branches. Compare $r=2$ and $r=3.125$. They give the same area, yet the assumed energy scale gives different answers. The scan therefore cannot describe the energy as a function of sphere area alone.

# %%
# Step 12 · Map two isotropic coordinates to one areal radius and compare the model energies.
r_pair = np.array([2.0, 3.125])
R_pair = r_pair * (1 + M / (2 * r_pair)) ** 2
# If energy depended only on the physical sphere size, these two values would agree.
E_pair = exact_energy(r_pair, M)
np.testing.assert_allclose(R_pair[0], R_pair[1], atol=1e-14)
print("r =", r_pair, "   R =", R_pair)
print(f"E₀(2, 5) / E₀(3.125, 5) = {E_pair[0] / E_pair[1]:.6f}")

# %% [markdown]
# ### Where does geometry enter next?
#
# Here $r$ labels a fixed Hamiltonian. We have calculated a particle energy. Inferring an outgoing radiation spectrum would require a model of field modes and their occupation.
#
# To make position affect the shape of the ground state, put the particle between two spherical walls and move the walls together while keeping their proper separation fixed. The geometry then varies **across** the region occupied by the particle. How much does the energy differ from a flat box of the same proper width?
#
# [Explore the spherical shell](https://tihulu.github.io/400-Project-METU/lab/#geometry) · [Run the shell notebook](https://github.com/Tihulu/400-Project-METU/blob/main/lab/walkthrough.ipynb) · [Read the paper](https://github.com/Tihulu/400-Project-METU/blob/main/study/paper/Ground-State-Energy.pdf)
#
# **Method references**  
# R. Dhaulakhandi and B. K. Behera, *Quantum Simulation of Hawking Radiation Using VQE Algorithm on IBM Quantum Computer* (2021), Eq. (5).  
# A. Peruzzo et al., [A variational eigenvalue solver on a photonic quantum processor](https://doi.org/10.1038/ncomms5213), *Nature Communications* **5**, 4213 (2014).  
# B. Brügmann, [Adaptive mesh and geodesically sliced Schwarzschild spacetime in 3+1 dimensions](https://doi.org/10.1103/PhysRevD.54.7361), *Physical Review D* **54**, 7361 (1996).
