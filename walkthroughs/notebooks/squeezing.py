# %% [markdown]
# # Hawking pairs · Can I start from the vacuum?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](squeezing.ipynb) · [Python source](squeezing.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](squeezing.py) · Run the cells in order. The numbered comments match the Python file.
#
# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# **What I measure here.** I use $z$ here for the squeezing strength to distinguish it from the radius in Eq. 5. I evolve the vacuum and compare the resulting pairs with a variationally prepared state. I inspect occupation and coherence before scattering.
#
# $$
# U(z)=\exp[z(a^\dagger b^\dagger-ab)],\qquad \tanh z=e^{-\omega/(2T_H)}
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# In 2022 I estimated the ground energy of a test particle. In the [thermal VQE notebook](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I changed the question and prepared a mode with a prescribed occupation distribution. Here I start from two empty modes and apply the transformation that mixes creation and annihilation operators. **Will both experiments give the same answer on six qubits?**
#
# Keep the full checkout and follow the [Python 3.12 setup](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md). Select **Restart Kernel and Run All Cells**. I use Qiskit on a local CPU. The only sampled measurements are in the entanglement test. To run all 90 cases from the repository root, use `python further/squeezing.py --out results/squeezing.csv`.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/squeezing.tr.ipynb) · [Circuit](https://github.com/Tihulu/400-Project-METU/blob/main/further/squeezing.py) · [Saved sweep](https://github.com/Tihulu/400-Project-METU/blob/main/further/squeezing.csv) · [Test particle](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian.ipynb)

# %% [markdown]
# ## 1 · Where does the squeezing strength come from?
#
# Take a fixed Schwarzschild black hole of mass $M$ and a free, real, massless scalar field. Consider one frequency $\omega$ in the outgoing sector before scattering, with no incoming particles. In units $G=c=\hbar=k_B=1$, I supply the semiclassical [Hawking temperature](https://doi.org/10.1007/BF02345020).
#
# $$
# w=M\omega,\qquad T_H=\frac{1}{8\pi M},\qquad
# \lambda=e^{-\omega/(2T_H)}=e^{-4\pi w},\qquad
# \zeta=\operatorname{artanh}\lambda.
# $$
#
# Let $a$ annihilate a quantum in the outgoing mode and $b$ annihilate one in the partner mode. In a phase convention with real positive pair amplitudes, the incoming vacuum is annihilated by both operators below. I follow [Agulló, Brady & Kranas, Eq. (1) and Fig. 1](https://arxiv.org/pdf/2209.09980#page=3) and [Wang et al., Eq. (11)](https://arxiv.org/pdf/1511.07572#page=3).
#
# $$
# \tilde a=a\cosh\zeta-b^\dagger\sinh\zeta,\qquad
# \tilde b=b\cosh\zeta-a^\dagger\sinh\zeta.
# $$
#
# Write $\lvert \Psi\rangle=\sum_n c_n\lvert n,n\rangle$. Setting the coefficient of $\lvert n,n+1\rangle$ in $\tilde a\lvert \Psi\rangle$ to zero gives $c_{n+1}/c_n=\tanh\zeta=\lambda$. Normalization now fixes the whole state. Tracing over the partner leaves a geometric distribution with ratio $q=\lambda^2$.
#
# $$
# |\Psi\rangle=\sqrt{1-q}\sum_{n=0}^\infty q^{n/2}|n,n\rangle,\qquad
# \bar n_\infty=\frac{q}{1-q}=\sinh^2\zeta.
# $$
#
# I start at the lowest frequency in my scan, $w=0.02$. Many occupation levels matter here. The dimensionless parameter $\zeta$ measures the mixing of modes. The exercise keeps the mass fixed throughout.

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

# Computation 01 · Translate the geometric mode ratio into a squeezing strength.
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm
import matplotlib.pyplot as plt
from qiskit.quantum_info import Statevector, partial_trace

# Find the checkout from its root or from notebooks/.
root = next((p for p in (Path.cwd(), *Path.cwd().parents)
             if (p / "further" / "squeezing.py").is_file()), None)
if root is None:
    raise FileNotFoundError("Open the full project checkout.")
sys.path.insert(0, str(root / "further"))
import squeezing as sq
import pair_vqe as pv
import hawking

w = 0.02
# Match tanh(ζ) to the ratio of successive pair amplitudes.
zeta = np.arctanh(np.exp(-4 * np.pi * w))
q = np.exp(-8 * np.pi * w)
# Check the infinite-dimensional formula for the mean against the Bose occupation.
n_inf = np.sinh(zeta)**2
np.testing.assert_allclose([zeta, n_inf], [sq.strength(w), hawking.occupation(w)])
print(f"Mω = {w:.2f}    ζ = {zeta:.8f}    q = {q:.8f}    ⟨N⟩∞ = {n_inf:.8f}")

# %% [markdown]
# ## 2 · The reference I gave VQE
#
# With $k$ qubits per mode I can represent $D=2^k$ occupations. The [variational calculation](https://github.com/Tihulu/400-Project-METU/blob/main/further/pair_vqe.py) removes $n\ge D$, then normalizes the remaining weights. Binary digit $j$ contributes $2^j$ to $n$ when set. Each pair of matching digits therefore has its own target $\lvert \phi_j\rangle$.
#
# $$
# p_n^{(D)}=\frac{(1-q)q^n}{1-q^D},\quad
# |\phi_j\rangle=\frac{|00\rangle+\lambda^{2^j}|11\rangle}
# {\sqrt{1+\lambda^{2^{j+1}}}},\qquad
# H_{\rm prep}=\sum_{j=0}^{k-1}(I-|\phi_j\rangle\langle\phi_j|).
# $$
#
# The VQE cost has minimum zero by construction. I need the number operator on the first register to measure the occupation. I fit the angles with Rotosolve using exact expectations, then compare the result with the geometric sum.
#
# $$
# N_A=\sum_{j=0}^{k-1}2^j\frac{I-Z_j}{2},\qquad
# \bar n_D=\sum_{n=0}^{D-1}n p_n^{(D)}
# =\bar n_\infty-\frac{Dq^D}{1-q^D}.
# $$

# %%
# Computation 02 · Prepare the normalized truncated distribution for a finite-dimensional comparison.
bits, steps = 3, 32
D = 2**bits
n = np.arange(D)
# Remove the tail above D−1 and normalize the retained probabilities.
p_cut = (1 - q) * q**n / (1 - q**D)
# Minimize the parent Hamiltonian and then evaluate the number operator separately.
theta, history = pv.optimize(pv.parent(w, bits))
fitted = Statevector.from_instruction(pv.circuit(theta))
n_vqe = fitted.expectation_value(pv.number_op(bits)).real
# Verify the full output distribution, since two different states can have the same mean.
np.testing.assert_allclose(fitted.probabilities(list(range(bits))), p_cut, atol=1e-13)
np.testing.assert_allclose(n_vqe, n_inf - D * q**D / (1 - q**D))
print(f"D = {D}    ⟨H_prep⟩ = {history[-1]:.2e}    ⟨N⟩VQE = {n_vqe:.8f}")

# %% [markdown]
# ## 3 · What changes when I truncate the generator?
#
# I now replace the optimization with a unitary transformation. In the infinite space, $U a U^\dagger=\tilde a$ and similarly for $b$. Applying $U$ to the product vacuum gives the pair state in section 1. The Hermitian generator $iG$ acts along the squeezing parameter.
#
# $$
# G=a^\dagger b^\dagger-ab,\qquad G^\dagger=-G,\qquad
# U(\zeta)=e^{\zeta G}=e^{-i\zeta(iG)}.
# $$
#
# Each creation operator contributes $\sqrt{n+1}$, so the pair amplitude is multiplied by $n+1$. The number difference stays zero. I can work on $D$ matched states $\lvert n\rangle_c\equiv\lvert n,n\rangle$ instead of allocating $D^2$ amplitudes for the evolution.
#
# $$
# G|n,n\rangle=(n+1)|n+1,n+1\rangle-n|n-1,n-1\rangle,
# $$
#
# $$
# G_D=\sum_{n=0}^{D-2}(n+1)
# \big(|n+1\rangle_c\langle n|_c-|n\rangle_c\langle n+1|_c\big).
# $$
#
# At the top the coupling from $D-1$ to $D$ is missing. This changes amplitudes at lower levels as well. Projecting the final state and projecting the generator are different operations. I first compute a dense reference for this small problem.

# %%
# Computation 03 · Compare truncating the generator with truncating the output probability law.
# Only one pair can be created or removed at a time.
up = np.diag(n[1:].astype(float), k=-1)
# The antisymmetric difference generates an orthogonal evolution in this real basis.
G = up - up.T
np.testing.assert_allclose(G, sq.generator(bits))
np.testing.assert_allclose(G.T, -G)
vacuum = np.eye(D)[:, 0]
# Exponentiate the finite generator on the vacuum before taking any probabilities.
psi_generator = expm(zeta * G) @ vacuum
p_generator = abs(psi_generator)**2
# Form the number expectation in the pair subspace using one occupation per pair.
n_generator = n @ p_generator
np.testing.assert_allclose(p_generator.sum(), 1)
print("G[:4, :4] =\n", G[:4, :4])
print(f"⟨N⟩VQE = {n_vqe:.8f}    ⟨N⟩G = {n_generator:.8f}    ⟨N⟩∞ = {n_inf:.8f}")

# %% [markdown]
# ## 4 · How can a gate move one pair?
#
# Split the links $n\leftrightarrow n+1$ by the parity of their lower endpoint. Links within each group are disjoint, so their rotations commute. For $L$ steps, the [symmetric second-order formula of Childs & Su, Example 2](https://arxiv.org/pdf/1901.00564#page=9) gives 
#
# $$
# G_D=G_e+G_o,\qquad h=\frac{\zeta}{L},\qquad
# U_L=\left(e^{hG_e/2}e^{hG_o}e^{hG_e/2}\right)^L.
# $$
#
# In a layer of width $\delta$ each edge rotates by $\alpha=(n+1)\delta$. I encode $n$ in Gray order so that adjacent labels differ by one bit. Qiskit’s $R_y$ uses half angles. I control the rotation on the unchanged bits and reverse its sign when the target flips from 1 to 0.
#
# $$
# R_y(2\alpha)=\begin{pmatrix}\cos\alpha&-\sin\alpha\\ \sin\alpha&\cos\alpha\end{pmatrix},
# \quad g(n)=n\oplus\lfloor n/2\rfloor .
# $$
#
# I draw a small example with four levels and one step. The controlled rotations act on the two low bits. One controlled X decodes Gray labels. Two more expose both occupations via $\lvert 0\rangle_B\lvert n\rangle_A\mapsto\lvert n\rangle_B\lvert n\rangle_A$. For a superposition this produces an entangled state.

# %%
# Computation 04 · Use Gray order to represent a transition between neighboring occupations.
gray = [x ^ (x >> 1) for x in range(4)]
print("Gray   ", " → ".join(f"{g:02b}" for g in gray))
# Each allowed neighbor transition changes exactly one bit in this representation.
assert all((i ^ j).bit_count() == 1 for i, j in zip(gray, gray[1:]))
# Display a two-bit example so the controlled rotations can be inspected gate by gate.
print(sq.circuit(w, bits=2, steps=1).draw(output="text", fold=-1))

# %% [markdown]
# ## 5 · Compare the gates to a matrix exponential
#
# I use $k=3$ bits per register and $L=32$ steps. In Qiskit’s order $\lvert B\rangle\lvert A\rangle$, the matching amplitudes sit on the diagonal when I reshape the state into a $D\times D$ matrix. This lets me check both the bit order and the full complex amplitudes against an independent split matrix calculation.
#
# $$
# v_n=\langle n,n|\Psi_L\rangle,\quad p_n=|v_n|^2,\quad
# \bar n_L=\sum_n n p_n,\quad
# F_G=|\langle v|e^{\zeta G_D}|0\rangle_c|^2 .
# $$
#
# The two-mode state is pure. A single mode has a diagonal reduced state $\rho_A$ because all partner labels are orthogonal. Its entropy $S_A$ measures the entanglement of this encoded pair.
#
# $$
# \rho_A=\operatorname{Tr}_B|\Psi_L\rangle\langle\Psi_L|
# =\sum_n p_n|n\rangle\langle n|,\quad
# S_A=-\sum_{p_n>0}p_n\log_2 p_n .
# $$

# %%
# Computation 05 · Construct a symmetric product formula and compare quantum amplitudes with its matrix form.
# Build both halves of the product formula independently of the gate code.
even_up = np.diag(n[1:].astype(float) * (n[:-1] % 2 == 0), k=-1)
even = even_up - even_up.T
# Use two nonoverlapping sets of adjacent edges. The generators for the sets need not commute.
odd = G - even
h = zeta / steps
# Place a symmetric half step on each side of the full odd-edge evolution.
half = expm(h * even / 2)
split = np.linalg.matrix_power(half @ expm(h * odd) @ half, steps) @ vacuum

qc = sq.circuit(w, bits=bits, steps=steps)
state = Statevector.from_instruction(qc)
# Extract the equal-occupation amplitudes |n,n⟩ in Qiskit ordering.
v = state.data.reshape(D, D).diagonal()
np.testing.assert_allclose(v, split, atol=1e-12)
p = abs(v)**2
np.testing.assert_allclose(p.sum(), 1, atol=1e-12)
# Discard register B and check the reduced state against the matched probabilities.
rho_a = partial_trace(state, list(range(bits, 2 * bits))).data
np.testing.assert_allclose(rho_a, np.diag(p), atol=1e-12)
entropy = -p[p > 0] @ np.log2(p[p > 0])
n_circuit = n @ p
# Score the gate result against the unsplit finite evolution.
fidelity = abs(np.vdot(psi_generator, v))**2
print(f"⟨N⟩ = {n_circuit:.8f}    F_G = {fidelity:.9f}    S(A) = {entropy:.6f} bit")
print("n      VQE         exp(ζG)     Qiskit")
for i in n:
    print(f"{i}   {p_cut[i]:.8f}  {p_generator[i]:.8f}  {p[i]:.8f}")

# %% [markdown]
# ## 6 · Would identical number counts prove entanglement?
#
# The coherent state and the mixture below give exactly the same number counts. The mixture can be prepared by drawing $n$ classically and writing it on both registers. Its single-mode entropy is identical even though the joint state is separable.
#
# $$
# |\Psi_L\rangle=\sum_n v_n|n,n\rangle,\qquad
# \rho_{\rm mix}=\sum_n p_n|n,n\rangle\langle n,n|.
# $$
#
# To detect coherence I keep the least significant bit of each mode. For the [Bell-state witness of Sun et al., Eqs. (1)–(3)](https://arxiv.org/pdf/1911.00599#page=2) I measure the same axis on both bits in each batch. Equal outcomes count as $+1$ and opposite outcomes as $-1$.
#
# $$
# |\Phi^+\rangle=\frac{|00\rangle+|11\rangle}{\sqrt2},\qquad
# F_{\Phi^+}=\frac{1+\langle XX\rangle-\langle YY\rangle+\langle ZZ\rangle}{4}.
# $$
#
# For a product state the squared overlap with $\lvert \Phi^+\rangle$ is at most $1/2$ by Cauchy–Schwarz. Averaging over product states preserves this bound. A value above $1/2$ witnesses entanglement of these two bits. The dephased mixture gives $XX=YY=0$ and $ZZ=1$ in expectation, exactly at the bound. I compare the exact result with three independent batches of $S=4096$ simulated shots.
#
# $$
# \widehat C_j=\frac{N_{\rm equal}-N_{\rm different}}{S},\qquad
# \widehat{\mathrm{SE}}(\widehat F)=\frac14
# \sqrt{\sum_{j=X,Y,Z}\frac{1-\widehat C_j^2}{S-1}} .
# $$

# %%
# Computation 06 · Measure a coherence witness with independently seeded X, Y and Z samples.
shots = 4096
measured = []
for j, axis in enumerate("XYZ"):
    # A fresh circuit keeps basis rotations from leaking into the next sample.
    rotated = qc.copy()
    for bit in (0, bits):
        # Rotate X or Y into Z before reading the two low bits.
        if axis == "Y":
            rotated.sdg(bit)
        if axis != "Z":
            rotated.h(bit)
    sample = Statevector.from_instruction(rotated)
    sample.seed(400 + j)
    counts = sample.sample_counts(shots=shots, qargs=[0, bits])
    # Equal bits contribute +1 to the correlator and unequal bits contribute −1.
    equal = counts.get("00", 0) + counts.get("11", 0)
    measured.append(2 * equal / shots - 1)
    print(f"{axis}{axis}   {measured[-1]:+.6f}   {equal:4d}/{shots}")

xx, yy, zz = measured
# The |Φ+⟩ projector combines the three correlators with a minus sign on YY.
estimate = (1 + xx - yy + zz) / 4
# Add the independent variances for the three estimates and include the projector factor.
se = np.sqrt(np.sum(1 - np.square(measured)) / (shots - 1)) / 4
# Independent reference from the reduced two-qubit state.
discard = [j for j in range(2 * bits) if j not in (0, bits)]
rho_pair = partial_trace(state, discard).data
bell = np.array([1., 0., 0., 1.]) / np.sqrt(2)
f_bell = (bell @ rho_pair @ bell).real
# Discard off-diagonals while preserving each occupation probability as a control.
f_mix = (bell @ np.diag(rho_pair.diagonal()) @ bell).real
np.testing.assert_allclose(f_mix, 0.5, atol=1e-12)
print(f"F(Φ+)       {f_bell:.6f}    mixture   {f_mix:.6f}")
print(f"Estimate     {estimate:.6f} ± {se:.6f}   (1 SE)")

# %% [markdown]
# ## 7 · Which error does another step reduce?
#
# For fixed $D$ the symmetric product formula has global error of order $L^{-2}$ at fixed $\zeta$. The coefficient can change with $D$. I track the error against the finite matrix exponential separately from its bias against the infinite distribution. Increasing $L$ only addresses the first term.
#
# $$
# \bar n_L-\bar n_\infty=
# \underbrace{(\bar n_L-\bar n_G)}_{\text{splitting}}
# +\underbrace{(\bar n_G-\bar n_\infty)}_{\text{finite generator}},
# \qquad \bar n_G=\langle 0|e^{-\zeta G_D}N e^{\zeta G_D}|0\rangle_c .
# $$
#
# I load the [90 saved runs](https://github.com/Tihulu/400-Project-METU/blob/main/further/squeezing.csv) and recompute the selected case, including a decomposition into $R_y$ and CX gates. Counts use optimization level zero and unrestricted connectivity. Hardware routing and error correction would change the costs. The column `r` in this table means $\zeta$.

# %%
# Computation 07 · Check a fresh calculation against one row of the archived width and time-step scan.
table = np.genfromtxt(root / "further" / "squeezing.csv", names=True, delimiter=",")
assert len(table) == len(sq.FREQUENCIES) * len(sq.BITS) * len(sq.STEPS)
rows = table[np.isclose(table["w"], w)]
# Match frequency, bits and the number of splitting steps before comparing values.
chosen = rows[(rows["bits"] == bits) & (rows["steps"] == steps)]
assert len(chosen) == 1
# Run the selected circuit again. Other rows remain the original recorded trials.
trial = sq.run(w, bits, steps)
for key in ("n_circuit", "n_generator", "n_cutoff", "n_exact", "entropy_bits"):
    np.testing.assert_allclose(trial[key], chosen[key][0], atol=1e-12)
np.testing.assert_allclose([n_circuit, n_generator, n_vqe, n_inf],
                           [trial[key] for key in ("n_circuit", "n_generator", "n_cutoff", "n_exact")])
print(" D   L    ⟨N⟩        |Δ split|    |Δ total|   CX    Depth")
# At fixed step count, separate the error relative to the generator from the error relative to
# the infinite model.
for d in rows[rows["steps"] == steps]:
    value = d["n_circuit"]
    print(f"{2**int(d['bits']):2d}  {d['steps']:2.0f}  {value:.8f}   "
          f"{abs(value-d['n_generator']):.6f}    {abs(value-d['n_exact']):.6f}  "
          f"{d['cx']:4.0f}    {d['depth']:4.0f}")

# %% [markdown]
# On the left I double $L$ and compare each circuit with its own finite generator. On the right I hold $L=32$ and increase the register width. The vertical scale changes by a factor of ten at every major tick.
#
# $$
# \epsilon_L=|\bar n_L-\bar n_G|,\qquad
# \epsilon_{\infty}(x)=|x-\bar n_\infty|,\quad x\in\{\bar n_D,\bar n_G,\bar n_L\}.
# $$

# %%
# Computation 08 · Vary one numerical approximation at a time to see what each error measures.
ink, teal, amber = "#172D4D", "#027970", "#BA4A12"
fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 4.1), layout="constrained")
# Increase the number of steps with the dimension fixed within each line.
for k, color in zip(sq.BITS, (ink, teal, amber)):
    part = rows[rows["bits"] == k]
    a.semilogy(part["steps"], abs(part["n_circuit"] - part["n_generator"]),
               "o-", color=color, label=f"D = {2**k}")
a.set_xscale("log", base=2)
a.set_xticks(sq.STEPS, labels=list(map(str, sq.STEPS)))
a.set(title="Error from splitting", xlabel="Steps L", ylabel="Absolute error in ⟨N⟩")
a.legend(frameon=False)
part = rows[rows["steps"] == steps]
# For the second panel hold the step count fixed and change the cutoff in powers of two.
levels = 2**part["bits"].astype(int)
for col, label, style, color in [
        ("n_cutoff", "VQE target", "o-", ink),
        ("n_generator", "exp(ζG)", "s--", teal),
        ("n_circuit", f"Circuit  L={steps}", "^:", amber)]:
    b.semilogy(levels, abs(part[col] - n_inf), style, color=color, label=label,
               markersize=7, markerfacecolor="white", markeredgewidth=1.6)
b.set_xticks(levels)
b.set(title="Error relative to the infinite space",
      xlabel="Levels per mode D")
b.legend(frameon=False)
for ax in (a, b):
    ax.grid(axis="y", alpha=.2)
    ax.spines[["top", "right"]].set_visible(False)
fig.suptitle(f"Mω = {w:.2f}", color=ink)
plt.show()

# %% [markdown]
# ## 8 · What reaches a distant observer?
#
# Pair production is the first part of the calculation. For angular momentum $\ell$, a fraction $\Gamma_\ell$ of the outgoing quanta passes through the curvature barrier. In [Agulló et al., Eq. (2)](https://arxiv.org/pdf/2209.09980#page=5) the second transformation is a beam splitter. If its other input $d$ is in the vacuum and uncorrelated with $a$, the outgoing mean is simply attenuated.
#
# $$
# a_{\rm out}=\sqrt{\Gamma_\ell}\,a+\sqrt{1-\Gamma_\ell}\,d,\qquad
# \langle N_{\rm out}\rangle=\Gamma_\ell\bar n_L .
# $$
#
# I use the mean relation here and read $\Gamma_\ell$ from the [classical scattering calculation](https://github.com/Tihulu/400-Project-METU/blob/main/further/scattering.py). For the three partial waves sampled in the project the number spectrum per unit time and angular frequency is
#
# $$
# F_N(w)\simeq\frac{\bar n_L}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w),
# \qquad M\frac{d^2E}{dt\,d\omega}=wF_N(w).
# $$

# %%
# Computation 09 · Apply the angular transmission factors after simulating the source state.
gamma = hawking.read_transmissions(hawking.INPUT)
print("Mω      Γ₀         ⟨N⟩      Γ₀⟨N⟩       F_N        w F_N")
for row in table[(table["bits"] == bits) & (table["steps"] == steps)]:
    freq, mean = row["w"], row["n_circuit"]
    # Sum the transmitted scalar partial waves with their magnetic multiplicities.
    transmission = sum((2*l + 1) * gamma[freq, l] for l in hawking.MODES)
    # Compute the number flux per unit frequency. Multiplication by w gives the energy
    # spectrum.
    flux = mean * transmission / (2 * np.pi)
    g0 = gamma[freq, 0]
    print(f"{freq:.2f}  {g0:.6f}   {mean:.3e}   {g0*mean:.3e}   {flux:.3e}   {freq*flux:.3e}")

# %% [markdown]
# ## What I take from the comparison
#
# At $w=0.02$ I get **1.38508** from VQE and **1.48020** from 32 splitting steps on six qubits. Both agree with their respective targets once I account for the step error. The common infinite-space prediction is **1.53115**. At the same step count, moving to eight qubits gives **1.52652** and increases the CX count from **393 to 1,039**. The spatial barrier strongly suppresses low-frequency output even when the occupation is large.
#
# For this single mode I would use the exact geometric sum to predict the mean. The circuit lets me ask a second question. Can I distinguish a coherent pair from a classical copy using only three measurement bases? The Bell witness does this for the two encoded bits in this simulation. It says nothing about a measurement inside an actual black hole. I took the Hawking temperature and scattering data as inputs. This calculation models neither evaporation over time nor the fate of information in a collapsing spacetime.
#
# **Try it.** Change `w` to `0.12`, then run all cells. Compare the population of the top level, the number of CX gates and the Bell witness. The same register can be adequate at one frequency and too short at another.
