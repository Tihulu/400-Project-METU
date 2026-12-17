# %% [markdown]
# # Hawking radiation · What can I measure with six qubits?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](hawking-vqe.ipynb) · [Python source](hawking-vqe.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](hawking-vqe.py) · Run the cells in order. The numbered comments match the Python file.
#
# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# **What I measure here.** The six-qubit circuit uses an input temperature $T_H=1/(8\pi M)$. VQE minimizes a dimensionless preparation cost. I then measure occupation on one register and combine it with transmission to get flux. The particle energy from Eq. 5 never enters this calculation.
#
# $$
# \min_\theta\langle H_{\rm prep}\rangle_\theta\quad\longrightarrow\quad\bar n=\langle N_A\rangle
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# My 2022 experiment estimated a test particle’s lowest model energy as I varied a radius. Here I ask a different question. For one mode of a massless scalar field, **how many quanta reach a distant observer on average?** I will set the temperature, prepare the occupation probabilities with a variational circuit and calculate what fraction gets through the gravitational potential.
#
# **To run this notebook**, keep the full repository, install [the notebook environment](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md) and choose **Restart Kernel and Run All Cells**. The cells work offline on a CPU. I use exact statevectors during optimization and simulate a finite number of measurements afterwards. The [script](https://github.com/Tihulu/400-Project-METU/blob/main/further/pair_vqe.py) runs the full frequency scan.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.tr.ipynb) · [Interactive spectrum](https://tihulu.github.io/400-Project-METU/#hawking) · [Saved results](https://github.com/Tihulu/400-Project-METU/blob/main/further/pair_vqe.csv)

# %% [markdown]
# ## 1 · Why the old radius scan cannot give a temperature
#
# My [test-particle model](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian-check.ipynb) multiplies the same kinetic matrix $K$ by a factor $s$. In units $G=c=\hbar=k_B=1$,
#
# $$
# H_{\rm probe}(M,r)=sK,\qquad
# s=\tfrac12\left(1+\frac{M}{2r}\right)^{1/4},
# \qquad K=\tfrac12\sum_{i=x,y,z}P_i^2.
# $$
#
# > **Archive warning.** The 2022 [hawkingrad.py](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py) started its Pauli operator at $2K$ and multiplied it by each successive $s_i$. That gave $2K\prod_i s_i$. The [corrected calculation](https://github.com/Tihulu/400-Project-METU/blob/main/examples/phys400/hawkingrad.py) starts from $K$ at each radius. Neither version creates field quanta.
#
# The probe Hamiltonian stays fixed if I double both $M$ and $r$. For a Schwarzschild black hole the surface gravity $\kappa=1/(4M)$ halves. So does [Hawking’s temperature](https://doi.org/10.1007/BF02345020) at infinity.
#
# $$
# H_{\rm probe}(2M,2r)=H_{\rm probe}(M,r),\qquad
# T_H=\frac{\kappa}{2\pi}=\frac{1}{8\pi M}.
# $$
#
# That is why this calculation needs a separate physical input. I assume a fixed Schwarzschild exterior, no incoming thermal bath and one real, minimally coupled massless scalar field. I use a large mass in Planck units for this example.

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

# Computation 01 · Separate a dimensionless scale factor from a physical temperature.
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from qiskit import QuantumCircuit
from qiskit.quantum_info import SparsePauliOp, Statevector, partial_trace

# Locate the repository whether the kernel starts at the root or in notebooks/.
root = next((p for p in (Path.cwd(), *Path.cwd().parents)
             if (p / "further" / "pair_vqe.py").is_file()), None)
if root is None:
    raise FileNotFoundError("Run from the full 400-Project-METU repository.")
sys.path.insert(0, str(root / "further"))
import pair_vqe as pv
import hawking
from scattering import scatter

# Hold M/r fixed while doubling both lengths. The model energy scale s is invariant.
M, r = 1000, 3000
print("    M      r         s            T_H")
# The inverse mass in the Hawking law should halve the temperature.
for mass, radius in [(M, r), (2*M, 2*r)]:
    s = 0.5 * (1 + mass/(2*radius))**0.25
    print(f"{mass:5d} {radius:6d}   {s:.8f}   {1/(8*np.pi*mass):.6g}")

# %% [markdown]
# ## 2 · How many quanta can the register hold?
#
# Start with one outgoing frequency $\omega$ as measured at infinity. Write $w=M\omega$. Before accounting for transmission, a bosonic mode has the thermal number distribution below. Each extra quantum of energy $\omega$ multiplies the probability by the Boltzmann factor $q$.
#
# $$
# q=e^{-\omega/T_H}=e^{-8\pi w},\qquad
# p_n=(1-q)q^n,\qquad
# \bar n_\infty=\sum_{n=0}^\infty n p_n=\frac{q}{1-q}.
# $$
#
# The subscript $\infty$ means **unlimited occupation**. With $b=3$ qubits, register $A$ stores $n=0,\ldots,7$. Dropping $n\ge D=2^b$ loses probability $q^D$. Renormalizing the remaining weights gives
#
# $$
# p_n^{(D)}=\frac{(1-q)q^n}{1-q^D},\qquad
# \bar n_D=q\frac{d}{dq}\log\frac{1-q^D}{1-q}
# =\bar n_\infty-\frac{Dq^D}{1-q^D}.
# $$
#
# I start at $w=0.02$, the lowest frequency in my scan. This is where omitting large occupations costs the most.

# %%
# Computation 02 · Compute the exact finite-register target before testing the optimizer.
w, bits = 0.02, 3
D = 2**bits
q = np.exp(-8*np.pi*w)
n = np.arange(D)
# Normalize the geometric distribution only on the levels the three bits can store.
p = (1-q) * q**n / (1-q**D)
# Use expm1 to avoid cancellation at small w. The D-dependent term removes the omitted tail.
n_full = 1 / np.expm1(8*np.pi*w)
n_cut = n_full - D/np.expm1(8*np.pi*w*D)
# Check normalization and the closed-form mean by summing the probabilities directly.
np.testing.assert_allclose([p.sum(), p @ n], [1, n_cut], rtol=1e-13)
print(f"ω = {w/M:.6g}    q = {q:.6f}    P(n ≥ {D}) = {q**D:.3%}")
print(f"⟨n⟩∞ = {n_full:.8f}    ⟨n⟩(D={D}) = {n_cut:.8f}")
print(f"(⟨n⟩∞ − ⟨n⟩(D={D})) / ⟨n⟩∞ = {1 - n_cut/n_full:.3%}")

# %% [markdown]
# ## 3 · Why use another three qubits?
#
# A pure state on two registers can give a thermal mixture on one of them. I use $B$ as an auxiliary copy. Tracing it out removes the off-diagonal terms because the number states in $B$ are orthogonal.
#
# $$
# \lvert\Phi_D\rangle=\sum_{n=0}^{D-1}\sqrt{p_n^{(D)}}\,
#    \lvert n\rangle_B\lvert n\rangle_A,
# $$
#
# $$
# \rho_A=\operatorname{Tr}_B\lvert\Phi_D\rangle\langle\Phi_D\rvert
# =\sum_n p_n^{(D)}\lvert n\rangle\langle n\rvert .
# $$
#
# This is a *thermofield double*. The auxiliary qubits have no assigned location inside the black hole. Write $n=\sum_{j=0}^{b-1}2^j n_j$ in binary. The unnormalized amplitude $q^{n/2}$ factorizes as $\prod_j t_j^{n_j}$, where $t_j=e^{-4\pi w 2^j}$. Each pair needs only two amplitudes.
#
# $$
# \lvert\phi_j\rangle=\frac{\lvert00\rangle+t_j\lvert11\rangle}{\sqrt{1+t_j^2}},
# \qquad \lvert\Phi_D\rangle=\bigotimes_j\lvert\phi_j\rangle
# $$
#
# I rotate qubit $A_j$ and use it to control an $X$ gate on $B_j$. This prepares $\cos(\theta_j/2)\lvert00\rangle+\sin(\theta_j/2)\lvert11\rangle$. The diagram shows the starting angles. $A$ occupies wires 0–2 and $B$ occupies wires 3–5.

# %%
# Computation 03 · Purify the diagonal distribution with one partner for each exterior bit.
def trial(angles):
    b = len(angles)
    qc = QuantumCircuit(2*b)
    for j, angle in enumerate(angles):
        # Set the two amplitudes on A_j and correlate B_j with A_j by a controlled X.
        qc.ry(angle, j)
        qc.cx(j, b+j)
    return qc

# Start all pairs at the same angle so the fitted bit weights must emerge during optimization.
initial = np.full(bits, np.pi/4)
# Use a text drawing in the terminal and a labelled circuit in the notebook.
from IPython import get_ipython
from IPython.display import display
if get_ipython() is None:
    print(trial(initial).draw("text", fold=-1))
else:
    display(trial(initial).draw("mpl", scale=0.9))

# %% [markdown]
# ## 4 · What Hamiltonian does VQE minimize?
#
# I choose a dimensionless *parent Hamiltonian*. Its ground state is the state I want to prepare. This idea is discussed by [Cottrell and colleagues](https://arxiv.org/abs/1811.11528). Here the binary form lets me write an exact projector for each pair.
#
# $$
# H_{\rm prep}=\sum_j (I-\Pi_j),\qquad \Pi_j=\lvert\phi_j\rangle\langle\phi_j\rvert.
# $$
#
# Every term is positive semidefinite. Only the product of the target pair states has zero penalty on every pair. To convert a pair projector into Pauli operators, take $c_W=\operatorname{Tr}(W^\dagger\Pi_j)/4$ for each two-qubit word $W$. Write $ZI$ for $Z\otimes I$.
#
# $$
# \begin{aligned}
# z_j&=\frac{1-t_j^2}{1+t_j^2},\qquad x_j=\frac{2t_j}{1+t_j^2},\\
# \Pi_j&=\tfrac14[II+ZZ+z_j(ZI+IZ)+x_j(XX-YY)].
# \end{aligned}
# $$
#
# I build the matrix for the first pair and ask Qiskit for the coefficients **of the penalty**. Then I verify the full operator against all of the target amplitudes. An index $nD+n$ in Qiskit means the two registers both contain $n$.

# %%
# Computation 04 · Turn the target pair state into a positive penalty with a zero-energy ground state.
t = np.exp(-4*np.pi*w * 2**np.arange(bits))
# First work in the two-qubit subspace spanned by |00⟩ and |11⟩.
phi = np.array([1, 0, 0, t[0]]) / np.sqrt(1 + t[0]**2)
penalty = np.eye(4) - np.outer(phi, phi)
# Inspect the Pauli coefficients for the lowest binary digit.
for label, coeff in SparsePauliOp.from_operator(penalty).to_list():
    print(f"{label}   {coeff.real:+.8f}")

# Assemble the full parent operator from these pair projectors. For each pair
# its weight ratio t_j fixes the longitudinal and transverse coefficients.
terms = [("I", [0], 3*bits/4)]
for j, tj in enumerate(t):
    xj, zj = 2*tj/(1+tj**2), (1-tj**2)/(1+tj**2)
    a, b = j, bits+j
    terms += [("ZZ", [a,b], -.25), ("Z",[a],-zj/4), ("Z",[b],-zj/4),
              ("XX", [a,b], -xj/4), ("YY", [a,b], xj/4)]
H = SparsePauliOp.from_sparse_list(terms, num_qubits=2*bits)
# Compare two independent constructions before fitting any gate angles.
np.testing.assert_allclose(H.to_matrix(), pv.parent(w,bits).to_matrix(), atol=1e-14)
target = np.zeros(D**2)
# The joint state has nonzero amplitudes only at matched occupations |n⟩|n⟩.
target[n*D + n] = np.sqrt(p)
np.testing.assert_allclose(H.to_matrix() @ target, 0, atol=1e-13)
print(f"{H.num_qubits} qubits    {len(H)} Pauli terms")

# %% [markdown]
# ## 5 · Fit the angles with three evaluations per pair
#
# I reuse the VQE loop from the particle calculation. Prepare a trial state, measure the Pauli sum and vary the angles. For a single rotation, the cost is sinusoidal when I hold the other angles fixed. The following is [Rotosolve](https://arxiv.org/pdf/1905.09692#page=2) with the reference angle set to zero.
#
# $$
# \begin{aligned}
# C(\theta)&=\langle H_{\rm prep}\rangle=c+a\cos\theta+d\sin\theta,\\
# c&=\tfrac12[C(\pi/2)+C(-\pi/2)],\\
# a&=C(0)-c,\qquad d=\tfrac12[C(\pi/2)-C(-\pi/2)],\\
# \theta_{\min}&=\operatorname{atan2}(-d,-a).
# \end{aligned}
# $$
#
# Here each pair has its own cost term, so one pass suffices. I can check the result analytically afterwards since matching the ratio of amplitudes requires $\theta_j=2\arctan t_j$. For this particular state those angles also give a direct, simpler preparation.

# %%
# Computation 05 · Fit one ideal pair at a time with an analytic sinusoidal update.
def cost(angles):
    state = Statevector.from_instruction(trial(angles))
    return float(state.expectation_value(H).real)

theta = initial.copy()
history = [cost(theta)]
for j in range(bits):
    # Probe three angles with all other pairs held fixed. This is a statevector objective.
    values = []
    for angle in [0, np.pi/2, -np.pi/2]:
        theta[j] = angle
        values.append(cost(theta))
    zero, plus, minus = values
    # Subtract the constant part of the sinusoid and recover its sine and cosine terms.
    a = zero - (plus + minus)/2
    d = (plus - minus)/2
    # Select the angle opposite the coefficient vector to obtain the minimum.
    theta[j] = np.arctan2(-d, -a)
    history.append(cost(theta))   # extra evaluation for the progress log

# Use the known amplitudes only to check the fitted solution.
np.testing.assert_allclose(theta, 2*np.arctan(t), atol=1e-12, rtol=0)
np.testing.assert_allclose(history, pv.optimize(H)[1], atol=1e-12, rtol=0)
print("θ (rad)", theta.round(8))
print("C", " → ".join(f"{value:.3e}" for value in history))

# %% [markdown]
# ## 6 · Read out the physical quantity
#
# The fitted cost can be zero while the mode carries energy. A cost near $-10^{-15}$ is floating-point roundoff. The observable that counts quanta is $N_A$. A one in position $j$ contributes $2^j$. The mode energy above vacuum, before transmission, is $\omega\langle N_A\rangle$.
#
# $$
# N_A=\sum_{j=0}^{b-1}2^j\frac{I-Z_{A_j}}{2},
# \qquad \langle N_A\rangle=\operatorname{Tr}(\rho_A N_A).
# $$
#
# I check the complete reduced density matrix against the target probabilities, then compare the mean with and without the cutoff. Adding one qubit to each register doubles the available levels.

# %%
# Computation 06 · Trace out the partner register and compare finite occupations at several widths.
state = Statevector.from_instruction(trial(theta))
# Trace qubits b through 2b−1. The retained low bits encode the exterior register.
rho_A = partial_trace(state, list(range(bits, 2*bits))).data
np.testing.assert_allclose(rho_A, np.diag(p), atol=1e-13, rtol=0)
n_fit = float(state.expectation_value(pv.number_op(bits)).real)
np.testing.assert_allclose(n_fit, n_cut, atol=1e-13, rtol=0)

print("2b    D       ⟨N⟩VQE      |VQE − n_D|   n_∞ − n_D")
# Compare fitting error against the finite target and cutoff error against the infinite mean.
for b in range(1, 5):
    result = pv.solve(w, bits=b)
    fit, cut = result["n_vqe"], result["n_cutoff"]
    print(f"{2*b:2}  {2**b:3}   {fit:12.9f}    {abs(fit-cut):.2e}    {n_full-cut:.6f}")

# %% [markdown]
# ## 7 · What changes with 8,192 measurements?
#
# I now sample register $A$ only. Each output string is a number. For example, `101` contributes five quanta. Let $c_n$ be the count of outcome $n$, $S$ the number of independent shots, and $\hat n$ the sample mean. I can predict its standard error from the simulated probabilities.
#
# $$
# \hat n=\frac{1}{S}\sum_n n c_n,\qquad
# \operatorname{SE}(\hat n)=\sqrt{\frac{1}{S}\sum_n p_n^{(D)}(n-\bar n_D)^2}.
# $$
#
# Four times as many shots halve this standard error. The cutoff bias $\bar n_\infty-\bar n_D$ stays fixed.

# %%
# Computation 07 · Draw a reproducible finite sample of the exterior number operator.
shots = 8192
state.seed(400)
counts = state.sample_counts(shots=shots, qargs=list(range(bits)))
# Include zero-count occupations when mapping binary strings back to integer levels.
freq = np.array([counts.get(format(k, f"0{bits}b"), 0) for k in n]) / shots
sample_mean = freq @ n
# Compute the predicted standard error of the mean under the exact truncated law.
se = np.sqrt((p @ (n - n_cut)**2) / shots)
print("n     p(n)   count / S")
for k in n:
    print(f"{k}    {p[k]:.4f}    {freq[k]:.4f}")
print(f"⟨N⟩VQE = {n_fit:.6f}    n̂ = {sample_mean:.6f}    SE = {se:.6f}")

# %% [markdown]
# ## 8 · How much gets through?
#
# A distant observer sees only the transmitted fraction of each partial wave. I get this probability from a separate classical calculation. Let $R$ be the areal radius, $y=R/M$ and $x=r_*/M$ the dimensionless tortoise coordinate. The scalar potential follows from [Boonserm and Visser, (3) and (5)](https://arxiv.org/pdf/0806.2209#page=1) at spin zero.
#
# $$
# \begin{aligned}
# x&=y+2\log(y/2-1),\\
# U_\ell(y)&=(1-2/y)\left[\frac{\ell(\ell+1)}{y^2}+\frac{2}{y^3}\right],\\
# \frac{d^2u}{dx^2}&+[w^2-U_\ell(y)]u=0.
# \end{aligned}
# $$
#
# With time dependence $e^{-i\omega t}$ I set the amplitude entering the horizon to one and read off incoming and reflected amplitudes $a$ and $b_{\rm out}$ far away.
#
# $$
# \begin{aligned}
# u&\sim e^{-iwx} &&(x\to-\infty),\\
# u&\sim a\,e^{-iwx}+b_{\rm out}\,e^{iwx} &&(x\to+\infty),\\
# \Gamma_\ell&=\frac{1}{|a|^2},\qquad
# \mathcal R_\ell=\left|\frac{b_{\rm out}}{a}\right|^2,\qquad
# \Gamma_\ell+\mathcal R_\ell=1 .
# \end{aligned}
# $$
#
# The real potential has the same transmission probability in both directions. The [solver](https://github.com/Tihulu/400-Project-METU/blob/main/further/scattering.py) calls that probability `T`. I recompute three entries of [the table](https://github.com/Tihulu/400-Project-METU/blob/main/further/scattering.csv) and check flux conservation.

# %%
# Computation 08 · Solve the scalar scattering problem separately for each angular momentum.
transmission = hawking.read_transmissions(pv.INPUT)
print("ℓ        Γℓ              Rℓ        Γℓ ⟨N⟩VQE")
for ell in hawking.MODES:
    # Compare fresh ODE transmission coefficients with the stored table.
    T, R = scatter(w, ell)
    np.testing.assert_allclose(T, transmission[w, ell], rtol=1e-8, atol=0)
    # Check flux conservation before multiplying the fitted occupation by transmission.
    np.testing.assert_allclose(T+R, 1, atol=1e-8, rtol=0)
    print(f"{ell}   {T:12.5e}   {R:.9f}    {T*n_fit:.5e}")

# %% [markdown]
# ## 9 · From a mean occupation to a spectrum
#
# Each $\ell$ contributes $2\ell+1$ angular states. In four spacetime dimensions the partial absorption cross section is $\sigma_\ell=\pi(2\ell+1)\Gamma_\ell/\omega^2$. Multiplying by the massless phase-space factor $\omega^2/(2\pi^2)$ gives the weight below. I keep $\ell=0,1,2$ and use the bosonic case of [Harris and Kanti, (2.5)–(2.8)](https://arxiv.org/pdf/hep-ph/0309054#page=6).
#
# $$
# \begin{aligned}
# F_N(w)&=\frac{d^2N}{dt\,d\omega}
# =\frac{\bar n(w)}{2\pi}\sum_{\ell=0}^{2}(2\ell+1)\Gamma_\ell(w),\\
# F_E(w)&= M\frac{d^2E}{dt\,d\omega}=w F_N(w).
# \end{aligned}
# $$
#
# The transmission probability appears once. I run all 30 frequencies again with the same scattering data, using the fitted mean for one curve and the infinite Bose mean for the other. The suffix `exact` refers to occupation only. I check both curves against the [saved scan](https://github.com/Tihulu/400-Project-METU/blob/main/further/pair_vqe.csv) and check the Bose curve separately against [the classical calculation](https://github.com/Tihulu/400-Project-METU/blob/main/further/hawking.py).

# %%
# Computation 09 · Assemble number and energy spectra from the preparation and scattering results.
# The stored comparison uses three bits per register and seeds 400 through 429.
rows = pv.spectrum(bits=3, shots=8192, seed=400)
saved = np.genfromtxt(pv.OUTPUT, delimiter=",", names=True)
data = {key: np.array([row[key] for row in rows]) for key in rows[0]}
for key in ("w", "n_vqe", "n_cutoff", "power_vqe", "power_exact"):
    np.testing.assert_allclose(data[key], saved[key], rtol=1e-10, atol=1e-13)
grid = data["w"]
# Each partial wave contributes 2ℓ+1 magnetic substates and a density factor 1/(2π).
weight = np.array([sum((2*ell+1)*transmission[x, ell] for ell in hawking.MODES)
                   for x in grid]) / (2*np.pi)
reference = hawking.spectrum()
# Multiplication by w converts the dimensionless number spectrum to an energy spectrum.
for label, scale in (("number", 1), ("power", grid)):
    fitted = data[label + "_vqe"]
    np.testing.assert_allclose(fitted, scale*weight*data["n_vqe"], rtol=1e-12, atol=0)
    full = [row[label] for row in reference]
    np.testing.assert_allclose(data[label + "_exact"], full, rtol=1e-12, atol=0)
    print(f"{label:6}  max(VQE) = {max(fitted):.7g}   w = {grid[fitted.argmax()]:.2f}")
print("max |⟨N⟩VQE − n_D| =", f"{max(abs(data['n_vqe']-data['n_cutoff'])):.2e}")

# %% [markdown]
# ## 10 · Where does the cutoff matter?
#
# The two curves nearly overlap around the peak. To see the discrepancy, plot the percentage lost to the cutoff. The same factor multiplies both the occupation and the spectral energy flux, so the percentage loss is the same for either observable.
#
# $$
# \epsilon_D(w)=100\,\frac{\bar n_\infty-\bar n_D}{\bar n_\infty}
# =100\,D\,\frac{\exp(8\pi w)-1}{\exp(8\pi wD)-1}.
# $$
#
# The right panel zooms in on low frequencies. The lines there use the analytic expression and the circles use the six-qubit results. The left panel also shows the flux estimated from finite samples.

# %%
# Computation 10 · Compare the loss from register truncation to fluctuations from finite readout.
fig, (ax, zoom) = plt.subplots(1, 2, figsize=(10.2, 3.9), layout="constrained")
ink, teal, amber = "#172D4D", "#027970", "#BA4A12"
ax.plot(grid, 1e4*data["power_exact"], color=ink, lw=2, label=r"$D\to\infty$")
ax.scatter(grid, 1e4*data["power_vqe"], facecolors="none", edgecolors=teal,
           s=40, lw=1.5, label="VQE · D = 8", zorder=3, clip_on=False)
# Reconstruct each finite-sample flux from its measured mean and classical mode weight.
ax.scatter(grid, 1e4*grid*weight*data["n_shots"], marker="x", s=21,
           color=amber, label="8,192 shots", zorder=4, clip_on=False)
ax.set(title="Energy spectrum at infinity", ylabel=r"$10^4\,F_E(w)$", ylim=(0, None))
# Zoom into low w, where higher occupation levels carry significant probability.
small = np.linspace(.02, .10, 161)
for levels, color in [(4, ink), (8, teal), (16, amber)]:
    loss = 100*levels*np.expm1(8*np.pi*small)/np.expm1(8*np.pi*small*levels)
    zoom.semilogy(small, loss, color=color, lw=2, label=f"D = {levels}")
# Overlay the actual fitted means on the analytical fractional cutoff error.
loss_fit = 100*(1 - data["n_vqe"]/data["n_exact"])
zoom.scatter(grid[:5], loss_fit[:5], facecolors="white", edgecolors=teal,
             s=40, lw=1.5, zorder=3)
zoom.set(title="Loss from the occupation cutoff", ylabel=r"$\epsilon_D$ (%)", xticks=grid[:5], ylim=(1e-14,1000))
for panel in (ax, zoom):
    panel.set_xlabel(r"$w=M\omega$")
    panel.grid(alpha=.22)
    panel.spines[["top","right"]].set_visible(False)
    panel.legend(frameon=False, loc="upper right", fontsize=9)
plt.show()

# %% [markdown]
# ## 11 · How much power is in the sampled band?
#
# Changing variables from $\omega$ to $w=M\omega$ contributes a factor $1/M$ to both integrals. Energy per quantum contributes a second factor $1/M$ to power. I use the trapezoidal rule on the sampled grid.
#
# $$
# M\dot N_{\rm band}=\int_{0.02}^{0.60} F_N(w)\,dw,\qquad
# M^2P_{\rm band}=\int_{0.02}^{0.60} F_E(w)\,dw .
# $$
#
# At the high-frequency end I also check $S(1-p_0^{(D)})$, the expected number of nonzero samples. A zero count is quite plausible when that number is small.

# %%
# Computation 11 · Integrate over the sampled frequency band and test sensitivity in the dilute tail.
print("          M dN/dt       M² P")
for method in ("vqe", "exact"):
    # Keep the same grid and endpoints for both calculations. No extrapolation enters the
    # rates.
    count = np.trapezoid(data["number_" + method], x=grid)
    power = np.trapezoid(data["power_" + method], x=grid)
    print(f"{method:6}   {count:.8g}   {power:.8g}")
np.testing.assert_allclose([count, power], hawking.band_rates(reference), rtol=1e-12, atol=0)

# At the last bin, use the probability of at least one quantum to predict nonempty samples.
q_end = np.exp(-8*np.pi*grid[-1])
p_zero = (1 - q_end)/(1 - q_end**8)
print(f"w = {grid[-1]:.2f}    S × P(n > 0) = {8192*(1-p_zero):.5f}")
print(f"⟨N⟩VQE = {data['n_vqe'][-1]:.6g}    n̂ = {data['n_shots'][-1]:.6g}")

# %% [markdown]
# **What I learned from the run.** At $w=0.02$ the six-qubit fit gets the eight-level mean to numerical precision but misses about 9.5% of the full Bose mean. Across this band, however, the power changes by only 0.063% because most of the power comes from higher frequencies. At $w=0.60$, the finite number of measurements makes the tiny occupation hard to resolve. More levels help the first problem. More measurements help the second.
#
# This is a **partial spectrum** for one field over a finite band. The calculation omits higher angular modes, frequencies outside the grid and the effect of radiation on the geometry. The circuit takes the Hawking temperature as input. Its cost measures the quality of state preparation. I get the flux from the occupation and the classical transmission probabilities. This example makes no claim of quantum speedup.
#
# **Try it.** Change `bits` in section 2 to 4, run again and compare the probabilities with section 6. Sections 9–11 always reproduce the saved six-qubit scan. To run the entire scan with eight qubits from the repository root, use `python further/pair_vqe.py --bits 4 --out eight-qubits.csv`.
#
# [Back to the particle Hamiltonian](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hamiltonian.ipynb) · [More experiments](https://github.com/Tihulu/400-Project-METU/blob/main/further/README.md)
