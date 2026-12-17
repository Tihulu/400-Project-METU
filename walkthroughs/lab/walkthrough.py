# %% [markdown]
# # How does spatial curvature change the ground energy of a confined particle?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](walkthrough.ipynb) · [Python source](walkthrough.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · Department of Physics, University of Cologne, Germany  
# This study builds on my 2022 graduation project.
#
# Imagine two concentric spherical walls around a black hole. I move both walls outward, keeping the distance measured by a radial ruler fixed. If the lowest energy changes, I want to know how much comes from geometry and how much comes from my numerical method.
#
# I model a spinless test particle on a Schwarzschild **spatial slice**. The quantity I calculate is the lowest eigenvalue of a spatial kinetic operator. A distant observer's relativistic energy would require a choice of time evolution and lapse. I leave out rest energy, backreaction and radiation. Each point describes a different static shell. No particle travels along the plotted curve.
#
# [Interactive experiment](https://tihulu.github.io/400-Project-METU/lab/) · [Report](https://github.com/Tihulu/400-Project-METU/blob/main/lab/report.pdf) · [Python](https://github.com/Tihulu/400-Project-METU/blob/main/lab/experiment.py) · [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/lab/walkthrough.tr.ipynb)
#
# [Stellar masses and observations](https://tihulu.github.io/400-Project-METU/lab/#observations) · In steps 12–13 I use Gaia BH3 to set the scale and Sgr A\* to check the geometry.
#
# **Run it.** Use the project checkout with the walkthrough environment. Start Jupyter and run all cells in order. I build the Hamiltonian and run a variational quantum eigensolver (VQE) locally in Qiskit Aer. I then use NumPy as a separate sampling check and reconstruct both scans from the supplied data. Every shot in this notebook is simulated. No credentials are needed.
#
# ## 1 · What distance stays fixed?
#
# I use $G=c=\hbar=1$ for the numerical scan. The central mass is $M=5$ and the particle mass is $m=1$. The sphere at areal radius $R$ has area $4\pi R^2$. Outside the horizon, $R>2M$, the radial proper distance $s$ starts at the inner wall.
#
# $$
# d\ell^2=\frac{dR^2}{1-2M/R}+R^2d\Omega^2
#        =ds^2+R(s)^2 d\Omega^2,\qquad
# s(R)=\int_{R_{\rm in}}^R\frac{dR'}{\sqrt{1-2M/R'}}.
# $$
#
# I choose $x=R_{\rm in}/M=2.2$ and solve $s(R_{\rm out})=L=20$. For $N=16$ interior sites I also solve $s(R_j)=jh$ with $h=L/(N+1)$. This first check uses quadrature independently of the closed form in the experiment script.

# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "lab").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "lab"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# Use quadrature and a bracketed root finder to independently reproduce the spatial grid.
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.optimize import brentq
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector

# The reference implementation uses an analytic primitive for the distance.
folder = Path("lab") if Path("lab/experiment.py").is_file() else Path(".")
sys.path.insert(0, str(folder.resolve()))
import experiment as ex

# Hold proper width L fixed while moving the inner wall R_in = x M.
M, m, L, N, x = 5.0, 1.0, 20.0, 16, 2.2
inner, h = x * M, L / (N + 1)


def distance(r):
    # Integrate one radial ruler from the inner wall, on the static exterior slice.
    return quad(lambda y: 1 / np.sqrt(1 - 2 * M / y), inner, r)[0]


def radius(s):
    # Because dR/ds < 1, every requested radius lies in this bracket.
    return brentq(lambda r: distance(r) - s, inner, inner + L)


# Omit the two boundaries. The Dirichlet amplitudes at the walls are zero.
s = h * np.arange(1, N + 1)
R = np.array([radius(v) for v in s])
outer = radius(L)
# Compare every interior node and the unoccupied outer boundary.
ss, rr, end = ex.geometry(x)
np.testing.assert_allclose(np.r_[s, R, outer], np.r_[ss, rr, end], rtol=1e-10)
print(f"R_in = {inner:.3f}    R_out = {outer:.6f}")
print(f"ΔR = {outer - inner:.6f}    L = {distance(outer):.6f}    h = {h:.6f}")

# %% [markdown]
# ## 2 · Where does the extra term come from?
#
# I choose the Laplace–Beltrami kinetic operator $H_\Sigma=-\Delta_\gamma/(2m)$. A radial $s$ wave has no angular dependence. Writing $\Psi=u(s)Y_{00}/R(s)$ absorbs the volume factor $R^2$ into $u$ so that $\int_0^L|u|^2\,ds=1$. Both walls impose $u(0)=u(L)=0$.
#
# $$
# \Delta_\gamma\Psi=\frac{1}{R^2}\partial_s(R^2\partial_s\Psi)
# =\frac{Y_{00}}{R}\left(u''-\frac{R''}{R}u\right),
# \quad R'=\sqrt{1-2M/R},\quad R''=\frac{M}{R^2}.
# $$
#
# $$
# H u = -\frac{1}{2m}u'' + V(s)u,\qquad
# V(s)=\frac{M}{2mR(s)^3}.
# $$
#
# The positive term comes from the radial measure. It is part of the spatial kinetic energy. I have added no Newtonian attraction or gravitational redshift. Move the walls out at fixed $L$ and every value of $V$ decreases. The minimum should approach the flat box energy from above. I test that prediction with a centered second difference. Qubit state $|j-1\rangle$ stores the amplitude $\sqrt h\,u(s_j)$ for site $j=1,\ldots,N$.
#
# $$ H_{jj}=\frac{1}{mh^2}+V(s_j),\qquad H_{j,j+1}=H_{j+1,j}=-\frac{1}{2mh^2}. $$

# %%
# After u = R ψ, the s-wave curvature correction is diagonal in the site basis.
V = M / (2 * m * R**3)
# The shifted identity couples each site to its right neighbour. D.T supplies the left one.
D = np.eye(N, k=1)
# Use the centred three-point approximation to −∂²/(2m) in proper distance.
T = (2 * np.eye(N) - D - D.T) / (2 * m * h**2)
H = T + np.diag(V)
# Check the full matrix before mapping it to qubits.
np.testing.assert_allclose(H, ex.matrix(x), atol=1e-12)
print("First 4 rows and columns")
print(np.round(H[:4, :4], 7))
print(f"V₁ = {V[0]:.9f}    V₁₆ = {V[-1]:.9f}")

# %% [markdown]
# ## 3 · Which operators could I measure?
#
# Four qubits encode all $2^4=16$ radial amplitudes. A register of $q$ qubits would give $N=2^q$ sites. Any such Hermitian matrix can be expanded in Pauli strings. Orthogonality under the trace gives the coefficient of each string.
#
# $$ H=\sum_P c_P P,\qquad c_P=\frac{\operatorname{Tr}(PH)}{16},
# \quad P\in\{I,X,Y,Z\}^{\otimes 4}. $$
#
# I reconstruct the matrix, then check whether the kinetic and geometric terms commute. A nonzero commutator is a reason to look for an efficient measurement strategy.

# %%
# Expand the Hermitian matrix into Pauli strings on log₂(N) qubits.
op = SparsePauliOp.from_operator(Operator(H), atol=1e-13, rtol=0)
np.testing.assert_allclose(op.to_matrix(), H, atol=1e-12)
print("Pauli strings including I =", len(op))
# Recompute the largest coefficients using Tr(P H)/N, independently of the stored coefficients.
for j in np.argsort(-abs(op.coeffs))[:6]:
    P = op.paulis[j]
    coeff = np.trace(P.to_matrix() @ H).real / N
    print(P.to_label(), f"{coeff:+.9f}")
# A nonzero commutator rules out simultaneous diagonalization in this basis.
print("‖[T,V]‖ =", np.linalg.norm(T @ np.diag(V) - np.diag(V) @ T))

# %% [markdown]
# ## 4 · Why start from sine waves?
#
# The flat box has the same walls. The discrete sine transform (DST-I) diagonalizes the kinetic matrix $T$. I can use its first two standing waves as trial states without knowing the ground state of $H$.
#
# $$
# S_{jk}=\sqrt{\frac{2}{N+1}}\sin\frac{jk\pi}{N+1},\qquad
# \lambda_k=\frac{1-\cos[k\pi/(N+1)]}{mh^2},\qquad
# S^\top TS=\operatorname{diag}(\lambda_1,\ldots,\lambda_N).
# $$
#
# $$
# |\psi(\theta)\rangle=S\left(\cos(\theta/2)|0000\rangle+
# \sin(\theta/2)|0001\rangle\right).
# $$
#
# The rightmost bit is qubit 0 in Qiskit. Before $S$ it distinguishes modes 1 and 2. After $S$, reading the integer $b$ selects position $j=b+1$. The dense gate is convenient for a 16-site simulator. A device would need a decomposition into native gates.

# %%
# Each column is a flat-box standing wave sampled at the interior sites.
j = np.arange(1, N + 1)
S = np.sqrt(2 / (N + 1)) * np.sin(np.pi * np.outer(j, j) / (N + 1))
# Check the lattice spectrum, including its finite-spacing corrections.
lam = (1 - np.cos(j * np.pi / (N + 1))) / (m * h * h)
np.testing.assert_allclose(S.T @ T @ S, np.diag(lam), atol=1e-13)


def circuit(theta):
    qc = QuantumCircuit(4)
    # Only qubit zero rotates. The occupied binary indices 0 and 1 are modes 1 and 2.
    qc.ry(float(theta), 0)
    # The real orthogonal DST maps mode amplitudes to position amplitudes.
    qc.unitary(S, range(4), label="DST-I")
    return qc


def state(theta):
    return Statevector.from_instruction(circuit(theta))


# Measurement gates belong to the demonstration copy, never to the statevector circuit.
demo = circuit(np.pi / 2)
demo.measure_all()
print(demo.draw(output="text", fold=-1))
print(f"λ₁ = {lam[0]:.10f}    λ₂ = {lam[1]:.10f}")

# %% [markdown]
# ## 5 · Fit the angle before looking at the answer
#
# A variational quantum eigensolver (VQE) minimizes an energy expectation over trial states. Here the two-mode trial state makes the kinetic term exactly computable. Only the diagonal geometric term needs position counts. I first use exact circuit probabilities to see what the two-mode restriction costs. I repeat the optimization from scratch with measurements in step 6.
#
# $$
# \begin{aligned}
# T(\theta)&=\lambda_1\cos^2(\theta/2)+\lambda_2\sin^2(\theta/2),\\
# E(\theta)&=T(\theta)+\sum_{j=1}^N V_j|\langle j-1|\psi(\theta)\rangle|^2
# =C+A\cos\theta+B\sin\theta.
# \end{aligned}
# $$
#
# This single sinusoid is why I use Rotosolve. Three probes suffice. For $E_0=E(0)$ and $E_\pm=E(\pm\pi/2)$ the minimizing angle follows from
#
# $$ A=E_0-\tfrac12(E_++E_-),\quad B=\tfrac12(E_+-E_-),\quad
# \theta_\star=\operatorname{atan2}(-B,-A). $$

# %%
# Three probe settings determine the constant, cosine and sine coefficients.
probes = (0.0, np.pi / 2, -np.pi / 2)


def kinetic(theta):
    # Use the diagonal kinetic term to avoid spending shots on a known quantity.
    return lam[0] * np.cos(theta / 2) ** 2 + lam[1] * np.sin(theta / 2) ** 2


def ideal(theta):
    psi = state(theta)
    # The potential is a probability-weighted sum over sites.
    E = kinetic(theta) + V @ psi.probabilities()
    np.testing.assert_allclose(E, psi.expectation_value(op).real, atol=1e-12)
    return E


def minimum(e0, ep, em):
    # The constant offset disappears from the two Fourier coefficients.
    A, B = e0 - (ep + em) / 2, (ep - em) / 2
    # Use both signs to select the minimum rather than the maximum of the harmonic.
    return np.arctan2(-B, -A)


# Fit the restricted noiseless state before inspecting the full-grid solution.
costs = [ideal(angle) for angle in probes]
best = minimum(*costs)
E_ideal = ideal(best)
print("E(0), E(+π/2), E(−π/2) =", np.round(costs, 10))
print(f"θ* = {best:+.9f} rad    Ideal VQE = {E_ideal:.11f}")

# %% [markdown]
# ## 6 · Run the measured circuits in Qiskit Aer
#
# I now hide the exact probabilities from the optimizer. I use `measure_all()` to measure each qubit in the $Z$ basis and run the circuits on an **ideal local simulator**. I retrieve each histogram with `get_counts()`. Each shot returns a four-bit position. If the string `0111` occurs $C_7$ times, the eighth site contributes $C_7 V_8/n$ to the potential energy estimate. I still calculate $T(\theta)$ analytically.
#
# For each fit I submit three circuits to estimate the sinusoid. I then prepare the state at the fitted angle and take a fresh fourth sample. This leaves the final estimate independent of the training draws **conditional on the fitted angle**.
#
# $$
# \widehat E(\theta)=T(\theta)+\frac{1}{n}\sum_{b=0}^{15}C_b V_{b+1},\qquad
# \sum_{b=0}^{15}C_b=n,\qquad
# 4n=16\,384\quad(n=4096).
# $$
#
# I run 32 fits in two jobs, with $3\times32$ probe circuits in the first and 32 final circuits in the second. In the [Aer data](https://github.com/Tihulu/400-Project-METU/blob/main/lab/measured.csv), `seed=0` is the **first repeat**. The [seed function](https://github.com/Tihulu/400-Project-METU/blob/main/lab/measured.py) assigns separate starting seeds to the two jobs at each radius and shot budget. Keeping the same circuit order and package versions lets me replay the counts. I use $n$ for the shots per circuit, labelled $S$ on the site.

# %%
# Use ideal-gate Aer sampling. Only the potential term needs a measurement.
from qiskit_aer import AerSimulator
from measured import batch_seed

shots, seed = 4096, 0  # shots per setting, repeat index
simulator = AerSimulator(method="statevector", max_parallel_threads=1)


def aer_counts(angles, stage):
    jobs = []
    for angle in angles:
        qc = circuit(angle)
        qc.measure_all()
        jobs.append(qc)
    # Batch seeds depend on the shell, budget and stage. Keep the original order of circuits.
    start = batch_seed(x, shots, stage)
    result = simulator.run(jobs, shots=shots, seed_simulator=start).result()
    assert result.success
    # Initialize all 16 bins so unobserved bit strings contribute zero counts.
    hist = np.zeros((len(jobs), N), dtype=int)
    for i in range(len(jobs)):
        for bits, count in result.get_counts(i).items():
            hist[i, int(bits, 2)] = count  # q0 is on the right
    assert np.all(hist.sum(axis=1) == shots)
    print(f"Circuits = {len(jobs):2}    seed_simulator = {start}")
    return hist


# Replicate the three settings 32 times and group them by repeat.
train = aer_counts(probes * 32, stage=0).reshape(32, 3, N)
trial_cost = kinetic(np.array(probes)) + (train @ V) / shots
# Infer the angles solely from the three sampled energies of each repeat.
angles = np.array([minimum(*cost) for cost in trial_cost])
# Take a fresh readout at each fitted angle, independent of the training draws.
final = aer_counts(angles, stage=1)
estimates = kinetic(angles) + (final @ V) / shots
theta_hat, E_hat, counts = angles[seed], estimates[seed], final[seed]
print(f"Repeat {seed}    E(0), E(+π/2), E(−π/2) =", trial_cost[seed].round(10))
print(f"θ = {theta_hat:+.9f} rad    Aer VQE = {E_hat:.11f}")
print("Final counts, 0000 to 1111")
print(counts)
# Show how one computational-basis outcome contributes to the sample energy.
b = 7
print(f"{b:04b}  →  j={b + 1}  →  R={R[b]:.5f}")
print(f"C₇ V₈ / n = {counts[b]} × {V[b]:.8f} / {shots} = {counts[b] * V[b] / shots:.9f}")

# %% [markdown]
# ### How much did the second mode change the state?
#
# The second standing wave changes sign at the centre. The negative fitted angle reduces probability near the inner wall and adds it near the outer wall, where $V$ is smaller. I can check the direction of this effect by comparing the mean position in the flat ground state with the optimized value.
#
# The left plot compares a single final Aer histogram with its expected counts. The right plot magnifies the much smaller **change in ideal probabilities** caused by mixing the two modes. Each bar shows the change at one site, calculated from the exact probabilities.
#
# $$
# p_j(\theta)=|\langle j-1|\psi(\theta)\rangle|^2,\qquad
# \bar s(\theta)=\sum_j s_j p_j(\theta),\qquad
# \Delta p_j=p_j(\theta_\star)-p_j(0).
# $$

# %%
# Compare three noiseless distributions with the same walls and mesh.
p_flat = state(0).probabilities()
p_best = state(best).probabilities()
p_fit = state(theta_hat).probabilities()
# Subtract the first-mode distribution so the small position shift is visible.
delta_p = p_best - p_flat
np.testing.assert_allclose(delta_p.sum(), 0, atol=2e-14)
print(f"⟨s⟩(0) = {s @ p_flat:.6f}    ⟨s⟩(θ*) = {s @ p_best:.6f}")
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.65), layout="constrained")
for ax in (a, b):
    ax.set_xlabel("Proper distance from the inner wall  $s$")
    ax.set_xlim(0, L)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="y", alpha=0.2)
a.set_title(f"Aer   ·   n = {shots}   ·   seed = {seed}", loc="left")
# Counts fluctuate around the distribution of this fitted angle.
a.bar(s, counts, width=0.85 * h, color="#8AC7D1", label="Counts")
a.plot(s, shots * p_fit, "o-", color="#154B72", ms=4, label="Expected")
a.legend(frameon=False, fontsize=9, loc="upper right")
b.set_title("Probability moves outward", loc="left")
b.axhline(0, color="#536778", lw=1)
# Signed bars show where probability leaves and enters. Their sum must vanish.
b.bar(s, 1000 * delta_p, width=0.85 * h, color=np.where(delta_p < 0, "#AE4119", "#16796F"))
b.set_ylabel(r"$10^3\,\Delta p_j$")
plt.show()

# %% [markdown]
# ### A second sampler as a check
#
# I can also take the statevector probabilities from Qiskit and draw the position counts directly in NumPy. The two simulators use different random streams. Their histograms should follow the same probability law. Reusing the repeat label does not pair individual shots. The NumPy fit uses none of the Aer counts.
#
# $$
# (C_0,\ldots,C_{15})\sim\operatorname{Multinomial}(n,p_\theta),\qquad
# \mathbb E[C_b]=n p_{b+1}(\theta).
# $$

# %%
# Allocate disjoint NumPy streams to the three probes and the held-out readout.
streams = np.random.SeedSequence([seed, round(1e6 * x), shots]).spawn(4)


def measure_numpy(theta, stream):
    p = state(theta).probabilities()
    # Normalize again to remove floating-point drift before the multinomial draw.
    c = np.random.default_rng(stream).multinomial(shots, p / p.sum())
    return kinetic(theta) + V @ c / shots, c


costs_np = [measure_numpy(a, stream)[0] for a, stream in zip(probes, streams[:3])]
theta_np = minimum(*costs_np)
E_np, counts_np = measure_numpy(theta_np, streams[3])
# Replay the same NumPy experiment through the production routine.
theta_check, E_check, counts_check = ex.run(x, shots, seed)
np.testing.assert_allclose([theta_np, E_np], [theta_check, E_check], atol=1e-12)
np.testing.assert_array_equal(counts_np, counts_check)
print(f"Aer       θ = {theta_hat:+.9f}    E = {E_hat:.11f}")
print(f"NumPy     θ = {theta_np:+.9f}    E = {E_np:.11f}")

# %% [markdown]
# ## 7 · What counts as an error?
#
# Now I diagonalize the full matrix. I also project it to the two sine modes as a check on the optimizer. At the angle from the Aer fit, I can compute the exact expectation to separate errors due to the choice of basis, the fitted angle and the last batch of counts.
#
# $$
# E_{16}=\lambda_{\min}(H),\qquad E_\star=\lambda_{\min}(S_2^\top H S_2),\quad S_2=[S_{\cdot 1},S_{\cdot 2}].
# $$
#
# $$
# \widehat E-E_{16}=
# \underbrace{E_\star-E_{16}}_{\ge 0}
# +\underbrace{E(\widehat\theta)-E_\star}_{\ge 0}
# +\underbrace{\widehat E-E(\widehat\theta)}_{\pm}.
# $$
#
# The variational bound applies to the expectation. A sample average can fall below the exact grid minimum.

# %%
# Only now use exact diagonalization to score the optimization.
levels, modes = np.linalg.eigh(H)
E16 = levels[0]
print(f"Full-grid mean position = {s @ abs(modes[:, 0]) ** 2:.6f}")
# Diagonalize the two-dimensional restriction as an independent variational check.
projected = np.linalg.eigvalsh(S[:, :2].T @ H @ S[:, :2])[0]
np.testing.assert_allclose(E_ideal, projected, atol=1e-13)
fitted = ideal(theta_hat)
# The differences telescope into basis error, fit error and signed readout fluctuation.
parts = np.diff([E16, E_ideal, fitted, E_hat])
# Only the first two terms are variationally nonnegative.
assert np.min(parts[:2]) >= -1e-13
print(f"Grid minimum       {E16:.11f}")
print(f"Two-mode minimum   {E_ideal:.11f}")
print(f"Fitted expectation {fitted:.11f}")
print(f"Aer estimate   {E_hat:.11f}")
print()
for name, val in zip(["Basis", "Fit", "Readout"], parts):
    print(f"{name:12} {val:+.5e}")
print(f"Δ            {sum(parts):+.5e}")

# %% [markdown]
# ### Why spend the shots on position?
#
# I compare two ways to read the same ideal trial state at fixed $\theta_\star$ with a total of $n$ **final** shots. For separate Pauli measurements I allow an optimistic continuous allocation proportional to $|c_P|\sqrt{1-\langle P\rangle^2}$. The position estimator samples only $V$. These standard errors exclude training and gate noise. I compare the readout error with the **energy gained by optimizing** from the first sine wave.
#
# $$
# {\rm SE}_{P}=\frac{\sum_P|c_P|\sqrt{1-\langle P\rangle^2}}{\sqrt n},\qquad
# {\rm SE}_{s}=\sqrt{\frac{\langle V^2\rangle-\langle V\rangle^2}{n}}.
# $$
#
# $$
# g=E(0)-E_\star,\qquad
# \eta=\frac{g}{E(0)-E_{16}},\qquad \rho=\frac{g}{{\rm SE}_s}.
# $$

# %%
# Benchmark two final readouts at the same fixed angle, excluding training variance.
se_P, se_s = ex.readout_se(x, best, shots)
# For individually sampled Pauli strings the optimal fractional allocation
# is proportional to |coefficient| times the standard deviation of that string.
trial = state(best)
spreads = []
for pauli, weight in zip(op.paulis, op.coeffs):
    if not (pauli.x.any() or pauli.z.any()):
        continue  # The identity contributes no variance.
    mu = trial.expectation_value(pauli).real
    spreads.append(abs(weight) * np.sqrt(max(0, 1 - mu**2)))
np.testing.assert_allclose(sum(spreads) / np.sqrt(shots), se_P, atol=1e-13)
# A single position measurement samples the whole diagonal potential.
p = trial.probabilities()
np.testing.assert_allclose(se_s, np.sqrt(p @ (V - p @ V) ** 2 / shots))
print(f"Separate Pauli terms    {se_P:.5e}")
print(f"Position readout         {se_s:.5e}")
print(f"Standard error ratio   {se_P / se_s:.1f}")
# Compare the energy gained by the second mode with one readout standard error.
gain = ideal(0) - E_ideal
print(f"g = {gain:.5e}    η = {gain / (ideal(0) - E16):.3%}    ρ = {gain / se_s:.3f}")

# %% [markdown]
# **Can a single readout show that the optimization helped?** At $x=2.2$ the second mode accounts for 97.9% of the possible improvement over the first mode. Yet the gain is only $2.16\times10^{-6}$. At $n=4096$ the standard error of one position readout is $4.52\times10^{-6}$. A single estimate has too much scatter to demonstrate that gain reliably. The exact projection shows why the angle is useful.
#
# The large ratio between readout errors comes from knowing $T(\theta)$ analytically. Grouped measurements can improve the Pauli baseline. This small problem can also be solved classically with a $2\times2$ projection, so this ratio alone says nothing about a speed advantage.
#
# ## 8 · Is it the size of the box or the geometry?
#
# The exact minimum on a grid is still an approximation to the continuum energy. I refine the grid and subtract the flat energy **at the same resolution** each time. That removes the leading flat-box error from the comparison.
#
# $$
# E_{\rm flat}^{(N)}=\frac{1-\cos(\pi/(N+1))}{m[L/(N+1)]^2}
# \longrightarrow\frac{\pi^2}{2mL^2},\qquad
# \delta_N(x)=E_N(x)-E_{\rm flat}^{(N)}.
# $$

# %%
# Use 2 sin²(t/2) for 1 − cos(t) to avoid cancellation on fine grids.
def flat(n):
    return 2 * np.sin(np.pi / (2 * (n + 1))) ** 2 / (m * (L / (n + 1)) ** 2)


print(" N        E_N           E_flat          δ_N")
for n in (16, 32, 64, 128, 256, 512):
    # Compare each curved-shell minimum with the flat problem on that same grid.
    energy = ex.lowest(x, n)
    print(f"{n:3}   {energy:.10f}    {flat(n):.10f}    {energy - flat(n):.10f}")

E512 = ex.lowest(x, 512)
dE = abs(E16 - E512)
# Subtracting matched flat baselines cancels the leading flat discretization error.
d_shift = abs((E16 - flat(16)) - (E512 - flat(512)))
print(f"|E₁₆ − E₅₁₂| = {dE:.5e}    |δ₁₆ − δ₅₁₂| = {d_shift:.5e}")
print(f"Ratio ≈ {dE / d_shift:.1f}")

# %% [markdown]
# ## 9 · Can I reconstruct every fit from the data?
#
# At each of 40 shells from $2.2M$ to $10M$ I use three shot budgets and 32 repeats. Both methods have their own 3,840 fits. Every shell has a new Hamiltonian and a fresh optimization.
#
# | Method | Saved record | Summary |
# |---|---|---|
# | Qiskit Aer | [measured.csv](https://github.com/Tihulu/400-Project-METU/blob/main/lab/measured.csv) · all four histograms | [measured-summary.csv](https://github.com/Tihulu/400-Project-METU/blob/main/lab/measured-summary.csv) |
# | Statevector + NumPy | [runs.csv](https://github.com/Tihulu/400-Project-METU/blob/main/lab/runs.csv) · three probe energies and final histogram | [results.csv](https://github.com/Tihulu/400-Project-METU/blob/main/lab/results.csv) |
#
# For Aer, the columns starting with `z`, `p` and `m` give the counts at $0,+\pi/2,-\pi/2$. Columns `c0` to `c15` hold the final counts for both methods. I reconstruct the probe energies where counts are available, recover each fitted angle, then rebuild the energy and its root mean squared error (RMSE).
#
# $$
# \operatorname{RMSE}(x,n)=\sqrt{\frac{1}{32}\sum_{a=1}^{32}
# (\widehat E_a(x,n)-E_{16}(x))^2},\qquad
# 40\cdot32\cdot4\,(256+1024+4096)=27\,525\,120.
# $$
#
# The last number counts simulated shots **per method**. The next cells audit the saved scans. To rerun both from the repository root, use `python lab/measured.py --out results` and `python lab/experiment.py --out results`. Both write to `results/`. The notebook reads the files beside it in `lab/`.

# %%
# Load named CSV fields without modifying the archived data.
def read(name):
    return np.genfromtxt(folder / name, delimiter=",", names=True)


def histogram(rows, prefix):
    # Build an ordered histogram from prefix0 through prefix15 for every trial.
    c = np.column_stack([rows[f"{prefix}{i}"] for i in range(N)])
    assert np.all(c >= 0) and np.all(c == np.floor(c))
    np.testing.assert_array_equal(c.sum(axis=1), rows["shots"])
    return c


# Aer retains the probe counts. NumPy records probe energies and final counts.
table, raw = read("measured-summary.csv"), read("measured.csv")
table_np, raw_np = read("results.csv"), read("runs.csv")

# Check all 128 circuits just executed against the saved rows.
block = raw[(raw["x"] == x) & (raw["shots"] == shots)]
block = np.sort(block, order="seed")
for k, label in enumerate("zpm"):
    np.testing.assert_array_equal(train[:, k], histogram(block, label))
np.testing.assert_array_equal(final, histogram(block, "c"))
np.testing.assert_allclose(estimates, block["energy"], rtol=0, atol=1e-14)
print("Aer histograms reproduced =", 4 * len(block))
print("Fits per method =", len(raw))
print("Shots per method =", f"{int(4 * sum(raw['shots'])):,}")

# %% [markdown]
# ### How wide is the spread from one fit to the next?
#
# The median uses all 32 repeats at a given location and budget. I also report the 10th and 90th percentiles. They describe the observed spread of individual fits. With only 32 values the tails are sensitive to a few samples. I use these percentiles to describe run-to-run uncertainty and make no confidence claim about the exact energy.
#
# $$
# (\widehat E_{10},\widehat E_{50},\widehat E_{90})=(P_{10},P_{50},P_{90})\{\widehat E_a\}_{a=1}^{32},
# \quad N_{\rm below} = \sum_{a=1}^{32}\mathbf{1}\{\widehat E_a<E_{16}\}.
# $$

# %%
# Audit every radius and budget, including estimates below the variational bound.
def audit(summary, runs, aer):
    assert (len(summary), len(runs)) == (120, 3840)
    for row in summary:
        r, n = row["x"], row["shots"]
        group = runs[(runs["x"] == r) & (runs["shots"] == n)]
        # All 32 repeat labels must be present once per setting.
        np.testing.assert_array_equal(np.sort(group["seed"]), np.arange(32))
        vr = ex.potential(r)
        probe_E = np.column_stack([group[f"probe_{k}"] for k in ("zero", "plus", "minus")])
        # Aer also stores training histograms. Reconstruct their energies before refitting.
        if aer:
            for i, z in enumerate("zpm"):
                cost = kinetic(probes[i]) + histogram(group, z) @ vr / n
                np.testing.assert_allclose(cost, probe_E[:, i], rtol=0, atol=1e-14)
        # A vectorized three-probe fit recovers all angles without a solver.
        fitted_angles = minimum(*probe_E.T)
        np.testing.assert_allclose(fitted_angles, group["theta"], rtol=0, atol=1e-12)
        values = kinetic(fitted_angles) + histogram(group, "c") @ vr / n
        np.testing.assert_allclose(values, group["energy"], rtol=0, atol=1e-14)
        # Recompute the sample spread and the RMS error against the full grid.
        quantiles = np.percentile(values, [10, 50, 90])
        np.testing.assert_allclose(quantiles, [row["p10"], row["median"], row["p90"]])
        rmse = np.sqrt(np.mean((values - row["exact"]) ** 2))
        np.testing.assert_allclose(rmse, row["rmse"], rtol=1e-7, atol=1e-14)
        assert np.count_nonzero(values < row["exact"]) == row["below"]


print("x = 2.2")
print("           n       p10        median       p90        RMSE       below E₁₆")
for name, summary, runs in (("Aer", table, raw), ("NumPy", table_np, raw_np)):
    audit(summary, runs, name == "Aer")
    for r in summary[summary["x"] == x]:
        print(
            f"{name:6}  {r['shots']:4.0f}   {r['p10']:.8f}  {r['median']:.8f}  "
            f"{r['p90']:.8f}  {r['rmse']:.3e}   {int(r['below']):2}/32"
        )

# %% [markdown]
# ## 10 · How far apart are the curves?
#
# The left panel compares Aer with the exact ground energy on the same 16 sites. A small gap can disappear within a line width, so I subtract the grid reference on the right. The shaded region is the middle 80% of 32 Aer runs per radius. The dotted line shows the NumPy median as a cross-check. The samples at different radii are separate preparations.
#
# $$
# \Delta_a(x)=\widehat E_a(x)-E_{16}(x),\qquad
# \Delta_{\rm band}=[P_{10}(\Delta_a),P_{90}(\Delta_a)].
# $$

# %%
# Hold shots per setting fixed as radius changes.
def sweep_plot(n):
    d = table[table["shots"] == n]
    X, ref = d["x"], d["exact"]
    # At fixed proper width the curvature term falls pointwise with radius.
    assert (np.diff(ref) < 0).all() and (ref > d["flat"]).all()
    blue, red, gray = "#165795", "#AE4119", "#536778"
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for ax in (a, b):
        ax.set_xlabel(r"$R_{\rm in}/M$")
        ax.set_xticks([2.2, 4, 6, 8, 10])
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
    a.set_title("Energy on 16 sites", loc="left")
    a.plot(X, ref * 1e3, color=blue, lw=2, label="Exact")
    a.plot(X, d["median"] * 1e3, "o", ms=4, mfc="white", mec=red, label="Aer median")
    a.axhline(flat(16) * 1e3, color=gray, ls="--", label="Flat")
    a.set_ylabel(r"$10^3\,E$")
    a.legend(frameon=False, fontsize=9)
    b.set_title(f"Residuals  ·  n = {n}", loc="left")
    # The shaded range is P10–P90 of individual estimates, measured relative to E₁₆.
    b.fill_between(
        X,
        (d["p10"] - ref) * 1e6,
        (d["p90"] - ref) * 1e6,
        color="#F6C8A7",
        label="Aer  ·  P10–P90",
    )
    b.axhline(0, color=blue, lw=1.2)
    b.plot(X, (d["median"] - ref) * 1e6, color=red, lw=1.5, label="Aer median")
    # Compare the two samplers only after matching radius labels.
    cross = table_np[table_np["shots"] == n]
    np.testing.assert_array_equal(X, cross["x"])
    b.plot(
        X, (cross["median"] - ref) * 1e6, color="#16665F", ls=":", lw=1.8, label="NumPy median"
    )
    b.set_ylabel(r"$10^6\,(\widehat E-E_{16})$")
    b.legend(frameon=False, fontsize=9)
    plt.show()


sweep_plot(4096)  # Try 256 or 1024.

# %% [markdown]
# ### How large is the physical effect?
#
# For each resolution I subtract the corresponding flat energy. The dashed curve below uses the finer reference. The second panel asks how the error in one Aer run compares with the size of the curvature shift itself. A value of 1% means an RMS error of one hundredth of the shift.
#
# $$
# \widehat\delta(x)=\widehat E(x)-E_{\rm flat}^{(16)},\qquad
# \epsilon_\delta(x,n)=100\,\frac{{\rm RMSE}(x,n)}{\delta_{16}(x)}.
# $$

# %%
# Use the same 4096-shot rows as the previous figure to track the physical signal.
d = table[table["shots"] == 4096]
shift = d["exact"] - flat(16)
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
for ax in (a, b):
    ax.set_xlabel(r"$R_{\rm in}/M$")
    ax.set_xticks([2.2, 4, 6, 8, 10])
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2)
a.set_title("Curvature shift", loc="left")
a.set_ylabel(r"$10^6\,\delta$")
# Inspect the positive excess across multiple decades on a log axis.
a.semilogy(d["x"], shift * 1e6, color="#165795", lw=2.7, label="N = 16")
a.plot(d["x"], (d["refined"] - flat(512)) * 1e6, "--", color="#88CFE1", lw=1.7, label="N = 512")
a.plot(
    d["x"],
    (d["median"] - flat(16)) * 1e6,
    "o",
    ms=4,
    mfc="white",
    mec="#AE4119",
    label="Aer median",
)
a.legend(frameon=False, fontsize=9)
b.set_title("Aer error relative to the shift", loc="left")
b.set_ylabel("RMSE / shift (%)")
# Normalize the RMS estimation error by the geometric shift at each radius.
for n, col in zip((256, 1024, 4096), ("#AE4119", "#16796F", "#165795")):
    selected = table[table["shots"] == n]
    b.plot(selected["x"], 100 * selected["rmse"] / shift, color=col, label=f"n = {n}")
b.legend(frameon=False, fontsize=9)
plt.show()
print("x       δ₁₆         δ₅₁₂       δ₁₆ / λ₁    Aer median    RMSE / δ₁₆")

for row in d[[0, 4, 14, -1]]:
    delta = row["exact"] - flat(16)
    print(
        f"{row['x']:4.1f}  {delta:.9f}  {row['refined'] - flat(512):.9f}  {delta / flat(16):.3%}    "
        f"{row['median']:.10f}    {row['rmse'] / delta:.3%}"
    )

# %% [markdown]
# ## 11 · What I can conclude
#
# **How much does geometry matter?** At $R_{\rm in}=2.2M$ the curved shell raises the ground energy on 16 sites by **5.70%** relative to the flat shell of equal proper width. By $10M$ that increase is **0.101%**. The trend follows from $M/(2mR^3)$ decreasing at every proper distance as the shell moves out. Near the hole, mixing two standing waves shifts the mean position outward by **0.0553** over a width of 20.
#
# **How close is VQE?** At $2.2M$ the full matrix gives **0.01300309372** and the two-mode optimum is **0.01300314056**. With 4096 shots per setting, Aer repeat 0 gives **0.01300411067**. The median of 32 repeats is **0.01300264553**. The separate NumPy median is **0.01300298674**. Their difference is small compared with the spread of single runs. Eighteen Aer estimates fall below the grid minimum because a sample average can fluctuate either way.
#
# **What did the measurements resolve?** At the same radius the curvature shift is $7.01\times10^{-4}$. Aer gives an RMSE of $4.87\times10^{-6}$, about **0.69% of the shift**. The gain from optimizing the angle is much smaller than the curvature shift. One run can show the shift clearly while leaving this gain uncertain.
#
# **Why does the spread narrow farther out?** As the shell moves away, $V$ varies less across its width. In the limit $R_{\rm in}\gg L,2M$ the shift approaches a nearly constant offset. All sampled positions then contribute almost the same amount. The leading relative spread at fixed angle scales as
#
# $$
# \frac{{\rm SE}_s}{\langle V\rangle}\simeq
# \frac{3\,\sigma_R}{R_{\rm in}\sqrt{n}},\qquad
# \sigma_R^2=\langle R^2\rangle-\langle R\rangle^2.
# $$
#
# This follows by expanding $V\propto R^{-3}$ across the shell. I use the full expression in the plots, since the nearest shells are far outside this approximation's range.
#
# **Where does the claim stop?** The absolute energy changes by $3.51\times10^{-5}$ between 16 and 512 sites. Subtracting the flat energy separately on each grid reduces that discrepancy by a factor of about 950. More shots cannot correct the grid, and the 512-site result is still a numerical reference. These data describe nonrelativistic confinement on a fixed spatial slice. They cannot establish a distant observer's energy, a Hawking temperature or a quantum speedup. Hardware would add gate and readout errors. The next comparison I would make is to compile the sine transform and test how much these errors change the inferred shift.

# %% [markdown]
# ## 12 · What would the box look like at ten solar masses?
#
# The mass in a binary orbit gives me a ruler. I use $r_g=GM_{\rm BH}/c^2$ so that the Schwarzschild radius is $2r_g$. In the radial scan the proper width stays fixed. To compare **different source masses** I hold the ratios $x=R_{\rm in}/r_g$ and $L/r_g=4$ fixed. The box now grows with the mass. Set $\xi=s/r_g$ and $\rho=R/r_g$. The kinetic operator becomes
#
# $$
# H_\Sigma=\frac{\hbar^2}{m_{\rm p}r_g^2}
# \underbrace{\frac12\left(-\frac{d^2}{d\xi^2}+\frac{1}{\rho^3}\right)}_{\mathcal H}.
# $$
#
# Here $m_{\rm p}$ denotes the test particle mass. In the numerical model, the eigenvalue of $\mathcal H$ is $\epsilon=mM^2E_{\rm code}=25E_{\rm code}$. I can multiply the grid minimum, the ideal VQE estimate and **each of the 32 Aer results I just measured** by the same positive factor. They share the original counts across masses.
#
# $$
# E_{\rm shell}=\epsilon\,\frac{\hbar^2}{m_{\rm p}r_g^2}\propto M_{\rm BH}^{-2}.
# $$
#
# I use a spinless neutral particle with the mass of an electron and the [IAU nominal solar mass parameter](https://arxiv.org/abs/1510.07674). The physical width at ten solar masses is about 59 km. The other two masses come from orbits. [Gaia BH3](https://arxiv.org/abs/2404.10486) gives $32.70\pm0.82\,M_\odot$. For [Sgr A\*, Table 1, stellar orbits (VLTI)](https://arxiv.org/pdf/2311.08680#page=8) I use $4.297\times10^6 M_\odot$. No such walls have been observed around either object.

# %%
# Restore SI dimensions with the electron mass and the source mass parameter.
from scipy.constants import c as light_speed, electron_volt, hbar, m_e
from scale import GM_SUN, shell

sources = [("10 M☉", 10.0), ("Gaia BH3", 32.70), ("Sgr A*", 4.297e6)]
print(f"Shots per setting = {shots}     x = {x}     L/r_g = {L / M}")
print("             L (km)       Grid (eV)    Ideal (eV)   Aer median (eV)   P10–P90 (eV)")
for name, solar in sources:
    # A code length M represents one physical gravitational radius GM/c².
    rg = GM_SUN * solar / light_speed**2
    # The conversion to eV scales as inverse radius squared.
    unit = m * M**2 * hbar**2 / (m_e * rg**2 * electron_volt)
    energies = unit * estimates  # 32 held-out readouts
    lo, mid, hi = np.percentile(energies, [10, 50, 90])
    # The reference table converts the same 32 final samples independently.
    row = shell(solar, x, shots)
    np.testing.assert_allclose(
        [E16 * unit, E_ideal * unit, mid, lo, hi],
        [row.exact, row.ideal, row.median, row.p10, row.p90],
        rtol=2e-12,
        atol=0,
    )
    print(
        f"{name:10} {row.width_km:10.4g}   {row.exact:.6e}  {row.ideal:.6e}  "
        f"{mid:.6e}   [{lo:.6e}, {hi:.6e}]"
    )

# %% [markdown]
# ## 13 · Which observation can test a prediction?
#
# **Gaia BH3.** Increasing the mass lowers the predicted confinement energy. I evaluate the two ends of the published mass range and the spread of my Aer estimates separately. Both axes in the left panel use the central grid value as the reference.
#
# $$
# \frac{E(M_{\rm BH}\pm\Delta M)}{E(M_{\rm BH})}
# =\left(1\pm\frac{\Delta M}{M_{\rm BH}}\right)^{-2}.
# $$
#
# **Sgr A\*.** A different observable gives a test of the underlying geometry. For distant viewing in vacuum, a Schwarzschild photon orbit at $R=3r_g$ has critical impact parameter $b_{\rm c}=3\sqrt{3}\,r_g$. The angular diameter of the shadow is [twice this impact parameter divided by distance](https://arxiv.org/abs/2105.07101).
#
# $$
# \theta_g=r_g/D,\qquad d_{\rm Sch}=6\sqrt{3}\,\theta_g.
# $$
#
# I take the angular scale directly from the stellar-orbit fit, keeping the mass–distance correlation implicit. [EHT 2022, Table 1](https://arxiv.org/pdf/2311.08680#page=8) lists $\theta_g=5.125\pm0.009\pm0.020$ microarcseconds (VLTI) and an image-based **shadow** diameter of $48.7\pm7.0$ microarcseconds. The bright emission ring has a separate diameter of $51.8\pm2.3$ microarcseconds. I use the inferred shadow for this comparison.

# %%
# Compare two separate uncertainty sources with the central model energy.
gaia = shell(32.70, x, shots)
# Increasing the inferred mass lowers this model energy, so evaluate +ΔM first.
mass_change = 100 * (
    np.array([shell(32.70 + dm, x, shots).exact for dm in (0.82, 0.0, -0.82)]) / gaia.exact - 1
)
sampling = 100 * (np.array([gaia.p10, gaia.median, gaia.p90]) / gaia.exact - 1)
print("Gaia BH3   ΔE/E (%)")
print("Mass endpoints  ", mass_change.round(4))
print("Aer P10/50/90   ", sampling.round(4))

# The gravitational angular radius sets the Schwarzschild shadow scale.
theta_g, d_shadow, err_shadow = 5.125, 48.7, 7.0  # μas
d_sch = 6 * np.sqrt(3) * theta_g
print(f"Sgr A*  Schwarzschild = {d_sch:.2f} μas    EHT = {d_shadow} ± {err_shadow} μas")

fig, (a, b) = plt.subplots(1, 2, figsize=(10, 2.8), layout="constrained")
for ax in (a, b):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_ylim(-0.6, 1.6)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", alpha=0.2)
# Keep sampling quantiles separate from the mass endpoints.
for y, col, (low, center, high) in [(1, "#165795", mass_change), (0, "#AE4119", sampling)]:
    a.errorbar(
        center, y, xerr=[[center - low], [high - center]], fmt="o", capsize=6, lw=2, color=col
    )
a.set_title("Gaia BH3 · Shell model", loc="left")
a.set_yticks([0, 1], ["Aer P10–90", "Mass range"])
a.set_xlabel("Change in energy (%)")
b.set_title("Sgr A* · Shadow diameter", loc="left")
b.errorbar(d_shadow, 0, xerr=err_shadow, fmt="o", capsize=6, lw=2, color="#AE4119")
b.plot(d_sch, 1, "o", color="#165795")
b.axvline(d_sch, ls=":", color="#165795")
b.set_yticks([0, 1], ["EHT", "Schwarzschild"])
b.set_xlim(39, 58)
b.set_xlabel("Angular diameter (μas)")
plt.show()

# %% [markdown]
# For Gaia BH3 the mass endpoints change my energy by **−4.83% and +5.21%**. That is much larger than the spread of the 32 fits. The two bars answer different questions and have different statistical meanings. The left panel shows what the mass estimate implies **if** I impose these walls. Gaia measured the orbit.
#
# The Schwarzschild prediction of **53.26 μas** lies inside the quoted EHT shadow interval. The blue point uses the central orbital scale. Even the larger of its two reported uncertainties moves the prediction by only 0.21 μas. This comparison probes light propagation in the assumed spacetime. It cannot verify the shell energy, the VQE output or Hawking emission.
#
# [Try other masses in the lab](https://tihulu.github.io/400-Project-METU/lab/#observations) · [Follow the separate photon calculation](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/stellar.ipynb) · [Scale conversion](https://github.com/Tihulu/400-Project-METU/blob/main/lab/scale.py) · [Independent matrix check](https://github.com/Tihulu/400-Project-METU/blob/main/lab/test_scale.py)

# %% [markdown]
# ### Optional check · When can one run supply a whole curve?
#
# In a simpler calibration problem, $H(r)=s(r)K$ with $s(r)>0$. The input $r$ labels an external scale in this test. The walls and positions from the shell experiment do not enter. All Pauli terms contain only $I$ and $X$, so a single choice of measurement basis works. Every point on a rescaled curve uses the same fitted state and shares its statistical errors.
#
# $$
# s(r)=\tfrac12\left(1+\tfrac5{2r}\right)^{1/4},\quad
# E_{\min}(r)=s(r)\frac{\pi}{16},\quad
# \widehat E(r)=s(r)\widehat{\langle K\rangle}.
# $$
#
# The [calibration table](https://github.com/Tihulu/400-Project-METU/blob/main/lab/control.csv) has one independent fit per radius plus a separate test of 32 shared fits for each strategy. In the shared test I compare a three-angle Rotosolve rule with a two-point rule. At fixed values of the other angles the cost has the form $c+a\sin\theta$, so testing $\pm\pi/2$ suffices for that coordinate. The shell Hamiltonian changes shape with radius. I fit it again at every point.

# %%
# For this calibration operator, scaling K by a positive constant preserves its eigenvectors.
control = np.genfromtxt(folder / "control.csv", names=True, delimiter=",")
np.testing.assert_allclose(control["scale"] * np.pi / 16, control["exact"])
# Select the recorded independent check nearest r = 2.6.
i = np.argmin(abs(control["r"] - 2.6))
print("Independent test at r = 2.6")
print(f"E = {control['exact'][i]:.8f}    VQE = {control['sampled'][i]:.8f}")
print("Error in the mean of 32 shared fits")
for method in ("roto", "sign"):
    # Shared fits give a constant fractional error across this control scan.
    ratio = control[method + "_mean"] / control["exact"]
    np.testing.assert_allclose(ratio, ratio[0])
    print(f"{method:5}  {abs(ratio[0] - 1):.4%}")

# %% [markdown]
# ### Sources and data
#
# - [D. Tong, General Relativity §6.1](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html) gives the exterior metric. The choice of a spatial Laplacian, hard walls, and a two-mode trial space defines this experiment.
# - [Peruzzo et al.](https://arxiv.org/abs/1304.3061) describe the hybrid variational approach. [Ostaszewski, Grant and Benedetti](https://arxiv.org/abs/1905.09692) give the trigonometric optimization method.
# - [Shell solver](https://github.com/Tihulu/400-Project-METU/blob/main/lab/experiment.py) · [Calibration](https://github.com/Tihulu/400-Project-METU/blob/main/lab/control.py) · [Shell tests](https://github.com/Tihulu/400-Project-METU/blob/main/lab/test_experiment.py) · [Aer tests](https://github.com/Tihulu/400-Project-METU/blob/main/lab/test_measured.py) · [Aer script](https://github.com/Tihulu/400-Project-METU/blob/main/lab/measured.py) · [Aer summary](https://github.com/Tihulu/400-Project-METU/blob/main/lab/measured-summary.csv) · [Aer histograms](https://github.com/Tihulu/400-Project-METU/blob/main/lab/measured.csv) · [NumPy summary](https://github.com/Tihulu/400-Project-METU/blob/main/lab/results.csv) · [NumPy runs](https://github.com/Tihulu/400-Project-METU/blob/main/lab/runs.csv)
#
# **One more test.** Change the shot count in step 6 to 256 and leave the seed fixed. Check which of the three errors in step 7 changes, then compare the spread with `sweep_plot(256)`.

# %% [markdown]
# ## 14c · Three photon modes and the distance to the source
#
# In the shell I measured a kinetic energy in model units. To predict an emitted frequency I have to supply a mass and a field. In the photon calculation $w=2\pi GM\nu/c^3$ and the transmission grid gives $w_*=0.228$. At ten solar masses the peak is 736.7 Hz. The six-qubit circuit samples the occupation of a field mode. The four shell qubits encode a radial position.
#
# **[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](modes.ipynb)

# %% [markdown]
# ## Which frequencies did the telescopes sample?
#
# In the fixed-shape shell the confinement energy scales as $M^{-2}$. The photon peak follows a different law. Doubling the mass halves the peak frequency, even as the rest energy $Mc^2$ doubles.
#
# The $10\,M_\odot$ example is a reference mass. For a nearby mass scale I use [V404 Cyg](https://arxiv.org/abs/1004.5358) at $9\,M_\odot$. The last column is a **frequency ratio** $\nu_{\rm obs}/\nu_*$.

# %%
# Use the recorded source-band catalogue and its mass-dependent photon peak.
from pathlib import Path
import sys

band_root = next(
    p for p in (Path.cwd(), *Path.cwd().parents) if (p / "further/source_bands.py").is_file()
)
if str(band_root) not in sys.path:
    sys.path.insert(0, str(band_root))
from further.source_bands import records, peak_hz as photon_peak_hz

band_rows = records()
# Select fixed observing epochs by ID so nearby frequencies remain distinct.
by_id = {r["id"]: r for r in band_rows}
print(f"10 solar masses   {photon_peak_hz(10):.3f} Hz   reference only")
print("System        Peak (Hz)   Band (GHz)       Fν (mJy)      νobs / ν*")
for band_id, name in [
    ("v404_486", "V404 Cyg"),
    ("cyg_221", "Cygnus X-1"),
    ("sgr_220", "Sgr A*"),
]:
    row = by_id[band_id]
    # The selected flux densities have symmetric quoted errors in Jy.
    assert row["kind"] == "density" and row["minus"] == row["plus"]
    # Convert both flux and its uncertainty to mJy. The final ratio compares frequencies.
    flux = f"{1000 * row['value']:.4g} ± {1000 * row['plus']:.3g}"
    print(
        f"{name:12} {row['peak_hz']:10.5g} {row['nu_hz'] / 1e9:11.4g} {flux:>17} {row['ratio']:13.3g}"
    )

# %% [markdown]
# At 221 GHz [Cygnus X-1](https://arxiv.org/pdf/astro-ph/9910184#page=2) was measured in 1998. For [Sgr A*](https://doi.org/10.3847/2041-8213/ac6675) I represent the April 2017 average over 213–229 GHz by 220 GHz. Its flux density was about **180 times** the Cygnus X-1 value. The frequencies and epochs differ. The measurements sample the source environments, far above the predicted peaks. None provides a Hawking flux measurement at the peak.
#
# **[All bands, plots and units](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/source-bands.ipynb)** · [Observatory](https://tihulu.github.io/400-Project-METU/observatory/#source-bands) · [V404 Cyg measurements](https://doi.org/10.1111/j.1365-2966.2009.15419.x)

# %% [markdown]
# ## 16b · Could I save energy evaluations?
#
# I kept the same four-qubit register for the [poster comparison](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab), where all ten Rotosolve starts finished within $0.01\,\pi/16$ of the exact kinetic minimum with 1,024 samples per call. The [shell experiment](https://tihulu.github.io/400-Project-METU/lab/#shell-errors) uses a different operator. It gives me a way to ask how many energy evaluations I need when three methods agree on the four-mode minimum.
#
# [Run the five comparisons and export a plan](budget.ipynb)

