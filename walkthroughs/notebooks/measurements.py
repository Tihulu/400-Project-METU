# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](measurements.ipynb) · [Python source](measurements.py) · [Environment](../requirements.txt)
#
#
# ## What do I see after 4,096 shots?
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# I picked a point near the peak of the [scalar power spectrum](horizon-qft.ipynb). The six-qubit statevector gives about 0.052 quanta per mode there. If I have to learn the angles from measurements, how much of that signal survives? I will fit the circuit, count the outcomes, then deliberately let the simulator misread one bit in a hundred.
#
# I use **Qiskit Aer** for the field experiment. At the end I return to my original four-qubit test particle and measure its corrected Hamiltonian in a different basis. All counts are simulated. I used no quantum hardware.
#
# Keep the repository together. Install the [notebook requirements](../requirements.txt) with Python 3.12 and run the cells in order. Change `W` and `SHOTS` below to revisit another point. I rerun selected fits and read the complete scans from the saved tables. [Field code](../../further/field_shots.py) · [Particle code](../../further/radius_shots.py) · [Interactive plots](https://tihulu.github.io/400-Project-METU/#measurements)
#
# [**Five separate VQE targets**](radial-targets.ipynb) · [Compare them online](https://tihulu.github.io/400-Project-METU/#check)
#
# With $\psi_i=1+M/(2r_i)$, $s_i=\psi_i^{1/4}/2$ and $A_i=\prod_{j=1}^i s_j$, my original loop gave $2A_iK$. I now build $s_iK$ each time. The linked experiment also fits $2s_iK$, $A_iK$ and the spatial kinetic term $K/\psi_i^4$ at $m=1$. Each target has its own exact reference and independent sampled fit.

# %% [markdown]
# ### 1 · What is the target?
#
# I use $G=c=\hbar=k_B=1$ and a real massless scalar field on a fixed Schwarzschild background. For $w=M\omega$ I read the ratio $q$ estimated earlier from the two frequency signs of a 14-qubit inverse quantum Fourier transform. I keep this input fixed throughout each fit. This isolates the errors of the second, six-qubit circuit.
#
# Three qubits store an integer $n=0,\ldots,7$. A second register holds a copy to purify the state. Tracing out the copy gives the probabilities below. The unbounded Bose occupation uses the analytic temperature and serves as a separate reference.
#
# $$|\Psi_q\rangle=\sum_{n=0}^{7}\sqrt{p_n}\,|n\rangle_B|n\rangle_A,\qquad
#  p_n=\frac{(1-q)q^n}{1-q^8}.$$
#
# $$\bar n_8=\sum_{n=0}^{7}n p_n,\qquad
#  \bar n_{\rm Bose}=\frac{1}{\exp(8\pi w)-1}.$$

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

# Step 01. Fix the dimensionless frequency and shot count. Compute the target occupation with
# the same cutoff as the three measured bits.
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
import qiskit, qiskit_aer

W, SHOTS = 0.12, 4096  # 0.02, 0.04, …, 0.60  |  256, 1024, 4096
ROOT = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p/"further/field_shots.py").is_file())
sys.path.insert(0, str(ROOT/"further"))
import field_shots as field
import radius_shots as probe
from pair_vqe import circuit

def table(name):
    return np.genfromtxt(ROOT / "further" / (name + ".csv"), delimiter=",", names=True)

def at(rows, **values):
    match = np.ones(len(rows), dtype=bool)
    for k, v in values.items():
        match &= np.isclose(rows[k], v, atol=1e-12, rtol=0)
    return rows[match]

# Reject an ambiguous setting instead of silently choosing a realization.
def one(rows, **values):
    result = at(rows, **values)
    if len(result) != 1:
        raise ValueError(f"Choose one saved setting: {values}")
    return result[0]

data = table("field_shots")
reference = table("horizon_flux")
point = one(data, w=W, shots=SHOTS, error=0)
q = one(reference, w=W)["ratio"]
levels = np.arange(8)
prob = q**levels / np.sum(q**levels)
target = levels @ prob
bose = 1/np.expm1(8*np.pi*W)
np.testing.assert_allclose([target, bose, q], [point["target"], point["bose"], point["q"]])
print("Qiskit", qiskit.__version__, " · Aer", qiskit_aer.__version__)
print(f"w = {W:.2f}    q = {q:.9f}    n₈ = {target:.9f}    n (Bose) = {bose:.9f}")

# %% [markdown]
# ### 2 · What does the optimizer measure?
#
# An $R_y$ rotation and a controlled X create a pair. With three independent pairs the binary weight $2^j$ determines the target angle at each position. The variable $t_j$ is a ratio of amplitudes. I minimize a sum of penalties for missing the individual pair targets.
#
# $$|\psi_j(\theta_j)\rangle=\cos(\theta_j/2)|00\rangle+\sin(\theta_j/2)|11\rangle,\qquad
#  |\phi_j\rangle=\frac{|00\rangle+t_j|11\rangle}{\sqrt{1+t_j^2}},\quad t_j=q^{2^j/2}.$$
#
# $$H_{\rm prep}=\sum_{j=0}^2\left(I-|\phi_j\rangle\langle\phi_j|\right),\qquad
#  z_j=\frac{1-t_j^2}{1+t_j^2},\quad x_j=\frac{2t_j}{1+t_j^2}.$$
#
# $$C_j=1-\frac{1+\langle ZZ\rangle+z_j(\langle ZI\rangle+\langle IZ\rangle)
#  +x_j(\langle XX\rangle-\langle YY\rangle)}4.$$
#
# All three pairs can share the same $X$, $Y$ or $Z$ setting. For an $X$ measurement I add $H$, for $Y$ I apply $S^\dagger$ followed by $H$. I first draw and verify the preparation using the known angles $\theta_j^\star=2\arctan t_j$. This checks the bit order. The optimizer starts separately.

# %%
# Step 02. Convert the geometric probability ratios to rotation angles. Check the circuit before
# adding sampling uncertainty.
t = q**((2**np.arange(3))/2)
theta_exact = 2*np.arctan(t)
check = circuit(theta_exact)
np.testing.assert_allclose(Statevector.from_instruction(check).probabilities([0,1,2]), prob, atol=1e-14)
print(check.draw(output="text", fold=-1))

# %% [markdown]
# ### 3 · Nine training circuits, then a fresh measurement
#
# Each angle enters one rotation. A shift $\delta$ changes its local cost by a single harmonic. I can fit the three harmonics at once because the pairs do not interact. This is a parallel version of [Rotosolve](https://arxiv.org/abs/1905.09692).
#
# $$C_j(\delta)=c_j+a_j\cos\delta+b_j\sin\delta,\qquad C_{j,\pm}=C_j(\pm\pi/2).$$
#
# $$a_j=C_j(0)-\frac{C_{j,+}+C_{j,-}}{2},\qquad
#  b_j=\frac{C_{j,+}-C_{j,-}}{2},\qquad
#  \delta_j^\star=\mathrm{atan2}(-b_j,-a_j).$$
#
# $$N_A=\sum_{j=0}^{2}2^j\frac{I-Z_j}{2},\quad
#  \hat n=\frac{1}{S}\sum_{n=0}^7 n\,c(n),\qquad \sum_n c(n)=S.$$
#
# I spend $3\times3\times S$ shots fitting the angles, then another $S$ shots on a fresh $Z$ measurement of register A. Here $c(n)$ counts all strings with the same $A$ value. For each of 24 trials the optimizer sees only the sampled Pauli data. I print the **exact** preparation costs afterwards as diagnostics. The cost measures state preparation error. The occupation counts quanta.

# %%
# Step 03. Fit with finite counts and then measure afresh. Decode the three-bit histogram into
# an occupation number.
def batch(e):
    return field.run_batch(W, SHOTS, e, repeats=24, seed=400)

# Use an explicit integer index for every outcome so unobserved occupations retain zero counts.
def histogram(record, size=8):
    return np.array([record[f"c{i}"] for i in range(size)], dtype=int)

def summary(rows, key="n"):
    xs = np.array([row[key] for row in rows])
    return np.r_[xs.mean(), np.quantile(xs, [.1, .5, .9])]

runs = batch(0.0)
trial = runs[0]
counts = histogram(trial)
assert counts.sum() == SHOTS
np.testing.assert_allclose(counts @ levels / SHOTS, trial["n"])
print(f"{len(runs)} × (9 + 1) × {SHOTS} = {len(runs)*10*SHOTS:,} shots")
print(f"C = {trial['initial_cost']:.6g} → {trial['final_cost']:.6g}    n̂ = {trial['n']:.8f}")
print("Mean, 10th, 50th, 90th percentiles")
print("Aer    ", summary(runs))
print("CSV    ", np.array([point[k] for k in ("mean","p10","median","p90")]))
print("n      A₂A₁A₀    c(n)")
for n, count in enumerate(counts):
    print(f"{n}        {n:03b}   {count:5d}")

# %% [markdown]
# ### 4 · How much variation comes from reading the same state?
#
# I freeze the fitted angles of trial 0. I sum over the high bits $B$ of each measured string, replay the $Z$ measurement with another seed, and compare it with the exact probabilities of that particular fitted state. Training error changes $\mu_\theta$. Repeating the final measurement only reduces the scatter around it.
#
# $$p_\theta(n)=\sum_{b=0}^{7}P_\theta(8b+n),\quad
#  \mu_\theta=\sum_n n\,p_\theta(n),\qquad
#  \sigma(\hat n\mid\theta)=\sqrt{\frac{\sum_n(n-\mu_\theta)^2p_\theta(n)}{S}}.$$
#
# On the left, the expected counts are for the trained state. I use $\log_{10}(1+c)$ spacing so empty bins remain visible. On the right each line connects one random start to its fitted cost.

# %%
# Step 04. Freeze the fitted angles and repeat readout. This isolates measurement fluctuations
# from variation in fitted states.
theta = [trial[f"theta{j}"] for j in range(3)]
qc = circuit(theta)
p_fit = Statevector.from_instruction(qc).probabilities([0,1,2])
mu = levels @ p_fit
sigma = np.sqrt((levels-mu)**2 @ p_fit / SHOTS)
qc.measure_all()
# Refit nothing here. Any readout changes are conditional on these frozen angles.
fresh = AerSimulator(max_parallel_threads=1).run(qc, shots=SHOTS, seed_simulator=812).result().get_counts()
replay = np.zeros(8, dtype=int)
for word, value in fresh.items():
    replay[int(word[-3:], 2)] += value
assert replay.sum() == SHOTS
print(f"μθ = {mu:.7f}    σ = {sigma:.7f}    n̂₁ = {trial['n']:.7f}    n̂₂ = {levels @ replay/SHOTS:.7f}")

blue, rust, jade, ink = "#21578b", "#bb542b", "#15796c", "#24364a"
# Show state-preparation error and final sampling noise separately.
def panels():
    fig, axes = plt.subplots(1,2,figsize=(10.8,4.0),layout="constrained")
    fig.patch.set_facecolor("white")
    for a in axes:
        a.spines[["top","right"]].set_visible(False)
        a.spines[["left","bottom"]].set_color("#c4cbd0")
        a.set_axisbelow(True)
        a.grid(axis="y", alpha=.23)
        a.tick_params(labelsize=9, colors=ink)
    return axes

ax, bx = panels()
ticks = np.array([0] + [10**k for k in range(5) if 10**k <= SHOTS])
ax.bar(levels-.18, np.log10(1+counts), width=.35, color=blue, label="Trial 0")
ax.bar(levels+.18, np.log10(1+replay), width=.35, color="#e29445", label="Reread")
ax.scatter(levels, np.log10(1+SHOTS*p_fit), marker="_", s=250, linewidths=1.6,
           c=ink, label="Expected", zorder=4)
ax.set_xticks(levels)
ax.set_yticks(np.log10(1+ticks), labels=ticks)
ax.set(xlabel="n", ylabel="Counts", title="Same angles, two readouts")
ax.legend(loc="upper right", fontsize=9, frameon=False)
cost = np.array([[r["initial_cost"], r["final_cost"]] for r in runs])
bx.plot([0,1], cost.T, "o-", color=blue, lw=1, ms=3, alpha=.35)
bx.plot([0,1], np.median(cost, axis=0), "o-", color=rust, lw=2, label="Median")
bx.set(ylabel=r"$\langle H_{\mathrm{prep}}\rangle$", yscale="log", xlim=(-.12,1.12),
       title="24 fits at one frequency")
bx.set_xticks([0,1], labels=["Start","After one sweep"])
bx.legend(frameon=False, loc="lower left", fontsize=9)
plt.show()

# %% [markdown]
# ### 5 · A one-percent change that matters
#
# Every measured bit flips independently with probability $\epsilon=0.01$ during **both training and readout**. In the final three-bit register, one false high bit carries four times the weight of the low bit. I can correct the expected readout of a fixed state if I know $\epsilon$.
#
# $$P(b'_j=1)=\epsilon+(1-2\epsilon)P(b_j=1),\qquad
#  \mathbb{E}[\hat n_{\rm raw}\mid\theta]=7\epsilon+(1-2\epsilon)\mu_\theta.$$
#
# $$\hat n_{\rm corr}=\frac{\hat n_{\rm raw}-7\epsilon}{1-2\epsilon}.$$
#
# Even the vacuum reads as 0.07 quanta on average. I apply the inverse to the final counts only. This leaves any errors in the learned angles, and it increases the standard deviation of the raw readout by a factor $1/(1-2\epsilon)$. I keep occasional negative estimates to avoid bias from clipping them to zero. A negative estimate is a statistical fluctuation. Physical occupations are nonnegative.

# %%
# Step 05. Invert the affine effect of a one-percent symmetric bit flip. Keep the training
# counts untouched for the bias check.
eps = .01
noisy = batch(eps)
def correct(n):
    return (n - 7*eps)/(1 - 2*eps)
observed = np.array([r["n"] for r in noisy])
np.testing.assert_allclose(correct(observed), [r["corrected"] for r in noisy])
print("                mean         p10          p50          p90")
for name, values in [("Sampling", summary(runs)), ("Raw", summary(noisy)),
                     ("Corrected", summary(noisy,"corrected"))]:
    print(f"{name:14s}", " ".join(f"{n:12.7f}" for n in values))

# The saved counts cover all trials, including zero events.
archive = table("field_counts")
for e in (0., eps):
    subset = at(archive, w=W, shots=SHOTS, error=e)
    h = np.column_stack([subset[f"c{i}"] for i in levels])
    assert len(h) == 24 and (h.sum(axis=1) == SHOTS).all()
    n = h @ levels / SHOTS
    row = one(data, w=W, shots=SHOTS, error=e)
    np.testing.assert_allclose(np.quantile(n,[.1,.5,.9]), [row[k] for k in ("p10","median","p90")])
    np.testing.assert_allclose(n.mean(),row["mean"])
print(f"{len(archive):,} saved histograms")

# %% [markdown]
# ### Why does correcting the last measurement leave a bias?
#
# Write $\eta=1-2\epsilon$. Flipping a bit shrinks a single Pauli mean by $\eta$ and an independent two-bit correlation by $\eta^2$. The unperturbed pair has $\langle ZI\rangle=\langle IZ\rangle=\cos\theta_j$, $\langle XX\rangle=-\langle YY\rangle=\sin\theta_j$ and $\langle ZZ\rangle=1$. Substituting these into the sampled cost predicts the angle learned with arbitrarily many shots.
#
# $$\mathbb E[\hat C_j]=\frac34-\frac{\eta^2+2\eta z_j\cos\theta_j+2\eta^2x_j\sin\theta_j}{4},\qquad
#  \theta_{j,\infty}=\operatorname{atan2}(\eta x_j,z_j).$$
#
# $$\bar n_{\rm corr,\infty}=\sum_j2^j\sin^2(\theta_{j,\infty}/2).$$
#
# At $\epsilon=0$ I recover $2\arctan t_j$. With readout errors the two harmonics shrink differently, so the minimum itself moves. I evaluate that limit analytically below.

# %%
# Step 06. Take the infinite-shot limit of the noisy update. A systematic parameter error can
# survive perfect final readout.
eta = 1 - 2*eps
x, z = 2*t/(1+t**2), (1-t**2)/(1+t**2)
np.testing.assert_allclose(np.arctan2(x,z), theta_exact)
angle_limit = np.arctan2(eta*x,z)
limit = (2**np.arange(3)) @ np.sin(angle_limit/2)**2
print(f"n₈ = {target:.8f}    S → ∞    n (raw) = {7*eps+eta*limit:.8f}    n (corrected) = {limit:.8f}")

# %% [markdown]
# ### 6 · Where is the signal lost?
#
# I use the full [frequency scan](../../further/field_shots.csv). On the left I subtract the eight-level target at each frequency to reveal the offset. On the right I compare the frequency of all-zero measurements with the prediction for a perfectly prepared state in the absence of readout errors.
#
# $$\Delta n=\hat n-\bar n_8,\qquad
#  P(\hat n=0\mid p,S)=p_0^S=\left(\frac{1-q}{1-q^8}\right)^S.$$
#
# Shading spans the 10th to 90th percentiles across 24 independent fits at each point. It describes the spread of single experiments. The all-zero fraction can fall **below** the ideal prediction when training populates excited levels by mistake.

# %%
# Step 07. Sweep the shot budget at fixed error probability. Match the saved records by both
# settings to avoid mixing ensembles.
def scan(shots, error):
    part = at(data, shots=shots, error=error)
    return np.sort(part, order="w")

clean, disturbed = scan(SHOTS, 0), scan(SHOTS, eps)
grid = clean["w"]
ax, bx = panels()
for row, prefix, color, label in [
    (disturbed, "", rust, "1% raw"),
    (disturbed, "corr_", jade, "1% corrected"),
    (clean, "", blue, "Sampling only")]:
    lo, mid, hi = [row[prefix+k]-row["target"] for k in ("p10","median","p90")]
    ax.fill_between(grid, lo, hi, color=color, alpha=.13)
    ax.plot(grid, mid, lw=1.6, marker=".", color=color, label=label)
ax.axhline(0, color=ink, lw=.8, ls=":")
ax.set(title="Occupation error", xlabel="Mω", ylabel="Δn")
ax.legend(fontsize=8, loc="best", ncol=1)
p0 = (1-clean["q"])/(1-clean["q"]**8)
for shots, color in zip([256,1024,4096], [rust, jade, blue]):
    row = scan(shots, 0)
    bx.plot(grid, 100*p0**shots, color=color)
    bx.scatter(grid, 100*row["zeros"]/row["repeats"], color=color, s=14, label=f"S = {shots}")
bx.set(title="All-zero readouts", xlabel="Mω", ylabel="%",
       ylim=(-4,104))
bx.legend(loc="upper left", frameon=False, fontsize=9)
plt.show()

# %% [markdown]
# ### 7 · What happens to the power spectrum?
#
# I keep the [classical transmission coefficients](../../further/scattering.csv) fixed for partial waves $\ell=0,1,2$. I multiply each occupation estimate by a known positive weight. The resulting points estimate the energy flux per unit frequency at infinity, in units scaled by $M$.
#
# $$F(w)=M\,\frac{d^2E}{dt\,d\omega}=A(w)\bar n,\qquad
#  A(w)=\frac{w}{2\pi}\sum_{\ell=0}^{2}(2\ell+1)\Gamma_\ell(w).$$
#
# $$M^2P_{[0.02,0.60]}=\int_{0.02}^{0.60}F(w)\,dw.$$
#
# I split the plot so a noisy tail cannot flatten the peak. Points are medians, shading covers the central 80% of runs at each frequency. For the band integral I use the **mean** across trials. Integrating pointwise medians would give a different statistic. I keep the same 30 frequencies in every comparison.

# %%
# Step 08. Integrate with the archived frequency grid and power factors. The finite interval
# determines the reported band power.
scale = clean["power_scale"]
np.testing.assert_allclose(scale * clean["target"], reference["power"], atol=1e-14)
np.testing.assert_allclose(scale * clean["bose"], reference["power_reference"], atol=1e-14)
ax, bx = panels()
for a, mask, title in [
        (ax, grid<=.24, "Near the peak"),
        (bx, grid>=.24, "High frequencies")]:
    x = grid[mask]
    factor = 1e4 * scale[mask]
    a.axhline(0, color=ink, lw=.7, ls=":")
    for row, prefix, color, label in [
        (disturbed, "corr_", jade, "1% corrected"),
        (clean, "", blue, "Sampling only")]:
        lo, mid, hi = [row[prefix+k][mask]*factor for k in ("p10","median","p90")]
        a.fill_between(x, lo, hi, color=color, alpha=.15)
        a.scatter(x, mid, color=color, s=22, label=label)
    a.plot(x, factor*clean["target"][mask], color=rust, label="8-level target")
    a.set(xlabel="Mω", ylabel="10⁴ M d²E / (dt dω)", title=title)
ax.legend(fontsize=8, loc="best")
plt.show()

for name, curve in [("Bose",clean["bose"]), ("D = 8",clean["target"]),
                    ("Sampling",clean["mean"]),
                    ("1% raw", disturbed["mean"]),
                    ("1% corrected", disturbed["corr_mean"])]:
    print(f"{name:16s} M²P = {np.trapezoid(scale*curve, x=grid):.7e}")

# %% [markdown]
# ### 8 · Back to the test particle
#
# For my 2022 matrix I keep $G=1,\ M=5$. The corrected model with the normalization of [the original dense calculation](normalization.ipynb) contains only Pauli X strings and the identity. Apply a Hadamard on each qubit. A single measured word $b_3b_2b_1b_0$ supplies four signs $x_i=(-1)^{b_i}$ and an energy score. I average whole scores because several terms share bits.
#
# $$s(r)=\frac{1}{2}\left(1+\frac{5}{2r}\right)^{1/4},\qquad
#  H=sK,\quad E_0=s\,\frac{\pi}{16}.$$
#
# $$E(b)=s\,\frac{\pi}{32}\left[9+x_3+3x_2+3x_1+2x_0+
#  2(x_3x_2+x_2x_1+x_1x_0)\right],\qquad
#  \hat E=\frac1S\sum_{b=0}^{15} c(b) E(b).$$
#
# The signs interact in the cost. I vary one angle at a time in the order $0,2,1,3$, spending $12S$ shots on training and $S$ on a new X readout. Qiskit supplies the statevector probabilities, sampled with NumPy during training and Qiskit for the last measurement. First I rerun a single radius, then compare the 39-point scan. With this commuting operator each individual score already obeys $E(b)\ge E_0$.

# %%
# Step 09. Return to the particle Hamiltonian. Evaluate the saved radius histogram using its own
# energy weights and compare uncertainties.
radius = table("radius_shots")
r = 1.0
record = one(radius, shots=SHOTS, r=r)
holdout = probe.trial(r, SHOTS, seed=400)
x3,x2,x1,x0 = (1-2*((np.arange(16) >> j) & 1) for j in (3,2,1,0))
s = .5*(1+5/(2*r))**.25
scores = s*np.pi/32 * (9+x3+3*x2+3*x1+2*x0+2*(x3*x2+x2*x1+x1*x0))
np.testing.assert_allclose(scores.min(), s*np.pi/16)
np.testing.assert_allclose(holdout["counts"] @ scores / SHOTS, holdout["energy"])
np.testing.assert_allclose(histogram(record,16) @ scores / SHOTS, record["first"])
print(f"r = {r:g}    E₀ = {scores.min():.7f}    E (Qiskit) = {holdout['energy']:.7f}    E (CSV) = {record['first']:.7f}")
for b in np.flatnonzero(holdout["counts"]):
    print(f"{b:04b}   × {holdout['counts'][b]:5d}   E(b) = {scores[b]:.7f}")

ax, bx = panels()
row = np.sort(at(radius, shots=SHOTS), order="r")
ax.fill_between(row["r"], row["p10"], row["p90"], color=blue, alpha=.16, label="10–90%")
ax.plot(row["r"], row["exact"], color=rust, label="E₀")
ax.scatter(row["r"], row["median"], color=blue, s=15, label="Median")
ax.set(title=f"Particle energy  ·  S = {SHOTS}", xlabel="r", ylabel="E")
ax.legend(fontsize=9, frameon=False)
for shots, color in zip([256,1024,4096], [rust, jade, blue]):
    row = np.sort(at(radius, shots=shots), order="r")
    excess = 100*(row["mean"]/row["exact"] - 1)
    bx.plot(row["r"], excess, ".-", lw=.9, color=color, label=f"S = {shots}")
    print(f"S = {shots:4d}   ΔE/E₀ = {excess.mean():.3f}%")
bx.set(title="Mean excess over 32 fits", xlabel="r", ylabel="100 × (⟨E⟩ / E₀ − 1)")
bx.legend(fontsize=9, frameon=False)
plt.show()

# %% [markdown]
# ### What I would try next
#
# Set `W = 0.60` and compare `SHOTS = 256` with `4096`. The ideal signal can be much smaller than a single count divided by the shot budget. Compare the target, the fitted-state mean and the raw histogram before attributing excess power to the field. Readout calibration alone cannot repair a state that was prepared incorrectly.
#
# The particle experiment estimates the minimum of a finite matrix. The radiation experiment estimates the occupation of a scalar mode after minimizing a preparation cost. I use separate circuits for these observables. The earlier redshift calculation and the classical barrier coefficients are inputs here. This exercise cannot establish hardware performance, a quantum speedup or a mechanism of information recovery.
#
# [All field counts](../../further/field_counts.csv) · [Particle scan](../../further/radius_shots.csv) · [Regenerate the scans](../../further/README.md#measurements) · [Optimizer comparison](thermal-optimizers.ipynb)
