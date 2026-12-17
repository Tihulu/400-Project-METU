# %% [markdown]
# # Hawking radiation · Which optimizer would I use with a fixed number of shots?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](thermal-optimizers.ipynb) · [Python source](thermal-optimizers.py) · [Environment](../requirements.txt)
#
#
# **Worked source** · [Python script](thermal-optimizers.py) · Run the cells in order. The numbered comments match the Python file.
#
# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# **What I measure here.** I give each method a fixed training budget and check the measured occupation against the finite thermal target. The parent Hamiltonian is a training cost. The earlier comparison in the particle model instead reported energy error on $K$.
#
# $$
# \epsilon_N=\left|\widehat{\langle N_A\rangle}-\bar n_D\right|,\qquad D=8
# $$
#
# [Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations)
#
# In my [first six-qubit calculation](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/hawking-vqe.ipynb) I gave the optimizer exact expectation values. I only sampled the state at the end. What happens if every decision during training also depends on a finite sample?
#
# I reuse a circuit that represents one thermal mode of a massless scalar field on a fixed Schwarzschild background. I know its correct angles, so I can tell how close each optimizer gets. The 2022 test-particle energy plays no role here. I take the Hawking temperature as a physical input.
#
# Keep the full repository. Install the [notebook environment](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/README.md) and choose **Restart Kernel and Run All Cells**. I use a CPU simulator. The only noise in this experiment comes from sampling. The plots use [saved results](https://github.com/Tihulu/400-Project-METU/blob/main/further/thermal_optimizers.csv), and I rerun a selected comparison below.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/thermal-optimizers.tr.ipynb) · [Python implementation](https://github.com/Tihulu/400-Project-METU/blob/main/further/thermal_optimizers.py) · [Tests](https://github.com/Tihulu/400-Project-METU/blob/main/further/test_thermal_optimizers.py)

# %% [markdown]
# ## 1 · What should I measure?
#
# For a source of mass $M$ and angular frequency $\omega$ I use $G=c=\hbar=k_B=1$. The [Hawking temperature](https://doi.org/10.1007/BF02345020) fixes the probability ratio $q$ of consecutive occupations before transmission through the curvature barrier.
#
# $$
# T_H=\frac{1}{8\pi M},\qquad w=M\omega,\qquad
# q=e^{-\omega/T_H}=e^{-8\pi w}.
# $$
#
# Three bits encode $n=0,\ldots,7$. I normalize the geometric distribution on those $D=8$ levels. The last term below tells me exactly how much the cutoff changes the mean. Every optimizer is scored against the same finite target $\bar n_D$.
#
# $$
# p_n^{(D)}=\frac{(1-q)q^n}{1-q^D},\quad
# \bar n_D=\sum_{n=0}^{D-1}n p_n^{(D)}
# =\frac{q}{1-q}-\frac{Dq^D}{1-q^D}.
# $$
#
# I chose $w=0.12$ because the energy spectrum peaks there on the [30-frequency grid](https://github.com/Tihulu/400-Project-METU/blob/main/further/hawking.csv) of the previous experiment.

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

# Computation 01 · Fix the number of representable levels and calculate the finite target mean.
from pathlib import Path
import csv
import sys
import numpy as np
import matplotlib.pyplot as plt
from qiskit.quantum_info import Statevector

# Start in the repository root or its notebooks folder.
root = next((p for p in (Path.cwd(), *Path.cwd().parents)
             if (p / "further" / "thermal_optimizers.py").is_file()), None)
if root is None:
    raise FileNotFoundError("Use the full 400-Project-METU checkout.")
sys.path.insert(0, str(root / "further"))
import pair_vqe as pv
import thermal_optimizers as opt
import hawking

w, bits = 0.12, 3
D = 2**bits
q = np.exp(-8*np.pi*w)
levels = np.arange(D)
# Normalize the geometric law on n = 0,…,D−1 before computing the estimator target.
p = (1-q) * q**levels / (1-q**D)
target = float(p @ levels)
# Check both normalization and the closed-form finite mean used in later scoring.
np.testing.assert_allclose([p.sum(), target], [1, pv.finite_mean(w, bits)])
print(f"w = {w}     n_D = {target:.9f}     n_∞ = {q/(1-q):.9f}")

# %% [markdown]
# ## 2 · Can I prepare the state without searching for angles?
#
# The register $A$ stores the occupation. An auxiliary register $B$ stores a copy. Reading only $A$ gives the thermal probabilities. The binary expansion $n=\sum_j2^jn_j$ turns $q^{n/2}$ into a product of weights, one per pair.
#
# $$
# |\Phi_D\rangle=\sum_n\sqrt{p_n^{(D)}}\,|n\rangle_B|n\rangle_A
# =\bigotimes_{j=0}^{2}|\phi_j\rangle,\qquad
# |\phi_j\rangle=\frac{|00\rangle+t_j|11\rangle}{\sqrt{1+t_j^2}},\quad
# t_j=q^{2^j/2}.
# $$
#
# A rotation $R_y$ on $A_j$ followed by a controlled X on $B_j$ prepares the left side below. Matching the ratio of amplitudes gives the exact angle on the right. This is my direct control. It needs zero training shots.
#
# $$
# |\psi_j(\theta_j)\rangle=\cos(\theta_j/2)|00\rangle+\sin(\theta_j/2)|11\rangle,
# \qquad \theta_j^*=2\arctan t_j.
# $$
#
# VQE tries to bring the sum of the three pair penalties to zero. This dimensionless cost tests state preparation. I measure the number operator separately to estimate the occupation.
#
# $$
# H_{\rm prep}=\sum_j(I-|\phi_j\rangle\langle\phi_j|),\qquad
# C(\theta)=\langle H_{\rm prep}\rangle=\sum_j\sin^2\!\frac{\theta_j-\theta_j^*}{2}.
# $$
#
# $$
# N_A=\sum_j2^j\frac{I-Z_{A_j}}2,\qquad
# n(\theta)=\langle N_A\rangle=\sum_j2^j\sin^2(\theta_j/2).
# $$

# %%
# Computation 02 · Derive the direct preparation angles from the binary weights as a control.
weight = 2**np.arange(bits)
t = q**(weight/2)
# The tangent of the half angle is the amplitude ratio within each pair.
theta_star = 2*np.arctan(t)
H, N = pv.parent(w, bits), pv.number_op(bits)

# Use exact expectations to diagnose the prepared state separately from counts used in
# training.
def evaluate(theta):
    state = Statevector.from_instruction(pv.circuit(theta))
    return np.array([state.expectation_value(op).real for op in (H, N)])

cost, occupation = evaluate(theta_star)
np.testing.assert_allclose([cost, occupation], [0, target], atol=1e-13)
print("θ* =", theta_star.round(7))
print(f"C = {cost:.2e}    ⟨N⟩ = {occupation:.9f}")

# The same angle error costs the same on each pair. Does it shift n equally?
print("\nj       C           Δn")
for j in range(bits):
    trial = theta_star.copy()
    # Perturb one pair at a time to isolate the effect of the binary place value on number
    # error.
    trial[j] += 0.1
    c, n = evaluate(trial)
    np.testing.assert_allclose(c, np.sin(0.1/2)**2, atol=1e-13)
    print(f"{j}   {c:.7f}   {n-target:+.7f}")

# %% [markdown]
# ## 3 · What does one noisy cost evaluation look like?
#
# A cost near $10^{-16}$ is numerical roundoff. The last three rows have equal penalties and different occupation errors. That is why I track both quantities. To estimate the penalty I expand the projector in Pauli operators. For one pair, $XX$ means $X\otimes X$.
#
# $$
# z_j=\cos\theta_j^*,\qquad x_j=\sin\theta_j^*,\qquad
# \Pi_j=|\phi_j\rangle\langle\phi_j|
# =\tfrac14[II+ZZ+z_j(ZI+IZ)+x_j(XX-YY)].
# $$
#
# The two bits in each pair always agree in the $Z$ basis. Consequently $ZZ=1$ and the two single-qubit $Z$ outcomes are equal. Bars denote averages over shots. In each basis I read all three pairs together.
#
# $$
# \widehat C_j=\frac12-\frac{z_j}{2}\overline Z_{A_j}
# -\frac{x_j}{4}\big(\overline{XX}_j-\overline{YY}_j\big),
# \qquad \widehat C=\sum_j\widehat C_j.
# $$
#
# For $X$ readout I first apply a Hadamard gate. For $Y$ I apply $S^\dagger$ followed by Hadamard. A bit $b$ represents the sign $(-1)^b$. A pair parity is the product of those two signs.

# %%
# Computation 03 · Reconstruct local penalties from three global Pauli measurement settings.
def sampled_cost(theta, shots=512, seed=400):
    means = {}
    for i, basis in enumerate("XYZ"):
        circuit = pv.circuit(theta)
        # Undo the phase for Y, then rotate X or Y eigenvectors to the computational basis.
        if basis == "Y":
            circuit.sdg(range(2*bits))
        if basis != "Z":
            circuit.h(range(2*bits))
        state = Statevector.from_instruction(circuit)
        # Use independent pseudorandom draws in the three measurement bases.
        state.seed(seed+i)
        samples = state.sample_counts(shots=shots)
        total = np.zeros(bits)
        for key, count in samples.items():
            # Qiskit prints the least significant bit on the right.
            signs = 1 - 2*np.array(list(key[::-1]), dtype=int)
            A, B = signs[:bits], signs[bits:]
            if basis == "Z":
                np.testing.assert_array_equal(A, B)
            # Use one Z sign for a matched pair and joint parity for the two transverse bases.
            total += count * (A if basis == "Z" else A*B)
        means[basis] = total / shots
    # Combine the sample means with the analytically known parent-Hamiltonian coefficients.
    return (0.5 - np.cos(theta_star)*means["Z"]/2
            - np.sin(theta_star)*(means["X"]-means["Y"])/4)

start = np.array([0.85, -0.5, 0.65])
sampled = sampled_cost(start)
print("Pair penalties", sampled.round(6))
print(f"3 × 512 = 1536 shots    Ĉ = {sampled.sum():.6f}    C = {evaluate(start)[0]:.6f}")

# %% [markdown]
# ## 4 · Three calls instead of nine
#
# For the repeated fits I can sample the very same statistics faster. The pairs are independent. In each setting I only need a sign, whose probability of being positive is $(1+\mu)/2$. I draw a new binomial count for every pair and setting. The three means on each pair are
#
# $$
# \mu_{XX}=\sin\theta_j,\qquad
# \mu_{YY}=-\sin\theta_j,\qquad \mu_Z=\cos\theta_j.
# $$
#
# [Rotosolve](https://arxiv.org/abs/1905.09692) fits the cost of shifting one angle by $\delta$. To find the minimum I only need the values $f_0,f_+,f_-$ at $0,+\pi/2,-\pi/2$.
#
# $$
# \begin{aligned}
# f(\delta)&=c+a\cos\delta+b\sin\delta,\\
# a&=f_0-(f_++f_-)/2,\qquad b=(f_+-f_-)/2,\\
# \delta_{\min}&=\operatorname{atan2}(-b,-a).
# \end{aligned}
# $$
#
# The scalar implementation adds the three penalties, then updates one angle at a time. Three angles take nine calls. In my parallel version I **keep the three local penalties** and shift all angles together. Since $C_j$ depends only on $\theta_j$, I recover all three minima from three calls. I would have to revisit that shortcut if gates coupled different pairs.

# %%
# Computation 04 · Fit all three local sinusoids with shared evaluations at the current and shifted angles.
def parallel_step(theta, local):
    f0 = local(theta)
    # Each pair depends on one variable, so simultaneous shifts preserve each single-pair fit.
    plus, minus = local(theta + np.pi/2), local(theta - np.pi/2)
    a = f0 - (plus + minus)/2
    b = (plus - minus)/2
    # Point opposite the fitted sine and cosine coefficients to reach the fitted minima.
    return theta + np.arctan2(-b, -a)

# Zero selects exact means in this helper. The second pass uses fresh counts.
for s in [0, 384]:
    meter = opt.Measurements(w, s, np.random.default_rng(400))
    theta = parallel_step(start, meter.local)
    c, n = evaluate(theta)
    # Count calls separately from shots. Each call consumes three settings.
    assert meter.calls == 3
    print(f"Shots per setting = {s:3d}    C = {c:.3e}    Δn = {n-target:+.6g}")
    if s == 0:
        np.testing.assert_allclose([c, n], [0, target], atol=1e-13)

# %% [markdown]
# ## 5 · How should I split the training shots?
#
# I also tried two gradient methods. Both update the angles by $\theta\leftarrow\theta-\eta_k g$. The index $k$ starts at zero. I fixed the learning rates across frequencies.
#
# **[Parameter-shift gradient descent](https://arxiv.org/abs/1811.11184).** Move only angle $j$, using the unit vector $e_j$. Estimating all three derivatives takes six calls per step.
#
# $$
# g_j=\frac{\widehat C(\theta+\tfrac\pi2 e_j)-\widehat C(\theta-\tfrac\pi2 e_j)}{2},
# \qquad \eta_k=\frac{1.8}{\max(1,k-4)}.
# $$
#
# **[Simultaneous perturbation](https://doi.org/10.1109/9.119632) · SPSA.** I adapt Spall’s idea to this particular sinusoidal cost. I draw three independent random signs $\Delta_j\in\{-1,1\}$ and use just two calls per step.
#
# $$
# g=\Delta\frac{\widehat C(\theta+\tfrac\pi2\Delta)-\widehat C(\theta-\tfrac\pi2\Delta)}{2},
# \qquad \eta_k=\frac{0.72}{(1+k/4)^{0.602}}.
# $$
#
# Why divide by two? Without sampling noise, the half-difference equals $\Delta^\mathsf{T}\nabla C$ exactly for a sum of independent first harmonics. Since $\mathbb E[\Delta\Delta^\mathsf{T}]=I$, averaging over directions gives the gradient. This choice of shift and denominator is specific to the cost here.
#
# Each call measures three bases. For training budget $B$ and $L$ calls I allocate $B/(3L)$ shots per setting. Every method gets a separate $S=8192$ shots for the final number measurement. The direct circuit only pays that last cost.
#
# | Training | Updates | Calls | Settings | Shots per setting at B = 3456 |
# |---|---:|---:|---:|---:|
# | Rotosolve | 3 sequential | 9 | 27 | 128 |
# | Parallel Rotosolve | 1 joint | 3 | 9 | 384 |
# | Shift GD | 12 | 72 | 216 | 16 |
# | Shift SPSA | 36 | 72 | 216 | 16 |

# %%
# Computation 05 · Allocate an equal training budget to the trained methods and keep the final readout separate.
budget, seed = opt.BUDGETS[0], 400
names = {"direct": "Direct", "rotosolve": "Rotosolve",
         "parallel": "Parallel", "shift_gd": "Shift GD",
         "spsa": "Shift SPSA"}
runs = {}
print("Method           B       C         ⟨N⟩        n̂")
for method in opt.METHODS:
    # Direct preparation needs no training shots and has its own independent readout.
    B = 0 if method == "direct" else budget
    # The seed fixes the same initial angles. Separate streams handle training, perturbations
    # and readout.
    run = opt.trial(w, method, B, seed)
    runs[method] = run
    # Audit each optimizer schedule by multiplying the number of settings by shots per setting.
    assert run["settings"] * run["shots_per_setting"] == B
    np.testing.assert_allclose(run["start"], runs["direct"]["start"])
    # Check the final state independently in Qiskit.
    c, n = evaluate(run["theta"])
    np.testing.assert_allclose([c, n], [run["cost"], run["n_fit"]], atol=1e-13)
    print(f"{names[method]:16} {B:4d}   {c:.2e}   {n:.6f}  {run['n_shots']:.6f}")

# %% [markdown]
# ## 6 · Would I get the same answer from a different start?
#
# I try 64 seeds, 400 through 463. For a given seed the optimizers start at the same angles, drawn uniformly from $[-\pi/2,\pi/2]$. Training and final readout use separate random streams. I measure the following errors against the finite target.
#
# $$
# \epsilon_{\rm fit}=|n(\theta_{\rm final})-\bar n_D|,
# \qquad
# \epsilon_{\rm read}=\left|\frac{1}{S}\sum_{s=1}^S n_s-\bar n_D\right|.
# $$
#
# The simulator lets me score the final state exactly after training. The second error also includes the randomness of the last $S$ measurements. It can be smaller by chance. I recompute all 64 trials per method at the larger budget and check them against the CSV. For the other frequencies I use the stored summaries.

# %%
# Computation 06 · Check stored statistics by repeating the seeded high-budget trials.
# Index by frequency, method and training shots.
with opt.OUTPUT.open(encoding="ascii", newline="") as stream:
    table = {(float(r["w"]), r["method"], int(r["budget"])):
             {k: float(v) for k, v in r.items() if k != "method"}
             for r in csv.DictReader(stream)}

def lookup(w, method, budget):
    # Direct preparation has a single row shared by the low and high training budgets.
    return table[w, method, 0 if method == "direct" else budget]

low, high = opt.BUDGETS
print("Method           Median fit    Median read    P90 read")
for method in opt.METHODS:
    saved = lookup(w, method, high)
    # Recompute the median and tail summaries for each method before accepting the stored
    # statistics.
    check = opt.summary(w, method, 0 if method == "direct" else high)
    for key in saved:
        np.testing.assert_allclose(saved[key], check[key], atol=1e-13, rtol=1e-10)
    print(f"{names[method]:16} {saved['fit_median']:11.6f}   "
          f"{saved['readout_median']:11.6f}   {saved['readout_p90']:11.6f}")

# %% [markdown]
# ## 7 · What did eight times as many shots buy me?
#
# The two budgets are $3456$ and $27648$ training shots. Each dot is the median of $\epsilon_{\rm read}$ over 64 starts. The horizontal segment extends to the 90th percentile. A longer segment means that some runs fared considerably worse than the median. The dashed line marks the same direct control on both panels.

# %%
# Computation 07 · Display the median and upper tail of the readout error by training budget.
ink, teal, amber, blue = "#192E4C", "#007669", "#AD460B", "#4368A0"
fig, axes = plt.subplots(1, 2, figsize=(10, 3.45), sharey=True, layout="constrained")
order = ("parallel", "shift_gd", "spsa", "rotosolve")
# Use the same direct-preparation baseline in both panels.
base_error = lookup(w, "direct", 0)["readout_median"]
for ax, B in zip(axes, opt.BUDGETS):
    ax.axvline(base_error, color=ink, ls="--", lw=1.6, label=names["direct"])
    for j, method in enumerate(order):
        row = lookup(w, method, B)
        a, b = row["readout_median"], row["readout_p90"]
        y = len(order)-1-j
        color = teal if method == "parallel" else blue
        # The segment spans the median to the 90th percentile across trials. It is not a
        # confidence interval.
        ax.plot([a, b], [y, y], color=color, lw=2)
        ax.scatter(a, y, color=color, s=48, zorder=3)
        ax.plot(b, y, marker="|", ms=11, mew=2, color=color)
    ax.set_yticks(range(4), [names[m] for m in order[::-1]])
    ax.set(xscale="log", xlim=(.0015,.08), ylim=(-.6,3.55),
           xlabel=r"$|\hat n-\bar n_D|$", title=f"B = {B}     ·     w = {w}")
    ticks = [.002, .005, .01, .02, .05]
    ax.set_xticks(ticks, [f"{v:g}" for v in ticks])
    ax.grid(axis="x", alpha=.2)
    ax.spines[["top", "right"]].set_visible(False)
axes[1].legend(frameon=False, loc="upper right", fontsize=9)
plt.show()

# The same starts recur across budgets. Count comparison cells separately.
for metric in ("fit_median", "readout_median"):
    # Count wins within frequency and budget. Reused starts prevent treating these as
    # independent trials.
    winners = [min(order, key=lambda m: lookup(u, m, B)[metric])
               for u in opt.FREQUENCIES for B in opt.BUDGETS]
    print(metric, {names[m]: winners.count(m) for m in order})

# %% [markdown]
# At $w=0.12$, parallel Rotosolve brought the median measured error from $0.00684$ down to $0.00220$. Direct preparation gave $0.00189$ with zero training shots. For these fixed schedules, the parallel update had the smallest median errors of the four trained methods at all five frequencies and both budgets. The table reuses seeds across these ten comparisons. They are correlated.
#
# ## 8 · How much does this change the radiation spectrum?
#
# For one real massless scalar and a fixed Schwarzschild background I take the transmission probabilities $\Gamma_\ell$ from the [classical scattering calculation](https://github.com/Tihulu/400-Project-METU/blob/main/further/scattering.py). Following the [bosonic emission law](https://arxiv.org/pdf/hep-ph/0309054#page=6), I sum just $\ell=0,1,2$. Each angular momentum has $2\ell+1$ orientations. The same positive factor $A(w)$ multiplies the occupation and its absolute error.
#
# $$
# A(w)=\frac{w}{2\pi}\sum_{\ell=0}^{2}(2\ell+1)\Gamma_\ell(w),
# \qquad
# M\frac{d^2E}{dt\,d\omega}=A(w)\bar n,\qquad
# |\delta F|=A(w)\epsilon_{\rm read}.
# $$
#
# In the next table $F_D=A(w)\bar n_D$ is the finite target. These are errors at one frequency. To get an uncertainty on band power I would need to integrate each trial over frequency first.

# %%
# Computation 08 · Propagate occupation errors through a fixed, classically computed transmission.
transmission = hawking.read_transmissions(pv.INPUT)
# At this frequency the angular sum and energy factor enter only as a linear multiplier.
A = w/(2*np.pi)*sum((2*ell+1)*transmission[w, ell] for ell in hawking.MODES)
print(f"F_D = {A*target:.9g}     F_∞ = {A*q/(1-q):.9g}")
print("Method           Median |δF|     Relative to F_D")
for method in opt.METHODS:
    # Multiplying by A changes the absolute error but leaves its relative size unchanged.
    error = lookup(w, method, high)["readout_median"]
    print(f"{names[method]:16}  {A*error:.5g}       {error/target:8.2%}")

# %% [markdown]
# ## 9 · When can a small error be misleading?
#
# Near the high-frequency end almost every shot returns zero. The probability that all $S$ measurements of a perfectly prepared state return zero is
#
# $$
# P(\hat n=0)=\left(p_0^{(D)}\right)^S
# =\left(\frac{1-q}{1-q^D}\right)^S .
# $$
#
# I plot the finite target alongside the median absolute error after training, before any readout noise. If the error rises above the target, the fitted signal is already unreliable. Then I count the batches of 8192 shots that returned only zeros.

# %%
# Computation 09 · Compare typical training errors with rare-event statistics in the high-frequency tail.
ws = np.array(opt.FREQUENCIES)
targets = np.array([lookup(u,"direct",0)["target"] for u in ws])
q_grid = np.exp(-8*np.pi*ws)
# log1p retains precision when q is tiny.
# Raise the vacuum probability of one mode measurement to the full final-readout budget.
p_empty = np.exp(opt.READOUT * (np.log1p(-q_grid) - np.log1p(-q_grid**D)))
fig, ax = plt.subplots(figsize=(8, 3.7), layout="constrained")
ax.semilogy(ws, targets, "o-", color=ink, label=r"$\bar n_D$", lw=2)
for B, color, marker in [(low, amber, "s"), (high, teal, "^")]:
    # Overlay the fit error before final readout to see whether it already exceeds the target.
    errors = [lookup(u, "parallel", B)["fit_median"] for u in ws]
    ax.semilogy(ws, errors, marker+"--", color=color, label=f"Parallel · B = {B}")
ax.set(title="Mode occupation and median fit error",
       xlabel=r"$w=M\omega$", xticks=ws, ylabel="Quanta")
ax.spines[["top","right"]].set_visible(False)
ax.grid(axis="y", alpha=.22)
ax.legend(frameon=False, fontsize=9, loc="lower left")
plt.show()
print("w       n_D        P(n̂=0)      Empty batches out of 64 · direct")
for u, n, prob in zip(ws, targets, p_empty):
    # Compare the predicted all-vacuum probability with the recorded direct-preparation
    # samples.
    zero = int(lookup(u, "direct", 0)["zero_reads"])
    print(f"{u:.2f}   {n:9.4g}    {prob:8.3%}      {zero}")

# %% [markdown]
# ## Which method would I keep?
#
# At $w=0.60$ the expected occupation is about $2.825\times10^{-7}$. Even the direct circuit returned only zeros in 63 of 64 batches. A zero estimate has a tiny absolute error and a **100% relative error**. More training cannot resolve a rare event that the final readout almost always misses.
#
# For this known distribution I would compute the mean analytically. If I need a quantum state for a later circuit, I would prepare the three pairs directly. For a study of variational training on this particular cost I would keep the parallel update and a direct control. Its advantage comes from the independence of the pairs. The experiment includes neither gate errors nor decoherence, and it does not derive Hawking emission from the test-particle Hamiltonian.
#
# **Try it.** In section 6 change `high` to `low` inside the loop and compare the tails. To regenerate all 45 summaries, run the following command at the repository root.
#
# ```bash
# python further/thermal_optimizers.py --out results/thermal_optimizers.csv
# ```
