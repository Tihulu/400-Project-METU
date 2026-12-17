# %% [markdown]
# # Where should I spend the next thousand shots?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](budget.ipynb) · [Python source](budget.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol · Department of Physics, University of Cologne, Germany**  
# [Interactive lab](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab) · [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/lab/budget.tr.ipynb) · [Calculator](https://github.com/Tihulu/400-Project-METU/blob/main/lab/budget.py)
#
# My 2022 PHYS 400 project used a fixed-radius particle model. I started with SLSQP and SPSA. To choose another optimizer I wanted to know which part of the error came from training, the grid and the final readout. Here I work through all five comparisons from the recorded data. These are local simulations.
#
# ## 1 · What is the target?
#
# My poster uses $H(r)=s(r)K$ with $s(r)>0$. The ground state stays fixed. I compare the same 16-angle, four-qubit circuit before the radial scaling, so every estimated energy has the same reference.
#
# $$\Delta E(\theta)=\langle K\rangle_\theta-\frac{\pi}{16},\qquad \text{hit if }\Delta E\leq0.01\,\frac{\pi}{16}.$$
#
# Use Python 3.12 and the packages in the project walkthrough instructions. The cells work offline and leave the archive unchanged.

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

# Recover the original shot and optimizer records from the checkout.
from pathlib import Path
import sys, math, csv, io
from statistics import median
import numpy as np
from matplotlib import pyplot as plt

root = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p / "lab/budget.py").is_file())
if str(root) not in sys.path:
    sys.path.insert(0, str(root))
from lab import budget

# Read recorded trials and check the integer counts before forming aggregate statistics.
data = budget.collect()
tr = False


def label(en, turkish):
    return turkish if tr else en


# Set True to write a new figure and CSV in the current directory.
save_files = False
teal, blue, warm, violet = "#007766", "#3858ad", "#bb532a", "#805497"
plt.rcParams.update(
    {
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.labelcolor": "#133348",
        "text.color": "#133348",
        "font.size": 10,
    }
)
# Use the unscaled four-qubit reference energy throughout the poster comparison.
# Each row represents a joint X-basis measurement, ordered q3 to q0.
bits = (np.arange(16)[:, None] >> np.arange(3, -1, -1)) & 1
signs = 1 - 2 * bits
scores = (np.pi / 32) * (
    9 + signs @ [1, 3, 3, 2] + 2 * (signs[:, :-1] * signs[:, 1:]).sum(axis=1)
)
E0 = scores.min()
np.testing.assert_allclose(E0, np.pi / 16, atol=1e-14)
# Rebuild the independent held-out estimates from 120 fitted trials and one analytic control.
with (root / "further/optimizers.csv").open() as source:
    trials = list(csv.DictReader(source))
# Keep the analytic product-state control separate from the 120 fitted cases.
controls = [t for t in trials if t["mode"] == "analytic"]
assert len(trials) == 121 and len(controls) == 1
np.testing.assert_allclose(float(controls[0]["exact_energy"]), E0, atol=1e-14)
for trial in trials:
    c = np.fromstring(trial["heldout_counts"], sep=" ", dtype=int)
    assert c.size == 16 and c.sum() == int(trial["heldout_shots"])
    np.testing.assert_allclose(c @ scores / c.sum(), float(trial["heldout_energy"]), atol=1e-14)
print("K₀ =", E0, "  1% =", 0.01 * E0)
for mode, group in data["poster"].items():
    print(mode, sum(len(row["all"]) for row in group))

# %% [markdown]
# ## 2 · Why Rotosolve?
#
# With one angle in a single rotation, the cost here has a single harmonic. Set $E_0=E(\theta)$ and $E_\pm=E(\theta\pm\pi/2)$ for this update.
#
# $$E(\theta+\delta)=c+a\cos\delta+b\sin\delta,\quad c=(E_++E_-)/2$$
#
# $$a=E_0-c,\qquad b=(E_+-E_-)/2,\qquad \delta_{\min}=\operatorname{atan2}(-b,-a).$$
#
# When both coefficients vanish I leave that angle alone. [Rotosolve](https://arxiv.org/abs/1905.09692) repeats this coordinate update. I gave each method the same ten starts and at most 768 evaluations. In the sampled branch each call uses 1,024 multinomial draws in the joint X basis. Both branches use the exact expectation to **score the final state**. [Code](https://github.com/Tihulu/400-Project-METU/blob/main/further/optimizers.py) · [Raw fits](https://github.com/Tihulu/400-Project-METU/blob/main/further/optimizers.csv)

# %%
# Use the final ideal expectation to score both types of training.
opt = data["poster"]


def hits(row, tol=0.01):
    # A hit means the final energy is within the chosen fraction of the ground energy.
    return sum(x <= tol * E0 for x in row["all"])


# Recalculate the median gap and actual training cost from all starts.
for trial in trials:
    assert int(trial["calls"]) <= int(trial["budget"])
    assert int(trial["calls"]) * int(trial["shots_per_call"]) == int(trial["train_shots"])
for mode, group in opt.items():
    print(mode)
    for row in group:
        subset = [r for r in trials if r["mode"] == mode and r["method"] == row["name"]]
        gaps = [float(r["exact_energy"]) - E0 for r in subset]
        assert len(gaps) == 10
        np.testing.assert_allclose(median(gaps), row["gap"], atol=1e-14)
        print(
            f"{row['name']:18}  ΔE = {row['gap']:.6g}    {hits(row):2d}/10    calls = {row['calls']:5g}"
        )
# Confirm the ranking at the median without assuming every individual run wins.
assert [opt[m][0]["name"] for m in ["ideal", "sampled"]] == ["SLSQP", "Rotosolve"]
assert hits(opt["sampled"][0]) == 10

# %% [markdown]
# ## 3 · Calls, shots and accuracy
#
# I use a median over starts for the energy gap, and count calls only once per ideal fit. The lower left panel compares 240 shell grids. The right panel uses $w=0.228$ at the photon number peak and 24 independent trials per budget. For a target $n_B$,
#
# $$\mathrm{RMSE}=\sqrt{\frac1{24}\sum_j(\hat n_j-n_B)^2}.$$
#
# S is the shots per setting. The VQE branch needs nine training settings plus one readout. Direct preparation uses a single readout. This figure compares equal readout sizes, with different total costs.

# %%
# Separate energy accuracy, numbers of objective evaluations and readout precision.
fig = plt.figure(figsize=(11, 8), layout="constrained")
gs = fig.add_gridspec(2, 2, height_ratios=(1.35, 1))
ax = fig.add_subplot(gs[0, :])
# Match by optimizer name because the ordering changes under shot noise.
names = [r["name"] for r in opt["sampled"]][::-1]
for j, (mode, color, shape) in enumerate([("ideal", blue, "D"), ("sampled", teal, "o")]):
    medians = [next(r["gap"] for r in opt[mode] if r["name"] == name) for name in names]
    ax.scatter(
        medians,
        np.arange(6) + 0.14 * (j - 0.5),
        s=58,
        color=color,
        marker=shape,
        label=label("Exact training", "İdeal eğitim")
        if not j
        else label("1,024 shots per call", "Çağrı başına 1.024 ölçüm"),
    )
ax.axvline(0.01 * E0, ls="--", color=warm, label=label("1% limit", "%1 sınırı"))
ax.set(
    xscale="log",
    yticks=range(6),
    yticklabels=names,
    xlabel=label("Median energy gap · model units", "Ortanca enerji hatası · model birimi"),
    ylim=(-0.55, 6.15),
)
ax.legend(ncol=3, loc="upper left", frameon=False, fontsize=9)
ax.grid(axis="x", alpha=0.2)
ax.set_title(
    label(
        "01    Poster · 4 qubits · lower is better",
        "01    Poster · 4 kübit · düşük değer daha iyi",
    ),
    loc="left",
    fontweight="bold",
)
ax = fig.add_subplot(gs[1, 0])
# Count each noise-free shell fit once, even though its readout was repeated.
methods = ["cobyla", "slsqp", "roto"]
calls = [data["calls"][k][1] for k in methods]
ax.bar_label(
    ax.barh(
        ["COBYLA", "Shift-SLSQP", "Rotosolve"],
        calls,
        color=["#567081", blue, teal],
        height=0.62,
    ),
    padding=5,
)
ax.set(xlim=(0, 110), xlabel=label("Median energy calls", "Ortanca enerji hesabı sayısı"))
ax.set_title(
    label("02    Shell · 3–8 qubits · 4 modes", "02    Kabuk · 3–8 kübit · 4 mod"),
    loc="left",
    fontweight="bold",
)
ax = fig.add_subplot(gs[1, 1])
# Equal shots per setting correspond to different total budgets in this panel.
peak = data["peak"]
for k, color, name, mark in [
    ("vqe", blue, label("Parallel Rotosolve", "Paralel Rotosolve"), "o"),
    ("direct", teal, label("Direct", "Doğrudan"), "s"),
]:
    ax.semilogy(
        [str(z["S"]) for z in peak],
        [z[k]["rmse"] for z in peak],
        "-" + mark,
        lw=2,
        color=color,
        label=name,
    )
ax.set(
    xlabel=label(
        "Shots S per setting · total 10S vs S", "Ayar başına S ölçüm · toplam 10S ve S"
    ),
    ylabel=label("Occupation RMSE", "Doluluk RMSE"),
)
ax.legend(frameon=False, fontsize=8)
ax.grid(alpha=0.22)
ax.set_title(
    label("03    Photon peak · 6 qubits · Aer", "03    Foton tepesi · 6 kübit · Aer"),
    loc="left",
    fontweight="bold",
)
fig.suptitle(
    label("Optimizer choice and measurement cost", "Optimizasyon ve ölçüm maliyeti"),
    fontsize=17,
    fontweight="bold",
)
if save_files:
    fig.savefig(label("comparison.png", "comparison.tr.png"), dpi=160, bbox_inches="tight")
plt.show()

# %% [markdown]
# ## 4 · Does adding qubits fix the shell?
#
# At constant proper width $L=20$ and $M=5$ I change the inner radius $x=R_{\rm in}/M$. For $2^q$ sites I compare the exact minimum to a fine 2,048-site reference. For each trial state I use the **same grid** as its reference.
#
# $$d_{\rm grid}=|E_q-E_{2048}|,\quad d_k=|E^{(k)}_{\rm trial}-E_q|.$$
#
# The eight Aer estimates combine an analytic kinetic term and a 1,024-shot position measurement. Their RMSE includes sampling. These quantities have different references and are not additive. [Shell records](https://github.com/Tihulu/400-Project-METU/tree/main/lab/data) · [Implementation](https://github.com/Tihulu/400-Project-METU/blob/main/lab/shell_study.py)

# %%
# Select a shell location represented at all six qubit counts.
x = 2.2  # 2.2, 2.4, ..., 10.0
assert math.isclose(x * 5, round(x * 5)) and 2.2 <= x <= 10.0
shell = data["shell"][f"{x:.1f}"]
fig, ax = plt.subplots(figsize=(9, 4.2), layout="constrained")
# The mesh error uses 2048 nodes as reference. Basis and sampling errors use the local mesh.
for k, c, caption in [
    ("grid", blue, label("Grid difference", "Izgara farkı")),
    ("two", warm, label("2 modes", "2 mod")),
    ("four", teal, label("4 modes", "4 mod")),
    ("aer", violet, "Aer RMSE"),
]:
    ax.semilogy([d["q"] for d in shell], [d[k] for d in shell], "-o", color=c, label=caption)
ax.set(
    xlabel=label("Qubits", "Kübit"),
    ylabel=label("Energy error", "Enerji hatası"),
    title=f"Rᵢₙ/M = {x} · L = 20",
)
ax.legend(frameon=False, ncol=2)
ax.grid(alpha=0.2)
plt.show()
# The two-mode to four-mode ratio isolates the gain from enlarging the trial space.
for d in shell:
    print(
        d["q"],
        f"  grid = {d['grid']:.4g}   ΔE₂ / ΔE₄ = {d['two'] / d['four']:.3g}   Aer RMSE = {d['aer']:.5g}",
    )

# %% [markdown]
# ## 5 · Why does parallel Rotosolve help the thermal circuit?
#
# Three disjoint pairs encode $n=0,\ldots,7$. At $w=2\pi GM\nu/c^3$, set $q=e^{-8\pi w}$ and $p_n=(1-q)q^n/(1-q^8)$. The objective is an auxiliary projector sum. The target distribution is an input. Each term depends on one angle. The same three shifts and three measurement bases yield all local costs in nine settings. Sequential updates use 27.
#
# I compare the median absolute error over 64 starts at **equal total training shots**, both before and after the independent 8,192-shot readout. The simulator samples grouped Pauli outcomes from ideal probabilities. [Training](https://github.com/Tihulu/400-Project-METU/blob/main/further/thermal_optimizers.py) · [Summary](https://github.com/Tihulu/400-Project-METU/blob/main/further/thermal_optimizers.csv)

# %%
# Use equal total training budgets for the four thermal optimizers.
shots = 27648  # 3456 or 27648
thermal = data["thermal"]
choices = ["parallel", "rotosolve", "spsa", "shift_gd"]
captions = [
    label("Parallel Rotosolve", "Paralel Rotosolve"),
    label("Sequential Rotosolve", "Sıralı Rotosolve"),
    "SPSA",
    label("Shift gradient", "Kaydırmalı gradyan"),
]
fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained", sharey=True)
# Plot the fitted-state error separately from the independent final readout error.
for ax, key, title in zip(
    axes,
    ["fit_median", "readout_median"],
    [label("Exact final state", "İdeal son durum"), label("After readout", "Okuma sonrası")],
):
    for c, m, name in zip([teal, blue, warm, violet], choices, captions):
        # Filter the archived table first. Sort each method by dimensionless frequency.
        rs = sorted(
            (r for r in thermal if r["method"] == m and r["budget"] == shots),
            key=lambda r: r["w"],
        )
        assert len(rs) == 5
        ax.semilogy([str(r["w"]) for r in rs], [r[key] for r in rs], "-o", color=c, label=name)
    ax.set(title=title, xlabel="w")
    ax.grid(alpha=0.22)
axes[0].set_ylabel(label("Median absolute error", "Ortanca mutlak hata"))
axes[1].legend(fontsize=8, frameon=False)
plt.show()
for k in ("fit_median", "readout_median"):
    # Count wins over both nonzero budgets and five frequencies without treating them as extra seeds.
    cells = {(r["w"], r["budget"]) for r in thermal if r["budget"]}
    winners = [
        min((r for r in thermal if (r["w"], r["budget"]) == cell), key=lambda r: r[k])["method"]
        for cell in cells
    ]
    print(k, "· parallel", winners.count("parallel"), "/", len(cells))

# %% [markdown]
# ## 6 · Is training worth its cost at the photon peak?
#
# The spin-one number spectrum peaks on my grid at $w=0.228$. I supply the exact Hawking ratio to the cost. The control prepares the known angles directly, $\theta_j=2\arctan(q^{2^j/2})$. I decode each histogram by $\hat n=\sum_{i=0}^7 iC_i/S$. The [Aer file](https://github.com/Tihulu/400-Project-METU/blob/main/further/peak_vqe.csv) includes both readings and the fitted angles. [Code](https://github.com/Tihulu/400-Project-METU/blob/main/further/peak_vqe.py)

# %%
# Fix shots per setting and retain all 24 trials in each arm.
S = 4096
case = next(r for r in peak if r["S"] == S)
# The c and d histograms describe fitted and direct state preparation.
with (root / "further/peak_vqe.csv").open() as source:
    raw_peak = [r for r in csv.DictReader(source) if int(r["shots"]) == S]
for arm, prefix in [("vqe", "c"), ("direct", "d")]:
    counts = np.array([[int(r[f"{prefix}{j}"]) for j in range(8)] for r in raw_peak])
    assert counts.shape == (24, 8) and (counts.sum(axis=1) == S).all()
    np.testing.assert_array_equal(counts @ np.arange(8) / S, case[arm]["all"])
fig, ax = plt.subplots(figsize=(9, 3.8), layout="constrained")
# Training costs nine settings, followed by one readout. Direct preparation needs only one setting.
for k, scale, c, kind in [
    ("vqe", 10, blue, "VQE"),
    ("direct", 1, teal, label("Direct", "Doğrudan")),
]:
    estimates = np.array(case[k]["all"])
    print(
        kind, "· shots", scale * S, "· RMSE", np.sqrt(np.mean((estimates - case["bose"]) ** 2))
    )
    ax.scatter(np.arange(1, 25) + (0.1 if scale == 1 else -0.1), estimates, color=c, label=kind)
# Show the infinite-support Bose mean as a reference common to both arms.
ax.axhline(case["bose"], color=warm, ls="--", label="Bose")
ax.set(xlabel=label("Trial", "Deneme"), ylabel="⟨n⟩", title=f"w = 0.228 · S = {S}")
ax.legend(frameon=False, ncol=3)
plt.show()

# %% [markdown]
# ## 7 · Plan the next measurement
#
# This separate [six-qubit study](modes.ipynb) holds the three states fixed after ideal training. At each w and S there are 32 independent Aer readouts. I ask two different questions. How often do I see at least one excitation? How precisely can I estimate the mean occupation?
#
# $$P(\text{at least one})=1-p_0^S,\qquad S_P=\left\lceil\frac{\ln(1-P)}{\ln p_0}\right\rceil.$$
#
# $$\frac{\mathrm{RMSE}(\bar n)}{\langle n\rangle}=\frac{\sqrt{\mathrm{Var}(n)/S}}{\langle n\rangle},\qquad S_\epsilon=\left\lceil\frac{\mathrm{Var}(n)}{\epsilon^2\langle n\rangle^2}\right\rceil.$$
#
# These are predictions for independent ideal shots from the specified state. The second target controls relative RMSE. It gives no confidence interval. [Interactive calculator and CSV export](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan)

# %%
# Set separate targets for seeing an excitation and resolving its mean occupation.
w, mass, probability, epsilon, S = 0.228, 10.0, 0.95, 0.10, 1024
assert w in (0.12, 0.228, 0.60)
result = budget.plan(w, probability, S, mass, epsilon)
# A register with three exterior bits supports occupation numbers zero through seven.
levels = np.arange(8)
q = np.exp(-8 * np.pi * w)
prob = q**levels
prob /= prob.sum()
mean = prob @ levels
variance = prob @ (levels - mean) ** 2
# Use log1p to keep precision when q is tiny. Round up to whole shots.
log_p0 = np.log1p(-q) - np.log1p(-(q**8))
minimum = math.ceil(np.log1p(-probability) / log_p0)
precision = math.ceil(variance / (epsilon * mean) ** 2)
assert (minimum, precision) == (result["minimum"], result["precision"])
np.testing.assert_allclose(-np.expm1(S * log_p0), result["chance"])
print(result)
# Compare the theoretical number of empty batches with the 32 recorded batches per budget.
records = [r for r in data["fixed"] if r["w"] == w]
xx = [str(r["S"]) for r in records]
empty = [32 * budget.plan(w, shots=r["S"])["empty"] for r in records]
fig, ax = plt.subplots(figsize=(8, 3.6), layout="constrained")
ax.plot(xx, empty, "o--", color=blue, label=label("Expected", "Beklenen"))
ax.plot(xx, [r["zero"] for r in records], "s-", color=teal, label="Aer")
ax.set(
    xlabel=label("Shots per batch", "Okuma başına ölçüm"),
    ylabel=label("Vacuum only / 32", "Yalnız vakum / 32"),
    ylim=(-1, 33),
)
ax.legend(frameon=False)
plt.show()
# Build the export in memory. Writing a file is opt-in.
csv_plan = io.StringIO()
writer = csv.DictWriter(
    csv_plan, fieldnames=["w", "mass_solar", "probability", "relative_rmse", "shots", *result]
)
writer.writeheader()
writer.writerow(
    dict(
        w=w, mass_solar=mass, probability=probability, relative_rmse=epsilon, shots=S, **result
    )
)
if save_files:
    Path("PHYS400-shot-plan.csv").write_text(csv_plan.getvalue(), encoding="utf-8")
print(csv_plan.getvalue())

# %% [markdown]
# ## Discussion and conclusion
#
# For the poster operator SLSQP gives the lowest median gap with exact expectations. With 1,024 draws per call Rotosolve reached the 1% tolerance in all ten starts. At the shell’s inner wall $R_{\rm in}=2.2M$ and eight qubits, moving from two to four modes cut the ideal error by a factor of about 84. The measured RMSE still dominates the mode error there.
#
# The parallel fit won all ten equal-budget thermal comparisons. It benefits from disjoint pairs. For a known state, direct preparation remains a strong control. Next I would compare **40,960 shots on both sides**, including training, and record compiled two-qubit gates and execution time against a classical solution. This is a proposed test.
#
# At the default peak the two planning targets give **922 and 30,806 shots**. The first is a 95% chance of at least one excitation. The second is 10% relative RMSE. Changing mass at fixed w shifts the physical frequency as $1/M$ but leaves the circuit occupation unchanged. These are circuit outcomes. A telescope prediction would also require distance, propagation, background and instrument response.
#
# [Data](https://github.com/Tihulu/400-Project-METU/tree/main/lab/data) · [Sky comparison](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/stellar.ipynb) · [Back to the lab](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab)

