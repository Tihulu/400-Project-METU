# %% [markdown]
# # Measuring a thermal mode at the photon number peak
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](peak_vqe.ipynb) · [Python source](peak_vqe.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · Department of Physics, University of Cologne, Germany
#
# How much does training a circuit cost when the desired state is already known?
# Reproduce the six-qubit experiment in **further/peak_vqe.py**. First locate the
# maximum of the primary Schwarzschild photon number spectrum. Then prepare one
# thermal mode in two ways and measure its occupation with fresh Qiskit Aer shots.
# Only the final audit reads **peak_vqe.csv**. Running this notebook leaves the
# archived data unchanged.
#
# ## 1 · Locate the peak using the saved spin-one transmission table
#
# In units $G=c=\hbar=k_B=1$, let $w=M\omega$. For the two photon polarizations,
#
# $$W(w)=\sum_{\ell=1}^{15}(2\ell+1)T_\ell(w),\qquad
# \frac{d^2 N}{dt\,d\omega}=\frac{2W(w)}{2\pi[\exp(8\pi w)-1]}.$$
#
# The barrier calculation supplies the transmission probabilities $T_\ell$.
# Multiplying this spectrum by $\omega$ would change the quantity being maximized.
# The maximum here is restricted to the saved grid. The ordinary frequency at
# that grid point scales with mass as $f_\star=c^3 w_\star/(2\pi GM)$.
# %%
# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "further").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "further"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

# SPDX-License-Identifier: AGPL-3.0-only
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
import matplotlib.pyplot as plt
from IPython import get_ipython
import qiskit
import qiskit_aer
from qiskit import QuantumCircuit
from qiskit.circuit import ParameterVector
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
import photon_barrier as barrier

# Import only the electromagnetic table helper. This lesson and the original
# script share a file name, so importing peak_vqe could load the wrong one.
assert Path(barrier.__file__).resolve().parent == Path.cwd()
grid = barrier.grid()
table = np.genfromtxt(barrier.TABLE, names=True, delimiter=",")
# The CSV stores the grid to 13 significant figures.
assert_allclose(grid, table["w"], rtol=5e-13)
# Reconstruct the angular sum before using the tabulated weight.
weight = sum((2*l + 1) * table[f"T{l}"] for l in range(1, 16))
assert_allclose(weight, barrier.weight(table["w"]), rtol=1e-12)
number_rate = weight / (np.pi * np.expm1(8 * np.pi * grid))
peak_index = int(np.argmax(number_rate))
w = float(grid[peak_index])
print(f"Qiskit {qiskit.__version__}, Aer {qiskit_aer.__version__}")
print(f"Grid maximum Mω = {w:.6f} among {len(grid)} tabulated frequencies")
for i in range(peak_index - 1, peak_index + 2):
    print(f"  Mω = {grid[i]:.3f}   d²N/(dt dω) = {number_rate[i]:.9e}")

# %% [markdown]
# ## 2 · Set the occupation target before taking any measurements
#
# At the selected frequency, supply the analytic Hawking ratio $q=e^{-8\pi w_\star}$.
# The full Bose mean is $\bar n_\infty=q/(1-q)$. Three number bits keep levels
# $n=0,\ldots,7$. Normalizing the retained probability gives
#
# $$p_n=\frac{(1-q)q^n}{1-q^8},\qquad
# \bar n_8=\sum_{n=0}^7 n p_n=\bar n_\infty-\frac{8q^8}{1-q^8}.$$
#
# The greybody factor selected the frequency. The circuit prepares a thermal
# occupation at that frequency, before transmission. It does not measure the
# spectrum itself. Compute the truncation correction directly to avoid subtracting
# two nearly equal floating-point numbers.
# %%
# Label the low register by n = b0 + 2 b1 + 4 b2.
levels = np.arange(8)
weights = np.array([1., 2., 4.])
q = np.exp(-8 * np.pi * w)
bose = 1 / np.expm1(8 * np.pi * w)
target = q**levels / np.sum(q**levels)
ideal = target @ levels
tail_correction = 8 * q**8 / (1 - q**8)
assert_allclose(ideal, bose - tail_correction, rtol=1e-14)
print(f"q = {q:.12f}, infinite mean = {bose:.12g}, truncated mean = {ideal:.12g}")
print(f"Truncation correction = {tail_correction:.3e} quanta")

# %% [markdown]
# ## 3 · Purify each number bit with one partner
#
# For bit $j$ and its partner $j+3$, apply $R_y(\theta_j)$ followed by a CNOT.
# Their joint state is
#
# $$|\psi_j\rangle=\cos(\theta_j/2)|00\rangle+\sin(\theta_j/2)|11\rangle.$$
#
# The measurement rotates the same six qubits into a common Pauli basis.
# For $Y$, apply $S^\dagger$ followed by $H$. For $X$, apply $H$ alone.
# The diagram shows the $Z$ readout, for which the rotation is the identity.
# %%
angles = ParameterVector("theta", 3)

def measurement(basis):
    """Prepare disjoint pairs, then measure all six bits in one basis."""
    if basis not in ("X", "Y", "Z"):
        raise ValueError("Choose X, Y or Z")
    circuit = QuantumCircuit(6)
    for j in range(3):
        circuit.ry(angles[j], j)
        circuit.cx(j, j + 3)
    # Rotate before the computational-basis measurement.
    if basis == "Y":
        circuit.sdg(range(6))
    if basis != "Z":
        circuit.h(range(6))
    circuit.measure_all()
    return circuit

readout_circuit = measurement("Z")
print("Readout circuit operations", dict(readout_circuit.count_ops()))
if get_ipython() is not None:
    from IPython.display import display
    diagram = readout_circuit.draw(output="mpl", fold=-1, scale=0.85)
    display(diagram)
    plt.close(diagram)

# %% [markdown]
# ## 4 · Turn finite samples into a projector cost
#
# Write $t_j=q^{2^j/2}$ and $|u_j\rangle=(|00\rangle+t_j|11\rangle)/\sqrt{1+t_j^2}$.
# Each pair Hamiltonian $I-|u_j\rangle\langle u_j|$ penalizes departure from that
# target. With $x_j=2t_j/(1+t_j^2)$ and $z_j=(1-t_j^2)/(1+t_j^2)$ its energy is
#
# $$E_j=\frac34-\frac14\left[\langle ZZ\rangle_j
# +z_j(\langle ZI\rangle_j+\langle IZ\rangle_j)
# +x_j(\langle XX\rangle_j-\langle YY\rangle_j)\right].$$
#
# Each six-bit outcome yields three pair products simultaneously. No assumption
# about perfect agreement between the two registers enters the estimator.
# %%
# Convert each bit of integer outcome i to a Pauli eigenvalue +1 or -1.
signs = 1 - 2 * ((np.arange(64)[:, None] >> np.arange(6)) & 1)
products = signs[:, :3] * signs[:, 3:]
t = q**(weights / 2)
x, z = 2 * t / (1 + t*t), (1 - t*t) / (1 + t*t)

def pair_costs(frequencies):
    """Estimate three costs per probe from the X, Y and Z joint histograms."""
    fx, fy, fz = frequencies
    zz = fz @ products
    z_sum = fz @ (signs[:, :3] + signs[:, 3:])
    xx_minus_yy = (fx - fy) @ products
    return .75 - (zz + z * z_sum + x * xx_minus_yy) / 4

# The projector coefficients define unit vectors, including for the high bit.
assert_allclose(x*x + z*z, np.ones(3), rtol=1e-14)
print("Pair coefficients [x, z]\n", np.column_stack((x, z)))

# %% [markdown]
# ## 5 · Sample the training circuits
#
# For every basis $B$, angle row $i$ and outcome $m$, estimate the joint
# probability as $\widehat p_{B,i}(m)=k_{B,i,m}/S$. Here $S$ denotes shots per
# circuit. Aer simulates ideal gates and samples finite counts. Use the same
# 24 initial angle triples across all four budgets. Give training, held-out
# readout and direct preparation distinct simulator seeds at each budget.
# %%
backend = AerSimulator(method="statevector", max_parallel_threads=1)
budgets = (256, 1024, 4096, 16384)
repeats, seed = 24, 400
key = [seed, round(1000 * w)]
start = np.random.default_rng(key).uniform(-np.pi/2, np.pi/2, (repeats, 3))
streams = {s: np.random.SeedSequence(key + [s]).generate_state(3) for s in budgets}

def sample(theta, bases, shots, stream):
    """Batch angle bindings, preserving basis-major, angle-minor ordering."""
    binding = {p: theta[:, j].tolist() for j, p in enumerate(angles)}
    result = backend.run(
        [measurement(b) for b in bases], shots=shots,
        parameter_binds=[binding for _ in bases], seed_simulator=int(stream)
    ).result()
    if not result.success:
        raise RuntimeError(result.status)
    # Expand sparse counts to include all unobserved outcomes with count zero.
    counts = np.zeros((len(bases) * len(theta), 64), dtype=np.int64)
    for i, row in enumerate(counts):
        for bits, count in result.get_counts(i).items():
            row[int(bits, 2)] = count
    assert np.all(counts.sum(axis=-1) == shots)
    return counts.reshape(len(bases), len(theta), 64)

# Order probes by shift, then by trial, so the three blocks line up.
probes = np.concatenate((start, start + np.pi/2, start - np.pi/2))
training = {}
for shots in budgets:
    training[shots] = sample(probes, "XYZ", shots, streams[shots][0])
    print(f"S = {shots:5d}   seeds {streams[shots]}   training shots {training[shots].sum():,}")

# %% [markdown]
# ## 6 · Fit three angles from the sampled energies
#
# Within this separable ansatz each pair energy has one harmonic,
# $E_j(\theta_j+\delta)=c_j+a_j\cos\delta+b_j\sin\delta$. Denote the sampled values
# at shifts $0,+\pi/2,-\pi/2$ by $E_0,E_+,E_-$. Then
#
# $$a=E_0-\tfrac12(E_++E_-),\quad b=\tfrac12(E_+-E_-),\quad
# \delta_\star=\operatorname{atan2}(-b,-a).$$
#
# One simultaneous update is possible because each pair acts on disjoint
# qubits and its cost depends on only one angle. The optimizer knows $q$ through
# the Hamiltonian. It does not receive exact energies or the direct angles.
# %%
fits = {}
for shots, counts in training.items():
    # Recover the constant-subtracted cosine and sine coefficients.
    zero, plus, minus = np.split(pair_costs(counts / shots), 3)
    a = zero - (plus + minus) / 2
    b = (plus - minus) / 2
    # Retain the previous angle if the measured harmonic is flat.
    delta = np.where((a == 0) & (b == 0), 0., np.arctan2(-b, -a))
    fits[shots] = start + delta
    print(f"S = {shots:5d}   fitted angles, trial 0 = {fits[shots][0]}")

# %% [markdown]
# ## 7 · Prepare an independent direct control
#
# A low bit in state $1$ contributes $2^j$ quanta, so the target odds are
# $\tan^2(\theta_j^\star/2)=q^{2^j}$. With
# $\theta_j^\star=2\arctan t_j$, the three independent odds multiply to $q^n$.
# Check the full eight-level distribution by tracing out the partner register.
# This exact statevector calculation tests the model after training.
# %%
fixed = 2 * np.arctan(t)

def register_probabilities(theta):
    # Keep the unitary circuit only and request the low-register marginal.
    prep = measurement("Z").remove_final_measurements(inplace=False)
    prep.assign_parameters(dict(zip(angles, theta)), inplace=True)
    return Statevector.from_instruction(prep).probabilities([0, 1, 2])

exact_direct = register_probabilities(fixed)
assert_allclose(exact_direct, target, rtol=1e-13, atol=0)
print("Direct angles =", fixed)
print(" n      analytic         statevector")
for n in levels:
    print(f"{n:2d}   {target[n]:.8e}   {exact_direct[n]:.8e}")

# %% [markdown]
# ## 8 · Measure both preparations on fresh shots
#
# Qiskit orders the six classical bits as $b_5\cdots b_0$. An outcome integer is
# $8h+n$ where $h$ labels the partner register. For each trial, calculate
#
# $$k_n=\sum_{h=0}^7 k_{8h+n},\qquad \widehat n=\frac1S\sum_{n=0}^7 n k_n.$$
#
# The trained and direct circuits each spend $S$ shots on held-out readout.
# The variational route also spends $3\times3\times S=9S$ on training.
# Counting both routes together gives $11S$ shots per trial.
# %%
def readout(theta, shots, stream):
    # Reshape as (trial, high register, low register) and marginalize the high bits.
    counts = sample(theta, "Z", shots, stream)[0]
    return counts.reshape(len(theta), 8, 8).sum(axis=1)

control = np.tile(fixed, (repeats, 1))
held_out = {}
for shots, theta in fits.items():
    _, read_seed, control_seed = streams[shots]
    c = readout(theta, shots, read_seed)
    d = readout(control, shots, control_seed)
    assert np.all(c.sum(axis=1) == shots) and np.all(d.sum(axis=1) == shots)
    held_out[shots] = c, d
    print(f"S = {shots:5d}   trial 0 trained {c[0]}   direct {d[0]}")
total = sum(training[s].sum() + sum(h.sum() for h in held_out[s]) for s in budgets)
assert total == 11 * repeats * sum(budgets)
print(f"Training and both readouts used {total:,} simulated shots.")

# %% [markdown]
# ## 9 · Separate training error from readout error
#
# For a fitted state, $\bar n_\theta=\sum_j 2^j\sin^2(\theta_j/2)$ and the exact
# total projector cost is $\sum_j\sin^2[(\theta_j-\theta_j^\star)/2]$.
# Use these diagnostics to decompose the signed error,
#
# $$\widehat n_{\rm VQE}-\bar n_8 =
# (\bar n_\theta-\bar n_8)+(\widehat n_{\rm VQE}-\bar n_\theta).$$
#
# The first term describes preparation and the second describes sampling.
# Absolute errors do not in general add. Even an exact preparation yields a vacuum-only
# histogram with probability $p_0^S$, which matters when $S\bar n_8$ is small.
# %%
def exact_cost(theta):
    return np.sin((theta - fixed) / 2)**2 @ np.ones(3)

results = {}
print("    S    initial cost   final cost    fitted      VQE      direct   P(all zero | direct)")
for shots, theta in fits.items():
    c, d = held_out[shots]
    fitted = np.sin(theta / 2)**2 @ weights
    # Validate the analytic mean against the six-qubit circuit in every trial.
    assert_allclose(fitted, [register_probabilities(row) @ levels for row in theta],
                    rtol=1e-13, atol=1e-16)
    results[shots] = dict(
        vqe=c @ levels / shots, direct=d @ levels / shots, fitted=fitted,
        initial_cost=exact_cost(start), final_cost=exact_cost(theta)
    )
    keys = ("initial_cost", "final_cost", "fitted", "vqe", "direct")
    print(f"{shots:5d}", *(f"{results[shots][k].mean():11.7f}" for k in keys),
          f"   {target[0]**shots:.3g}")

# %% [markdown]
# ## 10 · Audit all archived trials and integer counts
#
# Compare the fresh simulation with the archived experiment using the key
# $(S,i)$ for budget $S$ and trial $i$. Require every count to match exactly.
# Floating-point comparisons use a small absolute tolerance. The simulator
# version and the ordering of circuit batches matter for reproducing individual
# pseudorandom draws.
# %%
archive = np.genfromtxt("peak_vqe.csv", names=True, delimiter=",")
assert len(archive) == len(budgets) * repeats
for shots, values in results.items():
    saved = archive[archive["shots"] == shots]
    assert_array_equal(saved["trial"], np.arange(repeats))
    assert np.all(saved["seed"] == seed)
    # Verify constants, independent diagnostic values and every trained angle.
    for name, value in dict(w=w, q=q, bose=bose, ideal=ideal, **values).items():
        assert_allclose(saved[name], value, atol=1e-13, rtol=0, err_msg=name)
    for j in range(3):
        assert_allclose(saved[f"theta{j}"], fits[shots][:, j], atol=1e-13, rtol=0)
    # Check every bin, including rare outcomes that have zero counts.
    for prefix, hist in zip(("c", "d"), held_out[shots]):
        saved_hist = np.column_stack([saved[f"{prefix}{n}"] for n in levels])
        assert_array_equal(hist, saved_hist)
print(f"Matched {len(archive)} fits, {2*len(archive)} histograms and {16*len(archive):,} bins.")

# %% [markdown]
# ## 11 · Compare finite-shot performance
#
# For each budget, summarize the $R=24$ absolute deviations $e_i$ from $\bar n_8$
# by their mean $\overline e$ and one estimated standard error
# $\sqrt{\sum_i(e_i-\overline e)^2/[R(R-1)]}$. These error bars describe the
# sample mean at a given budget. Starts are shared across budgets. The dashed
# series uses the exact mean of the fitted state to isolate training error.
# %%
# Plot each budget separately so the tenfold difference in circuit shots stays visible.
fig, ax = plt.subplots(figsize=(8.1, 4.6), layout="constrained")
print("Mean absolute error in occupation, from low to high S")
for name, label, color, marker, style in (
    ("vqe", "Trained + readout (10S)", "#9a421b", "o", "-"),
    ("direct", "Direct + readout (S)", "#22648f", "s", "-"),
    ("fitted", "Training only (9S, exact diagnostic)", "#16755f", "^", "--"),
):
    errors = np.array([np.abs(results[s][name] - ideal) for s in budgets])
    avg = errors.mean(axis=1)
    # Divide by sqrt(trials) to show uncertainty in the mean across independent fits.
    sem = errors.std(axis=1, ddof=1) / np.sqrt(repeats)
    print(f"{name:7s}", " ".join(f"{e:.3e}" for e in avg))
    ax.errorbar(budgets, avg, yerr=sem, color=color, marker=marker,
                linestyle=style, label=label, capsize=4, linewidth=1.6)
ax.set(xscale="log", yscale="log", xlabel="Shots per circuit, S",
       ylabel="Mean absolute error in occupation")
ax.set_xticks(budgets, [f"{s:,}" for s in budgets])
ax.minorticks_off()
ax.grid(alpha=.22)
ax.legend(frameon=False, loc="lower left", fontsize=9)
ax.set_title("Photon number peak  ·  Mω = %.3f  ·  6 qubits\n"
             "Ideal Qiskit Aer  ·  one harmonic update  ·  24 trials ± 1 SE" % w)
if get_ipython() is not None:
    plt.show()
else:
    plt.close(fig)

# %% [markdown]
# ## Interpretation
#
# In these 24 trials per budget, the direct control had lower mean absolute
# error at each budget. At $S=256$ the direct preparation has a 43.5% chance
# of producing only zeros. At $S=16384$, its measured mean absolute error was
# $2.37\times10^{-4}$ quanta, compared with $4.62\times10^{-4}$ for the trained
# readout. Equal readout budgets leave the trained route with ten times the
# total shot count of the direct control. Because $q$ is supplied, the direct
# angles are available analytically. This benchmark tests state preparation
# and sampling on ideal circuits. It supplies no evidence of a quantum speedup,
# a hardware measurement or a detection of Hawking radiation.
#
# The electromagnetic scattering model and its references are documented in
# **further/photon_barrier.py**. The batch implementations are in
# **further/field_shots.py** and **further/peak_vqe.py**. For the physical
# frequency comparison at different masses, see **notebooks/stellar.ipynb**.
