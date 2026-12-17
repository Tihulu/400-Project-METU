# %% [markdown]
# # Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](quantum-bridge.ipynb) · [Python source](quantum-bridge.py) · [Environment](../requirements.txt)
#
#
# ## Which part would I send to a quantum computer?
#
# **Çağıl Benibol** · MSc student in Physics, University of Cologne  
# This study builds on my 2022 graduation project.
#
# I can use the same bit string in two very different experiments. In my electron calculation I read a momentum. In the radiation calculation I read the occupation of a field mode. I want to see every step from that string to a point on a plot.
#
# 1. Choose a particle and radius in the [particle lab](https://tihulu.github.io/400-Project-METU/#particle-lab), or a mode in the [sky lab](https://tihulu.github.io/400-Project-METU/#sky-lab). Select **Download experiment.json** in the [wave packet](https://tihulu.github.io/400-Project-METU/#packet-lab) or [Hawking mode](https://tihulu.github.io/400-Project-METU/#qsky-panel) panel. Keep this browser tab open with its settings unchanged.
# 2. Run this notebook in a full checkout with [the local packages](../requirements.txt). For your own experiment, put the JSON in `notebooks/` and set `EXPERIMENT` below to its filename. I keep the other example as a reference.
# 3. To take the local counts back to the site, set `SAVE_COUNTS = True` and run all cells. Select **Import counts.json** on the same panel and choose the new file from `notebooks/`. The site checks that the settings match. For an optional IBM job, follow the last section.
#
# Both saved runs use Qiskit’s local sampler. The [Python script](../../further/quantum_bridge.py) builds the same circuits outside Jupyter.

# %% [markdown]
# ### 1 · What goes into the file?
#
# I choose a Schwarzschild mass $M$ in kg. For the particle I use the areal radius $R$ and the clock rate $\alpha$ of a static laboratory. For the field I use the dimensionless frequency $w$ of one mode. I select this dimensionless number directly on the site.
#
# $$R_s=2GM/c^2,\qquad x=R/R_s>1,\qquad\alpha=\sqrt{1-1/x},\qquad w=GM\omega/c^3.$$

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

# Step 01. Build two local experiment descriptions. Keep loading and exporting files optional so
# the examples run without a browser.
from IPython.display import display
from pathlib import Path
import json, sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import h, c, elementary_charge
from qiskit import QuantumCircuit
from qiskit.circuit import Gate
from qiskit.quantum_info import Statevector

ROOT = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p/"further/quantum_bridge.py").is_file())
sys.path.insert(0, str(ROOT))
from further import particle as bh, quantum_bridge as qb

SAVE_COUNTS = False
EXPERIMENT = None  # Example: "experiment.json"
settings = {
    "packet": dict(kind="packet", mass_kg=10*bh.SOLAR_KG, x=2., rest_eV=bh.MASSES["electron"],
                   pr=0., pt=0., box_pm=50., k0=-2, shots=8192, seed=400),
    "hawking": dict(kind="hawking", w=.12, shots=8192, seed=400),
}
if EXPERIMENT:
    data = json.loads((ROOT/"notebooks"/EXPERIMENT).read_text(encoding="utf-8"))
    settings[data["kind"]] = data
packet, mode = settings["packet"], settings["hawking"]
for task in (packet, mode):
    print(json.dumps(task))

# %% [markdown]
# ### 2 · Four qubits for a wave packet
#
# I freeze the geometry over a short radial interval of proper length $B$ with periodic boundaries. The [particle notebook](particle.ipynb) explains the approximation. I load a Gaussian on 16 positions. Its phase shifts the centre to $k_0$. An inverse quantum Fourier transform puts the momentum probabilities on the wires.
#
# $$\psi_j\propto e^{-(j-7.5)^2/16}\,e^{2\pi i k_0 j/16},\qquad
# P_k=\left|\frac{1}{4}\sum_{j=0}^{15}\psi_j e^{-2\pi i jk/16}\right|^2.$$
#
# $$k=0,\ldots,7,-8,\ldots,-1,\qquad
# E_k=\alpha\sqrt{(mc^2)^2+(cp_{\hat r}+hc\,k/B)^2+(cp_{\hat\phi})^2}.$$
#
# Here `pr` and `pt` are local radial and transverse momenta in eV/$c$. I use `pr` as a momentum offset. Changing $k_0$ also changes the central momentum. With $k_0$ fixed, moving the laboratory changes the energy assigned to a bit string while its ideal probability stays fixed. The classical computer assigns $E_k$ in eV to each readout. For example, `1110` gives index 14, hence $k=-2$. In the drawing I collapse the amplitude loader into a single box.

# %%
# Step 02. Use the inverse Fourier transform to read momentum. Wrap indices above the Nyquist
# boundary into negative momenta.
packet_qc = qb.circuit(packet)
j = np.arange(16)
k = np.where(j < 8, j, j-16)
psi = np.exp(-(j-7.5)**2/16 + 2j*np.pi*packet["k0"]*j/16)
P = abs(np.fft.fft(psi/np.linalg.norm(psi), norm="ortho"))**2
B = packet["box_pm"]*1e-12
step = h*c/(elementary_charge*B)
alpha = np.sqrt((packet["x"]-1)/packet["x"])
energy = alpha*np.hypot(packet["rest_eV"],np.hypot(packet["pr"]+step*k,packet["pt"]))

# Only the drawing uses this short label.
diagram = packet_qc.copy_empty_like()
for op in packet_qc.data:
    if op.operation.name == "state_preparation":
        diagram.append(Gate("Packet", 4, []), range(4))
    elif op.operation.name == "qft_dg":
        diagram.append(Gate("IQFT", 4, []), range(4))
    else:
        diagram.append(op)
print(f"k = −2    E∞ = {energy[14]:.8g} eV")
display(diagram.draw("mpl", scale=.83, fold=-1))

# %% [markdown]
# ### 3 · Six qubits for a single bosonic mode
#
# For a Schwarzschild hole I supply the thermal ratio $q$. I prepare three entangled pairs. In each pair one qubit records a binary digit and the partner carries a copy. Reading just the first three qubits leaves the occupation $n$ between zero and seven.
#
# $$q=e^{-8\pi w},\qquad\theta_j=2\arctan\left(q^{2^j/2}\right),\qquad j=0,1,2.$$
#
# $$|\Psi\rangle=\sqrt{\frac{1-q}{1-q^8}}\sum_{n=0}^{7}q^{n/2}|n\rangle|n\rangle,\qquad
# P_n=\frac{(1-q)q^n}{1-q^8}.$$
#
# $$\bar n_{\rm Bose}=\frac{q}{1-q},\qquad
# \bar n_8=\bar n_{\rm Bose}-\frac{8q^8}{1-q^8}.$$
#
# An $R_y$ gate sets the amplitude ratio in each pair and a controlled X correlates the bits. The [variational experiment](hawking-vqe.ipynb) learns angles. I set them analytically here. Even infinitely many shots cannot restore occupations beyond seven. Try $w=0.02$ to see what the cutoff costs.
#
# At the other extreme, try $w=0.50$. The probability that **all** $S=8192$ shots read zero is $P_0^S=[(1-q)/(1-q^8)]^S\simeq 97.2\%$. A blank signal is the most likely outcome.

# %%
# Step 03. Encode a truncated geometric distribution with three entangled bit pairs. Trace out
# the partner register for the measured mode.
mode_qc = qb.circuit(mode)
n = np.arange(8)
q = np.exp(-8*np.pi*mode["w"])
thermal = q**n / np.sum(q**n)
bose = 1/np.expm1(8*np.pi*mode["w"])
np.testing.assert_allclose(thermal@n, bose-8*q**8/(1-q**8))
print(f"q = {q:.8g}    ⟨n⟩₈ = {thermal@n:.9g}    ⟨n⟩ Bose = {bose:.9g}")
display(mode_qc.draw("mpl", scale=.83, fold=-1))

# %% [markdown]
# ### 4 · From bit strings to one number
#
# For each circuit I first remove the final measurements and check its exact probabilities against the equations above. Then I draw $S$ shots. A string labelled $i$ appears $C_i$ times. Its value $a_i$ is an energy in the first experiment and a count of quanta in the second.
#
# $$\mu=\sum_i P_i a_i,\qquad
# \widehat\mu=\frac{1}{S}\sum_i C_i a_i,\qquad
# {\rm SE}^2=\frac{\sum_i C_i(a_i-\widehat\mu)^2}{S(S-1)}.$$
#
# I report one standard error from the observed counts. It only estimates sampling uncertainty. When every shot reads zero the estimate also vanishes, even if an excited state was too rare to see. The experiment seed controls this simulator. A browser can draw a different sample from the same distribution. To save another run, rename the previous `counts.json` first.

# %%
# Step 04. Compare ideal probabilities to the analytical distribution, then independently
# recover the mean and its standard error from counts.
results = {}
def compare(config, qc, bits, model, values):
    state = Statevector.from_instruction(qc.remove_final_measurements(inplace=False))
    np.testing.assert_allclose(state.probabilities(list(range(bits))), model, atol=1e-12)
    run = qb.run(config)
    results[config["kind"]] = run
    stats = qb.summary(run)
    observed = np.zeros(2**bits, dtype=int)
    for label, count in run["counts"].items():
        observed[int(label, 2)] += count
    S = config["shots"]
    assert observed.sum() == S
    avg = observed @ values / S
    se = np.sqrt(observed @ (values-avg)**2 / (S*(S-1)))
    np.testing.assert_allclose([stats["mean"],stats["stderr"],stats["exact"]],
                               [avg,se,model@values], rtol=1e-9, atol=1e-10)
    print(config["kind"], run["backend"], f"S = {S}")
    print(f"μ = {model@values:.9g}    μ̂ = {avg:.9g} ± {se:.4g} {stats['unit']} (1 SE)")
    print(dict(sorted(run["counts"].items())))
    return observed/S

# Here the register is momentum. In the next call it stores three occupation bits.
seen_k = compare(packet, packet_qc, 4, P, energy)
seen_n = compare(mode, mode_qc, 3, thermal, n)

# Exclusive creation protects existing count files from accidental overwrite.
if SAVE_COUNTS and EXPERIMENT:
    path = ROOT/"notebooks"/"counts.json"
    with path.open("x", encoding="utf-8") as output:
        json.dump(results[data["kind"]], output, indent=2, allow_nan=False)
    print("notebooks/counts.json")

# Compare analytical bars and independent readout samples on the same axes.
fig,axes = plt.subplots(1,2,figsize=(10.2,3.8),layout="constrained",dpi=115)
for ax,labels,model,sample,name in [
    (axes[0], k, P, seen_k, "Momentum mode k"),
    (axes[1], n, thermal, seen_n, "Occupation n")]:
    ax.bar(labels,sample,width=.7,color="#126f76",alpha=.76,label="Measured fraction")
    ax.scatter(labels,model,color="#bc5027",s=30,zorder=3,label="Exact")
    ax.set(xlabel=name, ylabel="Probability",ylim=(0,1.08*max(model.max(),sample.max())))
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(frameon=False, loc="upper right",fontsize=9)
    ax.grid(axis="y",alpha=.2)
plt.show()

# %% [markdown]
# ### 5 · What did training change?
#
# I return to $w=0.12$ for a comparison with my [saved VQE runs](../../further/field_shots.csv). Their input was a ratio fitted from the [horizon Fourier transform](horizon-qft.ipynb). The new pair circuit uses the analytic ratio. I compare each result with its own eight-level target. This separates the change in input from the residual after state preparation and sampling.
#
# $$\Delta_{\rm input}=\bar n_8(q_{\rm fit})-\bar n_8(q),\qquad
# \Delta_{\rm run}=\widehat n-\bar n_8(q_{\rm used}).$$
#
# I average 24 repeats of each experiment without added readout noise. Both use 4,096 shots per readout circuit. The VQE also spends shots on training. The residuals therefore reflect different measurement budgets.

# %%
# Step 05. Compare measurements after training with the ideal preparation. Use the same
# frequency and bit cutoff for a meaningful difference.
archive = np.genfromtxt(ROOT/"further/field_shots.csv", names=True, delimiter=",")
row, = archive[(archive["w"]==.12) & (archive["shots"]==4096) & (archive["error"]==0)]
trials = [qb.summary(qb.run(dict(kind="hawking",w=.12,shots=4096,seed=400+i)))
          for i in range(int(row["repeats"]))]
target8 = trials[0]["exact"]
mean8 = np.mean([trial["mean"] for trial in trials])
print(f"Δ input     {row['target']-target8:+.7g}")
for name, target, avg in [("Ry + CX",target8,mean8),("VQE",row["target"],row["mean"])]:
    print(f"{name:8}   μ = {target:.8f}    μ̂ = {avg:.8f}    Δ run = {avg-target:+.6g}")

# %% [markdown]
# ### Keep the raw counts or use a device
#
# For the command line, put the downloaded file in the repository root as `experiment.json`. Run the first command there with the local environment. The second command submits a real job. For that one I use a separate Python 3.12 environment with [the IBM packages](../../notebooks/requirements-ibm.txt), a saved IBM Quantum account and a backend available to that account. Replace `NAME` with its name. Check the usage allowance before submitting. Keep credentials out of JSON and notebooks.
#
# ```bash
# python further/quantum_bridge.py experiment.json --out counts.json
# python further/quantum_bridge.py experiment.json --out device-counts.json --ibm NAME
# ```
#
# Use **Import counts.json** to select either output in the original panel. For a hardware run the script compiles for the selected processor and reads the measured register with SamplerV2. Keep the settings, backend, job ID and counts together. The saved plots above use simulation only.
#
# **Where does the sky enter?** One circuit gives a dimensionless occupation at one frequency. To get a photon intensity I still need transmission through the curvature barrier, a source population, redshift and integration over the observed energy band. I do those steps classically in the [sky notebook](sky.ipynb). An agreement with the thermal law in this circuit tests my encoding. It supplies no independent evidence of Hawking radiation.
