# %% [markdown]
# # What could I observe at ten solar masses?
#
# *Step-by-step edition · 17 December 2026 · University of Cologne*  
# [All studies](../README.md) · [Notebook](modes.ipynb) · [Python source](modes.py) · [Environment](../requirements.txt)
#
#
# **Çağıl Benibol** · Department of Physics, University of Cologne, Germany  
# VQE Lab 14C · This study builds on my 2022 graduation project.
#
# [Türkçe](https://github.com/Tihulu/400-Project-METU/blob/main/lab/modes.tr.ipynb) · [Interactive lab](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)
#
# In [14B](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/stellar.ipynb) I sampled the training settings and the final readout. Here I keep the three fitted states fixed to isolate readout noise. I also add a distance and check the angular scale of M87*.
#
# My 2022 poster started with the lowest eigenvalue of a finite matrix. In the [shell](extended.ipynb) I followed the ground energy of a confined particle. Here I ask another question. At the mass of an observed black hole, where should I look for a thermal photon, and what have astronomers actually measured?
#
# I take a Schwarzschild hole with $M=10M_\odot$ at $d=1$ kpc as a working example. I use published masses and distances to set three other scales. Ignoring spin, accretion and the environment makes these idealized examples. The Hawking state is an input to my circuit.
#
# Use the repository checkout and the walkthrough environment. Run all cells. No credentials or network calls are needed. Change the three inputs in the first cell to try another source. The later benchmarks keep their stated parameters.
#
# ## 1 · Choose a mass, a distance and an environment
#
# $$r_s=2GM/c^2,\qquad T_H=\hbar c^3/(8\pi G M k_B).$$
#
# I use the nominal solar mass parameter $GM_\odot=1.3271244\times10^{20}$ m³ s⁻². The comparison with a [2.72548 K microwave background](https://arxiv.org/abs/0911.1955) is a temperature comparison. It supplies no radio data point at the peak.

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

# Use SI units for the source and natural units for the thermal factor.
from pathlib import Path
import sys, csv, math
import numpy as np
from scipy.constants import c, h, hbar, k, e, m_e, epsilon_0, parsec, astronomical_unit as AU
from matplotlib import pyplot as plt

root = next(p for p in (Path.cwd(), *Path.cwd().parents) if (p / "lab/modes.py").exists())
if str(root) not in sys.path:
    sys.path.insert(0, str(root))
from lab import modes as st
from further import pair_vqe, observatory

# Specify a mass in solar units, a distance in parsecs and electron density in cm⁻³.
solar, distance_pc, ne = 10.0, 1000.0, 0.08
s = st.source(solar, distance_pc, ne)
# The tabulated solar mass parameter avoids recalculating G times the solar mass.
gm = solar * st.SOLAR_GM
# Evaluate both scales directly and check the production temperature routine.
rs_m = 2 * gm / c**2
temp_K = hbar * c**3 / (8 * np.pi * gm * k)
np.testing.assert_allclose(
    [rs_m / 1000, temp_K], [s["rs_km"], s["temp_K"]], rtol=1.0e-10, atol=0
)
print(
    f"Rₛ = {2 * gm / c**2 / 1000:.6g} km, T = {s['temp_K']:.7g} K, T(CMB)/T = {s['ratio_CMB']:.4g}"
)

# %% [markdown]
# ## 2 · Find the photon number peak on the grid
#
# With $w=2\pi GM\nu/c^3$, the spin-one transmission sum per polarization is $W(w)=\sum_{\ell=1}^{15}(2\ell+1)\Gamma_{\ell,1}(w)$. I use both polarizations.
#
# $$\frac{d^2N}{dt\,d\nu}=\frac{2W(w)}{\exp(8\pi w)-1},\qquad F_\nu=\frac{h\nu}{4\pi d^2}\frac{d^2N}{dt\,d\nu}.$$
#
# First I maximize the **photon number per unit frequency** on [the saved grid](https://github.com/Tihulu/400-Project-METU/blob/main/further/photon_barrier.csv). Then I evaluate the energy flux density there in vacuum. Multiplying by photon energy before locating the maximum would select a different frequency.

# %%
# Use the archived spin-one transmission sum per photon polarization.
table = np.genfromtxt(root / "further/photon_barrier.csv", delimiter=",", names=True)
w, W = table["w"], table["weight"]
# Include both polarizations. expm1 preserves precision when the exponent is small.
rate = 2 * W / np.expm1(8 * np.pi * w)
# Locate the number maximum on the discrete grid before multiplying by photon energy.
i = rate.argmax()
nu = w[i] * c**3 / (2 * np.pi * gm)
# Apply geometric dilution in vacuum at this specific frequency.
F = h * nu * rate[i] / (4 * np.pi * (parsec * distance_pc) ** 2)
np.testing.assert_allclose([nu, F], [s["peak_Hz"], s["vacuum_W_m2_Hz"]], rtol=2e-13, atol=0)
print(f"w* = {w[i]:.3f}, ν* = {nu:.7g} Hz, Fν* = {F:.6g} W m⁻² Hz⁻¹")
print(f"250 kHz / ν* = {250000 / nu:.5g}")

# %% [markdown]
# ## 3 · Could the peak propagate?
#
# For a cold, unmagnetized plasma, transverse waves obey $(2\pi\nu)^2=(2\pi\nu_p)^2+c^2k_{\rm wave}^2$. The [plasma frequency](https://ntrs.nasa.gov/api/citations/19900014856/downloads/19900014856.pdf#page=132) and threshold density are
#
# $$\nu_p\simeq8980\sqrt{n_e/\mathrm{cm}^{-3}}\ {\rm Hz},\qquad n_{e,*}=\left(\frac{\nu_*}{8980\ {\rm Hz}}\right)^2\mathrm{cm}^{-3}.$$
#
# I use the [Voyager 1 density scale](https://www.jpl.nasa.gov/images/pia17441-observed-change-in-density-shows-voyager-is-in-interstellar-space/) assuming quasi-neutral hydrogen. It is one local example. The path to a particular source has its own density, magnetic field and absorption. The [RAE-2 data used here](https://github.com/Tihulu/400-Project-METU/blob/main/further/observatory/README.md) span 250 kHz–9.18 MHz. I leave the sky below that window unmeasured.

# %%
# Convert cm⁻³ to m⁻³ inside the plasma frequency formula.
hz = np.sqrt(1e6 * e**2 / (m_e * epsilon_0)) / (2 * np.pi)
fp = hz * np.sqrt(ne)
print(f"νp = {fp:.6g} Hz, nₑ,* = {(nu / hz) ** 2:.5g} cm⁻³, ν* > νp → {nu > fp}")
# Trace the inverse-mass peak scaling with the dimensionless frequency held fixed.
M = np.geomspace(10, 1e10, 360)
fig, ax = plt.subplots(figsize=(9, 4.2), layout="constrained")
ax.loglog(M, nu * solar / M, lw=2.6, color="#126e9d", label="ν*")
# Shade the observed interval without extrapolating its measured spectrum.
ax.axhspan(250e3, 9.18e6, color="#83d2bd", alpha=0.45, label="RAE-2")
if fp > 0:
    ax.axhline(fp, color="#a13e25", ls="--", label="νp")
# Compute the same scales at the reference system masses.
for name, m, d in st.CASES:
    x = st.source(m, d, ne)
    print(
        f"{name:9}  {m:10.4g} M☉   {d:9.4g} pc   {x['peak_Hz']:11.5g} Hz   {x['temp_K']:.5g} K"
    )
    ax.scatter([m], [x["peak_Hz"]], color="#163047", zorder=3)
ax.set(xlabel="M / M☉", ylabel="ν (Hz)", title="The radio window stays fixed as the peak moves")
ax.legend(ncol=3, loc="lower left")
ax.grid(alpha=0.18, which="major")
plt.show()

# %% [markdown]
# ## 4 · Fit the occupation, then measure it
#
# I use the same dimensionless peak $w_*=0.228$ for every mass. For $j=0,1,2$ I write
#
# $$t_j=e^{-4\pi w\,2^j},\quad |\phi_j\rangle=\frac{|00\rangle+t_j|11\rangle}{\sqrt{1+t_j^2}},\quad H_{\rm pair}=\sum_j(I-|\phi_j\rangle\langle\phi_j|).$$
#
# I fit three $R_y$ angles followed by controlled copies on six qubits. One exact-expectation Rotosolve sweep minimizes this auxiliary Hamiltonian. I then measure $\hat N_A=\sum_j 2^j(I-Z_j)/2$. The temperature is already encoded in $t_j$. The variational cost and occupation have different meanings.

# %%
# Use exact expectations for training, then sample a separate register readout.
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
from qiskit import ClassicalRegister
from qiskit import QuantumCircuit


def photon_state(angles):
    # Index j and j+3 encode the same occupation bit on opposite sides.
    circuit = QuantumCircuit(6)
    for j, angle in enumerate(angles):
        circuit.ry(float(angle), j)
        circuit.cx(j, j + 3)
    return circuit


parent = pair_vqe.parent(w[i], 3)


def objective(angles):
    trial = Statevector.from_instruction(photon_state(angles))
    return trial.expectation_value(parent).real


theta = np.full(3, np.pi / 4)
cost = [objective(theta)]
for j in range(3):
    # Each rotation occurs only once, so three probes fix this sinusoid.
    samples = []
    for value in (0, np.pi / 2, -np.pi / 2):
        theta[j] = value
        samples.append(objective(theta))
    center, plus, minus = samples
    theta[j] = np.arctan2((minus - plus) / 2, (plus + minus) / 2 - center)
    cost.append(objective(theta))
# Verify all three fitted angles and the cost history against the shared solver.
theta_ref, cost_ref = pair_vqe.optimize(parent)
np.testing.assert_allclose(theta, theta_ref, atol=2.0e-13)
np.testing.assert_allclose(cost, cost_ref, atol=2.0e-13)
qc = photon_state(theta)
# Compute the occupations in the fitted finite register and in the untruncated Bose law.
n_vqe = Statevector.from_instruction(qc).expectation_value(pair_vqe.number_op(3)).real
n_bose = 1 / np.expm1(8 * np.pi * w[i])
np.testing.assert_allclose(n_vqe, pair_vqe.finite_mean(w[i], 3), atol=1e-13)
print("θ =", theta, "  cost =", cost[-1])
print("VQE =", n_vqe, "  Bose =", n_bose)
# Measure the low three qubits only. The partner register remains unmeasured.
out = ClassicalRegister(3, "out")
qc.add_register(out)
qc.measure([0, 1, 2], out)
print(qc.draw(output="text", fold=-1))

# %% [markdown]
# ## 5 · Check one Aer job against its raw counts
#
# For $S$ shots and counts $c_n$, $\hat n=\sum_{n=0}^7nc_n/S$. I run the first 4,096-shot experiment again with its stored seed. The saved version used Qiskit 2.2.3 and Aer 0.17.2. A change of simulator version may change the random sample. To regenerate all 384 readouts, run <code>python -m lab.modes --out fresh-modes</code> from the repository root.

# %%
# Recover the first recorded batch at the grid peak and its original seed.
saved = st.readouts()[0]
sim = AerSimulator(method="statevector", max_parallel_threads=1)
counts = sim.run(qc, shots=4096, seed_simulator=int(saved["seed"])).result().get_counts()
# Restore absent bit strings as zero-count bins before taking the mean.
hist = np.array([counts.get(f"{j:03b}", 0) for j in range(8)])
assert sum(hist) == 4096
# Exact replay is expected for the archived environment. Report any version drift.
archived_hist = np.array([saved[f"c{level}"] for level in range(8)])
print("Histogram matches the archive", np.array_equal(hist, archived_hist))
assert archived_hist @ np.arange(8) / 4096 == saved["aer"]
print("n = 0…7", hist, "   ⟨n⟩ =", hist @ np.arange(8) / 4096)
print("CSV =", saved["aer"], "   Δ =", hist @ np.arange(8) / 4096 - saved["aer"])

# %% [markdown]
# ## 6 · When is zero a reasonable outcome?
#
# With $q=e^{-8\pi w}$ the single-shot vacuum probability in the eight-level state is $(1-q)/(1-q^8)$. The probability that all $S$ shots yield the vacuum is
#
# $$P_{\rm empty}=\bigg(\frac{1-q}{1-q^8}\bigg)^S.$$
#
# The points below are independent Aer readouts of one fitted state per frequency. These repeats test measurement noise. The circuits have ideal gates.

# %%
# Compare three dimensionless modes at each of the four sampled budgets.
fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), layout="constrained")
for ax, mode in zip(axes, [0.12, st.W, 0.60]):
    # For eight levels, normalization contributes the factor 1/(1−q⁸).
    q = np.exp(-8 * np.pi * mode)
    for j, S in enumerate(st.BUDGETS):
        r = st.readouts(mode, S)
        # Rebuild each of the 384 sample means from integer histogram columns.
        measured = np.stack([r[f"c{k}"] for k in range(8)], 1)
        np.testing.assert_array_equal(measured.sum(axis=1), S)
        np.testing.assert_allclose(measured @ np.arange(8) / S, r["aer"], atol=0, rtol=0)
        # Horizontal jitter separates repeats and has no physical meaning.
        ax.scatter(
            j + np.linspace(-0.19, 0.19, len(r)), r["aer"], s=14, alpha=0.7, color="#126e9d"
        )
        print(
            f"w={mode:.3f} S={S:5}   P₀={((1 - q) / (1 - q**8)) ** S:.4f}   N₀={(r['aer'] == 0).sum():2}/32   Aer={r['aer'].mean():.7g}"
        )
    ax.axhline(r["bose"][0], ls="--", color="#b44520", label="Bose")
    ax.set_xticks(range(4), st.BUDGETS, rotation=35)
    ax.set(title=f"w = {mode}", xlabel="Shots per batch", ylabel="⟨n⟩")
    ax.grid(axis="y", alpha=0.2)
axes[0].legend()
plt.show()

# %% [markdown]
# ## 7 · What do Gaia and EHT actually resolve?
#
# I use the [Gaia BH3 combined orbit](https://arxiv.org/html/2404.10486v1#S2.T2), $P=4253.1$ days, $m_\star=0.76M_\odot$, $M=32.70M_\odot$, $d\simeq590$ pc. The dark companion contributes negligible light. The photocentre tracks the visible star.
#
# $$a^3=G(M+m_\star)(P/2\pi)^2,\quad a_1=aM/(M+m_\star),\quad\alpha_1[{\rm mas}]=10^3\,(a_1/{\rm AU})/(d/{\rm pc}).$$
#
# For [M87*](https://arxiv.org/abs/1906.11243) I use $M=6.5\times10^9M_\odot$ and $D_A=16.8$ Mpc. I compare $\theta_g=GM/(c^2D_A)$ to the angular scale inferred from the image. The [bright ring](https://arxiv.org/abs/1906.11238) spans $42\pm3$ μas. The [ideal Schwarzschild shadow](https://arxiv.org/abs/1805.03311) has diameter $6\sqrt3\,\theta_g$ for a distant observer. The bright ring, shadow and gravitational radius describe three different things.

# %%
# Convert the published orbital period from days to seconds.
P = 4253.1 * 86400
# Kepler’s law uses the total binary mass for the relative semimajor axis.
a = (st.SOLAR_GM * (32.7 + 0.76) * (P / (2 * np.pi)) ** 2) ** (1 / 3)
# Scale to the visible component and use 1 AU at 1 pc = 1 arcsecond.
alpha = 1000 * (a / AU) * 32.7 / (32.7 + 0.76) / 590
# For M87*, divide the gravitational radius by distance and convert radians to μas.
rg = st.SOLAR_GM * 6.5e9 / (c**2 * 16.8e6 * parsec) * 180 / np.pi * 3600e6
np.testing.assert_allclose([alpha, rg], [st.gaia_axis(), st.angular_rg()])
print(f"Gaia BH3     {alpha:.3f} mas    | Gaia 27.39 ± 0.49 mas")
print(f"M87* θg      {rg:.3f} μas    | EHT 3.8 ± 0.4 μas")
print(f"6√3 θg       {6 * np.sqrt(3) * rg:.3f} μas")

# %% [markdown]
# ## 8 · A population question for OGLE
#
# For a single-mass population, $f=\rho_{\rm compact}/\rho_{\rm DM}$. I interpolate $\log_{10} f_{95}$ against $\log_{10}(M/M_\odot)$ only inside the [published table](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt). The [OGLE analysis](https://arxiv.org/abs/2403.02386) tests the abundance of compact lenses through microlensing. Its three columns depend on event classification and the adopted Galactic halo model. Values above one do not restrict a physical fraction.

# %%
# Read log mass and the three tabulated upper limits for compact lenses.
ogle = np.genfromtxt(root / "further/observatory/ogle.csv", delimiter=",", names=True)
# Keep all three observational interpretations in the order of the source table.
print("M / M☉    strict (%)     Cautun (%)    Han–Gould (%)")
for mass in [10, 21.2, 32.7, 100]:
    # Convert masses to SI when calling the reference routine.
    f = observatory.ogle(mass * st.stellar.SOLAR)
    # Interpolate in log mass and log limit. The table covers only a finite interval.
    xgrid = ogle["log10_mass_solar"]
    assert xgrid[0] <= np.log10(mass) <= xgrid[-1]
    direct = [
        10 ** np.interp(np.log10(mass), xgrid, np.log10(ogle[name]))
        for name in ogle.dtype.names[1:]
    ]
    np.testing.assert_allclose(direct, list(f.values()), rtol=1e-12)
    print(f"{mass:6.1f}" + "".join(f"{100 * v:14.5g}" for v in f.values()))
# Reject extrapolation for the supermassive example beyond the tabulated lens range.
assert st.source(6.5e9, 16.8e6)["ogle_strict"] is None

# %% [markdown]
# ## Discussion and conclusion
#
# At $10M_\odot$ the photon number peak is 737 Hz, a factor of 339 below the lowest RAE-2 frequency used here. The illustrative plasma cutoff is 2.54 kHz. Going to larger masses pushes the peak down further. There is no measured radio value here from which to form a signal-to-background ratio.
#
# At the peak, 19 of 32 batches of 256 shots were empty. At 4,096 shots all batches contained at least one excitation. More shots help me resolve a small occupation on a simulator. The distance, plasma and telescope band still decide whether the corresponding radiation could be measured.
#
# The mass and distance estimates for [Cygnus X-1](https://arxiv.org/abs/2102.09091) come from radio astrometry and optical dynamics. The Gaia and EHT calculations above reuse parameters from the same observational analyses. These are scale checks, not independent confirmations of their masses. None of these data establish a Hawking detection.
#
# [Full observatory](https://github.com/Tihulu/400-Project-METU/blob/main/notebooks/observatory.ipynb) · [Counts](https://github.com/Tihulu/400-Project-METU/blob/main/lab/data/modes_counts.csv) · [Five cases](https://github.com/Tihulu/400-Project-METU/blob/main/lab/data/modes_sources.csv) · [Code](https://github.com/Tihulu/400-Project-METU/blob/main/lab/modes.py)

# %% [markdown]
# ## Which frequencies did the telescopes sample?
#
# A larger distance reduces the received vacuum flux density at fixed mass. It leaves the peak frequency unchanged in this local model. I can therefore check frequency coverage before I model the line of sight.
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
# ## 16b · How many shots should I request?
#
# At the peak, $w=0.228$, I use the eight-level vacuum probability $p_0=(1-q)/(1-q^8)$ where $q=e^{-8\pi w}$. Seeing at least one excitation with probability $1-p_0^S\ge0.95$ takes 922 shots. To get $\sqrt{\mathrm{Var}(n)/S}/\langle n\rangle\le0.10$ I need 30,806. In the [planner](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan), vary the mass at fixed $w$. Only the frequency changes. The [training costs](https://tihulu.github.io/400-Project-METU/lab/#readout-cost) belong to a separate experiment.
#
# [Run the five comparisons and export a plan](budget.ipynb)

