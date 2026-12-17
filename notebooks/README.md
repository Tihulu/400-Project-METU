# Executed Jupyter notebooks

**Çağıl Benibol** · MSc student in Physics, [University of Cologne](https://physik.uni-koeln.de/en/) · [Türkçe](README.tr.md) · [Home](../README.md)

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](../walkthroughs/) · [Environment](../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *From a change of basis to a circuit*, open the [notebook](../walkthroughs/notebooks/bases-to-device.ipynb) or the [Python source](../walkthroughs/notebooks/bases-to-device.py).

**[Start with the ground-state calculation](../study/Ground-State-Energy.ipynb)** · [Installation](../study/README.md#run) · [Paper (PDF)](../study/paper/Ground-State-Energy.pdf)

## Experiments with saved results

1. **[Vary the radius](../study/Ground-State-Energy.ipynb).** Build the kinetic matrix, translate it to Pauli terms and compare 39 simulated circuit fits with exact energies.
2. **[Confine the particle](../lab/walkthrough.ipynb).** Move two walls while keeping their proper separation fixed. Refine the grid in the [3–8 qubit notebook](../lab/extended.ipynb) and explore the results in the [interactive lab](https://tihulu.github.io/400-Project-METU/lab/).
3. **Change the experiment.** Distinguish two cavities using [field modes](../2026/PHYS400-2026.ipynb) or reverse a particle’s angular momentum in [Kerr spacetime](../2026/kerr/Kerr-VQE.ipynb).
4. **[A Two-Qubit Search for Kerr Ringdown Modes](../2026/ringdown/Ringdown.ipynb).** Remove the walls. Track the fundamental and first overtone and compare Pauli and ancilla readout at fixed shot budgets. [Setup](../2026/ringdown/)

The [stellar mass notebook](stellar.ipynb) converts shell energies to eV and studies a six-qubit photon mode in a separate calculation. Try the Gaia BH3 velocities and Sgr A* shadow comparison in the [interactive version](https://tihulu.github.io/400-Project-METU/lab/#observations).

| Start here | What to try |
|---|---|
| **[Do the measured bands cover the peak?](source-bands.ipynb)** | Compare the 10 M☉ model with five real systems, from V404 Cyg to M87*. [Explore Sgr A*](https://tihulu.github.io/400-Project-METU/observatory/?mass=8.54419721439e36#source-bands) |
| **[Which optimizer should I use?](../lab/budget.ipynb)** | Compare six optimizers, separate grid and sampling errors and [plan the next readout](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan). |
| **[What changes if I double the distance?](../lab/modes.ipynb)** | [Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics) · Gaia BH3 · M87* · OGLE · Qiskit Aer |
| **[What happened below r = 1?](radius-study.ipynb)** | Rebuild Eq. 12 of the paper and find which pair of qubits contributes the energy. Check the original plots and six optimizers. Compare the VQE observable with a separate Hawking spectrum. |
| **[From bases to a device](bases-to-device.ipynb)** | Derive the Fourier matrix, project onto Pauli strings and recover an energy from counts. Run the entire example offline and inspect the optional IBM code. |
| **[Variable-width VQE](variable-width.ipynb)** | Run 4, 5, 6, 7 and 8 qubits. Compare two different eight-qubit Hamiltonians, examine entanglement and choose your own width and radius. |
| **[Which energy did I ask VQE to find?](radial-targets.ipynb)** | Fit $s_iK$, $2s_iK$, $A_iK$, $2A_iK$ and $K/\psi_i^4$ separately. Compare the 2022 plot, 1,024 shots and the flat-space check. |
| [The poster example](VQE.ipynb) | Work through the four-qubit derivation, SLSQP and SPSA, 39 radii and the crossing in the archived plots. |
| **[From the action to the Hamiltonian](hamiltonian.ipynb)** | Compare Eqs. 5 and 12 with the inverse metric. Try a four-qubit radial VQE. Keep the full checkout to read the original coefficients. |
| **[Which Hamiltonian?](hamiltonian-check.ipynb)** | Compare Eqs. (5), (11) and (12), turn off the source mass and test the old loop. Start from the particle action and solve a separate eigenvalue problem in a spherical shell. |
| **[Is dividing by two enough?](normalization.ipynb)** | Change the coefficients and the loop separately. Compare the four minima and run 39 independent VQE optimizations on the corrected Hamiltonian. |
| **[Four modes or sixteen positions?](modes.ipynb)** | Reconstruct the four-mode matrix on a simulator, then check how a missed site affects the energy in sample-based quantum diagonalization. |
| **[Does a falling electron gain energy?](particle.ipynb)** | Compare one freely falling electron with electrons prepared at rest at different radii. Compute the local energy and the energy at infinity. [Change the particle and distance](https://tihulu.github.io/400-Project-METU/reference.html#particle-lab) · [Hamiltonian in Python](../further/particle.py) |

**A key to the notation.** The equation numbers come from [Dhaulakhandi and Behera](https://arxiv.org/pdf/2112.15508#page=2). $M$ is the source mass, $r$ the radius parameter and $K$ the four-qubit kinetic matrix. Equation 5 defines the energy. Equation 11 drops the inner halves. Equation 12 measures the same operator as 11. I halve its coefficients when comparing with 5.

$$
s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad K=\tfrac12(P_x^2+P_y^2+P_z^2).
$$

$$
H_5=sK,\qquad H_{11}=H_{12}=2sK.
$$

For four qubits $k_0=\lambda_{\min}(K)=\pi/16$. The index $i$ counts steps from the start of the chosen scan.


### How to read the plots

[2022 poster](../Project%20poster%20400.pdf) · [Slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Theory](../docs/model.md)

| Calculation | Operator or output | How I get the number |
|---|---|---|
| [Poster curve](https://tihulu.github.io/400-Project-METU/reference.html#model) | $E_i=s_i k_0$ | Lowest eigenvalue on the selected grid. At four qubits I can also try all 16 X sign patterns. |
| [Eq. 12 once](https://tihulu.github.io/400-Project-METU/reference.html#check) | $2s_i k_0$ | Minimum with the original eight coefficients at just this radius. |
| [2022 loop](https://tihulu.github.io/400-Project-METU/reference.html#runs) | $2k_0\prod_{j=1}^i s_j$ | Exact minimum of the accumulated matrix. The red points estimate its energy and were read from saved plots. |
| [Halve the coefficients only](https://tihulu.github.io/400-Project-METU/reference.html#check) | $k_0\prod_{j=1}^i s_j$ | This control keeps the scan history. At zero mass, every extra step still halves the energy. |
| [Fit K once](../notebooks/VQE.ipynb) | $s_i\langle K\rangle_{\theta_*}$ | Each optimizer fits K once. The 39 points reuse that fit because all scales are positive. |
| [39 independent VQE runs](../notebooks/normalization.ipynb) | $\langle s_i K\rangle_{\theta_i^*}$ | I reset the matrix and restart SLSQP from the same angles at every radius. I compare each estimate with $s_i k_0$. |

**What do the run labels mean?** SLSQP and SPSA choose circuit angles. In my saved notebook plots, Aer labels the sampled stage. The statevector stage starts at the fitted angles and optimizes again using ideal expectations. Both stages simulate the circuit. The exact minimum of the loop is calculated independently of either stage.

[Equations and experiments](https://tihulu.github.io/400-Project-METU/reference.html#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/reference.html#presentation-equations) · [All outputs](../docs/model.md#simulation-map)

[Try three radii](https://tihulu.github.io/400-Project-METU/reference.html#equations)

**For the original Python scripts** I wrote a separate [English walkthrough](../examples/phys400/two-scripts.ipynb). It reads the 2022 Pauli coefficients from both files and checks them against the new implementations. [Get the originals or run the examples](../examples/phys400/).

## 16b · How much of the error comes from the readout?

[Run the five plots](../lab/budget.ipynb) after the [stellar experiment](stellar.ipynb). I first check the final energies of six optimizers, then change the trial space in the shell. For the six-qubit thermal state I compare [training](https://tihulu.github.io/400-Project-METU/lab/#thermal-fit), [total shot cost](https://tihulu.github.io/400-Project-METU/lab/#readout-cost) and [sampling with fixed angles](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan). Try 1,024 shots at $w=0.228$. Seeing an excitation is likely, but the relative RMSE of the mean is still about 55%. Keep the CSV files in their repository paths.

## How many quanta reach a distant observer?

My 2022 calculation gave a test particle’s lowest model energy. For the Hawking experiments I switched to a massless scalar field on a fixed Schwarzschild background. For one angular mode with frequency $\omega$, I need its mean occupation $\bar n$ and the probability $\Gamma_\ell$ of getting through the curvature barrier. In units $G=c=\hbar=k_B=1$, the semiclassical prediction is

$$
\bar n(\omega)=\frac{1}{e^{8\pi M\omega}-1},\qquad
\frac{d^2N_{\ell m}}{dt\,d\omega}=\frac{\Gamma_\ell(\omega)}{2\pi}\,\bar n(\omega).
$$

Start with the six-qubit calculation. I give it the temperature $T_H=1/(8\pi M)$ and a table of transmission probabilities. The next four notebooks let you inspect those inputs and the steps in between.

| Experiment | What to try |
|---|---|
| **[Thermal occupation with VQE](hawking-vqe.ipynb)** | Prepare one scalar mode, sample its occupation and fold it with a transmission probability. See what changes when the register holds only eight levels. |
| **[Where does the thermal factor come from?](horizon-qft.ipynb)** | Trace an outgoing ray backwards. Use a quantum Fourier transform to separate positive and negative frequencies, then pass the estimated thermal ratio to a second circuit for VQE. |
| **[Which optimizer would I use?](thermal-optimizers.ipynb)** | Give serial and parallel Rotosolve, gradient descent and SPSA the same training budget. Compare their errors with those of a circuit prepared directly from the known angles. |
| **[Starting from the vacuum](squeezing.ipynb)** | Squeeze two empty modes. Compare the resulting occupation with VQE and test whether matching number counts alone establish entanglement. |
| **[How much of a wave packet gets through?](wave-packet.ipynb)** | Check one propagation step on a six-qubit circuit. Use a classical FFT for the full evolution and compare transmission with a reference averaged over the packet’s frequencies. |

## What changes if I double the distance?

**[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](../lab/modes.ipynb) · [Five cases](../lab/data/modes_sources.csv) · [384 Aer readouts](../lab/data/modes_counts.csv) · [Python](../lab/modes.py)

At $10M_\odot$ I get $T_H=6.17$ nK and a peak near **737 Hz** in the emitted photon count per unit frequency. I used the spin-1 transmission table. The first RAE-2 point in this project is at 250 kHz, about 339 times higher. At $100M_\odot$ the peak drops to 73.7 Hz. Increasing the mass takes me further from the measured band.

Follow the frequency from the photon transmission table to the plasma cutoff. Compare Gaia BH3 and M87* with the measured orbital and image scales. Rebuild a six-qubit state, then replay an Aer readout and check the OGLE limits.

Run from the repository root in Python 3.12.

```bash
python -m pip install -r lab/requirements-extended.txt
python -m lab.modes --out fresh-modes
python -m unittest lab.test_modes
python -m jupyterlab lab/modes.ipynb
```

## How far are the observing bands from the Hawking peak?

Start with the [10 M☉ model](https://tihulu.github.io/400-Project-METU/lab/#observations) at 736.7 Hz. In [the source comparison](source-bands.ipynb), use each measured mass to calculate its own peak. Compare V404 Cyg with Cygnus X-1, inspect Gaia BH3’s radio and X-ray upper limits, then compare Sgr A* and M87* at similar millimetre wavelengths. For Sgr A*, the representative frequency of 220 GHz is $1.28\times10^{14}$ times the predicted 1.715 mHz peak frequency.

The [29 rows](../further/observatory/sources.csv) record the epoch, units, uncertainties where available and limits. Read the [data guide](../further/observatory/README.md#source-bands) before comparing different quantities. Distinguish the representative frequency used for a ratio from the lower band edge used to test thermal suppression. The calculation uses the saved spin-1 transmission grid and needs no new circuit measurements.

## Can we compare Hawking radiation with gamma-ray data?

**[From a Hawking photon to a sky measurement](observatory.ipynb)** · [Open the observatory](https://tihulu.github.io/400-Project-METU/observatory/). I start with one source at 1 pc and a radio beam. I then use Galactic and cosmological populations for SPI, COMPTEL and EGRET, check the six-qubit occupation against the Bose prediction and interpolate three OGLE limits that use gravitational lensing. Run `python further/observatory.py` from the repository root for the numerical checks.

In the **[sky notebook](sky.ipynb)** I switch from a scalar field to photons. I integrate the predicted primary photon intensity from primordial black holes over the same ten energy bins as the [EGRET extragalactic background estimates](../further/egret.csv). [Vary the black hole mass and fraction of dark matter](https://tihulu.github.io/400-Project-METU/reference.html#sky-lab). In which bin does the model come closest to the measured background? The comparison alone cannot establish a detection of Hawking radiation.

## What can I learn from the counts?

In the **[measurement notebook](measurements.ipynb)** I train the circuits with finite samples and take a fresh set of measurements at the fitted angles. On four qubits I use the $X$ outcomes to estimate the particle’s energy at 39 radii. On six qubits I count quanta in a scalar field mode. For $S$ shots, let $c_n$ be the number of times the three occupation bits encode $n$.

$$
\widehat n=\frac{1}{S}\sum_{n=0}^7 n\,c_n.
$$

[Open the plots](https://tihulu.github.io/400-Project-METU/reference.html#measurements) at $M\omega=0.12$. Change the shots per setting from 256 to 4,096. Then turn on the 1% readout error. Which part of the spread shrinks, and where does the centre of the distribution settle? [Check the explanation and raw counts](../further/README.md#measurements).

## How do I bring my own counts back to the calculator?

The **[Qiskit notebook](quantum-bridge.ipynb)** walks through two circuits. In the [four-qubit Gaussian packet](https://tihulu.github.io/400-Project-METU/reference.html#packet-lab), change the phase and read the signed momentum mode after the inverse QFT. In the [six-qubit photon circuit](https://tihulu.github.io/400-Project-METU/reference.html#qsky-panel), the three low bits give the occupation. I set the angles from $q=e^{-8\pi w}$ directly, skipping VQE training. I calculate the particle energy and integrate the sky model classically.

1. [Select the experiment](https://tihulu.github.io/400-Project-METU/reference.html#quantum-bridge) and download `experiment.json` into the repository root.
2. Run [the script](../further/quantum_bridge.py) with `python further/quantum_bridge.py experiment.json --out counts.json`. This uses Qiskit’s local `StatevectorSampler`.
3. Import `counts.json` into the same panel without changing the controls. Save both files to reproduce the comparison.

To submit a real job, use the [IBM environment](#ibm), save your account locally and check your quota and costs. Append `--ibm BACKEND` to the command using your processor’s name in place of `BACKEND`. Keep credentials off the website.

## Read or rerun the experiments

[Interactive guide](https://tihulu.github.io/400-Project-METU/reference.html#guide) · [Short Python example](../web/vqe_example.py) · [Compare the saved scans](https://tihulu.github.io/400-Project-METU/reference.html#runs)

I saved the figures and outputs in all twenty notebooks. **Keep the full checkout, including the files in `further/`, for these experiments.** The radius study reads the original radial notebook and imports the [five analysis scripts](../further/README.md). I rerun selected cases inside Jupyter and load the complete tables from CSV. The [reproduction commands](../further/README.md#reproduce-the-five-calculations) include the 120 optimizer comparisons, 13 widths, 90 scattering calculations and both new measurement sweeps.

In **[From bases to a device](bases-to-device.ipynb)**, each code cell follows the equation it implements. Sections 1–3 compare the oscillator with the discrete Fourier grid, 4–6 build and solve the Pauli operator, 7–9 train and measure the circuit, and 10 tests the radius sweep. Try changing the relative phase [in your browser](https://tihulu.github.io/400-Project-METU/reference.html#step-2) before opening section 3.

The [notebook requirements](requirements.txt) include Qiskit Aer 0.17.2 for the six-qubit readout experiment. From the repository root in an activated Python 3.12 environment, run

```bash
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/quantum-bridge.ipynb
# or
python -m jupyterlab notebooks/particle.ipynb
# or
python -m jupyterlab notebooks/stellar.ipynb
python -m jupyterlab notebooks/source-bands.ipynb

python -m jupyterlab notebooks/observatory.ipynb
python -m jupyterlab notebooks/sky.ipynb
# or
python -m jupyterlab notebooks/radial-targets.ipynb
# or
python -m jupyterlab notebooks/measurements.ipynb
# or
python -m jupyterlab notebooks/hamiltonian-check.ipynb
# or
python -m jupyterlab notebooks/hamiltonian.ipynb
# or
python -m jupyterlab notebooks/radius-study.ipynb
# or
python -m jupyterlab notebooks/bases-to-device.ipynb
# or
python -m jupyterlab notebooks/hawking-vqe.ipynb
# or
python -m jupyterlab notebooks/modes.ipynb
# or open the full notebook directory
python -m jupyterlab notebooks/
```

Choose **Kernel → Restart Kernel and Run All Cells**. After installation, each notebook runs independently on a CPU. Statevector expectations, finite sampling and compilation for a simulated device exercise different parts of the calculation. The saved runs use no physical processor.

<a name="ibm" id="ibm"></a>

## Optional IBM environment

Use a **separate** Python 3.12 environment for the IBM Runtime dependencies. The IBM Cloud SDK needs a different version of `python-dateutil` from the default environment. From a new terminal at the repository root, install [requirements-ibm.txt](requirements-ibm.txt) alone.

```bash
python3.12 -m venv .venv-ibm
source .venv-ibm/bin/activate
python -m pip install -r notebooks/requirements-ibm.txt
python -m jupyterlab notebooks/bases-to-device.ipynb
```

For the [bases-to-device notebook](bases-to-device.ipynb), leave `SEND_TO_QPU = False` for the first run. Section 9 uses an asymmetric probe to test the readout mapping after routing. For an actual job, [configure IBM access](https://quantum.cloud.ibm.com/docs/en/guides/initialize-account) outside the notebook, check your quota and costs, then enable submission and execute that cell **once**. Run the separate result cell in the same session. Restore `False` before saving. Keep the device, job ID, physical layout, shots and counts with the experiment. Keep account credentials private.

## What changes with the number of qubits?

The new variable-width experiment keeps the overlapping tensor factors in [the radial script](../hawkingrad.py#L32-L63) and changes the Fourier grid to $n=2^{q-2}$ points. The resulting matrices have $4n=2^q$ rows. This defines one extension of the example. It changes both the grid and the overlap between momentum terms.

| Logical qubits $q$ | Grid points $n$ | Nonzero Pauli terms | Exact $E_0(K_q)$ | Schmidt rank across the middle cut |
|---:|---:|---:|---:|---:|
| 4 | 4 | 8 | 0.196350 | 1 |
| 5 | 8 | 22 | 0.391338 | 2 |
| 6 | 16 | 64 | 0.784834 | 4 |
| 7 | 32 | 190 | 1.646325 | 4 |
| 8 | 64 | 568 | 3.285342 | 8 |

The four-qubit ground state is a product of single-qubit states. At five qubits the two groups on either side of the cut are entangled. At any fixed width the radius still multiplies the whole operator by a positive scalar, so one variational state can be reused throughout the sweep. The table gives model energies **before** radial scaling. The rows describe different operators.

## Which results come from the archive?

- **[Oscillator](../workingcopyofharmonicosc.ipynb).** `Hmtrx2D` has $16\times16=256$ basis states, which would fit on eight qubits. The saved spectrum comes from `numpy.linalg.eig`. The VQE calls use the 1D operator `Hp` with four Pauli factors. The eight-qubit VQE calculation in the new notebook is a separate experiment.
- **[Radial scan](../hawkingradipytsim.ipynb).** The stored code calls `aer_simulator` and `statevector_simulator`. Slide 13 introduces the four-qubit example and slide 14 names Aer.
- **Hardware provenance.** These records do not establish the number of qubits used in a physical processor job. A saved circuit paired with a backend and job result could establish its logical width. The transpiled layout would also identify the physical qubits. Device capacity alone does not identify either.

[Project overview](../README.md) · [Original contributions and license scope](../README.md#license) · [AGPL-3.0-only](../LICENSE)
