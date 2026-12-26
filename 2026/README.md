# Particles and waves in curved space · 2026

**Çağıl Benibol** · University of Cologne

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 42 notebook and Python pairs](../walkthroughs/) · [Environment](../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. The 42 notebooks contain 512 executed code cells. For *Kerr–Newman spectral barriers*, open the [notebook](../walkthroughs/2026/spectral-barriers/Spectral-Barriers.ipynb) or the [Python source](../walkthroughs/2026/spectral-barriers/Spectral-Barriers.py).

## Latest study · The SU(2) lattice gap · Open plaquette chains

**[Explore the chain](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/index.html)** · [Working draft (21-page PDF)](yang-mills-su2/SU2-Gap-Note.pdf) · [Executed notebook (19 steps)](yang-mills-su2/SU2-Walkthrough.ipynb) · [Python](yang-mills-su2/SU2-Walkthrough.py) · [Code and data](yang-mills-su2/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/yang-mills-su2.zip)

**Can one positive lower bound hold for every chain length and coupling?** We study an open $1\times N$ strip at $\eta=1$ with all link spins included. For each fixed $N$ we obtain $a\Delta_N\ge b_N>0$ for every $x=g_0^2>0$. The bound $b_N$ tends to zero as the chain grows. For three and four plaquettes we obtain stronger bounds of $a\Delta_3\ge 3/4$ and $a\Delta_4\ge 1/8$ at every coupling.

For every $N$ we obtain $a\Delta_N\ge 291x/400$ when $x\ge 10/3$. At weak coupling, $a\Delta_N\ge 1$ on the shrinking interval $0<x\le 10^{-6}/N^4$. A positive lower bound independent of both $N$ and $x$ remains unproved. The continuum mass gap also remains open.

## What limits a quantum search for Kerr–Newman modes?

**[Explore the two mode families](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/)** · [Read the paper](spectral-barriers/Spectral-Barriers.pdf) · [Replay a search](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/#replay) · [Executed notebook](spectral-barriers/Spectral-Barriers.ipynb) · [Code and data](spectral-barriers/) · [Download ZIP](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/Spectral-Barriers.zip)

Changing radial coordinates can make a small singular value easier to resolve while moving the prepared quantum state away from its singular vector. We tested this trade-off in **2,880 simulated searches** for the frequency and angular separation constant of a charged, rotating black hole.

On six held-out spins, choosing the radial method by mode family reduced mean logical CNOTs by **31.82%**. The gravity-led branch lost 15 hits at 1% tolerance. The electromagnetic-led branch gained 27. The pooled change from 524/576 to 536/576 remains uncertain. At 0.1% tolerance, hits rose from 74 to 142. A classical banded solver reached both targets in all 12 configurations. **No quantum advantage was established.**

[Conditional bounds and assumptions](spectral-barriers/PROOFS.md) · [Comparison with earlier work](spectral-barriers/RELATED-WORK.md) · [Statistical checks](spectral-barriers/VALIDATION.md) · [Research log](research-notes/2026-12-17/)

## Circuit costs in Kerr ringdown searches

Can a larger register beat the classical continued fraction? We compare dense SVD readout with a tridiagonal block encoding across 4–64 retained radial amplitudes. The sparse circuit first uses fewer CNOTs at 32 rows (248 versus 455), and at 64 rows uses **464 versus 1,847**, a 74.9% reduction. These counts exclude state preparation and routing. The two encoders use one and two flag qubits respectively.

At fixed radial cutoff N = 192 and a common budget of 1,566,720 simulated shots per search, recovery within 1% becomes less reliable as the register grows. The study contains **864 primary searches, 96 exploratory radius trials and 480 full finite-matrix searches** using ideal binomial counts, alongside 20 separately compiled Qiskit Aer measurement checks. The warmed scalar solver takes about 1 ms for either target mode. The gate-count crossover offers a practical circuit-design result. No end-to-end quantum advantage or hardware result is established.

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/crossover/) · [Paper](crossover/paper/Crossover.pdf) · [Executed notebook](crossover/Crossover.ipynb) · [Code and all results](crossover/) · [Complete ZIP](https://tihulu.github.io/400-Project-METU/2026/crossover/Kerr-Crossover.zip)

**English** · [Türkçe](README.tr.md) · [Home](../README.md)

In the [first model](../study/README.md), the radius only sets the energy scale. In the [spherical shell](../lab/README.md), the particle can move between two walls. We first keep the walls. Replace the particle with a field and ask which waves reveal the geometry. Keep the particle and ask how a rotating source changes its energy.

| Study | Interactive guide | Notebook | Paper |
|---|---|---|---|
| [Kerr ringdown](ringdown/) | [GW250114](https://tihulu.github.io/400-Project-METU/2026/ringdown/) | [220 / 221](ringdown/Ringdown.ipynb) | [PDF](ringdown/paper/Ringdown.pdf) |
| Spherical cavities | [Waves in curved space](https://tihulu.github.io/400-Project-METU/2026/cavities/) | [Frequency ratios](PHYS400-2026.ipynb) | [PDF](paper/Matched-Cavities.pdf) |
| [Kerr spacetime](kerr/) | [A particle near a rotating black hole](https://tihulu.github.io/400-Project-METU/2026/) | [Kerr VQE](kerr/Kerr-VQE.ipynb) | [PDF](kerr/paper/Kerr-VQE.pdf) |

## A Two-Qubit Search for Kerr Ringdown Modes

**Can we use fewer gates and make better use of each measurement?** [Explore the new experiment](https://tihulu.github.io/400-Project-METU/2026/ringdown/#adaptive-search). We cut the five-qubit circuit from **26 to 15 CNOT gates** and tested a rule that reallocates shots using previous counts. The comparison covers 320 Qiskit Aer searches and 40 exploratory controls. Each run used 1,566,720 simulated measurements.

With 1% readout flips and ideal gates, the dense search found the fundamental in **16/20** adaptive runs and **6/20** uniform runs. With a depolarizing mixing weight of 0.001 per CNOT, the shorter adaptive circuit found the fundamental in **5/20** trials and the first overtone in **2/20**. At this noise setting the adaptive rule gave about 21% lower geometric mean complex error than uniform sampling across both modes and circuits. This exploratory comparison includes failed runs. Most of the estimated reduction in local update variance came from classical QR scaling. A classical SVD constructs the shorter circuit. We saw no evidence of quantum advantage.

[Results and uncertainty](ringdown/ALLOCATION.md) · [Circuit derivation](ringdown/gates/COMPACT.md) · [Recorded measurements](ringdown/allocation/) · [Shot schedules](ringdown/allocation/schedule.csv)

**Do extra qubits help when gates make errors?** [Explore the 480 compiled Kerr searches](https://tihulu.github.io/400-Project-METU/2026/ringdown/#gate-search). We gave a three-qubit ancilla circuit and a five-qubit majority vote the same measurement budget. At 1% readout error with ideal gates, the vote found the fundamental in 6 of 20 trials, compared with 1 of 20 for a single bit. At a mixing weight of 0.001 per controlled-X gate, both circuits recorded 4 hits for the fundamental and 1 for the overtone. Each setting uses 20 independent Qiskit Aer simulations. The controlled-X noise is a model assumption. No hardware runs or quantum advantage are claimed.

[Results and uncertainty](ringdown/GATE_RUNS.md) · [First-step shot budget](https://tihulu.github.io/400-Project-METU/2026/ringdown/#probe-followup) · [Raw counts](ringdown/gate_runs/) · [OpenQASM workflow](ringdown/gates/HANDOFF.md)

**What can we recover from a fading signal?** [Explore the Hanford and Livingston recordings](https://tihulu.github.io/400-Project-METU/2026/ringdown/#strain) of GW250114 and GW150914. For GW250114 a [single damped sinusoid](https://tihulu.github.io/400-Project-METU/2026/ringdown/#profile-view) fitted to a 31.25 ms window gives **248 Hz and 4.76 ms** at a nominal delay of 3.54 ms after the peak. Move the start time to see how much the result changes. This exploratory classical fit uses public GWOSC strain.

**Can measured qubits find the same Kerr modes?** [Compare the 480 ideal-gate runs](https://tihulu.github.io/400-Project-METU/2026/ringdown/#replication) with the [first 240 runs](https://tihulu.github.io/400-Project-METU/2026/ringdown/#optimizer). At a fixed mass and spin, the two Kerr frequencies are 247.53 and 241.84 Hz. With 1,566,720 shots per run, the three-qubit search finished within 1% of the complex frequency in **32/48** fundamental and **28/48** overtone trials. Removing classical QR scaling gave **0/48** for each mode under the same settings. With 1% readout errors, a five-qubit vote partially restored performance. A direct classical solver remained faster than our simulated algorithms.

An optimizer can find an accurate root and still follow the wrong mode. [Try the spin step](https://tihulu.github.io/400-Project-METU/2026/ringdown/#tracking) from 0.85 to 0.90, then insert 0.875. The solution changes from 222 to the intended 221.

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/ringdown/) · [Paper](ringdown/paper/Ringdown.pdf) · [Notebook](ringdown/Ringdown.ipynb) · [Code and counts](ringdown/) · [Portable ZIP](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/2026/ringdown/Kerr-Ringdown.zip)

## Kerr spacetime

**[Explore the Kerr experiment](https://tihulu.github.io/400-Project-METU/2026/)** · [Türkçe](https://tihulu.github.io/400-Project-METU/2026/tr.html)

How much energy does a confined particle gain when I reverse its angular momentum near a rotating black hole? The [Kerr study](kerr/) follows a state from the metric to an actual bit-count table from a Qiskit Aer simulation.

- [Executed notebook](kerr/Kerr-VQE.ipynb) · [Türkçe defter](kerr/Kerr-VQE.tr.ipynb)
- [Paper](kerr/paper/Kerr-VQE.pdf) · [LaTeX source](kerr/paper/Kerr-VQE.tex)
- [Simulation data](kerr/kerr-results/) · [Interactive guide source](../web/2026/)

## What can a spherical cavity tell us about its geometry?

**[Waves in curved space · Open the interactive lab](https://tihulu.github.io/400-Project-METU/2026/cavities/)**

Move a mirror, build the Hamiltonian from Pauli terms and test which frequencies can distinguish two geometries in a simulated measurement.

[Open the executed notebook](PHYS400-2026.ipynb) · [Read the paper](paper/Matched-Cavities.pdf) · [LaTeX source](paper/Matched-Cavities.tex) · [Results](results/)

A wave trapped between two spherical mirrors forms standing waves at specific frequencies. If we know only their ratios, can we infer where the mirrors are and which geometry lies between them?

The notebook starts with the Klein–Gordon equation, constructs the radial Hamiltonian, expands it in Pauli operators and checks the circuit estimates against independent numerical solutions. Two examples also show where the factor of 1/2 enters the 2022 calculation of a particle’s energy.

For the Turkish edition, open the [Turkish guide](README.tr.md) or go straight to the [Turkish notebook](PHYS400-2026.tr.ipynb).

### Three experiments

| Experiment | What we change | What we find |
|---|---|---|
| A · Schwarzschild | Move the inner wall while holding either the proper width or the optical length fixed. | The second frequency falls furthest below twice the first by 7.527% and 4.650%, respectively, in the two reference scans. |
| B · Position | Find two wall positions with the same second radial ratio. | The third radial ratio separates them, with values of 0.911720 and 0.921512. |
| C · Geometry | Match two radial ratios in Schwarzschild and Damour–Solodukhin exteriors. | At known width, the lowest dipole mode distinguishes the models more reliably than the fourth radial mode. Allowing the width to vary makes the distinction harder. |

In experiment C, the dipole gave 91.5% and 73.0% balanced accuracy for the two matched pairs at a simulated frequency error of about 0.03%. The fourth radial mode gave about 50% in both cases. These results depend on the chosen pairs, width and noise model.

### Run the notebook

We used Python 3.12. On Linux or macOS, run these commands from the `2026` directory.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install jupyterlab
python -m jupyter lab
```

In JupyterLab, open the [English notebook](PHYS400-2026.ipynb) and run its cells in order. Either language edition works independently, with no external data or earlier project files. Both write to the same `results/` and `paper/` directories, replacing the generated CSV files and figures. The paper text retains the values from the default run. Timings depend on the machine, and numerical libraries can affect the final digits.

#### What runs on the simulator?

VQE, SSVQE and VQD use two qubits to encode four sine functions. A separate 4–12 qubit grid test checks the Pauli expansion, state preparation and gate counts. We optimize with ideal state vectors, then test final measurements with Qiskit Aer and repeated multinomial sampling.

All published runs used classical simulation. The optional hardware cell is disabled. To use it, you need an IBM Quantum account, a compatible `qiskit-ibm-runtime` installation and a backend available to your account. Check your budget first and keep credentials out of the notebook.

### Read the results

| CSV files | Contents |
|---|---|
| [scan](results/scan.csv), [peaks](results/peaks.csv), [positions](results/positions.csv) | Position scans, peak locations and the two positions with a common second ratio |
| [matched_modes](results/matched_modes.csv), [matched_sweep](results/matched_sweep.csv) | Two reference pairs, 18 matches across nearby parameters, clock ratios and numerical checks |
| [profile_fit](results/profile_fit.csv), [frequency_noise](results/frequency_noise.csv) | Fits with fixed or variable width and model selection with simulated frequency errors |
| [grid_pauli](results/grid_pauli.csv), [embedding](results/embedding.csv) | Pauli term counts, state preparation costs and grid errors |
| [algorithms](results/algorithms.csv), [basis_size](results/basis_size.csv), [gap_bias](results/gap_bias.csv) | Optimization error, sine basis size and the effect of truncation on the difference between models |
| [aer_counts](results/aer_counts.csv), [shot_trials](results/shot_trials.csv) | Counts for 80 circuits under two readout conditions and repeated trials drawn from circuit probabilities |

We report dimensionless frequencies as Mω and lengths in units of M. The `balanced` column gives the mean of the two class accuracies on a scale from 0 to 1. In `frequency_noise.csv` we fit each model's radius. In `shot_trials.csv` the positions are fixed. The two tests answer different questions.

### Build the paper

The two-column paper explains the method in eight steps. Keep the three figures [modes](paper/modes.pdf), [spectrum](paper/spectrum.pdf) and [accuracy](paper/accuracy.pdf) beside the LaTeX source.

```bash
cd paper
tectonic Matched-Cavities.tex
```

You can also run XeLaTeX twice. The source includes the bibliography.

The study uses synthetic data. The modes probe the region between the mirrors. They cannot establish whether a horizon or a wormhole throat lies inside the inner mirror, and they do not measure Hawking radiation.
