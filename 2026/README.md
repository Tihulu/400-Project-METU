# What can a spherical cavity tell us about its geometry?

**Çağıl Benibol** · University of Cologne · 2026

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 42 notebook and Python pairs](https://github.com/Tihulu/400-Project-METU/tree/main/walkthroughs/) · [Environment](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. The 42 notebooks contain 512 executed code cells. For *Kerr–Newman spectral barriers*, open the [notebook](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/2026/spectral-barriers/Spectral-Barriers.ipynb) or the [Python source](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/2026/spectral-barriers/Spectral-Barriers.py).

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

**English** · [Türkçe](README.tr.md)

With open boundaries, the [Kerr ringdown study](https://tihulu.github.io/400-Project-METU/2026/ringdown/) follows the 220 and 221 modes and compares them with GW250114. [Code and counts](https://github.com/Tihulu/400-Project-METU/tree/main/2026/ringdown/) · [Notebook](https://github.com/Tihulu/400-Project-METU/blob/main/2026/ringdown/Ringdown.ipynb) · [Paper](https://github.com/Tihulu/400-Project-METU/blob/main/2026/ringdown/paper/Ringdown.pdf)

In the [first experiment](https://tihulu.github.io/400-Project-METU/#study) the radius only sets the energy scale. In the [spherical shell](https://tihulu.github.io/400-Project-METU/lab/#geometry) a particle can spread between two walls. Here we put a scalar field between those walls and compare its mode frequencies.

**[Waves in curved space · Open the interactive lab](https://tihulu.github.io/400-Project-METU/2026/cavities/)**

Move a mirror, build the Hamiltonian from Pauli terms and test which frequencies can distinguish two geometries in a simulated measurement.

[Open the executed notebook](PHYS400-2026.ipynb) · [Read the paper](paper/Matched-Cavities.pdf) · [LaTeX source](paper/Matched-Cavities.tex) · [Results](results/)

A wave trapped between two spherical mirrors forms standing waves at specific frequencies. If we know only their ratios, can we infer where the mirrors are and which geometry lies between them?

The notebook starts with the Klein–Gordon equation, constructs the radial Hamiltonian, expands it in Pauli operators and checks the circuit estimates against independent numerical solutions. Two examples also show where the factor of 1/2 enters the 2022 calculation of a particle’s energy.

For the Turkish edition, open the [Turkish guide](README.tr.md) or go straight to the [Turkish notebook](PHYS400-2026.tr.ipynb).

## Three experiments

| Experiment | What we change | What we find |
|---|---|---|
| A · Schwarzschild | Move the inner wall while holding either the proper width or the optical length fixed. | The second frequency falls furthest below twice the first by 7.527% and 4.650%, respectively, in the two reference scans. |
| B · Position | Find two wall positions with the same second radial ratio. | The third radial ratio separates them, with values of 0.911720 and 0.921512. |
| C · Geometry | Match two radial ratios in Schwarzschild and Damour–Solodukhin exteriors. | At known width, the lowest dipole mode distinguishes the models more reliably than the fourth radial mode. Allowing the width to vary makes the distinction harder. |

In experiment C, the dipole gave 91.5% and 73.0% balanced accuracy for the two matched pairs at a simulated frequency error of about 0.03%. The fourth radial mode gave about 50% in both cases. These results depend on the chosen pairs, width and noise model.

## Run the notebook

We used Python 3.12. On Linux or macOS, run these commands from the `2026` directory.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install jupyterlab
python -m jupyter lab
```

In JupyterLab, open the [English notebook](PHYS400-2026.ipynb) and run its cells in order. Either language edition works independently, with no external data or earlier project files. Both write to the same `results/` and `paper/` directories, replacing the generated CSV files and figures. The paper text retains the values from the default run. Timings depend on the machine, and numerical libraries can affect the final digits.

### What runs on the simulator?

VQE, SSVQE and VQD use two qubits to encode four sine functions. A separate 4–12 qubit grid test checks the Pauli expansion, state preparation and gate counts. We optimize with ideal state vectors, then test final measurements with Qiskit Aer and repeated multinomial sampling.

All published runs used classical simulation. The optional hardware cell is disabled. To use it, you need an IBM Quantum account, a compatible `qiskit-ibm-runtime` installation and a backend available to your account. Check your budget first and keep credentials out of the notebook.

## Read the results

| CSV files | Contents |
|---|---|
| [scan](results/scan.csv), [peaks](results/peaks.csv), [positions](results/positions.csv) | Position scans, peak locations and the two positions with a common second ratio |
| [matched_modes](results/matched_modes.csv), [matched_sweep](results/matched_sweep.csv) | Two reference pairs, 18 matches across nearby parameters, clock ratios and numerical checks |
| [profile_fit](results/profile_fit.csv), [frequency_noise](results/frequency_noise.csv) | Fits with fixed or variable width and model selection with simulated frequency errors |
| [grid_pauli](results/grid_pauli.csv), [embedding](results/embedding.csv) | Pauli term counts, state preparation costs and grid errors |
| [algorithms](results/algorithms.csv), [basis_size](results/basis_size.csv), [gap_bias](results/gap_bias.csv) | Optimization error, sine basis size and the effect of truncation on the difference between models |
| [aer_counts](results/aer_counts.csv), [shot_trials](results/shot_trials.csv) | Counts for 80 circuits under two readout conditions and repeated trials drawn from circuit probabilities |

We report dimensionless frequencies as Mω and lengths in units of M. The `balanced` column gives the mean of the two class accuracies on a scale from 0 to 1. In `frequency_noise.csv` we fit each model's radius. In `shot_trials.csv` the positions are fixed. The two tests answer different questions.

## Build the paper

The two-column paper explains the method in eight steps. Keep the three figures [modes](paper/modes.pdf), [spectrum](paper/spectrum.pdf) and [accuracy](paper/accuracy.pdf) beside the LaTeX source.

```bash
cd paper
tectonic Matched-Cavities.tex
```

You can also run XeLaTeX twice. The source includes the bibliography.

The study uses synthetic data. The modes probe the region between the mirrors. They cannot establish whether a horizon or a wormhole throat lies inside the inner mirror, and they do not measure Hawking radiation.
