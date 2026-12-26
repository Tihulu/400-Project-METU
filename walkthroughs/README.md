# Black holes, lattice gauge theory and quantum algorithms

**Çağıl Benibol** · Department of Physics, University of Cologne, Germany · 2026

[Search all studies](https://tihulu.github.io/400-Project-METU/source-code/) · [Project home](https://tihulu.github.io/400-Project-METU/) · [Source archive](https://github.com/Tihulu/400-Project-METU/archive/refs/heads/main.zip)

This collection contains **42 paired studies and 512 executed code cells**. Each pair has the same Python operations, comments, equations and explanations. The notebook keeps the outputs. The Python file uses `# %%` cell markers and `# %% [markdown]` sections so it works as a script or as a sequence of cells in an editor.

Start with [the four-qubit ground state](study/Ground-State-Energy.ipynb) for the original question. For the Kerr–Newman search, open [Spectral Barriers](2026/spectral-barriers/Spectral-Barriers.ipynb). The latter builds the radial and angular matrices, evaluates the filter, follows the count-based update and checks the conditional cost bound.

[The SU(2) lattice gap · Open plaquette chains](2026/yang-mills-su2/SU2-Walkthrough.ipynb) follows an open $1\times N$ strip at $\eta=1$. The [21-page draft](../2026/yang-mills-su2/SU2-Gap-Note.pdf) gives a positive lower bound $b_N$ for every $x=g_0^2>0$ at each fixed $N$. The 19 steps examine the all-spin estimates $a\Delta_3\ge 3/4$ and $a\Delta_4\ge 1/8$, then compare bounds for longer chains. For every $N$, $a\Delta_N\ge 291x/400$ when $x\ge 10/3$, and $a\Delta_N\ge 1$ when $0<x\le 10^{-6}/N^4$. The bound $b_N$ tends to zero with length. A positive bound independent of both $N$ and $x$ remains unproved. The continuum mass gap is also open.

## Run locally

Keep the entire checkout together. The walkthroughs use the numerical modules, archived counts and reference tables in the other project directories. From the project root, create a Python 3.12 environment.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r walkthroughs/requirements.txt
python walkthroughs/tools/check.py
python -m jupyterlab walkthroughs
```

On Windows use `.venv\Scripts\activate` in Command Prompt. Open any notebook in its own fresh kernel and run it from top to bottom. In the first code cell, most pairs locate the project and set the working directory to the corresponding original study. The small pilot examples and historical reconstructions are self-contained.

To run the same calculation in a terminal, choose the Python file in the same row. The terminal prints results and the notebook displays the saved plots. For reproducible CPU timings and to avoid oversubscribing cores, run with one BLAS and OpenMP thread.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export QISKIT_PARALLEL=FALSE
python walkthroughs/2026/spectral-barriers/Spectral-Barriers.py
python walkthroughs/2026/yang-mills-su2/SU2-Walkthrough.py
```

The tested stack uses Qiskit 2.2.3 and Aer 0.17.2. The exact archived noisy histograms in the ringdown study can change with newer versions. The default paths use local calculations and simulators. No account is needed. The optional hardware example in the basis tutorial is disabled. None of these reruns submitted a hardware job.

## What is reproduced?

- Each tutorial explains the mathematical target and contains executable code and numerical checks. The research modules remain alongside the original data. Use the linked production files to change the full experimental design.
- Full-scale ensembles, strain excerpts and telescope data are read from the archive where specified. The examples distinguish fresh simulations from comparisons or replays of stored measurements. Replaying a seed provides a consistency check and adds no independent experiment.
- Five pilots rerun representative trajectories. Their original production code, data, seeds and logs are included in [the pilot archives](pilots/archives/). The three historical reconstructions use modern offline calculations to explain the earlier experiments and corrections. The historical research snapshots and third-party reference packages in the repository remain unchanged.
- The 2022 and 2026 studies use different physical models. The particle energy, Hawking spectrum and quasinormal-mode frequencies answer different questions. The charged black hole examples use separated equations and simulations. They establish no end-to-end quantum advantage.


## Lattice gauge theory

| Study and calculation | Steps | Notebook | Script |
|---|---:|---|---|
| **The SU(2) lattice gap · Open plaquette chains** · Check the all-coupling gap bounds for three and four plaquettes. Explore which bounds hold for every chain length and where the question remains open. | 19 | [Open](2026/yang-mills-su2/SU2-Walkthrough.ipynb) | [Python](2026/yang-mills-su2/SU2-Walkthrough.py) |

## Black hole ringdown

| Study and calculation | Steps | Notebook | Script |
|---|---:|---|---|
| **Kerr–Newman spectral barriers** · Build both operators, replay a QSP search and check the bounds on weighted contrast. | 20 | [Open](2026/spectral-barriers/Spectral-Barriers.ipynb) | [Python](2026/spectral-barriers/Spectral-Barriers.py) |
| **Kerr ringdown with two and three qubits** · Follow the 220 and 221 branches, compare readouts and replay noisy and adaptive searches. | 42 | [Open](2026/ringdown/Ringdown.ipynb) | [Python](2026/ringdown/Ringdown.py) |
| **Circuit crossover** · Count gates in dense and sparse encoders and test whether a smaller circuit improves recovery. | 15 | [Open](2026/crossover/Crossover.ipynb) | [Python](2026/crossover/Crossover.py) |

## Black hole geometry

| Study and calculation | Steps | Notebook | Script |
|---|---:|---|---|
| **Ground-state energy at fixed radius** · Derive the kinetic matrix and verify the corrected four-qubit energy at 39 radii. | 12 | [Open](study/Ground-State-Energy.ipynb) | [Python](study/Ground-State-Energy.py) |
| **A particle between two walls** · Construct the radial operator, change the wall position and compare with a flat shell. | 19 | [Open](lab/walkthrough.ipynb) | [Python](lab/walkthrough.py) |
| **Shell geometry and radiation** · Trace grid convergence, measured energies and the separate radiation model. | 14 | [Open](lab/extended.ipynb) | [Python](lab/extended.py) |
| **Modes and photon spectra** · Follow how field modes and source parameters affect predicted photon counts. | 9 | [Open](lab/modes.ipynb) | [Python](lab/modes.py) |
| **Where to spend the next shots** · Separate discretization, training and measurement errors in a fixed budget. | 7 | [Open](lab/budget.ipynb) | [Python](lab/budget.py) |
| **Waves in spherical cavities** · Solve for standing waves and compare geometry recovery, VQE, VQD and SSVQE. | 35 | [Open](2026/PHYS400-2026.ipynb) | [Python](2026/PHYS400-2026.py) |
| **A particle in Kerr spacetime** · Resolve rotation and angular momentum effects with a finite box and a four-mode projection. | 25 | [Open](2026/kerr/Kerr-VQE.ipynb) | [Python](2026/kerr/Kerr-VQE.py) |

## Foundations and controls

| Study and calculation | Steps | Notebook | Script |
|---|---:|---|---|
| **The two 2022 programs revisited** · Rebuild the original particle and oscillator calculations with explicit controls. | 12 | [Open](examples/phys400/two-scripts.ipynb) | [Python](examples/phys400/two-scripts.py) |
| **From a change of basis to a circuit** · Transform states, project Pauli terms and check bit order on a simulated processor. | 21 | [Open](notebooks/bases-to-device.ipynb) | [Python](notebooks/bases-to-device.py) |
| **The four-qubit VQE calculation** · Derive the commuting energy scores and compare SLSQP with SPSA. | 20 | [Open](notebooks/VQE.ipynb) | [Python](notebooks/VQE.py) |
| **The missing factor of two** · Test coefficient normalization and the accumulated radius update independently. | 6 | [Open](notebooks/normalization.ipynb) | [Python](notebooks/normalization.py) |
| **Which Hamiltonian is being measured?** · Check the Fourier transform, the original coefficients and the zero-mass control. | 11 | [Open](notebooks/hamiltonian-check.ipynb) | [Python](notebooks/hamiltonian-check.py) |
| **From the action to the Hamiltonian** · Use the spatial metric and lapse, then solve a shell problem in two coordinates. | 9 | [Open](notebooks/hamiltonian.ipynb) | [Python](notebooks/hamiltonian.py) |
| **Five radial energy targets** · Reset the optimizer, compare shot estimates and switch off the source. | 6 | [Open](notebooks/radial-targets.ipynb) | [Python](notebooks/radial-targets.py) |
| **Auditing the original radius scan** · Trace the historical plots through the optimizer, the grid and the scattering extension. | 12 | [Open](notebooks/radius-study.ipynb) | [Python](notebooks/radius-study.py) |
| **Growing the quantum register** · Compare four to eight qubits and examine how the encoding changes the Hamiltonian. | 11 | [Open](notebooks/variable-width.ipynb) | [Python](notebooks/variable-width.py) |
| **Four modes or sixteen positions?** · Project a shell Hamiltonian and diagnose a missing site in sampled subspaces. | 6 | [Open](notebooks/modes.ipynb) | [Python](notebooks/modes.py) |
| **Local and conserved particle energy** · Compare free fall and static preparations, then simulate a redshift measurement. | 8 | [Open](notebooks/particle.ipynb) | [Python](notebooks/particle.py) |
| **From a web experiment to Qiskit** · Decode two experiment settings and verify energies, occupations and shot errors. | 5 | [Open](notebooks/quantum-bridge.ipynb) | [Python](notebooks/quantum-bridge.py) |

## Hawking radiation and observations

| Study and calculation | Steps | Notebook | Script |
|---|---:|---|---|
| **Scattering a wave packet** · Propagate a localized packet and track how much crosses the potential barrier. | 9 | [Open](notebooks/wave-packet.ipynb) | [Python](notebooks/wave-packet.py) |
| **Thermal ratios from the horizon** · Relate the near-horizon calculation to the outgoing occupation and flux. | 7 | [Open](notebooks/horizon-qft.ipynb) | [Python](notebooks/horizon-qft.py) |
| **Thermal mode preparation** · Construct a finite bosonic mode and compare the six-qubit preparation with its thermal target. | 11 | [Open](notebooks/hawking-vqe.ipynb) | [Python](notebooks/hawking-vqe.py) |
| **Optimizers at fixed shot budget** · Separate the shots used to train the state from the independent final readout. | 9 | [Open](notebooks/thermal-optimizers.ipynb) | [Python](notebooks/thermal-optimizers.py) |
| **Pair creation from the vacuum** · Simulate a truncated two-mode squeezed state and check the reduced distribution. | 9 | [Open](notebooks/squeezing.ipynb) | [Python](notebooks/squeezing.py) |
| **How sampling affects the spectrum** · Track measurement noise, readout bias and the resulting change in band power. | 9 | [Open](notebooks/measurements.ipynb) | [Python](notebooks/measurements.py) |
| **Photon peak training and readout** · Fit the circuit at the photon peak and compare with a direct preparation. | 11 | [Open](further/peak_vqe.ipynb) | [Python](further/peak_vqe.py) |
| **Gamma rays from primordial black holes** · Compare the predicted flux and published telescope bands under explicit source assumptions. | 9 | [Open](notebooks/sky.ipynb) | [Python](notebooks/sky.py) |
| **A multiwavelength observatory** · Locate the photon peak, choose an observing band and compare population constraints. | 11 | [Open](notebooks/observatory.ipynb) | [Python](notebooks/observatory.py) |
| **Stellar black holes** · Translate a stellar mass into a temperature, characteristic energy and observing scale. | 13 | [Open](notebooks/stellar.ipynb) | [Python](notebooks/stellar.py) |
| **Source and instrument bands** · Compare the Hawking scale with measured source bands and their physical origins. | 6 | [Open](notebooks/source-bands.ipynb) | [Python](notebooks/source-bands.py) |

## Numerical pilots

| Study and calculation | Steps | Notebook | Script |
|---|---:|---|---|
| **Reducing a Kerr search** · Separate the cost of classical preprocessing from the remaining measurement problem. | 9 | [Open](pilots/Kerr-Advantage.ipynb) | [Python](pilots/Kerr-Advantage.py) |
| **Coupled perturbations** · Test a two-field recurrence with a classical Schur complement and sampled readout. | 8 | [Open](pilots/Coupled-QNM.ipynb) | [Python](pilots/Coupled-QNM.py) |
| **Complex residuals and Kerr–Newman modes** · Measure residual quadratures and check the separated equations. | 10 | [Open](pilots/Phase-and-Kerr-Newman.ipynb) | [Python](pilots/Phase-and-Kerr-Newman.py) |
| **Searching without the Schur step** · Use measured filter probabilities to update the frequency and angular parameter. | 8 | [Open](pilots/Kerr-Newman-Schur-Free.ipynb) | [Python](pilots/Kerr-Newman-Schur-Free.py) |
| **Filter choices and gate costs** · Compare signal processing, clock and rational filters under explicit cost assumptions. | 9 | [Open](pilots/Kerr-Newman-Filters.ipynb) | [Python](pilots/Kerr-Newman-Filters.py) |

## Historical reconstructions

| Study and calculation | Steps | Notebook | Script |
|---|---:|---|---|
| **Harmonic oscillator calibration** · Reconstruct the calibration in a finite basis and inspect the truncation error. | 7 | [Open](history/workingcopyofharmonicosc.ipynb) | [Python](history/workingcopyofharmonicosc.py) |
| **Reconstructing Pauli coefficients** · Derive the operator expansion from traces and check the reconstructed matrix. | 6 | [Open](history/Qiskit-Pauli_decomposing.ipynb) | [Python](history/Qiskit-Pauli_decomposing.py) |
| **The original simulation revisited** · Revisit the legacy calculation offline and compare the old update with its corrected form. | 7 | [Open](history/hawkingradipytsim.ipynb) | [Python](history/hawkingradipytsim.py) |

## Maintain the pairs

The Python files are the editable sources for this edition. Changing the code in only one file will cause the parity test to fail. The build tool creates and runs a new notebook using an in-process Jupyter kernel. The second command checks the catalogue, all local lesson links, exact code and Markdown parity, execution order, exceptions, comments and pilot archive integrity.

```sh
python walkthroughs/tools/build.py notebooks/particle.py
python walkthroughs/tools/check.py
```

Pass several relative script paths to rebuild multiple studies in isolated interpreters. Start a new code section with `# %%` after a mathematical explanation. The preceding `# %% [markdown]` block becomes a rendered text cell. Update [the catalogue](catalog.json) if a new section changes the number of steps. Rebuild the website index from a repository checkout with `python web/source/build-code-index.py`.

This annotated edition adds explanatory comments, numerical checks, local execution paths and script equivalents. Original contributions follow the [project licence](../LICENSE) and [scope of attribution](../Reference.md#license). Historical data, observations and third-party materials retain their own terms.
