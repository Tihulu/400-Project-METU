# Particles and waves in curved space

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · **English** · [Türkçe](README.tr.md)

[10 interactive studies](https://tihulu.github.io/400-Project-METU/#contents) · [8 papers and companion sites](https://tihulu.github.io/400-Project-METU/#papers) · [Corrected VQE](https://tihulu.github.io/400-Project-METU/#study) · [Search all 42 studies](https://tihulu.github.io/400-Project-METU/#all-studies)

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 42 notebook and Python pairs](walkthroughs/) · [Environment](walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. The 42 notebooks contain 512 executed code cells. For *Kerr–Newman spectral barriers*, open the [notebook](walkthroughs/2026/spectral-barriers/Spectral-Barriers.ipynb) or the [Python source](walkthroughs/2026/spectral-barriers/Spectral-Barriers.py).

## Latest study · The SU(2) lattice gap · Open plaquette chains

**[Explore the chain](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/index.html)** · [Working draft (21-page PDF)](2026/yang-mills-su2/SU2-Gap-Note.pdf) · [Executed notebook (19 steps)](2026/yang-mills-su2/SU2-Walkthrough.ipynb) · [Python](2026/yang-mills-su2/SU2-Walkthrough.py) · [Code and data](2026/yang-mills-su2/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/yang-mills-su2.zip)

**Can one positive lower bound hold for every chain length and coupling?** We study an open $1\times N$ strip at $\eta=1$ with all link spins included. For each fixed $N$ we obtain $a\Delta_N\ge b_N>0$ for every $x=g_0^2>0$. The bound $b_N$ tends to zero as the chain grows. For three and four plaquettes we obtain stronger bounds of $a\Delta_3\ge 3/4$ and $a\Delta_4\ge 1/8$ at every coupling.

For every $N$ we obtain $a\Delta_N\ge 291x/400$ when $x\ge 10/3$. At weak coupling, $a\Delta_N\ge 1$ on the shrinking interval $0<x\le 10^{-6}/N^4$. A positive lower bound independent of both $N$ and $x$ remains unproved. The continuum mass gap also remains open.

## What limits a quantum search for Kerr–Newman modes?

**[Explore the two mode families](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/)** · [Read the paper](2026/spectral-barriers/Spectral-Barriers.pdf) · [Replay a search](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/#replay) · [Executed notebook](2026/spectral-barriers/Spectral-Barriers.ipynb) · [Code and data](2026/spectral-barriers/) · [Download ZIP](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/Spectral-Barriers.zip)

Changing radial coordinates can make a small singular value easier to resolve while moving the prepared quantum state away from its singular vector. We tested this trade-off in **2,880 simulated searches** for the frequency and angular separation constant of a charged, rotating black hole.

On six held-out spins, choosing the radial method by mode family reduced mean logical CNOTs by **31.82%**. The gravity-led branch lost 15 hits at 1% tolerance. The electromagnetic-led branch gained 27. The pooled change from 524/576 to 536/576 remains uncertain. At 0.1% tolerance, hits rose from 74 to 142. A classical banded solver reached both targets in all 12 configurations. **No quantum advantage was established.**

[Conditional bounds and assumptions](2026/spectral-barriers/PROOFS.md) · [Comparison with earlier work](2026/spectral-barriers/RELATED-WORK.md) · [Statistical checks](2026/spectral-barriers/VALIDATION.md) · [Research log](2026/research-notes/2026-12-17/)

## Circuit costs in Kerr ringdown searches

Can a larger register beat the classical continued fraction? We compare dense SVD readout with a tridiagonal block encoding across 4–64 retained radial amplitudes. The sparse circuit first uses fewer CNOTs at 32 rows (248 versus 455), and at 64 rows uses **464 versus 1,847**, a 74.9% reduction. These counts exclude state preparation and routing. The two encoders use one and two flag qubits respectively.

At fixed radial cutoff N = 192 and a common budget of 1,566,720 simulated shots per search, recovery within 1% becomes less reliable as the register grows. The study contains **864 primary searches, 96 exploratory radius trials and 480 full finite-matrix searches** using ideal binomial counts, alongside 20 separately compiled Qiskit Aer measurement checks. The warmed scalar solver takes about 1 ms for either target mode. The gate-count crossover offers a practical circuit-design result. No end-to-end quantum advantage or hardware result is established.

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/crossover/) · [Paper](2026/crossover/paper/Crossover.pdf) · [Executed notebook](2026/crossover/Crossover.ipynb) · [Code and all results](2026/crossover/) · [Complete ZIP](https://tihulu.github.io/400-Project-METU/2026/crossover/Kerr-Crossover.zip)

**New results** · [A Two-Qubit Search for Kerr Ringdown Modes](https://tihulu.github.io/400-Project-METU/2026/ringdown/)

**Can we use fewer gates and make better use of each measurement?** [Explore the new experiment](https://tihulu.github.io/400-Project-METU/2026/ringdown/#adaptive-search). We cut the five-qubit circuit from **26 to 15 CNOT gates** and tested a rule that reallocates shots using previous counts. The comparison covers 320 Qiskit Aer searches and 40 exploratory controls. Each run used 1,566,720 simulated measurements.

With 1% readout flips and ideal gates, the dense search found the fundamental in **16/20** adaptive runs and **6/20** uniform runs. With a depolarizing mixing weight of 0.001 per CNOT, the shorter adaptive circuit found the fundamental in **5/20** trials and the first overtone in **2/20**. At this noise setting the adaptive rule gave about 21% lower geometric mean complex error than uniform sampling across both modes and circuits. This exploratory comparison includes failed runs. Most of the estimated reduction in local update variance came from classical QR scaling. A classical SVD constructs the shorter circuit. We saw no evidence of quantum advantage.

[Results and uncertainty](2026/ringdown/ALLOCATION.md) · [Circuit derivation](2026/ringdown/gates/COMPACT.md) · [Recorded measurements](2026/ringdown/allocation/) · [Shot schedules](2026/ringdown/allocation/schedule.csv)

**Do extra qubits help when gates make errors?** [Explore the 480 compiled Kerr searches](https://tihulu.github.io/400-Project-METU/2026/ringdown/#gate-search). We gave a three-qubit ancilla circuit and a five-qubit majority vote the same measurement budget. At 1% readout error with ideal gates, the vote found the fundamental in 6 of 20 trials, compared with 1 of 20 for a single bit. At a mixing weight of 0.001 per controlled-X gate, both circuits recorded 4 hits for the fundamental and 1 for the overtone. Each setting uses 20 independent Qiskit Aer simulations. The controlled-X noise is a model assumption. No hardware runs or quantum advantage are claimed.

[Results and uncertainty](2026/ringdown/GATE_RUNS.md) · [First-step shot budget](https://tihulu.github.io/400-Project-METU/2026/ringdown/#probe-followup) · [Raw counts](2026/ringdown/gate_runs/) · [OpenQASM workflow](2026/ringdown/gates/HANDOFF.md)

**What can we recover from a fading signal?** [Explore the Hanford and Livingston recordings](https://tihulu.github.io/400-Project-METU/2026/ringdown/#strain) of GW250114 and GW150914. For GW250114 a [single damped sinusoid](https://tihulu.github.io/400-Project-METU/2026/ringdown/#profile-view) fitted to a 31.25 ms window gives **248 Hz and 4.76 ms** at a nominal delay of 3.54 ms after the peak. Move the start time to see how much the result changes. This exploratory classical fit uses public GWOSC strain.

**Can measured qubits find the same Kerr modes?** [Compare the 480 ideal-gate runs](https://tihulu.github.io/400-Project-METU/2026/ringdown/#replication) with the [first 240 runs](https://tihulu.github.io/400-Project-METU/2026/ringdown/#optimizer). At a fixed mass and spin, the two Kerr frequencies are 247.53 and 241.84 Hz. With 1,566,720 shots per run, the three-qubit search finished within 1% of the complex frequency in **32/48** fundamental and **28/48** overtone trials. Removing classical QR scaling gave **0/48** for each mode under the same settings. With 1% readout errors, a five-qubit vote partially restored performance. A direct classical solver remained faster than our simulated algorithms.

An optimizer can find an accurate root and still follow the wrong mode. [Try the spin step](https://tihulu.github.io/400-Project-METU/2026/ringdown/#tracking) from 0.85 to 0.90, then insert 0.875. The solution changes from 222 to the intended 221.

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/ringdown/) · [Paper](2026/ringdown/paper/Ringdown.pdf) · [Notebook](2026/ringdown/Ringdown.ipynb) · [Code and counts](2026/ringdown/) · [Portable ZIP](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/2026/ringdown/Kerr-Ringdown.zip)

## From a particle to gravitational waves

In the first experiment, $H(r)=s(r)K$ with $s(r)>0$. Every energy scales together, so the eigenstates and energy ratios cannot reveal how geometry varies across a wavefunction. The next experiments change the spatial model and ask what a measurement could distinguish.

| Experiment | What changes? | Result |
|---|---|---|
| [Particle at fixed radius](#ground-state) | Vary the radius of a four-qubit model. | All 39 fits follow the same energy scaling. |
| [Spherical shell](https://tihulu.github.io/400-Project-METU/lab/#geometry) | Move the walls at fixed proper width. | On 16 grid points, the excess over the flat ground energy falls from 5.70% to 0.10%. |
| [Standing waves](https://tihulu.github.io/400-Project-METU/2026/cavities/) | Match two radial frequency ratios in different geometries. | With known width and 0.03% simulated frequency noise, the dipole distinguishes the two pairs with 91.5% and 73.0% balanced accuracy. |
| [Kerr particle](https://tihulu.github.io/400-Project-METU/2026/) | Reverse the particle’s angular momentum. | Rotation splits the energies. Comparing the full grid with four modes isolates the projection error. |
| [Kerr ringdown](https://tihulu.github.io/400-Project-METU/2026/ringdown/) | Use gravitational waves with ingoing horizon and outgoing infinity conditions. | The 220 and 221 modes have decay times of 4.13 and 1.37 ms at the reference parameters. |
| [Circuit crossover](https://tihulu.github.io/400-Project-METU/2026/crossover/) | Increase the number of Kerr recurrence coefficients. | The sparse encoder first uses fewer CNOTs at 32 rows. |
| [Kerr–Newman modes](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/) | Change radial coordinates and filter schedules for a charged black hole. | A lower gate cost can come with fewer successful gravity-led searches. |

<a id="ground-state"></a>

## Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry

**When we change the radius, does the ground state of a test particle change, or only its energy?**

In this four-qubit model, the ground state stays the same. A smaller radius increases the positive factor that multiplies the entire Hamiltonian, raising the energy. Sharing qubits between momentum components explains why the minimum is above zero.

**[Explore the radius scan](https://tihulu.github.io/400-Project-METU/#study)** · [Read the paper (PDF)](study/paper/Ground-State-Energy.pdf) · [Open the notebook](study/Ground-State-Energy.ipynb)

## From the Hamiltonian to the ground state

1. **Build the particle model.** Each of three momentum components uses two qubits. Adjacent pairs share a qubit, so four qubits hold all three components. Half the sum of the squared momenta gives the kinetic energy operator $K$.
2. **Choose a radius.** For source mass $M$ and radius $r$, the model uses $H=sK$ with $s=\frac{1}{2}(1+M/(2r))^{1/4}$. The fourth root is an assumption of this model.
3. **Translate the matrix into qubit measurements.** A weighted sum of eight Pauli terms built from the identity and $X$ reproduces $K$. Two neighbouring pairs cannot both have zero energy because they require opposite signs on the shared qubit. The ground energy is $E_0=s\pi/16$.
4. **Test the prediction.** At each of 39 radii we minimize the energy of a simulated circuit with a variational quantum eigensolver (VQE). We compare each result with the smallest eigenvalue of the same matrix.

At $M=5$ and $r=1$, the ground energy is **0.134281723** in model units. Across the [39 noiseless simulations](further/PHYS400-39-radius.csv), the largest absolute difference was $4.59\times10^{-13}$.

[Compare the studies](https://tihulu.github.io/400-Project-METU/#studies) · [Read all papers](https://tihulu.github.io/400-Project-METU/#papers)

## Measurements and radiation

[Plan a measurement](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) to see how a limited number of circuit runs affects precision. [Hawking radiation](notebooks/hawking-vqe.ipynb) requires a separate field calculation. The [observatory](https://tihulu.github.io/400-Project-METU/observatory/#source-bands) compares predicted peaks with telescope bands.

## Reproduce the results

[Run the study](study/README.md#run) · [Additional commands](Reference.md#reproduce-the-results) · [Resources](https://tihulu.github.io/400-Project-METU/#resources) · [Technical reference and archive](Reference.md) · [2022 archive](https://tihulu.github.io/400-Project-METU/#origins)

## License

[AGPL-3.0-only](LICENSE) applies to the author’s original contributions as described in the [license scope](Reference.md#license). [Credits and third-party terms](Reference.md#third-party-material)
