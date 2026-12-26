# Particles and waves in curved space

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · **English** · [Türkçe](README.tr.md)

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 42 notebook and Python pairs](https://github.com/Tihulu/400-Project-METU/tree/main/walkthroughs/) · [Environment](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. The 42 notebooks contain 512 executed code cells. For *Kerr–Newman spectral barriers*, open the [notebook](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/2026/spectral-barriers/Spectral-Barriers.ipynb) or the [Python source](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/2026/spectral-barriers/Spectral-Barriers.py).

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

**When we change the radius, does the particle change its state or only its energy?** In the four-qubit model only the energy scale changes. To see the wavefunction respond to the geometry, the next experiment gives the particle room to move.

With open boundaries, the [Kerr ringdown study](https://tihulu.github.io/400-Project-METU/2026/ringdown/) follows the 220 and 221 modes and compares them with GW250114. [Code and counts](https://github.com/Tihulu/400-Project-METU/tree/main/2026/ringdown/) · [Notebook](https://github.com/Tihulu/400-Project-METU/blob/main/2026/ringdown/Ringdown.ipynb) · [Paper](https://github.com/Tihulu/400-Project-METU/blob/main/2026/ringdown/paper/Ringdown.pdf)

1. [Find the ground energy](https://tihulu.github.io/400-Project-METU/#study). Expand the Hamiltonian into Pauli terms and check 39 VQE fits. [Paper](https://github.com/Tihulu/400-Project-METU/blob/main/study/paper/Ground-State-Energy.pdf) · [Notebook](https://github.com/Tihulu/400-Project-METU/blob/main/study/Ground-State-Energy.ipynb)
2. [Move the shell](https://tihulu.github.io/400-Project-METU/lab/#geometry). Keep the proper distance between two walls fixed and change the region available to the particle.
3. [Compare field modes](2026/). The three cavity experiments on this branch ask how much frequency ratios can tell us about the geometry. [Notebook](2026/PHYS400-2026.ipynb) · [Paper](2026/paper/Matched-Cavities.pdf)

Keeping the particle and adding rotation leads to the [Kerr experiment](https://tihulu.github.io/400-Project-METU/2026/). [All studies](https://tihulu.github.io/400-Project-METU/#studies) · [Papers](https://tihulu.github.io/400-Project-METU/#papers) · [Technical reference](Reference.md)

## License

[AGPL-3.0-only](LICENSE) · [Scope and credits](Reference.md#license)
