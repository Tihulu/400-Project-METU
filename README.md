# Particles and waves in curved space

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · **English** · [Türkçe](README.tr.md)

## Latest study · Circuit costs in Kerr ringdown searches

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
