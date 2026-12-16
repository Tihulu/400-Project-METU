# Particles and waves in curved space

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · **English** · [Türkçe](README.tr.md)

**New results** · [A Two-Qubit Search for Kerr Ringdown Modes](https://tihulu.github.io/400-Project-METU/2026/ringdown/)

After a merger, how fast does the remnant ring? At the reference mass and spin for GW250114, the two modes oscillate at **247.53 and 241.84 Hz**. The first overtone fades about three times as fast as the fundamental. The [two-qubit simulation](https://tihulu.github.io/400-Project-METU/2026/ringdown/#data) uses published LIGO–Virgo–KAGRA estimates for comparison. No detector strain was refitted.

**Can measurements guide the search from start to finish?** [Replay 240 optimizations](https://tihulu.github.io/400-Project-METU/2026/ringdown/#optimizer) with the same initial conditions for each mode. At 1,566,720 simulated shots per run, the three-qubit ancilla method reached 1% relative complex-frequency accuracy in **8/12** searches for 220 and **6/12** for 221. Two-qubit Pauli sampling reached it in **0/12** and **1/12**. Adding a 1% readout error reduced ancilla success to **1/12** and **0/12**. The [complete records](https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown.zip) include failed runs, seeds, circuit parameters and raw counts.

An optimizer can find an accurate root and still follow the wrong mode. [Try the spin step](https://tihulu.github.io/400-Project-METU/2026/ringdown/#tracking) from 0.85 to 0.90, then insert 0.875. The solution changes from 222 to the intended 221.

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/ringdown/) · [Paper](2026/ringdown/paper/Ringdown.pdf) · [Notebook](2026/ringdown/Ringdown.ipynb) · [Code and counts](2026/ringdown/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown.zip)

## From a particle to gravitational waves

In the first experiment, $H(r)=s(r)K$ with $s(r)>0$. Every energy scales together, so the eigenstates and energy ratios cannot reveal how geometry varies across a wavefunction. The next experiments change the spatial model and ask what a measurement could distinguish.

| Experiment | What changes? | Result |
|---|---|---|
| [Particle at fixed radius](#ground-state) | Vary the radius of a four-qubit model. | All 39 fits follow the same energy scaling. |
| [Spherical shell](https://tihulu.github.io/400-Project-METU/lab/#geometry) | Move the walls at fixed proper width. | On 16 grid points, the excess over the flat ground energy falls from 5.70% to 0.10%. |
| [Standing waves](https://tihulu.github.io/400-Project-METU/2026/cavities/) | Match two radial frequency ratios in different geometries. | With known width and 0.03% simulated frequency noise, the dipole distinguishes the two pairs with 91.5% and 73.0% balanced accuracy. |
| [Kerr particle](https://tihulu.github.io/400-Project-METU/2026/) | Reverse the particle’s angular momentum. | Rotation splits the energies. Comparing the full grid with four modes isolates the projection error. |
| [Kerr ringdown](https://tihulu.github.io/400-Project-METU/2026/ringdown/) | Use gravitational waves with ingoing horizon and outgoing infinity conditions. | The 220 and 221 modes have decay times of 4.13 and 1.37 ms at the reference parameters. |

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

[Run the study](study/README.md#run) · [Additional commands](Reference.md#reproduce-the-results) · [Resources](https://tihulu.github.io/400-Project-METU/#resources) · [Technical reference and archive](Reference.md)

## License

[AGPL-3.0-only](LICENSE) applies to the author’s original contributions as described in the [license scope](Reference.md#license). [Credits and third-party terms](Reference.md#third-party-material)
