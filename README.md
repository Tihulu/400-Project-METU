# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · **English** · [Türkçe](README.tr.md)

**When we change the radius, does the ground state of a test particle change, or only its energy?**

In this four-qubit model, the ground state stays the same. A smaller radius increases the positive factor that multiplies the entire Hamiltonian, raising the energy. Sharing qubits between momentum components explains why the minimum is above zero.

**[Explore the radius scan](https://tihulu.github.io/400-Project-METU/#study)** · [Read the paper (PDF)](study/paper/Ground-State-Energy.pdf) · [Open the notebook](study/Ground-State-Energy.ipynb)

## From the Hamiltonian to the ground state

1. **Build the particle model.** Each of three momentum components uses two qubits. Adjacent pairs share a qubit, so four qubits hold all three components. Half the sum of the squared momenta gives the kinetic energy operator $K$.
2. **Choose a radius.** For source mass $M$ and radius $r$, the model uses $H=sK$ with $s=\frac{1}{2}(1+M/(2r))^{1/4}$. The fourth root is an assumption of this model.
3. **Translate the matrix into qubit measurements.** A weighted sum of eight Pauli terms built from the identity and $X$ reproduces $K$. Two neighbouring pairs cannot both have zero energy because they require opposite signs on the shared qubit. The ground energy is $E_0=s\pi/16$.
4. **Test the prediction.** At each of 39 radii we minimize the energy of a simulated circuit with a variational quantum eigensolver (VQE). We compare each result with the smallest eigenvalue of the same matrix.

At $M=5$ and $r=1$, the ground energy is **0.134281723** in model units. Across the [39 noiseless simulations](further/PHYS400-39-radius.csv), the largest absolute difference was $4.59\times10^{-13}$.

## What changes when the particle can move?

In the scan, the radius is a fixed input at each point. In the [spherical shell](https://tihulu.github.io/400-Project-METU/lab/#geometry), the particle can move between two walls. Move both walls while keeping their proper separation fixed. How does the ground energy respond?

Two variations on this experiment let us test how much we can learn about the geometry.

- **[Waves in curved space](https://tihulu.github.io/400-Project-METU/2026/cavities/)** — Replace the particle with a field. If two cavities give the same frequency ratios for some modes, which other mode tells them apart?
- **[Rotation in Kerr spacetime](https://tihulu.github.io/400-Project-METU/2026/)** — Consider a particle near a rotating source. What happens to the energy when the particle’s angular momentum reverses?

[Compare the studies](https://tihulu.github.io/400-Project-METU/#studies) · [Read all papers](https://tihulu.github.io/400-Project-METU/#papers)

## Measurements and radiation

[Plan a measurement](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) to see how a limited number of circuit runs affects precision. [Hawking radiation](notebooks/hawking-vqe.ipynb) requires a separate field calculation. The [observatory](https://tihulu.github.io/400-Project-METU/observatory/#source-bands) compares predicted peaks with telescope bands.

## Reproduce the results

[Run the study](study/README.md#run) · [Additional commands](Reference.md#reproduce-the-results) · [Resources](https://tihulu.github.io/400-Project-METU/#resources) · [Technical reference and archive](Reference.md)

## License

[AGPL-3.0-only](LICENSE) applies to the author’s original contributions as described in the [license scope](Reference.md#license). [Credits and third-party terms](Reference.md#third-party-material)
