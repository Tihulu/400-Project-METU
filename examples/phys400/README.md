# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](../../walkthroughs/) · [Environment](../../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *The two 2022 programs revisited*, open the [notebook](../../walkthroughs/examples/phys400/two-scripts.ipynb) or the [Python source](../../walkthroughs/examples/phys400/two-scripts.py).

### Running the two corrected scripts

[Read the executed notebook](two-scripts.ipynb) · [Project website](https://tihulu.github.io/400-Project-METU/) · [Licence and source record](NOTICE.md) · [2022 poster](../../Project%20poster%20400.pdf) · [Project home](../../README.md)

I started with a harmonic oscillator because I knew what answer to expect. Then I used the same idea to estimate the lowest kinetic energy of a test particle in a finite model inspired by the Schwarzschild metric. A quick way to check the second calculation is to visit the same radius twice. **Should the energy remember where I started?**

> [!WARNING]
> The root scripts preserve the 2022 calculations. In `runhamiltonian.py`, the oscillator Pauli sum is 16 times the intended matrix. In `hawkingrad.py`, the Pauli sum is twice the dense reference and the loop carries the previous radius factor forward. Use the scripts in **`examples/phys400/`** for new calculations. They keep the old values in separate columns so you can reproduce the discrepancies.

## Which version should I run?

Use the two scripts here to follow the original calculation. For separate optimizations of the historical operator and the corrected operator, open [the executed comparison](../../notebooks/radial-targets.ipynb) or [move the sliders](https://tihulu.github.io/400-Project-METU/#check). With $s_i=(1+M/(2r_i))^{1/4}/2$ the two targets are

$$
H_i^{\rm old}=2K\prod_{j=1}^i s_j,\qquad H_i^{\rm fixed}=s_iK.
$$

The [new benchmark](../../further/radial_targets.py) starts each fit from fresh angles. In the compact example below I fit $K$ once and scale it, since every $s_i$ is positive. Both methods let me check the same corrected energies.

## Run the examples

Open [two-scripts.ipynb](two-scripts.ipynb) to read the equations, code, figures and saved results without installing anything. To run it locally, use Python 3.12. On macOS or Linux, start in a terminal.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1
```

Compare the first and last rows. The new calculation uses the same matrix each time it reaches $r=1$. The last column reconstructs the exact minimum of the old operator for this particular order of visits.

| Visit | `exact` | `vqe` | `doubled` | `legacy_min` |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.134281723 | 0.134281723 | 0.268563446 | 0.268563446 |
| 0.1 | 0.221688534 | 0.221688534 | 0.443377068 | 0.303221675 |
| 1 | 0.134281723 | 0.134281723 | 0.268563446 | 0.207370635 |

To explore the individual steps, run the next command and choose **Kernel → Restart Kernel and Run All Cells**.

```bash
python -m jupyterlab examples/phys400/two-scripts.ipynb
```

Keep the checkout together. The notebook reads the root files as text and uses [a transmission table](../../further/scattering.csv) at the end. For the scripts alone, [reproduction/requirements.txt](../../reproduction/requirements.txt) is sufficient. The following commands run both examples and check the results.

```bash
python examples/phys400/runhamiltonian.py --steps 100 --seed 50
python examples/phys400/runhamiltonian.py --steps 100 --shots 4096 --seed 50
python examples/phys400/hawkingrad.py --mass 5 --seed 50 --shots 4096 \
    --out results/radial.csv --plot results/radial.png
python -m unittest -v examples.phys400.test_examples
```

These examples run locally with Qiskit 2.2.3. The oscillator samples at every evaluation when `--shots` is positive. The radius example samples the fitted state once at the end. Neither script submits jobs.

## Check the numbers

### Oscillator

The four-qubit oscillator has dimension $2^4=16$. In oscillator units $\hbar=m=\omega=1$, the Pauli coefficient for a word $S$ is

$$
H_{\rm osc}=\frac{P^2+Q^2}{2},\qquad c_S=\frac{\operatorname{Tr}(S^\dagger H_{\rm osc})}{16}.
$$

The 2022 script used the numerator alone. The identity coefficient changes from $120$ to $7.5$ after division. The lowest eigenvalue changes from $8$ to $1/2$. In my seeded, 100-step run the noiseless SPSA state reached 0.53655. Training with 4096 shots per evaluation gave 0.52020 for the final state's exact mean and 0.51880 for a fresh readout. A single run cannot rank the two methods.

### Test particle

**The two routes to the same energy.** The `exact` column diagonalizes Eq. 5 on the grid. For `vqe` I measure the Pauli strings from Eq. 12 with halved weights and reuse one fitted state. The `doubled` column applies Eq. 12 unchanged at each radius. The `legacy_min` column keeps the accumulated multipliers. Both control columns give exact minima of the corresponding operators.

[See all four cases](https://tihulu.github.io/400-Project-METU/#check) · [Compare with 39 independent fits](../../notebooks/normalization.ipynb) · [Circuit and solver guide](../../docs/model.md#simulation-map)

In the [paper that got me started](https://arxiv.org/pdf/2112.15508#page=2), the kinetic term changes between Eqs. 5 and 11. Here $M$ is the source mass, $r$ the scan parameter and $G=1$. Each $B_i$ is the same four-point squared momentum acting on a different pair of qubits. The pairs overlap. With the same grid in both expressions,

$$
s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad K=\frac{B_x+B_y+B_z}{2}.
$$

$$
H_5=sK,\qquad H_{11}=s(B_x+B_y+B_z)=2sK.
$$

Collecting repeated terms in [Eq. 12](https://arxiv.org/pdf/2112.15508#page=3) gives the same doubled matrix. Each letter is a one-qubit operation, read from $q_3$ to $q_0$.

$$
\begin{aligned}
H_{12}=\frac{\pi s}{16}\big[&9\,\mathrm{IIII}+\mathrm{XIII}
+3\,\mathrm{IXII}+3\,\mathrm{IIXI}\\
&+2(\mathrm{IIIX}+\mathrm{XXII}+\mathrm{IXXI}+\mathrm{IIXX})\big].
\end{aligned}
$$

I use the dense reference $H_5$ for both the exact and variational calculations. This fixes the comparison. The fourth root remains an assumption of the 2022 model. [A separate derivation](../../notebooks/hamiltonian-check.ipynb) examines the particle dynamics.

With the default scan from 0.1 to 3.9, look at the tenth row of `results/radial.csv`. It has $M=5$, $r=1$ and $s_i=s(M,r_i)$.

| Column | Expected value | How to read it |
| --- | ---: | --- |
| `exact` | 0.134282 | Lowest eigenvalue of $s_i K$ |
| `vqe` | ≈ 0.134282 | One fitted expectation of $K$ multiplied by $s_i$ |
| `doubled` | 0.268563 | Lowest eigenvalue of $2s_i K$ |
| `legacy_min` | 0.044639 | Lowest eigenvalue of $2K\prod_{j=1}^{i}s_j$ after all ten visits |

For the plots actually saved in 2022, see [the original radial notebook](../../hawkingradipytsim.ipynb) and [the analysis of the runs](../../notebooks/radius-study.ipynb).

## Why the name `hawkingrad.py`?

I named the script after the paper. My original calculation ends at a test-particle energy. In natural units, doubling both mass and radius leaves that energy unchanged, while the Hawking temperature at infinity halves.

$$
H(2M,2r)=H(M,r),\qquad T_H(M)=\frac{1}{8\pi M},\qquad T_H(2M)=T_H(M)/2.
$$

The [last section of the notebook](two-scripts.ipynb) computes a spectrum using the thermal law and scattering probabilities supplied separately. In [the Hawking VQE notebook](../../notebooks/hawking-vqe.ipynb) I use a second quantum register to model a thermal mode. You can also [vary the parameters in your browser](https://tihulu.github.io/400-Project-METU/#hawking).

## Get the originals

| What to inspect | Original at `add2ed1` | Current root file with notice | Runnable example |
| --- | --- | --- | --- |
| Oscillator, Pauli coefficients and SPSA | [runhamiltonian.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/runhamiltonian.py) | [runhamiltonian.py](../../runhamiltonian.py) | [runhamiltonian.py](runhamiltonian.py) |
| Fourier grid, radial scaling and SLSQP | [hawkingrad.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/hawkingrad.py) | [hawkingrad.py](../../hawkingrad.py) | [hawkingrad.py](hawkingrad.py) |

For a source record, use the **original** column and [NOTICE.md](NOTICE.md). The last column contains new code. I changed the measurement and optimization procedures and included exact checks of both archived operators. The old files still use `opflow` and `QuantumInstance`.

To recover the 2022 source files from a current checkout, run this from its root. Only the Python standard library is needed.

```bash
python3 examples/phys400/originals.py --export phys400-2022
```

[originals.py](originals.py) removes the four lines added to each root file, restores its original line endings and verifies both SHA-256 hashes before writing anything. The new directory contains both original scripts plus the accompanying notice and licence texts. These accompanying documents were added later. Omit `--export phys400-2022` to check the hashes only. The command refuses to overwrite an existing directory.

The new examples and notebook are available under the [GNU AGPL v3 only](../../LICENSE). See [the source record](NOTICE.md) for the scope of my contributions and the separate Qiskit notices.
