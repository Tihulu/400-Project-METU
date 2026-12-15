# A quantum particle outside a black hole

**Çağıl Benibol · METU Physics · PHYS 400** · [Türkçe](README.tr.md)

| | Interactive lab | Illustrated report | Executed notebook |
|---|---|---|---|
| English | [Explore the experiment](https://tihulu.github.io/400-Project-METU/lab/) | [report.pdf](report.pdf) | [walkthrough.ipynb](walkthrough.ipynb) |
| Türkçe | [Deneyi incele](https://tihulu.github.io/400-Project-METU/lab/tr.html) | [report.tr.pdf](report.tr.pdf) | [walkthrough.tr.ipynb](walkthrough.tr.ipynb) |

**What happens to the lowest energy if I move a box away from a black hole without making the box wider?** I put a spinless test particle between two concentric spherical walls. On a 16-site grid, the excess energy relative to a flat box of the same proper width falls from **5.70%** to **0.10%** across the scan.

## 1. Hold the proper width fixed

I use a static Schwarzschild spatial slice with $G=c=\hbar=1$, source mass $M=5$ and particle mass $m=1$. The inner wall moves from $2.2M$ to $10M$. For each location I solve for the outer wall by measuring proper distance $s$ along a radial line.

$$
s(R)=\int_{R_{\rm in}}^R\frac{dR'}{\sqrt{1-2M/R'}},\qquad s(R_{\rm out})=L=20.
$$

For zero angular momentum, $u=R\psi$ absorbs the radial volume factor. Applying the spatial kinetic operator $-\Delta_\Sigma/(2m)$ gives

$$
H_\Sigma u=\frac{1}{2m}\left[-u''(s)+\frac{M}{R(s)^3}u(s)\right],\qquad u(0)=u(L)=0.
$$

The positive term comes from $R''/R$ and weakens as the walls move outward. This is a nonrelativistic confinement energy on one spatial slice. The model omits backreaction, infall and Hawking emission.

## 2. Fit the circuit

Four qubits encode 16 interior positions. A rotation on qubit zero followed by a discrete sine transform mixes the two lowest standing waves. I compute their kinetic contribution $T(\theta)$ analytically and sample the position-dependent term. A bit string with integer value $i$ gives one count in bin $C_i$, corresponding to site $i+1$.

$$
\widehat E(\theta)=T(\theta)+\frac{1}{B}\sum_{i=0}^{15}C_i\frac{M}{2mR_{i+1}^3}.
$$

The variational quantum eigensolver (VQE) probes $0,+\pi/2,-\pi/2$ to fit a sinusoid. A fourth, independent batch measures the energy at its minimum. Each run takes $4B$ shots. I use Qiskit statevector probabilities and NumPy multinomial draws with ideal gates. The dense sine transform would need gate synthesis on hardware. This small problem also admits a direct classical solution.

## 3. Compare the energies

[Open the results](https://tihulu.github.io/400-Project-METU/lab/?s=1024#results) and set $B=1024$. Each row below summarizes 32 runs. The exact column comes from diagonalizing the full 16-site matrix. Ideal VQE uses exact expectations within the two-mode trial space.

| $R_{\rm in}/M$ | Exact | Ideal VQE | Sampled median | 10th–90th percentiles |
|---:|---:|---:|---:|---:|
| 2.2 | 0.013003094 | 0.013003141 | 0.013000118 | 0.012987118–0.013015676 |
| 3 | 0.012568736 | 0.012568743 | 0.012568047 | 0.012565089–0.012571730 |
| 5 | 0.012374397 | 0.012374397 | 0.012374352 | 0.012373721–0.012374983 |
| 10 | 0.012314312 | 0.012314312 | 0.012314320 | 0.012314258–0.012314429 |

At $2.2M$, 22 of the 32 estimates fell below the exact grid minimum. Sampling can move an estimate either way. The variational bound applies to the underlying expectation. Refining to 512 sites shifts the reference to 0.013038162. For the curvature effect I therefore subtract the flat energy **at the same resolution**.

The report shows 1,024 shots per setting. The notebook and [interactive scan](https://tihulu.github.io/400-Project-METU/lab/?s=4096#results) open at 4,096. I use $B$ in the report and $S$ on the page for the shots in each batch. The last three columns in `runs.csv` give the training energies at 0, +π/2 and −π/2. The histogram comes from the fourth batch.

## 4. Reproduce the calculation

From the repository root, enter `lab/`. The following Python 3.12 commands regenerate the three CSV files and both reports in place. The tests read the tables beside the scripts.

```bash
cd lab
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python experiment.py --out .
python control.py --out control.csv
python -m unittest -v test_experiment
python report.py
python -m jupyter lab walkthrough.ipynb
```

On Windows PowerShell, create the environment with `py -3.12 -m venv .venv` and activate it with `.\.venv\Scripts\Activate.ps1`. To keep the bundled files intact, copy the folder before running the commands.

- [experiment.py](experiment.py) produces [results.csv](results.csv) with 40 wall locations × 3 budgets (256, 1,024 and 4,096 shots per batch). Each row includes the grid references, fit statistics and fixed-angle readout errors.
- [runs.csv](runs.csv) contains all 3,840 fitted angles, energies and final histograms. Find `x=2.2, shots=1024, seed=0` to reproduce the report example. Browser simulations use their own random stream.
- [test_experiment.py](test_experiment.py) reconstructs each energy from counts and checks the geometry, circuit and Pauli expansion. [report.py](report.py) draws the figures from the saved data.

## 5. Separate calibration

[control.py](control.py) tests $H(r)=s(r)K$ with $s(r)>0$. Here $r$ simply rescales the same matrix. One independent Rotosolve fit at each of 39 radii costs 519,168 shots. The median absolute relative error is 0.78%, with a maximum of 15.23%. All terms in $K$ share the X basis, so I can test two angles per qubit and reuse a single fit for the entire curve at 9,216 shots. The rescaled points share the same uncertainty. [control.csv](control.csv) records the independent runs and summarizes 32 paired repeats of the shared fits. The shell requires a new fit as the walls move.
