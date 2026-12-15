# A quantum particle outside a black hole

**Çağıl Benibol · METU Physics · PHYS 400** · [Türkçe](README.tr.md)

| | Interactive lab | Illustrated report | Executed notebook |
|---|---|---|---|
| English | [Explore the experiment](https://tihulu.github.io/400-Project-METU/lab/) | [report.pdf](report.pdf) | [walkthrough.ipynb](walkthrough.ipynb) |
| Türkçe | [Deneyi incele](https://tihulu.github.io/400-Project-METU/lab/tr.html) | [report.tr.pdf](report.tr.pdf) | [walkthrough.tr.ipynb](walkthrough.tr.ipynb) |

**What happens to the ground energy if I move a box away from a black hole without making the box wider?** I put a spinless test particle between concentric spherical walls. On a 16-site grid, the energy exceeds that of a flat box of the same proper width by **5.70%** at the nearest location and **0.10%** at the farthest.

[Open the Aer scan at 4,096 shots](https://tihulu.github.io/400-Project-METU/lab/?backend=aer&s=4096#results). Pick the innermost point, switch from **Energy** to **Error**, then scroll down to inspect one run. The two energy curves look almost identical. The error plot shows how much the individual fits vary.

## 1. Keep the walls a fixed distance apart

I use a static Schwarzschild spatial slice with $G=c=\hbar=1$, source mass $M=5$ and particle mass $m=1$. The inner wall moves from $2.2M$ to $10M$. For each location I solve for the outer wall by measuring proper distance $s$ along a radial line.

$$
s(R)=\int_{R_{\rm in}}^R\frac{dR'}{\sqrt{1-2M/R'}},\qquad s(R_{\rm out})=L=20.
$$

At zero angular momentum, $u=R\psi$ absorbs the radial volume factor. Applying the spatial kinetic operator $-\Delta_\Sigma/(2m)$ gives

$$
H_\Sigma u=\frac{1}{2m}\left[-u''(s)+\frac{M}{R(s)^3}u(s)\right],\qquad u(0)=u(L)=0.
$$

The positive term comes from $R''/R$. It gets smaller at every site as the walls move outward. This explains the falling energy. I compare separate stationary states of a nonrelativistic particle. Infall, backreaction and Hawking emission lie outside this model.

## 2. Prepare the state and measure it

I space 16 interior sites by $h=L/17$. The finite-difference kinetic matrix has diagonal $2t$ and nearest-neighbour entries $-t$, where $t=1/(2mh^2)$. I add $V_j=M/(2mR_j^3)$ to its diagonal. The flat box has $V_j=0$.

Four qubits encode the position. A rotation on qubit zero followed by a discrete sine transform prepares a superposition of the first two standing waves.

$$
u_j(\theta)=S_{j1}\cos(\theta/2)+S_{j2}\sin(\theta/2),\qquad
S_{jk}=\sqrt{\frac{2}{17}}\sin\frac{jk\pi}{17}.
$$

These modes diagonalize the kinetic term, so I can compute its expectation analytically.

$$
T(\theta)=\lambda_1\cos^2(\theta/2)+\lambda_2\sin^2(\theta/2),\qquad
\lambda_k=\frac{1-\cos(k\pi/17)}{mh^2}.
$$

I use the $S$ shots in each batch to estimate the geometric term. For example, the bit string **0111** gives integer 7, so I increment count $C_7$ for site 8.

$$
\widehat E(\theta)=T(\theta)+\frac{1}{S}\sum_{i=0}^{15}C_i V_{i+1},\qquad \sum_i C_i=S.
$$

1. [measured.py](measured.py) runs four-qubit circuits with `measure_all()` on the local Qiskit Aer simulator. The variational quantum eigensolver (VQE) first samples three angles $0,+\pi/2,-\pi/2$.
2. The classical optimizer fits $c+a\cos\theta+b\sin\theta$ to the three estimates. Rotosolve picks the minimum at $\operatorname{atan2}(-b,-a)$. The exact ground energy never enters this fit.
3. A fourth, independent batch measures the energy at the fitted angle. At $S=4096$ shots per setting, one fit costs **16,384 simulated shots**.

I use ideal gates and finite sampling throughout. No jobs went to a physical processor. The dense sine transform would need hardware-specific gate synthesis. This small problem also admits a direct classical solution.

## 3. Read the results

The **exact grid** value comes from diagonalizing the full 16-site matrix. **Ideal VQE** minimizes the exact expectation in the two-mode trial space. The last two columns summarize **32 independent Aer fits** at 4,096 shots per setting. Energies are in model units.

| $R_{\rm in}/M$ | Exact grid | Ideal VQE | Aer median | Aer 10th–90th percentiles |
|---:|---:|---:|---:|---:|
| 2.2 | 0.013003094 | 0.013003141 | 0.013002646 | 0.012996525–0.013007442 |
| 3 | 0.012568736 | 0.012568743 | 0.012568265 | 0.012566633–0.012569951 |
| 5 | 0.012374397 | 0.012374397 | 0.012374469 | 0.012374065–0.012374736 |
| 10 | 0.012314312 | 0.012314312 | 0.012314311 | 0.012314282–0.012314332 |

**Why do the curves almost coincide?** At $2.2M$ the two-mode restriction costs only $4.68\times10^{-8}$ in energy. Sampling has a larger effect. Increasing the shots per setting from 256 to 4,096 reduced the root mean square error against the grid minimum from $1.71\times10^{-5}$ to $4.87\times10^{-6}$.

**Can a result fall below the minimum?** At $2.2M$ and 4,096 shots, 18 out of 32 did. The variational bound applies to the true expectation. A finite sample fluctuates around it. The shaded band shows the middle 80% of these runs. A confidence interval for the true mean would require a separate calculation.

**How much does the grid matter?** At the same radius, refining to 512 sites moves the ground energy from 0.013003094 to 0.013038162. Subtracting the flat energy **at each grid's own resolution** gives 0.000701158 and 0.000701195. This difference from the flat box is the quantity to follow in **Curvature shift**.

## 4. Trace a single run

In [measured.csv](measured.csv), find `x=2.2, shots=4096, seed=0`. The `seed` column numbers the repeats from 0 to 31. Aer uses distinct simulator seeds for all four batches. The 16 bins in each of `z*`, `p*` and `m*` record the three probe histograms. They give $\theta=-0.01535335$ radians. Of the final bins `c0` through `c15`, the largest is `c7` with 514 counts at site 8. Together the 16 bins contribute 0.000700025 to the energy. Adding the kinetic term 0.012304086 gives **0.013004111** for this one run.

- [measured-summary.csv](measured-summary.csv) groups 3,840 Aer fits into 40 wall positions × 3 budgets (256, 1,024 and 4,096). Each group contains 32 repeats. The `position_se` and `pauli_se` columns estimate final readout uncertainty at a fixed ideal angle. They exclude training fluctuations.
- [experiment.py](experiment.py) also draws positions from Qiskit statevector probabilities using NumPy. [runs.csv](runs.csv) stores the three probe energies and final counts. [results.csv](results.csv) summarizes those 3,840 fits. [Open the report's NumPy example at 1,024 shots](https://tihulu.github.io/400-Project-METU/lab/?backend=numpy&s=1024#results). For a direct comparison, select the same budget in both simulations. Their random draws differ.
- The interactive page reads saved runs. A new fit in the browser draws its own samples locally and leaves the saved scan intact.

## 5. Reproduce the calculation

From the repository root, copy the lab into a new sibling directory. Choose a fresh name if the destination already exists. In the copy, create a Python 3.12 environment and check the bundled data.

```bash
python3.12 -c "import shutil; shutil.copytree('lab', '../metu-lab-run', ignore=shutil.ignore_patterns('.venv', '__pycache__'))"
cd ../metu-lab-run
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v test_experiment test_measured
```

In Windows PowerShell, use `py -3.12` for `python3.12` and activate with `.\.venv\Scripts\Activate.ps1`. To repeat only the run above, use `python -c "import measured; print(measured.batch(2.2, 4096, repeats=1)[0])"`.

For the full scan, rebuild both sets of tables, the calibration and the reports in the copy. Open the notebook and choose **Run All Cells**.

```bash
python experiment.py --out .
python measured.py --out .
python control.py --out control.csv
python -m unittest -v test_experiment test_measured
python report.py
python -m jupyter lab walkthrough.ipynb
```

[test_experiment.py](test_experiment.py) checks the geometry, circuit and Pauli expansion. [test_measured.py](test_measured.py) checks the Aer records. [report.py](report.py) draws both reports from the tables.

## 6. When can I reuse one fit?

In the separate [calibration](control.py), $H(r)=s(r)K$ with $s(r)>0$. Here $r$ simply rescales the same matrix. Independent Rotosolve fits at 39 radii cost 519,168 shots. The median absolute relative error was 0.78%, with a maximum of 15.23%. All terms in $K$ share the X basis, so I could test two angles per qubit and reuse a single fit for the entire curve at 9,216 shots. The rescaled points share the same uncertainty. [control.csv](control.csv) records the independent runs and summarizes 32 paired repeats of the shared fits. In the shell, moving the walls changes the shape of the geometric term, so I refit at every radius.
