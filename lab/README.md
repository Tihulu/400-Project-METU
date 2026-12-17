# A quantum particle outside a black hole

**Çağıl Benibol** · MSc student in Physics, [University of Cologne](https://physik.uni-koeln.de/en/) · [Türkçe](README.tr.md)

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](../walkthroughs/) · [Environment](../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *A particle between two walls*, open the [notebook](../walkthroughs/lab/walkthrough.ipynb) or the [Python source](../walkthroughs/lab/walkthrough.py).

In the [four-qubit model](../study/README.md), the radius sets the energy scale. Here the particle can move between two spherical walls. What happens to its ground energy if we move both walls while keeping their proper separation fixed?

| | Interactive lab | Eight-page report | Executed notebook |
|---|---|---|---|
| English | [Explore the experiment](https://tihulu.github.io/400-Project-METU/lab/) | [report.pdf](report.pdf) | [walkthrough.ipynb](walkthrough.ipynb) |
| Türkçe | [Deneyi incele](https://tihulu.github.io/400-Project-METU/lab/tr.html) | [report.tr.pdf](report.tr.pdf) | [walkthrough.tr.ipynb](walkthrough.tr.ipynb) |

## From the poster to the sky

1. [Poster and five targets](https://tihulu.github.io/400-Project-METU/lab/#poster-tests) — 4 qubits. Set $M=0$ and reverse the scan. With $s=(1+M/(2r))^{1/4}/2$ constant, only the products in my historical loop remember the direction. Each target has its own [saved Rotosolve fits](../further/radial_targets.csv).
2. [Particle energy](https://tihulu.github.io/400-Project-METU/lab/#particle-lab) — Hold an electron at $R=2R_s$. Its local energy is 511.00 keV and its energy at infinity is 361.33 keV. An electron released from rest at infinity has a local energy of 722.66 keV at the same event. [Compare](https://tihulu.github.io/400-Project-METU/lab/#compare-masses) protons, neutrons and muons there. The [four-qubit packet](https://tihulu.github.io/400-Project-METU/lab/#packet-lab) samples momenta near this position.
3. [Spherical shell](https://tihulu.github.io/400-Project-METU/lab/#geometry) — Set the inner wall using $R_{\rm in}/M=2R/R_s$. Only the geometry ratio transfers. In the shell I set $G=c=\hbar=m=1$, $M=5$ and proper width $L=20$. Start with four qubits, then inspect the [3–8 qubit scan](https://tihulu.github.io/400-Project-METU/lab/#resolution) and [raw counts](https://tihulu.github.io/400-Project-METU/lab/#readout).
4. [Hawking modes](https://tihulu.github.io/400-Project-METU/lab/#hawking) — I calculate field occupation independently of the shell ground state. For [one source](https://tihulu.github.io/400-Project-METU/lab/#detector), $F_N=\dot N_\gamma/(4\pi d^2)$. Doubling the distance reduces the flux by a factor of four. I apply a far-field cut $d\ge100R_s$ and neglect absorption, cosmological effects and detector efficiency.
5. [EGRET](https://tihulu.github.io/400-Project-METU/lab/#sky-lab) — Point-source flux and diffuse intensity have different units. Match the mass, redshift cutoff, abundance, foreground fit and band before comparing the [stored spectra](https://tihulu.github.io/400-Project-METU/lab/#observation). [Export the circuits](https://tihulu.github.io/400-Project-METU/lab/#quantum-bridge) for the packet or thermal mode.
6. [Stellar masses](https://tihulu.github.io/400-Project-METU/lab/#observations) — Choose Gaia BH3. Compare the energy in the shell and the photon peak at its measured mass, then check the radial velocities against the orbit. [Executed notebook](../notebooks/stellar.ipynb)
7. **[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](modes.ipynb) — Vary the distance to the source. Compare three photon modes at fixed circuit angles, then check the angular scales of Gaia BH3 and M87*.
8. [Optimizer comparison and shot planner](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab) — Change the training budget, compare the cost of the final readout, then [export a CSV plan](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan). [Executed notebook](budget.ipynb)

[Compare observations](https://tihulu.github.io/400-Project-METU/lab/#bands) for RAE-2, INTEGRAL/SPI, COMPTEL and EGRET at the same mass. I compare one radio source at the selected distance with a 1 sr background. Gamma rays use a population model. The OGLE limit comes from microlensing. [Sources and units](../further/observatory/README.md) · [Executed notebook](../notebooks/observatory.ipynb)

[Executed extended notebook](extended.ipynb) · [Records](data/) · [Discussion](https://tihulu.github.io/400-Project-METU/lab/#synthesis) · [Conclusion](https://tihulu.github.io/400-Project-METU/lab/#conclusion)

## Which bands cover the observed sources?

[Compare measured masses](https://tihulu.github.io/400-Project-METU/lab/#observations) · [Open the Sgr A* bands](https://tihulu.github.io/400-Project-METU/observatory/?mass=8.54419721439e36#source-bands) · [Notebook](../notebooks/source-bands.ipynb) · [29 rows](../further/observatory/sources.csv) · [Sources and units](../further/observatory/README.md#source-bands)

Start with the model at 10 M☉, where the photon number spectrum peaks at 736.7 Hz. In the distance experiment the two additional presets use [V404 Cyg at 2.39 kpc](https://arxiv.org/abs/0910.5253) and [Sgr A* at 8.277 kpc](https://arxiv.org/abs/2112.07478). The five saved reference cases stay fixed. Distance sets the vacuum flux at the peak. The frequency comparison below needs only the source mass and the observing frequency.

| System | Predicted peak | Example from the observations |
|---|---:|---|
| V404 Cyg · 9.0 M☉ | 818.6 Hz | July 2003. The VLA measured 0.201 ± 0.010 mJy at 4.86 GHz. |
| Cygnus X-1 · 21.2 M☉ | 347.5 Hz | May 2005. The RXTE fit gives $1.19\times10^{-11}$ W m⁻² over 3–20 keV. |
| Gaia BH3 · 32.7 M☉ | 225.3 Hz | May 2024. The Chandra 90% upper limit is $3.25\times10^{-18}$ W m⁻² over 2–10 keV. |
| Sgr A* · 4.297 million M☉ | 1.715 mHz | April 2017. The 213–229 GHz mean is 2.4 ± 0.2 Jy, at a representative frequency of $1.28\times10^{14}$ times the peak. |
| M87* · 6.5 billion M☉ | 1.133 µHz | April 2017. EHT and VLBI constrain the compact component at 230 GHz to $0.66^{+0.16}_{-0.10}$ Jy. |

These are source measurements and upper limits at frequencies far above the Hawking peak. No row samples the predicted peak. A flux density in Jy, a spectral point $\nu F_\nu$ and an integrated band flux describe different quantities. Keep quiescent and flaring observations separate. To reproduce the frequency ratios and the Planck factor at the lowest available frequency, run `python further/source_bands.py --csv results/source-bands.csv` at the project root.

## What changes if I double the distance?

**[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](modes.ipynb) · [Five cases](data/modes_sources.csv) · [384 Aer readouts](data/modes_counts.csv) · [Python](modes.py)

At $10M_\odot$ I get $T_H=6.17$ nK and a peak near **737 Hz** in the emitted photon count per unit frequency. I used the spin-1 transmission table. The first RAE-2 point in this project is at 250 kHz, about 339 times higher. At $100M_\odot$ the peak drops to 73.7 Hz. Increasing the mass takes me further from the measured band.

| Mass and distance | Model peak | What was measured? |
|---|---:|---|
| 10 M☉ at 1 kpc | 736.7 Hz | A worked example. Vacuum flux density at that frequency is $2.33\times10^{-73}$ W m⁻² Hz⁻¹. |
| [Cygnus X-1](https://arxiv.org/abs/2102.09091) · 21.2 M☉ at 2.22 kpc | 347.5 Hz | Radio astrometry and optical observations give a mass of 21.2 ± 2.2 M☉. |
| [Gaia BH3](https://arxiv.org/html/2404.10486v1#S2.T2) · 32.7 M☉ at 590 pc | 225.3 Hz | For the visible star I get an angular semimajor axis of **27.42 mas**. Gaia’s combined solution gives 27.39 ± 0.49 mas. |
| [M87*](https://arxiv.org/abs/1906.11243) · 6.5 billion M☉ at 16.8 Mpc | 1.13 µHz | I get **3.82 µas** for the angular gravitational radius. EHT inferred 3.8 ± 0.4 µas. The [bright ring diameter](https://arxiv.org/abs/1906.11238) is 42 ± 3 µas. |

I use a nonrotating, uncharged model for all four examples. These frequencies are predictions. The orbit and angular radius reuse inputs from the published solutions, so their agreement checks the scale. None of these measurements establishes Hawking emission.

I used the dimensionless frequency $w=2\pi GM\nu/c^3$. For the maximum of the number spectrum on this grid, $w_*=0.228$.

$$
T_H=\frac{\hbar c^3}{8\pi GM k_B},\qquad \nu_*=\frac{w_*c^3}{2\pi GM},\qquad
F_{\nu_*}=\frac{2h\nu_*\, W(w_*)}{4\pi d^2\left(e^{8\pi w_*}-1\right)}.
$$

The two polarizations supply the factor 2. $W$ sums the transmission probabilities weighted by $2\ell+1$. Twice the distance gives one quarter of the vacuum flux. To check propagation I use $\nu_p\simeq8980\sqrt{n_e/\mathrm{cm}^{-3}}$ Hz for a cold, unmagnetized plasma. At $n_e=0.08$ cm⁻³, $\nu_p\simeq2540$ Hz. The peak is below this cutoff. The [Voyager density scale](https://www.jpl.nasa.gov/images/pia17441-observed-change-in-density-shows-voyager-is-in-interstellar-space/) is illustrative. Each real sightline needs its own plasma model. I leave the signal-to-background ratio undefined outside the data.

**What can six qubits resolve?** At fixed $w$ the target occupation $\langle n\rangle=1/(e^{8\pi w}-1)$ stays the same as I change the mass. I used three entangled pairs and one Rotosolve fit per mode, then sampled the outgoing register in Qiskit Aer. At the peak, the Bose and VQE means both round to 0.00325679. With 256 shots, 19 of 32 batches returned only vacuum. With 4,096 shots, none did. These are local circuit samples. The thermal law enters the cost function.

Run from the repository root in Python 3.12.

```bash
python -m pip install -r lab/requirements-extended.txt
python -m lab.modes --out fresh-modes
python -m unittest lab.test_modes
python -m jupyterlab lab/modes.ipynb
```

<a id="lab16b"></a>

## 16b · How many shots should I set aside?

[Open the planner](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) · [Five figures in Jupyter](budget.ipynb) · [Calculation](budget.py) · [Checks](test_budget.py)

| Experiment | What I hold fixed | What to compare |
|---|---|---|
| [Poster](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab) · 4 qubits | 16 angles, ten shared starts, at most 768 calls per fit | [120 runs](../further/optimizers.csv). Compare $\Delta E=\langle K\rangle-\pi/16$ after exact or sampled training. One sampled call uses 1,024 draws in the common X basis. |
| [Shell](https://tihulu.github.io/400-Project-METU/lab/#shell-errors) · 3–8 qubits | 40 wall positions and a four-mode trial space for the optimizer comparison | [Grid tables](data/). Count each ideal fit once. At each resolution compare the two- and four-mode solutions with that grid’s exact energy and the grid with 2,048 sites. |
| [Thermal circuit](https://tihulu.github.io/400-Project-METU/lab/#thermal-fit) · 6 qubits | [2,560 fits](../further/thermal_optimizers.csv) across five frequencies, two shot budgets and four methods | Compare the median absolute error over 64 starts before and after 8,192 fresh shots. Parallel Rotosolve uses nine settings because the three pairs are independent. |
| [Peak](https://tihulu.github.io/400-Project-METU/lab/#readout-cost) · 6 qubits | [24 pairs per readout size](../further/peak_vqe.csv) | Direct preparation uses $S$ shots, parallel Rotosolve uses $9S$ for training plus $S$ for readout. The plot compares equal final readouts. |
| [Planner](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) · 6 qubits | [384 Aer batches](data/modes_counts.csv) with fixed angles | For each mode and budget count how many of 32 batches gave vacuum alone. Changing the requested shot count updates the model prediction. The recorded points stay fixed. |

I use the eight occupation levels $n=0,\ldots,7$ of one register. For $w=2\pi GM\nu/c^3$, define $q=e^{-8\pi w}$ and $p_n=(1-q)q^n/(1-q^8)$. Independent shots give $P(\mathrm{any\ excitation})=1-p_0^S$. For the sample mean, the relative RMSE is $\sqrt{\mathrm{Var}(n)/S}/\langle n\rangle$. These two targets give different minimum budgets.

$$
S_P=\left\lceil\frac{\ln(1-P)}{\ln p_0}\right\rceil,\qquad
S_\epsilon=\left\lceil\frac{\mathrm{Var}(n)}{\epsilon^2\langle n\rangle^2}\right\rceil .
$$

At $w=0.228$ the minimum for $P=0.95$ is 922 shots. The precision target $\epsilon=0.10$ needs 30,806. This is a root mean square error criterion. It gives no confidence interval. Changing the mass at fixed $w$ rescales the frequency. The circuit distribution stays the same. The planner assumes ideal independent measurements and omits training, device noise and telescope response.

The first two commands use the Python standard library. The notebook reads the same saved data. Run from the repository root in a Python 3.12 environment.

```bash
python -m unittest lab.test_budget
python lab/budget.py --out fresh-budget.js
python -m pip install -r lab/requirements-extended.txt
python -m jupyterlab lab/budget.ipynb
```

## Four-qubit shell experiment

**What happens to the ground energy if I move a box away from a black hole without making the box wider?** I put a spinless test particle between concentric spherical walls. On a 16-site grid, the energy exceeds that of a flat box of the same proper width by **5.70%** at the nearest location and **0.10%** at the farthest.

[Open the Aer scan at 4,096 shots](https://tihulu.github.io/400-Project-METU/lab/?backend=aer&s=4096#results). Pick the innermost point, switch from **Energy** to **Error**, then scroll down to inspect one run. The two energy curves look almost identical. The error plot shows how much the individual fits vary.

[Change the mass and inspect the observations](https://tihulu.github.io/400-Project-METU/lab/#observations) · [Steps 12 and 13 of the executed notebook](walkthrough.ipynb) · [Stellar masses and Hawking photons](../notebooks/stellar.ipynb)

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
python3.12 -c "import shutil; shutil.copytree('lab', '../shell-lab-run', ignore=shutil.ignore_patterns('.venv', '__pycache__'))"
cd ../shell-lab-run
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v test_experiment test_measured test_scale
```

In Windows PowerShell, use `py -3.12` for `python3.12` and activate with `.\.venv\Scripts\Activate.ps1`. To repeat only the run above, use `python -c "import measured; print(measured.batch(2.2, 4096, repeats=1)[0])"`.

For the full scan, rebuild both sets of tables, the calibration and the reports in the copy. Open the notebook and choose **Run All Cells**.

```bash
python experiment.py --out .
python measured.py --out .
python control.py --out control.csv
python -m unittest -v test_experiment test_measured test_scale
python report.py
python -m jupyter lab walkthrough.ipynb
```

[test_experiment.py](test_experiment.py) checks the geometry, circuit and Pauli expansion. [test_measured.py](test_measured.py) checks the Aer records. [report.py](report.py) draws both reports from the tables.

## 6. When can I reuse one fit?

In the separate [calibration](control.py), $H(r)=s(r)K$ with $s(r)>0$. Here $r$ simply rescales the same matrix. Independent Rotosolve fits at 39 radii cost 519,168 shots. The median absolute relative error was 0.78%, with a maximum of 15.23%. All terms in $K$ share the X basis, so I could test two angles per qubit and reuse a single fit for the entire curve at 9,216 shots. The rescaled points share the same uncertainty. [control.csv](control.csv) records the independent runs and summarizes 32 paired repeats of the shared fits. In the shell, moving the walls changes the shape of the geometric term, so I refit at every radius.

## 7. What can an observed mass tell me?

The [orbit of Gaia BH3](https://arxiv.org/abs/2404.10486) gives a black hole mass of $32.70\pm0.82\,M_\odot$. If I repeated the experiment around a black hole of this mass, how wide would the box be and what energy would I get?

In [scale.py](scale.py) I write $r_g=GM_{\rm BH}/c^2$. The radial scan keeps the proper width fixed. When comparing **different masses** I hold $R_{\rm in}/r_g=2.2$ and $L/r_g=4$ fixed, so the box grows with the mass. With $m=1$ and $M=5$ in the code, the dimensionless eigenvalue is $\epsilon=mM^2E_{\rm code}=25 E_{\rm code}$. For a neutral spinless test particle with the mass of an electron this gives

$$
E_{\rm shell}=\epsilon\,\frac{\hbar^2}{m_e r_g^2}.
$$

| Source mass | Proper width (km) | 16-site grid (eV) | Ideal VQE (eV) | Aer median (eV) |
|---|---:|---:|---:|---:|
| 10 solar masses | 59.07 | 1.136055e−28 | 1.136059e−28 | 1.136015e−28 |
| Gaia BH3 | 193.14 | 1.062438e−29 | 1.062442e−29 | 1.062402e−29 |
| Sgr A\* · VLTI | 25,380,231 | 6.152739e−40 | 6.152761e−40 | 6.152527e−40 |

The mass only changes the energy scale. I use the same 32 Aer trials in all three rows and keep extra digits to compare the calculations. For Gaia BH3 the mass endpoints change my grid energy by **−4.83% and +5.21%**. At the central mass the 10th and 90th percentiles of the 4,096-shot trials differ from the same grid value by **−0.051% and +0.033%**. Taking more shots cannot reduce the orbital uncertainty.

**Which prediction can I compare with an observation?** The [VLTI stellar orbits at Sgr A\*](https://arxiv.org/pdf/2311.08680#page=8) give $M_{\rm BH}=4.297\times10^6 M_\odot$ and $\theta_g=r_g/D=5.125$ microarcseconds. For a distant observer [light propagation in vacuum](https://arxiv.org/abs/2105.07101) gives a Schwarzschild shadow diameter of $6\sqrt3\,\theta_g=53.26$ microarcseconds. This falls inside the **shadow** interval of $48.7\pm7.0$ microarcseconds inferred by the EHT. The bright ring has its own diameter. That comparison tests the geometry along light rays. The shell walls are hypothetical. Neither Gaia nor the EHT measured the energy of the confined particle.

Run `python scale.py 32.7 --x 2.2 --shots 4096` in `lab`. The [test](test_scale.py) builds the matrix independently in physical units. In the [stellar notebook](../notebooks/stellar.ipynb) I ask a separate question about Hawking radiation at these masses.

## Extended experiments

[Shell script](shell_study.py) · [Radiation](radiation.py) · [Tests](test_extended.py) · [Data](data/)

![Six checks](Shell-Hawking.png)

### How many qubits resolve the box?

I impose Dirichlet walls outside the horizon. For a spinless s wave I use the spatial Laplace–Beltrami kinetic operator reduced to proper distance $s$. In units $G=c=\hbar=1$ the masses are $M=5$, $m=1$. The proper width is $L=20$. At $R_{\rm in}/M=2.2$ I find

$$H_\Sigma=-\frac{1}{2m}\partial_s^2+\frac{M}{2m R(s)^3},\qquad \frac{dR}{ds}=\sqrt{1-2M/R}.$$

| Qubits | Sites | Exact grid | Rotosolve, 4 modes | Aer, mean of 8 |
|---:|---:|---:|---:|---:|
| 3 | 8 | 0.0129132571 | 0.0129132577 | 0.0129166417 |
| 4 | 16 | 0.0130030937 | 0.0130030943 | 0.0130025220 |
| 5 | 32 | 0.0130288772 | 0.0130288778 | 0.0130299702 |
| 6 | 64 | 0.0130357971 | 0.0130357976 | 0.0130339283 |
| 7 | 128 | 0.0130375904 | 0.0130375909 | 0.0130398406 |
| 8 | 256 | 0.0130380469 | 0.0130380474 | 0.0130378255 |

Each final column uses measured position, 1,024 shots at a time, and analytic kinetic energy. The full-register comparison uses another 1,024 shots in the sine-mode basis. The two estimates share the position sample. A readout can fall below the eigenvalue. The variational bound applies to the exact mean. The 2,048-site reference at this location is 0.0130381982. The residual grid difference at 8 qubits is still about 280 times the four-mode variational gap.

### What did the optimizer do?

I initialize the first sine mode, prepare four real amplitudes with three $R_y$ rotations and one CX, and use the full discrete sine transform on $q$ qubits. Extra qubits refine the grid. They do not enlarge this four-mode search. The ideal objective uses an exact Qiskit statevector in the two active mode bits and a classically projected Hamiltonian. I check the fitted state against the full matrix before sampling. The computational cost of a dense sine transform prevents a hardware scaling claim.

Across 240 geometries and widths the median objective counts were 27 for three sweeps of Rotosolve, 31 for parameter-shift SLSQP and 91 for COBYLA. The largest deviation from the four-mode Ritz minimum was below $5\times10^{-17}$. I would choose Rotosolve for predictable cost in this circuit. Those numbers do not predict the best optimizer under device noise.

- 960 deterministic fits include the two-mode control. Eight readouts share each fit.
- 1,920 additional one-sweep Aer fits use nine independent batches of 1,024 position shots each. I repeat both training and readout.
- 9,600 pairs of final histograms measure site and mode separately. The shell scan uses 37,355,520 shots including training.
- In each data/shellQ.csv, x is the inner wall divided by M. Method two is the two-mode ideal control, roto, slsqp and cobyla are ideal four-mode fits, aer uses sampled training. The 40 rows per x contain five methods in that order, then eight repeats per method.
- In countsQ.npz, sites and modes use [radius, 8 × method_index + repeat, outcome]. Training uses [radius, repeat, probe, site]. Three consecutive probes are centre, plus and minus π/2 for γ, β, α. Bit string i maps to site or mode i+1. The CSV keeps the batch seed base. The code defines each offset.
- The interactive browser fit has a separate random stream. It never replaces stored Qiskit results.

### What can a telescope test?

For the field, $w=M\omega$ and $\bar n=(e^{8\pi w}-1)^{-1}$. A separate inverse-QFT check estimates a ratio from a near-horizon ray model. In the thermal experiment I supply the semiclassical temperature, optimize a pair projector Hamiltonian with Rotosolve and read one register in Aer. A total of 4, 6 or 8 qubits gives 4, 8 or 16 levels. At $w=0.02$ the finite means are 0.913, 1.385 and 1.526 compared with 1.531 without truncation. At $w=0.60$ all 16 readouts with 4,096 shots give zero for each width. Rare counts and finite levels limit different ends of the spectrum.

I use the scalar barrier for the field exercise. For EGRET I use the spin-one photon barrier with both polarizations. I integrate over redshift and observed energy. Only the occupation is shared. The thermal circuit spans $0.02\le w\le0.60$. I interpolate the ratio of the estimated occupation to the Bose value, using the known thermal shape between nodes. The earlier sky.csv uses a different interpolation and a ray-derived occupation. Compare full-band predictions directly and compare circuit values within each study.

- thermal.csv holds 90 ideal fits with 4,320 Aer readouts at 256, 1,024 and 4,096 shots, 16 repeats per setting. That is 7,741,440 shots. The eight-qubit experiment resolves more of the occupation tail.
- bands.csv stores 1,350 combinations of mass, redshift, energy bin, width and shots. The 16 spectra reuse the same measured occupation arrays across bins and masses. Treat those predictions as correlated. The 10th and 90th percentiles are descriptive.
- At $M=2\times10^{12}$ kg, $f=10^{-7}$, $z_{\max}=5$, the primary model gives $3.393\times10^{-7}$ photons cm⁻² s⁻¹ sr⁻¹ in 30–50 MeV. EGRET gives $1.68\times10^{-5}$. Matching the first band by raising f gives only 5.24% of the second. The residual includes other sources. I have not modelled mass evolution, secondary photons or the Galactic halo. I infer no detection, population bound or information loss.

## Discussion

### How much energy comes from confinement?

To understand why the energy stayed above zero as I moved the shell outward, I solved the same box in flat space. I kept its proper width at $L=20$. Even in flat space, a wave that vanishes at both walls has a nonzero minimum kinetic energy. I used the same grid in both calculations.

$$h=\frac{L}{N+1},\qquad E^{\rm flat}_N=\frac{2}{mh^2}\sin^2\!\left(\frac{\pi}{2(N+1)}\right),\qquad
\Delta E_N=E_N-E^{\rm flat}_N.$$

| 8 qubits, 256 sites | $R_{\rm in}/M=2.2$ | $R_{\rm in}/M=10$ | Decrease |
|---|---:|---:|---:|
| Shell ground energy | 0.0130380469 | 0.0123492286 | 5.28% |
| Flat-box ground energy | 0.0123368519 | 0.0123368519 | 0% |
| Difference between the two minima | 0.0007011950 | 0.0000123767 | 98.23% |

The percentages have different denominators. I divide by the initial total energy in the first row and by the initial excess over the flat box in the last. The difference between the two minima includes the response of the wavefunction. It need not equal the expectation of the potential in either state.

Moving the inner wall outward increases $R$ at every fixed proper distance from that wall. The term $M/(2mR^3)$ decreases at every site and the kinetic matrix stays fixed. Every trial state therefore has a lower energy, so the minimum must fall as well. The exact ground energy decreased in all 39 successive steps on each of the six grids.

### Can the measurements resolve the improvement in VQE?

At an inner radius of $2.2M$ on eight qubits, four-mode Rotosolve reached a state energy $5.39\times10^{-10}$ above the grid minimum. With two modes the gap was $4.55\times10^{-8}$. That is an 84-fold reduction. At the same radius the 256-site and 2,048-site minima differed by $1.51\times10^{-7}$. I use the finer grid as a numerical reference.

For eight Aer repeats, each combining analytic kinetic energy with 1,024 position measurements, the sample standard deviation was $8.09\times10^{-6}$. Three estimates fell below the grid minimum. The variational bound applies to the exact expectation of the prepared state. A finite sample can fluctuate in either direction. At this measurement budget, the readouts alone cannot resolve the 84-fold improvement seen in the statevector.

All three ideal optimizers reached the four-mode minimum. The median number of energy evaluations was 27 for Rotosolve, 31 for parameter-shift SLSQP and 91 for COBYLA. Rotosolve used the fewest calls by this measure. The four-mode matrix is inexpensive to solve classically. I would need to account for the gate cost of the sine transform and hardware noise before making any claim about quantum speedup.

### What did the radiation and telescope tests measure?

The shell calculation gave the spatial ground energy of one particle. In a separate field calculation I supplied the Hawking temperature and measured the occupation of a mode. At $w=M\omega=0.02$ the thermal mean is 1.531. The finite register gives 0.913 with four qubits and 1.526 with eight. More levels help at this end of the spectrum.

At high frequency even a single quantum is rare. For $a=e^{-8\pi w}$ and $D=2^{q/2}$, the probability of observing only the vacuum in all 16 independent repeats of $S$ shots is

$$P_{\rm vac}=\left(\frac{1-a}{1-a^D}\right)^{16S}.$$

At $w=0.60$, $q=8$ and $S=4096$ this probability is 98.17%. The observed string of zeros is entirely plausible for a positive mean occupation.

For the full photon integral I chose $M=2\times10^{12}$ kg, $z_{\max}=5$ and $f=10^{-7}$. The model accounts for 2.02% of the [EGRET residual in the 30–50 MeV band](https://arxiv.org/pdf/astro-ph/0405441#page=4). After matching that band by adjusting the abundance, the model supplies only 5.24% of the 50–70 MeV band. Both bands scale with the same $f$, so the second comparison tests the spectral shape. Other sources contribute to the residual. I omit mass evolution, secondary photons and the Galactic halo. This comparison cannot establish a detection or an abundance bound.

## Conclusion

As I move a shell of fixed proper width away from the black hole, the particle’s ground energy approaches the flat-box value. Confinement accounts for most of the energy in the eight-qubit scan. Subtracting the flat box at the same width makes the dependence on geometry easier to see.

Four sine modes described the ground energy accurately for this system. My next test would fix a target energy error and compare the measurement and gate costs of VQE with the cost of directly solving the classical tridiagonal matrix.

The thermal circuit exposed two different limits, finite occupation levels at low frequency and rare counts at high frequency. A single population fraction could not reproduce both of the first two observed bands. This calculation leaves the question of information loss open because it does not track the evaporation history or correlations across emitted modes.

### Reproduce this edition

I generated the extended tables with Qiskit 2.2.3 and Aer 0.17.2. Keep this environment separate from the newer four-qubit Aer study. Run from the repository root. Tests read the stored data and the following scripts write to a separate directory.

~~~bash
python3.12 -m venv .venv-extended
source .venv-extended/bin/activate
python -m pip install -r lab/requirements-extended.txt
python lab/shell_study.py --out results-extended
python lab/radiation.py --out results-extended
python -m unittest -v lab.test_experiment lab.test_extended
python -m jupyter lab lab/extended.ipynb
~~~

[Strong, Moskalenko & Reimer · EGRET Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4) · [Ballesteros et al.](https://arxiv.org/abs/1906.10113) · [Traschen](https://arxiv.org/abs/gr-qc/0010055) · [Rotosolve](https://arxiv.org/abs/1905.09692)

## Rebuild the lab

From the repository root, use Node.js and the Python environment above to build from the stored tables. The last two tests require Playwright and Chromium. Set CHROME to use a system browser.

~~~bash
npm ci --prefix web/source
python lab/pack.py
node web/source/stellar.cjs
node web/source/research.cjs
node web/source/research-test.cjs
npm install --prefix web/source --no-save --package-lock=false playwright
web/source/node_modules/.bin/playwright install chromium
node web/source/lab-browser.cjs
node web/source/check-course.cjs
~~~
