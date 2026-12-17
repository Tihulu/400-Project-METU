# Additional calculations and numerical checks

**Çağıl Benibol** · MSc student in Physics, [University of Cologne](https://physik.uni-koeln.de/en/)

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](../walkthroughs/) · [Environment](../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *Photon peak training and readout*, open the [notebook](../walkthroughs/further/peak_vqe.ipynb) or the [Python source](../walkthroughs/further/peak_vqe.py).

The [main study](../study/README.md) computes the ground energy at each radius. Here we test whether the order of the calculation matters, examine the precision of circuit measurements and calculate radiation in a separate field model.

[Türkçe](README.tr.md) · [Project](../README.md) · [Archived plots and operators](../notebooks/radius-study.ipynb) · [My sources and slide corrections](sources.md)

**[Study at stellar masses](stellar.md)** · [Notebook](../notebooks/stellar.ipynb) · [Interactive experiment](https://tihulu.github.io/400-Project-METU/lab/#observations). I compare the scale of the shell measurement with uncertainty in an observed mass, test the orbit of Gaia BH3, and measure a separate thermal mode in [96 VQE fits and 96 controls](peak_vqe.csv).

**[Which frequencies did the telescopes measure?](https://tihulu.github.io/400-Project-METU/observatory/?mass=8.54419721439e36#source-bands)** The photon number peak moves from 736.7 Hz at 10 M☉ to 1.715 mHz at the mass of Sgr A*. Open the [comparison notebook](../notebooks/source-bands.ipynb) or [Türkçe defter](../notebooks/source-bands.tr.ipynb) to check the separation from [29 measurements and limits](observatory/README.md#source-bands) for V404 Cyg, Cygnus X-1, Gaia BH3, Sgr A* and M87*. From the project root, run `python further/source_bands.py` to reproduce the frequency ratios.

[Thermal VQE notebook](../notebooks/hawking-vqe.ipynb) · [Four-mode and sampling notebook](../notebooks/modes.ipynb) · [Four new Hawking studies](#hawking-studies) · [VQE measurements](#measurements) · [Try the experiments on GitHub Pages](https://tihulu.github.io/400-Project-METU/reference.html#further)

## How to read the archived plot

On slide 15 of my [2022 presentation](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf), I drew attention to the deviations at small radii. I can now separate three contributions to that plot. **The blue and red calculations used different operators, the red calculation depended on scan order, and some trial states were far above the minimum of their own operator.** The poster model has no threshold at $r=1$. Even if I identify $r$ with the [isotropic coordinate](https://arxiv.org/pdf/gr-qc/9608050#page=4), the throat lies at $r=M/2=2.5$ for this scan.

## Which energy did I ask VQE to find?

[Change M and r](https://tihulu.github.io/400-Project-METU/reference.html#check) · [Interactive slide](https://tihulu.github.io/400-Project-METU/reference.html#presentation-targets) · [Flat-space test](https://tihulu.github.io/400-Project-METU/reference.html#presentation-flat) · [Executed notebook](../notebooks/radial-targets.ipynb) · [Python](radial_targets.py) · [Counts and angles](radial_targets.csv)

I used to compare one blue line with one set of red points. I now give each circuit its own reference. At $M=5$, $r=1$, the scan from $0.1$ has reached step ten. What happens if I change just one line of my code at a time?

$$
\psi_i=1+\frac{M}{2r_i},\quad s_i=\tfrac12\psi_i^{1/4},\quad A_i=\prod_{j=1}^{i}s_j,\quad
K=\tfrac12\sum_a P_a^2,\quad k_0=\lambda_{\min}(K)=\frac{\pi}{16}.
$$

| Target | Hamiltonian | Exact minimum | Ideal VQE | VQE · 1,024 shots |
|---|---|---:|---:|---:|
| Old 2022 code · both errors | $2A_i K$ | 0.04463915 | 0.04463915 | 0.04468274 |
| Halve only | $A_i K$ | 0.02231957 | 0.02231957 | 0.02277730 |
| Reset only · Eq. 12 | $2s_i K$ | 0.26856345 | 0.26856345 | 0.26856345 |
| **Corrected poster · Eq. 5** | $s_i K$ | 0.13428172 | 0.13428172 | 0.13428172 |
| Schwarzschild spatial slice | $K/\psi_i^4$ | 0.00130845 | 0.00130845 | 0.00131356 |

“Old 2022 code” uses the matrix my loop actually produced. Both VQE columns are new Qiskit simulations. The red crosses are the points I could read from the 2022 SLSQP statevector plot. For example, I read about 0.0445 at $r=1$. The last row changes the physical question. For $r=\rho$, $m=1$ and fixed coordinate momenta, the inverse spatial metric $\gamma^{ab}=\psi^{-4}\delta^{ab}$ gives the [quadratic kinetic term](hamiltonian.md). I keep the metric constant within each calculation. This curve describes a test particle on a spatial slice. The radiation spectrum requires a separate field calculation.

I ran [Rotosolve](https://arxiv.org/abs/1905.09692) twice per target, once with exact means and once with samples. All terms share an X basis. Four independent rotations are enough to reach the ground state. There are 12 training settings and a separate readout. Each sampled setting uses 1,024 shots. Each cell reports one run. The [repeated measurement study](https://tihulu.github.io/400-Project-METU/reference.html#measurements) measures the spread for the corrected operator.

I train the two history controls in both directions. The three local targets depend only on $M$ and $r$. Each fit starts from fresh angles. The mass takes all integer values from 0 to 10.

$$
11\times39\times(3+2\times2)=3003,\qquad 2\times3003=6006.
$$

In the CSV, ideal uses exact expectations, sampled uses a fresh readout and theta0 through theta3 are the sampled fit's angles in qubit order. The bins c0 through c15 use the bit order $q_3q_2q_1q_0$. With $U=H_{\rm Had}^{\otimes4}$ the estimator is

$$
\widehat E =\frac{a}{1024}\sum_{b=0}^{15} c_b(U^\dagger K U)_{bb}.
$$

From the repository root with the [notebook environment](../notebooks/README.md)

~~~bash
python further/radial_targets.py --out results/radial_targets.csv
python -m unittest further.test_radial_targets
~~~

**Why set $M=0$?** With the source removed, $\psi=1$ everywhere. The grid and $k_0$ stay fixed. Only the accumulated product still depends on the number of steps. Reverse the scan to see the falling curve reverse direction.

$$
s_i=\frac12,\quad A_i=2^{-i},\quad E_5=\frac{\pi}{32},\quad
E_{12}=E_\Sigma=\frac{\pi}{16},\quad E_i^{\rm old}=2E_i^{\rm half}=\frac{\pi}{8}2^{-i}.
$$

## How I separated the two corrections

In [the original script](../hawkingrad.py#L59-L89), $B=P^2$ and $K=(B_x+B_y+B_z)/2$. For four qubits $k_0=\lambda_{\min}(K)=\pi/16$. I take $s_i=\tfrac12(1+5/(2r_i))^{1/4}$ and start at $r=0.1$. The tenth step is $r=1$.

| Change | Exact minimum | $r=1$ |
|---|---|---:|
| Original loop | $2k_0\prod_{j=1}^i s_j$ | 0.04463915 |
| Halve Pauli coefficients only | $k_0\prod_{j=1}^i s_j$ | 0.02231957 |
| Rebuild at each radius only | $2s_i k_0$ | 0.26856345 |
| Both changes | $s_i k_0$ | 0.13428172 |

[The script](hawkingrad_fixed.py) checks all eight coefficients without executing the archived file. I used noiseless statevector VQE with SLSQP for the final row only. The largest absolute VQE error across [39 radii](PHYS400-39-radius.csv) was $4.59\times10^{-13}$. Run this command from the repository root.

```bash
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
```

[Explore the comparison](https://tihulu.github.io/400-Project-METU/reference.html#normalization) · [Executed notebook](../notebooks/normalization.ipynb) · [Two slides](https://tihulu.github.io/400-Project-METU/reference.html#presentation-normalization)

## What do I calculate in each experiment?

[Equations and experiments](https://tihulu.github.io/400-Project-METU/reference.html#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/reference.html#presentation-equations) · [Guide](../docs/model.md#simulation-map)


| Calculation | Quantity | What I compare |
|---|---|---|
| [Oscillator](../examples/phys400/runhamiltonian.py) | $H=(P^2+Q^2)/2$ | I check the trace normalization with the known value $E_0=1/2$. |
| [Optimizers](optimizers.py) | $\lvert\langle K\rangle-\pi/16\rvert$ | Six methods use exact or sampled means. I score the fitted state before applying $s$. |
| [Width](../notebooks/variable-width.ipynb) · [Lanczos](lanczos.py) | $\lambda_{\min}(K_q)$ | VQE and dense solutions for 4–8 qubits. Classical matrix-free Lanczos extends the grid to 16 qubits. |
| [Reversibility](https://tihulu.github.io/400-Project-METU/reference.html#purity) | $\mathrm{Tr}(\rho_A^2)$ | Purity of two qubits under $e^{-i\tau K}$. The split is a choice of subsystem. |
| [Particle action](hamiltonian.py) · [Modes](modern.py) | $T_\Sigma=K/(m\psi^4)$, $H_{\rm shell}u=(-u''+Mu/R^3)/(2m)$ | Fixed-radius kinetic energy versus a wavefunction spanning the shell. Projected and sampled subspaces approximate the latter. |
| [Waves](scattering.py) · [Packet](wave_packet.py) | $\Gamma_\ell(\omega)$ | Stationary flux transmission and a packet’s transmitted probability averaged over its bandwidth. |
| [Thermal VQE](pair_vqe.py) · [Training](thermal_optimizers.py) | $\langle H_{\rm prep}\rangle$, $\bar n=\langle N_A\rangle$ | I supply $T_H=1/(8\pi M)$, minimize the preparation cost and measure occupation independently. |
| [Horizon](horizon_qft.py) · [Pairs](squeezing.py) | $q=P(-\nu)/P(+\nu)$ at large frequency, $\tanh z=e^{-\omega/(2T_H)}$ | I infer a thermal ratio from a ray model by inverse QFT. In a separate experiment I supply the temperature and create pairs by squeezing. |
| [Spectrum](hawking.py) | $\frac{d^2N}{dt\,d\omega}=\frac{\bar n}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell$ | I combine occupation and transmission for a scalar field over a finite band. The poster energy does not enter the flux. |
| [Particle energy](#particle-lab) | $H_\infty=\alpha E_{\rm local}$ | An electron held at rest and one falling freely through the same radius. |
| [Photons and EGRET](#sky-lab) | $I_i$ | Primary photons from primordial black holes and the extragalactic gamma-ray background in each energy bin. |

## The step I skipped in 2022

I first checked the Fourier matrix and the eight Pauli terms against the printed equations. The factor of two enters between Eqs. 5 and 11. Going back one more step, the inverse metric brings in a power of −4. I derive the spatial and time Hamiltonians separately and compare them on the original grid. I then solve a radial boundary-value problem using two independent coordinates. The [four-qubit VQE](../notebooks/hamiltonian.ipynb) now varies the shape of the radial wavefunction.

I use the paper’s equation numbers as subscripts. $M$ is the source mass and $r$ is my scan parameter. With $G=1$ the same multiplier $s$ appears throughout. Each $B_i$ is the matrix for $P_i^2$ on the grid.

$$
s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad K=\tfrac12(B_x+B_y+B_z).
$$

$$
\begin{aligned}
H_5&=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK,\\[4pt]
H_{11}&=s(B_x+B_y+B_z)=2sK.
\end{aligned}
$$

**Equation 12.** I collected the twelve terms into eight distinct strings. Read from $q_3$ to $q_0$, $I$ leaves a bit alone and $X$ flips it. For instance, $\mathrm{XXII}=X\otimes X\otimes I\otimes I$.

$$
\begin{aligned}
H_{12}=\frac{s\pi}{16}\big[&9\,\mathrm{IIII}+\mathrm{XIII}\\
&+3\,\mathrm{IXII}+3\,\mathrm{IIXI}\\
&+2\,\mathrm{IIIX}+2\,\mathrm{XXII}\\
&+2\,\mathrm{IXXI}+2\,\mathrm{IIXX}\big].
\end{aligned}
$$

**The factor of two enters before the Pauli expansion.** Each denominator of 2 inside the parentheses in $H_5$ is missing in $H_{11}$. That gives $H_{12}=H_{11}=2H_5$ for the same grid and radius. The eigenvalues double and the eigenvectors stay the same.

On the same grid, the spatial metric gives $\gamma^{ij}=\psi^{-4}\delta^{ij}$ with $\psi=1+M/(2\rho)$. Holding $\rho$ fixed gives the third operator $H_{\Sigma,\mathrm{grid}}=K/(m\psi^4)$ for a particle of mass $m$.

$$
\begin{aligned}
k_0&=\min\operatorname{spec}(K)=\pi/16,\\
E_5&=s k_0,\qquad E_{11}=E_{12}=2s k_0,\\
T_0&=k_0/(m\psi^4).
\end{aligned}
$$

[Derivation and results](hamiltonian.md) · [Interactive comparison](https://tihulu.github.io/400-Project-METU/reference.html#hamiltonian) · [Python](hamiltonian.py) · [100 radii](hamiltonian.csv) · [Seven meshes](shell.csv)

## 1 · What the six archived plots preserve

In the four-qubit example I use $H(r)=s(r)K$, with the scale from [Dhaulakhandi and Behera, Eq. 5](https://arxiv.org/pdf/2112.15508#page=2). All eight Pauli terms of the kinetic operator $K$ share the $X$ basis. Checking the 16 sign choices gives $k_0=\pi/16$ for the state $|{+}{-}{+}{-}\rangle$. With $M=5$ in model units, the [blue reference](../hawkingrad.py#L164-L170) and the minimum available to the [VQE loop](../hawkingrad.py#L115-L121) are

$$
s_i=\frac12\left(1+\frac{5}{2r_i}\right)^{1/4},\qquad
E_i^{\rm blue}=s_i k_0,\qquad
E_i^{\rm loop}=2k_0\prod_{j=1}^i s_j .
$$

The [initial coefficients](../hawkingrad.py#L82-L89) represent $2K$. Writing the scaled operator back into `Hp` produces the product. At $r=1$ the blue minimum is **0.134282**. The loop minimum is **0.044639** after stepping up from 0.1 by tenths, or **0.268563** if I start at 1. The variational bound applies separately to each operator.

I calibrated the vertical axis of each PNG in the [original notebook](../hawkingradipytsim.ipynb). The [extraction code](radius_audit.py) checks the image hashes before measuring red marker heights. Of [216 positions](radius_audit.csv), 79 are readable. The rest are blank in `red` because of overlap or insufficient resolution. I used a two-pixel tolerance to compare marker heights. The tolerance reflects image resolution alone.

| Four scans covering $r<1$ | Within two pixels of loop minimum | More than two pixels above |
| --- | ---: | ---: |
| SLSQP · Aer | 0 | 9 |
| SLSQP · statevector refinement | 9 | 0 |
| SPSA · Aer | 9 | 0 |
| SPSA · statevector refinement | 8 | 1 |

At $r=0.2$ I read about **1.84** from SLSQP on Aer. The blue value is 0.188, the loop spectrum spans 0.425–5.099 and the archived fit predicts 0.848. The fit $E=a(b+c/r)^{1/4}$ determines only $a^4b$ and $a^4c$ after taking fourth powers. At $r=0.3$ the SPSA refinement gives about 0.744, close to the first excited energy 0.743. An expectation value alone cannot identify the state.

**Could an optimizer have stayed near its starting point?** I tested a candidate initialization with seed 50, angles in $[-2\pi,2\pi]$ and 1,024 shared $X$-basis samples. Reusing the same random draws after a $2^{-26}$ shift left all 16 perturbed histograms unchanged, even though the exact gradient norm was 0.689. Scaling this starting estimate by the loop factors matches the eight SLSQP Aer points from 0.2 through 0.9 within 0.57 pixels. It misses the first point by 29.2 pixels. The sampler reproduces two saved [oscillator histograms](../workingcopyofharmonicosc.ipynb), but the radial images cannot establish the historical angles, shot count or optimization path.

## 2 · Which optimizer handles fresh samples?

In a [new simulation](optimizers.py), I used ten shared starts (seeds 50–59), 16 angles in $[-\pi,\pi]$ and at most 768 energy calls per fit, including calibration. Each call used an exact expectation or 1,024 fresh samples. I scored the returned angles exactly and with an independent 4,096-shot sample. The [121 rows](optimizers.csv) include the 120 fits and one analytic product state. The table reports the median exact gap $\langle K\rangle-k_0$ across starts.

| Method | Exact training | Sampled training | Sampled fits within 1% of $k_0$ |
| --- | ---: | ---: | ---: |
| SLSQP | 9.93e−10 | 0.588 | 0/10 |
| Shift-SLSQP | 6.30e−5 | 0.00331 | 2/10 |
| COBYLA | 1.84e−6 | 0.162 | 0/10 |
| SPSA | 0.0169 | 0.0132 | 3/10 |
| Rotosolve | 0.000107 | 0.00104 | 10/10 |
| Checked-Rotosolve | 0.000107 | 0.00885 | 1/10 |

Each angle enters one $R_y$ gate. Holding the others fixed gives $E(\delta)=C+A\cos\delta+B\sin\delta$. [Parameter shift](https://arxiv.org/abs/1811.11184) gives the derivative $B=[E(\pi/2)-E(-\pi/2)]/2$. [Rotosolve](https://arxiv.org/abs/1905.09692) also uses $E(0)$ to locate the minimum. My checked variant spends two more calls per sampled update and accepts a move only if the estimated gain exceeds one combined standard error. That heuristic allows 153 proposals instead of 256. The median error increased under this budget. These results concern one circuit and a fixed budget. Device errors are absent.

## 3 · What changes with the encoding?

In the poster example I place the [squared momentum matrix](../docs/model.md) $B=P_d^2$ on three overlapping qubit pairs. Giving each four-point axis its own register takes six qubits. All three axes can then occupy zero momentum together, so **the minimum is zero**. The [width experiment](../notebooks/variable-width.ipynb) instead keeps the overlaps and sets $n=2^{q-2}$ grid points.

Each width defines a different matrix, so rising energies alone cannot establish a continuum limit. I extended that calculation with [Lanczos](https://doi.org/10.6028/jres.045.026). With $F$ the discrete Fourier transform and $D$ the diagonal momentum grid, my [solver](lanczos.py) applies $Bv=F^\dagger D^2Fv$ with orthonormal FFTs along the middle axis of arrays shaped $(1,n,4)$, $(2,n,2)$ and $(4,n,1)$. Half their summed action gives $K_qv$. At $q=16$ a dense real matrix would take 32 GiB. One vector takes 512 KiB. [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html) stores several such vectors, so memory still grows exponentially in $q$.

Across [13 widths](lanczos.csv) I checked two starting vectors and evaluated the residual independently from the analytic diagonals of $B$. The largest relative residual $\lVert K_qv-Ev\rVert_2/|E|$ was $5.95\times10^{-14}$. At $q=4$ through 8, dense diagonalization agreed within $1.47\times10^{-14}$. At $q=16$ I obtained $E=841.235238$ in 217 operator calls on a CPU. A small residual establishes proximity to an eigenvalue. It cannot certify that no lower level exists.

## 4 · What can I learn about information and waves?

In the [notebook](../notebooks/radius-study.ipynb) I use dimensionless time $\tau=st$, evolve $|0000\rangle$ with $U=e^{-i\tau K}$ and trace out the right pair. Only one $XX$ interaction crosses this partition. The left pair has purity $\operatorname{Tr}(\rho_A^2)=1-\tfrac12\sin^2(\pi\tau/8)$. At $\tau=4$ it drops to ½, yet applying $U^\dagger$ to all four qubits returns the initial state with probability one. This partition has no assigned location relative to a horizon.

To study a wave at the horizon, I separately solve the [classical massless scalar equation](scattering.py) outside a Schwarzschild black hole. Here $y=R/M>2$ uses the areal radius, $x=y+2\log(y/2-1)$ and $w=M\omega$. For angular momentum $\ell$,

$$
\frac{d^2u}{dx^2}+
\left[w^2-\left(1-\frac2y\right)
\left(\frac{\ell(\ell+1)}{y^2}+\frac2{y^3}\right)\right]u=0.
$$

I impose unit ingoing amplitude near the horizon and [match the two far-field waves](https://arxiv.org/abs/1308.0018) with incoming amplitude $A$ and reflected amplitude $B_{\rm out}$. The transmitted and reflected flux fractions are $T=1/|A|^2$ and $\mathcal R=|B_{\rm out}/A|^2$. At $w=0.2$, $T$ falls from 0.909 to 0.0344 to 0.0000230 for $\ell=0,1,2$ as the angular barrier grows.

All [90 modes](scattering.csv) satisfy the [analytic lower bound](https://arxiv.org/pdf/0806.2209#page=2) $T\geq\operatorname{sech}^2[(2\ell(\ell+1)+1)/(8w)]$. The largest flux imbalance $|T+\mathcal R-1|$ was $2.28\times10^{-12}$. Moving both boundaries changed $T$ by at most $2.36\times10^{-12}$ in absolute terms. At $w=10^{-5}$, $T_0/(16w^2)=1.000063$, consistent with the [low-frequency limit](https://arxiv.org/pdf/hep-th/9609052#page=2). These tests check classical scattering. They cannot establish thermal emission or black-hole information loss.

## 5 · Counting particles at infinity

The [preprint](sources.md) prompted me to ask what a radiation calculation would need in addition to the VQE energy. I used the classical transmissions above as greybody factors $\Gamma_\ell$. Reciprocity makes the same probabilities applicable to outward propagation. For one real massless scalar and no incoming thermal bath, I **supply** the [Hawking occupation](https://doi.org/10.1007/BF02345020). In natural units $G=c=\hbar=k_B=1$, [summing the magnetic modes](https://arxiv.org/pdf/hep-ph/0309054#page=6) gives the truncated spectrum at infinity

$$
F_N(w)=\frac{d^2N}{dt\,d\omega}\simeq
\frac{\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w)}{2\pi(\exp(8\pi w)-1)},
\quad M\frac{d^2E}{dt\,d\omega}=wF_N(w),\quad w=M\omega.
$$

On this [30-point grid](hawking.csv) the count spectrum peaks at 0.08 and the energy spectrum at 0.12. I integrate $wF_N$ between 0.02 and 0.60, obtaining $M^2P_{\rm band}=7.4011\times10^{-5}$ with trapezoids and $7.4128\times10^{-5}$ with Simpson's rule. That difference tests quadrature only. The limits move in physical frequency when $M$ changes. Higher modes and the rest of the spectrum are omitted. I keep the background fixed and never use the four-qubit energy here. [Explore the spectrum](https://tihulu.github.io/400-Project-METU/reference.html#hawking) · [Source and checks](hawking.py)

## 6 · Can a small circuit reproduce the thermal factor?

I keep the Schwarzschild background and the scattering calculation above. The new ingredient is a state with the right occupation probabilities for a **single** mode. In units $G=c=\hbar=k_B=1$ the input temperature is $T_H=(8\pi M)^{-1}$. Each additional quantum of energy $\omega$ reduces the probability by a factor $q$. I use $b$ qubits for its occupation and $b$ for a copy.

$$
q=e^{-\omega/T_H},\quad D=2^b,\quad
|\Psi_D\rangle=\sqrt{\frac{1-q}{1-q^D}}\sum_{n=0}^{D-1}q^{n/2}|n\rangle_B|n\rangle_A.
$$

This is a finite [thermofield double](https://arxiv.org/abs/1811.11528). The second register purifies the first. I assign no location behind the horizon to it. Writing $n$ in binary makes the amplitudes factor across pairs. I chose the following projector Hamiltonian so that the required pair states have zero cost.

$$
t_j=q^{2^j/2},\qquad |\phi_j\rangle=\frac{|00\rangle+t_j|11\rangle}{\sqrt{1+t_j^2}},\qquad
H_{\rm prep}=\sum_{j=0}^{b-1}(I-|\phi_j\rangle\langle\phi_j|).
$$

Each pair starts in $|00\rangle$. I apply $R_y(\theta_j)$ to its first bit, then a controlled X to the second. For each angle [Rotosolve](https://arxiv.org/abs/1905.09692) uses three ideal Pauli expectation values at $0,\pm\pi/2$ to fit a sinusoid. Since the pairs are independent, one sweep suffices. The resulting cost checks the preparation. For radiation I measure the number operator on A, then multiply its mean by the angular transmission sum.

$$
N_A=\sum_{j=0}^{b-1}2^j\frac{I-Z_j}{2},\qquad
\langle N_A\rangle_D=\frac{q}{1-q}-\frac{Dq^D}{1-q^D}.
$$

$$
F_N^{(D)}=\frac{\langle N_A\rangle_D}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell,\qquad F_E^{(D)}=\omega F_N^{(D)}.
$$

For the default **six qubits**, $D=8$. Across 30 frequencies the largest absolute discrepancy between the ideal circuit and the finite prediction was $1.34\times10^{-15}$ or less. At $M\omega=0.02$ I got 1.38508 instead of the unlimited 1.53115. The missing tail explains the 9.54% deficit. With four bits per register the analytic deficit drops to 0.34%. An independent 8,192-shot readout at the original six qubits gave 1.35388. Sampling uncertainty and the cutoff are different effects.

Using the ideal circuit mean and the same trapezoid rule I obtain $M^2P_{\rm band}=7.3964571\times10^{-5}$, about 0.063% below the unbounded Bose result on the same grid. The law for $T_H$ and the transmission factors are inputs. This calculation tests the representation of a thermal mode. It gives no independent derivation of the Hawking temperature or evidence of information loss.

[Executed notebook](../notebooks/hawking-vqe.ipynb) · [Source](pair_vqe.py) · [Data](pair_vqe.csv) · [Change the cutoff](https://tihulu.github.io/400-Project-METU/reference.html#thermal-vqe) · [Tests](test_pair_vqe.py)

## 7 · What do we gain by changing the basis?

For the radial shell I estimated four diagonal energies and six energies of equal superpositions. The matrix is real and symmetric, so the off-diagonal entries follow directly.

$$
|+\rangle_{ij}=\frac{|i\rangle+|j\rangle}{\sqrt2},\qquad H_{ij}={}_{ij}\langle+|H|+\rangle_{ij}-\frac{H_{ii}+H_{jj}}2.
$$

The four-mode result is 0.007884176710, compared with 0.007884175626 on the full 16-site grid. Its error is about 50 times smaller than in the two-mode VQE. I also ran a sample-based diagonalization on the measured sites. At 64 shots, adding two sites by a residual test often recovered the whole basis. The median alone hides the failures. See the 90th percentile in the [full comparison](modern.md). All these tests used local simulations.

[Notebook](../notebooks/modes.ipynb) · [Source](modern.py) · [Data](modern.csv) · [Adjust the shot budget](https://tihulu.github.io/400-Project-METU/reference.html#sampling) · [Tests](test_modern.py)

<a name="hawking-studies"></a>

## 8 · Where does the thermal factor come from?

In 2022 I minimized the energy of a test particle. For Hawking radiation I need a different question. **If a distant observer sees a wave of one frequency, what frequencies did it contain before the collapse?** The energy from the original VQE never enters this calculation. I use $G=c=\hbar=k_B=1$ and $w=M\omega$ throughout.

I follow [Traschen’s late-time approximation](https://arxiv.org/pdf/gr-qc/0010055#page=21). Let $u$ label outgoing rays and $v$ incoming rays. The last escaping ray has limiting label $v_H$. With surface gravity $\kappa=1/(4M)$, tracing a late wave backwards gives, up to a constant phase,

$$
z=\kappa(v_H-v)\propto e^{-\kappa u},\qquad
e^{-i\omega u}\propto z^{ia},\qquad a=\omega/\kappa.
$$

For incoming frequency $\Omega>0$, $e^{-i\Omega v}\propto e^{+i\nu z}$ with $\nu=\Omega/\kappa$. Its Fourier coefficient therefore uses the **minus** sign. I apply a smooth numerical window $e^{-z}$. On the half-line this gives a useful check on the [frequency mixing](https://arxiv.org/pdf/gr-qc/0010055#page=22).

$$
F_\pm(\nu)=\int_0^\infty e^{-z}z^{ia}e^{\mp i\nu z}\,dz
=\frac{\Gamma(1+ia)}{(1\pm i\nu)^{1+ia}},
\qquad
\log\frac{|F_-|^2}{|F_+|^2}=-4a\arctan\nu
\xrightarrow{\nu\to\infty}-2\pi a .
$$

I load the amplitudes on $0<z<20$ classically and simulate an inverse quantum Fourier transform (QFT). For bins $k=12,\ldots,64$ I fit the log ratio to $c_0+c_1/\nu+c_3/\nu^3$ with $\nu=2\pi k/20$. The free intercept gives $q=e^{c_0}$ and $MT=-w/c_0$. At $w=0.12$ the 14-qubit statevector gives **0.0397864**, close to $1/(8\pi)=0.0397887$. The logarithmic ray relation and surface gravity are physical inputs. The finite window, grid and extrapolation limit the precision.

**What if I only have counts?** With 8,192 simulated shots at that frequency I expect about 19 of the 53 negative-frequency bins to be empty. I fit the sign counts in each pair with a conditional binomial likelihood using the arctangent above. At $w=0.60$ none of 64 repeats gave a finite positive temperature at this budget. Blank entries in the table record that failure.

I pass the **ideal** fitted $q$ at each frequency to the six-qubit VQE in `6, then use the classical transmissions in `4. On the same grid and with the same trapezoid rule as `5 I get $M^2P_{\rm band}=7.39667\times10^{-5}$. Removing the eight-level cutoff while keeping the fitted ratios gives $7.40135\times10^{-5}$. The comparison separates the occupation cutoff from the Fourier fit.

[Notebook](../notebooks/horizon-qft.ipynb) · [Code](horizon_qft.py) · [Fits](horizon_qft.csv) · [Counts](horizon_counts.csv) · [Spectrum](horizon_flux.csv) · [Tests](test_horizon_qft.py)

## 9 · Is VQE worth the shots here?

For a controlled comparison I go back to the known $q=e^{-8\pi w}$ of `6. The pair amplitudes give the exact angles directly. With three bits per register I need only three rotations and three CX gates.

$$
\theta_j=2\arctan\!\left(q^{2^j/2}\right),\qquad
\epsilon=\left|n_{\rm estimate}-\langle N_A\rangle_8\right|.
$$

I sampled the ideal $X,Y,Z$ measurements at five frequencies with 3,456 or 27,648 training shots. Each optimizer gets the same 64 starting points. Here are the median absolute errors at $w=0.12$ with the larger budget. I evaluate the fitted state exactly first, then estimate its occupation again with 8,192 independent shots. Both columns use the same finite target, 0.051525.

| Preparation | Training settings | Exact evaluation after fit | Final readout |
|---|---:|---:|---:|
| Direct angles | 0 | 0 | 0.00189 |
| Parallel pair fits | 9 | 0.00183 | 0.00220 |
| [Parameter-shift descent](https://arxiv.org/abs/1811.11184) | 216 | 0.00215 | 0.00330 |
| [SPSA](https://doi.org/10.1109/9.119632) | 216 | 0.00438 | 0.00482 |
| Serial [Rotosolve](https://arxiv.org/abs/1905.09692) | 27 | 0.00628 | 0.00635 |

I would use the direct angles for this state. For the parallel fit I keep each pair’s cost separate and shift all three angles at once. Three angle settings in three bases suffice because the pairs are independent. Coupling them would invalidate that shortcut. Even the direct circuit has sampling error in the last column.

[Notebook](../notebooks/thermal-optimizers.ipynb) · [Code](thermal_optimizers.py) · [All 45 comparisons](thermal_optimizers.csv) · [Tests](test_thermal_optimizers.py)

## 10 · What changes if I create the pairs from vacuum?

I can also start in the vacuum and simulate [two-mode squeezing](https://arxiv.org/pdf/2209.09980#page=3). I supply the Hawking scale through the squeezing strength $s$ (called `r` in the CSV). Here $a$ and $b$ annihilate a quantum in their respective modes.

$$
|\Psi\rangle=e^{sG}|0,0\rangle,\qquad
G=a^\dagger b^\dagger-ab,\qquad \tanh s=e^{-4\pi w}.
$$

$$
G|n,n\rangle=(n+1)|n+1,n+1\rangle-n|n-1,n-1\rangle .
$$

Every step preserves equal occupations. I encode the common $n$ in Gray code so neighbours differ by one bit. I split the transitions by even or odd starting level and alternate half, full and half steps [symmetrically](https://arxiv.org/pdf/1901.00564#page=9). After decoding to binary, CX gates map $|0,n\rangle$ to $|n,n\rangle$.

At $w=0.02$ I get four different mean occupations.

| Calculation | Mean |
|---|---:|
| Six-qubit circuit, 32 steps, 393 CX before routing | 1.480198 |
| Exact exponential of the eight-level generator | 1.481605 |
| Keep the first eight levels of the infinite state and renormalize, as in `6 | 1.385084 |
| Infinite state, $\sinh^2 s$ | 1.531149 |

**The order matters.** Cutting the generator removes the transition from 7 to 8 throughout the evolution. Projecting the final state changes only the result at the end. Taking smaller steps brings the first row towards the second. I vary the number of levels separately to study the cutoff.

[Notebook](../notebooks/squeezing.ipynb) · [Code](squeezing.py) · [90 circuits](squeezing.csv) · [Tests](test_squeezing.py)

## 11 · How much of a wave packet reaches the far side?

The other factor in the spectrum is transmission. I launch a Gaussian packet from the horizon side of the [scalar barrier](https://arxiv.org/pdf/0806.2209#page=1). In the coordinates $x=r_*/M$ and $y=R/M$ of `4, the stationary equation is

$$
(-\partial_x^2+U_\ell)u=w^2u,\qquad
U_\ell=\left(1-\frac2y\right)
\left(\frac{\ell(\ell+1)}{y^2}+\frac2{y^3}\right).
$$

The potential is diagonal in position and the kinetic term in momentum. With $F$ the negative-exponent Fourier transform, one [split-operator step](https://arxiv.org/pdf/0801.2986#page=2) is

$$
e^{-iU_\ell\Delta\tau/2}F^\dagger e^{-ik^2\Delta\tau}F e^{-iU_\ell\Delta\tau/2}.
$$

Here $\tau$ is an auxiliary parameter for scattering. Physical Schwarzschild time would require the relativistic wave equation. I simulate one step with Qiskit and use classical FFTs for the long runs. After the packets separate I sum the probability at $x\ge0$. I compare it with the stationary transmission averaged over the incoming momentum distribution.

At $w=0.12$, $\ell=0$ the narrow packet on a 12-qubit grid gives **0.481854** after 22,000 steps. The independent average gives **0.481857** and the single-frequency value is 0.482123. For $\ell=2$ the transmission is so small that the initial Gaussian tail matters. Moving the packet centre from $-480$ to $-640$ changes the result from $3.47503\times10^{-7}$ to $3.46675\times10^{-7}$ (see the [extra check](wave_packet.py#L22-L32)). This experiment measures what fraction of an incident wave gets through. Emission requires the separate mode calculation.

[Notebook](../notebooks/wave-packet.ipynb) · [Code](wave_packet.py) · [30 scattering runs](wave_packet.csv) · [Tests](test_wave_packet.py)

<a name="measurements"></a>

## 12 · Can more shots fix a readout error?

[Change the settings](https://tihulu.github.io/400-Project-METU/reference.html#measurements) · [Run the notebook](../notebooks/measurements.ipynb) · [Plot the data](plot_measurements.py)

I let the optimizer see only counts. Once it chose the angles, I measured the fitted circuit again. I used $S=256$, $1{,}024$ or $4{,}096$ shots **per circuit setting**. Each point in the plots summarizes repeated fits, including that final independent readout. The bands cover the 10th to 90th percentiles across runs. They describe the spread I would expect on repeating an experiment.

### Six qubits · occupation of one field mode

I took $q$ from the [14-qubit Fourier calculation](horizon_flux.csv) in §8 and held it fixed at each frequency. The sampling starts with the six-qubit preparation in §6. I used the parallel Rotosolve update from §9. Three angle settings in each of the $X,Y,Z$ bases cost $9S$ shots. A further $S$ shots in $Z$ give counts $c_n$ for occupations $n=0,\ldots,7$ on register A. I use the same classical transmission factors as before.

$$
\widehat n=\frac{1}{S}\sum_{n=0}^7 n c_n,\qquad
M\frac{dP}{d\omega}=\frac{w\widehat n}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w).
$$

I repeated each fit 24 times in Qiskit Aer. In one set of runs, each measured bit independently flips with probability $p=0.01$ during **both training and readout**. In the other, $p=0$. I left the gates ideal. This is a controlled simulation with a known error probability.

![Measured field occupation across frequencies and shot budgets, with and without a simulated readout error](measurements.png)

The three bits carry weights 1, 2 and 4. Even if I prepare vacuum perfectly, the expected reading at 1% error is $7p=0.07$. For a fitted state of mean occupation $n_{\rm fit}$ I get

$$
\eta=1-2p,\qquad
\mathbb E[\widehat n\mid n_{\rm fit}]=\eta n_{\rm fit}+7p,\qquad
\widehat n_{\rm corr}=\frac{\widehat n-7p}{\eta}.
$$

I keep negative corrected estimates. They can occur when the observed mean falls below the expected vacuum offset. Replacing them by zero would bias the average upwards.

**Why does a residual error survive?** During training a single measured sign is attenuated by $\eta$, a product of two by $\eta^2$. With $t_j=q^{2^j/2}$ the expected cost for pair $j$ becomes

$$
x_j=\frac{2t_j}{1+t_j^2},\qquad z_j=\frac{1-t_j^2}{1+t_j^2},
$$

$$
\mathbb E[C_j(\theta_j)]=\frac34-
\frac{\eta^2+2\eta z_j\cos\theta_j+2\eta^2 x_j\sin\theta_j}{4}.
$$

Its minimum shifts to $\theta_j^\star=\operatorname{atan2}(\eta x_j,z_j)$. Substituting these angles into $n_{\rm fit}=\sum_{j=0}^2 2^j\sin^2(\theta_j^\star/2)$ gives a useful **infinite-shot prediction**. At $w=0.12$ and $p=0.01$ the raw mean tends to 0.118725. Correcting only the final measurement gives 0.049719, while the eight-level target is 0.051515. The fitted angles still carry the training error.

[Simulation](field_shots.py) · [180 summaries](field_shots.csv) · [4,320 final histograms](field_counts.csv)

### Four qubits · energy of the test particle

For comparison I went back to the corrected poster matrix $H=sK$ at $M=5$. The eight Pauli strings share an $X$ basis. For one outcome $b_3 b_2 b_1 b_0$ let $u_j=(-1)^{b_j}$. I evaluate the entire sum on each outcome, preserving the correlations between terms.

$$
E(b)=\frac{s\pi}{32}\left[9+u_3+3u_2+3u_1+2u_0+
2(u_3u_2+u_2u_1+u_1u_0)\right],\qquad
\widehat E=\frac1S\sum_b c_b E(b).
$$

I varied the four angles one at a time in the order $0,2,1,3$. This takes $12S$ training shots and $S$ fresh shots in $X$. I sampled Qiskit statevector probabilities with ideal gates and readout, repeating each fit 32 times at each of the 39 radii. Each row of the [radius table](radius_shots.csv) includes the first repeat’s 16 counts and fitted angles.

At $r=1$ the first 256 shots gave `0001` once, `0100` four times and `0101` 251 times. All other outcomes had zero counts. I get

$$
\widehat E = \frac{s\pi}{32}\frac{16+4(10)+251(2)}{256}=0.146346.
$$

The medians across the 32 fits were 0.139265, 0.135200 and 0.134593 in order of increasing budget. The exact minimum is 0.134282. Here every string already represents an eigenvalue, so even one shot must give at least the minimum. This check relies on the shared measurement basis.

[Particle simulation](radius_shots.py) · [Exact minima](PHYS400-39-radius.csv) · [Measurement notebook](../notebooks/measurements.ipynb)

<a name="particle-lab"></a>

## 13 · What does a stationary observer measure as an electron falls past?

[Change the particle and distance](https://tihulu.github.io/400-Project-METU/reference.html#particle-lab) · [Notebook](../notebooks/particle.ipynb) · [Calculator](particle.py) · [15 radii](particle.csv)

Here I use the areal radius $R>R_s=2GM/c^2$. With $\alpha=\sqrt{1-R_s/R}$, a stationary observer measures radial momentum $\alpha p_R$ and transverse momentum $L/R$. The [Schwarzschild time Hamiltonian](https://arxiv.org/pdf/1801.02378#page=5) gives the energy at infinity, including rest energy.

$$
H_\infty=\alpha E_{\rm local}
=\alpha\sqrt{m^2c^4+c^2\left(\alpha^2p_R^2+L^2/R^2\right)}.
$$

At $R=2R_s$ an electron held at rest has $H_\infty=361.33$ keV. An electron falling radially from rest at infinity keeps $H_\infty=511.00$ keV all the way down. The observer at that same radius measures **722.66 keV** as it passes. Changing $R$ at fixed local momentum compares different preparations.

The calculator treats the particle classically and neglects spin and electromagnetic forces. The default black hole has ten solar masses. The last example sets a custom particle mass in $\mathrm{eV}/c^2$, a proper distance of 50 km from the horizon at constant Schwarzschild time and a transverse momentum of $2000\,\mathrm{eV}/c$.

```bash
python further/particle.py --particle electron --x 2
python further/particle.py --particle electron --x 2 --energy-ev 510998.95069
python further/particle.py --particle 1.5e6 --proper-m 50000 --p-transverse 2000
```

<a name="sky-lab"></a>

## 14 · How bright would a population of primordial black holes be?

[Change the population](https://tihulu.github.io/400-Project-METU/reference.html#sky-lab) · [Notebook](../notebooks/sky.ipynb) · [Photon transmission](photon_barrier.py) · [Sky integral](sky.py) · [Results](sky.csv)

I recalculated the [transmission probabilities](photon_barrier.csv) for spin 1. Photons have two polarizations and their first radiating mode has $\ell=1$. For emitted energy $E'$ and $w=GME'/(\hbar c^3)$, my primary photon rate per black hole is

$$
Q_\gamma(E')=\frac{d^2N}{dt\,dE'}\simeq
\frac{2\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell(w)}
{2\pi\hbar[\exp(8\pi w)-1]}.
$$

I take a fraction $f$ of today's cold dark matter density $\rho_{\rm DM}$ in holes of one mass $M$. With the [expansion rate](https://arxiv.org/abs/1807.06209) $H(z)=H_0\sqrt{0.315(1+z)^3+0.685}$, I [sum over redshift](https://arxiv.org/abs/1906.10113) and integrate over each observed energy bin.

$$
I_i=\frac{cf\rho_{\rm DM}}{4\pi M}
\int_{E_i}^{E_{i+1}}dE\int_0^5\frac{Q_\gamma((1+z)E)}{H(z)}\,dz.
$$

For $M=2\times10^{12}$ kg and $f=10^{-7}$ I get $3.39\times10^{-7}$ photons $\mathrm{cm}^{-2}\,\mathrm{s}^{-1}\,\mathrm{sr}^{-1}$ at 30–50 MeV, **2.02%** of the EGRET residual. I omit the Galactic halo, mass evolution, absorption and secondary photons. This comparison alone establishes neither a detection nor a confidence limit. Compare `vqe` and `sampled` with `shared`, the analytic result over the circuit's frequency range. Only the occupation comes from the simulations.

**Data credit.** I transcribed the first ten rows of [Strong, Moskalenko & Reimer (2004), Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4) into [egret.csv](egret.csv). Columns 1–3 give the bins, the fitted extragalactic background for $10^\circ<|b|<80^\circ$ and fractional systematics. I also include the all-sky “Total” fit to the same observations. The intensities and statistical errors already include the table's $10^{-6}$ factor.

<a name="reproduce-the-four-calculations"></a>

<a name="reproduce-the-five-calculations"></a>

## Reproduce the calculations

From the repository root in an activated [Python 3.12 environment](../notebooks/README.md), run the following in Bash. The notebooks use the bundled tables and repeat selected calculations. The commands below regenerate all 23 tables and the two versions of the measurement plot in `results/`. The `--flux` option in `horizon_qft.py` reads [the bundled scattering table](scattering.csv). The [notebook requirements](../notebooks/requirements.txt) include Qiskit Aer 0.17.2 for `field_shots.py`, which reads [the bundled Fourier results](horizon_flux.csv). `sky.py` reads the bundled `photon_barrier.csv`, `horizon_flux.csv`, `field_shots.csv` and `egret.csv`. The 23 outputs exclude the published data in `egret.csv`.

```bash
python -m pip install -r notebooks/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
mkdir -p results
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
python further/hamiltonian.py --out results
python -m unittest discover -s further
python further/radius_audit.py --out results/radius_audit.csv
python further/optimizers.py --check
python further/optimizers.py --out results/optimizers.csv
python further/lanczos.py --max-q 16 --out results/lanczos.csv
python further/scattering.py --out results/scattering.csv
python further/hawking.py --input results/scattering.csv --out results/hawking.csv
python further/pair_vqe.py --input results/scattering.csv --out results/pair_vqe.csv
python further/modern.py --out results
python further/horizon_qft.py --out results/horizon_qft.csv \
    --readout results/horizon_counts.csv --flux results/horizon_flux.csv
python further/thermal_optimizers.py --out results/thermal_optimizers.csv
python further/squeezing.py --out results/squeezing.csv
python further/wave_packet.py --out results/wave_packet.csv
python further/field_shots.py --out results/field_shots.csv --counts results/field_counts.csv
python further/radius_shots.py --out results/radius_shots.csv
python further/radial_targets.py --out results/radial_targets.csv
python further/particle.py --out results/particle.csv
python further/photon_barrier.py --out results/photon_barrier.csv
python further/sky.py --mass-kg 2e12 --fraction 1e-7 --out results/sky.csv
python further/plot_measurements.py --input results/field_shots.csv --out results/
python -m jupyterlab notebooks/radius-study.ipynb
```

`--check` validates the bundled optimizer angles, probabilities, counts and energies against Qiskit and the Fourier matrix. Compare the energies and residuals with the tables here. The first ten tables have 39, 100, 7, 216, 121, 13, 90, 30, 30 and 9 data rows in command order. The three Fourier tables have 15, 10 and 30 rows, followed by 45 optimizer comparisons, 90 squeezing circuits and 30 packet runs. Next come 180 field summaries, 4,320 field count records and 117 radius summaries. The radial target table adds 3,003 rows. The final three tables cover 15 radii, 532 photon frequencies and 10 observed energy bins. The last digits and optimizer paths can vary across platforms.
