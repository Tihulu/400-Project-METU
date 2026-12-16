# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry

**English** · [Türkçe](README.tr.md) · Çağıl Benibol · METU Physics · PHYS 400

**[Try the corrected 2022 experiment](https://tihulu.github.io/400-Project-METU/#corrected)** · [Paper (PDF)](2022/paper/Corrected-PHYS400.pdf) · [Notebook](notebooks/normalization.ipynb) · [Run the code](2022/)

What is the lowest kinetic energy of a test particle at a given radius? I used two methods and got different curves. To see why, set the source mass to $M=5$ and visit $r=1$, $0.1$ and $1$ in that order. The old loop gives a different energy on the second visit to $r=1$. The corrected model gives **0.134281723** in model units both times.

## The 2022 experiment, corrected in 2026

1. **Build the reference.** Four qubits hold 16 amplitudes. The squared momentum operators $B_x$, $B_y$ and $B_z$ act on overlapping pairs of qubits. Their half-sum is $K=(B_x+B_y+B_z)/2$.
2. **Match the Pauli terms.** The active coefficients in my [2022 script](hawkingrad.py#L82-L89) represented $2K$. Halving all eight gives the same $K$ used in the matrix calculation.
3. **Reset at each radius.** Compute $s_i=\frac12(1+M/(2r_i))^{1/4}$ and start from the unchanged $K$. This gives $H_i=s_iK$ each time. The old loop multiplied the factors from every earlier radius into the current matrix.
4. **Compare the two solvers.** I diagonalized each matrix and independently minimized the circuit energy with a variational quantum eigensolver (VQE). Across [39 noiseless simulations](further/PHYS400-39-radius.csv), the largest absolute difference was $4.59\times10^{-13}$.

This checks that the two solvers agree on the same finite matrix. The fourth root is a model assumption. Predicting radiation takes a separate field calculation. [Compare the fixes one at a time](https://tihulu.github.io/400-Project-METU/#normalization) · [See the original poster and slides](#the-2022-archive)

## Related studies

[Interactive study guide](https://tihulu.github.io/400-Project-METU/#studies) · [Read the PDFs online](https://tihulu.github.io/400-Project-METU/#papers) · [Installation](#reproduce-the-results)

| Experiment | What changes? | Materials |
|---|---|---|
| [Particle in a shell](https://tihulu.github.io/400-Project-METU/lab/) | Hold the proper width fixed and move both walls. Can four qubits resolve the energy shift? | [Report](lab/report.pdf) · [Notebook](lab/walkthrough.ipynb) · [Code](lab/README.md) |
| [Waves in curved space](https://tihulu.github.io/400-Project-METU/2026/cavities/) | Replace the particle with a field. Which wave distinguishes two geometries with matching frequency ratios? | [Paper](2026/paper/Matched-Cavities.pdf) · [Notebook](2026/PHYS400-2026.ipynb) · [Data](2026/) |
| [Kerr spacetime](https://tihulu.github.io/400-Project-METU/2026/) | Add rotation. How does reversing the particle’s angular momentum affect its energy? | [Paper](2026/kerr/paper/Kerr-VQE.pdf) · [Notebook](2026/kerr/Kerr-VQE.ipynb) · [Data](2026/kerr/) |
| [Optimizers](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab) | Compare six methods with the same starts and a fixed budget. | [Notebook](lab/budget.ipynb) · [Plan a measurement](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) |
| [Hawking radiation](https://tihulu.github.io/400-Project-METU/#thermal-vqe) | Estimate a thermal mode’s occupation and include transmission through the curvature barrier. | [Notebook](notebooks/hawking-vqe.ipynb) · [Equations](further/README.md#hawking-studies) |
| [From a measured mass to a prediction](https://tihulu.github.io/400-Project-METU/lab/#observations) | Use the same mass for two observables, a particle energy and a photon peak. | [Notebook](notebooks/stellar.ipynb) · [Calculations](further/stellar.md) |
| [Hawking Observatory](https://tihulu.github.io/400-Project-METU/observatory/#source-bands) | Compare telescope bands with predicted peaks for five systems. | [Notebook](notebooks/source-bands.ipynb) · [29 measurements and limits](further/observatory/sources.csv) |

For a worked example, [compare Sgr A* with the predicted peak](https://tihulu.github.io/400-Project-METU/observatory/?mass=8.54419721439e36#source-bands). The reported fluxes and upper limits constrain the astrophysical sources. These data do not establish a Hawking detection.

## Project guide and earlier calculations

I graduated from Middle East Technical University (METU) in 2022 with this PHYS 400 project. I’m now pursuing an [MSc in Physics at the University of Cologne](https://physik.uni-koeln.de/en/). My original question was about the energy of a test particle. I’ve since added the spherical shell model, Hawking radiation experiments and comparisons with astronomical observations.

[Website](https://tihulu.github.io/400-Project-METU/) · [50-slide presentation](https://tihulu.github.io/400-Project-METU/#presentation) · [Equations](https://tihulu.github.io/400-Project-METU/#equations) · [Which simulation?](#simulation-map) · [Five targets](#radial-targets) · [2022 results](https://tihulu.github.io/400-Project-METU/#runs) · [VQE measurements](https://tihulu.github.io/400-Project-METU/#measurements)

**2022 graduation project** · Department of Physics, METU · PHYS 400  
Undergraduate project advisor · Dr. Osman Barış Malcıoğlu

**How does the lowest kinetic energy of a test particle change as I vary the radius?** For my PHYS 400 project I took a finite model inspired by the Schwarzschild geometry. I fixed the black hole mass at $M=5$ in code units, chose 39 values of $r$ and tried to get the same answer twice. I diagonalized a matrix with NumPy and minimized a circuit’s mean energy with a variational quantum eigensolver (VQE) in Qiskit.

The four qubits on my poster encode a state with sixteen amplitudes. The radius is a number I supply before each run. Each point is a separate, static calculation. The vertical axis measures the energy of the encoded particle model. The curves disagreed, and going back through the equations helped me understand why.

[Two worked examples](examples/phys400/two-scripts.ipynb) show the oscillator and the radius scan side by side. You can [run the scripts](examples/phys400/README.md), [derive the Hamiltonian](notebooks/hamiltonian.ipynb) or [follow the circuit from position space to a measurement](notebooks/bases-to-device.ipynb).

> [!WARNING]
> I kept the original scripts for comparison. In [hawkingrad.py](hawkingrad.py#L75-L89) I gave the circuit twice the reference operator and [carried each multiplier into the next step](hawkingrad.py#L115-L121). In [runhamiltonian.py](runhamiltonian.py) I used raw Pauli traces for the oscillator. Dividing by $2^4=16$ changes the minimum from $8$ to $1/2$. For new runs use [the corrected radial scan](examples/phys400/hawkingrad.py) and [the corrected oscillator](examples/phys400/runhamiltonian.py).

[Hawking radiation](https://arxiv.org/abs/2112.15508) led me to the paper. Information loss was the question I raised on [slide 3](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf). My 2022 calculation stopped at energy versus radius. I added a [scalar radiation spectrum](https://tihulu.github.io/400-Project-METU/#hawking) later using a separate thermal law and transmission probabilities.

For example, at $M=5$, $r=1$, the poster model gives **0.134282 in model units**. The ground state has three squared-momentum contributions, $0,\pi/8,0$. The middle one cannot vanish while both neighbors are zero because they share qubits. [Try changing the four signs](https://tihulu.github.io/400-Project-METU/#paper). With three independent registers the minimum drops to zero. This is the part of the result I find most useful for understanding the encoding.

**Related experiments.** [Hold an electron still, then let one fall past](https://tihulu.github.io/400-Project-METU/#particle-lab). The two have different energies at the same radius. [Carry the black hole mass into the EGRET comparison](https://tihulu.github.io/400-Project-METU/#sky-lab). Which photons enter the observed bands when I switch from a stellar mass to a primordial black hole? [Run either circuit with Qiskit](#what-can-i-run-on-a-quantum-processor).

## What I took from the paper

| Dhaulakhandi & Behera (2021) | My 2022 project |
| --- | --- |
| [Eqs. 5–12](https://arxiv.org/pdf/2112.15508#page=2) give the model, Fourier grid and Pauli representation. | I built the matrix in NumPy and used the Pauli terms in Qiskit. The two forms differ by a factor of two already in the paper. |
| The authors compared three trial circuits with SPSA and scanned mass and distance. | I first tested an oscillator with a known ground energy. Then I fixed $M=5$ and compared SLSQP with SPSA on a radius scan. |
| [Section V](https://arxiv.org/pdf/2112.15508#page=4) uses fitted energies and known mass laws to plot temperature and power. | I stopped at energy versus radius and fitted one curve. I can check the fourth-root shape directly from the operator. |

In Section V the authors fit the first curve at fixed $r$ and the second at fixed $M$. I use different letters for their fit parameters. Recovering a mass requires knowing the radius and the fit. The temperature and power laws enter separately, in natural units.

$$
\begin{aligned}
E(M)&=a(b+cM)^{1/4}, & E(r)&=A(B+C/r)^{1/4},\\
M&=\frac{(E/a)^4-b}{c}, & T_H&=\frac{1}{8\pi M},\quad P\propto M^{-2}.
\end{aligned}
$$

A quick check explains why I keep the radiation calculation separate. Change $(M,r)$ from $(5,5)$ to $(10,10)$. Both give the **same matrix** and the same minimum, 0.108648, because the scale depends on $M/r$. The Hawking temperature at infinity, $T_H=1/(8\pi M)$ in natural units, halves. I need additional physics to predict a spectrum. [Equations, assumptions and sources](further/sources.md)

<a id="simulation-map"></a>

## Which equation does each calculation use?

I use the equation numbers from [Dhaulakhandi and Behera](https://arxiv.org/pdf/2112.15508#page=2). Eq. 5 specifies the kinetic energy of the model. Eq. 12 tells me which Pauli measurements reproduce **the matrix printed in Eq. 11**. I can use either diagonalization or VQE on either matrix. A comparison of solvers only makes sense at the same normalization.

| Equation | Purpose | What I use in the calculation |
|---|---|---|
| 1–4 | Specify the geometry and relate the two radii | $R=\rho(1+M/(2\rho))^2$ relates areal and isotropic radii. I use $G=c=1$. |
| 5 | Choose a kinetic energy at a fixed input radius | $H_5=s\sum_a P_a^2/2$, $s=\tfrac12(1+M/(2r))^{1/4}$ |
| 6–10 | Build the finite position and momentum matrices | $Q_{jj}=\sqrt{\pi/(2N)}(j-N/2)$, $P=F^\dagger QF$, $B=P^2$ |
| 11 | Place three copies of B on neighboring pairs | $H_{11}=s(B_x+B_y+B_z)=2sK$ |
| 12 | Write that matrix as measurable Pauli strings | $H_{12}=\sum_W c_W W=H_{11}$, $c_W=\mathrm{Tr}(W H_{11})/16$ |
| 13–14 | Bound the exact mean energy of a normalized trial state | $\langle H\rangle_\theta=\sum_n p_n E_n\ge E_0(H)$, $\sum_n p_n=1$ |
| 15–16 | Prepare the paper’s trial states | The paper gives $U_3$ and CNOT. My archived radius notebook uses $R_y$ and CZ. |

The paper’s inner factors of ½ disappear between 5 and 11. The Pauli expansion in 12 preserves the spectrum of 11. With my four-qubit grid, $K=(B_x+B_y+B_z)/2$ and $k_0=\lambda_{\min}(K)=\pi/16$. For the poster I use $H_5^{(d)}=H_{12}/2=sK$.

[Compare five targets](https://tihulu.github.io/400-Project-METU/#check) · [Open slide 9](https://tihulu.github.io/400-Project-METU/#presentation-equations) · [Full equations, including the gates](https://tihulu.github.io/400-Project-METU/#equations)

For the 2022 plots, blue is the matrix reference $s_i k_0$. The red VQE points came from a loop whose operator minimum was $2k_0\prod_{j=1}^i s_j$. In my [poster notebook](notebooks/VQE.ipynb) I fit $K$ once per optimizer and scale the result. In the [independent check](notebooks/normalization.ipynb) I restart VQE at each radius. The thermal experiments measure mode occupation and flux separately.

[Simulation guide with code and outputs](docs/model.md#simulation-map)

## Did I give both calculations the same Hamiltonian?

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

At $M=5$, $r=1$, the minimum of $K$ is $\pi/16$. Multiplication by $s$ gives **0.13428172** for $H_5$. Both $H_{11}$ and $H_{12}$ give **0.26856345**. [Try three radii](https://tihulu.github.io/400-Project-METU/#equations)

- **The paper.** With the same momenta, embedding and energy units, the inner halves in [Eq. (5)](https://arxiv.org/pdf/2112.15508#page=2) disappear in [Eq. (11)](https://arxiv.org/pdf/2112.15508#page=3). Eq. (12) expands (11) correctly. All eight coefficients in my [active Pauli sum](hawkingrad.py#L82-L89) are twice those of $K$. The ground state survives this rescaling. Every energy doubles. I keep (5) to reproduce the poster. The equations alone cannot tell me which normalization the authors intended.
- **My code.** The line [`Hp = Hmtrxcm`](hawkingrad.py#L115-L121) reused the previous matrix. [Try setting the mass to zero](https://tihulu.github.io/400-Project-METU/#check). Every radius should give an identical matrix. My loop still halves the energy at each step, even with exact diagonalization.
- **The physics.** If $\gamma_{ij}=\psi^4\delta_{ij}$, its inverse contains $\psi^{-4}$. Inversion alone cannot give the $\psi^{1/4}$ in (5). The particle interpretation motivates the kinetic terms. A derivation of the dynamics also needs a choice of time and an action.

[Run the equation checks and the spherical shell example](notebooks/hamiltonian-check.ipynb) · [Derive the particle Hamiltonian](docs/model.md#particle-action) · [Read the paper alongside my source notes](further/sources.md#normalization)

### Is halving the Pauli coefficients enough?

I started at $r=0.1$ with $M=5$ and four qubits. Halving the eight coefficients gave me the right energy at the first point. At the second point the curves split again. I changed the coefficients and the loop separately to see why.

In [my original code](hawkingrad.py#L59-L89), `Ppos2 = np.matmul(Ppos,Ppos)` gives $B=P^2$. The dense matrix `HmtrxP` already contains $K=(B_x+B_y+B_z)/2$. I halved only the active Pauli sum, which represented $2K$, and kept the outer factor in $s_i$. [The halved coefficients](hawkingrad.py#L175-L184) were already in the file, inside a triple-quoted string that never set `Hp`.

$$
H_i=s_i\frac{H_p^{\rm old}}{2}=s_iK,\qquad
s_i=\frac12\left(1+\frac{5}{2r_i}\right)^{1/4}.
$$

| Exact minimum of each operator | $r=0.1$ | $r=0.2$ | $r=1$ |
|---|---:|---:|---:|
| Original loop | 0.44337707 | 0.42493908 | 0.04463915 |
| Halve the coefficients only | 0.22168853 | 0.21246954 | 0.02231957 |
| Rebuild at every radius only | 0.44337707 | 0.37636856 | 0.26856345 |
| **Both changes** | **0.22168853** | **0.18818428** | **0.13428172** |

I diagonalized each operator to make this table. The [2022 runs](https://tihulu.github.io/400-Project-METU/#runs) remain in the archive. My old loop used $\prod_{j=1}^i s_j$ in place of $s_i$. Halving the coefficients halves every energy on the curve. To remove the influence of earlier radii I also have to start from the same unscaled operator every time.

```python
Hp_fixed = 0.5 * Hp_old
for r in RADII:
    H_r = float(scale(r)) * Hp_fixed
```

I ran **39 independent VQE optimizations** for the last row, starting SLSQP from the same angles each time. The noiseless Qiskit statevector runs took 25,761 energy evaluations. Across the 39 final estimates the largest absolute difference from dense diagonalization was $4.59\times10^{-13}$.

[Compare all 39 radii](https://tihulu.github.io/400-Project-METU/#normalization) · [Slides 19 and 20](https://tihulu.github.io/400-Project-METU/#presentation-normalization) · [Executed notebook](notebooks/normalization.ipynb) · [Python](further/hawkingrad_fixed.py) · [CSV](further/PHYS400-39-radius.csv) · [Offline report in Turkish](https://tihulu.github.io/400-Project-METU/PHYS400-Rapor.html)

<a id="radial-targets"></a>

## Which energy did I ask VQE to find?

[Change M and r](https://tihulu.github.io/400-Project-METU/#check) · [Interactive slide](https://tihulu.github.io/400-Project-METU/#presentation-targets) · [Flat-space test](https://tihulu.github.io/400-Project-METU/#presentation-flat) · [Executed notebook](notebooks/radial-targets.ipynb) · [Python](further/radial_targets.py) · [Counts and angles](further/radial_targets.csv)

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

![Exact curves, VQE fits and digitized points at M = 5](further/radial-targets.png)

“Old 2022 code” uses the matrix my loop actually produced. Both VQE columns are new Qiskit simulations. The red crosses are the points I could read from the 2022 SLSQP statevector plot. For example, I read about 0.0445 at $r=1$. The last row changes the physical question. For $r=\rho$, $m=1$ and fixed coordinate momenta, the inverse spatial metric $\gamma^{ab}=\psi^{-4}\delta^{ab}$ gives the [quadratic kinetic term](further/hamiltonian.md). I keep the metric constant within each calculation. This curve describes a test particle on a spatial slice. The radiation spectrum requires a separate field calculation.

**Why set $M=0$?** With the source removed, $\psi=1$ everywhere. The grid and $k_0$ stay fixed. Only the accumulated product still depends on the number of steps. Reverse the scan to see the falling curve reverse direction.

$$
s_i=\frac12,\quad A_i=2^{-i},\quad E_5=\frac{\pi}{32},\quad
E_{12}=E_\Sigma=\frac{\pi}{16},\quad E_i^{\rm old}=2E_i^{\rm half}=\frac{\pi}{8}2^{-i}.
$$

I ran [Rotosolve](https://arxiv.org/abs/1905.09692) twice per target, once with exact means and once with samples. All terms share an X basis. Four independent rotations are enough to reach the ground state. There are 12 training settings and a separate readout. Each sampled setting uses 1,024 shots. Each cell reports one run. The [repeated measurement study](https://tihulu.github.io/400-Project-METU/#measurements) measures the spread for the corrected operator.

## Why did the curves come apart below r = 1?

These are the [poster](Project%20poster%20400.pdf) plots. Blue is the matrix minimum. Red is my variational estimate. Notice the different vertical scales.

| SLSQP · Aer | SPSA · Aer |
| :---: | :---: |
| ![SLSQP peaks near 1.84 at radius 0.2](reproduction/reference/archive-slsqp.png) | ![SPSA on a different vertical scale](reproduction/reference/archive-spsa.png) |

[Move the cursor over the original plots](https://tihulu.github.io/400-Project-METU/#runs) or [repeat the calculation in Jupyter](notebooks/radius-study.ipynb).

<a name="reading-the-2022-plots"></a>

## What happened at 0.2?

I went back to [the notebook](hawkingradipytsim.ipynb) and followed one iteration at a time. I had given the two calculations different Hamiltonians.

| At $M=5$, $r=0.2$, starting at 0.1 | Energy in model units |
| --- | ---: |
| Blue reference, matrix built afresh | 0.188184 |
| Minimum after inserting the [Pauli coefficients I used](hawkingrad.py#L82-L89) | 0.376369 |
| Minimum after carrying the previous scale through [the loop](hawkingrad.py#L115-L121) | 0.424939 |
| Red SLSQP point on Aer, read from the image | ≈ 1.84 |
| After optimizing again with a statevector, read from the companion image | ≈ 0.427 |

My coefficients started at twice the reference value. Then I multiplied the previous operator by the next scale factor. This is why even the **starting radius** mattered. At $r=1$ the minimum of the loop is 0.044639 if I start at 0.1, and 0.268563 if I start at 1. The blue curve gives 0.134282 in both cases.

That still leaves a factor of 4.33 between the Aer point and its own minimum at 0.2. In a new test I held the random draws fixed. The tiny angle changes SLSQP used to estimate a slope left every measured histogram unchanged. It stopped after 17 energy calls at 1.837. This matches eight of the first nine points after rescaling, but misses the first one. I have the six images and no complete iteration log. I can reproduce a way to get that peak, with [limits on what I can infer from the pixels](further/README.md).

<a name="what-the-model-predicts"></a>

## Was I approaching the horizon?

I used $r$ as an input to a single number multiplying a fixed matrix. With $G=1$ the [poster prescription](https://arxiv.org/pdf/2112.15508#page=2) gives

$$
H(r,M)=s(r,M)K,\qquad s(r,M)=\frac12\left(1+\frac{M}{2r}\right)^{1/4},
\qquad E_0(r,M)=s(r,M)\frac{\pi}{16}
$$

for the four-qubit example. The fourth root is an assumption of this model. I use $M=5$ in code units. The code has no conversion from the five solar masses I mentioned in my talk. As $r$ decreases the energy grows smoothly, eventually as $r^{-1/4}$. The eigenvectors stay the same. Nothing special happens at 1.

There is a second catch. If I interpret $r$ as the isotropic radius $\rho$, the sphere has area $4\pi R^2$ with

$$
R=\rho\left(1+\frac{M}{2\rho}\right)^2.
$$

At $M=5$ the [two branches](https://arxiv.org/pdf/gr-qc/9608050#page=4) meet at $\rho=2.5$, where $R=10$. **Going from 1 down to 0.2 takes $R$ from 12.25 up to 36.45.** On this branch I am moving away from the throat. [Try changing the mass](https://tihulu.github.io/400-Project-METU/#model).

I had also put a zero of the wavefunction at the horizon in my abstract. [The cited argument](https://arxiv.org/abs/1110.6204) discusses a conditional zero at $r=0$. On this isotropic slice, $\rho\to0^+$ means $R\to\infty$ at the other end of the slice. The curvature singularity $R=0$ lies outside the chart. The energy scan follows neither a falling state nor emitted radiation. It gives me no evidence for information loss or a breakdown of quantum mechanics. I wrote up the [corrections alongside the original sources](further/sources.md).

<a name="work-through-the-calculation-in-jupyter"></a>

## How I encoded the particle

I Fourier transform position amplitudes into the momentum basis, apply the diagonal grid $D$, and transform back. With $B=P_d^2$ and $I=I_2$ my [original construction](hawkingrad.py#L22-L80) is

$$
F_{jk}=\tfrac12 e^{2\pi i jk/4},\quad D_{jj}=\sqrt{\pi/8}(j-2),\quad P_d=F^\dagger D F,\quad j,k=0,\ldots,3.
$$

$$
K=\tfrac12(B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B).
$$

Each copy of $B$ spans **two qubits**. Adjacent pairs overlap. Giving three independent four-point axes their own registers takes six qubits and lets all three momenta vanish together. In that case the minimum is zero. The nonzero minimum on the poster depends on how I encoded the problem.

For a Pauli string $P$, $c_P=2^{-q}\operatorname{Tr}(PK)$. At $q=4$ the [eight nonzero terms](reproduction/reference/pauli.csv) contain only $I$ and $X$. I can check all 16 sign patterns by hand. The minimizing state $\lvert{+}{-}{+}{-}\rangle$ reads `0101` after Hadamards in Qiskit order. This also gives me a way to test a circuit without an optimizer.

[From position and momentum to IBM Quantum](notebooks/bases-to-device.ipynb) · [Seven examples with Python](https://tihulu.github.io/400-Project-METU/#guide) · [Full derivation](docs/model.md)

## Further work

[Explore the other experiments](https://tihulu.github.io/400-Project-METU/#studies) · [Open the papers](https://tihulu.github.io/400-Project-METU/#papers)

### What happens if I start with the action?

For the spatial kinetic energy I get $H_\Sigma=\psi^{-4}p^2/(2m)$ with $\psi=1+M/(2\rho)$. In the 2022 code I used the fourth root from the paper. Keeping the same momentum grid, at $M=5$, $m=1$ and $\rho=1$ I find **0.00130845**. Eq. 5 gives **0.13428172** and Eq. 12 gives **0.26856345**. They already differ before the optimizer runs. The energy at infinity has an extra redshift factor and includes rest mass.

$$
\begin{aligned}
k_0&=\min\operatorname{spec}(K)=\pi/16,\\
E_5&=s k_0,\qquad E_{11}=E_{12}=2s k_0,\\
T_0&=k_0/(m\psi^4).
\end{aligned}
$$

Here $k_0$ is the lowest eigenvalue of the fixed four-qubit matrix $K$. $T_0$ is the minimum after using the inverse metric at a fixed $\rho$. For a massive particle on the exterior branch $\rho>M/2$, the conserved energy including rest mass is

$$
\alpha=\frac{1-M/(2\rho)}{\psi},\qquad E_\infty=\alpha\sqrt{m^2+2mH_\Sigma}.
$$

I then let the wavefunction extend between two walls outside the horizon. With 16 radial sites I get 0.00788423 from a two-mode VQE and 0.00788418 by diagonalization. I kept the same walls at $R/M=2.5$ and $6$ and repeated the calculation on [three grids](notebooks/hamiltonian-check.ipynb) uniform in proper distance, areal radius and isotropic radius. At 1,024 interior sites all three give 0.00790568 to eight decimal places. The walls set the energy scale.

[Compare the curves](https://tihulu.github.io/400-Project-METU/#hamiltonian) · [Derivation](further/hamiltonian.md) · [Executed notebook](notebooks/hamiltonian.ipynb) · [100 radii](further/hamiltonian.csv) · [Grid convergence](further/shell.csv)

### Who measures the electron's energy?

[Particle calculator](https://tihulu.github.io/400-Project-METU/#particle-lab) · [Executed notebook](notebooks/particle.ipynb) · [Python](further/particle.py) · [15 radii](further/particle.csv) · [Slides 43–44](https://tihulu.github.io/400-Project-METU/#presentation-particle)

Can I tell the energy of an electron just by knowing its distance from the black hole? I started with the [Hamiltonian for Schwarzschild time](https://arxiv.org/pdf/1801.02378#page=5). Here $R$ is the radius that gives a sphere its area $4\pi R^2$. Writing the poster's isotropic coordinate as $\rho$ gives $R=\rho(1+GM/(2c^2\rho))^2$. I stay outside $R_s=2GM/c^2$. The calculator also accepts proper distance from the horizon on a slice of constant Schwarzschild time.

$$
\alpha=\sqrt{1-R_s/R},\quad
H_\infty(R,p_R,L)=\alpha\underbrace{\sqrt{m^2c^4+c^2(\alpha^2p_R^2+L^2/R^2)}}_{E_{\rm local}}.
$$

$p_R$ is the canonical radial momentum and $L$ is the angular momentum. A stationary observer measures the components $\alpha p_R$ and $L/R$. At $R=2R_s$ I get the following energies, including rest energy.

| Electron | Stationary observer there | Energy at infinity |
| --- | ---: | ---: |
| Held at that radius | 511.00 keV | 361.33 keV |
| Falling from rest at infinity | 722.66 keV | 511.00 keV |

The first row requires support at each radius. In the second I can follow one particle all the way down and $H_\infty$ stays constant. Try a proton, muon, neutron, a custom rest mass or a photon in the ray limit. I treat the particle as a point and neglect spin, electromagnetic forces and backreaction.

In the notebook I also prepare an electron wave packet in a small lab where $\alpha$ is effectively constant. I expand the four-qubit operator into 28 Pauli terms. An inverse quantum Fourier transform and 8,192 simulated measurements give a mean of **363.220 ± 0.012 keV** for this packet, compared with **363.198 keV** by direct calculation. The uncertainty is from sampling. The packet mean and my 2022 ground-state energy answer different questions.

### Which optimizer worked on the original matrix?

I ran [six optimizers](https://tihulu.github.io/400-Project-METU/#optimizers) with the same ten starts and a limit of 768 energy evaluations per fit. With exact expectations, SLSQP had the smallest median error. With 1,024 fresh shots per evaluation, Rotosolve did best on this circuit. Here I scored the returned angles exactly against $\pi/16$.

| Sampled training | Median energy error | Within 1% |
| --- | ---: | ---: |
| SLSQP | 0.58758 | 0/10 |
| SPSA | 0.01315 | 3/10 |
| Rotosolve | 0.00104 | 10/10 |

With an independent 4,096-shot readout, eight of those ten Rotosolve results were within 1%. [All six methods, seeds and data](further/README.md) include parameter-shift gradients, COBYLA and the extra acceptance test I tried.

- **[Larger registers](https://tihulu.github.io/400-Project-METU/#lanczos)** · I extended the [4–8 qubit study](notebooks/variable-width.ipynb) to 16 logical qubits with FFTs and Lanczos on a CPU. Each width changes the operator.
- **[Reversibility](https://tihulu.github.io/400-Project-METU/#purity)** · After evolving four qubits I can see the purity of two fall to ½ and still recover the full initial state by reversing the evolution.
- **[At the horizon](https://tihulu.github.io/400-Project-METU/#waves)** · In a separate classical scalar wave calculation I can ask how much incident flux reaches the horizon. At $M\omega=0.30$ it falls from 99.36% for $\ell=0$ to 0.15% for $\ell=2$. This tests scattering. I use the transmission probabilities in the next calculation.
- **[Hawking spectrum](https://tihulu.github.io/400-Project-METU/#hawking)** · I supplied the semiclassical occupation law for a massless scalar and folded it with the transmission probabilities. On my grid the particle count peaks at $M\omega=0.08$ and the energy spectrum peaks at 0.12. This [restricted calculation](further/hawking.py) uses three angular modes and a finite band. I did not derive particle creation from VQE.

### Can I use the same VQE workflow for Hawking radiation?

I can reuse the Pauli expansion, a parameterized circuit and the optimization loop. The observable changes. I supply the temperature $T_H$ and prepare a **single thermal mode** of a real massless scalar field. The first three qubits store its occupation $n=0,\ldots,7$. The other three hold a copy. The preparation cost reaches zero. The outgoing flux depends on the mean occupation measured on the first register.

$$
q=e^{-8\pi w},\quad p_n=\frac{(1-q)q^n}{1-q^8},\quad
\bar n_8=\sum_{n=0}^7 n p_n.
$$

$$
F_N^{(8)}=\frac{\bar n_8}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w),\qquad F_E^{(8)}=\omega F_N^{(8)}.
$$

Here $q$ is a Boltzmann factor, $w=M\omega$ and $\Gamma_\ell$ is the probability of transmission through the curvature barrier. At $w=0.02$ I get **1.38508** quanta with eight levels and **1.53115** with all levels. The circuit agrees with the finite distribution to numerical precision. At low frequencies the missing high occupations matter. [Change the cutoff](https://tihulu.github.io/400-Project-METU/#thermal-vqe) · [Executed notebook](notebooks/hawking-vqe.ipynb) · [Python](further/pair_vqe.py) · [30 frequencies](further/pair_vqe.csv)

### What if I leave the temperature out?

The first circuit already knew the answer through $q$. I wanted to see how much of the calculation I could move upstream. In the [next experiment](notebooks/horizon-qft.ipynb) I trace an outgoing wave back towards the last ray that escapes. In the [late-time approximation](https://arxiv.org/pdf/gr-qc/0010055#page=21), $v_H$ is the limiting incoming time, $u$ labels the outgoing ray and $\kappa=1/(4M)$ is the surface gravity.

$$
x=\kappa(v_H-v),\quad u\simeq u_0-\frac{\ln x}{\kappa},\qquad e^{-i\omega u}\propto x^{4iw}.
$$

I load this phase with a numerical window and simulate an inverse quantum Fourier transform. At equal incoming frequency magnitudes $\nu$ I compare the two signs. The limiting ratio gives a temperature through detailed balance.

$$
\hat q=\lim_{\nu\to\infty}\frac{P(-\nu)}{P(+\nu)},\qquad M\widehat T=-\frac{w}{\ln\hat q}.
$$

At $w=0.12$ I get **0.0397864** on a 14-qubit statevector. The reference is $1/(8\pi)=0.0397887$. I then feed $\hat q$ to a separate six-qubit VQE circuit. Combining its occupation with the classical transmissions gives $M^2P=7.39667\times10^{-5}$ over $0.02\le w\le0.60$, with $\ell\le2$. The Bose integral on the same grid gives $7.40113\times10^{-5}$.

The hardest part is counting the rare frequencies. At $w=0.60$ none of 64 trials with 8,192 simulated shots gave a finite temperature estimate. The ray map supplies the redshift. I prepare the input amplitudes and fit the output classically. These simulations establish neither a hardware speedup nor a measurement of radiation from a real horizon.

| What I changed | What I learned |
| --- | --- |
| [Optimizer and shot budget](notebooks/thermal-optimizers.ipynb) | In 2,560 fits, parallel Rotosolve gave the lowest median occupation error among four optimizers in all ten settings. Each pair is independent. With $q$ known I can set $\theta_j=2\arctan(q^{2^j/2})$ directly. |
| [Pair creation from vacuum](notebooks/squeezing.ipynb) | At $w=0.02$, evolving with an eight-level generator gives 1.482 quanta. Truncating the final thermal distribution gives 1.385. More circuit steps only improve the first calculation. |
| [Transmission of a wave packet](notebooks/wave-packet.ipynb) | For $w=0.12$, $\ell=0$ and $\sigma_x=40$, I get 0.481135 against 0.481138 for the packet-weighted stationary solution. I checked one six-qubit step with Qiskit and ran the long evolution by classical FFT. |

[Change the experiment](https://tihulu.github.io/400-Project-METU/#hawking-lab) · [Slides 33–38](https://tihulu.github.io/400-Project-METU/#presentation-hawking) · [Derivations and data](further/README.md#hawking-studies)

### What changed when I counted the outcomes?

[Run a new fit](https://tihulu.github.io/400-Project-METU/#measurements) · [Executed notebook](notebooks/measurements.ipynb) · [Raw counts](further/field_counts.csv) · [Slides 39–40](https://tihulu.github.io/400-Project-METU/#presentation-shots)

I kept the fitted ratio $q$ from the Fourier experiment fixed at each frequency. Then I used Qiskit Aer to train the six-qubit circuit from counts alone. Each fit used nine circuits for training and an independent tenth circuit to read the occupation. I ran 24 fits at each of 30 frequencies, for three shot budgets and two detector settings.

At $M\omega=0.12$ and 1,024 shots per circuit, the target was **0.05152** quanta. I got a median of **0.05176**. When I deliberately flipped each measured bit with a 1% probability, that climbed to **0.12061**. The three occupation bits have weights 1, 2 and 4. Even in vacuum they add an average of $7p=0.07$ for this detector.

$$
\widehat n_{\rm raw}=\frac{1}{N}\sum_{n=0}^7 n C_n,\qquad
\widehat n_{\rm corr}=\frac{\widehat n_{\rm raw}-7p}{1-2p}.
$$

Correcting just the last readout brought the median to **0.05164**. Extra shots narrow the spread. The training bias can remain. The error rate here is a setting I chose for the simulator.

![Mean occupation across frequency and shot count, showing individual readout error and the 10th to 90th percentiles over repeated fits](further/measurements.png)

**Agreement at a single frequency didn't carry over to the whole spectrum.** With 4,096 shots per setting and no added readout errors, I averaged the 24 runs at each frequency. Integrating those 30 means gave $M^2P=1.13604\times10^{-4}$, 53.6% above the ideal eight-level circuit. Where the true occupation is tiny, even a small error in the fitted angles can contribute appreciably to the count. [Inspect the power spectrum](https://tihulu.github.io/400-Project-METU/?msObs=power&msN=4096#measurements).

For the [test particle](further/radius_shots.csv) I repeated the corrected four-qubit experiment with a product state in the X basis. Across 39 radii and 32 fits per radius, increasing the shots per setting from 256 to 4,096 reduced the mean relative energy error from **6.78% to 0.46%**. The [measurement notes](further/README.md#measurements) show how a single histogram gives the energy.

### Can I compare Hawking photons with observations?

**[Multi-Wavelength Hawking Observatory](https://tihulu.github.io/400-Project-METU/observatory/)** · [Executed notebook](notebooks/observatory.ipynb) · [Code](further/observatory.py) · [Data, units and sources](further/observatory/)

I started with a mass of $3.73\times10^{28}$ kg. The photon number spectrum peaks near **392 kHz**, between two RAE-2 radio channels. For one black hole at 1 pc in a beam of 1 sr, the predicted flux density is just **$1.73\times10^{-43}$** of the fitted sky background. At the same mass, [OGLE microlensing](https://tihulu.github.io/400-Project-METU/observatory/#ogle) can tell us something about abundance without measuring those photons. Interpolating the published curves gives a 95% upper limit of **0.28%** of dark matter in compact objects of that mass under the strict assumptions, or **0.73%** and **0.62%** under the two relaxed models.

Try [5 MeV](https://tihulu.github.io/400-Project-METU/observatory/?mass=1.21e13) next. Both INTEGRAL/SPI and COMPTEL cover that energy. Switch between them to see why a Galactic line of sight and a high-latitude background require different calculations. For each comparison I use the analytic spectrum for the sky ratio, then compare Bose, ideal VQE and 24 Qiskit Aer repeats over the frequencies the circuit sampled. The qubits estimate occupation. Geometry, photon transmission and redshift enter separately.

#### A closer look at the EGRET bands

[Compare with EGRET](https://tihulu.github.io/400-Project-METU/#sky-lab) · [Executed notebook](notebooks/sky.ipynb) · [Data](further/egret.csv) · [Calculation](further/sky.py) · [Ten bins](further/sky.csv) · [Slides 45–46](https://tihulu.github.io/400-Project-METU/#presentation-sky)

[Start with a ten-solar-mass black hole](https://tihulu.github.io/400-Project-METU/?skyMass=star#sky-lab). At **6.17 nanokelvin**, the emitted photon number spectrum peaks near **737 Hz**. The corresponding wavelength is about **407 km**. The first EGRET band starts at 30 MeV, almost 19 orders of magnitude above that peak. Move the mass slider to the left and watch the orange dot approach the blue band.

I [recomputed the transmission for photons](further/photon_barrier.py). The first mode is $\ell=1$ and there are two polarizations. $E'$ is the emitted energy and $Q_\gamma$ counts photons per second per MeV.

$$
w=\frac{GME'}{\hbar c^3},\quad
Q_\gamma(E')=\frac{\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell(w)}
{\pi\hbar[\exp(8\pi w)-1]}.
$$

The maximum on my [transmission grid](further/photon_barrier.csv) occurs at $w\simeq0.228$, so $E'_{\rm peak}\simeq5.73\,k_BT_H$. Integrating $Q_\gamma$ over the tabulated range gives about **3 photons per second** escaping in all directions from this isolated black hole. A telescope would collect only a fraction of them. The [interactive calculation](web/source/sky.js) lets you download the spectrum in energy and frequency.

**Compare** switches to a hypothetical population of much smaller black holes and selects 30–50 MeV. At $M=2\times10^{12}$ kg, $k_BT_H=\hbar c^3/(8\pi GM)=5.29$ MeV and the peak reaches **30.29 MeV** before cosmological redshift. I stop the population integral at $100\,k_BT_H$. A band starting beyond this cutoff gets a dash in the plot and an empty model field in the CSV.

I put a fraction $f=10^{-7}$ of the dark matter in these holes. I [integrated the redshifted spectrum](https://arxiv.org/pdf/1906.10113#page=2) from $z=0$ to $5$ and used the EGRET energy bins. Intensities are in photons $\mathrm{cm}^{-2}\,\mathrm{s}^{-1}\,\mathrm{sr}^{-1}$ per bin.

| Energy | Primary photons | EGRET background estimate | Model / EGRET |
| --- | ---: | ---: | ---: |
| 30–50 MeV | $3.39\times10^{-7}$ | $1.68\times10^{-5}$ | 2.02% |
| 50–70 MeV | $1.12\times10^{-8}$ | $1.06\times10^{-5}$ | 0.106% |

If I increase $f$ to fill the first band I get only **5.24%** of the second. The ratio of the two bands cancels $f$. I get 0.0331 for this mass versus 0.631 for the [background inferred from EGRET by Strong, Moskalenko and Reimer](https://arxiv.org/pdf/astro-ph/0405441#page=4). The population I chose would struggle to explain both bands by itself.

I used the Bose distribution for the main prediction. I tested the [circuit occupation](further/README.md#sky-lab) only over the frequencies common to both calculations. In the first band, the ideal circuit came within 0.05% of the analytic intensity. The sampled result reached 4.73 times that intensity. **The EGRET comparison does not establish a detection of Hawking radiation.** To infer a statistical upper limit I would need to account for mass evolution, secondary photons, the Galactic halo, absorption, other sources and foreground uncertainties.

### What can I run on a quantum processor?

[Choose a circuit](https://tihulu.github.io/400-Project-METU/#quantum-bridge) · [Walk through both circuits](notebooks/quantum-bridge.ipynb) · [Python](further/quantum_bridge.py)

- **[Particle, four qubits](https://tihulu.github.io/400-Project-METU/#packet-lab).** Try reversing the phase $\phi_j=2\pi k_0 j/16$ of a Gaussian packet. After the inverse quantum Fourier transform I read the four bits as a signed mode $k$, so `1111` means $-1$. In a box of length $B$, I add $kh/B$ to the chosen local radial momentum, keep the transverse momentum fixed and calculate the energy classically.
- **[Photons, six qubits](https://tihulu.github.io/400-Project-METU/#qsky-panel).** I set the angles of three $R_y$–CX pairs directly from $q=e^{-8\pi w}$. I read only the three least significant bits. They give the occupation of one mode, so `111` means seven quanta. This skips VQE training. The transmission and the integration over the sky model stay classical.

Download `experiment.json` from either panel into the repository root. In the [Python environment](#reproduce-the-results), run

```bash
python further/quantum_bridge.py experiment.json --out counts.json
```

Qiskit’s `StatevectorSampler` runs locally. Import `counts.json` into the same panel with the original settings. You can save both settings and counts. For a real job, set up the [separate IBM environment](notebooks/README.md#ibm), save your account locally and check your quota and costs. Append `--ibm BACKEND`, replacing `BACKEND` with the processor name. Keep credentials off the website. The examples here use simulation.

### Can I do better on the same radial grid?

For the 16-site shell I reconstructed a **four-mode** matrix from ten ideal circuit expectations. Its energy differs from the exact grid minimum by $1.08\times10^{-9}$, about 50 times less than the two-mode VQE error. Refining the grid still shifts the result by about $2\times10^{-5}$. I also tested **sample-based quantum diagonalization**. At 64 shots I missed at least one site in every trial. Adding up to two sites classically restored the full basis in 35 of 64 trials. That means solving the full matrix in those trials. [Try the shot slider](https://tihulu.github.io/400-Project-METU/#sampling) · [Method and code](further/modern.md) · [Executed notebook](notebooks/modes.ipynb)

## A particle between two spherical walls

How much of a change in energy can I actually resolve with four qubits? I placed a spinless test particle between two spherical walls outside a Schwarzschild black hole. I kept the proper distance between them fixed and moved the pair outward. This keeps the size of the box from explaining the change in energy.

On a constant Schwarzschild time slice I use the spatial kinetic operator $-\Delta_\Sigma/(2m)$. For zero angular momentum, $u=R\psi$ gives

$$
H_\Sigma u=\frac{1}{2m}\left(-\frac{d^2u}{ds^2}+\frac{M}{R(s)^3}u\right),
\qquad u(0)=u(L)=0,\qquad \frac{dR}{ds}=\sqrt{1-\frac{2M}{R}}.
$$

Here $s$ measures proper distance from the inner wall, $R$ is the areal radius and $L=20$. I set $M=5$, $m=1$ and $G=c=\hbar=1$. The positive term is strongest close to the black hole. At the nearest wall the ground energy is **5.70% above the flat box** on the same 16-site grid. At the far end of the scan the excess is **0.10%**. This calculation concerns confinement on a spatial slice. The energy of a freely falling particle and the Hawking spectrum are separate calculations.

In [the 3–8 qubit notebook](lab/extended.ipynb), section 11 carries any of five fitting methods through to the same masses. I use a mean over eight readouts there and a median over 32 fits in [the four-qubit walkthrough](lab/walkthrough.ipynb). You can explore both in [the 19-step lab](https://tihulu.github.io/400-Project-METU/lab/).

### From the circuit to the result

1. [Derive the matrix](https://tihulu.github.io/400-Project-METU/lab/#geometry) and diagonalize it for a reference. The optimizer never sees that answer.
2. [Fit the angle](https://tihulu.github.io/400-Project-METU/lab/#landscape) mixing the first two standing waves. I evaluate the flat kinetic energy analytically and estimate the position-dependent term from the measured bit strings.
3. [Step through the four histograms](https://tihulu.github.io/400-Project-METU/lab/?backend=aer&s=4096&batch=0#counts). Three batches at $0,+\pi/2,-\pi/2$ determine the angle. A fourth, independent batch gives the reported energy. At the nearest wall the first run gives **0.013004111**. The orange point in the scan is the median of 32 runs.

I ran **3,840 four-qubit VQE fits** locally with [Qiskit Aer](lab/measured.py). The 15,360 circuits contain explicit measurements and produced 27,525,120 simulated shots. I also ran a [separate check](lab/experiment.py) using NumPy to sample Qiskit statevector probabilities. Both use ideal gates. No IBM hardware jobs were submitted.

| Inner radius / M | Grid minimum | Ideal two-mode VQE | Aer median | Aer 10th–90th percentiles |
|---:|---:|---:|---:|---:|
| 2.2 | 0.013003094 | 0.013003141 | 0.013002646 | 0.012996525–0.013007442 |
| 3 | 0.012568736 | 0.012568743 | 0.012568265 | 0.012566633–0.012569951 |
| 5 | 0.012374397 | 0.012374397 | 0.012374469 | 0.012374065–0.012374736 |
| 10 | 0.012314312 | 0.012314312 | 0.012314311 | 0.012314282–0.012314332 |

Energies are in model units. Each row uses 4,096 shots per setting. [Explore the scan](https://tihulu.github.io/400-Project-METU/lab/?backend=aer&s=4096&view=error#results) · [Summary](lab/measured-summary.csv) · [Raw counts](lab/measured.csv) · [Slides 49–50](https://tihulu.github.io/400-Project-METU/#presentation-shell)

### What the close agreement tells me

At $R_{\rm in}/M=2.2$ the geometry raises the energy by $701.16\times10^{-6}$ compared with the flat grid. The second sine mode lowers the best trial energy by just $2.16\times10^{-6}$ relative to the first mode alone. One 4,096-shot readout at the ideal angle has a standard error of $4.52\times10^{-6}$. **I can see the effect of geometry easily. Resolving the improvement from optimizing the angle takes more care.**

Across 40 radii the Aer root mean square error fell from $4.53$ to $2.28$ to $1.19$ in units of $10^{-6}$ as I raised the shots per setting from 256 to 1,024 to 4,096. The median moved closer at both steps at only 20 radii. I compare the full distribution with the exact grid minimum, and the 16-site result with a 512-site calculation. This small problem also has a fast classical solution. [Read the discussion](https://tihulu.github.io/400-Project-METU/lab/#discussion) · [Reproduce the experiment](lab/README.md#5-reproduce-the-calculation)

At ten solar masses I can put a particle in a box on the computer. What would I actually see in the sky? I use the same black hole mass in two different calculations. Moving the wall changes the particle energy. It leaves the photon spectrum alone.

## What changes at ten solar masses and above?

[Open the mass slider](https://tihulu.github.io/400-Project-METU/?skyMass=star#sky-lab) · [Compare the two experiments](https://tihulu.github.io/400-Project-METU/lab/#observations) · [Reproduce the observations](further/stellar.py)

In the scan above I move the walls at a fixed source mass. Here I change the mass and keep the **shape** of the box fixed. The proper width is $L=4r_g$ with $r_g=GM/c^2$. The [energy conversion](lab/scale.py) uses a neutral, spinless particle with the mass of an electron. My original grid had $M=5$ and $m=1$. The factor 25 converts its eigenvalue to a coefficient of the physical energy unit.

$$
E_{\rm shell}=25 E_{\rm grid}\frac{\hbar^2}{m_e r_g^2},\qquad
\nu_*=\frac{0.228\,c^3}{2\pi GM}.
$$

Doubling the mass doubles the hole’s total energy $Mc^2$. At the same time the shell energy falls by a factor of four and the peak photon energy $h\nu_*$ falls by a factor of two. The second expression uses the maximum of the [Schwarzschild photon number spectrum](further/photon_barrier.csv) per unit frequency. I use the central mass of each system and neglect spin and accretion in these vacuum estimates.

| Mass input | Shell grid minimum (eV) | Four-qubit Aer median (eV) | Photon peak | Strict OGLE limit |
|---|---:|---:|---:|---:|
| [10 solar masses](https://tihulu.github.io/400-Project-METU/lab/#observations) | 1.136055e−28 | 1.136015e−28 | 736.7 Hz | 1.172% |
| [Cygnus X-1 · 21.2](https://tihulu.github.io/400-Project-METU/lab/?mass=4.21542892588e31#observations) | 2.527711e−29 | 2.527624e−29 | 347.5 Hz | 1.550% |
| [Gaia BH3 · 32.7](https://tihulu.github.io/400-Project-METU/lab/?mass=6.50210027718e31#observations) | 1.062438e−29 | 1.062402e−29 | 225.3 Hz | 1.848% |
| [Sgr A* · 4.297 million](https://tihulu.github.io/400-Project-METU/lab/?mass=8.54419721439e36#observations) | 6.152739e−40 | 6.152527e−40 | 1.715 mHz | Outside table |

I rescale the same 32 fits at $R_{\rm in}/r_g=2.2$ and 4,096 shots per setting. The extra digits let me see the numerical difference. For [Gaia BH3](https://arxiv.org/abs/2404.10486) the quoted mass uncertainty of ±0.82 solar masses moves the energy by about 5%. The central 80% of these simulated fits lie within 0.052% of the grid value. The [Cygnus X-1](https://arxiv.org/abs/2102.09091) mass uncertainty is ±2.2 solar masses. [OGLE](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt) gives 95% upper limits on the fraction of dark matter in compact objects of one mass.

**Which predictions reach a telescope?** At ten solar masses the Hawking temperature is 6.17 nK. At the example electron density inferred by [Voyager 1](https://doi.org/10.1126/science.1241681), the local cold-plasma cutoff is 2.54 kHz. A 737 Hz transverse wave cannot propagate through that plasma in this approximation. The line of sight matters. The [microwave background](https://arxiv.org/abs/0911.1955) is also much hotter than the hole. The plotted emission excludes absorption from that bath.

I checked two quantities accessible through gravity. The published Gaia BH3 orbit predicts [four velocities omitted from the orbital fit](further/observatory/gaia.csv) with an RMS residual of **0.44 km/s**. At the Galactic centre the orbital scale predicts a Schwarzschild shadow diameter of **53.26 μas**. [EHT inferred 48.7 ± 7.0 μas](https://doi.org/10.3847/2041-8213/ac6674) after calibrating the bright ring. These tests probe the orbit and light bending. Neither measures the confined particle’s energy or establishes a Hawking detection.

### How close do the telescopes get to the peak?

The [10 M☉ reference](https://tihulu.github.io/400-Project-METU/lab/#observations) has a predicted photon number peak of **736.7 Hz**. For a real binary close to that mass I use [V404 Cyg](https://arxiv.org/abs/1004.5358) at 9.0 M☉. Its lowest radio point here is **1.71 million times** its predicted peak frequency. The separation grows to 14 orders of magnitude for the [Sgr A* millimetre data](https://tihulu.github.io/400-Project-METU/observatory/?mass=8.54419721439e36#source-bands).

| System | Model peak | Observing frequency | Reported flux density | Frequency / peak |
|---|---:|---|---:|---:|
| V404 Cyg | 818.6 Hz | WSRT · 1.40 GHz | 0.18 ± 0.08 mJy | $1.71\times10^6$ |
| Cygnus X-1 | 347.5 Hz | JCMT · 146 GHz | 8.9 ± 2.1 mJy | $4.20\times10^8$ |
| Gaia BH3 | 225.3 Hz | VLA · 12–18 GHz | <2.3 µJy/beam (3.5σ) | $6.66\times10^7$ |
| Sgr A* | 1.715 mHz | ALMA/SMA · 213–229 GHz | 2.4 ± 0.2 Jy | $1.28\times10^{14}$ |
| M87* | 1.133 µHz | EHT and VLBI · 230 GHz | $0.66^{+0.16}_{-0.10}$ Jy (compact) | $2.03\times10^{17}$ |

The last column uses 15 GHz for Gaia BH3 and 220 GHz for Sgr A*. It compares frequencies. At these energies the predicted Hawking occupation is exponentially suppressed. The observations probe the astrophysical systems, including nearby plasma and jets. The [notebook](notebooks/source-bands.ipynb) also covers optical, ultraviolet, near-infrared and X-ray data. It separates upper limits from detections, different epochs and source states, and spectral points from integrated fluxes. [Sources, units and calculation](further/observatory/README.md#source-bands)

### A second VQE experiment at the photon peak

I supplied $q=\exp(-8\pi\times0.228)$ and used three pairs of qubits to estimate the mean occupation. At **4,096 shots per setting**, the Bose prediction and ideal eight-level state both give **0.00325679** to the displayed precision. My mean over 24 independent Aer readouts was **0.00351969** after VQE and **0.00367228** with direct preparation. The direct circuit uses the known angles and costs one tenth as many shots. At 16,384 shots it came closer to the analytic result. The [four budgets](further/stellar.md) show how the scatter changes. This experiment takes the thermal law as input.

[Peak code](further/peak_vqe.py) · [96 fits and 96 controls](further/peak_vqe.csv) · [Step-by-step notebook with measured counts](notebooks/stellar.ipynb)

From a checkout with the [notebook environment](notebooks/README.md), run

```bash
python further/stellar.py
python further/source_bands.py --csv results/source-bands.csv
python further/peak_vqe.py --out results/peak_vqe.csv
python -m jupyterlab notebooks/stellar.ipynb
```

### 14c · What changes if I double the distance?

**[Try 10 M☉ at 1 kpc](https://tihulu.github.io/400-Project-METU/lab/#diagnostics)** · [Executed notebook](lab/modes.ipynb) · [Five cases](lab/data/modes_sources.csv) · [384 Aer readouts](lab/data/modes_counts.csv) · [Python](lab/modes.py)

At $10M_\odot$ and 1 kpc I get $F_{\nu_*}=2.33\times10^{-73}$ W m⁻² Hz⁻¹ in vacuum. At 2 kpc this drops by a factor of four because $F_{\nu_*}=L_{\nu_*}/(4\pi d^2)$. The peak stays at 737 Hz. The lowest RAE-2 point here is 250 kHz. I don’t extrapolate the radio background to the peak.

I used three fixed six-qubit states to isolate readout noise. I fitted each once with Rotosolve, then measured it 32 times per shot budget in Aer. At the peak, 19 of 32 batches gave only vacuum with 256 shots. At 4,096 shots none did. This experiment separates final sampling noise from the training noise in the 24-trial comparison above.

Distance also sets the angular scale. For [Gaia BH3](https://arxiv.org/html/2404.10486v1#S2.T2) I get 27.42 mas for the apparent semimajor axis of the visible star’s orbit, compared with 27.39 ± 0.49 mas. For [M87*](https://arxiv.org/abs/1906.11243) I get 3.82 µas for $GM/(D_A c^2)$, compared with 3.8 ± 0.4 µas. Both calculations reuse the fitted masses. [Equations, assumptions and reproduction](lab/README.md)

### 16b · Which optimizer would I use now?

For the four-qubit poster circuit I tried six methods from the same ten starting points. I allowed at most 768 energy evaluations per run. I scored every final state with the exact operator, even if training used sampled estimates. **SLSQP** gave the lowest median energy error with exact expectations. With 1,024 samples per call **Rotosolve** came within 1% in all ten runs. Its median error was 0.001044 in model units, compared with 0.01315 for SPSA.

![Four-qubit energy errors, 3–8 qubit shell evaluation counts and six-qubit occupation errors](web/lab/comparison.png)

In the [shell](https://tihulu.github.io/400-Project-METU/lab/#shell-errors), three optimizers reach the same four-mode minimum. Their median costs are 27 energy calls for Rotosolve, 31 for Shift-SLSQP and 91 for COBYLA. The [thermal circuit](https://tihulu.github.io/400-Project-METU/lab/#thermal-fit) has three independent pairs so I can fit the angles in parallel. At the [photon peak](https://tihulu.github.io/400-Project-METU/lab/#readout-cost) the two methods share the same final readout size, but training brings the VQE total to $10S$ shots. Direct preparation costs $S$ because the distribution is known.

At $w=0.228$, **922** ideal shots give a 95% chance of seeing at least one excitation. Estimating the mean occupation with 10% relative RMSE takes **30,806**. The [planner](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) compares this prediction with 384 saved Aer batches across three modes. It estimates circuit repetitions. An astronomical count rate also depends on propagation, distance and the detector.

[Explore all five plots](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab) · [Run the notebook](lab/budget.ipynb) · [Data and equations](lab/README.md#lab16b)

## Two extensions from 2026

**[What changes if the box holds a wave?](https://tihulu.github.io/400-Project-METU/2026/cavities/)** I chose pairs of spherical cavities with matching second and third radial frequency ratios. At a known width and 0.03% simulated frequency noise, the lowest dipole mode picked the correct geometry in 91.5% and 73.0% of trials for the two pairs. The fourth radial mode gave about 50%. [Explore the two pairs](https://tihulu.github.io/400-Project-METU/2026/cavities/#geometry) · [Check the data](2026/results/)

**[What changes if the black hole rotates?](https://tihulu.github.io/400-Project-METU/2026/)** I held the black hole’s spin fixed and reversed the particle’s angular momentum. To trace the error in one energy estimate, I compared the minimum energies on the full grid and in a smaller basis. I then checked how close the fitted state came to the smaller basis minimum and how much the final readout fluctuated. [Inspect the 192 simulated fits](2026/kerr/kerr-results/trials.csv) · [Read the method](2026/kerr/)

## Reproduce the results

Use the full repository and Python 3.12. I saved the plots and tables in [the notebooks](notebooks/README.md). These commands open the radius study on Linux or macOS.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/radius-study.ipynb
```

In PowerShell use `py -3.12 -m venv .venv` and `.\.venv\Scripts\Activate.ps1`. In JupyterLab choose **Kernel → Restart Kernel and Run All Cells**. After installation the default runs are offline. The radius notebook recomputes selected cases and reads the full sweeps from CSV.

<a name="check-your-results"></a>

```bash
python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
python further/radial_targets.py --out results/radial_targets.csv
python -m unittest discover -s examples/phys400
python -m unittest discover -s further
python reproduction/test_model.py -v
python reproduction/run.py
python web/vqe_example.py
python further/optimizers.py --check
python further/horizon_qft.py --out results/horizon_qft.csv --readout results/horizon_counts.csv --flux results/horizon_flux.csv
python further/particle.py --particle electron --x 2
python further/sky.py --mass-kg 2e12 --fraction 1e-7 --out results/sky.csv
python web/source/verify.py
```

Compare the output with [39 reference radii](reproduction/reference/radius.csv) and [the two noiseless fits](reproduction/reference/comparison-en.svg). [Regenerate all 23 tables](further/README.md#reproduce-the-five-calculations) or [build the site](web/README.md). The [optional IBM setup](notebooks/README.md#ibm) keeps `SEND_TO_QPU = False` by default. Check your quota and costs before enabling it.

<a name="explore-the-project"></a>

## The 2022 archive

[Poster](Project%20poster%20400.pdf) · [18 slides](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Oscillator notebook](workingcopyofharmonicosc.ipynb) · [Radial notebook](hawkingradipytsim.ipynb) · [Pauli tutorial](Qiskit-Pauli_decomposing.ipynb) · [Scripts and other files](docs/model.md#archive-guide) · [Poster walkthrough](notebooks/VQE.ipynb)

In the oscillator notebook, Aer with SLSQP gave 7.77344. After reoptimizing from those angles on a statevector I got 0.500000093. The 256-state oscillator spectrum there came from NumPy. I can identify simulator runs in the saved notebooks. I could not verify a physical processor or its qubit count from those records.

I thank Osman Barış Malcıoğlu for advising this project, Sadi Turgut for help with the Pauli decomposition and Bayram Tekin for our discussions of energy eigenvalues.

For the two original scripts, I put the [2022 sources, current examples and run commands](examples/phys400/) side by side. The [executed notebook](examples/phys400/two-scripts.ipynb) reads the old coefficients directly. The [source record](examples/phys400/NOTICE.md) gives the licence for that revision, the matching Qiskit tutorial excerpts and a suggested citation.

## License

Copyright © 2022 Çağıl Benibol ([Tihulu](https://github.com/Tihulu)).

The original contributions by Çağıl Benibol in the files below are licensed under the [GNU Affero General Public License, version 3 only](LICENSE) (`AGPL-3.0-only`). The grant is limited to rights held by the author. The license includes a disclaimer of warranty.

| Files | Covered material |
| --- | --- |
| `harmonicoscilatordeneme.py`, `targethamiltonian.py`, `tensor const.py`, `untitled4.py` | Original Python code |
| `hawkingrad.py`, `runhamiltonian.py`, `hawkingradipytsim.ipynb`, `workingcopyofharmonicosc.ipynb` | Original project code and modifications to examples |
| `Estimatıng Hamiltonian in a 3+0 Schwarzchild Metric with.pdf`, `Project poster 400.pdf` | The author's original text and figures in the presentation and poster |

The new reproduction code, [Jupyter walkthroughs](notebooks/) and documentation are also available under `AGPL-3.0-only`. The original [website code and illustration](web/) are covered by the same license. The archived images retain the scope of their source materials. The [bundled fonts and third-party libraries](web/licenses.txt) retain their own licenses.

## Third-party material

The following material is outside this grant. Its existing terms and copyright notices remain in effect.

- **Qiskit.** The VQE scripts and notebooks adapt the initial-point and simulator examples from [Advanced VQE usage](https://github.com/Qiskit/qiskit-tutorials/blob/e0d553f110eeb6779f0a4d23e7d3ac59863e0a96/tutorials/algorithms/04_vqe_advanced.ipynb) for the project Hamiltonians. The original Qiskit code is © IBM 2017, 2021 and is licensed under the [Apache License 2.0](LICENSES/Apache-2.0.txt).
- **Qiskit Textbook.** The inactive one-qubit example in the radial script and notebook matches [Simulating Molecules using VQE](https://github.com/qiskit-community/qiskit-textbook/blob/e404caaabe036fb77f4cc25f77a738827e5b1f1b/content/ch-applications/vqe-molecules.ipynb). Copyright 2019 IBM and its contributors, [Apache-2.0](LICENSES/Apache-2.0.txt).
- **Other contributions.** `Qiskit-Pauli_decomposing.ipynb` and `.idea/` were contributed by [osbama](https://github.com/osbama).
- **Reference code.** The [SC18 project directory](simulating-mss-qc-on-quantum-computers-master/) and `matmetcode.txt` are excluded. The code in `matmetcode.txt` matches the examples in the [Mathematica notebook](simulating-mss-qc-on-quantum-computers-master/mathematica_code/save_hamiltonian_clean.nb) in that directory.
- **Embedded material.** Third-party examples, including the underlying curve-fitting example in `hawkingradipytsim.ipynb`, and third-party figures, quotations, templates and logos in the PDFs are excluded.

Where no separate license is stated, this notice grants no permission to reuse excluded material.
