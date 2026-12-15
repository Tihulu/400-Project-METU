# The test-particle model and its four-qubit implementation

[Project overview](../README.md) · [Türkçe](model.tr.md) · [Poster](../Project%20poster%20400.pdf) · [Slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf)

I now [derive both particle Hamiltonians](../further/hamiltonian.md) and [test the two grids](../notebooks/hamiltonian.ipynb). The fourth root below identifies the poster convention.

I opened my 2022 talk with a question about reversibility. I wanted to see how far I could get with a quantum circuit and a free particle on a spatial slice of Schwarzschild spacetime. The observable I chose was the lowest eigenvalue of a finite Hamiltonian at a series of radii. That choice matters. The reference matrix is built afresh at each radius. My old circuit loop accidentally carried the last scaling factor forward. There is no state falling through the horizon from one point to the next.

I also need to correct a sentence on slide 3. [Kohli](https://arxiv.org/abs/1110.6204) discusses a conditional zero of the wavefunction at the point he labels $r=0$ and qualifies the geometric argument. I had placed that zero at the horizon. For the isotropic radius used here, $R=\rho(1+M/(2\rho))^2$ diverges as $\rho\to0^+$. The slice has two asymptotic ends and a throat at $\rho=M/2$. Its chart excludes the curvature singularity $R=0$. Neither a node nor a disagreement between two energy curves tests the unitarity of evaporation. I went back through [the slide and poster references](../further/sources.md) to check which statements survive the calculation.

[Examine the six scans](https://tihulu.github.io/400-Project-METU/#runs) · [Run my follow-up notebook](../notebooks/radius-study.ipynb) · [Results and methods](../further/README.md)

## 1. Start with a known spectrum

In [the oscillator notebook](../workingcopyofharmonicosc.ipynb), the lowering operator has entries $a_{n-1,n}=\sqrt n$ for $n=1,\ldots,15$. In oscillator units,

$$
Q=\frac{a+a^\dagger}{\sqrt{2}},\qquad
P=\frac{a-a^\dagger}{i\sqrt{2}},\qquad
H_1=\frac{P^2+Q^2}{2}.
$$

The 16-dimensional matrix fits into four qubits. Its first diagonal entry is $1/2$. Truncating the ladder **before** squaring removes the transition from level 15 to 16, so the last diagonal entry is $7.5$ instead of $15.5$. The two-dimensional test uses $H_1\otimes I_{16}+I_{16}\otimes H_1$ and has minimum 1.

| Check in the saved notebook | 1D energy |
| --- | ---: |
| Direct diagonalization | 0.500000 |
| SPSA on Aer | 0.862305 |
| SLSQP on Aer | 7.773438 |
| SLSQP on a statevector, initialized with the preceding Aer parameters | 0.500000093 |

The final row shows how much the energy fell when the Aer angles were refined using exact statevector expectations. These are individual saved runs. The new script recomputes the two exact oscillator minima and performs its VQE comparison on the **radial** model.

## 2. Identify the modeling assumption

Slides 7–9 introduce the Schwarzschild solution. In units $G=c=1$, the areal radius $R$ and isotropic radius $\rho$ on a static spatial slice obey

$$
\psi=1+\frac{M}{2\rho},\qquad R=\rho\psi^2,\qquad
\gamma_{ij}=\psi^4\delta_{ij}.
$$

The sphere $R=2M$ corresponds to $\rho=M/2$. The isotropic coordinate branches on either side both cover $R\geq 2M$ ([Brügmann, section 2](https://arxiv.org/pdf/gr-qc/9608050#page=4)). Small values of the parameter in this code cannot by themselves identify a black-hole interior.

The poster's “3+0” refers here to a calculation on a spatial slice with no time evolution. The inverse spatial metric contains $\psi^{-4}$. The **fourth root** used below is a prescription adopted from [Dhaulakhandi & Behera, Eq. 5](https://arxiv.org/pdf/2112.15508#page=2). It does not follow from simply inverting the spatial metric. [Kohli's note](https://arxiv.org/abs/1110.6204) also explains a limitation of the geometric argument cited in the slides.

$$
s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad G=1,
$$

$$
H_5=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK.
$$

To match the code, use $r$ for the external scan parameter, $G=1$ and $M=5$. The presentation mentions five solar masses. The code supplies no conversion from solar masses or mapping of the energy scale to SI units. All values here are in model units.

<a name="particle-action"></a>

### What follows from a particle action?

I now distinguish the source mass $M$ from a probe of rest mass $\mu>0$. Write $p^2=\delta^{ij}p_i p_j$ for the Euclidean square of its canonical momentum. The transformation to isotropic coordinates requires changing the radial variable as well as the angles. In the static exterior $\rho>M/2$, the [line element](https://arxiv.org/pdf/gr-qc/9608050#page=4) is

$$
ds^2=-\alpha^2dt^2+\gamma_{ij}dx^i dx^j,\qquad
\alpha=\frac{1-M/(2\rho)}{1+M/(2\rho)},\qquad \gamma_{ij}=\psi^4\delta_{ij}.
$$

With coordinate time $t$ and $v^i=dx^i/dt$, the relativistic action $S=-\mu\int d\tau$ gives the following [Legendre transform](https://arxiv.org/pdf/1508.06755#page=5).

$$
L=-\mu\sqrt{\alpha^2-\gamma_{ij}v^iv^j},\qquad
H_t=p_iv^i-L=\alpha\sqrt{\mu^2+\psi^{-4}p^2}.
$$

This is the classical energy conjugate to $t$. Even at small local momentum its leading terms are $\alpha\mu+\alpha\psi^{-4}p^2/(2\mu)$. The rest term varies with position. At fixed energy $E$ the corresponding Jacobi metric in the allowed region is $(E^2/\alpha^2-\mu^2)\gamma_{ij}$ [Gibbons, Eq. (2.11)](https://arxiv.org/pdf/1508.06755#page=6).

A different question is to put a nonrelativistic particle on the spatial manifold, with $L_{\rm sp}=\mu\gamma_{ij}\dot x^i\dot x^j/2$. This gives $H_{\rm sp}=\psi^{-4}p^2/(2\mu)$. With [Laplace–Beltrami ordering](https://arxiv.org/pdf/hep-th/9602095#page=3), no extra curvature coupling and $\hbar=1$, the spatial operator acts on a scalar wavefunction $f$ as

$$
\widehat H_{\rm sp} f=-\frac{1}{2\mu\psi^6}\nabla\cdot(\psi^2\nabla f),
\qquad dV=\psi^6d^3x .
$$

Here $\psi$ depends on position inside the derivative. This is why changing only the power on the front of the old matrix would be insufficient. The [executed calculation](../notebooks/hamiltonian-check.ipynb) solves a separate radial example between the same two walls at $R/M=2.5$ and $R/M=6$ on a third grid uniform in isotropic radius with zero values at both ends. The walls and the ordering are explicit choices. They give a checkable eigenvalue problem, with a known flat-space limit. The poster did not impose these walls.

## 3. Build the discrete operator

Slide 12 and [the matrix construction](../hawkingrad.py#L22-L80) use four grid points. For $j,k=0,1,2,3$,

$$
Q_d=\sqrt{\frac{\pi}{8}}\operatorname{diag}(-2,-1,0,1),\qquad
F_{jk}=\frac{1}{2}e^{2\pi i jk/4},\qquad
P_d=F^\dagger Q_d F.
$$

Write $B=P_d^2$ and let $I$ be the two-dimensional identity. The following $16\times16$ operator is `HmtrxP` in the original code.

$$
K=\frac{B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B}{2}.
$$

$$
H(r)=s(r)K,\qquad s(r)=\frac12\left(1+\frac{5}{2r}\right)^{1/4}.
$$

Each copy of $B$ spans **two** qubits. The pairs are (1,2), (2,3) and (3,4), numbered from the left. Three independent four-point axes would require $4^3=64$ states and six qubits. The [reconstruction](../reproduction/model.py) preserves the four-qubit encoding used in the project.

A useful check is to compare the two isotropic coordinates that give the same sphere area. For $r=\rho$ I get

$$
\frac{dR}{d\rho}=1-\frac{M^2}{4\rho^2},\qquad R(\rho)=R\left(\frac{M^2}{4\rho}\right).
$$

At $M=5$, $R(1)=R(6.25)=12.25$, yet the two model energies are 0.134282 and 0.106790. The scale I used depends on the branch. It cannot be interpreted as a function of sphere area alone. Below $\rho=2.5$ reducing $\rho$ increases $R$. At $\rho=0.2$ the areal radius is already 36.45. Meanwhile $E_0(r)$ grows smoothly as $r$ decreases, approaching a multiple of $r^{-1/4}$ for $r\ll M$. Neither expression singles out 1.

### What carries the kinetic energy?

The subscripts on `Px2_`, `Py2_` and `Pz2_` suggest Cartesian components. In the actual four-qubit space they refer to overlapping pairs. A convenient local identity follows from the trace expansion of $B$.

$$
B=\frac{\pi}{16}\left(3I_4+X\otimes I+2I\otimes X+2X\otimes X\right).
$$

For signs $(+,+),(+,-),(-,+),(-,-)$, the four eigenvalues in that order are $\pi/2,0,\pi/8,\pi/8$. The only zero requires $(+,-)$. Two neighboring pairs cannot both have this pattern. In the ground state the three expectations are $(0,\pi/8,0)$ and the half in $K$ gives $\pi/16$. On three independent four-level registers the all-zero momentum choice is allowed. [Change the signs](https://tihulu.github.io/400-Project-METU/#paper) to test this.

I read $K$ by itself as a kinetic term in units with probe mass one. The extra scale $s$ also includes a half, so at $M=0$ the poster prescription gives $K/2$. The other mass $M$ belongs to the background. Nothing in the model specifies a particle species or calibrates the grid to physical wavelengths. The four-qubit state is a trial state for this finite kinetic operator. Its ground energy is distinct from the energy of the source and from the energy $\hbar\omega$ of an emitted quantum. [My comparison with the paper](../further/sources.md) and the [separate radiation calculation](../further/hawking.py) spell out the inputs each requires.

## 4. Solve the same problem two ways

**Pauli expansion.** Slide 13 introduces the change of basis. Orthogonality under the trace gives the coefficient of each four-qubit Pauli string $S$ as $c_S=\operatorname{Tr}(SK)/16$. Of 256 possible strings, [eight survive](../reproduction/reference/pauli.csv). The subscripts 1 through 4 below count from the left, matching the printed Qiskit order $q_3q_2q_1q_0$.

$$
\frac{32K}{\pi}=9I_{16}+X_1+3X_2+3X_3+2X_4+2(X_1X_2+X_2X_3+X_3X_4).
$$

**Exact check.** Replace every $X_j$ by its eigenvalue $x_j=\pm1$. The signs $(+,-,+,-)$ give $9+1-3+3-2-6=2$. [Enumerating all 16 choices](../reproduction/test_model.py) confirms this is the unique minimum. Therefore $E_0(K)=\pi/16$. The exact ground state is a product state, so this instance requires no entanglement to reach the minimum.

**Variational check.** A circuit prepares a normalized trial state. A classical optimizer varies the angles to minimize

$$
E(\theta)=\langle\psi(\theta)|K|\psi(\theta)\rangle\geq E_0(K).
$$

The new [Qiskit run](../reproduction/run.py) uses four layers of $R_y$ rotations separated by three layers of CZ gates connecting every pair. SLSQP uses local gradient information. SPSA probes two opposite random perturbations at a time. Both start from the same seeded angles and allow 1,000 iterations. SLSQP uses a function tolerance of $10^{-12}$. SPSA uses automatic calibration. Expectations come from a statevector with no shot noise. [Panel B](../reproduction/reference/comparison-en.svg) tracks the smallest error among all evaluations so far, including trial points. The [new benchmark](../further/README.md) uses a separate call budget and also tests finite sampling.

Since $s(r)>0$, multiplying the objective by $s(r)$ preserves its minimizers. Each fitted state is reused at all radii. The script checks the analytic prediction against 39 independent Hermitian diagonalizations to absolute tolerance $10^{-12}$.

## The archived sweep

The [poster](../Project%20poster%20400.pdf) and the notebook's dense reference use $K$. The eight [hard-coded coefficients](../hawkingrad.py#L82-L89) give $2K$. This difference is also visible between Eq. 5 and [Eqs. 11–12 of the cited preprint](https://arxiv.org/pdf/2112.15508#page=3). Independently, [the loop](../hawkingrad.py#L116-L121) writes each result back into `Hp`. A fresh sweep starting at 0.1 therefore sends $2K\prod_{j=1}^{i}s(r_j)$ to VQE at step $i$.

Set $B_i=P_i^2$ and $s=s(r)$. These are the two operators before and after the inner factors disappear.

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

In the 2022 script, `HmtrxP` is $K$. Before the first multiplication, `Hp` is $H_{12}/s=2K$. Multiplying it by $s$ once gives $H_{12}$.

| $r$ | Poster minimum | Doubling alone | Doubling and repeated multiplication |
| ---: | ---: | ---: | ---: |
| 0.1 | 0.221689 | 0.443377 | 0.443377 |
| 1.0 | 0.134282 | 0.268563 | 0.044639 |
| 2.0 | 0.120239 | 0.240478 | 0.000500 |
| 3.9 | 0.111117 | 0.222233 | 0.000000018 |

The three columns give **exact minima** calculated directly from the operators. A useful experiment is to reverse the grid in [the sweep test](../reproduction/test_model.py). At a given radius only the cumulative result changes. As $r$ grows, the poster prediction approaches $\pi/32$.

**The fit on slide 15.** The notebook fits the Aer SLSQP points to $E=a(b+c/r)^{1/4}$, reporting roughly $a=0.808$, $b=-0.065$, $c=0.255$. Taking the fourth power gives $E^4=a^4b+a^4c/r$. Only two parameter combinations can be identified. The fitted curve also loses its real domain near $r=3.9$ and the notebook records an invalid-power warning. The fit describes one archived run and should not be extrapolated as a physical law.

**What remains after correcting the scale?** At $r=0.2$ the first Aer SLSQP marker is about 1.84. The loop minimum is 0.424939. Reoptimizing with a statevector gave roughly 0.427 in the archived image. My [fixed-sample experiment](../further/README.md) found a way to reproduce the peak. With those draws, all 16 finite differences were zero even though the exact gradient norm was 0.689. The first point of the old scan disagrees with this reconstruction. The original step history is missing.

To ask about reversibility I [evolved four qubits](https://tihulu.github.io/400-Project-METU/#purity) and compared the purity of two of them with the return probability of all four. For [scattering](https://tihulu.github.io/400-Project-METU/#waves) I solved a separate classical wave equation. Neither calculation contains a quantum radiation state or a changing black-hole mass.

## Archive guide

| Files | How they relate to the calculation |
| --- | --- |
| [Early matrices](../targethamiltonian.py), [tensor products](../tensor%20const.py), [coupled oscillators](../untitled4.py) | Exploratory bases, potentials and tensor products leading to the oscillator work. |
| [Manual expansion](../harmonicoscilatordeneme.py), [VQE test](../runhamiltonian.py) | The script computes raw traces. The active `H2_op` in the test equals $16H_1$. Its minimum is 8. The [oscillator notebook](../workingcopyofharmonicosc.ipynb) includes the factor $1/16$ and checks against PennyLane. |
| [Pauli tutorial](../Qiskit-Pauli_decomposing.ipynb) | Contribution by [osbama](https://github.com/osbama) explaining tensor products, measurements and Qiskit Operator Flow. |
| [Radial notebook](../hawkingradipytsim.ipynb) | The poster plots use Aer with $R_y$ and CZ. Each optimizer also refines its Aer parameters on a statevector. The notebook saves plot images rather than full radial arrays. |
| [Radial script](../hawkingrad.py) | A different experiment uses $R_x,R_y,R_z$ with CZ on Aer and CX for statevector refinement. |
| [SC18 directory](../simulating-mss-qc-on-quantum-computers-master/), [Mathematica code](../matmetcode.txt) | External reference material for oscillator and cosmology examples. Its Qiskit ACQUA settings and outputs belong to that separate project. |

**Why the new entry point exists.** The notebooks use legacy `opflow` and `QuantumInstance` APIs. The radial notebook also mixes 30- and 39-point arrays, reuses mutable variables between runs and ends with an unexecuted syntax error. Its saved execution counts indicate multiple sessions. The new runner extracts the two archived plots without executing those cells. It reproduces the matrices and performs a controlled experiment without claiming to recreate the original random samples.

Further reading · [Peruzzo et al. on VQE](https://arxiv.org/abs/1304.3061) · [Joseph et al. on discrete cosmology models](https://arxiv.org/abs/2105.13849) · [Reproduction commands](../README.md#reproduce-the-results)
