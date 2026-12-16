# Reading my 2022 results against the sources

[Türkçe](sources.tr.md) · [Radius study](README.md) · [Project](../README.md) · [Slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Poster](../Project%20poster%20400.pdf) · [Derivation](../docs/model.md)

**[Observational follow-up](observatory/README.md#source-bands)** · [29 measurements and limits](observatory/sources.csv) · [Reproduce the comparison](../notebooks/source-bands.ipynb). The linked data guide maps each row to its publication, instrument, epoch and units. I added this comparison after the 2022 project. It uses the [Schwarzschild photon number spectrum](stellar.md) independently of the poster Hamiltonian.

I now [derive both particle Hamiltonians](../further/hamiltonian.md) and [test the two grids](../notebooks/hamiltonian.ipynb). The fourth root below identifies the poster convention.

In the abstract on slide 3 and the poster, I asked how the lowest energy estimated by VQE changes with radius. Questions about reversibility and information loss motivated that experiment. My actual observable was the expectation value of a finite Hamiltonian at each chosen radius. The checks below are retrospective. Page numbers count PDF pages from one.

I follow the energy from Eq. 5 to the matrix in 11 and the measurement weights in 12. A Pauli expansion preserves its input matrix. The discrepancy is already present in 11.

$$
H_5^{(d)}=sK,\qquad H_{11}=H_{12}=2sK
$$

[Equations and experiments](https://tihulu.github.io/400-Project-METU/#simulation-map) · [Open the slides](https://tihulu.github.io/400-Project-METU/#presentation-equations) · [Methods and outputs](../docs/model.md#simulation-map)

## Which Hamiltonian did I evaluate?

The last equation in the poster's left column follows Dhaulakhandi and Behera [1], [p. 2, Eq. (5)](https://arxiv.org/pdf/2112.15508#page=2). Slide 12 uses their Fourier construction on [pp. 2–3, Eqs. (6)–(10)](https://arxiv.org/pdf/2112.15508#page=3). I use the same symbols for both calculations.

**Equations 6–10.** $Q_d$ is diagonal in the position basis. $F$ maps the amplitudes to the momentum basis. Both indices run from $0$ to $N-1$.

$$
\begin{aligned}
(Q_d)_{jj}&=\sqrt{\frac{\pi}{2N}}\,(j-N/2),\\
F_{jk}&=N^{-1/2}e^{2\pi i jk/N},\quad P=F^\dagger Q_d F,\\
Q_d\big|_{N=4}&=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1).
\end{aligned}
$$

For four points I get this momentum matrix after taking a common factor out of the entries.

$$
P=\frac{\sqrt\pi}{4\sqrt2}
\begin{pmatrix}
-1 & -1-i & -1 & -1+i\\
-1+i & -1 & -1-i & -1\\
-1 & -1+i & -1 & -1-i\\
-1-i & -1 & -1+i & -1
\end{pmatrix} .
$$

I square it to obtain $B$ and place a copy on each neighboring pair of qubits.

$$
\begin{aligned}
B&=(F^\dagger Q_d F)^2,\qquad s(r)=\tfrac12(1+M/(2r))^{1/4},\\
K&=\tfrac12(B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B).
\end{aligned}
$$

Here $G=1$. The [script](../hawkingrad.py#L32-L63) uses a four-point grid and $I=I_2$. Each $B$ acts on two qubits. The three pairs overlap, giving 16 amplitudes. Three independent four-point axes would require 64.

**Equations 5 and 11.** I write $B_x,B_y,B_z$ for the three tensor products above. They represent the squared momenta $P_x^2,P_y^2,P_z^2$ in order. I abbreviate $s(r)$ to $s$.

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

| What I compared | Operator at the indicated step | Exact minimum at $M=5$, $r=1$ |
| --- | --- | ---: |
| Poster, [1] Eq. (5), [dense reference](../hawkingrad.py#L164-L170) | $s(r)K$ | 0.134282 |
| [1], [p. 3, Eqs. (11)–(12)](https://arxiv.org/pdf/2112.15508#page=3), [hard-coded Pauli terms](../hawkingrad.py#L75-L89) scaled once | $2s(r)K$ | 0.268563 |
| [Original loop](../hawkingrad.py#L115-L121) starting at 0.1 in steps of 0.1 | $2K\prod_{j=1}^{i}s(r_j)$ | 0.044639 |

Eq. (5) divides each squared momentum by two **inside** the brackets. Eq. (11) drops those divisors. For example, the identity coefficient inside Eq. (12) adds to $9\pi/16$, twice the [coefficient in $K$](../reproduction/reference/pauli.csv). The loop then overwrites the operator at each step. The table gives exact eigenvalues of these three constructions, independent of optimizer performance.

<a name="normalization"></a>

### Which part can I call an error?

With a common momentum convention, tensor embedding and energy unit, the change from (5) to (11) in [arXiv:2112.15508v1](https://arxiv.org/abs/2112.15508v1) is a normalization inconsistency. The Fourier matrix in (8) reproduces the momentum in (10). The twelve terms in (12) combine to eight and agree with (11). The normalized trace doubles from $9\pi/32$ to $9\pi/16$ before applying $s$. A unitary change of basis cannot do that. The factor of two preserves the ground space and doubles every gap. A new energy unit could absorb it, but I found no conversion at this step.

$$
\begin{aligned}
\frac{1}{16}\operatorname{Tr}(H_5/s)&=\frac{9\pi}{32},\\
\frac{1}{16}\operatorname{Tr}(H_{11}/s)&=\frac{1}{16}\operatorname{Tr}(H_{12}/s)=\frac{9\pi}{16}.
\end{aligned}
$$

With $x=r/(GM)=10$, I obtain 0.099380 from (5) and 0.198759 from (12). The right edge of [Fig. 4(b)](https://arxiv.org/pdf/2112.15508#page=6) shows a red reference around 0.10 and blue estimates around 0.20. The colors are reversed on my poster. This rough agreement cannot establish which operator the authors used in each run.

$$
E_5(x)=\frac{\pi}{32}\left(1+\frac{1}{2x}\right)^{1/4},\qquad E_{12}(x)=2E_5(x).
$$

In my own loop the clearest control is $M=0$. Repeating an unchanged physical input should leave the matrix unchanged. Instead, the $i$th iteration gives $2^{1-i}K$ starting at $i=1$. The [zero-mass control](https://tihulu.github.io/400-Project-METU/#check) isolates this programming error without any variational optimization.

The **fourth root** raises a separate question. In [Kohli, Eqs. (8)–(11)](https://arxiv.org/pdf/1110.6204#page=3), the cited earlier source, (10) prints $\psi^{1/4}$ multiplying the Laplacian. Isolating it would give $\psi^{-1/4}$ on the other side. Equation (11) prints $\psi^4$. The mismatch is independent of the metric signature. The [particle action](../docs/model.md#particle-action) explains which inverse, clock and mass enter two conventional models. I retain the original scale when [checking the poster](../notebooks/hamiltonian-check.ipynb).

Here is Kohli’s sign convention in my notation, with $\psi=1+M/(2\rho)$ and $\nabla^2=\partial_x^2+\partial_y^2+\partial_z^2$. The minus sign on the spatial part of his spacetime metric carries through to $H_K$. Quantization substitutes $p_i=-i\hbar\partial_i$.

$$
\begin{aligned}
(8)\quad d\ell_K^2&=-\psi^4(dx^2+dy^2+dz^2),\\
(9)\quad H_K&=-\tfrac12\psi^{1/4}(p_x^2+p_y^2+p_z^2),\\
(10)\quad \hat H_K&=+\tfrac12\psi^{1/4}\hbar^2\nabla^2 .
\end{aligned}
$$

For a positive spatial metric I use $+\psi^4\delta_{ij}$. Its inverse carries $\psi^{-4}$ because $\psi^{-4}\psi^4=1$. The sign and the exponent are separate checks.

Use $\chi$ for the wavefunction to keep it distinct from the metric factor $\psi$. The first line is Kohli’s printed (11). The second follows by dividing $\hat H_K\chi=E\chi$ by the factor in (10).

$$
\begin{aligned}
(11)\qquad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{4}\chi,\\
(10)\ \Longrightarrow\quad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{-1/4}\chi .
\end{aligned}
$$

## What I adopted and what I tested

I used the preprint [*Quantum Simulation of Hawking Radiation Using VQE Algorithm on IBM Quantum Computer*](https://arxiv.org/abs/2112.15508) as my starting point. My poster was an attempt to reproduce the energy calculation and check it independently. The fourth-root scaling, the grid and the four-qubit operator all appear in the preprint. What I can add is a test of the actual operators, the effect of the optimizer and the limits of the physical interpretation.

| Question | Dhaulakhandi & Behera | My 2022 experiment |
| --- | --- | --- |
| What did the circuit minimize? | The preprint specifies Eq. (12), built from squared momenta on four qubits | Those same initial Pauli terms. My loop then carried each previous multiplier forward. |
| What was varied? | Three trial circuits with SPSA, black-hole mass and distance | With $M=5$ I compared SLSQP and SPSA on a circuit of $R_y$ rotations and CZ gates. I also tried a second circuit in the script. |
| What was on the horizontal axis? | Distance labeled in units of $GM$ in [Fig. 4b](https://arxiv.org/pdf/2112.15508#page=6) | The numerical value `r`. At $M=5$ and $G=1$, `r=1` corresponds to a ratio 0.2 if both parameters have compatible units. |
| What came out? | Energy estimates, then fitted curves and temperature and power plots using known mass dependences | A matrix minimum, a variational estimate and a fit to one scan. The oscillator gave me a known spectrum to check first. |

**Which system carries the energy?** The paper calls the operator a black-hole Hamiltonian. I can give the code a narrower interpretation. The four qubits represent one vector of 16 amplitudes. The terms resemble the kinetic energy of a test particle in units with particle mass one. $M$ is an external source parameter. The circuit has no variables for the gravitational field, no photon number and no energy transfer from the source. It is the ground energy of this encoded kinetic operator that I can compute. Higher trial energies tell me about the prepared state, the operator normalization and the quality of the estimate.

### A check on the temperature argument

In [Section V and Figs. 3–5](https://arxiv.org/pdf/2112.15508#page=5), the authors infer a mass from an energy fit and use the known dependence of temperature and power on mass. For a fit at fixed $r$, $E=a(b+cM)^{1/4}$ gives $M=((E/a)^4-b)/c$ when $ac\ne0$. In particular the offset $b$ matters. The exact four-qubit reference needs no fit. Inverting it and specifying the temperature at infinity in natural units gives

$$
M=2r\left[\left(\frac{32E_5}{\pi}\right)^4-1\right],\qquad T_H=\frac{1}{8\pi M}.
$$

The first equation recovers the parameter I put into the matrix, given $r$ and the normalization. The second requires [Hawking’s result](https://doi.org/10.1007/BF02345020). For $(M,r)=(5,5)$ and $(10,10)$ the entire matrix is identical and $E_5=0.108648$ both times, while $T_H$ halves. At fixed $M$, $T_H$ at infinity stays fixed as I move the radius slider. A local thermometer would require a specification of the observer and field state. The [interactive comparison](https://tihulu.github.io/400-Project-METU/#paper) lets me change one or both inputs. In a [separate spectrum calculation](https://tihulu.github.io/400-Project-METU/#hawking) I supply the thermal distribution explicitly.

## What the plots can tell me

Slide 14 and the poster's results show **Aer simulations**, SLSQP on the left and SPSA on the right. My discussion on slide 15 highlighted deviations below $r=1$. The curves also separate above it. All eight Pauli terms commute, so I can check the minimum over the 16 combinations of $X$ eigenvalues. This gives $E_0(K)=\pi/16$ and, for the poster Hamiltonian,

$$
E_0(r)=\frac{\pi}{32}\left(1+\frac{5}{2r}\right)^{1/4}.
$$

This function is smooth for every $r>0$. Positive rescaling preserves the ground state. There is no threshold at one. I fitted the form $E=a(b+c/r)^{1/4}$ from [1], [p. 4, `V](https://arxiv.org/pdf/2112.15508#page=4). Raising both sides to the fourth power gives $E^4=a^4b+a^4c/r$, so the data can determine only the products $a^4b$ and $a^4c$. I use model units because the script supplies no conversion from the five solar masses mentioned on slide 15.

## Geometry and the information question

* **Slide 7.** [Mushotzky, PDF p. 6](https://www.astro.umd.edu/~richard/ASTRO350/Astro350_2020_class08.pdf#page=6) gives the horizon's areal radius $R=2GM/c^2$. The redshift argument concerns a distant observer comparing stationary clocks.
* **Slide 8 and the poster.** I used the same letter for two radii. In geometric units [Brügmann, p. 4, Eqs. (2)–(6)](https://arxiv.org/pdf/gr-qc/9608050#page=4) gives $R=\rho\psi^2$, $\psi=1+M/(2\rho)$. Both isotropic branches cover $R\geq2M$, meeting at $\rho=M/2$. As $\rho\to0$, $R\to\infty$. The scan treats $r$ as an external number. Decreasing it does not trace an infalling trajectory.

$$
\begin{aligned}
\rho^2&=x^2+y^2+z^2,\quad \psi=1+\frac{M}{2\rho},\\
R&=\rho\psi^2,\qquad \alpha=\frac{1-M/(2\rho)}{\psi},\\
ds^2&=-\alpha^2dt^2+\psi^4(dx^2+dy^2+dz^2),\\
\gamma_{ij}&=\psi^4\delta_{ij},\qquad \gamma^{ij}=\psi^{-4}\delta^{ij}.
\end{aligned}
$$

* **Slide 9.** Kohli [3] places a plus sign before $\hbar^2\nabla^2$ in the position representation on [p. 3, Eqs. (8)–(10)](https://arxiv.org/pdf/1110.6204#page=3). With $p^2=-\hbar^2\nabla^2$, its sign differs from the poster's positive kinetic term. Inverting the positive spatial metric $\gamma_{ij}=\psi^4\delta_{ij}$ gives $\psi^{-4}\delta^{ij}$. I treat the fourth root in [1] as a modeling assumption.

$$
p^2=-\hbar^2\nabla^2,\qquad \hat H_K=-\tfrac12\psi^{1/4}p^2,\qquad H_5=+\tfrac14\psi^{1/4}p^2.
$$

* **Slide 3.** [Kohli, pp. 5–6](https://arxiv.org/pdf/1110.6204#page=5) discusses a conditional zero at $r=0$. In the isotropic coordinate above, $\rho\to0^+$ gives $R\to\infty$ at the other end of the spatial slice. My abstract's claim about vanishing at the horizon overstates that argument. [Kohli's own caveat](https://arxiv.org/abs/1110.6204) flags the geometric limitation. A zero at one point cannot establish loss of unitarity. Testing [thermal emission](https://doi.org/10.1007/BF02345020) or [information loss](https://doi.org/10.1103/PhysRevD.14.2460) would require physical observables and evolution beyond this static energy calculation.

## Guide to the remaining references

* **Slides 3–6.** [Joseph et al., pp. 1–3](https://arxiv.org/pdf/2105.13849#page=3) [2] describe VQE in quantum cosmology. [Microsoft Azure](https://azure.microsoft.com/en-us/overview/what-is-a-qubit/#introduction) [4] introduces qubits. I measured no computational speedup.
* **Slide 10.** Slide 17 labels both Mushotzky and Illinois as [6]. The poster's [6] is [Illinois, pp. 1–3, Eqs. (2)–(5)](https://courses.physics.illinois.edu/phys485/fa2015/web/variational.pdf#page=3). I could not retrieve the original [Toffoli lecture](http://www.physics.metu.edu.tr/~hande/teaching/741-lectures/lecture-01.pdf) [5]. For fixed $H$, changing the trial state changes its expectation value. The exact expectation is bounded below by the ground energy.

In the Illinois derivation, $b_n$ is the amplitude of the trial state in eigenstate $n$ of $H$. The energy is a weighted mean with nonnegative weights adding to one.

$$
\begin{aligned}
H|\psi_n\rangle&=E_n|\psi_n\rangle,\qquad E_n\ge E_0,\\
|\tilde\psi\rangle&=\sum_n b_n|\psi_n\rangle,\qquad \sum_n|b_n|^2=1,\\
\tilde E&=\langle\tilde\psi|H|\tilde\psi\rangle=\sum_n |b_n|^2 E_n\ge E_0 .
\end{aligned}
$$

* **Slides 11–13.** [Peruzzo et al., p. 2, Fig. 1](https://arxiv.org/pdf/1304.3061#page=2) show the measurement and optimization loop. For a Pauli string $S$, the corrected slide 13 coefficient is $2^{-n}\operatorname{Tr}(SH)$, using ordinary matrix multiplication inside the trace. My four-qubit circuit caption identifies an **oscillator example**. The poster describes $R_y$ and CZ, while the [radial script](../hawkingrad.py#L125-L153) also tries other rotations and entanglers.
