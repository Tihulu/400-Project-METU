# Reading my 2022 results against the sources

[Türkçe](sources.tr.md) · [Radius study](README.md) · [Project](../README.md) · [Slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Poster](../Project%20poster%20400.pdf) · [Derivation](../docs/model.md)

In the abstract on slide 3 and the poster, I asked how the lowest energy estimated by VQE changes with radius. Questions about reversibility and information loss motivated that experiment. My actual observable was the expectation value of a finite Hamiltonian at each chosen radius. The checks below are retrospective. Page numbers count PDF pages from one.

## Which Hamiltonian did I evaluate?

The last equation in the poster's left column follows Dhaulakhandi and Behera [1], [p. 2, Eq. (5)](https://arxiv.org/pdf/2112.15508#page=2). Slide 12 uses their Fourier construction on [pp. 2–3, Eqs. (6)–(10)](https://arxiv.org/pdf/2112.15508#page=3). To compare the normalizations I write

$$
\begin{aligned}
B&=(F^\dagger Q_d F)^2,\qquad s(r)=\tfrac12(1+M/(2r))^{1/4},\\
K&=\tfrac12(B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B).
\end{aligned}
$$

Here $G=1$. The [script](../hawkingrad.py#L32-L63) uses a four-point grid and $I=I_2$. Each $B$ acts on two qubits. The three pairs overlap, giving 16 amplitudes. Three independent four-point axes would require 64.

| What I compared | Operator at the indicated step | Exact minimum at $M=5$, $r=1$ |
| --- | --- | ---: |
| Poster, [1] Eq. (5), [dense reference](../hawkingrad.py#L164-L170) | $s(r)K$ | 0.134282 |
| [1], [p. 3, Eqs. (11)–(12)](https://arxiv.org/pdf/2112.15508#page=3), [hard-coded Pauli terms](../hawkingrad.py#L75-L89) scaled once | $2s(r)K$ | 0.268563 |
| [Original loop](../hawkingrad.py#L115-L121) starting at 0.1 in steps of 0.1 | $2K\prod_{j=1}^{i}s(r_j)$ | 0.044639 |

Eq. (5) divides each squared momentum by two **inside** the brackets. Eq. (11) drops those divisors. For example, the identity coefficient inside Eq. (12) adds to $9\pi/16$, twice the [coefficient in $K$](../reproduction/reference/pauli.csv). The loop then overwrites the operator at each step. The table gives exact eigenvalues of these three constructions, independent of optimizer performance.

## What the plots can tell me

Slide 14 and the poster's results show **Aer simulations**, SLSQP on the left and SPSA on the right. My discussion on slide 15 highlighted deviations below $r=1$. The curves also separate above it. All eight Pauli terms commute, so I can check the minimum over the 16 combinations of $X$ eigenvalues. This gives $E_0(K)=\pi/16$ and, for the poster Hamiltonian,

$$
E_0(r)=\frac{\pi}{32}\left(1+\frac{5}{2r}\right)^{1/4}.
$$

This function is smooth for every $r>0$. Positive rescaling preserves the ground state. There is no threshold at one. I fitted the form $E=a(b+c/r)^{1/4}$ from [1], [p. 4, §V](https://arxiv.org/pdf/2112.15508#page=4). Raising both sides to the fourth power gives $E^4=a^4b+a^4c/r$, so the data can determine only the products $a^4b$ and $a^4c$. I use model units because the script supplies no conversion from the five solar masses mentioned on slide 15.

## Geometry and the information question

* **Slide 7.** [Mushotzky, PDF p. 6](https://www.astro.umd.edu/~richard/ASTRO350/Astro350_2020_class08.pdf#page=6) gives the horizon's areal radius $R=2GM/c^2$. The redshift argument concerns a distant observer comparing stationary clocks.
* **Slide 8 and the poster.** I used the same letter for two radii. In geometric units [Brügmann, p. 4, Eqs. (2)–(6)](https://arxiv.org/pdf/gr-qc/9608050#page=4) gives $R=\rho\psi^2$, $\psi=1+M/(2\rho)$. Both isotropic branches cover $R\geq2M$, meeting at $\rho=M/2$. As $\rho\to0$, $R\to\infty$. The scan treats $r$ as an external number. Decreasing it does not trace an infalling trajectory.
* **Slide 9.** Kohli [3] places a plus sign before $\hbar^2\nabla^2$ in the position representation on [p. 3, Eqs. (8)–(10)](https://arxiv.org/pdf/1110.6204#page=3). With $p^2=-\hbar^2\nabla^2$, its sign differs from the poster's positive kinetic term. Inverting the positive spatial metric $\gamma_{ij}=\psi^4\delta_{ij}$ gives $\psi^{-4}\delta^{ij}$. I treat the fourth root in [1] as a modeling assumption.
* **Slide 3.** [Kohli, pp. 5–6](https://arxiv.org/pdf/1110.6204#page=5) discusses a conditional zero at $r=0$. My abstract's claim about vanishing at the horizon overstates that argument. [Kohli's own caveat](https://arxiv.org/abs/1110.6204) flags the geometric limitation. A zero at one point cannot establish loss of unitarity. Testing [thermal emission](https://doi.org/10.1007/BF02345020) or [information loss](https://doi.org/10.1103/PhysRevD.14.2460) would require physical observables and evolution beyond this static energy calculation.

## Guide to the remaining references

* **Slides 3–6.** [Joseph et al., pp. 1–3](https://arxiv.org/pdf/2105.13849#page=3) [2] describe VQE in quantum cosmology. [Microsoft Azure](https://azure.microsoft.com/en-us/overview/what-is-a-qubit/#introduction) [4] introduces qubits. I measured no computational speedup.
* **Slide 10.** Slide 17 labels both Mushotzky and Illinois as [6]. The poster's [6] is [Illinois, pp. 1–3, Eqs. (2)–(5)](https://courses.physics.illinois.edu/phys485/fa2015/web/variational.pdf#page=3). I could not retrieve the original [Toffoli lecture](http://www.physics.metu.edu.tr/~hande/teaching/741-lectures/lecture-01.pdf) [5]. For fixed $H$, changing the trial state changes its expectation value. The exact expectation is bounded below by the ground energy.
* **Slides 11–13.** [Peruzzo et al., p. 2, Fig. 1](https://arxiv.org/pdf/1304.3061#page=2) show the measurement and optimization loop. For a Pauli string $S$, the corrected slide 13 coefficient is $2^{-n}\operatorname{Tr}(SH)$, using ordinary matrix multiplication inside the trace. My four-qubit circuit caption identifies an **oscillator example**. The poster describes $R_y$ and CZ, while the [radial script](../hawkingrad.py#L125-L153) also tries other rotations and entanglers.
