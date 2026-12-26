# Weak coupling on an open SU(2) strip

Consider a strip of $N\ge 1$ unit plaquettes, one square across, with open ends. All $2N+2$ vertices obey Gauss's law. All $3N+1$ link spins are unrestricted. Write $x=g_0^2>0$ and use the magnetic normalization $\eta=1$. Denote the dimensionless physical gap by $\delta_N(x)=a\Delta_N(x)$.

This working derivation gives a **joint small-coupling region** and a **fixed-length limit**.

$$
0<x\le w_N=\frac{1}{10^6 N^4}
\quad\Longrightarrow\quad
\delta_N(x)\ge\frac{5483}{5000}>1,
\qquad
\lim_{x\downarrow0}\delta_N(x)=2\sqrt{2-\cos\frac{\pi}{N+1}}.
$$

For every fixed $N$ we also obtain an explicit positive bound valid for all $x>0$, given in section 6. The bound deteriorates with length. None of these statements settles whether $\inf_{N,x}\delta_N(x)>0$. The constants in the small-coupling region were chosen for simplicity.

## 1. An exact tree frame

Orient the top and bottom rails $U_i,D_i$ to the right, $1\le i\le N$, and the rungs $W_j$ upwards, $0\le j\le N$. Use the shifted Hamiltonian

$$
H_x=\frac{x}{2}\sum_e C_e+\frac{1}{x}\sum_{i=1}^N(2-\operatorname{Tr}g_i),
\quad
g_i=B_{i-1} W_{i-1}U_iW_i^{-1}D_i^{-1}B_{i-1}^{-1},
\quad B_i=D_1\cdots D_i,\quad B_0=I .
$$

The trace is fundamental, $C_e$ has eigenvalue $j_e(j_e+1)$, and adding $2N/x$ to the original dimensionless Hamiltonian leaves the gap unchanged. With Pauli matrices $\sigma_a$, a path $e^{it\sigma_a}$ moves at twice the generator speed in this Casimir convention. Thus the kinetic form has coefficient $x/8$ in those derivatives.

The bottom rail and all rungs form a spanning tree. Gauge fixing them to the identity leaves $U_i=g_i$ and one residual simultaneous conjugation. Conditional on the tree links, changing the independent top links to the $g_i$ preserves normalized product Haar measure. The physical Hilbert space is therefore the simultaneous-conjugation invariant subspace on $SU(2)^N$. It retains the relative axes of the loops. The original operator on the compact product group has compact resolvent and a simple positive vacuum by ellipticity and positivity improvement. Gauge invariance of its positive normalized vacuum follows from uniqueness.

Use $g_i=\exp(i q_i\cdot\sigma)$, $r_i=|q_i|<\pi$ and $Q^2=\sum_i r_i^2$. The excluded points are outside the local chart used below. Let $L_i p_i$ and $R_i p_i$ be the vectors of the three directional derivatives with coordinate covector $p_i$, for left and right multiplication by $e^{it\sigma_a}$. In this convention

$$
L_i=P_i+r_i\cot r_i(I-P_i)-[q_i]_\times,\qquad
R_i=P_i+r_i\cot r_i(I-P_i)+[q_i]_\times.
$$

Here $P_i$ projects onto the radial direction and $[q]_\times v=q\times v$. The formulas extend by continuity at zero. They follow by differentiating $\cos r\,I+i(\sin r/r)q\cdot\sigma$ and using the Pauli product formula. In particular the matrices act on gradients, so they are the transposes of the coordinate velocities.

For $p_i=\nabla_{q_i} f$, define $F(q)p$ by the following rows, each a three-vector.

| Original link | Row of $F(q)p$ |
|---|---|
| Top $U_i$ | $L_i p_i$ |
| Bottom $D_i$ | $-R_i p_i+\sum_{j>i}(L_j-R_j)p_j$ |
| Rung $W_i$ | $L_{i+1}p_{i+1}-R_i p_i$ |

The endpoint terms with indices $0$ and $N+1$ are zero. For the bottom row the inverse $D_i^{-1}$ acts on the right of loop $i$, while the prefix $B_{j-1}$ conjugates every subsequent loop. The squared gradient of an invariant function is gauge invariant, so evaluating these derivatives at the tree frame gives the exact kinetic form $(x/8)\int |F(q)\nabla f|^2\,d\mu$. In particular the sum over later loops must be kept.

## 2. Local comparison with a flat oscillator

Set $F_0=F(0)$. Then

$$
|F_0p|^2=2\sum_i |p_i|^2+\sum_{i=0}^N |p_{i+1}-p_i|^2,
\qquad
2|p|^2\le |F_0p|^2\le 6|p|^2 .
$$

On $Q\le \rho\le 1/2$, each $L_i,R_i$ differs from the identity by at most $2r_i$ in operator norm, and $\|L_i-R_i\|\le2r_i$. Indeed $0\le\sin r-r\cos r\le r^3/3$ and $\sin r\ge r/2$ there. The errors in the three groups of rows are bounded by $2\rho|p|$, $(2+2\sqrt N)\rho|p|$ and $4\rho|p|$. For the bottom prefixes use $\sum_j r_j|p_j|\le \rho |p|$ on each of at most $N$ rows. Summing the squared bounds gives

$$
\|(F-F_0)p\|\le6\sqrt N\,\rho |p|\le d\,\|F_0p\|,
\qquad d=5\sqrt N\,\rho .
$$

We will use $d<1$. Apart from a constant the Haar density and potential satisfy

$$
1-\rho^2/3\le J(q)=\prod_i(\sin r_i/r_i)^2\le1,
\qquad
(1-\rho^2/12)\frac{Q^2}{x}\le V(q)=\frac{2}{x}\sum_i(1-\cos r_i)\le\frac{Q^2}{x}.
$$

The density estimate follows by multiplying the inequalities $(\sin r_i/r_i)^2\ge1-r_i^2/3$. On all configurations, using the geodesic radii $r_i\in[0,\pi]$, $V\ge4Q^2/(\pi^2 x)$.

Set $z=q/\sqrt x$. The flat oscillator acting on functions of the $3N$ real coordinates $z$ is

$$
K=-\frac18\sum_{i,j} M_{ij}\nabla_{z_i}\cdot\nabla_{z_j}+\sum_i|z_i|^2,
\qquad M_{ij}=4\delta_{ij}-\delta_{i,j+1}-\delta_{i,j-1}.
$$

For a nonzero function $f$ supported on $Q\le\rho$ let $\widehat f(z)=f(\sqrt x z)$ with zero extension, using the exponential chart. The Rayleigh quotients with their respective measures satisfy

$$
c_-\,\mathcal R_K(\widehat f)\le \mathcal R_{H_x}(f)\le c_+\,\mathcal R_K(\widehat f),
\quad
c_-=(1-\rho^2/3)(1-d)^2,\quad
c_+=\frac{(1+d)^2}{1-\rho^2/3}.
$$

Here $1-\rho^2/12\ge (1-d)^2$ since $d\ge \rho$ and $d<1$. The coefficient bounds apply to smooth invariant functions and extend to the localized form domain by density.

## 3. The first physical oscillator excitation

Sine modes on the open chain diagonalize $M$, with eigenvalues $4-2\cos(k\pi/(N+1))$. Each mode is an isotropic three-dimensional oscillator. Its quantum of energy is

$$
\omega_k=\sqrt{2-\cos\frac{k\pi}{N+1}},\qquad k=1,\dots,N .
$$

Under simultaneous conjugation every mode vector rotates by the same $SO(3)$ rotation. The Gaussian vacuum is invariant. A one-quantum state is a vector and contains no singlet, even after taking the direct sum over modes. There is a singlet with two quanta of mode 1, obtained by contracting the two creation operators. The two lowest invariant levels are consequently

$$
\Lambda_0=\frac32\sum_{k=1}^N\omega_k\le\frac{13N}{5},\qquad
\Lambda_1=\Lambda_0+2\omega_1<\frac{61N}{10}.
$$

The oscillator ground state $\Phi_0$, normalized in Lebesgue measure, satisfies $\langle |z|^2\rangle_{\Phi_0}=\Lambda_0/2$ by dilation of the quadratic form.

## 4. Explicit lower estimate at small coupling

Write $\tau=x/\rho^2$. Use the invariant localization functions $\chi=\cos\alpha$, $\psi=\sin\alpha$ with $\alpha$ zero up to $Q=\rho/2$, linear with slope $\pi/\rho$ up to $Q=\rho$, then constant $\pi/2$. Their squared sum is one. They are Lipschitz and constant off the chart near its singularities. Expanding the two kinetic forms cancels the first derivative cross terms and leaves a localization cost bounded per unit norm by

$$
\frac x8\sup|F\nabla\alpha|^2\le \frac{3\pi^2}{4}(1+d)^2\tau .
$$

On the support of $\psi$ the potential is at least $1/(\pi^2\tau)$. Impose the single nonzero linear constraint $\langle\Phi_0,\widehat{\chi f}\rangle_{\rm flat}=0$ on physical states. This uses Lebesgue measure only for the constraint. The min–max principle then gives, for the shifted energies $E_i(x)$,

$$
E_1(x)\ge\min\{c_-\Lambda_1,1/(\pi^2\tau)\}
-\frac{3\pi^2}{4}(1+d)^2\tau .
$$

The trial $\chi(q)\Phi_0(q/\sqrt x)$ has squared flat norm after rescaling at least $1-4\tau\langle|z|^2\rangle_{\Phi_0}\ge 1-5.2N\tau$. By the oscillator ground-state identity its flat Rayleigh quotient exceeds $\Lambda_0$ by the cutoff gradient cost divided by this mass. Whenever the displayed lower mass is positive,

$$
E_0(x)\le c_+\left[\Lambda_0+\frac{3\pi^2\tau}{4(1-5.2N\tau)}\right].
$$

Choose $\rho=1/(100N^{3/2})$ and $0<x\le w_N$. Then $d=1/(20N)$, $\tau\le1/(100N)$ and $1/(\pi^2\tau)>10N>\Lambda_1$. The flat trial mass is at least $0.948$. Using $\pi^2<10$ yields

$$
c_-\ge1-\frac{0.101}{N},\quad c_+\le1+\frac{0.103}{N},\quad
\frac{3\pi^2}{4}(1+d)^2\tau\le\frac{0.083}N,\quad
\frac{3\pi^2 c_+\tau}{4(1-5.2N\tau)}\le\frac{0.088}N .
$$

All decimals on the right are exact rationals. Subtracting the upper vacuum estimate from the lower excitation estimate gives

$$
\delta_N(x)\ge 2(1-0.101)-0.204\cdot2.6-0.083-0.088
=\frac{5483}{5000}.
$$

The dependence of $w_N$ on $N$ enters through the accumulated bottom-rail derivatives, the extensive vacuum energy, and the cost of localization. No claim of optimal scaling is made.

## 5. Exact limit at each fixed length

Now hold $N$ fixed and let $\rho=x^{1/4}$ for sufficiently small $x$. Then $d\to0$, $\tau\to0$, and $c_\pm\to1$. The same lower estimate works for $E_0$ with no constraint and with $\Lambda_0$ in place of $\Lambda_1$. Hence $\liminf E_j\ge\Lambda_j$ for $j=0,1$.

For the upper estimates use the span of the localized and rescaled first $j+1$ invariant oscillator eigenfunctions. After scaling, the inner ball has radius $1/(2\sqrt\tau)\to\infty$, and the cutoff gradient in flat coordinates is at most $\pi\sqrt\tau$. The eigenfunctions are polynomials times Gaussians. Their localized Gram and kinetic-plus-potential matrices converge entry by entry to the original oscillator matrices. The trial dimension is fixed and the limiting Gram matrix is the identity. The largest Rayleigh quotient on each such span is therefore at most $\Lambda_j+o(1)$ after applying $c_+$. Min–max yields $\limsup E_j\le\Lambda_j$ and proves the stated gap limit.

In particular $\inf_{N\ge1}\lim_{x\downarrow0}\delta_N(x)=2$. This order of operations does not give $\liminf_{x\downarrow0}\inf_{N\ge1}\delta_N(x)$.

## 6. All couplings at any fixed length

The fixed-length proof can be completed qualitatively by continuity. On the compact original configuration space each $H_x$ at $x>0$ has a unique invariant ground state as in section 1. Its first two physical energies are continuous by min–max on the common form domain. The free electric gap on the invariant space is $3x/2$. Indeed every nonempty singlet spin network contains a cycle of at least four links, each with Casimir at least $3/4$, and a single fundamental loop attains equality. The shifted potential lies between zero and $4N/x$, so $\delta_N(x)\ge3x/2-4N/x$ at large $x$. Together with section 5 this gives $\inf_{x>0}\delta_N(x)>0$ for each fixed $N$.

A quantitative bound follows by comparing the positive vacuum to the constant state. At time $t=8/x$ the single-link free heat kernel with normalized Haar measure is

$$
k_t(g)=\sum_{n\ge0}(n+1)e^{-n(n+2)}\chi_{n/2}(g).
$$

Since $|\chi_{n/2}|\le n+1$, $n(n+2)\ge3n$ and $(n+1)^2\le4^n$ for $n\ge1$, the absolute deviation from 1 is at most $4/(e^3-4)<1/4$. The last inequality follows from the first nine terms of the exponential series. On the original $3N+1$ links the free kernel is a product. The Feynman–Kac factor for the shifted potential lies between $\exp(-32N/x^2)$ and one. Apply the semigroup to the true positive vacuum $\Phi_x$ and take ratios at two points to obtain

$$
\frac{\sup\Phi_x}{\inf\Phi_x}\le
e^{32N/x^2}(5/3)^{3N+1}.
$$

The physical gap is the best Poincaré constant of the kinetic form in the measure $\Phi_x^2\,d\mu$, restricted to invariant functions, by the ground-state transform. Bound its numerator below by $(\inf\Phi_x)^2$ times the free numerator. Bound its variance above by $(\sup\Phi_x)^2$ times the free variance by minimizing over constants. Thus

$$
\delta_N(x)\ge b_N(x)=\frac{3x}{2}\,e^{-64N/x^2}(3/5)^{6N+2}.
$$

The function $b_N(x)$ increases in $x$. Combining this with section 4 gives $\delta_N(x)\ge b_N(w_N)>0$ for all $x>0$ at each fixed $N$. This bound is extremely small, with a factor $\exp(-64\cdot10^{12}N^9)$. Its loss as $N$ grows says nothing about whether the actual gap closes. None of the estimates assigns a physical spacing, and increasing $N$ keeps the strip just one plaquette across.

## Reproduction

From the study directory, run the following commands.

~~~bash
python chain/weak.py
python -m unittest chain.test_weak -v
~~~

[weak.py](weak.py) checks the explicit rational margins and displays the oscillator and logarithmic estimates. [test_weak.py](test_weak.py) also checks the reduced derivatives by perturbing original links, the local metric bounds and the normal-mode spectrum numerically. The analytic comparisons above are required in addition to these tests.
