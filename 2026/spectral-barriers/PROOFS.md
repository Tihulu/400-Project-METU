# Spectral resolution and state overlap

**Mathematical supplement · Çağıl Benibol · Department of Physics, University of Cologne, Germany**

## Scope of the results

Let $n$ denote the radial matrix dimension. Each row is normalized in the Euclidean norm. Let $T_n$ be the resulting matrix and number the singular values $\sigma_j^\uparrow$ from the smallest. All asymptotic arguments use exact arithmetic. The numerical checks at the end use floating point.

| Setting | Result | Essential hypothesis |
|---|---|---|
| First-kind Chebyshev collocation | $\sigma_j^\uparrow=O(n^{-2})$ | Fixed $j$, polynomial coefficients, nonzero rows and nontrivial leading term |
| Response on one singular plane | $d\ge\pi/(4\arcsin u)$ | $u>0$, unit acceptance at zero and at most one half at $u$ |
| Weighted nodal response | $d=\Omega(n^{5/2})$ | Constant input, fixed nonzero probability contrast and signal normalization $\sqrt n$ |
| Dense nodal implementation | $\Omega(n^{9/2})$ logical CNOTs | Either contrast task above at the indicated small signal, with separately executed, unpruned calls |
| Ultraspherical residual projection | $\sigma_j^\uparrow=O(n^{-2})$ | Fixed $j$ and the endpoint factor in Section 6 |

The weighted result concerns a filter on an entire input state. It removes the need to identify that state with one singular vector. No result here rules out a different encoding, a search using many weak probes, or a quantum advantage on a different problem. The recorded experiments use a fixed resolution of eight in the search loop. Larger sizes are spectral diagnostics.

## 1. Polynomial coefficients and the exterior interval

Use $M=1$, $z=M\omega$, $a=J/M^2$, $q=Q/M\ne0$, $a^2+q^2<1$ and the separated radial expression implemented in **operators.py**. The spin description $s$ takes values $\pm1$ and is $-1$ in the experiments. It differs from the sign labeling the gravity-led and electromagnetic-led branches. Treat $z$ and the separation constant $\lambda$ as fixed complex numbers when forming a trial matrix.

Define

$$
r_\pm=1\pm\sqrt{1-a^2-q^2},\qquad
t=(1+x)/2,\qquad c=r_+(1+i\eta),\qquad
r=r_++c(1-t)/t.
$$

For real tilt $\eta$, the polynomial $Y=t(r-r_-)=c(1-t)+(r_+-r_-)t$ has positive real part throughout $[0,1]$. Write

$$
\begin{aligned}
\Delta&=(r-r_+)(r-r_-),&
\xi&=2zq^2/(1-q^2),\\
D&=-2szq/(1-q^2),&
R&=Dr+R_0,\qquad R_0=-Dq^2+3i/(2q),\\
h&=R+is\lambda,&
K&=2a-(r^2+a^2)z-\xi\Delta,\\
A&=\Delta h,&
B&=[(1-3s)(r-1)+2iK]h-\Delta D,\\
C&=-h(R^2+\lambda^2).&&
\end{aligned}
$$

The prefactor $\exp(kr)(r-r_-)^p$ has logarithmic derivative $g=k+p/(r-r_-)$, where $k=i(2z+\xi)$ and $p=4iz$. Removing it from the radial unknown gives the expression

$$
A y_{rr}+(2Ag+B)y_r+[A(g^2+g')+Bg+C]y.
$$

Here $g'$ is a derivative with respect to $r$. Set $H=th$, $G=kY+pt$, and $(\widehat A,\widehat B,\widehat C)=t^3(A,B,C)$. Then $\widehat A=c(1-t)YH$ and all three hatted quantities have degree at most three in $t$. Using $dx/dr=-2t^2/c$ and $d^2x/dr^2=4t^3/c^2$, multiply the expression by $tY$ to obtain $Ly=a_2y''+a_1y'+a_0y$, now with derivatives in $x$, where

$$
\begin{aligned}
a_2&=4t^2(1-t)Y^2H/c,\\
a_1&=4tY\widehat A/c^2-2(2\widehat A G+\widehat B Y)/c,\\
a_0&=\big[(\widehat A/Y)(G^2-pt^2)+\widehat B G+\widehat C Y\big]/t^2.
\end{aligned}
$$

The numerator of $a_0$ has degree at most four. The $r^3$ coefficient of $A(g^2+g')+Bg+C$ is $D$ times the first expression below. Once that vanishes, its $r^2$ coefficient is $D$ times the second expression. Both identities follow by substitution.

$$
\begin{aligned}
k^2-2i(z+\xi)k-D^2&=0,\\
-2k^2+2izp+(-3s+4i\xi)k-2DR_0&=0.
\end{aligned}
$$

Consequently the numerator is divisible by $t^2$. The polynomial degrees of $(a_2,a_1,a_0)$ are bounded by $(6,5,2)$. In particular $a_2$ contains $(1+x)^2$. The factor $tY$ has no interior zero and changes each normalized collocation row only by a phase. This argument uses interior nodes. One cannot generate an endpoint condition by multiplying a boundary row by zero. The derivation checks the discretization of the supplied equations. It does not derive the physical separation, prove the outgoing regularity prescription or exclude spurious numerical roots.

## 2. A lower bound on each unnormalized nodal row

Let $\theta_i=(i+1/2)\pi/n$ and $x_i=\cos\theta_i$ for $0\le i<n$. The unnormalized matrix $M_n$ applies $L$ to the degree-below-$n$ interpolant and samples the result. For $n\ge4$, set $m=\lfloor(n-1)/2\rfloor$ and define

$$
F_m(u)=\left(\frac{\sin(mu/2)}{m\sin(u/2)}\right)^4,\qquad
y_i(\cos\theta)=m^2(\cos\theta-x_i)^2
[F_m(\theta-\theta_i)+F_m(\theta+\theta_i)].
$$

Use the continuous value one at multiples of $2\pi$. The bracket is an even trigonometric polynomial of degree at most $2m-2$. Therefore $y_i$ is a polynomial in $x$ of degree at most $2m<n$. At $x_i$, its value and first derivative vanish, while $y_i''(x_i)\ge2m^2$.

For either angle in the bracket at $j\ne i$, let $b$ be its distance to $2\pi\mathbb Z$. Then $b\ge\pi|j-i|/n$, $|x_j-x_i|\le b$ and $F_m\le(\pi/(mb))^4$. Since $m\ge n/4$, we obtain $|y_i(x_j)|\le32\pi^2/|j-i|^2$. The sampled vector has Euclidean norm bounded independently of $i,n$. Applying row $i$ to this vector isolates the leading derivative. Cauchy–Schwarz gives a universal constant $c_0>0$ with

$$
\|(M_n)_{i,:}\|_2\ \ge\ c_0 n^2 |a_2(x_i)|.
$$

No cancellation between complex coefficients can invalidate this test.

## 3. Fixed-index upper bounds on singular values

Assume $a_2$ is a nonzero polynomial and every row is nonzero. Consider $y=a_2^2 P$ for polynomials $P$ of degree less than a fixed positive integer $j$. For sufficiently large $n$, interpolation and differentiation of each such $y$ are exact. Since $y'$ contains $a_2$ and $y''$ is multiplied by $a_2$ in $L$, there is a polynomial $R_P$ with $Ly=a_2R_P$. Its supremum norm is uniformly bounded on the unit coefficient sphere for $P$.

Normalize the rows to form $T_n$. Section 2 yields $|(T_n y)_i|\le C_j n^{-2}$ in sampled notation. If $a_2(x_i)=0$, then $(Ly)(x_i)=0$ directly. The normalized Chebyshev measure is $d\mu=dx/(\pi\sqrt{1-x^2})$. The Gram matrix in $L^2(\mu)$ of $\{a_2^2 x^k:0\le k<j\}$ is positive definite, and equal-weight quadrature converges to this matrix. Hence the sampled norm of $y$ is at least $c_j\sqrt n$ on that unit sphere. Taking the maximum residual ratio on this $j$-dimensional space gives

$$
\sigma_j^\uparrow(T_n)
=\min_{\dim V=j}\ \max_{0\ne v\in V}
\frac{\|T_n v\|_2}{\|v\|_2}
\ \le\ C_j' n^{-2}.
$$

This one-sided estimate gives neither a matching rate nor a spectral gap. It does not identify a physical mode.

## 4. Signal angles and the implementation cost

For a matrix with unit rows, $\|T_n\|_2\le\|T_n\|_F=\sqrt n$. The row encoder uses a uniform row register and controlled preparation of conjugated normalized rows in reverse. The extracted block is $T_n/\sqrt n$ up to row phases. A singular value $\sigma$ gives a signal $u=\sigma/\sqrt n$ and angle $\theta=\arcsin u$.

In the canonical singular-plane coordinates, one signal or inverse signal is a rotation through $\theta$ up to fixed basis operations. Its operator derivative has norm one. Consider $d$ such calls interleaved with signal-independent unitaries, a fixed input and a fixed accepting projector. The product rule bounds the output path speed by $d$. For acceptance $p_d(\theta)$ with $p_d(0)=1$, the angle to the acceptance subspace is at most the path length. Thus

$$
1-p_d(\theta)\ \le\ \sin^2\!\big(\min\{d\theta,\pi/2\}\big).
$$

Requiring $p_d(\theta)\le1/2$ gives $d\ge\pi/(4\arcsin u)$ for $u>0$. If $u=0$, the two requirements are incompatible. Section 3 gives $d=\Omega(n^{5/2})$ when resolving a positive fixed-index signal in this way.

For $n=2^b\ge2$ the unpruned Gray-code multiplexors in the row implementation use $n(1+2+\cdots+2^{b-1})=n(n-1)$ CNOTs for each rotation axis. The two axes give $2n(n-1)$ per call. Each of the $d-1$ selected phases costs $n-2$ CNOTs under the implemented decomposition. The model therefore charges

$$
N_{\mathrm{CX}}=2n(n-1)d+(n-2)(d-1).
$$

At $n=8$ this is $118d-6$. The extrapolation assumes separate calls and no gate pruning or fusion. It excludes data preparation outside the encoder, routing, rotation synthesis and fault tolerance. Under these assumptions the encoder cost alone is $\Omega(n^{9/2})$ for the single-plane task.

## 5. A fixed-contrast theorem for the weighted nodal observable

**Theorem.** Consider two fixed trial operators covered by Sections 1–3. Supply the same normalized nodal input $v_n=(1,\ldots,1)^\top/\sqrt n$. Assume a filter whose acceptance is a sum of singular-plane probabilities weighted by squared right-vector overlaps, with unit acceptance at zero and the signal model of Section 4. If the two acceptance probabilities differ by at least a constant $\delta>0$ as $n$ increases, then the larger call count is $\Omega(n^{5/2})$. Separate dense row calls therefore require $\Omega(n^{9/2})$ CNOTs. This result uses the whole input, even when no individual right-vector weight is bounded below.

**Proof.** Write $V$ for the unitary matrix of right singular vectors. For one trial define

$$
\begin{aligned}
P_n(v)&=\sum_i |(V^\dagger v)_i|^2 p_d(\theta_i),
&\theta_i&=\arcsin(\sigma_i/\sqrt n),\\
B_n&=V\,\mathrm{diag}\big(\sqrt{1-p_d(\theta_i)}\big)V^\dagger .
\end{aligned}
$$

For a unit vector $v$, $1-P_n(v)=\|B_n v\|_2^2$. Section 4 and $\arcsin u\le\pi u/2$ imply, for every $w$,

$$
\|B_n\|_2\le1,\qquad
\|B_n w\|_2\le\frac{\pi d}{2\sqrt n}\|T_nw\|_2.
$$

A single fixed-dimensional test space in Section 3 need not contain the constant input. To approximate it, take $A_*>\max_{[-1,1]}|a_2|$ and an integer $L\ge1$. On real $x$ set

$$
q_L(x)=1-\left(1-|a_2(x)|^4/A_*^4\right)^L.
$$

This is a polynomial divisible by $a_2^2$, since $|a_2|^4=a_2^2\overline{a_2}^{\,2}$ on the real interval. It lies between zero and one and converges to one except at the finitely many zeros of $a_2$. By dominated convergence choose **fixed** $L$ with $\|1-q_L\|_{L^2(\mu)}<\varepsilon/2$. For all sufficiently large $n$, equal-weight quadrature then gives $\|v_n-w_n\|_2\le\varepsilon$ for $w_n=(q_L(x_i))_i/\sqrt n$. Section 3 gives $\|T_n w_n\|_2\le C_\varepsilon n^{-2}$. The triangle inequality yields

$$
\sqrt{1-P_n(v_n)}
\ \le\ \varepsilon+\frac{\pi C_\varepsilon}{2}d\,n^{-5/2}.
$$

Use this estimate separately for the two operators, taking the larger of the two constants. If $|P_{n,1}-P_{n,2}|\ge\delta$, at least one loss is at least $\delta$. Set $\varepsilon=\sqrt\delta/2$ before taking $n$ large. Rearrangement gives the claimed call bound. For positive signed contrast $P_\mathrm{ref}-P_\mathrm{off}\ge\delta$, the offset trial alone must have loss at least $\delta$. ∎

The argument extends to coefficient polynomials of bounded degree converging coefficientwise, with a nonzero limiting $a_2$. Choose $A_*$ uniformly and $L$ from the limit. The resulting polynomials converge uniformly for this fixed $L$ and the residual quotient remains uniformly bounded. The proof gives no useful universal prefactor. In particular it cannot be used with $\delta$ tending to zero without controlling $C_\varepsilon$. It makes no claim about the scaled or modal coefficient input $e_0$. An orthogonal change with the input transformed accordingly preserves the observable.

## 6. Coordinate changes and a separate modal estimate

An invertible right transformation $R_n$ followed by invertible row scaling $D_n$ preserves singularity of the finite matrix, since $D_nT_nR_n$ is singular exactly when $T_n$ is singular. The normalized discrete cosine transform preserves singular values as well. Dividing the degree-$k$ Chebyshev column by $\max(1,k)^2$ is invertible. The twice-integrated basis also has full rank because it retains $1,x$ and differentiating the other columns twice gives successive independent Chebyshev polynomials. These last two changes are nonunitary. Their normalized singular spectra and the overlap with a chosen coordinate vector can change substantially.

The modal calculation changes the test space. It keeps $n$ Chebyshev trial coefficients and projects the residual onto the first $n$ Gegenbauer coefficients of order two. In the notation of **modal/modal.py**, with $X$ representing multiplication by $x$, $D_j$ differentiation into the corresponding order, and $S_j$ order raising, the matrix before row normalization is the finite section of

$$
a_2(X)D_2+a_1(X)S_1D_1+a_0(X)S_1S_0.
$$

The derivative terms obey $T_k'=kC_{k-1}^{(1)}$ and $T_k''=2kC_{k-2}^{(2)}$ for Chebyshev polynomials $T_k$ of sufficient degree. Multiplication by $X$ shifts by one place in either direction. The three derivative and conversion stencils have column-minus-row offsets $\{2\}$, $\{1,3\}$ and $\{0,2,4\}$, respectively. Section 1 therefore gives at most four lower and eight upper diagonals. The implementation pads before taking the finite section. A fixed-precision band solve costs $O(n)$ arithmetic operations at fixed bandwidth. The number of root iterations and angular solves is additional.

**Modal bound.** For any fixed $j$, choose $j$ nonzero smooth functions $f$ with disjoint compact supports in $(0,1)$ and form vectors $v_k=(-1)^kf(k/n)$. Their norms are of order $\sqrt n$. The active rows and all fixed stencil shifts stay away from both truncation boundaries as $n$ grows.

- On these rows $D_2v$ is an alternating smooth envelope of size $O(n)$. Removing the alternating sign, $I+X$ acts on an envelope at $s=k/n$ by

$$
f(s)-\frac{k}{2(k+1)}f(s-1/n)-\frac{k+4}{2(k+3)}f(s+1/n).
$$

The two coefficients are $1/2+O(n^{-1})$. As smooth functions of $s$ on the active interval, their deviations and any fixed number of derivatives are $O(n^{-1})$. The mean-value estimate thus gains a factor $1/n$ in each fixed smooth norm, allowing one extra input derivative. The two factors of $I+X$ in $a_2(X)$ yield $a_2(X)D_2v=O(n^{-1})$ pointwise.

- On the same band $(S_1D_1v)_k=v_{k+1}-v_{k+3}=O(n^{-1})$ and $(S_1S_0v)_k=(v_k-v_{k+2})/[2(k+1)]-(v_{k+2}-v_{k+4})/[2(k+3)]=O(n^{-2})$. Fixed polynomial multiplication preserves these bounds.
- Before normalization each active row has norm at least $c n$. In fact, dividing row $k$ by $2k$ gives the shifted stencil of the nonzero Laurent polynomial $a_2((w+w^{-1})/2)$ up to $O(n^{-1})$. This follows from replacing each of the finitely many $X$ weights by $1/2$ and each shifted derivative multiplier $2(k+h)$ by $2k$. Contributions of the other terms are $O(1)$ before division. The limiting stencil has strictly positive Euclidean norm.
- After normalization each residual component is $O(n^{-2})$. The inputs are orthogonal with norms comparable to $\sqrt n$. Applying the min–max formula on their span gives $\sigma_j^\uparrow=O(n^{-2})$ for each fixed $j$.

The two-vector witness in **modal/witness.py** computes a restricted norm up to $n=8192$. It bounds the second-smallest value from above. It does not compute a full singular spectrum at that size. The modal estimate applies to one-plane resolution and makes no assumption that $e_0$ overlaps these high modes.

For a hypothetical decomposition into weighted shifts, let $\alpha_{\rm diag}$ be the sum of the maximum entry magnitudes on the occupied diagonals. The unit row norms and the triangle inequality give $1\le\|T_n\|_2\le\alpha_{\rm diag}\le13$. With normalization $\alpha_{\rm diag}$, resolving a positive fixed-index modal signal with the half-probability criterion still needs $\Omega(n^2)$ calls. This statement does not price coefficient generation or an actual sparse encoder.

## 7. A finite-size bound using both weighted spectra

For a common scalar response at reference and offset, let $\mu_0,\mu_1$ be the two discrete probability distributions of signal angles weighted by squared right-vector overlaps. The spectra and overlaps may differ. Let $\pi_{ij}$ be any coupling of these distributions, with angles $\theta_{0i},\theta_{1j}$. Each marginal is normalized to one. The signed difference is exactly

$$
P_0-P_1=\sum_{ij}\pi_{ij}\big[p_d(\theta_{0i})-p_d(\theta_{1j})\big].
$$

For two angles, the spherical distance between the corresponding outputs is at most $d|\theta_{0i}-\theta_{1j}|$. The angle to the acceptance subspace, $\beta=\arccos\sqrt{p}$, is a distance function and is therefore 1-Lipschitz. Since $|\cos^2\beta_0-\cos^2\beta_1|\le|\sin(\beta_0-\beta_1)|$, the probability difference is bounded by the sine of the angular distance capped at $\pi/2$. Independently the signed difference is at most $1-p_d(\theta_{1j})$. Combining this with Section 4 gives

$$
P_0-P_1\le U(d)=\sum_{ij}\pi_{ij}\min\left\{
\sin^2\!\big(\min\{d\theta_{1j},\pi/2\}\big),
\sin\!\big(\min\{d|\theta_{0i}-\theta_{1j}|,\pi/2\}\big)
\right\}.
$$

The code pairs equal quantiles of the sorted weighted spectra. This coupling is convenient and requires no optimality claim. The upper envelope $U(d)$ is nondecreasing. Its first integer crossing of $\delta$ is a necessary call count for achieving signed contrast at least $\delta$. The filter need not attain this bound. The implemented QSP filter uses odd degrees, while the necessary count allows any integer.

For the archived scan, $p_d(\theta)=[T_d(\cos\theta\,\cosh(2.5/d))/\cosh(2.5)]^2$, with $T_d$ the Chebyshev polynomial of the first kind. It satisfies $p_d(0)=1$. Both trials use the same filter. For each of six original spins and two branches we used the stored reference $z$ and the displaced value $1.01z$, recomputing $\lambda$ at each trial with 13 angular nodes per component. This diagnostic presupposes two trial points. It does not locate a root.

**Results at $n=256$ and $\delta=0.10$.** The first two numeric columns are medians over all 12 configurations. The last column is conditional on a crossing in the tested set $d=2^k-1$, $2\le k\le25$. A median can lie between two integers, even between two tested degrees.

| Representation | Necessary calls | Encoder CNOT floor | Cases crossing | First scanned crossing |
|---|---:|---:|---:|---:|
| Nodal | 1,702,168.5 | $2.22235\times10^{11}$ | 12/12 | 4,194,303 |
| Degree-scaled | 51 | 6,658,560 | 12/12 | 575 |
| Twice-integrated | 34 | 4,439,040 | 6/12 | 127 |
| Modal | 3,512.5 | 458,592,000 | 12/12 | 49,151 |

These are floating-point evaluations of a necessary condition, without interval certification. Encoder counts omit the interleaved phases. The six failures in the integrated scan illustrate why a low floor alone cannot predict performance. The nodal one-plane half-probability floor at the offset is a separate calculation with a median of $5.8893\times10^{11}$ encoder CNOTs. Historical tables using $1-1/\sqrt2$ in place of $\pi/4$ give a weaker one-plane floor. They should be recomputed with the same numerator before comparing encodings.

### Reproduction

Run **weighted_bound.py** with the path to the extracted experiment folder containing **operators.py** and **data/**. The companion **weighted_bound.csv** contains the per-case calls, encoder costs, upper envelope on either side of the integer crossing, scan crossing and minimum numerical slack. A blank scan crossing means the target was missed at all tested degrees. By default the script reads the adjacent **crosscheck/** folder and writes **weighted_bound_recomputed.csv**, preserving the supplied table.

```sh
python weighted_bound.py crosscheck --out recomputed.csv
```

The calculation checks each normalized matrix and its two smallest singular values against the archived diagnostics. It evaluates the cap against all 6,912 recorded contrasts for 288 spectrum pairs at $n=8,16,32,64,128,256$. All passed. These checks use the same physical equations as the experiment. No physical hardware or detector data enter them.

### Method references

- [S. Olver and A. Townsend, A Fast and Well-Conditioned Spectral Method](https://doi.org/10.1137/120865458) for the ultraspherical formulation.
- [T. J. Yoder, G. H. Low and I. L. Chuang, Fixed-Point Quantum Search with an Optimal Number of Queries](https://doi.org/10.1103/PhysRevLett.113.210501) for the fixed-point response.
- [A. Gilyén, Y. Su, G. H. Low and N. Wiebe, Quantum Singular Value Transformation and Beyond](https://doi.org/10.1145/3313276.3316366) for the singular-vector framework.

The asymptotic statements above follow from the supplied assumptions and derivations. They are subject to independent review.
