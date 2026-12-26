# A two-step strong-coupling estimate

This supplement to **SU2-Gap-Note** extends the proposed bound to

$$
x\ge\frac{23}{4}\sqrt{\eta}\quad\Longrightarrow\quad
a\Delta_\Lambda\ge\frac{13x}{18}.
$$

Take a finite open rectangular box of the three-dimensional cubic lattice containing a square. Orient links from even to odd vertices and impose the singlet constraint at every vertex, including the boundary. Use the full link Hilbert space with normalized Haar measure. The Hamiltonian is $aH=xD/2-(\eta/x)\sum_p\chi_p$, with $x=g_0^2>0$, $\eta>0$, one term per square and $\chi_p$ the unnormalized fundamental trace. The estimate is uniform in the box size. It leaves the continuum trajectory $x(a)\to0$ open.

## 1. Two auxiliary norms

Use the Fourier blocks and trace norms $b_{\mathbf j}$ of pp. 2–3 of the note. Set $c_s=s(s+1)$, $E_{\mathbf j}=\sum_\ell c_{j_\ell}$, $\theta_s=8c_s/(2s+1)$. For a fixed link $m$, define

$$
(M_m,N_m,R_m)(f)=\sum_{\mathbf j:j_m>0}
(E_{\mathbf j},\theta_{j_m}, E_{\mathbf j}-c_{j_m})\,b_{\mathbf j}(f).
$$

Take each maximum over $m$ **separately** to obtain $M,N,R$. The estimates below never subtract independently maximized quantities.

For any occupied link $uv$ of spin $s$, the other edges at each end carry total spin at least $s$ by the singlet condition. For each neighbor of $u$ except $v$, sum the spins on its remaining edges. This sum is at least the spin on its edge to $u$. These further edges are distinct and avoid both endpoint stars by simplicity and bipartiteness. Thus three disjoint sets each have total spin at least $s$. As $c_j\ge 3j/2$,

$$
E_{\mathbf j}\ge c_s+\tfrac92s,\qquad
\frac{\theta_s}{E_{\mathbf j}}\le
\frac{8(s+1)}{(2s+1)(s+11/2)}.
$$

The right side decreases from 1 at $s=1/2$ to $32/39$ at $s=1$. For $s=1/2$, a block other than a single fundamental square has $E_{\mathbf j}\ge15/4$. Indeed, a four-edge support with no degree-one vertex is a square and all four spins must agree. Hence $N,R\le M$, and every output other than a fundamental square has $\theta_{j_m}/E_{\mathbf j}\le32/39$ at any occupied anchor.

## 2. Discount for the output norm

Let $P$ remove the Haar mean, $\Gamma$ denote the gradient dot product and $F=D^{-1}P\Gamma$. At a shared gradient link with input spins $r,s>0$, the Clebsch–Gordan compression in the note bounds each output spin $t$ by the product of input trace norms times $p_t|z_t|$, where

$$
p_t=\frac{2t+1}{(2r+1)(2s+1)},\qquad z_t=\frac{c_t-c_r-c_s}{2}.
$$

Write $Z=\sum_t p_t|z_t|$ and $U=c_r\theta_s/6$. For $r=1/2$, $Z=c_s/(2s+1)=U$. For $r\ge1$, the second moment gives $Z\le\sqrt{c_rc_s/3}\le U$, since $c_r\ge2$ and $\theta_s^2\ge12c_s$ for $s\ge1/2$.

A fundamental square output requires $t=0$ or $1/2$ at this gradient link, even when it differs from the anchor. These channels together cost at most $U/2$. For $r=1/2$ they occur only for $s=1/2$ or $1$, and direct substitution gives $U/2$ in each case. For $r\ge1$ at most one is allowed by parity, its $p_t\le1/3$, and Cauchy–Schwarz gives $\sqrt{p_t c_rc_s/3}\le U/2$.

Thus the cost weighted by the output ratio $\theta_{j_m}/E_{\mathbf j}$ is bounded by
$(32/39)U+(1-32/39)U/2=\beta U$, with $\beta=71/78$. This is the factor used for the $N$ component below. The output energy in $M$ cancels $D^{-1}$. Define $\|w\|_*=\max(M(w),N(w)/\beta)$, equivalent to $M$ on invariant mean-zero functions. Summing at a fixed output anchor $m$ gives

$$
6\|F(f,g)\|_*\le M(f)N(g)+R(g)N(f),\qquad
6\|\Gamma(f,g)\|_{\mathcal A}\le\|Df\|_{\mathcal A}N(g).
$$

In the first inequality charge all pairs with $m$ in the support of $f$ first. At each shared link the sum of the second input's $\theta_s b_{\mathbf k}$ is bounded by $N(g)$. In the remaining pairs $m$ belongs only to $g$. After reversing the inputs, the sum of available Casimirs in its block excludes $c_{k_m}$, giving $R(g)$. The second inequality needs only the first summation without an anchor. Both inequalities assume gauge-invariant inputs.

## 3. Second correction

Set $t_0=2\eta/(3x^2)$, $u_0=t_0\sum_p\chi_p$, $y=F(u_0,u_0)$, $v=u_0+y$. Use $A=48t_0$ and $B=504t_0^2=7A^2/32$. We have $M(u_0),N(u_0)\le A$ and $R(u_0)\le3A/4$. Split the ordered pairs on p. 4 of the note into output channels. In a distinct pair the common link $e$ carries spin zero or one, each costing at most $4^2(3/16)=3$ before counting pairs. If $e=m$ only spin one contributes. For equal squares the projected term is the negative spin-one character, of cost 9.

| Pair and channel | $M_m$ cost divided by $t_0^2$ | Output $E$ | $j_m$ | $N_m/M_m$ weight | $R_m/M_m$ weight |
|---|---:|---:|---:|---:|---:|
| Equal | $4\cdot9$ | 8 | 1 | $2/3$ | $3/4$ |
| Distinct, $e=m$ | $12\cdot3$ | $13/2$ | 1 | $32/39$ | $9/13$ |
| Distinct, $e\ne m$, spin 0 at $e$ | $72\cdot3$ | $9/2$ | $1/2$ | $2/3$ | $5/6$ |
| Distinct, $e\ne m$, spin 1 at $e$ | $72\cdot3$ | $13/2$ | $1/2$ | $6/13$ | $23/26$ |

Summing the three columns of costs independently gives
$M(y)\le B$, $N(y)\le kB$, $R(y)\le hB$, with $k=23/39$ and $h=47/56$.

## 4. Fixed point and gap

The real mean-zero logarithm $u=v+w$ must obey

$$
w=2F(u_0,y)+F(y,y)+2F(w,v)+F(w,w).
$$

On $\|w\|_*\le r$ we have $M(w),R(w)\le r$ and $N(w)\le\beta r$. Applying the ordered estimate above as written gives a radius bound $q(r)$ and a Lipschitz bound $q'(r)$, where

$$
C=\frac{(k+h)AB}{3}+\frac{(1+h)kB^2}{6},\qquad
L=\frac{A+kB+\beta(3A/4+hB)}{3},\qquad
q(r)=C+Lr+\frac{\beta r^2}{3}.
$$

At $x/\sqrt\eta=23/4$ take $r=1/2$. Exact rational arithmetic yields $A=512/529$, $B=57344/279841$ and

$$
r-q(r)=\frac{14058505147}{3186916618392},\qquad
1-q'(r)=\frac{4010371}{65482794},\qquad
\frac{3-A-kB-\beta r}{2}-\frac{13}{18}
=\frac{66709}{11388312}.
$$

All margins stay positive as $x/\sqrt\eta$ increases. The contraction constructs $u$ with $N(u)\le A+kB+\beta r$. By the positive ground-state transform on p. 5 of the note, a physical excited eigenfunction divided by $e^u$ satisfies $(D-\lambda)f=2\Gamma(f,u)$, with $\lambda$ in $2aH/x$ units. For $\lambda<3$, projection off the Haar mean bounds $(1-\lambda/3)\|Df\|_{\mathcal A}$ by $N(u)\|Df\|_{\mathcal A}/3$. Thus $\lambda\ge3-N(u)$, also true for $\lambda\ge3$. This proves the stated bound without a representation cutoff.

The smaller fixed radius
$r_*=2C/(1-L+\sqrt{(1-L)^2-4\beta C/3})$
is below $1/2$ and also gives a contraction. The CSV evaluates $x(3-A-kB-\beta r_*)/2$ in floating point. Blank values indicate that this criterion is inconclusive. The exact endpoint argument above is independent of rounding.

Run **python refined.py** to regenerate the table. Run **python -m unittest discover -s tests -p test_refined.py** to verify the rational endpoint, sampled spin channels and the numerical formula.
