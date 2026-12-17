# Audit of the radial filter bound

**Finding.** The conditional exponent in `FILTERS.md` holds for its stated dense row circuit and a fixed spectral contrast. The proof below uses a different test for the row norms and a sharper bound on the number of signal rotations. Neither argument establishes a lower bound for all frequency searches.

## 1. Clearing coefficients at the two ends

Use the conventions of `operators.py` with mass one, nonzero subextremal charge, fixed complex frequency $z$ and separation constant $\lambda $, and spin description $s=\pm 1$. Let $t=(1+x)/2$, $c=r_+(1+i\eta )$, $r=r_++c(1-t)/t$, and $Y=t(r-r_-)$. For real tilt and a subextremal horizon, $Y$ has positive real part throughout $[0,1]$. Thus $tY$ is nonzero at every interior node.

Set $H=t h$, $k=i(2z+\xi )$, $p=4iz$, $G=kY+pt$, and $(\widehat{A},\widehat{B},\widehat{C})=t^3(A,B,C)$ for the original radial coefficients. All three hatted quantities are polynomials of degree at most three, and $\widehat{A}=c(1-t)YH$. Multiplying the transformed differential expression by $tY$ gives coefficients of $y_{xx},y_x,y$ equal to

$$
a_2=4t^2(1-t)Y^2H/c,\qquad
a_1=4tY\widehat{A}/c^2-2(2\widehat{A} G+\widehat{B} Y)/c,
$$

$$
a_0=\frac{(\widehat{A}/Y)(G^2-pt^2)+\widehat{B} G+\widehat{C} Y}{t^2}.
$$

The numerator in $a_0$ has degree at most four and its two lowest coefficients vanish. To check this, write $R_1=dr+r_0$, $d=-2szQ/(1-Q^2)$, $r_0=-dQ^2+3i/(2Q)$, $\xi =2zQ^2/(1-Q^2)$. In the unscaled zeroth-order coefficient the $r^3$ and $r^2$ terms cancel because

$$
k^2-2i(z+\xi )k-d^2=0,\qquad
-2k^2+2izp+(-3s+4i\xi )k-2dr_0=0.
$$

Consequently the degrees are bounded by $(6,5,2)$. Multiplication by $tY$ changes unit-normalized interior rows only by phases. At infinity ($t=0$) derive an endpoint equation from the polynomial limit if needed. Direct multiplication by zero at a boundary row is invalid. The spectral argument assumes no zero row and $a_2$ not identically zero. It concerns a fixed trial operator in exact arithmetic.

## 2. A row bound independent of neighbor formulas

At $x_j=\cos \theta _j$ with $\theta _j=(j+1/2)\pi /n$, let $M$ collocate $a_2 y''+a_1 y'+a_0 y$ by differentiating the degree-below-$n$ interpolant. Fix node $i$, take $m=\lfloor(n-1)/2\rfloor$, and define

$$
G_m(u)=\left(\frac{\sin(mu/2)}{m\sin(u/2)}\right)^4,\qquad
y_i(\cos \theta )=m^2(\cos \theta -x_i)^2\big[G_m(\theta -\theta _i)+G_m(\theta +\theta _i)\big].
$$

Use the continuous value one at zero. The bracket is an even trigonometric polynomial of degree at most $2m-2$, so $y_i$ is a polynomial of degree at most $2m<n$. At node $i$ its value and first derivative vanish, and $y_i''(x_i)\ge 2m^2$.

For either angle in the bracket let $d$ denote its distance to $2\pi \mathbb Z$. At node $j\ne i$, $d\ge \pi |j-i|/n$, $|x_j-x_i|\le d$, and $G_m\le (\pi /(md))^4$. Thus $|y_i(x_j)|\le 32\pi ^2/|j-i|^2$ for $n\ge 4$. Its sampled Euclidean norm is uniformly bounded. Applying the row to this vector gives

$$
\|M_{i,:}\|_2\ge c_0 n^2 |a_2(x_i)|
$$

for a constant independent of $i,n$. Complex lower-order coefficients cannot cancel this test.

## 3. Small singular values

For any fixed positive integer $j$, take all $y=a_2^2 P$ with $\deg P<j$. These polynomials and their first two derivatives are evaluated exactly for sufficiently large $n$. The differential expression is divisible by $a_2$, including at its zeros. For a unit coefficient vector of $P$ the quotient is uniformly bounded. After row normalization each residual component is $O(n^{-2})$. Meanwhile the sampled norm of $y$ is at least $c_j\sqrt n$ by positive definiteness of the limiting Chebyshev Gram matrix on this fixed space. The minimax principle gives $\sigma _j^{\uparrow }=O(n^{-2})$ for each **fixed** index counted from the smallest. This is an upper bound on values, with no assertion of a matching lower bound or an isolated physical mode.

## 4. Sharpening the fixed-contrast requirement

Write $u=\sigma /\sqrt n$ and $\theta =\arcsin u$ for the dense row encoder. In one singular plane each occurrence of the signal or its inverse is, up to fixed basis operations, a rotation with operator derivative of norm one. A fixed sequence of $d$ such calls interleaved with signal-independent phases has state derivative of norm at most $d$ by the product rule. The output at $\theta =0$ lies entirely in the acceptance subspace. If the probability at $\theta $ is at most $1/2$, the two outputs have overlap at most $1/\sqrt{2}$. The path length on the real unit sphere of complex vectors is then at least $\pi /4$. Hence

$$
d\ge \frac{\pi }{4\arcsin u}.
$$

This also follows by bounding the change of the acceptance angle. It assumes the same input, signal-plane coordinates, phases and projector for both arguments. At $u=0$ the two contrast conditions are incompatible. For the unpruned, separately executed power-of-two row encoder, each call uses $2n(n-1)$ CNOTs. This gives $\Omega (n^{9/2})$ logical CNOTs **per fixed-contrast filter**. Using the archived 12 positive offset values at $n=256$ yields a median floor of $5.8893\times 10^{11}$ CNOTs, versus the previous valid but weaker $2.1963\times 10^{11}$. These are analytical estimates from the old spectrum.

## 5. Scope and counterexample to a broader interpretation

The $n^{9/2}$ gate bound requires the above normalized nodal discretization, the stated dense implementation and a fixed drop in response. A search may exploit weaker contrast, several frequencies or other information. The observed coarse-grid root tolerance does not imply this contrast. Comparing that circuit bound with a cubic classical factorization cannot establish a full-solver runtime ratio.

As a simple counterexample to universality, the Dirichlet operator $-y''$ on $[0,\pi ]$ is diagonal in the sine basis with entries $k^2$. Normalizing those rows yields the identity and no $O(n^{-2})$ second-smallest singular value. This does not resolve a Kerr–Newman problem. It shows why the nodal result cannot transfer automatically to other representations.
