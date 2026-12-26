# A uniform bound for one isolated SU(2) square

For one open plaquette with Gauss's law at all four corners, the following analytic and finite rational calculation gives

$$
\boxed{\delta(x)=a\Delta(x)\ge 2\quad\text{for every }x=g_0^2>0.}
$$

This is a computer-assisted derivation for review. It includes the full tower of representations. The geometry has one independent holonomy. Coupled plaquettes share links and do not inherit this bound. A square that shrinks with the spacing does not represent an infinite physical volume.

## Reproduce the certificates

From this directory, Python 3.10 or newer suffices. There are no third-party dependencies.

~~~sh
python certificate.py
python cover.py
python -m unittest -v
~~~

The first script gives tight bounds at eight points in **certificate.csv**. The second proves coverage of the middle range via **cover.csv**. The five tests independently check polynomial identities, a soluble reference, the two tables, interval coverage and the weak-coupling variational integrals. All comparisons use integers or exact rational numbers. Decimal lower endpoints are rounded down and upper endpoints up. A failed positivity test gives no conclusion.

| Bare parameter x | Lower bound | Upper bound |
|---:|---:|---:|
| 0.125 | 2.748428443564 | 2.748428443565 |
| 0.25 | 2.664191622147 | 2.664191622148 |
| 0.5 | 2.478738912151 | 2.478738912152 |
| 1 | 2.196486192621 | 2.196486192622 |

## 1. Exact reduction

Gauge fixing a spanning tree leaves the conjugacy class of a single holonomy. Write its fundamental trace as $2y=2\cos\theta$. The characters $U_n(y)=\sin((n+1)\theta)/\sin\theta$ are the orthonormal basis with weight $\rho=(2/\pi)\sqrt{1-y^2}$ on $[-1,1]$. Each of the four links has spin $n/2$, so the sum of Casimirs is $n(n+2)$. With one unoriented square and magnetic term $-\operatorname{Tr}U_p/x$,

$$
 h=-k[A\partial_y^2-3y\partial_y]-2y/x,\qquad k=x/2,\quad A=1-y^2.
$$

This follows by acting on each character. Equivalently multiplication by $\sin\theta$ maps the radial problem, up to a constant normalization, to the Dirichlet problem on $(0,\pi)$. The characters become the sine basis. After a constant shift the operator is

$$
 H=h+x/2+2/x=-\frac{x}{2}\partial_\theta^2+
                 \frac{2}{x}(1-\cos\theta).
$$

Both descriptions have the same gaps.

## 2. The reference vacuum and its residual

Write the true positive vacuum as $e^{v+w}$, with $v=\log\phi$ for a strictly positive polynomial $\phi$. To control the effect of $w$, put $R=h\phi/\phi$ and $K=h-R$. Multiplication by $\phi$ gives the ground-state transform

$$
 Gf=\phi^{-1}K(\phi f)=-k[A f''+(2Av'-3y)f'] .
$$

It is nonnegative in weight $\mu=\rho\phi^2$ with quadratic form $k\int A\mu |f'|^2$. Constants span its kernel. Thus $\phi$ is the exact vacuum of $K$. By min–max each eigenvalue shifts by between $\min R$ and $\max R$ on adding $R$ back. In particular the gap shifts by at most $\operatorname{osc}R=\max R-\min R$. The same argument bounds the true vacuum energy between the two extrema of $R$.

For the reference gap differentiate $G$ to define $(Gf)'=B f'$. This gives

$$
 Bz=-k[A z''+(2Av'-5y)z'+(2Av''-4yv'-3)z].
$$

It is symmetric in weight $\nu=A\mu$ with derivative part $-k\nu^{-1}(A\nu z')'$. For any smooth strictly positive $z$ on the closed interval,

$$
 \min Bz/z\ \le\ \operatorname{gap}(K)\ \le\ \max Bz/z .
$$

For the lower bound take $g=f'$ for an excited eigenfunction of $G$. Then $Bg=\lambda g$, $g\ne0$, and integration by parts gives

$$
 \int\nu\,g[Bg-(Bz/z)g]= k\int A\nu z^2 |(g/z)'|^2\ge0
$$

for real eigenfunctions. The quotient eigenfunctions are smooth at both endpoints. For example the Dirichlet equation for $K$ has even analytic coefficients on reflection at each endpoint, so its solutions extend oddly, and division by $\sin\theta$ gives an analytic function of $\cos\theta$ there. All surface terms vanish. For the upper bound take a primitive $F'=z$. The spectral theorem gives

$$
 \operatorname{gap}(K)\le
 \frac{\|GF\|_\mu^2}{\langle F,GF\rangle_\mu}
 =\frac{\int\nu z Bz}{\int\nu z^2}\le \max Bz/z.
$$

The middle equality uses the quadratic form of $G$.

## 3. A pointwise rational certificate

Take a second polynomial $\psi$ and set $W(f,g)=f'g-fg'$, $W=W(\psi,\phi)$ and $z=(\psi/\phi)'=W/\phi^2$. Direct differentiation of $G(\psi/\phi)$ yields

$$
 \frac{Bz}{z}=
 \frac{\phi W(h\psi,\phi)-\psi W(h\phi,\phi)-(h\phi)W}{\phi W}.
$$

For each quotient $R$ and $Bz/z$, represent its numerator and denominator in the same Bernstein degree $d$ in $t=(1+y)/2$. If all denominator coefficients $b_i$ are positive, the quotient lies between the smallest and largest coefficient ratios $a_i/b_i$, by nonnegativity of the Bernstein basis and partition of unity. The two tests prove both $\phi>0$ and $\phi W>0$, hence $z>0$. For monomials the conversion is

$$
 t^j=\sum_{i=j}^d \frac{\binom{i}{j}}{\binom{d}{j}}\,
        \binom{d}{i}t^i(1-t)^{d-i}.
$$

For $x=p/q$, the code uses $2pq\,h$ and multiplies the Bernstein coefficients by $d!$ to make them integers. It divides out the energy factor before returning the exact enclosure. The input polynomials come from approximate eigenvectors of a finite tridiagonal character matrix, obtained by bisection and a recurrence. Their origin plays no role in verification. The function **verify** works directly on the continuous interval and includes all terms generated by applying $h$, even above the trial degree.

## 4. Continuous coverage from 1/8 upwards

For $x\ge5/2$ choose $\phi=1$ and $z=1$. This gives $\delta(x)\ge3x/2-4/x\ge43/20$.

For $1/8\le x\le5/2$ use $s=1/x$ and divide $h$ by $x$. Its potential is $-2s^2 y$. At an anchor $b$ the rescaled gap is $b\delta(1/b)$, and moving to $s$ changes this gap by at most $4|s^2-b^2|$ by min–max. On a cell $[l,r]$ with midpoint $b$ and certified anchor lower bound $L$, the following holds whenever its numerator is positive,

$$
 \delta(1/s)\ge \frac{b L-4(r^2-b^2)}{r}.
$$

The script checks the 112 abutting rational cells covering $[2/5,8]$. The smallest downward-rounded cell bound is 2.070074305934. This argument controls every real value in the covered intervals.

## 5. The remaining range, 0 < x ≤ 1/8

For the shifted Dirichlet operator $H$, set $\alpha(\theta)=\min(\pi/2,\max(0,2\theta-\pi/2))$. Decompose $f$ as the two localized functions $f_N=f\cos\alpha$, $f_F=f\sin\alpha$. Their squared norms add to the original squared norm. Expanding the two derivative energies gives

$$
 \langle f,Hf\rangle
 =\sum_{i=N,F}\langle f_i,Hf_i\rangle
   -\frac{x}{2}\int|\alpha'|^2 |f|^2,
$$

in quadratic form notation. The last cost is at most $2x\|f\|^2$.

On $0\le\theta\le\pi/2$, concavity of sine on $[0,\pi/4]$ gives $2(1-\cos\theta)\ge8\theta^2/\pi^2$. Extend $f_N$ by zero to the positive half-line. In $t=\theta/\sqrt x$, the comparison oscillator is $-\partial_t^2/2+8t^2/\pi^2$ with a Dirichlet boundary at zero. Its first two energies are $6/\pi$ and $14/\pi$ from the odd oscillator levels. Require $f_N$ to be orthogonal to its ground state, a single nonzero linear constraint on $f$. On $\theta\ge\pi/4$ the potential alone is at least $8(2-\sqrt2)>14/\pi$. Thus the codimension-one min–max bound gives $E_1(H)\ge14/\pi-2x\ge14/\pi-1/4$.

For $E_0(H)$ take $t(1-t^2/8)_+^4$. Its support ends at $\theta=\sqrt{8x}\le1$, within the interval. Since $2(1-\cos\theta)/x\le t^2$, integration of the polynomial gives an upper bound of $57/56$ for the kinetic contribution and $8/7$ for the potential, totaling $121/56$. Consequently

$$
 \delta(x)\ge 14/\pi-1/4-121/56 > 2 .
$$

The last two sections exhaust all positive couplings in this one-square geometry. Extending the vacuum split to larger boxes requires independent estimates on the new reference spectrum and on the extensive residual.
