# A lower bound for two SU(2) plaquettes sharing a link

**Scope.** Exactly two squares, seven links, six vertices, no external charges or boundary identifications. All vertices satisfy Gauss's law. Each square contributes one unnormalized fundamental trace. Write $x=g_0^2$ and take $\eta=1$ in the [note](../SU2-Gap-Note.pdf), pp. 11–14. Our research draft gives

$$
\boxed{a\Delta_2(x)\ge 27/16 \quad (x>0).}
$$

The proof uses all link spins. The elementary part gives $9/7$ on its own. Exact comparisons improve that result to $27/16$. Neither conclusion is uniform in the number of plaquettes. The separate [84 projected spectra](SPECTRUM.md) diagnose the effect of a link cutoff.

## Replay the calculation

From the project root, both verification programs run with Python 3.10 or newer and only the standard library.

~~~bash
python two_loop/certify_pair.py
python two_loop/recheck.py
~~~

The [primary verifier](certify_pair.py) checks the rational constants in the analytic estimates, the [470 rows](intervals.csv), eigenvalue counts, infinite tails and coverage. The [second verifier](recheck.py) uses reverse rational elimination with a different formula for the hopping coefficient. It reads the table without importing the first verifier. Neither program needs the spectral scans. To generate the table afresh, run **python two_loop/certify_pair.py --build**. This replaces the table.

## 1. What the common link changes

Orient the shared edge $U$ and both three-edge paths $P_1,P_2$ from the same vertex to the other. Each loop is $g_i=P_iU^{-1}$. Internal gauge transformations eliminate the four degree-two vertices, and a transformation at one endpoint can fix $U$. This leaves simultaneous conjugation of $g_1,g_2$ with product Haar measure. In particular, their relative axis angle can carry energy.

Put $C_i=-\Delta_{S^3,i}/4$ on the unit three-sphere. The three edges of each outer path each contribute $C_i$. Left multiplication of $U$ induces simultaneous right translations, so the electric form is

$$
D=3(C_1+C_2)+(\mathbf R_1+\mathbf R_2)^2,\qquad \mathbf R_i^2=C_i.
$$

Write $y_i=\operatorname{Tr}(g_i)/2$, and add $4/x$ to the dimensionless Hamiltonian so its magnetic part is $2(2-y_1-y_2)/x$. Denote the first two shifted energies by $\mathcal E_0,\mathcal E_1$. Define $r=\sqrt3/2$, $s=rx$ and $h(z)=-z\Delta_{S^3}/2+2(1-y)/z$. Let $e_{\ell,n}(z)$ be its $n$th radial energy in conjugation angular momentum $\ell$, starting at zero.

The positive common-link term can be discarded for a lower form bound. The remaining operator is $r[h_1(s)+h_2(s)]$. The radial ground is unique. The invariant tensor product requires equal angular momenta on the two loops. For $\ell>0$ the least energy occurs at $\ell=1$ by ordering of the centrifugal potential. For an upper bound on the true vacuum use the product of the real radial ground states at $x$. Each generator has zero mean, so its mixed contribution vanishes. Thus

$$
\mathcal E_1\ge r\min\{e_{0,0}(s)+e_{0,1}(s),2 e_{1,0}(s)\},\qquad
\mathcal E_0\le2e_{0,0}(x).
$$

Subtraction uses opposite directions of inequality. The discarded square alone would give lower estimates for both energy levels, insufficient to subtract them.

## 2. Analytic proof and both tails

For $A_i=1-y_i^2$, the radial Laplacian with positive sign in the kinetic term is $-A\partial_y^2+3y\partial_y+\ell(\ell+1)/A$ in weight $\sqrt A$. For the sum of the two lowest radial energies take the normalized antisymmetric determinant. Divide out the free eigenfactor $y_1-y_2$ of eigenvalue 3. The determinant vanishes on the diagonal and the quotient is smooth. For the angular pair remove $\sqrt{A_1A_2}$, of free eigenvalue 6. These auxiliary functions compute the two comparison energies, without imposing any exchange symmetry on the physical pair.

The product rule gives a constant kinetic part 3 or 6 plus $T=\int\sum_i A_i|\partial_i F|^2 w$ for the remaining normalized factor $F$. The weights are $(A_1A_2)^{1/2}(y_1-y_2)^2$ and $(A_1A_2)^{3/2}$. Both obey $\sum_i \partial_i(A_iw)=-5(y_1+y_2)w$. Put $m=\int(y_1+y_2)|F|^2w/2$. Integration by parts with vanishing endpoint fluxes and Cauchy–Schwarz give $25m^2\le 2T(1-m^2)$. For the channel with lower energy this yields

$$
\mathcal E_1\ge r\left[\frac{s}{2}\left(3+\frac{25m^2}{2(1-m^2)}\right)+\frac{4(1-m)}s\right].
$$

For a single upper trial take $\phi(y)=\exp(\sqrt2 y/x)$. In its squared measure the variable $u=1-y$ has density proportional to $p=\sqrt{u(2-u)}e^{-tu}$, $t=2\sqrt2/x$. Writing $d=\langle u\rangle$, integrating $(up)'$ and the derivative of $(1-y^2)^{3/2}e^{ty}$ gives

$$
d\le \frac{3}{2(t+1/4)},\qquad t\langle1-y^2\rangle=3(1-d).
$$

The one-rotor trial energy is $3\sqrt2/4+(2/x-3\sqrt2/4)d$. For $x\le\sqrt2$ this is at most $3/\sqrt2-21x/[4(8+x/\sqrt2)]\le 3/\sqrt2-7x/12$. Above $\sqrt2$ the constant trial gives $2/x$.

Subtract twice the appropriate upper estimate. For $x\le\sqrt2$ apply AM–GM to the positive terms proportional to $x$ and $1/x$. With $\delta_2=\mathcal E_1-\mathcal E_0$,

$$
\delta_2+3\sqrt2\ge \sqrt{\frac{110+115m^2}{3(1+m)}}\ge \sqrt{10\sqrt{115}-230/3}.
$$

The last inequality follows by minimizing $115(1+m)+225/(1+m)-230$. For $x\ge\sqrt2$ replace $m^2/(1-m^2)$ by $m^2$ and complete the square. This gives $\delta_2\ge 9x/8-64/(75x^3)$. Both branches exceed $9/7$.

For $x\le 1/8$, instead use $1/(1-m^2)\ge 1/[2(1-m)]+1/4$. Inside the brackets the two terms $25s/[8(1-m)]$ and $4(1-m)/s$ sum to at least $5\sqrt2$. The remaining term is $-51s/16$. This proves the two stronger tail estimates.

| Range | Lower estimate for the pair |
|---|---|
| $0<x\le1/8$ | $(5r-3)\sqrt2-235x/192>1.728$ |
| $x\ge2$ | $9x/8-64/(75x^3)\ge643/300$ |

## 3. Continuous coverage in the middle

Multiply each comparison operator by $x$. Write $K_q(x)=-qx^2\Delta_{S^3}/2+2(1-y)$ with $q=3/4$ for the lower comparison and $q=1$ for the upper trial. These families increase as quadratic forms. This is why the left and right endpoints control the **whole** cell. We never assume that the gap itself increases.

Use the Gegenbauer basis with angular factor $(1-y^2)^{\ell/2}$ and index $n=0,1,\ldots$. Its tridiagonal matrix has

$$
d_n=2+\frac{qx^2}{2}(n+\ell)(n+\ell+2),\qquad
b_n^2=1-\frac{\ell(\ell+1)}{(n+\ell+1)(n+\ell+2)}.
$$

Split before $M=32$. Since $|b_n|\le1$, the single connecting term is bounded below by $-|v_{M-1}|^2-|v_M|^2$. Subtract one on the last retained diagonal. On the infinite tail the other off-diagonals consume at most the remaining constant part of the diagonal. The whole tail therefore lies above $qx^2(M+\ell)(M+\ell+2)/2$. Each lower threshold is checked against this floor. The upper trial simply uses a vector supported in the retained block, so it needs no subtraction.

For each $[l,u]$, the first four energy columns after the endpoints are thresholds for these **scaled** operators.

| CSV column | Position | Exact condition |
|---|---|---|
| radial0_lo, $A$ | left, radial lower block | zero levels below |
| radial1_lo, $B$ | left, same block | at most one level below |
| angular0_lo, $C$ | left, $\ell=1$ lower block | zero levels below |
| trial0_hi, $U$ | right, radial trial block | at least one level below |

The first program counts sign changes of principal determinants at each threshold after multiplying by positive denominators. The second counts negative pivots in reverse order over the rationals. For every real $x$ in each row, positivity of the numerator gives

$$
a\Delta_2(x)\ge \frac{\min(A+B,2C)-2U}{u}\ge\frac{27}{16}.
$$

Row 311 supplies the smallest verified fraction, $6939653/4112384$, on $[2007/2048,251/256]$. This minimum is over certificate values. It does not locate the minimum of the exact gap.

## Interpretation and references

With $\eta>0$ the change of units $h_\eta(x)=\sqrt\eta\,h_1(x/\sqrt\eta)$ gives $a\Delta_2(x,\eta)\ge27\sqrt\eta/16$. At fixed plaquette count the physical area goes to zero with $a$. Enlarging the graph introduces further simultaneous couplings and changes the vacuum comparison. A bound for growing boxes in the continuum requires a different estimate.

For context see [Grabowska, Kane and Bauer](https://arxiv.org/abs/2409.10610) on gauge fixing, [Froland, Grabowska and Li](https://arxiv.org/abs/2512.22782) on an open pair and [NIST DLMF §18.9](https://dlmf.nist.gov/18.9) for the polynomial recurrence. The bounds here are working derivations for review. No priority claim is made.
