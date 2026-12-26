# Three and four squares at every coupling

Take the open one-row strip of [WEAK.md](WEAK.md) with $N\ge3$, all link spins, $x=g_0^2>0$ and $\eta=1$. Impose Gauss's law also on the boundary. The positive shift $2N/x$ is included throughout. Write $\delta_N=E_1-E_0=a\Delta_N$.

**Claims in this draft.** For every $x>0$, $\delta_3\ge3/4$ and $\delta_4\ge1/8$. The same $1/8$ estimate applies on the following larger sets. Each row is sufficient, with no assertion of optimality.

| Maximum length starting at 4 | Sufficient lower endpoint for $x$ |
|---:|---:|
| 4 | Any positive $x$ |
| 5 | $5/8$ |
| 6 | $1$ |
| 10 | $3/2$ |
| 20 | $2$ |
| 40 | $5/2$ |
| 80 | $3$ |
| All | $10/3$ by [STRONG.md](STRONG.md) |

The proof uses the two-rotor argument in [the earlier calculation](../two_loop/README.md). Two new issues arise when squares have neighbors on both sides. The electric coefficients vary along the strip, and the subtraction of the vacuum energy loses an amount growing with length. Section 4 shows exactly where this method fails even with exact spectra.

## 1. A comparison on the physical space

Let $C_e$ be the link Casimir and $V$ the shifted potential. Delete the positive terms of the $N-1$ interior rungs to get $H_{\rm drop}$. The bivalent vertices at both ends force equality of the end rung Casimir and each neighboring rail Casimir on physical states. Consequently

$$
H\ge H_{\rm drop}=\tfrac12(H_U+H_D),\qquad
H_U=\frac{x}{2}\sum_{i=1}^N(2+\mathbf 1_{\{1,N\}}(i))C_{U_i}+V,
$$

with $H_D$ given by bottom rails instead. Gauge fixing the bottom rails and all rungs identifies $H_U$ with a sum of independent rotors restricted to simultaneous conjugation singlets. Use the opposite tree for $H_D$. On the unit three-sphere, write $y=\cos\theta=\operatorname{Tr}g/2$ and

$$
h_q(x)=-\frac{qx}2\Delta_{S^3}+\frac2x(1-y)=\sqrt q\,h_1(\sqrt q\,x).
$$

The factor $C=-\Delta_{S^3}/4$ gives $q=3/4$ at the two ends and $q=1/2$ on interior sites. A rotor ground state is positive, simple and radial by ellipticity and rotation invariance. Products of radial functions depend only on the face traces, common to the two frames. Thus both operators have the **same** vacuum vector and the same first excited energy $L_1$. On the orthogonal complement of that one vector each quadratic form is at least $L_1$. This proves $E_1(H)\ge E_1(H_{\rm drop})\ge L_1$ by min–max.

Write $e^q_{\ell,n}$ for the level of angular momentum $\ell$ and radial index $n$ starting at zero. A radial excitation costs at least one promotion $e^q_{0,0}\to e^q_{0,1}$. A nontrivial angular singlet needs at least two sites with $\ell>0$. The centrifugal term $\ell(\ell+1)/\sin^2\theta$ is increasing in the angular sector, so two promotions to $e^q_{1,0}$ suffice for a lower estimate. Each allowed pair can indeed couple to a scalar.

For the full vacuum take the product of the $q=1$ radial vacua. Conditional on all other links each top rail gives a separate Haar integral. A mixed term on a rung contains factors of the form $\int \phi X_{\rm rung}\phi\,dU_i$ for real $\phi$. This is half the derivative of a constant squared norm and vanishes. Each diagonal contribution gives its one-face value, yielding $E_0(H)\le N e^1_{0,0}$. Lower bounding an excitation and **upper** bounding the vacuum in these separate ways is essential.

## 2. Analytic small-coupling calculation

Put $A=1-y^2$. In sector $\ell=0,1$ remove $A^{\ell/2}$, a free eigenfactor with eigenvalue $\ell(\ell+2)$, and normalize the remaining function $F$ with weight $w=A^{\ell+1/2}$. Set $m=\int y|F|^2w$. Since $(Aw)'=-(2\ell+3)yw$, integration by parts and Cauchy–Schwarz give

$$
T=\int A|F'|^2w\ge\frac{(2\ell+3)^2m^2}{4(1-m^2)} .
$$

Use $m^2/(1-m^2)\ge1/[2(1-m)]-3/4$ and arithmetic–geometric mean in $qx[\ell(\ell+2)+T]/2+2(1-m)/x$. This yields

$$
e^q_{\ell,0}\ge(2\ell+3)\sqrt{q/2}-27qx/32 .
$$

For the two lowest radial levels of a single rotor, the antisymmetric determinant estimate on pp. 12–13 of the note, rescaled with $\sqrt q$, gives their sum at least $5\sqrt{2q}-51qx/16$. Subtract $e^q_{0,0}\le3\sqrt{q/2}-7qx/12$ from the exponential trial there, valid for $\sqrt q x\le\sqrt2$. Relative to the ground **lower estimate** $3\sqrt{q/2}-27qx/32$, the promoted radial estimate gains $2\sqrt{2q}-169qx/96$ and each angular estimate gains $\sqrt{2q}$. On $0<x\le1/16$ the end radial estimate exceeds the interior one, and two angular increments sum to at least 2. Combining the products with the full vacuum trial gives

$$
\delta_N\ge 3\sqrt{3/2}+\tfrac32(N-2)+2-3N/\sqrt2+
\left[\tfrac{7N}{12}-\tfrac{27(N+1)}{64}-\tfrac{169}{192}\right]x .
$$

The slope is negative at $N=3,4$. Replacing $\sqrt{3/2}$ by 1.224744 from below and $\sqrt2$ in $3N\sqrt2/2$ by 1.414214 from above gives lower bounds $36439787/48000000$ and $1183459/8000000$ respectively at $1/16$.

## 3. Exact middle intervals

On each $[l,u]$ the levels of $xh_q$ are nondecreasing in $x$ by form ordering. For $\ell=0,1$, use the Gegenbauer Jacobi matrix (p. 14) with

$$
d_n=2+\frac{qx^2}2(n+\ell)(n+\ell+2),\qquad
b_n^2=1-\frac{\ell(\ell+1)}{(n+\ell+1)(n+\ell+2)} .
$$

At $l$ subtract 1 at the last diagonal of a 32-dimensional head. Splitting the crossing bond by $2|vw|\le|v|^2+|w|^2$ and applying the same inequality inside the tail leaves the entire missing space above $ql^2(32+\ell)(34+\ell)/2$ in the sense of forms. This gives lower bounds for head thresholds below that tail. At $u$ the ordinary $q=1$ radial compression gives a variational upper bound $v$ for the scaled trial level.

Write $(a,b,c)$ and $(i,j,k)$ for the lower thresholds in order $(0,0),(0,1),(1,0)$ on end and interior sites. In each case the ordered thresholds put at most 0, 1 and 0 head eigenvalues below the corresponding value. For $v$ there is at least one level below. These facts are checked by rational inertia. Substituting directly into the energy sums gives

$$
x\delta_N(x)\ge 2a+(N-2)i-Nv+
\min\{b-a,j-i,2(c-a),c-a+k-i,2(k-i)\}.
$$

Omit $2(k-i)$ when $N=3$. Each difference here replaces a base threshold in the same sum. No difference of two lower estimates is used as a level-spacing bound. Divide the positive right side by $u$. For $N\ge4$ this expression is affine in length. On each cell only the two length endpoints and $N=3$ need checking.

The [215 cells](rails.csv) tile $[1/16,10/3]$ without gaps. The respective smallest lower estimates for $3,4,N_{\max}$ over those cells are $539063/717824$, $199907/1435648$ and $725681/5734400$. Above this interval use [the uniform strong estimate](STRONG.md).

## 4. A precise obstruction starting at five squares

For either frame, form the product of the comparison vacuum factors except for the first radial excitation at one interior site. It is orthogonal to the common vacuum and is the same function of the traces in both frames. These two common eigenvectors bound $E_1(H_{\rm drop})$ from above. The one-square limit in [WEAK.md](WEAK.md) and $h_q(x)=\sqrt q\,h_1(\sqrt q x)$ imply

$$
\limsup_{x\downarrow0} E_1(H_{\rm drop})\le3\sqrt{3/2}+\tfrac32(N-2)+2 .
$$

On the other hand $\lim_{x\downarrow0}E_0(H)=\tfrac32\sum_{k=1}^N\sqrt{2-\cos(k\pi/(N+1))}\ge3N(1+\sqrt3)/4$. The final inequality is the chord bound for the concave square root on $[1,3]$ and the cosines sum to zero. At $N=5$ the full vacuum lower limit exceeds the dropped excitation upper limit by more than $0.07$, and this difference grows with $N$. Thus even with exact energies, $E_1(H_{\rm drop})-E_0(H)$ is negative for sufficiently small $x$ at each fixed $N\ge5$. Recovering the joint bound requires a different comparison. This failure is consistent with a strictly positive actual gap.

## Reproduction

Run **python chain/rails.py** in the study root. **python -m unittest -v chain.test_rails** independently checks the thresholds via reverse rational pivots at every allowed length, tests modified rows, and checks the analytic margins. **python chain/rails.py --build** regenerates the table. The standard library is sufficient for these three commands.
