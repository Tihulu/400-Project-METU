# Length and spin resolution on an open SU(2) strip

The [length scan](length.csv) has 126 projected spectra for $N=1,\ldots,18$ at $x=g_0^2$ in $\{0.5,0.75,1,1.125,1.25,1.5,2\}$. All $3N+1$ links have maximum spin $J=1/2$. The magnetic coefficient is $\eta=1$. A separate argument below gives an **upper** bound on the exact gap, uniform in length at weak coupling. It also explains why evidence from a fixed cutoff can mislead.

## Projected Hamiltonian

At the half-spin cutoff an allowed trivalent vertex has zero or two occupied edges. Label the upper horizontal edges by $s_i=2j_i\in\{0,1\}$. Starting at an open end and applying Gauss's law at every vertex fixes the lower horizontals to the same values and the rungs to $s_i\oplus s_{i+1}$ with exterior bits $s_0=s_{N+1}=0$. Every choice of the $N$ bits labels exactly one physical basis state.

Each occupied edge has Casimir $3/4$. The projected trace flips a face. Each neighboring occupied bit contributes a factor $1/2$ from recoupling across the common edge. This follows by inserting the binary spins in the [four corner contractions](../strip/README.md). For $s^{(i)}$ with only bit $i$ flipped,

$$
D_{ss}=\frac34\left(2\sum_{i=1}^N s_i+\sum_{i=0}^N(s_i\oplus s_{i+1})\right),
\qquad
W_{s^{(i)},s}=2^{-s_{i-1}-s_{i+1}},\qquad
h=\frac{x}{2}D-\frac{W}{x}.
$$

The energies in the CSV omit $2N/x$ from the positive magnetic convention. This shift cancels in the gap. The solver uses a sparse matrix with $N2^N$ off-diagonal entries. Dense diagonalization is used through $N=6$. Above that, ARPACK targets the lowest two levels with a deterministic random vector containing both reflection parities. The residuals measure the accuracy of the eigenpairs inside the projected space.

## Observations at x = 1

| N | States at J = 1/2 | Projected gap |
|---:|---:|---:|
| 1 | 2 | 2.50000000 |
| 2 | 4 | 2.39461092 |
| 4 | 16 | 2.33562920 |
| 8 | 256 | 2.30223737 |
| 12 | 4,096 | 2.29228124 |
| 16 | 65,536 | 2.28798799 |
| 18 | 262,144 | 2.28670744 |
| 19 | 524,288 | 2.28619509 |
| 20 | 1,048,576 | 2.28574859 |

The last two rows are additional runs only at $x=1$, outside the rectangular CSV grid. At $N=20$ the absolute residual norms were below $7\times10^{-12}$. The minimum in the 126-row grid is about 2.28670744 at $N=18$, $x=1$. The [independent strip scan](../strip/strip.csv) illustrates the importance of spin resolution. At $N=4$, $x=1$, raising $J$ from $1/2$ to $5/2$ lowers the projected gap from 2.33562920 to 2.03535581. This change is larger than that from increasing $N$ from 4 to 20 at $J=1/2$. Neither a finite-grid minimum nor the difference of two Ritz estimates is a lower bound for the exact gap.

## Why the half-spin gap grows at weak coupling

For fixed $N$, the entries of $W$ are nonnegative and its graph is the connected hypercube. Perron–Frobenius gives $\gamma_N=\lambda_{\max}(W)-\lambda_{\text{next}}(W)>0$. By $0\le D\le3(3N+1)/4$ and min–max on $xh$,

$$
\left|x\,a\Delta_{N,1/2}(x)-\gamma_N\right|\le\frac{3(3N+1)}8 x^2 .
$$

Thus the projected gap diverges as $x\downarrow0$ for each fixed $N$. This statement makes no uniform claim about $\gamma_N$.

## An upper bound with all spins

Restore $2N/x$ and write $\mathcal E_0$ for the shifted ground energy. For $0<x\le\sqrt2$, use a product of the real single-face trials $\exp(\sqrt2\cos\theta_p/x)$ from [the two-square argument](../two_loop/README.md). Here $\operatorname{Tr}U_p=2\cos\theta_p$. Conditional on the other edges, the $N$ upper horizontal links make the plaquette variables independent Haar. The mixed kinetic expectation on each shared rung vanishes because integrating the product of a factor and its rung derivative over its own upper link differentiates a constant norm. Thus

$$
\mathcal E_0\le N C(x),\qquad C(x)=3/\sqrt2-7x/12 .
$$

Write $\Psi$ for the positive normalized vacuum. Among the $3N+1$ edges choose $e$ with smallest mean Casimir $c_e=\langle -\Delta_{S^3,e}/4\rangle_\Psi$. By positivity of the magnetic part, $c_e\le 2NC(x)/[(3N+1)x]$. Pick an incident face and its class angle $\theta$. At fixed other edges the change from $U_e$ to the face holonomy is an isometry of the unit three-sphere, possibly involving inversion. Let $F(\theta)$ be the norm of $\Psi$ over the sphere of axes and all remaining edges, with the constant Haar normalization absorbed. Then $u=\sin\theta\, F$ is normalized in $d\theta$ and vanishes at $0,\pi$. Differentiating a norm and discarding nonnegative angular derivatives give

$$
\int_0^\pi |u'|^2=1+\int_0^\pi \sin^2\theta\,|F'|^2\le1+4c_e .
$$

Integration by parts on $(\theta-\langle\theta\rangle)u^2$ gives $\operatorname{Var}_\Psi(\theta)\int |u'|^2\ge1/4$. The orthogonal gauge-invariant trial $(\theta-\langle\theta\rangle)\Psi$ is in the form domain since the class angle is Lipschitz. It has squared gradient weight $1/4$ on each of four edges, summing to 1 almost everywhere. The ground-state transform therefore gives

$$
a\Delta_N\le \frac{x}{2\operatorname{Var}_\Psi(\theta)}
\le 2x+\frac{16N}{3N+1}C(x)
\le 8\sqrt2-\frac{10x}{9},\qquad 0<x\le\sqrt2 .
$$

This rules out divergence in the exact model, even for a sequence with increasing $N$ in this range. The same argument with the constant trial gives $a\Delta_N\le 2x+32/(3x)$ for all $x>0$. Neither upper estimate rules out a vanishing gap.

## Reproduction

From the study root, the following regenerates the rectangular table and executes six tests. The checks compare matrix entries with independent Clebsch–Gordan contractions, compare 48 overlapping spectra, change the Lanczos start, and test the weak-coupling comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python chain/length.py
python -m unittest -v chain.test_length
~~~

For the two additional $x=1$ rows use the same environment.

~~~sh
python -c 'from chain.length import solve; print(solve(19, 1.0)); print(solve(20, 1.0))'
~~~

The time and memory cost still grow exponentially. A small standalone example is **python -c 'from chain.length import solve; print(solve(8, 1.0))'**.
