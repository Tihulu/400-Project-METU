# SU(2) on one open cube

This independent reference uses eight vertices, twelve links and six elementary faces. All vertices obey Gauss's law. The local convention is

$$
h=aH=\frac{x}{2}\sum_e j_e(j_e+1)-\frac1x\sum_p\chi_p,\qquad
x=g_0^2,\qquad \chi_p=\operatorname{Tr}_{1/2} U_p .
$$

An additive identity term is omitted, so the ground energy can be negative. A coefficient $-\lambda/x$ in the magnetic term instead gives $h_\lambda(x)=\sqrt\lambda\,h_1(x/\sqrt\lambda)$ up to an identity term.

## A lower bound without a representation cutoff, for this cube

The following finite-graph argument uses the full SU(2) Hilbert space at each link. It gives

$$
\boxed{\delta_{\rm cube}(x)\geq
\frac{3x}{2}-\frac{4\sqrt2+1/3}{x}
+\frac{\sqrt{(3x/2)^2+24/x^2}-3x/2}{2},\qquad x\geq 2.}
$$

At $x=2$ this gives $\delta_{\rm cube}\geq 0.44139788$ (rounded down), compared with a numerical estimate of 2.95104 at cutoff 2. The analytic estimate remains valid at any link cutoff at least 1/2. Its validity is independent of the reported eigensolver results.

### 1. A link block of the character has norm at most one

Let $P_{e,n}$ project onto doubled spin $n=2j$ on link $e$. For one plaquette containing this link, fix the other link matrices temporarily. By a Haar translation and, if necessary, inversion, the problem reduces to multiplying by $\operatorname{Tr}_{1/2}g$ on a single link, with all $P_{e,n}$ preserved. Tensoring spin $n/2$ with spin $1/2$ reaches only $n\pm 1$.

Here is a direct normalization check on the raising block. In normalized Peter–Weyl bases $\sqrt{d}\,D^j_{mn}$, with $d=n+1$ and $d'=n+2$, multiplication followed by projection to doubled spin $n+1$ acts on coefficient matrices as

$$
X\longmapsto\sqrt{d/d'}\,V^\dagger(X\otimes I_2)V,
$$

where $V$ embeds spin $(n+1)/2$ isometrically in spin $n/2\otimes 1/2$ by real Clebsch–Gordan coefficients. Since $VV^\dagger\leq I$ and $\operatorname{Tr}_{1/2}(VV^\dagger)=(d'/d)I_d$ by covariance and the trace, the squared Frobenius norm is at most

$$
(d/d')\operatorname{Tr}\big[(X^\dagger X\otimes I_2)VV^\dagger\big]
=\|X\|_F^2.
$$

This proves $\|P_{e,n+1}\chi_p P_{e,n}\|\leq1$ after integrating over the other links. The adjoint gives the lowering block. All estimates restrict to the gauge-invariant sector.

### 2. Lower bound on the first excited energy

Put $u_n=\|P_{e,n}\psi\|$ for a fixed link on the plaquette, and take positive numbers $r_n$. The block estimate gives

$$
|\langle\psi,\chi_p\psi\rangle|
\leq\sum_{n\geq0} 2u_nu_{n+1}
\leq\sum_{n\geq0}(r_n u_n^2+u_{n+1}^2/r_n).
$$

Average over the four links of each plaquette, then sum. Each cube link belongs to two faces. This gives a diagonal form bound $h\geq\sum_e k_{n_e}$ in spin-network labels with

$$
k_n=\frac{x n(n+2)}8-\frac{r_n+1/r_{n-1}}{2x}
$$

where the second contribution inside the numerator is absent at zero. Choose $r_0=1/\sqrt2$, $r_1=1/6$, and $r_n=1/2$ for $n\geq2$. Then $k_0=-1/(2\sqrt2 x)$, $k_1=3x/8-(\sqrt2+1/6)/(2x)$, $k_2=x-13/(4x)$, and $k_n=xn(n+2)/8-5/(4x)$ for $n\geq3$. Direct comparison yields $k_n\geq k_1>k_0$ for every $n\geq1$ at $x\geq2$.

Let $\Omega$ denote the constant electric vacuum, with every link trivial. In its orthogonal complement every gauge-invariant spin network has at least four occupied links. Indeed a vertex cannot carry only one nontrivial spin. A nonempty support must therefore contain a cycle, whose minimum length on the open cube is four. The min–max principle with the codimension-one subspace $\Omega^\perp$ gives

$$
E_1\geq 4k_1+8k_0=3x/2-(4\sqrt{2}+1/3)/x.
$$

Here $\Omega$ is a trial vector, with no assumption that it is the interacting vacuum. The electric Hamiltonian on the finite graph has compact resolvent and multiplication by the characters is a bounded perturbation.

### 3. Upper bound on the ground energy

Use $\Omega$ and $6^{-1/2}\sum_p\chi_p\Omega$ as an orthonormal pair. Haar orthogonality makes each loop a unit vector, and distinct loops have different link labels. The magnetic operator has zero diagonal entries in this pair. Three elementary boundaries, allowing repetition, cannot sum to zero modulo two on the cube, so all triple character averages vanish. The compressed Hamiltonian is

$$
\begin{pmatrix}0&-\sqrt6/x\\-\sqrt6/x&3x/2\end{pmatrix}.
$$

Its smaller eigenvalue is an upper bound on $E_0$. Subtracting it from the bound on $E_1$ proves the displayed inequality. The first two terms of that inequality alone are positive at $x=2$ and increasing for $x\geq2$.

**Where volume enters.** The $8k_0$ term counts the empty links after retaining four active links. On larger lattices the number of such terms grows, while interior links also touch more faces. This proof loses control of the extensive vacuum contribution. It supplies neither a thermodynamic estimate nor a continuum limit.

## Numerical construction

For doubled link spins up to an integer cutoff, keep every assignment satisfying the triangle and even-sum conditions at every vertex. Trivalent vertices have one normalized singlet when admissible, represented by the Wigner 3j tensor. There are 32, 1,013, 14,879 and 148,678 singlets at cutoffs $j_{\max}=1/2,1,3/2,2$.

Use oriented link matrices $\sqrt{2j+1}\,D^j(g)\epsilon_j$ with $(\epsilon_j)_{m,m'}=(-1)^{j-m}\delta_{m,-m'}$, so both ends transform as outward spin indices. To multiply by a fundamental loop, fuse a spin 1/2 into each boundary leg using the Clebsch–Gordan map and a factor $\sqrt{(2j+1)/(2j'+1)}$ per changed edge. At each corner contract the old and new singlets and join the two fundamental indices with $\epsilon_{1/2}^{-1}$. The two reversed orientations of a square give a positive net sign. The implementation uses sparse matrices and double-precision Lanczos diagonalization. A residual measures the error in an approximate eigenpair. It cannot certify eigenvalue ordering, multiplicity, or removal of the cutoff. The two Ritz energies can decrease at different rates as the cutoff grows, so their difference need not be monotone.

Run from this directory with NumPy, SciPy and SymPy installed.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m unittest -v
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python cube.py
```

For a quick check use `python cube.py --cutoffs 1 2 --x 1 2 --output quick.csv`. The integers after `--cutoffs` are twice the maximum spin. The CSV column `gap` is $a\Delta$ in this directory's convention. The tests include the closed-surface Haar integral $\langle\Omega|\prod_p\chi_p|\Omega\rangle=2^{8-12}=1/16$, nested cutoff consistency, Hermiticity, dense versus sparse spectra and plaquette commutation away from the cutoff.
