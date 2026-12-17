# A banded radial discretization for Kerr–Newman

## Construction

The angular solver and the physical variable conventions are inherited from the earlier Kerr–Newman filter experiment. Only the radial discretization changes. This is a cross-check of the numerical representation, using the same separated differential equations, angular eigensolver and outgoing contour. The construction follows the ultraspherical framework of [Olver and Townsend](https://doi.org/10.1137/120865458). We do not assume their regular-boundary conditioning results apply to these singular endpoints.

With x in (−1,1), t=(x+1)/2, c=r₊(1+iη), r=r₊+c(1−t)/t and Y=t(r−r₋), multiply the compactified radial expression by tY. This factor has no interior zeros on the tested contours. The physical horizon-ingoing behavior has already been extracted from the variable. The remaining outgoing factor removed at infinity is exp[i(2z+ξ)r](r−r₋)^(4iz). After its removal the denominator of the zeroth-order coefficient cancels by two powers of t. The program checks this cancellation at every assembly. In the resulting a₂ y″ + a₁ y′ + a₀ y, derivatives refer to x and the polynomial degrees are bounded by 6, 5 and 2. In particular a₂ carries (1+x)² from the infinity endpoint.

Use n trial Chebyshev coefficients for the regular remainder. Retain the first n residual coefficients in the Gegenbauer basis Cⱼ⁽²⁾. Regular polynomial approximation on the chosen complex contour is the endpoint prescription. We do not impose artificial Dirichlet walls. This approach assumes the selected physical regularity class and does not prove that the discretization excludes every spurious mode.

For coefficient j the unconverted derivatives are j Cⱼ₋₁⁽¹⁾ and 2j Cⱼ₋₂⁽²⁾. The order-raising matrix S₁ maps order one to order two and S₀ converts Chebyshev to order one. Multiplication by x in order two is tridiagonal X. The radial matrix before row normalization is the n × n section of

    a₂(X) D₂ + a₁(X) S₁ D₁ + a₀(X) S₁ S₀.

Multiplication uses eight additional coefficients before truncation to retain paths that return to the retained section. The resulting matrix has at most four diagonals below and eight above its main diagonal. We normalize each modal residual row in the Euclidean norm. Classical solving uses a fixed coefficient u₀ = 1 to replace the first row and then zeros the displaced row residual. This assumes a nonzero constant coefficient. The last digits and convergence behavior can depend on that pivot.

Storage, assembly and each radial band solve are O(n) for fixed bandwidth and precision. Angular resolution is fixed at 13 nodes per component for this experiment. Root iterations and angular solves cost extra. Dense SVDs and full matrices are used only for diagnostics and validation. The Python timing includes one untuned nonlinear solve per cell and is not a hardware benchmark.

## Findings

At Q/M = 0.4, ℓ = m = 2 and spin description −1, both branches at a/M = 0.20, 0.30, 0.35, 0.40, 0.45, 0.50 were solved from 0.44−0.09i and 0.54−0.09i, respectively. Neither the fine-grid complex frequency nor its separation constant enters the root loop. All 144 runs across two tilts and six resolutions converged and passed the joint 1% criterion. They represent 12 physical configurations. At η = 0.85 the maximum relative frequency differences were 4.60 × 10⁻⁵ at n = 8, 4.18 × 10⁻¹⁰ at n = 16 and 2.95 × 10⁻¹³ at n = 32 compared with the inherited 64-node collocation references. Agreement at higher n does not bound systematic modeling error.

For η = 0.85, at a 1% multiplicative displacement of complex frequency, λ is recomputed at the displaced trial. At n = 256 the median smallest singular value divided by √n was 9.0584 × 10⁻⁶ versus 1.9818 × 10⁻⁷ in the earlier nodal collocation data. The factor of 45.7 is specific to the chosen offset, basis and normalization. At the reference frequency the median second-smallest value divided by √n rose from 1.1309 × 10⁻⁵ to 1.6122 × 10⁻⁵, only a factor of 1.43. These are different diagnostics.

The columns degree_floor and cx_floor reuse the earlier hypothetical dense row encoding with √n normalization. Its n = 256 off-frequency median lower bound is 4.24 billion CNOTs per filter under the stipulated fixed-contrast task. This only provides a like-for-like comparison. A sparse alternative decomposes the band into at most 13 diagonal-weighted shifts, each a contraction after division by its largest entry magnitude. The sum of those maxima is alpha_diag, at most 13 since every row has unit norm. Its median at n = 256 was 4.60. The column x_diag divides the corresponding probe singular value by that sum. This is a normalization estimate only. No efficient coefficient oracle or gate synthesis has been demonstrated here.

## A separate high-mode argument

At fixed physical parameters and a₂ nonzero as a polynomial, the row-normalized modal projection also has a second-smallest singular value O(n⁻²). The reasoning differs from the nodal construction.

Choose two nonzero smooth functions with disjoint compact supports inside (0,1). Form coefficient sequences vⱼ=(−1)ʲ f(j/n). Each has norm of order √n. Finite shifts never approach truncation boundaries for sufficiently large n. In the following estimates a smooth envelope and a fixed number of its derivatives are uniformly bounded on the relevant support.

1. D₂v is an alternating smooth envelope of size O(n). On an alternating envelope, X+I has two neighboring weights 1/2+O(1/n) and costs a factor O(1/n) by first differences. More explicitly, on the envelope X+I acts as f(s)−[j/(2(j+1))]f(s−1/n)−[(j+4)/(2(j+3))]f(s+1/n) at s=j/n. This estimate also holds for a fixed number of envelope derivatives, losing at most one derivative at each step. The two factors X+I in a₂(X) give a₂(X)D₂v = O(1/n) pointwise.
2. At row j, S₁D₁v equals vⱼ₊₁−vⱼ₊₃. Equal parity gives O(1/n) pointwise. S₁S₀v is O(1/n²) by the same step-two difference and the order-raising denominators. Fixed polynomial multiplication preserves these estimates.
3. On the active interior index band, row norms of the unscaled operator are bounded below by a positive constant times n. Indeed, dividing such a row by 2j gives, up to O(1/n), a shifted stencil of the nonzero Laurent polynomial a₂((w+w⁻¹)/2). Its coefficient vector has a strictly positive norm. Contributions from the lower derivatives are O(1) before this row division.
4. Each normalized residual is therefore O(n⁻²) pointwise. The input norms are of order √n and the vectors orthogonal. A min–max argument on this two-dimensional trial space bounds the second-smallest singular value as claimed.

The witness program uses disjoint compactly supported C⁵ bumps, sufficient here, normalizes their columns and computes the norm of the restricted map. At a/M = 0.4 on both branches the product n² times that norm stabilizes near 1489.67 and 370.87 at n = 8192. These are constructive upper bounds, not estimates of the actual singular values.

A fixed-contrast QSP test at the second-smallest value thus still requires Ω(n^2.5) calls for the hypothetical dense row circuit. A diagonal-shift encoding normalized by alpha_diag retains a conditional Ω(n²) degree requirement, since alpha_diag ≥ 1 by the unit row norm and triangle inequality. These statements concern fixed-contrast spectral tests at fixed parameters. They do not prove a lower bound for all root finders or for changing preconditioners. The banded classical cost is a reason to compare against structured elimination.

## Reproduction

Run in this directory with the supplied requirements. The inherited operators.py, study.py, data/kn.csv and data/extra_kn.csv support angular solving, row-equivalence checks and post hoc scoring.

    python modal.py
    python witness.py
    python test_modal.py

Data files contain all roots, frequency and separation errors, spectral diagnostics, and one row per witness dimension and branch. The five tests check polynomialization, independent Gauss–Gegenbauer quadrature projection, band storage and solving, roots, and the witness.
