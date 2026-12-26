# Open SU(2) strip

This calculation separates the dependence on strip length from the dependence on link spin truncation. An open strip has one square across and $N$ squares along its length. Its width in physical units is $a$, so extending it cannot yield the three-dimensional infinite-volume limit. These measurements do not certify a mass bound.

## Reproduce

From this directory with NumPy, SciPy and SymPy installed, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python scan.py
python -m unittest -v test_strip
```

The supplied table also allows the tests to be run without rerunning the scan. The five bare couplings are $x=g_0^2$ equal to 0.25, 0.5, 1, 2 and 4. There is no assignment of physical lattice spacings to these couplings.

## Hamiltonian and basis

All values in `strip.csv` are dimensionless. With ordinary fundamental trace, $\mathrm{Tr}\,I=2$, and the constant part of the magnetic energy omitted, the operator is

$$
h=aH=\frac{x}{2}\sum_e j_e(j_e+1)
-\frac{1}{x}\sum_p P_J\,\mathrm{Tr}(U_p)\,P_J.
$$

Here $P_J$ limits each link to $j=0,1/2,\ldots,J$. The projectors are implicit on the electric term. Negative shifted energies are expected. The difference $a\Delta$ is unaffected by any constant offset.

1. Direct all horizontal links to the right and all vertical links upward. Let $u_i,d_i$ label upper and lower horizontal links for $1\leq i\leq N$. Rungs $v_i$ run from $0$ to $N$. Pad the two horizontal rows by zero spins at both ends.
2. At column $i$, require $(u_i,u_{i+1},v_i)$ and $(d_i,d_{i+1},v_i)$ to satisfy the triangle inequalities and integral spin sum. Each admissible trivalent vertex has one singlet. The zeros enforce the bivalent boundary conditions. Enumerating all paths from the initial pair $(0,0)$ back to $(0,0)$ implements Gauss's law with no external charges. Upper and lower spins can differ on interior squares. The program stores twice the spin for integer indexing.
3. Use orthonormal edge functions $\sqrt{2j+1}\,D^j_{mn}(U)$ in normalized Haar measure. The vertex tensor is a real Wigner 3j symbol, ordered left, right, vertical. For each incoming edge, replace its endpoint index $m$ by $-m$ and multiply by $(-1)^{j-m}$. These tensors are normalized and contract the edge functions to an orthonormal spin-network basis.
4. Insert a counterclockwise fundamental trace. For a forward edge the product of matrix elements expands as

$$
\sqrt{d_j} D^j_{mn} D^{1/2}_{fg}
=\sum_{j'=j\pm 1/2}
\sqrt{\frac{d_j}{d_{j'}}}\,
C^{j',m+f}_{jm,\,1/2\,f}
C^{j',n+g}_{jn,\,1/2\,g}
\sqrt{d_{j'}}D^{j'}_{m+f,n+g},
\qquad d_j=2j+1 .
$$

   For the inverse links at the top and left of the loop, $D^{1/2}_{gf}(U^{-1})=(-1)^{f-g}D^{1/2}_{-f,-g}(U)$. Thus each reversed endpoint flips its fundamental index and supplies a sign $2f$ or $2g$. At a corner, contract the two Clebsch–Gordan coefficients with the old and new vertex tensors and sum over a common fundamental index. Splitting the dimension ratio into fourth roots at the two ends of each edge yields the product of the four corner factors used in `strip.py`. The spin cutoff discards transitions leaving the basis.

5. Diagonalize both lowest levels with NumPy for dimension at most 128 and SciPy ARPACK otherwise. The sparse solver starts from a reproducible random vector and imposes no reflection symmetry. For a single square at $J>5$, the exact character recurrence directly supplies the same tridiagonal matrix. Columns `residual0` and `residual1` give $\lVert h q_i-\lambda_i q_i\rVert_2$. They measure numerical accuracy inside a fixed matrix, without bounding the error from the omitted spins.

## Checks

The tests compare the analytic half-spin Clebsch–Gordan coefficients with SymPy, reproduce the one-loop character identity, test the binary $J=1/2$ chain against an independent bit representation, and check the two-loop reduction to a closed expression. The nested-projection test uses one extra half-spin sector to verify commutation of adjacent multiplication operators between interior states. Directly projected loop matrices can fail to commute at the boundary of the spin basis. Dense and iterative diagonalization are compared on the same matrix. Table validation checks the whole grid and verifies that each Ritz energy separately is nonincreasing at larger $J$.

## Interpretation

At fixed $N=3$ the estimated $a\Delta$ varies with the maximum allowed spin as follows.

| $J$ | states | $x=0.25$ | $x=0.5$ | $x=1$ | $x=2$ | $x=4$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0.5 | 8 | 6.024775 | 3.302067 | 2.358204 | 3.158211 | 6.020760 |
| 1 | 49 | 3.710705 | 2.511630 | 2.172185 | 3.084684 | 6.010154 |
| 2 | 590 | 2.487195 | 2.193987 | 2.057554 | 3.080941 | 6.010120 |
| 3 | 3,518 | 2.252878 | 2.161701 | 2.057173 | 3.080941 | 6.010120 |
| 4 | 14,047 | 2.228883 | 2.160585 | 2.057173 | 3.080941 | 6.010120 |
| 5 | 43,415 | 2.225356 | 2.160581 | 2.057173 | 3.080941 | 6.010120 |

At $x=0.25$, the $J=1/2$ result is about 2.71 times the $J=5$ result. The gap decreases another 0.16% from $J=4$ to $J=5$. This last change measures sensitivity to the cutoff and does not bound the remaining error. At $x=4$, the first change in $J$ has a much smaller effect.

At $J=1/2$, increasing the length from 12 to 16 squares changes the gap at $x=0.25$ from 5.298131 to 5.260201. The corresponding relative change is below 1%. A small change with length at fixed cutoff therefore coexists with a large spin-cutoff effect on shorter strips. The smallest observed gap in a finite scan cannot supply a uniform lower bound. Both Ritz energies approach the exact energies from above as the nested basis grows, but subtracting them loses that one-sided control.
