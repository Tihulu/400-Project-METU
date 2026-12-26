# Two adjacent squares · independent spectral check

[The table](spectra.csv) contains 84 projected spectra of two open plaquettes sharing one link. All seven edges obey the same spin cutoff $J$ and all six vertices satisfy Gauss's law without charges. The variable $x=g_0^2$ is a bare coupling. No physical spacing was assigned.

## Operator and recoupling

With each face counted once and the fundamental trace normalized to 2 at identity, the columns `aE0` and `aE1` use

$$
h=\frac{x}{2}\left(3C_j+C_r+3C_k\right)-\frac{W_L+W_R}{x},
\qquad C_j=\frac{j(j+2)}4.
$$

The labels $(j,r,k)$ denote **twice** the left outer, shared and right outer spins. Each outer path has three edges of equal spin. Allowed triples satisfy $|j-k|\le r\le j+k$, even $j+r+k$, and $0\le j,r,k\le2J$. Both trivalent vertices have a unique singlet for each such triple.

The left trace connects $(j,r,k)$ to $(u,v,k)$ with $u=j\pm1$ and $v=r\pm1$. The two trivalent recouplings give a squared Wigner symbol in this phase convention,

$$
(W_L)_{(u,v,k),(j,r,k)}
=\sqrt{(j+1)(r+1)(u+1)(v+1)}
\begin{Bmatrix}j/2&r/2&k/2\\v/2&u/2&1/2\end{Bmatrix}^{\!2}.
$$

[The solver](spectrum.py) evaluates its four reduced forms and exchanges $j,k$ for the right face. The columns `aE0_shifted` and `aE1_shifted` add $4/x$ to restore the positive Wilson potential. Both conventions give the same `aGap`. The residual columns report $\|h q_i-\lambda_i q_i\|_2$ in the projected matrix.

## What the grid shows

| $x$ | $J=1/2$ | $J=8$ | $J=12$ | $J=16$ |
|---:|---:|---:|---:|---:|
| 1/16 | 25.33111755 | 2.43319492 | 2.43002321 | 2.43002424 |
| 1/8 | 12.71540467 | 2.40993742 | 2.40993603 | 2.40993603 |
| 1 | 2.39461092 | 2.10471373 | 2.10471373 | 2.10471373 |

At $x=1/16$ the gap falls from $J=8$ to 12 and rises from 12 to 16. Each energy separately obeys the variational principle. Their difference has no corresponding monotonicity guarantee. The lowest sampled gap at $J=16$ is 2.104714 at $x=1$. A separate local search over $0.75<x<1.25$ gives about 2.099676 near $x=0.940143$. These are finite-matrix estimates. They supply no certified lower bound or extrapolation to larger lattices.

## Reproduce

From the project root, run the commands below. The first command rewrites the CSV. The solver uses dense diagonalization for up to 128 states and otherwise computes three Ritz pairs with a fixed random start covering both reflection parities. At $J=16$ there are 9,401 states. The checks include exact Wigner symbols, comparison with the strip's Clebsch–Gordan matrices and all 25 overlapping rows in the strip table. The maximum absolute discrepancy in those energies and gaps was below $8\times10^{-13}$ in the reference run.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python two_loop/spectrum.py
python -m unittest -v two_loop.test_spectrum
```

The optional local search can be repeated in Python.

```python
from scipy.optimize import minimize_scalar
from two_loop import spectrum as sp

d, left, right = sp.operators(16)
w = left + right
fit = minimize_scalar(lambda x: sp.levels(x, 16, d, w).aGap,
                      bounds=(0.75, 1.25), method="bounded",
                      options={"xatol": 1e-7})
print(fit.x, fit.fun)
```
