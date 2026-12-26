# Fitting a reference vacuum on one open SU(2) cube

The reference state is useful on this finite graph. A high fidelity with a truncated ground state can still hide a large contribution from the first omitted spin shell.

## Experiment

Use the [gauge-singlet basis](../cube_reference/README.md) of the open cube, $x=g_0^2$, $\eta=1$, and $\chi_p=\operatorname{Tr}_{1/2} U_p$. With $B=\sum_p\chi_p$, project each link to $j\le J$, write $B_J=P_JBP_J$, and set $h_J=P_JhP_J$ for the dimensionless Hamiltonian $h=aH$. The normalized trial is

$$
z_\alpha=\frac{\exp(\alpha B_J)\Omega}{\|\exp(\alpha B_J)\Omega\|},
$$

where $\Omega$ is the constant electric vacuum. The matrix exponential acts **after projection**. In general $\exp(\alpha B_J)\Omega\ne P_J\exp(\alpha B)\Omega$ because intermediate products can leave and re-enter the cutoff. This distinction matters for interpreting the fitted $v=\alpha B$ as a possible reference in an analytic argument.

The CSV compares four states at each of 18 pairs of $J$ and $x$.

- **electric** uses $\alpha=0$.
- **leading** uses the coefficient $t=2/(3x^2)$ from the leading term $u_0$ in the logarithmic vacuum equation.
- **fitted** minimizes the Rayleigh quotient $E=\langle z_\alpha,h_Jz_\alpha\rangle$ numerically. We use SciPy's `expm_multiply` and bracket a stationary minimum using $E'=2\langle B_Jz_\alpha,(h_J-E)z_\alpha\rangle$. We check its energy against both baselines. This is a one-parameter fit without a global optimality guarantee.
- **ritz** is the numerical ground state of $h_J$ from sparse diagonalization, evaluated only after the fit. Its alpha field is blank.

## The contribution from omitted spins

The projected residual is $r_J=\|(h_J-E)z\|$. The same vector embedded by zero extension in the full cube has

$$
r_{\rm full}^2=\|(h-E)z\|^2
=r_J^2+\underbrace{x^{-2}\|(P_{J+1/2}-P_J)Bz\|^2}_{\text{leakage}^2}.
$$

The electric term is diagonal. A single fundamental loop changes a touched link's spin by $\pm 1/2$. One extra half-spin shell therefore captures the entire outgoing component for this finite-support state. The equality is exact and the CSV evaluates it numerically. The leakage measures the norm of an energy residual, not a probability. This full residual concerns the finite-support trial, which differs from the unprojected exponential.

## What the numbers show

At $J=3/2$, $x=0.5$, the projected gap is 3.30360 in lattice units. The high fidelity of the fitted state coexists with an outgoing residual four times its projected residual.

| Trial | $\alpha$ | $E-E_{0,J}$ | Fidelity at $J$ | $r_J$ | Leakage | $r_{\rm full}$ |
|---|---:|---:|---:|---:|---:|---:|
| Electric | 0 | 12.90310 | 0.005878 | 4.89898 | 0 | 4.89898 |
| Leading | 2.66667 | 0.36617 | 0.916982 | 1.26964 | 2.93466 | 3.19753 |
| Fitted | 1.26587 | 0.06761 | 0.984929 | 0.57445 | 2.35578 | 2.42481 |
| Ritz | — | ≈ 0 | 1 | ≈ 0 | 2.21102 | 2.21102 |

The fit lowers energy and both residuals relative to both baselines at all 18 sampled points. Fidelity is the squared overlap with the numerical ground state at the **same** cutoff. At $x=2$, $J=1$ and $3/2$, the fitted fidelity decreases by about $1$–$2\times10^{-6}$ relative to the leading trial. Energy minimization need not maximize fidelity. At $x=10$ the change is negligible. At $x=0.5$ increasing $J$ from $1/2$ to $3/2$ decreases fitted leakage from 4.4830 to 2.3558 while the fitted fidelity falls from 0.99819 to 0.98493.

The eigenvalues and gap in the CSV belong to $h_J$. The numerical residuals do not certify the gap or establish a uniform estimate on the residual drift in the logarithmic vacuum equation. A proof based on a split vacuum would still need control of the weighted reference operator, volume dependence and the physical limit.

## Reproduction

From the project root, run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python split/reference.py
python -m unittest discover -s split -v
```

To run a small example without replacing the supplied CSV, use `python split/reference.py --cutoffs 1 --x 0.5 1 --output quick.csv`. The cutoff argument uses doubled spins. The bundled scan covers $J=1/2,1,3/2$ and $x=0.5,1,2,4,6,10$. The tests compare a dense matrix exponential, a finite-difference derivative, a direct residual in the enlarged space and the existing cube spectrum. Tiny negative values of `error_J` in the Ritz rows are floating-point roundoff.
