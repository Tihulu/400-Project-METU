# Which part of the shot allocation reduces local variance?

The adaptive policy combines two pieces of information. The QR factor and perturbation radii predict how strongly a measured difference will move the proposed state or frequency. The previous probe counts estimate how noisy the next difference might be. To separate them, we estimate sampling variance under three shot schedules **at the same points** on each adaptive path.

## Scope of the comparison

The audit uses only the 160 adaptive searches in the crossed experiment. Within each encoder, mode and CX noise setting there are 20 seeds. The first step always has equal shots and is excluded. Steps 2–10 give 180 updates per setting and 1,440 overall. A step contributes 16 new probe histograms. Its separate monitor never enters the audit. Each sign receives 73,728 shots across eight directions. Plus and minus have the same size within each pair.

1. **Adaptive** uses the actual allocation from the recorded search. It depends on current geometry and the previous step's smoothed variance estimates.
2. **Geometry only** holds all eight variance weights equal. It retains the current QR geometry, a floor of 2,304 shots per sign in each direction and the same largest-remainder rounding as the adaptive rule.
3. **Uniform** assigns 9,216 shots per sign to each direction.

All three schedules are known before observing the current outcomes. We do not choose a comparison schedule by fitting those outcomes. The uniform and geometry-only values below are estimates evaluated along the adaptive paths. No additional optimization or sampling takes place.

## Quantity estimated

Index the second through tenth update by $i=1,\ldots,9$. Let $L_{ij}$ be column $j$ of the local inverse QR factor and $h_{ij}$ the corresponding probe radius. Let $D_i$ divide the six state components and two spectral components by their respective step caps. Define

$$
g_i=\frac{0.53}{1+0.38i},\quad
D_i=\operatorname{diag}\left(\frac{1+0.25i}{0.095}I_6,
                                   \frac{1+0.29i}{0.014}I_2\right),\quad
a_{ij}=\left\|D_i L_{ij}/h_{ij}\right\|_2^2.
$$

Before the step limit and state normalization, the scaled proposal is a linear combination of the measured probability differences. The factor of four in the cost cancels the factor of four in the paired finite difference. With conditional decoded-zero probabilities $p_{ij}^{+}$ and $p_{ij}^{-}$, define

$$
v_{ij}=p_{ij}^{+}(1-p_{ij}^{+})+p_{ij}^{-}(1-p_{ij}^{-}).
$$

For independent shots and batches, the conditional covariance trace of that scaled proposal under schedule $b$ is

$$
V_i^{(b)}=g_i^2\sum_{j=1}^8\frac{a_{ij}v_{ij}}{S_{ij}^{(b)}}.
$$

Without a floor and ignoring integer rounding, minimizing the sum at fixed budget gives $S_{ij}\propto\sqrt{a_{ij}v_{ij}}$ by a Lagrange multiplier. The implemented policy reserves the floor first and distributes the remaining shots with lagged estimates of these weights. The geometry-only rule uses $\sqrt{a_{ij}}$ on the same remainder.

The audit estimates each current variance from the fresh decoded counts $k_{ij}^{+},k_{ij}^{-}$, with **actual** per-sign sample size $n=S_{ij}^{(\mathrm{adaptive})}$ in both terms,

$$
\widehat v_{ij}=\sum_{s\in\{+,-\}}
\frac{k_{ij}^s(n-k_{ij}^s)}{n(n-1)}.
$$

For $k\sim\operatorname{Binomial}(n,p)$, $E[k(n-k)]=n(n-1)p(1-p)$. Consequently this estimate is conditionally unbiased for $v_{ij}$ given the chosen queries and sample sizes. Its denominator always uses the observed batch size. Only the division by $S_{ij}^{(b)}$ in the trace changes across comparison schedules. Each resulting trace estimate is conditionally unbiased under the assumed shot model. Ratios of random sums need not be unbiased.

## Reading the summary

[variance_audit.csv](variance_audit.csv) sums trace estimates across the 180 updates of each setting, including the squared gain. A ratio below one favors the numerator on this local metric. High-variance steps receive more weight than they would in an average of per-step ratios. For each of 10,000 bootstrap replicates, all nine steps of each selected run are resampled together. The same 20 resampled run indices are used in each numerator and denominator. Suffixes `_low` and `_high` denote the 2.5th and 97.5th percentiles. They are descriptive, unadjusted intervals based on only 20 independent paths per setting.

For schedules $A$ and $B$, the fraction of a step's probe budget that would have to move between directions is the total variation distance

$$
\operatorname{TV}_i(A,B)=
\frac{\sum_{j=1}^{8}|S_{ij}^{(A)}-S_{ij}^{(B)}|}{2\times73{,}728}.
$$

The columns `mean_tv` and `mean_tv_uniform` average this distance over the 180 updates for adaptive versus geometry only and adaptive versus uniform, respectively. They exclude monitor shots.

## Findings at the visited points

With 1% readout errors, the adaptive schedule reduced the estimated variance trace by 55.8–65.6% relative to equal shot counts at the same probe locations. Accounting for geometry alone gave a slightly larger reduction in each setting. Adding lagged count information raised the trace by 0.11–2.51% relative to geometry alone.

| Encoder | Mode | CX mixing | Adaptive / uniform | Geometry / uniform | Adaptive / geometry [95% interval] | Budget moved vs geometry |
|---|---:|---:|---:|---:|---:|---:|
| Dense | 220 | 0 | 0.4423 | 0.4352 | 1.01634 [1.01404, 1.01929] | 3.17% |
| Dense | 220 | 0.001 | 0.4209 | 0.4202 | 1.00151 [1.00108, 1.00194] | 0.74% |
| Dense | 221 | 0 | 0.3558 | 0.3482 | 1.02172 [1.01877, 1.02487] | 3.04% |
| Dense | 221 | 0.001 | 0.3442 | 0.3439 | 1.00106 [1.00073, 1.00140] | 0.65% |
| Compact | 220 | 0 | 0.4388 | 0.4313 | 1.01729 [1.01485, 1.01990] | 3.21% |
| Compact | 220 | 0.001 | 0.4190 | 0.4180 | 1.00245 [1.00196, 1.00297] | 0.95% |
| Compact | 221 | 0 | 0.3584 | 0.3497 | 1.02510 [1.02220, 1.02833] | 3.30% |
| Compact | 221 | 0.001 | 0.3458 | 0.3451 | 1.00201 [1.00160, 1.00246] | 0.83% |

With CX mixing of 0.001, turning on the lagged variance factor moved an average of only 0.65–0.95% of the probe shots between directions. The complete adaptive policy shifted 39.6–49.2% compared with equal shots. The large redistribution chiefly reflects the QR column sizes and probe radii. On these trajectories the previous counts supplied little additional leverage. The audit cannot determine how much of that result comes from stale estimates, uncertainty in estimating rare probabilities, or the choice of floor.

## Limits

The state and frequency components are scaled by the optimizer's own caps. This choice measures variability in units relevant to the clipping operation. It does not measure frequency error in Hz. Correlated errors, gate-induced bias, nonlinear clipping, optimization progress and future changes of trajectory lie outside the variance calculation. A different allocation could lead to different next states. A separate [exploratory control](../geometry_control.py) runs 40 fresh, full searches of the geometry-only rule for the compact circuit at $\lambda=0.001$ and $e=0.01$. Those searches address endpoints at one setting, and their measurements are excluded here. Even the geometry-only policy depends indirectly on earlier counts, because they determine which state and frequency are visited.

## Reproduction

From the study directory with its pinned Python environment, after generating the allocation archive, run

```bash
python gates/variance_audit.py
python tests/test_variance_audit.py
```

[The audit](variance_audit.py) reads only the adaptive path coordinates and decoded probe counts from [history.csv](../allocation/history.csv) and [counts.csv.xz](../allocation/counts.csv.xz). The tests cover the finite-binomial correction, covariance scaling, constant variance weights, run-level resampling and regeneration of the eight rows. The only random numbers in this offline analysis are the bootstrap draws.
