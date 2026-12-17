# Reproducibility and statistical checks

This supplement audits the archived Kerr–Newman runs used in *Spectral Resolution and State Overlap as Barriers to Quantum Advantage in Black Hole Quasinormal Mode Computations*. The tests ran on a separate copy of the input archive. Neither the copy nor the original received new measurement records. Replaying a seed provides a consistency check and contributes no new statistical evidence.

## Reproduce the checks

Use the extracted release with `crosscheck/` beside `verify_results.py`. The two Python commands below check the stored data, then regenerate every simulated count in memory. The last two commands run the original unit tests.

```sh
python -m pip install -r crosscheck/requirements.txt
python verify_results.py
OPENBLAS_NUM_THREADS=1 python verify_results.py --resample
(cd crosscheck && OPENBLAS_NUM_THREADS=1 python validate.py)
(cd crosscheck/modal && OPENBLAS_NUM_THREADS=1 python test_modal.py)
```

All 82 checksums passed. Eight main tests and five modal tests passed. The original tests replay every search decision, compare matrix constructions and simulate the gates in 12 illustrative OpenQASM circuits. Those circuits represent individual initial radial probes. Their gate probabilities agree with the analytical simulator to within $8\times10^{-14}$ in the stored table. The timing benchmark and the high-precision reference calculations are separate experiments. Instructions to recompute them appear in [REPRODUCE.md](crosscheck/REPRODUCE.md).

## Counts, resources and scores

| Sample | Searches | Probes | Simulated shots | Clicks | Modelled logical CNOTs |
|---|---:|---:|---:|---:|---:|
| Exploratory | 1,728 | 172,800 | 11,059,200 | 5,174,925 | 813,135,421,440 |
| Transfer | 1,152 | 115,200 | 7,372,800 | 4,011,052 | 518,731,038,720 |

The full replay matched all 288,000 aggregate click counts, final complex coordinates and logical gate totals using the original simulator and seed construction. It does not independently validate the equations. Every probe uses 64 Bernoulli draws represented by one binomial variate. Every degree-$d$ filter costs $112d+6(d-1)$ logical CNOTs per shot under this encoding. The simulator evaluates the polynomial response numerically. Its CPU work differs from the estimated logical circuit cost. Different numerical libraries can change a probability near a sampling boundary and alter a later search path.

The scoring check independently computes both complex relative errors against the stored 64-node references. A hit requires both errors to satisfy the tolerance and the recovered frequency to be at least as close to the intended reference as to its competitor. No transfer search was closer to the competing family. Exploratory runs included 46 such outcomes, with 20 each for the unshortened scaled and integrated methods, five for shortened scaling and one for the nodal method. This nearest-reference test cannot rule out every other physical mode.

## Fixed-grid uncertainty

Each transfer policy uses 48 streams in each of 12 cells, one per spin and branch combination. The numerical seed label repeats across methods, but the arm identifier changes in the generator input. The analysis treats the streams as independent and the grid as fixed. Each trajectory contributes one binary outcome per threshold. The 6,400 individual shots within it cannot serve as independent repetitions of the search.

The table reports the branch-specific policy minus the nodal policy in percentage points. The normal intervals reproduce the original analysis. The last column gives a conservative sensitivity check that accounts for all six contrasts listed here.

| Branch | Tolerance | Nodal | Branch-specific | Change | Approx. 95% | Simultaneous ≥95% |
|---|---:|---:|---:|---:|---:|---:|
| Pooled | 1% | 524/576 | 536/576 | +2.08 | [−1.00, +5.17] | [−7.67, +11.84] |
| Pooled | 0.1% | 74/576 | 142/576 | +11.81 | [+7.38, +16.23] | [+2.05, +21.56] |
| Gravity | 1% | 269/288 | 254/288 | −5.21 | [−9.91, −0.51] | [−19.00, +8.59] |
| Gravity | 0.1% | 32/288 | 48/288 | +5.56 | [−0.07, +11.19] | [−8.24, +19.35] |
| Electromagnetic | 1% | 255/288 | 282/288 | +9.38 | [+5.37, +13.38] | [−4.42, +23.17] |
| Electromagnetic | 0.1% | 42/288 | 94/288 | +18.06 | [+11.22, +24.89] | [+4.26, +31.85] |

For $J$ equally weighted cells, write $s^2_{pc}$ for the sample variance of a binary hit in policy $p$, cell $c$. The normal half-width in probability units is

$$
h_{\mathrm{normal}}=\frac{1.96}{J}\sqrt{\sum_{p,c}\frac{s^2_{pc}}{48}}.
$$

This approximation assigns zero sample variance to a cell with 48 successes. A second calculation avoids that limitation. Write the difference as a sum of $2N$ independent signed hits, each with range width $1/N$, where $N=48J$ is the count per policy. [Hoeffding's inequality](https://doi.org/10.1080/01621459.1963.10500830) gives

$$
\Pr(|\widehat\Delta-\Delta|>h)\le 2\exp(-Nh^2).
$$

A union bound over six comparisons gives $h=\sqrt{\log(240)/N}$ at a family error probability of at most 0.05. This argument allows dependence between the two tolerances and between pooled and branch results. Only the six displayed transfer contrasts enter this calculation. It cannot cover arbitrary additional comparisons or generalization to other spins, charges, equations or hardware.

Both calculations leave the pooled 1% change uncertain. The strict improvement survives the conservative check on this grid. The 31.82% reduction in mean logical CNOTs depends on equally weighting both branches. All the savings come from the gravity schedule, where the observed 1% success count falls.

## Reading the spectral comparison

At radial size 256, the scaled representation first reaches a signed contrast of 0.10 at tested degree 127 in all six gravity cases and 1,023 in all six electromagnetic cases. Their pooled median, 575, is an arithmetic midpoint absent from the scan. The nodal method first passes at 4,194,303 in eight cases and 8,388,607 in four. These are first crossings among tested degrees at two known frequencies. The scan does not locate a root or certify a minimum degree.

The nodal conditional CNOT floor of $5.89\times10^{11}$ is the median of twelve separately evaluated bounds. Taking a nonlinear bound at the median singular value produces a different number. Neither quantity measures search time or establishes quantum advantage.
