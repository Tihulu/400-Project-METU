# How much does endpoint error change?

**Exploratory analysis.** We chose to examine continuous errors after seeing partial success counts. This comparison uses the [320 completed searches](../allocation/runs.csv) in the crossed experiment. The same searches also supply the threshold-based results. No new measurements were made for this calculation.

## What the ratios measure

A hit rate counts endpoints that cross a chosen cutoff. A continuous error also registers changes among runs that remain on the same side of the cutoff. For each run we use the tenth iterate and its distance to the *intended* classical mode,

$$
e=\frac{|z_{10}-z_{\rm target}|}{|z_{\rm target}|},\qquad
z=t_M\omega.
$$

Every endpoint contributes, including any search that approaches a different mode. We use the recorded `rel_error` and check that all errors are finite and strictly positive. A zero would require a separate analysis. No offset or clipping is applied.

Each contrast holds fixed the depolarizing mixing parameter $\lambda$ applied after each CX. All runs use five-qubit majority readout and a simulated independent bit flip probability of 0.01. For the allocation contrast, compare adaptive to uniform within each mode and encoder. For the encoding contrast, compare compact to dense within each mode and allocation rule. The two modes and two levels of the other factor define four strata. Each side has 20 independent runs in each stratum.

For numerator $A$, denominator $B$ and stratum $s$, the reported geometric mean error ratio is

$$
R=\exp\left[\frac14\sum_{s=1}^4
\left(\overline{\log e}_{A,s}-\overline{\log e}_{B,s}\right)\right].
$$

For example, a ratio of 0.8 would mean a 20% lower geometric mean error for the numerator. The change concerns the size of the relative complex error. It gives no direct change in frequency in hertz, lifetime in milliseconds or probability of meeting the original 1% criterion.

## Bootstrap

We drew 20 runs with replacement independently inside each of the eight cells for each contrast. Each of 20,000 replicates preserves the four equal stratum weights. Simulation streams are distinct across cells, even when the displayed run labels coincide. No labels are paired. The intervals use the 2.5th and 97.5th percentiles of the replicate ratios with linear interpolation.

The four PCG64 seeds are 20261216 through 20261219, in file order. Samples within each cell are sorted by run label. Random indices are drawn first for numerator cells and then denominator cells, with mode 220 before 221 and the other factor in the order reported by `other0` and `other1`.

## Results

| CX mixing | Comparison | Geometric mean errors, numerator / denominator | Ratio | 95% bootstrap interval | 220 ratio | 221 ratio |
|---:|---|---:|---:|---:|---:|---:|
| 0 | Adaptive / uniform | 1.003% / 1.433% | 0.700 | 0.585–0.832 | 0.650 | 0.755 |
| 0 | Compact / dense | 1.221% / 1.178% | 1.036 | 0.870–1.236 | 1.087 | 0.988 |
| 0.001 | Adaptive / uniform | 2.497% / 3.166% | 0.789 | 0.655–0.949 | 0.660 | 0.942 |
| 0.001 | Compact / dense | 2.658% / 2.974% | 0.894 | 0.744–1.072 | 0.720 | 1.109 |

With the same total shots, adaptive allocation reduced the geometric mean endpoint error by about 30% at zero CX mixing and 21% at 0.001 mixing for this fixed mix. Both descriptive intervals lie below one. This comparison combines the changes in QR weighting and variance estimation. It cannot establish how much each contributed.

The average conceals a reversal in the 221 searches at 0.001 mixing. For that mode, the adaptive-to-uniform ratio was 1.222 with the dense circuit and 0.726 with the compact circuit. These estimates come from 20 runs per side. The difference warrants a separate replication before drawing conclusions about an interaction.

Both marginal compact-to-dense intervals include one. At 0.001 mixing the compact circuit gave a lower mean error for 220 and a higher one for 221 after averaging over allocation policies. Fewer CX gates did not ensure smaller endpoint errors for each target.

The [complete table](error_contrasts.csv) contains the geometric means on the original fractional scale, both mode-specific ratios and all four stratum ratios for each comparison. The two contrasts at a given noise level use the same runs, so their sampling errors can be correlated.

## Limits

These are descriptive pointwise intervals for run-to-run simulation variation in a fixed, equally weighted mix. They do not account for the choice to examine this endpoint after inspecting other outcomes, multiple comparisons, different target populations or uncertainty in an instrument's noise model. Twenty searches per cell provide limited information about rare failures. A geometric mean reduces the influence of large absolute misses but remains sensitive to very small errors. The contrast between encoders changes the complete sequence of noisy gates. It cannot isolate the effect of removing a particular CX. The separate geometry control and all earlier campaigns are excluded.

## Reproduce

From the directory containing `adaptive_search.py`, use the study environment.

```bash
python gates/error_contrasts.py
python -m unittest discover -s tests -p test_error_contrasts.py
```

The test reconstructs the estimates using geometric means and checks the bootstrap endpoints by multiplying independently resampled errors. A synthetic case detects accidental pairing of repeated seed labels.
