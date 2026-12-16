# How many more samples resolve the first update?

In the [compiled searches](../GATE_RUNS.md), each circuit used 9,216 shots. The [first-probe model](PROBES.md) suggests why a majority vote may lose resolution as gates become noisy. We tested the model with extra simulated measurements at the **first 16 probes only**. This supplementary experiment changes the measurement budget deliberately. It cannot establish an endpoint success rate.

## Design

We kept the five-qubit vote, 1% independent assignment error per measured bit and the same two starts. Within each mode we compared the original first probes at zero CX mixing and at $\lambda=0.001$, both at 9,216 shots, with another set of 20 independent draws at $\lambda=0.001$ and a larger budget. The controls reuse counts from the full experiment. The additional Aer jobs use new labels 601–620 and disjoint seed blocks starting at 2,100,000,000.

Let $d_i=p_i^+-p_i^-$ denote the change in decoded-zero probability along probe direction $i$ and $D$ its root mean square across the eight directions. Independent binomial sampling gives

$$
N^2(S)=\frac1{8S}\sum_{i=1}^{8}\left[p_i^+(1-p_i^+)+p_i^-(1-p_i^-)\right],\qquad R(S)=\frac{D}{N(S)}.
$$

At fixed probabilities, $R$ scales as $\sqrt S$. For each mode, we chose the integer nearest to

$$
S_{\mathrm{match}}=9{,}216\left(\frac{R_{\lambda=0}(9{,}216)}{R_{\lambda=0.001}(9{,}216)}\right)^2.
$$

This calibration uses exact simulated probabilities from the **known noise model**. It is an exploratory design calculation. None of these probabilities set the shot count or direction of the 480 full searches. In the follow-up they set the budget alone. The sampled counts determine each one-step update. On a device the probabilities would need to be estimated and the associated cost included.

## What was measured?

For each cell, we computed the empirical root mean square error of the eight measured contrasts across the 20 trials, relative to their own noisy population means. We also computed the cosine between each measured eight-component contrast and its **zero-gate-noise mean** with the same readout flips. A positive cosine indicates agreement in direction. Its median and interquartile range describe the 20 trials. This is measured in probe space, before QR rescaling and limits on the proposed step.

$$
E=\sqrt{\frac1{20\cdot8}\sum_{s=1}^{20}\sum_{i=1}^{8}
  (\widehat d_{si}-d_{\lambda i})^2},\qquad
c_s=\frac{\widehat d_s^\mathsf{T}d_0}{\|\widehat d_s\|\,\|d_0\|}.
$$

| Mode | CX mixing λ | Shots per probe | Expected N | Measured E | Expected R | Median cosine [IQR] |
|---|---:|---:|---:|---:|---:|---:|
| 220 | 0 | 9,216 | 0.000632 | 0.000650 | 1.202 | 0.750 [0.649, 0.809] |
| 220 | 0.001 | 9,216 | 0.001561 | 0.001605 | 0.480 | 0.542 [0.339, 0.782] |
| 220 | 0.001 | 57,693 | 0.000624 | 0.000610 | 1.202 | 0.793 [0.716, 0.823] |
| 221 | 0 | 9,216 | 0.000356 | 0.000355 | 0.470 | 0.428 [0.339, 0.591] |
| 221 | 0.001 | 9,216 | 0.001480 | 0.001339 | 0.112 | 0.111 [-0.134, 0.279] |
| 221 | 0.001 | 161,872 | 0.000353 | 0.000383 | 0.470 | 0.475 [0.267, 0.534] |

At fixed gate noise, the measured error fell from 0.001605 to 0.000610 for the fundamental and from 0.001339 to 0.000383 for the overtone. The corresponding medians of the directional cosine rose from 0.542 to 0.793 and from 0.111 to 0.475. The larger-budget errors were close to the ideal-gate control values of 0.000650 and 0.000355. Reaching this scale cost 6.26 times as many shots per probe for 220 and 17.56 times as many for 221. These are exploratory comparisons of independent samples of size 20.

A higher shot count reduces sampling fluctuations. It leaves systematic changes to the expected contrast, the conditional state and the later search path unresolved. The calibration applies to this initial state and this particular noise model. We did not run ten-step searches at the larger budgets.

## Ledger and replay

The supplement adds **640 sampled circuits and 70,260,800 simulated shots**, from $20\times16\times(57{,}693+161{,}872)$. It adds no full searches. No monitor, repeated control or hardware job is included.

* [Model inputs](probes.csv) contain all theoretical first-probe probabilities.
* [New histograms](budget_counts.csv) retain the eight bit bins, parameter values, seeds, compiler resources and costs of all fresh evaluations.
* [One-step records](budget_trials.csv) include both the reused and fresh batches. [Aggregate table](budget.csv) shows their separate measurement costs.
* [Script](budget.py) runs the supplemental sampling and then scores it against the earlier controls. [Tests](../tests/test_budget.py) independently verify the shot formula, all histograms, updates and summary columns.

From the study root, in a working copy with the full search archive present, use the following commands. Skip the first command to reuse the archived counts.

```bash
python gates/budget.py sample
python gates/budget.py evaluate
python -m unittest discover -s tests -p test_budget.py -v
```
