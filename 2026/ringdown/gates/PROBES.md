# Can the optimizer resolve its first update?

For the first overtone with majority readout and 1% assignment errors, increasing the per-CX mixing parameter from zero to 0.001 reduces the typical first contrast by less than 1%. Its sampling noise grows by a factor of 4.2. The mean direction is almost unchanged, yet a finite sample has a much harder time resolving it.

These are **offline population calculations** at the common start of the [compiled searches](../gate_search.py). The optimizer only receives sampled counts. This check contributes no shots to the search ledger. The [earlier diagnostic](README.md) compares a fit with a detuned competitor. Here the two sides of each pair are the actual first probes used to make an update.

## A contrast for each direction

The start, QR preconditioner and perturbations are deterministic for each mode. All seeds therefore use the same first 16 circuits for a given mode and readout. We reconstruct them with the same compiler, evolve their density matrices and sum the readout probabilities over all decoded-zero outcomes. The per-CX depolarizing mixture has parameter $\lambda$ and each measured bit flips independently with probability $e$. The [channel definition](README.md) includes faults on the two extra CX gates in the five-qubit circuit.

For direction $i$ let $p_i^+$ and $p_i^-$ denote the two decoded-zero probabilities. Each circuit has a separate batch of $S=9{,}216$ shots in the search. With independent batches the difference of the observed proportions has mean and variance

$$
d_i=p_i^+-p_i^-,\qquad
v_i=\frac{p_i^+(1-p_i^+)+p_i^-(1-p_i^-)}{S}.
$$

[probes.csv](probes.csv) gives these 16 probabilities as `p1_plus`, `p1_minus`, through `p8_minus` for all 24 settings. The compact summaries use

$$
D=\sqrt{\sum_i d_i^2/8},\qquad N=\sqrt{\sum_i v_i/8},\qquad
R=D/N,\qquad c=\frac{d^\mathsf{T}d_0}{\|d\|\,\|d_0\|}.
$$

The four quantities appear as `signal_rms`, `noise_rms`, `snr` and `alignment`. The reference $d_0$ uses ideal gates and ideal readout at the same probes. Multiplication by four converts probability contrasts to cost contrasts and cancels in $R$ and $c$. The ratio compares two root mean squares. It is neither the average of eight separate ratios nor a success probability.

### First probes with 1% assignment errors

| Mode | Per-CX mixing | Single R | Vote R | Vote D | Vote N | Vote c |
|---|---:|---:|---:|---:|---:|---:|
| 220 | 0 | 0.474 | 1.202 | 0.000760 | 0.000632 | 1.00000 |
| 220 | 0.001 | 0.356 | 0.480 | 0.000750 | 0.001561 | 0.99995 |
| 220 | 0.005 | 0.213 | 0.227 | 0.000713 | 0.003138 | 0.99878 |
| 221 | 0 | 0.110 | 0.470 | 0.000167 | 0.000356 | 1.00000 |
| 221 | 0.001 | 0.081 | 0.112 | 0.000166 | 0.001480 | 0.99906 |
| 221 | 0.005 | 0.049 | 0.052 | 0.000163 | 0.003112 | 0.97921 |

Near a null, adding an almost common background to both probabilities leaves their difference nearly unchanged. The two binomial variances add rather than cancel. With ideal gates, majority readout suppresses independent assignment errors. It cannot remove errors already present in the logical bit before the final two CX gates. When $e=0$ and $\lambda>0$, the extra noisy gates actually lower $R$ slightly in all four mode and mixing combinations studied.

## What reaches the frequency coordinates?

Write $L$ for the inverse triangular factor in the [paired update](../optimize.py), $L_f$ for its last two rows and $h_i$ for the corresponding perturbation sizes. Since each objective is four times a proportion, the first proposed frequency change in $(u,v)$ **before step limits** is linear in the measured differences. The matrix and its population mean and covariance are

$$
A=-0.53\, L_f\operatorname{diag}(1/h_i),\qquad
\mu=A d,\qquad \Sigma=A\operatorname{diag}(v_i)A^\mathsf{T}.
$$

The fields `freq_signal`, `freq_noise`, `freq_snr` and `freq_alignment` give $\|\mu\|$, $\sqrt{\operatorname{tr}\Sigma}$, their ratio and the cosine between $\mu$ and $A d_0$. These use dimensionless frequency coordinates. At $\lambda=0.005$ with 1% readout errors, the 221 vote has contrast cosine 0.9792. Projecting through $A$ gives a spectral cosine of 0.8937, a rotation of 26.7 degrees from its ideal direction. For 220 the spectral cosine remains 0.9991. Thus the preconditioner can make a change of direction more visible in the overtone's spectral coordinates.

These noiseless means and propagated variances describe the linear proposal. The actual optimizer limits the joint state and frequency step, then updates its local frame. Taking an expectation and applying those limits need not commute. Later iterates differ across seeds. The calculation does not predict terminal success or identify a unique cause of a failed trajectory.

## Reproduction

From the directory containing `gate_search.py`, use the study environment.

```bash
python gates/probes.py
python tests/test_probes.py
```

The tests check the clean probabilities against the direct squared residual, recompute one probe per noisy setting using an explicit partial trace and reconstruct the linear map from infinitesimal inputs to the actual paired update. They also verify every summary from the 16 stored probabilities.
