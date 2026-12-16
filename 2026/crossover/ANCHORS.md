# Finite-shot checks of the compiled circuits

We ran 20 fixed circuits with **65,536 simulated shots each**, for a total of **1,310,720 shots**. The test asks whether the flag statistic on one specified input is consistent with the residual of the classical matrix. The jobs used Qiskit Aer 0.17.2 in single-threaded statevector mode with final measurements and no noise model. They were independent of the frequency searches. No device, optimizer or feedback loop was involved.

## From input to counts

At each of the two start points $z=0.50-0.08i$ (220) and $z=0.50-0.24i$ (221), we built the row-normalized $d\times d$ matrix $T$ at spin 0.68, last radial index 192 and angular cutoff 12. For $q=2,\ldots,6$, $d=2^q$. One Hadamard per system qubit prepares

$$
|\psi\rangle=d^{-1/2}\sum_{j=0}^{d-1}|j\rangle.
$$

We then append the separately compiled encoder. The [dense SVD readout](DENSE.md) has one flag and counts outcome 0. The [tridiagonal encoder](sparse_encoder.py) has two flag wires and counts only 00. This joint event is a single Bernoulli outcome per shot. Both encoders predict

$$
p=\frac14\langle\psi|T^\dagger T|\psi\rangle,\qquad
k\sim\mathrm{Binomial}(S,p),\qquad \widehat p=k/S.
$$

The reference probability is evaluated after sampling. The full histograms, seeds, compiler counts and probabilities are in [anchors.csv](data/anchors.csv). Fields `c0,c1` apply to the dense circuit, and `c00,c01,c10,c11` to the sparse circuit. Empty fields denote inapplicable bins. For the latter the printed bit order is high flag then low flag. The columns `cx` and `depth` describe the encoder alone, before appending the preparation and measurements.

## What was observed

Each row below represents two independent circuits. The columns on the right give counts out of 65,536 shots.

| Target | System qubits | Predicted probability | Dense 0 | Sparse 00 |
|---|---:|---:|---:|---:|
| 220 | 2 | 0.211326 | 13,899 | 13,595 |
| 220 | 3 | 0.096298 | 6,256 | 6,237 |
| 220 | 4 | 0.046432 | 2,995 | 2,988 |
| 220 | 5 | 0.022923 | 1,518 | 1,509 |
| 220 | 6 | 0.011409 | 769 | 714 |
| 221 | 2 | 0.235784 | 15,538 | 15,560 |
| 221 | 3 | 0.103557 | 6,935 | 6,735 |
| 221 | 4 | 0.050000 | 3,258 | 3,363 |
| 221 | 5 | 0.024724 | 1,603 | 1,657 |
| 221 | 6 | 0.012313 | 806 | 801 |

The reference probability lay inside 19 of the 20 individual 95% Wilson intervals. The exception was the sparse 220 circuit at $q=2$. Its measured fraction was 0.207443 with interval [0.204356, 0.210565], while the prediction was 0.211326. The standardized residual was −2.435, the largest absolute value observed. The interval is pointwise. One miss among twenty measurements is plausible under binomial sampling.

For $a=\Phi^{-1}(0.975)$, the CSV reports the bounds `low` and `high` and the standardized residual $Z$ as

$$
\frac{\widehat p+a^2/(2S)\ \pm\ a\sqrt{\widehat p(1-\widehat p)/S+a^2/(4S^2)}}{1+a^2/S},
\qquad
Z=\frac{\widehat p-p}{\sqrt{p(1-p)/S}}.
$$

These checks probe one input per matrix. They cannot certify the full block, measure frequency accuracy or establish noise tolerance. In particular, the decline in $p$ with $q$ describes this particular equal-amplitude state. It is not a scaling law for optimized states. The separate algebraic tests examine the encoders on all logical input columns.

## Reproduce

```bash
python sample_anchors.py
python -m unittest discover -s tests -p test_anchors.py
```

The test reconstructs $p$ from the three recurrence bands, checks the register mapping and evolves each measured circuit without its final measurements. It also recomputes the Wilson intervals and applies a deliberately loose two-sided exact binomial check at $10^{-8}$ per row to catch gross mistakes. Passing that check is no substitute for the deterministic circuit identities. The sampling script keeps every histogram, including the interval miss.
