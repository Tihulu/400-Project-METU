# Gate noise in a fixed Kerr readout

[Full searches under gate noise](../GATE_RUNS.md) · [First-step resolution](PROBES.md) · [Export successive batches](HANDOFF.md)

If a majority vote suppresses readout errors, can it still separate a fitted mode from a nearby frequency when the circuit itself introduces errors? The study below uses a density matrix for twelve fixed circuits. It draws no shots, performs no optimization and contributes no measurements to any search campaign.

## What was compared

At spin 0.68, each mode has three parameter points. The `start` point uses the actual search initialization. The `fit` point uses the matched-start two-qubit Statevector BFGS result in [baseline.csv](../experiments/baseline.csv). At `detuned` we raise the real frequency of that fit by 5%, holding the decay rate fixed. The state is the classically computed right singular vector of the detuned matrix with the smallest singular value. This gives the competing frequency its lowest attainable residual. These fixed reference states never enter the sampled optimization decisions.

[The manifest](circuits.csv) lists every circuit, its frequency coordinates, angles and compilation statistics. The three-qubit circuit measures qubit 2. The five-qubit circuit applies CX from 2 to 3 and then 2 to 4, with both targets initially zero, and takes the majority of the three computational-basis measurements. The two extra bits encode the same logical outcome. They provide no extra independent samples of the underlying state. This is a form of [active readout mitigation](https://doi.org/10.1103/PhysRevA.105.012419).

We used Qiskit 2.2.3 and Aer 0.17.2 with unrestricted connectivity, optimization level 1, seed 19 and the basis RZ, SX, X, CX. Including measurement, the compiled depths were 109 in both cases. The CX count increased from 24 to 26. These numbers depend on the decomposition and available parallelism.

## Channel and diagnostic

After every CX, including both extra gates in the vote circuit, we apply the [Aer depolarizing channel](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.noise.depolarizing_error.html) on the participating pair $A,B$. With wire order understood, its extension to the whole state is

$$
\mathcal D_{AB,\lambda}(\rho)=(1-\lambda)\rho+
  \lambda\frac{I_{AB}}4\otimes\operatorname{Tr}_{AB}\rho.
$$

We set $\lambda$ to 0, 0.001 or 0.005. This parameter specifies how strongly the channel replaces the pair by the maximally mixed state. It is not a measured hardware error rate. Single-qubit operations are ideal. We excluded idle noise, coherent offsets, leakage, drift, crosstalk and routing.

We obtain the full distribution of measured bits before readout using the [density-matrix simulator](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.AerSimulator.html). We then sum analytically over independent symmetric bit flips with $e=0$ or $0.01$ and over the bit strings decoded as zero. For perfect gates, a vote has effective flip probability $3e^2-2e^3$. Faults in the fanout circuit can correlate its three output bits, so the complete noisy distribution matters. Very small numerical round-off in a probability near zero is clipped to the physical range.

[stress.csv](stress.csv) reports the resulting probabilities `p_start`, `p_fit` and `p_detuned`, and the difference `gap`. The last column is the difference in units of its expected sampling standard deviation for independent batches of $S=9{,}216$ shots **per point**.

$$
\Delta=p_{\rm detuned}-p_{\rm fit},\qquad
Z_S=\frac{\Delta}{\sqrt{[p_{\rm detuned}(1-p_{\rm detuned})+
                           p_{\rm fit}(1-p_{\rm fit})]/S}}.
$$

This ratio describes resolution. It gives neither a p-value nor a measured success probability. Rare zero counts may have a strongly asymmetric sampling distribution.

| Per-bit readout flip | Depolarization per CX | 220 single | 220 vote | 221 single | 221 vote |
|---|---|---:|---:|---:|---:|
| 0 | 0 | 1.809 | 1.809 | 0.982 | 0.982 |
| 0.01 | 0 | 0.235 | 1.105 | 0.070 | 0.380 |
| 0.01 | 0.001 | 0.204 | 0.284 | 0.060 | 0.084 |
| 0.01 | 0.005 | 0.192 | 0.205 | 0.057 | 0.060 |

At 1% readout flips, voting substantially improves resolution with perfect gates. Much of the gain disappears already at the first positive depolarization setting. For example, the fitted 221 vote reports zero with probability 0.000298 for perfect gates and approximately 0.00988 for $\lambda=0.001$. The raw contrast can increase because the fitted and detuned circuits respond differently to noise. The sampling variance rises enough to make them harder to distinguish. This stress test does not determine the success rate of an optimizer under gate noise.

## Reproduce locally

From the directory containing `replicate.py`, use the study environment and run

```bash
python gates/stress.py
python gates/test_stress.py
```

The tests parse all twelve files in strict OpenQASM 2 mode, compare full unitaries up to global phase, check the measurement maps and independently reproduce the 24 rows by propagating matrix elements and partial traces. The separate decoder tests use synthetic counts solely to verify arithmetic.

## Optional device protocol

The [OpenQASM 2 files](qasm/) are portable logical probes. They contain no credentials, provider calls or device results. The only change for strict [OpenQASM 2 compatibility](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qasm2) is writing SX as its equivalent U3 gate up to global phase.

1. Select the corresponding `start`, `fit` and `detuned` circuits for a mode and readout. Import them with `qiskit.qasm2.load(path, strict=True)`.
2. With authorized access, choose a processor and [compile for its actual target](https://quantum.cloud.ibm.com/docs/en/guides/transpile). Record the physical layout, native two-qubit count, depth, timing and calibration. Keep the system and readout wires matched across variants where possible.
3. Before any submission, check the provider's runtime and cost estimate. For a fixed-point comparison, interleave the probes in randomized order with the same shots per circuit. Preserve the actual job identifiers, UTC timestamps, transpiled circuits, shot counts and raw histograms in a **separate** hardware dataset. Retain the output register mapping.
4. Save a single measured register as a JSON dictionary with one- or three-character binary strings as keys and nonnegative integer counts as values. For a vote, bit strings 000, 001, 010 and 100 decode to zero. Run `python gates/decode.py vote path/to/histogram.json` or replace `vote` with `ancilla`. The script reports the raw fraction, Wilson interval and four times the fraction. Calibration bias and drift are outside the interval.

A device run on these probes would test fixed-circuit readout. Demonstrating a hardware-driven search would require new measurements at each optimizer step.
