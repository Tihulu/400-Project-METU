# Continuing a QR search with external measurements

[roundtrip.py](roundtrip.py) exchanges local files with an operator who has a source of raw bit counts. It makes no network requests and contains no credentials, submission code or backend selection. The published searches used simulators. The existence of these files gives no evidence that a physical processor ran the circuits.

## 1. Export one batch

Run from the study directory with the study's Python environment. Choose mode `220` or `221`, and readout `ancilla` (three qubits) or `vote` (five). Each command writes to a **new directory outside the study tree**. These example paths use a separate sibling folder.

```bash
python gates/roundtrip.py start --mode 220 --readout ancilla ../qr-example/01-probe
```

The defaults are `--encoding dense --allocation uniform`. The five-qubit vote also supports the compact encoder and adaptive allocation, independently or together. For example, start a separate compact, adaptive run with

```bash
python gates/roundtrip.py start --mode 221 --readout vote --encoding compact --allocation adaptive ../qr-compact/01-probe
```

All subsequent commands infer these settings from the packet. Use its own directory and response in each `advance` call. The three-qubit option retains the original dense, uniform protocol.

The first batch contains 16 OpenQASM 2 circuits in the order $+1,-1,\ldots,+8,-8$ for the eight local search directions. These are perturbations about the prescribed starting point. The twelve [fixed-point examples](qasm/) play no role here.

* `manifest.json` lists the batch identifier, mode, readout, encoder, allocation, center, individual probe parameters, filenames, requested shots, SHA-256 digests, depth and CX counts. Here $z=u-iv$ and $(a,b,c,p,q,r)$ are the six circuit angles in radians.
* `template.json` binds a response to this manifest. Copy the file to `../qr-example/01-probe-counts.json`. Replace each null with the histogram for the corresponding filename. Preserve the hash string and all filenames.

The code uses the [fixed-circuit exporter](stress.py) with the same logical compilation settings. The [compact encoder](../compact.py) uses a classical singular value decomposition and omits the final system rotation. This preserves the ideal flag probability because the discarded rotation preserves norms. The resulting block differs from the original matrix. Gate noise can affect the two encoders differently. The classical decomposition already gives the minimum at each trial frequency, so the procedure demonstrates no quantum advantage. Only counts enter the QR differences. The logical compilation assumes unrestricted connectivity, optimization level 1, seed 19 and the basis RZ, SX, X and CX. The exported U3 spelling of SX differs by a global phase. A native device compiler can change depth, routing and noise. Record the actual target, physical layout, calibration time, native gates, job identifiers, execution order and measured register mapping separately. Keep every packet and response. Hashes detect accidental file mismatches but do not authenticate the backend or prove that a shot was taken.

## 2. Supply counts

Use the exact **`shots` in each entry of `manifest.json` → `circuits`**. The command also prints the count beside each filename. The uniform policy, the first adaptive batch and every monitor require 9,216 shots per circuit. For mixed sizes the batch-level `shots_per_circuit` is null. A backend that requires one size per job can group files by size. Reassemble results by the original filenames, including the final digits. A correct batch total cannot compensate for a wrong count on a single circuit. Older packets with no per-file field use 9,216 shots throughout.

The [adaptive policy](../adaptive_search.py) divides 73,728 shots per sign among eight directions, with the same count for both signs of a direction. The floor is 2,304 shots per sign and direction. A smoothed estimate $(k+0.5)/(S+1)$ from the preceding probe pair enters the predicted variance of the next update, together with the current scaled QR directions. Remaining shots follow those weights with largest-remainder rounding. The packet carries the preceding probe counts and sizes in `prior_probes` through the monitor. Neither the monitor outcome nor any simulated noise rate enters the allocation.

The top-level JSON object has exactly two fields, `manifest_sha256` and `counts`. The latter maps every listed filename to its own JSON object. The following two lines illustrate the format of a **single value** inside `counts`. They use synthetic integers to illustrate syntax only.

```json
{"0": 12, "1": 9204}
```

```json
{"000": 8, "001": 1, "010": 2, "011": 90, "100": 1, "101": 83, "110": 90, "111": 8941}
```

Use the first format for `ancilla` and the second for `vote`. Return one binary register of width one or three, with leading zeros. Unobserved bins can be omitted. The one-bit register measures qubit 2. For the vote, the string order is $c_2c_1c_0$ from qubits 4, 3 and 2. The majority-zero bins are 000, 001, 010 and 100. These bits represent one outcome per shot. Feed back integer histograms before any mitigation. Probabilities, negative values, duplicate keys, partial batches and incorrect shot totals are rejected.

## 3. Apply the counted update and monitor it

```bash
python gates/roundtrip.py advance ../qr-example/01-probe ../qr-example/01-probe-counts.json ../qr-example/01-monitor
```

Only after all 16 histograms pass validation does the search move. The output shows the updated center and contains a single monitor circuit. The successor's `previous.json` retains the response and each decoded count, observed fraction, Wilson interval and raw cost. Each Wilson interval describes sampling uncertainty for one binomial fraction under independent shots. It omits hardware drift, gate errors, correlated noise and optimization uncertainty.

Copy the monitor's template to `../qr-example/01-monitor-counts.json`, fill in its own histogram and continue.

```bash
python gates/roundtrip.py advance ../qr-example/01-monitor ../qr-example/01-monitor-counts.json ../qr-example/02-probe
```

The monitor never selects a state. The second probe batch uses exactly the center determined by the first 16 counts. Alternate the two commands through step 10, using a fresh destination every time. After the tenth monitor, `final.json` contains the last iterate, monitor summary and scheduled total of 170 circuits and 1,566,720 shots. That total assumes the entire sequence was run once, without resubmissions. Keep the 20 predecessor packets for audit. The utility does not score against known frequencies or identify the nearest overtone.

## Update rule and scope

At spin 0.68, [optimize.py](../optimize.py) starts at $0.50-0.08i$ for 220 or $0.50-0.24i$ for 221. The first three recurrence equations initialize the state. At each step the classical routine `paired` forms a local real Jacobian of the residual, factors it by QR and uses the pseudoinverse $L$ of the triangular factor to scale the eight directions. This preconditioning uses the model. It does not evaluate an exact cost or determine the correct mode.

For each circuit with its assigned size $S$, the measured input is $\widehat C=4k/S$. For step index $j=0,\ldots,9$, the classical update before clipping and state normalization is

$$
d=-\frac{0.53}{1+0.38j}\,L\left[
\frac{\widehat C_{i,+}-\widehat C_{i,-}}{4h_i}
\right]_{i=1}^{8}.
$$

With ideal dilation and readout, $P(0)=C/4$. For a faulty circuit, the uncorrected estimate targets four times the observed zero probability, which can differ systematically from the desired cost. Majority voting suppresses independent assignment errors but adds two CX operations. Use a distinct dataset for each instrument and calibration. These instructions make no assumption that the simulated depolarizing and assignment channels describe a physical processor.

## Offline regression

```bash
python -m unittest discover -s tests -p test_roundtrip.py -v
```

The tests parse the first probe circuits in strict OpenQASM 2 mode and replay archived simulator counts from the replication study for both readouts. They compare the resulting iterate and next probes with the saved parameters. One complete compact adaptive replay uses all eight histogram bins for each of the 170 recorded queries at mode 221, seed 701, with CX mixing 0.001 and 1% readout flips. It verifies all 20 batches and all ten checkpoints. A second compact adaptive test uses two-bin fixtures preserving the decoded probe counts from mode 221, seed 701, with a different monitor count. It checks the second-step schedule, rejects a one-shot transfer between circuits and reproduces the next frequency. The tests also check malformed inputs, edited QASM, the final monitor and output isolation. This checks file handling and optimizer arithmetic. The replay does not collect new measurements.
