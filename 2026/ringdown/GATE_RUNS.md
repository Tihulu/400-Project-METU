# Can voting protect a Kerr search when the gates are noisy?

[Interactive results](https://tihulu.github.io/400-Project-METU/2026/ringdown/#gate-search) · [All 24 conditions](gate_runs/summary.csv) · [Every endpoint](gate_runs/runs.csv) · [First-step resolution](gates/PROBES.md) · [Extra shots at the first step](gates/BUDGET.md) · [OpenQASM handoff](gates/HANDOFF.md)

A voting circuit can correct an isolated readout mistake. If a gate corrupts the logical result before we distribute it to three wires, all three measurements may agree on the wrong answer. We tested the difference by inserting noise at every controlled-X gate during a search. The earlier [48-seed experiment](REPLICATION.md) used ideal gates, and the [fixed-circuit calculation](gates/README.md) held the candidate states still.

## What reached the target?

Each value below gives the number of successes in **20 independent searches** and the median relative error over all 20 final complex frequencies. We show the fundamental (220) and first overtone (221) separately. The noise model stays fixed throughout each search. Every row uses the same optimizer and measurement budget.

| CX mixing λ | Bit flip e | 220 · 3 qubits | 220 · 5 qubits | 221 · 3 qubits | 221 · 5 qubits |
|---:|---:|---:|---:|---:|---:|
| 0 | 0% | 14/20 (0.86%) | 12/20 (0.83%) | 9/20 (1.35%) | 12/20 (0.86%) |
| 0.001 | 0% | 0/20 (3.99%) | 0/20 (2.99%) | 3/20 (2.92%) | 0/20 (3.39%) |
| 0.005 | 0% | 0/20 (4.58%) | 1/20 (4.03%) | 1/20 (4.72%) | 0/20 (4.18%) |
| 0 | 1% | 1/20 (3.11%) | 6/20 (1.34%) | 2/20 (4.54%) | 4/20 (2.21%) |
| 0.001 | 1% | 4/20 (3.85%) | 4/20 (2.44%) | 1/20 (3.70%) | 1/20 (3.70%) |
| 0.005 | 1% | 2/20 (3.68%) | 0/20 (3.73%) | 0/20 (3.42%) | 3/20 (3.32%) |

Without assignment errors, adding a mixing weight of 0.001 after each CX reduced the fundamental success count from 14 to 0 for single readout and from 12 to 0 for the vote. The overtone counts went from 9 to 3 and from 12 to 0. Readout protection alone cannot undo a disturbance earlier in the computation.

With 1% readout flips and ideal gates, the vote improved the observed fraction for 220 by 25 percentage points (95% interval +0.8 to +47.3) and for 221 by 10 points (−13.4 to +32.8). At mixing weight 0.001, both circuits had the same number of successes within each mode. The estimated differences were zero with limits of ±24.7 and ±19.1 points. A tie in 20 trials leaves room for substantial differences. At 0.005 the two modes even favored opposite readouts. All eight intervals for vote minus single readout at positive mixing contain zero.

The misses are informative. Of 480 trajectories, 165 entered the tolerance region at some stage. Of those, 85 were outside it again at step ten. Of 64 final monitors with zero decoded zeros, 27 missed the frequency target. Every endpoint remained nearest to its intended branch among the three references. Here a failed search reflects insufficient local accuracy.

The [40 contrasts](gate_runs/contrasts.csv) compare the vote with a single ancilla, either positive mixing weight with zero, and 1% readout errors with zero. Each contrast holds the other settings fixed and subtracts the second cell from the first. Seed labels index independent random streams. These are descriptive, unadjusted 95% Newcombe intervals for differences of proportions. They reuse data and do not provide simultaneous coverage. Even zero successes out of 20 has an upper Wilson limit of about 16%. See [interval equations and reference](REPLICATION.md#uncertainty).

## How the noise enters

We use Qiskit 2.2.3 and Aer 0.17.2. Each probe and monitor is a separate circuit. We synthesize the block at its current parameters and compile with unrestricted connectivity, optimization level 1, transpiler seed 19 and the basis RZ, SX, X, CX. For each CX on the pair $A$, the [two-qubit depolarizing channel](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.noise.depolarizing_error.html) acts immediately after the gate. Up to the ordering of subsystems,

$$
\mathcal D_{\lambda,A}(\rho)=(1-\lambda)\rho
+\lambda\frac{I_A}{4}\otimes\operatorname{Tr}_A(\rho).
$$

The parameter $\lambda$ is the mixing weight in this equation. It is not a measured device error probability. We leave single-qubit gates ideal and introduce a symmetric, independent [assignment error](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.noise.ReadoutError.html) of probability $e$ per measured bit. We include neither routing nor correlated drift, relaxation, coherent control errors or processor-specific calibration. A [density-matrix simulation](https://qiskit.github.io/qiskit-aer/stubs/qiskit_aer.AerSimulator.html) samples the final bits after this evolution.

Both methods prepare two system qubits and one ancilla. The vote adds two fresh wires, applies CX from the ancilla to each, and reads all three. These two extra CX gates are subject to the same channel. A vote counts 000, 001, 010 and 100 as zero, in Qiskit bit-string order. Three correlated bits from a shot give one logical outcome.

To isolate the last two gates, let $p$ denote the probability of ancilla zero just **before** those gates, including the preceding gate noise. Put $b=3e^2-2e^3$. Under the specified channel the single-wire and majority probabilities are

$$
p_1=e+(1-2e)p,
$$

$$
p_3=(1-\lambda)^2[b+(1-2b)p]
+ (1-\lambda)\lambda \left(\frac14+\frac{p_1}{2}\right)+\frac{\lambda}{2}.
$$

The three contributions correspond to neither fanout pair being mixed, only the second being mixed, and the first being mixed regardless of the second. In the middle case two bits are uniformly random and one retains the noisy copy. In the last case the majority is unbiased. For $p=0$, $e=0.01$ and $\lambda=0.001$, the vote reports zero with probability 0.00105215. The ideal fanout value is 0.000298. The pre-fanout probability itself changes with gate noise. A formula for the last two gates cannot correct errors throughout the preceding circuit.

## What the optimizer sees

The source [gate_search.py](gate_search.py) contains no scoring step. At spin 0.68, the two guesses are $0.50-0.08i$ and $0.50-0.24i$. The recurrence supplies the initial state at the trial frequency. We retain the [classical QR preconditioner](optimize.py), two-sided differences and step limits used earlier. The Jacobian of the residual sets directions and scales. The computer also builds the angular solution, radial tail, state chart and unitary at each point. These are substantial classical inputs.

For each query the only measured cost is $\widehat C=4k/S$, where $k$ counts the decoded zeros in $S=9{,}216$ shots. Without noise its expectation is $\|T\psi\|^2$. With noise the expectation is four times the corresponding recorded probability above. No calibration correction, analytic expectation, exact cost gradient or reference root enters the measurement updates. Each of ten iterations uses eight positive and negative probe pairs followed by a fresh monitor. The monitor records the new state and never chooses the next state or the endpoint.

After all runs, [score_gates.py](score_gates.py) computes $\epsilon=|\Omega-\Omega_{\rm target}|/|\Omega_{\rm target}|$. A success requires $\epsilon\leq 0.01$ at step ten and the target to be the nearest among 220, 221 and 222. This local criterion cannot exclude other modes. In the separate [high-spin scan](data/branches.csv), the jump from 0.85 to 0.90 reached 222. An intermediate spin of 0.875 recovered 221.

## Resources and records

All 81,600 compiled circuits have depth 109 including measurement. The three-qubit circuit uses 24 CX gates, the voting circuit 26. Equal shot counts therefore leave a resource difference of 3,133,440 extra CX applications per voting search. Equal depth is possible because some gates can run in parallel. This comparison assumes unrestricted connectivity. Median elapsed time per search was 12.03 s for single readout and 14.70 s for voting across the compiled settings on a shared CPU. The earlier direct solve took 3.24 ms for 220 and 2.21 ms for 221 on its own timing protocol. Those measurements do not estimate quantum processor latency.

| Experiment | Complete searches | Measured objective calls | Simulated shots |
|---|---:|---:|---:|
| [Initial study](METHODS.md) | 240 | 40,800 | 235,008,000 |
| [Replication](REPLICATION.md) | 480 | 81,600 | 752,025,600 |
| Compiled gates | 480 | 81,600 | 752,025,600 |
| **First three studies** | **1,200** | **204,000** | **1,739,059,200** |

For the additional circuit and allocation experiments see the [expanded ledger](ALLOCATION.md#reproduction-and-accounting). The compiled experiment alone uses 81,600 circuits, with one measured circuit per call. Each cell spends 31,334,400 shots. These totals exclude fixed-state rankings, notebook demonstrations, timing tests, software checks, pilots and [the separate first-update budget experiment](gates/BUDGET.md). We do not pool rates across cohorts.

* Read the [single-ancilla](gate_runs/counts-ancilla.csv.xz) and [majority](gate_runs/counts-vote.csv.xz) CSV files with Python's standard `lzma.open(path, 'rt')`. Each contains 40,800 queries with angles, frequency coordinates, role, gate counts, depth, simulator seed, batch index, shot count and logical histogram. Vote records also contain all eight measured bins.
* [History](gate_runs/history.csv) includes step zero and the ten measured iterates. [Convergence](gate_runs/convergence.csv) retains each checkpoint. The grouping fields are `readout, mode, dep, flip, seed`. Within each setting, seed labels 501 through 520 use independent job streams. Job seeds reserve disjoint blocks of 256 from 2,080,000,000 upward, clear of the two earlier campaigns. 
* [Endpoints](gate_runs/runs.csv) retain failures, including paths that entered tolerance before losing it. [Summary](gate_runs/summary.csv) includes Wilson limits, quartiles, median absolute frequency and damping-time errors, and shots per observed success. A blank ratio indicates zero hits.
* [Tests](tests/test_gate_search.py) replay every update from raw counts and check the summaries, channel, simulator batches and majority decoding. [First-probe diagnostics](gates/PROBES.md) use exact probabilities outside the optimizer. [Hardware handoff](gates/HANDOFF.md) exports new batches and processes returned counts locally. No device jobs were submitted.

## Reproduce the compiled study

For an audit without Qiskit, run `python check_compiled.py` with Python 3.10 or later. This checks all 81,600 histograms, the checkpoint records, final frequencies and success counts using the recorded references.

Use the [study environment](README.md#run-and-verify) in a working copy. Scoring requires every job file. The default scratch directory is `gate_jobs/`. The timings include circuit construction, compilation, Aer sampling and classical updates under concurrent CPU load. File writing and subsequent scoring are outside the timed interval.

```bash
python gate_search.py --workers 8
python score_gates.py
python gates/probes.py
python gates/budget.py sample
python gates/budget.py evaluate
python -m unittest discover -s tests -v
```

These simulations solve a small local spectral problem. They neither infer a mode from detector data nor demonstrate an advantage over the [classical solver](replication/classical.csv). The [separate single-tone fit](PROFILE.md) uses public strain.
