# A Two-Qubit Search for Kerr Ringdown Modes

**Çağıl Benibol** · Department of Physics, University of Cologne, Germany · December 2026

## Latest study · Circuit costs in Kerr ringdown searches

Can a larger register beat the classical continued fraction? We compare dense SVD readout with a tridiagonal block encoding across 4–64 retained radial amplitudes. The sparse circuit first uses fewer CNOTs at 32 rows (248 versus 455), and at 64 rows uses **464 versus 1,847**, a 74.9% reduction. These counts exclude state preparation and routing. The two encoders use one and two flag qubits respectively.

At fixed radial cutoff N = 192 and a common budget of 1,566,720 simulated shots per search, recovery within 1% becomes less reliable as the register grows. The study contains **864 primary searches, 96 exploratory radius trials and 480 full finite-matrix searches** using ideal binomial counts, alongside 20 separately compiled Qiskit Aer measurement checks. The warmed scalar solver takes about 1 ms for either target mode. The gate-count crossover offers a practical circuit-design result. No end-to-end quantum advantage or hardware result is established.

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/crossover/) · [Paper](../crossover/paper/Crossover.pdf) · [Executed notebook](../crossover/Crossover.ipynb) · [Code and all results](../crossover/) · [Complete ZIP](https://tihulu.github.io/400-Project-METU/2026/crossover/Kerr-Crossover.zip)

[Adaptive searches](https://tihulu.github.io/400-Project-METU/2026/ringdown/#adaptive-search) · [Explore gate noise](https://tihulu.github.io/400-Project-METU/2026/ringdown/#gate-search) · [Compare the ideal-gate searches](https://tihulu.github.io/400-Project-METU/2026/ringdown/#replication) · [Fit the recorded signal](https://tihulu.github.io/400-Project-METU/2026/ringdown/#profile-view) · [Offline site](Ringdown.html) · [Paper](paper/Ringdown.pdf) · [LaTeX](paper/Ringdown.tex) · [Executed notebook](Ringdown.ipynb) · [Portable ZIP](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/2026/ringdown/Kerr-Ringdown.zip)

After a merger, waves cross the future horizon or escape to infinity. The remnant rings at complex frequencies. We follow the fundamental quadrupole mode (220) and its first overtone (221) without a reflecting wall. This 2026 study continues a 2022 undergraduate project on particles in curved space. The open wave problem changes both the operator and its boundary conditions.

## Can a shorter circuit make better use of the same shots?

[Explore all four combinations](https://tihulu.github.io/400-Project-METU/2026/ringdown/#adaptive-search) · [Methods and intervals](ALLOCATION.md) · [Counts and trajectories](allocation/) · [Block encoding](gates/COMPACT.md) · [Variance audit](gates/VARIANCE.md) · [Continuous errors](gates/ERRORS.md)

We ran **320 new five-qubit searches** in Qiskit Aer. Each of the 16 settings has 20 independent runs, with 1,566,720 simulated shots per run and 1% assignment error per measured bit. We changed how the flag is computed and how many shots each probe receives. Only measured differences drive the ten updates. The final point must lie within 1% of the complex Kerr root, closest to the requested mode among 220, 221 and 222.

| CX mixing λ | Target | Dense, uniform | Dense, adaptive | Compact, uniform | Compact, adaptive |
|---:|---|---:|---:|---:|---:|
| 0 | 220 | 6/20 | 16/20 | 7/20 | 11/20 |
| 0 | 221 | 5/20 | 5/20 | 3/20 | 6/20 |
| 0.001 | 220 | 0/20 | 2/20 | 1/20 | 5/20 |
| 0.001 | 221 | 3/20 | 1/20 | 0/20 | 2/20 |

With 1% readout flips and ideal gates, the dense circuit found 220 in **16/20** adaptive searches and **6/20** uniform searches. With CX mixing of 0.001, that same adaptive circuit found 220 in only **2/20** runs. Under this noise the compact circuit recorded **5/20** adaptive and **1/20** uniform hits for 220, and **2/20** versus **0/20** for 221. The shorter circuit reduced gate count throughout. Its effect on convergence depended on the setting.

The new SVD block encoding implements the full matrix with **10 CX gates** in place of 18. Reading only the flag permits a further reduction to 7, preserving the ideal probability. With state preparation and majority readout the search circuit goes from **26 to 15 CX**. The classical SVD already gives the minimum over the state at a fixed frequency. These experiments show no quantum advantage.

The adaptive policy keeps the step total fixed and changes the shots assigned to each pair of probes. It uses both the classical QR geometry and the preceding measured counts. A [separate exploratory control](geometry/) drops the explicit variance weights at λ = 0.001 with the shorter circuit. Across four experiments and these 40 controls the archive contains **1,560 complete finite-shot searches, 265,200 objective calls and 2,303,078,400 simulated shots**. The [ledger](ALLOCATION.md#reproduction-and-accounting) excludes fixed-state and single-step experiments.

## Can a majority vote protect a noisy search?

[Change the gate and readout errors](https://tihulu.github.io/400-Project-METU/2026/ringdown/#gate-search) · [Methods and results](GATE_RUNS.md) · [Run-by-run data](gate_runs/runs.csv) · [First-step budget test](gates/BUDGET.md) · [Export successive OpenQASM batches](gates/HANDOFF.md)

The third experiment used **480 end-to-end searches**. We compiled every probe and monitor before simulating it. Each row gives the number of final hits in 20 independent trials per mode and circuit. A hit means that the target is closest among 220, 221 and 222 and the relative error in the complex frequency is at most 1%. The three-qubit circuit measures one ancilla. The five-qubit circuit spreads the same bit across three wires and takes a majority vote.

| CX mixing λ | Readout flip per bit | 220 · 3 qubits | 220 · 5 qubits | 221 · 3 qubits | 221 · 5 qubits |
|---:|---:|---:|---:|---:|---:|
| 0 | 0% | 14/20 | 12/20 | 9/20 | 12/20 |
| 0.001 | 0% | 0/20 | 0/20 | 3/20 | 0/20 |
| 0.005 | 0% | 0/20 | 1/20 | 1/20 | 0/20 |
| 0 | 1% | 1/20 | 6/20 | 2/20 | 4/20 |
| 0.001 | 1% | 4/20 | 4/20 | 1/20 | 1/20 |
| 0.005 | 1% | 2/20 | 0/20 | 0/20 | 3/20 |

At 1% readout error with ideal gates, the vote found the fundamental in 6 of 20 trials, compared with 1 of 20 for a single bit. At a mixing weight of 0.001 per controlled-X gate, both circuits recorded 4 hits for the fundamental and 1 for the overtone. The [confidence intervals](gate_runs/contrasts.csv) are wide at 20 trials per setting. The mixing weight λ controls a local depolarizing channel after each CX, including both extra gates in the voting circuit. It is a model setting. No quantum hardware was used.

Each optimization used 1,566,720 simulated shots. A classical QR factorization set local search directions and scales. Only measured counts supplied the differences that drove the updates. We used the final iterate throughout. [All 81,600 circuit records](gate_runs/) include failures, parameters and seeds.

The first three experiments together contain **1,200 searches and 1,739,059,200 simulated shots**. The first 240 runs and the 480 ideal-gate replications below have separate seed ranges. A [supplementary test](https://tihulu.github.io/400-Project-METU/2026/ringdown/#probe-followup) spent 70,260,800 additional shots on the first update alone. It asks whether increasing the sample can restore the precision lost to noisy gates. It adds no full searches.

## How much did the classical update and readout matter?

In the second experiment we ran **480 searches**, with 48 fresh seeds in each of ten settings. Each search used 1,566,720 simulated measurements on Qiskit Aer. The original 240 runs remain available separately. In both sets a successful final frequency had to be within 1% of the complex Kerr root, with the correct mode closest among 220, 221 and 222.

| Method | Fundamental 220 | Overtone 221 |
|---|---:|---:|
| Two-qubit Pauli | 2/48 | 3/48 |
| Three-qubit ancilla | **32/48** | **28/48** |
| Ancilla without classical QR scaling | 0/48 | 0/48 |
| Ancilla with 1% readout flips | 3/48 | 2/48 |
| Five-qubit majority vote with 1% flips | **27/48** | **12/48** |

All five comparisons use ideal gates. Under these update settings the classical preconditioner matters. Voting reduces independent readout errors but adds two qubits and two CX gates. A separate [gate noise simulation](gates/README.md) shows that the distinction between fixed candidate states deteriorates even at small depolarizing strengths. The [12 OpenQASM probes](gates/qasm/) have been tested in simulation. No quantum hardware was used.

A [direct classical solve](replication/classical.csv) reached the same roots to numerical precision in a few milliseconds. The small test problem offers no evidence of quantum advantage. See [replication methods, intervals and records](REPLICATION.md).

## What do the detectors record?

We included calibrated Hanford and Livingston strain excerpts for GW250114 and GW150914. [Compare both events with their surroundings](strain/README.md). For GW250114 only, a separate [classical fit to the strain](PROFILE.md) profiles a single damped sinusoid. In the 31.25 ms window starting at the nominal 10.5 mass-time delay, the joint optimum is **248 Hz and 4.76 ms**. Varying the onset changes the result. The grid fit is exploratory and does not resolve an overtone or provide a test of general relativity. The quantum searches solve the Kerr equations without using measured strain.

The excerpts and derived detector tables are credited to GWOSC, LIGO, Virgo and KAGRA, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Source files, changes and licensing](strain/README.md#data-attribution-and-reuse) · [Full profile grid](strain/profile.csv) · [Recovery checks](strain/injection.csv)

## First experiment · 240 searches

We varied the complex frequency **and** the state at each update. Two qubits encode four Leaver amplitudes. The ancilla circuit uses one extra qubit to measure their residual. All shot counts are from Qiskit Aer simulations. No hardware was used.

The table reports final success counts out of 12 for each target, plus median relative complex error at the higher budget. Each run has the same 170 objective evaluations. Success requires proximity to the intended branch and at most 1% relative error in the **complex** dimensionless frequency. A zero count by itself does not meet that criterion.

| Readout and update | 97,920 shots (220, 221) | 1,566,720 shots (220, 221) | High-budget median errors (220, 221) |
|---|---:|---:|---:|
| 2 qubits, Pauli, paired directions | 1, 1 | 0, 1 | 4.633%, 3.663% |
| 3 qubits, ancilla, paired directions | 0, 0 | **8, 6** | 0.762%, 1.016% |
| 3 qubits, ancilla, adaptive allocation | 0, 0 | 6, 6 | 0.969%, 0.924% |
| 3 qubits, ancilla, SPSA | 0, 3 | 0, 0 | 4.417%, 2.469% |

At the higher budget, ideal uniform ancilla readout reduced median absolute frequency errors to 0.813 and 1.766 Hz and median absolute damping-time errors to 0.151 and 0.0155 ms. The 95% Wilson intervals for 8/12 and 6/12 are approximately 39–86% and 25–75%. This sample cannot distinguish small differences between allocations. The starting errors were 4.53% and 2.40%. Several methods often ended farther from the root than they started.

**How a search fails.** At the higher budget, ten uniform ancilla runs targeting 221 reached the threshold at some checkpoint. Four moved out again. Eleven final monitors measured zero ancilla-zero outcomes, including five misses. Picking each run's best checkpoint using its distance to the classical root would leak the answer. We always report the last iterate. All 240 final points were closest to their requested root among 220, 221 and 222. This local proxy cannot exclude other modes. In the separate [high-spin continuation](https://tihulu.github.io/400-Project-METU/2026/ringdown/#tracking), a direct step from 0.85 to 0.90 found 222. Inserting 0.875 recovered 221.

**Readout sensitivity.** With independent 1% symmetric bit flips at the higher budget, uniform ancilla success fell to 1/12 and 0/12. Pauli gave 0/12 and 1/12. For ancilla zero probability $p$, the noisy probability becomes $0.01 + 0.98p$. The reported noisy costs use the uncorrected counts. Gate noise, routing and drift are outside this stress test.

## What the optimizer knows

At spin 0.68 all starts are fixed by target, $z=0.50-0.08i$ for 220 and $0.50-0.24i$ for 221. The first three recurrence equations supply the initial angles at that trial frequency. This uses prior information about the spectral region. We do not search globally.

- [optimize.py](optimize.py) constructs a row-normalized four-by-four matrix $T$ at each trial using classical angular eigenvalues and radial elimination. Its Frobenius norm is two, so $B=T/2$ is a contraction. The upper left block of the dilation is $B$ and the lower left block is $\sqrt{I-B^\dagger B}$. With $k$ zeros in $S$ measured shots, the estimator is $4k/S$. The alternative uses 16 Pauli coefficients of $T^\dagger T$ and nine product bases, sharing the same total shots. Its linear estimator can be negative and is never clipped.
- **Paired directions** use classical access to the state chart, derivatives of the matrix and a QR factorization of the real residual Jacobian to scale probe directions. Only the sampled positive and negative probes determine the descent signal. No exact center cost, exact cost gradient, reference frequency or exact line search enters the updates. This substantial classical preprocessing has a cost.
- **SPSA** draws simultaneous random signs and uses two sampled costs for each of 80 updates. It uses no residual Jacobian. The recurrence preparation, circuit synthesis, normalization and coordinate scales remain classical. All methods use ten fresh monitors. The adaptive variant changes the remaining allocation using the preceding measured zero count. The other methods do not use monitors for decisions. See [method notes](METHODS.md).
- [analyze.py](analyze.py) computes reference distances after the runs. Its two matched-start BFGS baselines use Qiskit Statevector with exact expectations and classical gradients. They use zero shots and reach absolute complex errors of $2.51\times10^{-10}$ and $1.41\times10^{-9}$. The qnm reference and variational model share the angular and radial kernels.

## First experiment files and measurement ledger

The first study contains **240 runs, 40,800 objective calls, 138,720 measured circuit instances and 235,008,000 simulated shots**. The first budget accounts for 96 runs and the second for 144 including 48 noise trials. The 12 seed labels are 101 through 112. Each method uses a separate random stream. This study measures repeatability under shot noise at a fixed start for each target.

| Path in experiments/ | What to inspect |
|---|---|
| [counts.csv.gz](experiments/counts.csv.gz) | Every probe and monitor. One row per objective call. For ancilla, k and one count the two outcomes. For Pauli, XX_00 through ZZ_11 give all histograms in Qiskit bit order. eval_shots is per objective. shots is cumulative. job_seed and job_index identify each Aer batch and the parameter point within it. |
| [history.csv](experiments/history.csv), [runs.csv](experiments/runs.csv) | Starting point, ten checkpoint states, final answers, six circuit angles in radians, errors, branch and wall time. Group by method, mode, budget, seed and noise. The run time is repeated on each checkpoint row. |
| [summary.csv](experiments/summary.csv), [convergence.csv](experiments/convergence.csv) | Terminal and checkpoint statistics, quartiles, Wilson intervals and success at an alternative 2% threshold. For adaptive runs the horizontal budget coordinate is a median. |
| [diagnostics.csv](experiments/diagnostics.csv) | Post hoc counts of improvements, any checkpoint hit, subsequent loss and zero-count failures. Shots per observed success divides all spent shots by final hits and is blank for zero hits. |
| [resources.csv](experiments/resources.csv) | Circuits transpiled at each start, optimization level 1, seed 19, unrestricted connectivity. Pauli uses depth 26–28 and 6 CX per basis. Ancilla uses depth 109 and 24 CX. The first experiment uses native unitary instructions. The third uses the compiled gates at every call. |
| [references.csv](experiments/references.csv), [baseline.csv](experiments/baseline.csv), [baseline_history.csv](experiments/baseline_history.csv) | Classical reference modes and the two matched-start Statevector BFGS searches. |
| [second_event.csv](experiments/second_event.csv), [second_event_history.csv](experiments/second_event_history.csv) | GW150914, mode 220, classical and ideal BFGS only. See [inputs and interpretation](SECOND_EVENT.md). |

All time measurements are machine-specific. Multiple processes shared the CPU. The first reference queries can include mode-sequence generation. Neither simulator times nor single-circuit gate counts constitute a quantum speed comparison.

## Run and verify

Extract the download and enter `2026/ringdown/`. Open the HTML directly or read the saved notebook outputs. To execute the notebook, keep the Python modules and all data folders alongside it. Use Python 3.12. The recorded environment is in [requirements-lock.txt](requirements-lock.txt). No IBM credentials or external mode tables are required.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export QISKIT_PARALLEL=FALSE
python verify.py
python strain/check_strain.py
python gates/test_stress.py
python check_allocation.py
python -m unittest discover -s tests -v
node interactive/check_site.cjs
```

The optional last command needs Node.js. The Python suite checks all 265,200 objective estimates, replays the four experiments and supplementary controls from recorded counts, and repeats selected Aer batches. The web ZIP omits two optional parameter caches. [Restore them from the checkpoints](ALLOCATION.md#reproduction-and-accounting) before packaging a full archive or add `--portable` to the packaging command. The first replay uses the original update code with a separate recurrence implementation. The replication and compiled-circuit replays independently implement the update as well. Run `python check_compiled.py` with the Python standard library alone to verify all 81,600 compiled records, the final Kerr distances and the success counts. For a minimal audit of the first study use `python -m unittest discover -s tests -p test_counts.py -v` and `python -m unittest discover -s tests -p test_results.py -v`. See [the recorded validation run](validation.txt).

For a complete regeneration, use a **working copy**. This sequence replaces derived tables, reports and figures. Regenerating all experiments may take tens of minutes on multiple CPU cores. Elapsed times, PDF metadata, gzip timestamps and floating-point details may vary. Compare numerical records after decompression.

```bash
python optimize.py --workers 6
python analyze.py
python diagnostics.py
python replicate.py --workers 7
python score_replication.py
python gate_search.py --workers 8
python score_gates.py
python adaptive_search.py --workers 8
python score_allocation.py
python geometry_control.py --workers 3
python score_geometry.py
python gates/compact_checks.py
python gates/variance_audit.py
python gates/error_contrasts.py
python gates/probes.py
python gates/budget.py sample
python gates/budget.py evaluate
python benchmark.py
python strain/check_strain.py --write
python fit_strain.py
python recovery.py
python gates/stress.py
python second_event.py
python second_event.py --history > experiments/second_event_history.csv
python -m unittest discover -s tests -v
python make_notebook.py
python paper/paper_assets.py
(cd paper && tectonic Ringdown.tex)
python build_site.py
node interactive/check_site.cjs
python package_release.py
```

The notebook generator runs each cell through IPython. An alternative is to open the existing notebook in JupyterLab with the same environment and run all cells. Regenerating the PDF requires Tectonic or XeLaTeX. The web builder embeds the local PDF into the offline HTML. If you change parameters, revise fixed prose, figure ranges and regression tests as well. Run `python study.py` and `python readout.py` in a separate copy to regenerate the original scan and fixed-state data. They are unnecessary for the new searches.

## Previous study and observational context

The [archived original](legacy/ARCHIVE.md) preserves the initial release. The corrected comparison below uses the previous spin-continuation records in [data](data/). The 156,672,000 fixed-candidate shots, notebook demonstrations, software checks, pilot experiments and superseded seed-collision runs are separate from the full-search ledger.

[At 36,864 shots per candidate](https://tihulu.github.io/400-Project-METU/2026/ringdown/#shots), we ranked two fixed candidates in 100 paired trials. One had a 5% higher frequency at the same decay rate.

| Readout | 220 correct rankings | 221 correct rankings | CX gates per circuit |
|---|---:|---:|---:|
| Two qubits, Pauli | 53/100 | 47/100 | 6 |
| Three qubits, ancilla | 100/100 | 98/100 | 24 |

These counts describe the ordering of two candidates under ideal gates. They do not estimate the probability of detecting a mode in an observation.

## The physical comparison

At redshifted remnant mass 68.4 solar masses and spin 0.68, one detector-frame mass unit is 0.336904 ms. For the complex dimensionless frequency Ω = u − iv, the conversion is f = u/(2πtM), γ = v/tM and τ = 1/γ. Only the frequency conversion includes 2π.

|Mode|Kerr frequency|Two-qubit frequency|Kerr lifetime|Two-qubit lifetime|
|---|---:|---:|---:|---:|
|220|247.528470 Hz|247.528470 Hz|4.133146 ms|4.133146 ms|
|221|241.843568 Hz|241.843567 Hz|1.366590 ms|1.366590 ms|

The digits above show numerical agreement. The physical inputs have much less precision. All six point predictions lie within the corresponding published marginal intervals in [observations.csv](data/observations.csv). The rows reuse one event and cannot be combined as independent measurements.

- [LVK 2025, PRL 135, 111403](https://doi.org/10.1103/kw5g-d732), pp. 3–5. I used the rounded reference clock and spin, the late single-mode estimate at 10.5 mass times, and the 221 estimate at 6 mass times from a common-Kerr two-mode fit. Decay rates quoted in Hz are recorded as inverse seconds.
- [LVK 2026, PRL 136, 041403](https://doi.org/10.1103/6c61-fm1n), p. 5. The pSEOBNR analysis uses the full signal and reconstructs the dominant frequency and damping time from a parametrized model.
- The six rows are hand-transcribed numerical summaries. The bounds are the central values minus and plus the published uncertainties. This comparison alone uses published values. The separate [profile fit](PROFILE.md) uses public strain. Unit-amplitude curves are theoretical illustrations.

## Data map and limitations

|CSV in data/|Contents|
|---|---|
|modes|46 retained fits, starting guesses, BFGS status, counts of function calls, errors, angles and detector-frame values. The last six columns u,v,w,p,q,r are angles in radians named a,b,c,p,q,r in the paper. Frequency components carry the suffix ref or vqe.|
|branches|Direct step from 0.85 to 0.90 and the final step via 0.875. The direct step selected 222. Both outcomes are retained.|
|convergence|Classical determinant roots for changes in radial and angular cutoff at three spins.|
|trace, pauli|Optimization histories and final observable coefficients at spin 0.68. Trace cost is a signed floating-point sum and can show roundoff close to zero. The final loss in modes is computed directly as a squared norm.|
|observations|Published intervals, units, model, onset, article DOI and page.|
|counts, sampling, ordering|Raw Pauli basis counts by bit string, seeds and statistics, and counts of correct orderings. The shots column is per basis.|
|ancilla_counts, ancilla|Ancilla bit counts, probabilities, seeds, compilation counts and summary statistics. The budget column is the total per candidate.|

Six of 46 BFGS searches returned SciPy status 2 (precision loss). All retained solutions passed independent residual and branch checks. The extra midpoint was chosen after seeing a branch switch. Changes in numerical libraries can affect local optimization and the coarse step. Compare numerical tolerances and branch labels before interpreting a different answer. The original simulation includes no gate noise. Its sampling exercise concerns two fixed states and is separate from the ideal optimization. It makes no claim of quantum speedup.

At 36,864 shots the 220 and 221 Pauli readouts ordered the candidates correctly in 53 and 47 pairs out of 100. The extra qubit yielded 100 and 98 wins. At 2,304 shots it yielded just 24 wins for 221 because ties count as failures. Near a 50% win probability, 100 trials give a standard error of roughly five percentage points. The all-to-all transpilation used 6 controlled-X gates for the Pauli circuits and 24 for the ancillary ones. Compiling a dense unitary can become costly as the problem grows.

## What distinguishes this calculation?

[Leaver’s method](https://doi.org/10.1098/rspa.1985.0119) and the [classical qnm solver](https://doi.org/10.21105/joss.01683) provide the spectral framework. [Xie et al.](https://doi.org/10.1007/s11467-023-1382-3) use a related squared residual for non-Hermitian eigenproblems. [qnmlab 0.1.1](https://pypi.org/project/qnmlab/0.1.1/) describes a variational search for singular Leaver matrices in Schwarzschild spacetime.

Here we follow two **rotating Kerr** branches, retain the failed coarse step and compare both readouts in full optimization loops at matched budgets. These are reproducible case studies. They establish neither priority nor quantum speedup.

### Check the records without installing Qiskit

Run `python3 check_records.py` with Python 3.10 or later in this directory. The [standalone check](check_records.py) reconstructs the angular and radial equations, residuals, branch labels and measurement statistics from the archived data using the standard library. It does not rerun BFGS. The full Qiskit check is `python verify.py`.

The late 220 damping rate is **221 (+39, −32) s⁻¹**, giving [189, 260] s⁻¹ ([LVK 2025, p. 4](https://doi.org/10.1103/kw5g-d732)). This corrects the lower bound in the initial offline edition. No fitted frequencies or counts changed.

See the [repository license scope and third-party credits](https://github.com/Tihulu/400-Project-METU/blob/main/Reference.md#license). Each observational summary identifies its source by DOI.
