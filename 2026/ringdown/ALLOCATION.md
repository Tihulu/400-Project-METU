# What do a shorter circuit and adaptive sampling change?

[Interactive comparison](https://tihulu.github.io/400-Project-METU/2026/ringdown/#adaptive-search) · [Results](allocation/summary.csv) · [Shot schedules](allocation/schedule.csv) · [Circuit derivation](gates/COMPACT.md) · [Independent replay](tests/test_allocation.py)

Each evaluation of a five-qubit Kerr search asks whether an ancillary flag is zero. We changed how the circuit prepares that flag and how many times it is measured along each direction. We varied both choices independently in 320 new searches. A separate set of 40 exploratory runs isolates the role of the measured variance in one noise setting.

## Main comparison

With 1% readout flips and ideal gates, the dense circuit found 220 in **16/20** adaptive searches and **6/20** uniform searches. With CX mixing of 0.001, that same adaptive circuit found 220 in only **2/20** runs. Under this noise the compact circuit recorded **5/20** adaptive and **1/20** uniform hits for 220, and **2/20** versus **0/20** for 221. The shorter circuit reduced gate count throughout. Its effect on convergence depended on the setting.

A hit requires that the **final** point have the requested mode closest among 220, 221 and 222 and that its distance to that reference be no more than 1% of the reference modulus. Each row represents 20 independent trajectories at the same local start for the indicated target. The intervals for hit rates are marginal 95% Wilson intervals. All medians include misses. The frequency and lifetime errors are absolute, in detector-frame units. The complex error is relative.

| λ | Mode | Encoder | Policy | Hits | 95% interval | Error in Hz | Error in ms | Complex error | Probe share, directions 7–8 |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| 0 | 220 | dense | uniform | 6/20 | 14.5%–51.9% | 2.543 | 0.1862 | 1.22% | 25.0% |
| 0 | 220 | dense | adaptive | 16/20 | 58.4%–91.9% | 1.062 | 0.1210 | 0.75% | 58.7% |
| 0 | 220 | compact | uniform | 7/20 | 18.1%–56.7% | 1.890 | 0.1528 | 1.28% | 25.0% |
| 0 | 220 | compact | adaptive | 11/20 | 34.2%–74.2% | 1.278 | 0.1490 | 0.97% | 58.2% |
| 0 | 221 | dense | uniform | 5/20 | 11.2%–46.9% | 2.189 | 0.0417 | 2.00% | 25.0% |
| 0 | 221 | dense | adaptive | 5/20 | 11.2%–46.9% | 2.073 | 0.0323 | 1.60% | 67.9% |
| 0 | 221 | compact | uniform | 3/20 | 5.2%–36.0% | 3.335 | 0.0322 | 1.75% | 25.0% |
| 0 | 221 | compact | adaptive | 6/20 | 14.5%–51.9% | 1.994 | 0.0200 | 1.45% | 67.5% |
| 0.001 | 220 | dense | uniform | 0/20 | 0.0%–16.1% | 8.487 | 0.4378 | 4.00% | 25.0% |
| 0.001 | 220 | dense | adaptive | 2/20 | 2.8%–30.1% | 6.005 | 0.4068 | 2.68% | 60.4% |
| 0.001 | 220 | compact | uniform | 1/20 | 0.9%–23.6% | 4.759 | 0.3104 | 2.70% | 25.0% |
| 0.001 | 220 | compact | adaptive | 5/20 | 11.2%–46.9% | 4.826 | 0.3539 | 2.50% | 60.7% |
| 0.001 | 221 | dense | uniform | 3/20 | 5.2%–36.0% | 2.223 | 0.0564 | 3.38% | 25.0% |
| 0.001 | 221 | dense | adaptive | 1/20 | 0.9%–23.6% | 5.629 | 0.0714 | 3.73% | 69.0% |
| 0.001 | 221 | compact | uniform | 0/20 | 0.0%–16.1% | 6.607 | 0.0701 | 3.78% | 25.0% |
| 0.001 | 221 | compact | adaptive | 2/20 | 2.8%–30.1% | 4.247 | 0.0380 | 3.11% | 68.8% |

For 220 with ideal gates the dense adaptive search gained 50 percentage points over dense uniform, with a 95% interval of +19.2 to +69.5 points. With CX noise the observed gain for compact adaptive sampling was 20 points over compact uniform for 220 (−3.2 to +42.3) and 10 for 221 (−7.7 to +30.1). The noisy dense circuit targeting 221 moved the other way, from three hits to one. The compact circuit with adaptive allocation also had fewer hits for 220 than its dense counterpart when the gates were ideal. Both circuits then have the same decoded success probability for any given trial state. Independent sampling can still lead to different trajectories. [An exploratory analysis of continuous error](gates/ERRORS.md) also compares the geometric means of final errors, with each mode and other factor given equal weight.

With CX mixing of 0.001 the adaptive-to-uniform final error ratio was 0.789 (95% bootstrap interval 0.655 to 0.949). The ratio was 0.660 for 220 and 0.942 for 221. The compact-to-dense ratio was 0.894 (0.744 to 1.072) across the same mix. These ratios describe relative complex error over all endpoints, including failures. We chose the comparison after seeing partial success counts. This secondary analysis cannot establish a general advantage for either circuit.

The [20 differences in rates](allocation/contrasts.csv) use independent-sample Newcombe intervals computed from Wilson limits. We compare allocations within each encoding, encodings within each allocation, and the joint change from dense uniform to compact adaptive. The intervals are unadjusted for multiple comparisons. Seed labels repeat across rows for bookkeeping. The simulator streams are disjoint, so the samples are unpaired. Small counts give wide intervals. A difference consistent with zero does not establish equivalence.

Of the 320 trajectories, 152 reached the 1% region at least once. Of those, 79 left it before the end. All 320 endpoints were nearest to their intended reference among the three tested. Other roots remain possible. The [0.85 to 0.90 branch switch](data/branches.csv) comes from an earlier high-spin scan. That scan recovered 221 by inserting 0.875.

The last two QR columns can move the frequency directly. The median share of the probe budget they received ranged from 58.2% to 69.0% across adaptive settings, compared with 25% under uniform sampling. We include the common uniform first step and exclude monitor shots. Variable probe sizes increased the median number of Aer batches per search from 20 to 83. The [endpoint table](allocation/runs.csv) gives actual elapsed times, query sizes and depth ranges. At the same shot budget, 26 versus 15 CX per shot corresponds to 40,734,720 versus 23,500,800 CX applications per search on a hypothetical machine with this compilation.

## Which gates can be removed?

At each candidate frequency the classical Leaver reduction gives a row-normalized matrix $T$. Factor $B=T/2=U\Sigma V^\dagger$. Apply $V^\dagger$ to the two system qubits and perform a uniformly controlled rotation by $2\arccos \sigma_j$ on the flag for system basis index $j$. Applying $U$ on the system completes the literal block $B$. When only the flag is used, we can omit this final operation. The retained upper-left block $F=\Sigma V^\dagger$ obeys

$$
F^\dagger F=B^\dagger B,\qquad
P(0)=\lVert F|\psi\rangle\rVert^2
=\frac{1}{4}\langle\psi|T^\dagger T|\psi\rangle.
$$

This identity holds for any normalized input in an ideal circuit. The shortened circuit cannot substitute for a coherent application of $B$ when the output system is needed. The dense and compact decompositions experience different physical channels once we insert gate errors. We change the gate sequence and its length together.

| Construction | Encoder CX | Total CX with preparation and vote | Depth at the starts | Use |
|---|---:|---:|---:|---|
| Dense dilation | 18 | 26 | 109 | Search |
| SVD with final system rotation | 10 | 18 | 72 | Block verification |
| SVD with flag readout only | 7 | 15 | 59 | Search |

Compilation uses Qiskit level 1 with seed 19, unrestricted connectivity and the basis RZ, SX, X and CX. Two additional CX gates copy the flag to two fresh readout qubits. [Matrix checks](gates/compact_checks.csv) cover the inputs, the upper block, its Gram matrix and probability, including OpenQASM round trips at both starts. See [the circuit examples](gates/compact_qasm/) and [noise diagnostics on fixed points](gates/compact_stress.csv).

**Classical cost matters.** A complete four-dimensional SVD already gives the minimum over the state at a fixed frequency. The circuit uses these data for synthesis. The optimizer receives neither the minimizing vector nor the smallest singular value as an update. Full SVD and dense unitary synthesis may scale poorly. The [direct classical solve](replication/classical.csv) is inexpensive. These runs show no quantum speed advantage.

## What changes during a search?

Qiskit Aer samples a density matrix simulation with a symmetric assignment flip of 1% on each measured bit. The two-qubit depolarizing mixing weight after each CX, including the vote fanout, is $\lambda=0$ or $0.001$. This model omits routing, drift, correlated readout and other gate errors. For $S$ shots we record all eight outcomes and set

$$
k=n_{000}+n_{001}+n_{010}+n_{100},\qquad \widehat C=4k/S.
$$

This estimates four times the noisy decoded probability. Neither allocation removes bias from the noisy channel. We never use noiseless probabilities or a reference solution to select a step or endpoint.

At spin 0.68 and detector mass $68.4 M_\odot$ we start at $z=0.50-0.08i$ for 220 and $0.50-0.24i$ for 221. The first three recurrence equations supply the initial state at that trial point. These are local searches with prior knowledge of the spectral region. We retain the [previous QR-preconditioned optimizer](GATE_RUNS.md). The classical Jacobian uses a six-dimensional real state tangent basis and derivatives of $T$ in the two frequency coordinates. Stack real and imaginary parts, take a thin QR factorization and use $L=R^+$ with relative cutoff $10^{-8}$.

For update $i=0,\ldots,9$, probes displace the local state and frequency by $\pm h_j L_j$ for columns $j=1,\ldots,8$. Let $L_{sj}$ and $L_{zj}$ denote their first six and last two entries. We use

$$
h_j=\min\left(0.033(0.94)^i,\frac{0.08}{\lVert L_{sj}\rVert},\frac{0.012}{\lVert L_{zj}\rVert}\right),\qquad
d=-\frac{0.53}{1+0.38i}\sum_j L_j
\frac{\widehat C_j^+-\widehat C_j^-}{4 h_j}.
$$

Zero denominators in the radii are protected by a $10^{-12}$ floor. The factor of four corresponds to a centered difference for half the squared residual. The state and frequency caps are $b_s=0.095/(1+0.25i)$ and $b_z=0.014/(1+0.29i)$. A common rescaling by $1/\max(1,\lVert d_s\rVert/b_s,\lVert d_z\rVert/b_z)$ enforces both caps. We normalize the state and bound the spectral coordinates as in [optimize.py](optimize.py). Only the sixteen sampled probe costs drive this step. A separate monitor uses 9,216 shots for reporting.

### Budget within one update

There are 73,728 shots per sign, hence 156,672 including the monitor. The uniform policy gives each of 16 probes 9,216 shots. The new policy starts uniformly. From the second update onward, it estimates dispersion from the previous positive and negative probes for each direction. The superscript $s$ denotes the sign.

$$
\tilde p_{js}=\frac{k_{js}^{\rm prev}+1/2}{S_{js}^{\rm prev}+1},
\quad v_j=\sum_{s=\pm}\tilde p_{js}(1-\tilde p_{js}),
\quad w_j=\frac{\lVert D_i L_j\rVert}{h_j}\sqrt{v_j},
\quad D_i=\operatorname{diag}(I_6/b_s,I_2/b_z).
$$

$$
S_j^+=S_j^-=2304+\operatorname{apportion}_j\left(55296,\frac{w}{\sum_l w_l}\right).
$$

We floor each fractional quota and award the remaining shots in descending order of fractional remainder, breaking ties by direction index. The reserve protects every direction. With independent samples, the trace of the scaled proposal covariance before clipping is proportional to a sum of terms of the form $w_j^2/S_j$ when the variance estimate is accurate. The continuous unconstrained optimum allocates proportionally to $w_j$. The implemented rule is approximate because of the floor, rounding, changing directions and lagged counts. It cannot distinguish changes in physical signal from hardware noise. It receives no noise setting as input.

This fixes the cost at 1,566,720 simulated shots per search while adapting the **distribution within each update**. The first [adaptive experiment](METHODS.md) instead shifted the budget across steps using its monitor. The earlier [one-step precision test](gates/BUDGET.md) did not propagate a full trajectory.

## How much does measured variance add?

| Compact at λ = 0.001 | Adaptive | Geometry alone | Difference in percentage points | 95% interval |
|---|---:|---:|---:|---:|
| 220 | 5/20 | 2/20 | +15 | [-9.4, +38.0] |
| 221 | 2/20 | 1/20 | +5 | [-15.0, +25.5] |

[Control endpoints and errors](geometry/summary.csv) · [Unrounded differences](geometry/contrasts.csv)

The [fixed-path variance audit](gates/VARIANCE.md) separately estimates local sampling variance for three schedules at the same probes on the 160 adaptive trajectories. It uses no new shots and cannot predict later states. The [40 end-to-end controls](geometry/runs.csv) use independent simulations and therefore can follow different paths. We added them after inspecting the allocations. They retain the same measured update and the instantaneous QR weights, setting only $v_j=1$. Earlier counts still affect the current state and hence the geometry. Both differences include zero in their intervals. The endpoint results do not isolate a reliable benefit from updating the variance weights.

The geometric weighting accounts for most of the reduction in estimated proposal variance. In fact, the lagged variance factor slightly raises that estimate relative to using the geometry alone in all eight settings. This local calculation and the observed endpoint counts measure different quantities.

For the scaled proposal before the step limit, the ratio of estimated sampling variance for adaptive versus uniform allocation spans 0.344–0.442 across the eight settings. Against geometry alone the ratio spans 1.001–1.025. Values below one favor adaptive sampling on this local metric. This diagnostic does not measure bias or the endpoint error. See [the bootstrap intervals](gates/variance_audit.csv).

## Reproduction and accounting

| Search cohort | Full searches | Objective calls | Simulated shots |
|---|---:|---:|---:|
| [First study](experiments/) | 240 | 40,800 | 235,008,000 |
| [Replication](replication/) | 480 | 81,600 | 752,025,600 |
| [Gate noise](gate_runs/) | 480 | 81,600 | 752,025,600 |
| [Encoding × allocation](allocation/) | 320 | 54,400 | 501,350,400 |
| **Four studies** | **1,520** | **258,400** | **2,240,409,600** |
| [Exploratory geometry control](geometry/) | 40 | 6,800 | 62,668,800 |
| **All complete finite-shot searches** | **1,560** | **265,200** | **2,303,078,400** |

This ledger excludes fixed-state readouts, one-step experiments, deterministic diagnostics and validation jobs. These are simulations. The [observational comparison](README.md#the-physical-comparison) and [GW250114 strain analysis](PROFILE.md) play no role in the searches.

Use [the environment instructions](README.md#run-and-verify). The scripts below resample in a working copy. Primary seed labels run from 701 to 720, control labels from 801 to 820. The generated job seeds are distinct across settings. Each batch contains probes of equal size in their original relative order. Probe results return to their plus/minus positions before the update. The fixed budget includes monitors. Runtime includes compilation, sampling and classical steps under shared CPU load. Batches can be more numerous for variable shot counts. They are simulator calls, without device queue time.

```bash
python adaptive_search.py --workers 8
python score_allocation.py
python geometry_control.py --workers 3
python score_geometry.py
python gates/compact_checks.py
python gates/variance_audit.py
python gates/error_contrasts.py
python check_allocation.py
python -m unittest discover -s tests -v
```

[allocation/](allocation/) and [geometry/](geometry/) use the same schema. Join on encoding, allocation, mode, dep, flip and seed. Use query number within a run for the counts.

- `counts.csv.xz` contains all eight bins, decoded counts, costs, shots, compiled resources and simulator seed and batch index. `schedule.csv` records shots **per sign**. Direction numbers start at 1.
- `history.csv` contains every starting point and all ten checkpoints with the full state angles. `runs.csv` retains every endpoint, diagnostics, elapsed time and a parameter checksum. `summary.csv`, `convergence.csv` and `contrasts.csv` describe endpoints, trajectories and differences.
- `coordinates.csv.xz` stores the two spectral coordinates and six state angles for each query in exactly the same order as the counts. SHA-256 covers 170 rows of eight little-endian binary64 values per run. Both files are supplied in the full archive and the GitHub [primary](https://github.com/Tihulu/400-Project-METU/tree/main/2026/ringdown/allocation) and [control](https://github.com/Tihulu/400-Project-METU/tree/main/2026/ringdown/geometry) folders. The portable web ZIP omits only these two derived caches. It retains all measurement and checkpoint data.

In a portable copy, regenerate both caches as follows. The strict check requires the recorded floating-point environment. Other platforms may differ at the last bits. Use the independent replay tests for tolerance-based checks.

```bash
python export_coordinates.py --strict allocation/coordinates.csv.xz
python export_coordinates.py --strict --folder geometry geometry/coordinates.csv.xz
```

For a standard-library audit of all 360 searches use `python check_allocation.py`. See [the provider-neutral count handoff](gates/HANDOFF.md) for a step-by-step replay with OpenQASM.

### Related methods

The circuit follows the SVD construction of [Biswas et al.](https://doi.org/10.1103/PhysRevResearch.6.043034). The square-root allocation uses the fixed-budget variance principle discussed by [Crawford et al.](https://doi.org/10.22331/q-2021-01-20-385), applied here to paired differences and the local update map. [Kübler et al.](https://doi.org/10.22331/q-2020-05-11-263) study adaptive shot counts in variational optimization. The rule here uses a fixed total and no gain-based stopping criterion.
