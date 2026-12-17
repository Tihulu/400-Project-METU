# Schur-free searches · 17 December 2026

## Design before the production runs

We test whether a small singular value can be detected without first solving for a constrained state. The earlier coupled pilot used the answer to a classical linear system to prepare that state. Here we use two reflections and count the zero phase bin. No root, inverse, SVD, eigensolver or Schur solve is permitted in a sampled update. We use ideal classical simulation and retain the costs of long coherent filters. This is a different algorithm from VQE.

The three tests are (i) a two-field dCS recurrence, (ii) an adaptive radius controlled by finite counts against a fixed schedule at matched query cost, and (iii) two separate Kerr–Newman circuits, one for each of the angular and radial equations. Both complex quantities, frequency and separation constant, must be updated from counts in the last test.

Initial development inspected small-grid singular scales, classical roots and overlaps. Comparisons are exploratory. We use fresh seeds, separate references for scoring, and record failed runs. We will report logical operator calls, simulated shots and gate costs separately. The public website and main README remain untouched.

## Pilot and frozen comparison

The first pilot used six repeats per cell (4001–4006). For Kerr–Newman, the fixed and aggressive feedback policies reached 1% in 36/36 and 29/36 cases respectively. At dCS coupling 30 both policies failed all attempts. We add a gentler feedback arm and retain the original one.

Production grid: D = 16 for dCS, b = 30, 100, 300. For Kerr–Newman use two 8 × 8 operators, Q/M = 0.4, spin a/M = 0.2, 0.4, 0.5, negative spin description, ℓ = m = 2. Two branches per case. Use 48 independent streams per cell (5001–5048), 2,048 shots per point. We also stress-test the earlier 1,566,720-call cap using the largest constant integer shot count per point it permits, seeds 6001–6048. No use of withheld roots during the search.

Ten rounds use the center and four axial probes. On a side win move to that point. On a center win fit a separable quadratic locally. Radius multipliers (side, center) are (0.68, 0.68), (0.90, 0.50) or (0.76, 0.60). Ties prefer the center then +real, −real, +imaginary, −imaginary. Filters double in length every other round. Primary criterion is relative complex frequency error ≤1% with the right nearer branch. Also report ≤0.1%, angular errors and failures. Nonuniform coarse-grid error must be checked separately.

## First production checkpoint

With 2,048 samples per probe, fixed radii reached both Kerr–Newman tolerances at the 1% level in 283/288 searches. At the old budget cap the same criterion fell to 2/288. Each high-budget search needed 812,236,800 or 974,766,080 calls to the 8 × 8 block or its inverse. The advantage of a cheap classical reference remains substantial. At dCS b = 30 even the classical eight-row gravity-led solution misses the reference by 1.67%.

The next exploratory test varies only angular input and shot count for the fixed Kerr–Newman schedule. The baseline uses uniform random computational basis inputs. The alternative uses a uniform superposition on the second angular component for the gravity branch and the first for the electromagnetic branch. This choice uses branch information and follows inspection of initial-grid overlaps. We keep the radial input unchanged. The grid uses 3, 16, 64, 256, 1,024 and 2,048 samples per probe with 24 fresh streams per configuration.

## Input-state sweep and transfer test

At 64 shots per probe, 55/144 mixed-input runs and 130/144 component-input runs met both 1% thresholds. At 1,024 shots these counts were 131/144 and 144/144. We will freeze the same fixed schedule and test a/M = 0.30, 0.35 and 0.45, absent from the quantum search grid so far. The earlier classical scan includes 0.30. Cases are therefore new to this search, with no claim of blinded external validation. Run 32 streams per cell (8001–8032), both branches and both inputs at 64 and 1,024 shots. Compute classical references for scoring only.

## Transfer results

The fixed schedule tested the gravity-led and electromagnetic-led fundamental candidates at three additional spins. Each row covers 192 searches, 32 per spin and branch. We require both |Δ(Mω)|/|Mω| and |Δλ|/|λ| to pass the stated threshold, with the intended frequency closer than the opposite branch. This limited label check cannot identify every possible overtone.

| Shots per point | Angular input | Joint ≤1% | Joint ≤0.1% | Nearer opposite branch |
|---:|---|---:|---:|---:|
| 64 | Mixed | 63 | 2 | 9 |
| 64 | Component | 177 | 27 | 0 |
| 1024 | Mixed | 188 | 25 | 1 |
| 1024 | Component | 192 | 132 | 0 |

At 64 shots the component input improved all six cells. Its weakest performance was 24/32 for the electromagnetic-led branch at spin 0.35 (pointwise Wilson 95% interval 0.579–0.868). This is evidence for more effective sampling on these grids. It is not a universal speedup. Classical branch information enters the initial state, and the separated equations and both grids come from one implementation. The 48- and 64-node radial classical reference scans differed by at most 4.27 × 10⁻¹² in Mω on the extra scan.

## What worked and what failed

- We removed classical elimination from the sampled searches by measuring the zero phase bin of a walk built from two reflections. A classical simulator evaluates its ideal Born probabilities by polynomial doubling. Only count data reach the updates. The quantum circuit does not receive the solution vector or the angular eigenvalue.
- Counts can guide the next radius given an initial scale. On the first Kerr–Newman grid at 2,048 shots, success was 283/288 fixed, 271/288 gentle feedback, 238/288 strong feedback. The corresponding strict joint scores were 92, 61 and 62. The cap test with only three samples per point gave 2, 1 and 2 joint successes. The fixed schedule is the best of these three at high budget.
- At the same high budget the two-field dCS search gave 192/288, 192/288 and 194/288 frequency hits respectively. For b = 30 both the discretization and the search can fail. The eight-row classical solve from the scalar start found the gravity branch. Increasing the classical truncation to 128 rows per field resolved both branches for all three couplings.

## Resource audit

The same-grid classical Kerr–Newman solve met 1% in all six configurations with median time 6.60 ms across 21 timed repetitions per configuration. Its largest relative frequency discrepancy from the fine grid was 0.01181%. The 64-node calculation had median time 23.40 ms. These are local CPU timings. Simulator runtime is not QPU runtime.

Our example 8 × 8 dense block uses 128 CNOTs, and a controlled walk uses 452 including reflections. The longest filter uses 20 logical qubits with an explicit clock. One 64-shot frequency search uses 6,400 shots. For gravity it requires 25,382,400 block calls and 5,736,422,400 CNOTs. For the electromagnetic branch it requires 30,461,440 calls and 6,884,285,440 CNOTs. Counts are for this unoptimized circuit before routing, retries, error correction or numerical rotation synthesis. They are not lower bounds. The estimated burden gives no evidence of practical quantum advantage.

The 6,096 recorded stochastic searches include all pilots, comparisons and both input sweeps. Together they represent 427,987,200 ideal samples and 2,057,724,648,960 logical block calls. These workloads are simulated analytically. Four initial Kerr–Newman examples were checked with an elementary-gate simulator. The maximum difference from the fast probability model was below 1.5 × 10⁻¹³. No physical processor or detector data were used. Nine validation tests passed.

The research archive contains the full counts, audit tables, code, tests, figure and 20 OpenQASM 2 examples. The next controlled comparison should keep the selected input and shorten the coherent evolution, then test whether the same joint accuracy survives a fixed gate budget.

### Method references

- [Destounis, Cardoso and Hintz, separated Kerr–Newman equations (2026), preprint](https://arxiv.org/abs/2610.07142).
- [Molina et al., coupled dCS wave equations](https://doi.org/10.1103/PhysRevD.81.124021).
- [Camps and Van Beeumen, FABLE](https://arxiv.org/abs/2205.00081), dense block construction.
- [Gilyén et al., singular value transformations](https://arxiv.org/abs/1806.01838), general framework for projected unitary encodings.
