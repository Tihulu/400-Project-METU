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
