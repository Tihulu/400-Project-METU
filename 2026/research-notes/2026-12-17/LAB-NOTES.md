# Coupled QNM research log · 17 December 2026

Working notes on the 2026 research branch. The public release and home page remain unchanged.

## Before the new experiments

The previous two-field pilot used a classical Schur complement to construct the trial state. This already supplies the complex residual. The coherent binary test used a calibrated offset and an ideal dense dilation. Its query reduction cannot be quoted as a speedup for finding a frequency.

We will keep the corrected dCS starts (0.38 − 0.09i and 0.48 − 0.10i), b = 100, dimensions 64 and 256, and 1,566,720 shots per search. We will compare phase-sensitive and norm measurements, track the cost of preconditioning including normalization, and test whether the recurrence can be encoded by index arithmetic. Kerr–Newman is a separate coupled PDE benchmark. Any initial limiting-case or operator checks will be identified as such.

## First checkpoint

The comparison now fixes 1,566,720 calls to U or its inverse per trajectory. The original fixed-shot plan would have given the amplified arms 15 times the call budget. This amendment gives 1,566,720 samples to each direct arm and 104,448 to each amplified arm. We added the amplified norm control after inspecting the phase experiment. Treat all comparisons as exploratory.

At D = 256 on the gravity-led dCS branch the 1% criterion gives 59/96 for norm, 35/96 for phase, 95/96 for amplified phase and 96/96 for amplified norm. The readout and local fit vary together. The paired controls implicate amplification, with no evidence here of a gain from phase alone.

The classical baseline for Kerr–Newman has changed. [Destounis, Cardoso and Hintz (2026)](https://arxiv.org/abs/2610.07142) describe a separated formulation of the gravitoelectromagnetic problem. We implemented their equations (5)–(24) using collocation. On the first grid the negative spin description converged in 72/72 calls to the root solver and the positive one in 52/72. These are repeated discretizations of 12 targets. We retain all failures and will check conditioning and initialization separately.

## Second checkpoint and follow-up protocol

A bit-polynomial LCU reproduces the unscaled dCS matrix. Grouping rows by their leading bit reduces the normalization cost at large dimension, but at D = 256 the two full-matrix encodings gave only 0 and 11 gravity-led successes out of 96. Measuring the constrained state's single residual row increases the signal. On the scalar branch fixed 15-call amplification then exceeded its monotone range on 2,208 of 2,304 probes and failed all 96 runs. The same schedule succeeded 96/96 times on the gravity branch.

We used 960 direct queries per probe to choose among 1, 3, 5 and 15 calls per shot, then spent the remaining 64,320 queries on a separate estimate. This recovered both branches at the 1% criterion in all 384 adaptive runs at b = 100. The Schur solve is still classical.

Before the next run we freeze that policy. We will compare it with fixed 5 and 15 calls at D = 256, b = 30, 300, 1000, on both branches, with the original starts and 96 new seeds (2001–2096). The earlier pilot already supplied reference roots for these couplings. This checks transport of the rule, with no claim of blinding. We will also report the stricter 0.1% score.

## Results of the frozen comparison

At D = 256 each row below pools six equally sized conditions. Each search makes 24 probes and spends exactly 65,280 abstract calls per probe. Counts in the two hit columns refer to the relative complex error |z − z_ref| / |z_ref|, with z = Mω and the correct nearest branch required. We distinguish only two reference solutions. This criterion cannot exclude all overtones.

| Projected row | ≤ 1% | ≤ 0.1% | Simulated shots across 576 runs |
|---|---:|---:|---:|
| Fixed 15 | 288 | 212 | 60,162,048 |
| Fixed 5 | 480 | 361 | 180,486,144 |
| Adaptive | 480 | 406 | 160,469,504 |

The adaptive method ties fixed 5 at 1%. Its stricter score improves on fixed 5 in this grid. Fixed 15 sometimes performs better on the gravity branch. All three fail on the scalar branch at b = 30, even though no adaptive probe there leaves the monotone interval. The 96 repeats per condition quantify sampling variability. They do not represent 96 black hole configurations. A cell with 96/96 successes has a pointwise 95% Wilson interval of approximately [96.15%, 100%].

### A separate test of the search radius

At b = 30 the scalar start is about 0.0582 from the reference. The norm fit chooses the solution inside the probe circle. We repeated the six-step search with different radius schedules, retaining the same cost and start. Exact probabilities were used only for three diagnostic trajectories. All 288 stochastic trajectories used fresh seeds 3001–3096 and the adaptive policy.

| Radii, in order | Exact probability error | Median sampled error | ≤ 1% | ≤ 0.1% |
|---|---:|---:|---:|---:|
| .024, .018, .014, .010, .008, .006 | 6.304% | 6.318% | 0/96 | 0/96 |
| .060, .040, .025, .014, .008, .006 | 0.034% | 0.123% | 96/96 | 34/96 |
| .080, .050, .030, .018, .010, .006 | 8.152% | 7.989% | 0/96 | 0/96 |

The failure survives removal of shot noise. Several radii changed together, and we selected the additional schedules after inspecting the failure. The intermediate schedule is a diagnostic result. A prospective test should set the radius using measured fit quality and compare with classical continuation.

## Encoding and preconditioning

In the two-field Schwarzschild dynamical Chern–Simons (dCS) recurrence, write the row index as a binary sum. Its square contains only one-bit and two-bit monomials. Each LCU label selects a signed shift, a field permutation and bit predicates. Wraparound sets a failure flag. Label weights are computed classically from the frequency and polynomial coefficients. This avoids a table of matrix entries and an SVD in the encoding construction. We checked the projected blocks on every basis column up to D = 1024, with maximum entrywise error below 6 × 10⁻¹⁷ after normalization, and simulated preparation, selection and unpreparation on small superpositions. Reversible gate synthesis and coherent frequency arithmetic remain open.

At the D = 256 gravity-led root, scaling rows in dyadic groups reduces the LCU normalization from about 64,926 to 439 and increases labels from 100 to 380. The next singular value divided by normalization rises from 0.000032 to 0.000064. The raw LCU recorded zero successes of the measurement flag over all gravity probes at this dimension. The row-only shortcut needs the classical constraint solve.

For row-normalized T, we also tested left multiplication by inverses of diagonal blocks of T at the starting point. At D = 256 on the gravity branch the full inverse improves σ_next(PT)/‖PT‖ from 0.00249 to 0.459. With separate block encodings the relevant proxy σ_next(PT)/(4‖P‖) moves from 0.001422 to 0.001415. This omits the cost of implementing P. An improved ideal spectrum can therefore give no benefit in a product encoding. These are classical spectral diagnostics.

## Kerr–Newman check

We solved the separated equations classically at ℓ = m = 2, Q/M = 0.4, and a/M = 0, 0.1, …, 0.5. We tracked the two fundamental candidates from the spherical limit. The two spin descriptions each contain both physical branches. They are distinct from the scalar and gravitational fields of the dCS experiment.

| a/M | Gravity-led Mω | Electromagnetic-led Mω |
|---|---|---|
| 0 | 0.37843689 − 0.08939811i | 0.47992596 − 0.09644209i |
| 0.2 | 0.40991827 − 0.08861326i | 0.51504859 − 0.09557141i |
| 0.5 | 0.48158754 − 0.08516414i | 0.59042443 − 0.09118472i |

For the negative spin description all six grids agree to within 1.3 × 10⁻¹¹ of the finest run. At zero rotation a separate Reissner–Nordström continued fraction agrees within 10⁻¹². Agreement under refinement does not bound systematic errors. Independent comparison with a rotating coupled PDE solver is still open.

For positive spin, 46/72 original midpoint runs both reported solver success and agreed within 10⁻⁶ of the negative-spin reference. Linear extrapolation from previous roots increased that count to 51/72. Other normalization choices yielded 34–50/72. We retain all attempts. The instability could reflect poor conditioning, the choice of residual, or branch tracking. Its cause is unresolved.

## Interpretation and archive

The archive Coupled-QNM-Phase-KN.zip contains scripts, raw counts, trajectories, timing data, a figure, and eight passing tests. The 5,088 stochastic trajectories represent 1,972,305,536 ideal binomial samples and 7,971,471,360 abstract operator calls. Three exact-probability diagnostics, classical root solves and validation replays are excluded. There was no QPU execution. Classical state preparation already computes the residual used to simulate the probabilities. The banded classical dCS solver at D = 256 needed median times of 2.68 and 3.50 ms for the two branches in 21 timed repetitions each. No end-to-end quantum advantage has been established.

### Sources

- [Leaver (1990)](https://doi.org/10.1103/PhysRevD.41.2986), charged spherical limit.
- [Molina et al. (2010)](https://doi.org/10.1103/PhysRevD.81.124021), coupled dCS equations (2.8)–(2.9).
- [Dias, Godazgar and Santos (2015)](https://doi.org/10.1103/PhysRevLett.114.151101), coupled Kerr–Newman system.
- [Destounis, Cardoso and Hintz (2026), preprint](https://arxiv.org/abs/2610.07142), separated spectral equations.
- [Brassard et al.](https://arxiv.org/abs/quant-ph/0005055), amplitude amplification.
- [Gilyén et al.](https://arxiv.org/abs/1806.01838), block encodings and singular value transformations.
