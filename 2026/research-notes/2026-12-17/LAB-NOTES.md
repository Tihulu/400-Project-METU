# Coupled QNM research log · 17 December 2026

Working notes on the 2026 research branch. The public release and home page remain unchanged.

## Before the new experiments

The previous two-field pilot used a classical Schur complement to construct the trial state. This already supplies the complex residual. The coherent binary test used a calibrated offset and an ideal dense dilation. Its query reduction cannot be quoted as a speedup for finding a frequency.

We will keep the corrected dCS starts (0.38 − 0.09i and 0.48 − 0.10i), b = 100, dimensions 64 and 256, and 1,566,720 shots per search. We will compare phase-sensitive and norm measurements, track the cost of preconditioning including normalization, and test whether the recurrence can be encoded by index arithmetic. Kerr–Newman is a separate coupled PDE benchmark. Any initial limiting-case or operator checks will be identified as such.

## First checkpoint

The comparison now fixes 1,566,720 calls to U or its inverse per trajectory. The original fixed-shot plan would have given the amplified arms 15 times the call budget. This amendment gives 1,566,720 samples to each direct arm and 104,448 to each amplified arm. We added the amplified norm control after inspecting the phase experiment. Treat all comparisons as exploratory.

At D = 256 on the gravity-led dCS branch the 1% criterion gives 59/96 for norm, 35/96 for phase, 95/96 for amplified phase and 96/96 for amplified norm. The readout and local fit vary together. The paired controls implicate amplification, with no evidence here of a gain from phase alone.

The classical baseline for Kerr–Newman has changed. [Destounis, Cardoso and Hintz (2026)](https://arxiv.org/abs/2610.07142) describe a separated formulation of the gravitoelectromagnetic problem. We implemented their equations (5)–(24) using collocation. On the first grid the negative spin description converged in 72/72 calls to the root solver and the positive one in 52/72. These are repeated discretizations of 12 targets. We retain all failures and will check conditioning and initialization separately.
