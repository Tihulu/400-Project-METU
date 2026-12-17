# Coupled QNM research log · 17 December 2026

Working notes on the 2026 research branch. The public release and home page remain unchanged.

## Before the new experiments

The previous two-field pilot used a classical Schur complement to construct the trial state. This already supplies the complex residual. The coherent binary test used a calibrated offset and an ideal dense dilation. Its query reduction cannot be quoted as a speedup for finding a frequency.

We will keep the corrected dCS starts (0.38 − 0.09i and 0.48 − 0.10i), b = 100, dimensions 64 and 256, and 1,566,720 shots per search. We will compare phase-sensitive and norm measurements, track the cost of preconditioning including normalization, and test whether the recurrence can be encoded by index arithmetic. Kerr–Newman is a separate coupled PDE benchmark. Any initial limiting-case or operator checks will be identified as such.
