# Radial discretization and quantum filter cost · 17 December 2026

## Plan before collecting the new comparisons

The earlier FILTERS.md estimate concerns one filter on a normalized nodal matrix with a specified contrast. This audit checks the proof, reproduces selected singular values independently at high precision, and changes the radial representation without changing the physical target. We will separate an invertible right transformation, which leaves finite-dimensional roots unchanged, from a change of test space or discretization, which can move the roots.

Use Q/M = 0.4, ℓ = m = 2, negative spin description, both physical branches and a/M = 0.20, 0.30, 0.35, 0.40, 0.45, 0.50. Track the second-smallest singular value near the reference and the smallest at z → 1.01 z with λ recomputed. Use n = 8 through 256 by powers of two where numerically practical. The earlier reference tables are for offline scoring and diagnostics. Control the effect of a unitary change of coordinates, compare scaling by Chebyshev degree and integration of Chebyshev modes twice, and try a separate coefficient-space formulation.

Use the same explicit row encoding for comparison. Record both filter resolution and right-vector overlap before any speedup claim. A matrix diagnostic does not establish a successful measurement-driven search. Any later finite-shot tests on these previously studied spins are exploratory. Keep the public site and the main README unchanged.
