# Radial discretization and quantum filter cost · 17 December 2026

## Plan before collecting the new comparisons

The earlier FILTERS.md estimate concerns one filter on a normalized nodal matrix with a specified contrast. This audit checks the proof, reproduces selected singular values independently at high precision, and changes the radial representation without changing the physical target. We will separate an invertible right transformation, which leaves finite-dimensional roots unchanged, from a change of test space or discretization, which can move the roots.

Use Q/M = 0.4, ℓ = m = 2, negative spin description, both physical branches and a/M = 0.20, 0.30, 0.35, 0.40, 0.45, 0.50. Track the second-smallest singular value near the reference and the smallest at z → 1.01 z with λ recomputed. Use n = 8 through 256 by powers of two where numerically practical. The earlier reference tables are for offline scoring and diagnostics. Control the effect of a unitary change of coordinates, compare scaling by Chebyshev degree and integration of Chebyshev modes twice, and try a separate coefficient-space formulation.

Use the same explicit row encoding for comparison. Record both filter resolution and right-vector overlap before any speedup claim. A matrix diagnostic does not establish a successful measurement-driven search. Any later finite-shot tests on these previously studied spins are exploratory. Keep the public site and the main README unchanged.

## First diagnostics and finite-count protocol

High-precision code reproduced the earlier active probes at spin 0.4 to within 1.97 × 10⁻¹¹ relative across both branches and n = 8, 16, 32, 64. A unitary cosine change preserves the spectrum. Degree scaling and integration change the singular values substantially. At the 1% offset the overlap of a constant input with the least singular direction can fall nearly to zero. This makes filter-only cost estimates unsuitable as proxies for full-search performance.

We will use six exploratory arms with 24 seeds per cell (12001–12024), 64 shots at each of 100 probes. Retain the angular input, angular schedule, initial values and radius rules of the preceding study. Use the same two 8 × 8 operators and six spins. Test nodal, degree scaling, twice integrated and ultraspherical projection with the original QSP schedule. Two additional arms reduce the baseline radial length parameter L by 8 on gravity and 4 on EM for degree scaling, and by 2 on both branches for projection. These are exploratory choices after looking at the initial singular values. Use the coefficient state e₀ for a constant function in coefficient space. Score only after sampling. Original and strict targets require ≤1% and ≤0.1% on both complex quantities and the nearer intended frequency.

## First 1,728 stochastic searches

The original nodal schedule reached 266/288 joint hits. Changing only the radial coordinates gave 43/288 with degree scaling and 34/288 with integration. Rescaling the radial QSP length raised the degree-scaled outcome to 213/288. Ultraspherical projection reached 259/288 at full length and 197/288 at half radial length. The 1% score includes λ. These are exploratory runs.

The two branches respond differently. Degree scaling with shortened filters reached 123/144 on the gravity branch. Full-length projection reached 140/144 on the electromagnetic branch. To check for transfer, freeze these as a two-branch policy. Compare against the original nodal schedule at six new spins (0.22, 0.25, 0.32, 0.38, 0.42, 0.48) with 48 independent streams per cell (13001–13048), 64 shots per probe, retaining initial guesses and the 1% and 0.1% targets. Compute classical references for scoring independently by continuation. No retuning on the second grid.
