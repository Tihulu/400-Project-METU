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

## Transfer result

The six new spins and both mode families give 12 physical configurations. Each cell has 48 independent seed streams. The two policies use different streams, 64 samples per point, and one hundred angular or radial probes per search. Both z = Mω and λ must meet the relative tolerance, with the intended nearer frequency.

| Policy | Gravity ≤1% | Electromagnetic ≤1% | Both branches pooled ≤1% | Pooled ≤0.1% | Mean logical CNOTs |
|---|---:|---:|---:|---:|---:|
| Original nodal | 269/288 | 255/288 | 524/576 | 74/576 | 535,473,920 |
| Branch-specific | 254/288 | 282/288 | 536/576 | 142/576 | 365,100,800 |

The gate count falls by 31.82% under equal weighting of the two branches. All savings come from the gravity-led schedule (486,763,520 to 146,017,280). Its primary success count falls by 15. The electromagnetic branch improves by 27 at unchanged cost (584,184,320). The pooled primary change is +2.08 percentage points, with an approximate stratified 95% interval [−1.00, +5.17]. The strict change is +11.81 points [7.38, 16.23]. The intervals describe independent seed variation on this grid. They are exploratory, without multiplicity adjustments. The primary pooled result does not establish superiority or equivalence.

The modal 32-node classical roots from fixed starts agree with the 64-node collocation references to within 1.22 × 10⁻¹³ in absolute complex frequency across the new grid. Both formulations share the physical equations and angular solver. This is a numerical cross-check, not an external validation of the physics.

## Independent proof check

The earlier Ω(n^4.5) estimate survives for a **fixed-contrast singular-plane filter**, first-kind row-normalized nodal collocation and an explicit, unpruned dense row encoder. It is not a bound for an end-to-end search. A second proof uses localized even trigonometric polynomials to bound each row norm below by a constant times n² |a₂(xᵢ)|. On any fixed-dimensional space of polynomials y = a₂² P the residual is divisible by a₂. Min–max then gives σⱼ↑ = O(n⁻²) for every fixed index j counted from the bottom. The earlier nearby-node proof gives the same exponent.

In one fixed singular plane put θ = asin(σ/√n). A product of d signal rotations and signal-independent operations has state-path speed at most d by the product rule. Starting in the acceptance subspace and reaching acceptance at most 1/2 requires an angle of at least π/4. Thus d ≥ π/(4θ), improving the previous numerator 1−1/√2. At n = 256 and the 1% offset the median conditional floor across the initial 12 cases rises from 2.20 × 10¹¹ to 5.89 × 10¹¹ logical CNOTs per filter. This does not price an ordinary frequency search. The proof assumes a fixed test, a fixed input in the plane and separate row-oracle calls.

The 55-digit cross-check used an independently implemented angular polynomial reduction and radial derivatives, for the two branches at a/M = Q/M = 0.4. The smallest value at the unshifted frequency can be dominated by rounding. The earlier diagnostic uses the second-smallest value there, and the smallest value at a 1% shift. Their stability is confirmed only for the sizes and spin checked.

## What changes with the representation

1. An orthonormal cosine transform is a unitary control. Singular values are unchanged. Division of mode k by max(1,k)² or using twice-integrated Chebyshev polynomials is an invertible, nonunitary trial-coordinate change. The finite roots are unchanged in exact arithmetic, while numerical conditioning, solver paths and input weights change.
2. With the same fixed normalized-row encoding, the n = 256 median smallest encoded value at the offset rises from 1.98 × 10⁻⁷ to 1.34 × 10⁻³ after degree scaling. Its median constant-input weight falls from 0.737 to about 4 × 10⁻¹³. This explains why one cannot price a weighted observable by a single singular plane. An offline scan over degrees 2^k−1 found positive 0.10 probability contrast in all 12 cases, with median first tested degrees 4,194,303 (nodal) and 575 (scaled). This comparison uses two known points, foregrounds the entire weighted spectrum and does not include discovery of a root. It is not a speedup factor. The calculation uses stable half-angle arithmetic at large degree.
3. An ultraspherical residual projection is a different discretization. After compactification and endpoint cancellations the derivative coefficients have degrees at most 6, 5 and 2. In the C⁽²⁾ coefficient basis the operator has at most four diagonals below and eight above the main diagonal. At the offset it gives a 45.7-fold increase in the n = 256 median smallest encoded value. At the reference its second-smallest value improves only 1.43-fold. Alternating smooth high-index envelopes provide a separate O(n⁻²) upper bound on the second-smallest singular value in this formulation. A two-vector witness was evaluated up to n = 8,192. This is a bound on a restricted map, not a full SVD of that size.

## Classical comparison and interpretation

A fixed-bandwidth radial solve is O(n) per residual at fixed precision, excluding angular work and the root iteration count. On the new grid the optimized modal CPU solver at eight radial and four angular nodes per component met the target on all 12 configurations. The median time over five timed repeats per configuration after a warm-up was 5.42 ms. The worst relative frequency error was 4.20 × 10⁻⁵. This is machine-specific. In the earlier-grid classical control, some nodal searches went to unintended roots or failed to converge as n changed. All failures are retained.

The explicit dense filter therefore has no demonstrated asymptotic or practical advantage. For the modal operator even a diagonal-shift encoding with bounded normalization still faces a conditional Ω(n²) signal-call requirement when resolving the second-smallest value with fixed contrast. A general no-go claim would be unjustified. A different observable, physical prior or preconditioner can evade that premise.

All 2,880 sampled trajectories (18,432,000 ideal shots) are simulations. The 12 initial radial QASM probes were also simulated gate by gate. No hardware run, end-to-end large-n quantum solve or direct strain analysis was performed. The archive includes checks, proofs, numerical data and failure logs. The public release remains unchanged.

### Reading

- [Destounis, Cardoso and Hintz, separated Kerr–Newman equations](https://arxiv.org/abs/2610.07142).
- [Olver and Townsend, ultraspherical spectral method](https://doi.org/10.1137/120865458).
- [Wang, Samson and Zhao, integration-based collocation](https://arxiv.org/abs/1305.2041). Our integrated coordinates are a separate construction.
- [Yoder, Low and Chuang, fixed-point polynomial filters](https://doi.org/10.1103/PhysRevLett.113.210501).
