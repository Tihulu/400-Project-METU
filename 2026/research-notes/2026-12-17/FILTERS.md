# Cost of Schur-free Kerr–Newman filters · 17 December 2026

## Protocol

Retain the angular component preparation and the fixed ten-round search from SCHUR-FREE.md. Run ℓ = m = 2, negative spin description, Q/M = 0.4, both branches, spins 0.20, 0.30, 0.35, 0.40, 0.45, 0.50. Use 24 fresh independent streams per cell (9001–9024), 64 shots at each of 100 probes. No target eigenvalue enters a proposal. All spin values have been seen before. Compare six arms at equal shots, recording unequal gate work.

1. Original zero-phase clock with the dense T/8 oracle.
2. Row preparation with one padding qubit, T/4 and half the clock length.
3. Fixed-point Chebyshev QSP on each of the dense and row encodings.
4. A randomized rational response on both encodings, with the expected cost of random walk lengths included.

Rows have unit norm. Without padding the row oracle encodes T/√8 up to irrelevant left diagonal phases. Set the response curvature near singular value zero to match that of the original filter, with odd-degree rounding for QSP. Use fixed-point parameter c = 2.5. Retain the original gate implementation and also price a common improved phase decomposition. Report both complex errors, near-opposite-branch outcomes, logical CNOTs and limitations. A joint hit requires relative errors ≤1% in both Mω and λ and the intended nearer frequency. Repeat at 0.1%. We do not prespecify statistical equivalence or a quantum speedup.

## First results and replication protocol

On 288 searches per arm the clock/dense baseline reached 256 joint hits. Row QSP reached 261, dense QSP 273, clock/row 258. The rational variants reached 157 (dense) and 175 (row). Under curvature matching their ideal response is identical as a function of the original singular value. The difference in the two rational hit counts is sampling variation from separate streams. All 24 initial-point block and filter checks agreed within 1.5 × 10⁻¹¹.

Before replication we select the row QSP candidate for an equal-shot check against the clock/dense baseline. We also give the rational row policy 144 shots per point to approximately match the expected gate budget of row QSP at 64 shots. Run 48 streams per cell (10001–10048) and keep all other parameters fixed. The two comparisons address different questions. We will not infer equal accuracy from a nonsignificant difference.

## Replication checkpoint

The baseline delivered 537/576 joint hits, versus 523/576 for row QSP at 64 shots. At comparable logical CNOT cost, rational row filtering at 144 shots delivered 455/576 hits, with more strict hits (87 versus 77 for row QSP). The lower 1% score prevents a simple equal-accuracy claim. A separate follow-up doubles row QSP shots to 128 per point, using 48 fresh streams per configuration (11001–11048), without changing the filter. This is a cost–accuracy tradeoff evaluated after the replication.

## Final comparison

| Circuit | Shots per probe | Hits ≤1% | Hits ≤0.1% | Mean logical CNOTs per search |
|---|---:|---:|---:|---:|
| Dense clock, common phase compiler | 64 | 537/576 | 64/576 | 4.412 billion |
| Row QSP | 64 | 523/576 | 77/576 | 535 million |
| Row rational | 144 | 455/576 | 87/576 | 535 million expected |
| Row QSP, follow-up | 128 | 551/576 | 141/576 | 1.071 billion |

Increasing the row QSP budget yielded an observed 95.66% joint score. Compared with 93.23% for the clock, the change is +2.43 percentage points. An approximate stratified 95% interval is [−0.19, +5.05] points. The interval quantifies seed variation only, without adjustment for exploratory selection. This is not a proof of equality or superiority. The analogous strict-score change is +13.37 points [9.03, 17.71].

Relative to the original 6.310 billion CNOT clock, the 128-shot QSP follow-up reduces the count by a factor of 5.89. Relative to the clock with the same improved phase synthesis, the factor is 4.12. This is a circuit-to-circuit comparison. No quantum advantage over classical solving is established.

The classical solver at the same 8 × 8 grid met the 1% criterion in all 12 configurations, with median time about 10.34 ms across 11 timed repeats per setting on a shared CPU. The largest of the two relative errors over all 12 configurations was 0.01181%. The 16-node radial / 8-node angular grid missed both intended targets at spin 0.5 despite small residuals. The 32- and 64-node radial grids passed in all 12 configurations. These are local timings, with no hardware comparison.

## Filter definitions and accounting

The zero-bin baseline has probability [sin(Lθ)/(L sin θ)]² with sin θ = σ/8. The original implementation costs 452 CNOTs per controlled walk. Gray-code phase synthesis reduces this to 316. Row unpreparation of conjugate unit rows yields T/√8 up to left row phases. A padding qubit gives T/4 for the half-length clock. We exploit the normalization already present in the angular and radial discretization. Both encoders still load dense tables.

For each alternative scale α define x = σ/α and K = (L²−1)(α/8)²/3. The near-zero target is 1−Kx². Chebyshev fixed-point QSP uses the failure probability

    [T_m(cosh(c/m) √(1−x²))/cosh(c)]²,   c = 2.5,

where T_m denotes the Chebyshev polynomial. We round √(Kc/tanh c) to an odd degree. This matches the quadratic coefficient approximately. Rotations use the fixed-point sequence of Yoder, Low and Chuang. QSP needs only six qubits with our row encoder, at the price of long coherent sequences.

For the rational response draw two independent geometric variables with success probability q = 2/(1+√(1+2K)). Set k equal to their absolute difference and r = 1−q. Alternating the two reflections gives conditional acceptance cos²(k asin x), using the complement of the output projector after an odd number of calls. Averaging the geometric characteristic functions gives

    p(x) = [1 + 1/(1+4r x²/q²)]/2,
    E[k] = 2r/(1−r²),    E[max(k−1,0)] = E[k]−2r/(1+r).

The 1/2 background reduces contrast. This is randomized filtering without a free inverse oracle. We sampled the marginal Bernoulli distribution, using expected work with unbounded length tails. The simulator uses polynomial doubling for all three probability models. No exact solution is supplied to the optimizer. Repeating the rational arm with more shots did not recover the 1% performance of QSP at comparable expected CNOT budget.

The archive contains 4,032 stochastic searches, 34,099,200 simulated shots, all probe counts, eight OpenQASM examples, and eight passing tests. No gate noise, routing, fault tolerance, arbitrary-angle synthesis, QPU execution or external rotating-PDE validation is included.

## Conditional scaling result

This is a derivation for this implementation. It does not exclude other quantum algorithms for black holes. The resolution study varies the radial dimension n at fixed physical parameters and a fixed trial pair. It does not assume that a fixed physical tolerance requires sending n to infinity.

### A bound from the discretization

Let x be the Chebyshev coordinate and let the compactified, rescaled differential expression be a(x) y″ + b(x) y′ + c(x) y. Here a(x) denotes a coefficient, distinct from the spin. The coefficients in operators.py are rational in x for fixed complex frequency and separation constant. Clearing denominators leaves polynomials, with a not identically zero. This only multiplies each normalized row by a unit-modulus phase. Assume no pole at an interior node and no zero row.

At n first-kind Chebyshev roots, write D for the first derivative matrix and M = diag(a)D² + diag(b)D + diag(c). Put T = row_normalize(M). For distinct i and j, the interpolation identities give

    D_ij = (w_j/w_i)/(x_i−x_j)
    (D²)_ij = 2 D_ij [D_ii − 1/(x_i−x_j)]
    w_i = (−1)^i sin((i+1/2)π/n).

These follow by differentiating the cardinal polynomials. Choose two other nodes j,k adjacent on opposite sides of i, or the next two on the same side at either extreme. Their sine ratios to node i are bounded above and below by positive constants. Thus both off-diagonal derivatives have magnitude at least c₀ n. The two reciprocals 1/(x_i−x_j) and 1/(x_i−x_k) differ by at least c₁ n. In the interior this follows from opposite signs and the maximum spacing π/n. At the two extreme nodes the spacings are proportional to n⁻² and their ratio tends to three.

Divide M_ij and M_ik by the corresponding derivative entries and subtract. This cancels b and the diagonal derivative contribution, leaving −2a(x_i) times the reciprocal difference. Consequently the Euclidean norm of row i is at least c₂ n² |a(x_i)|, with constants independent of n.

Take the fixed two-dimensional polynomial space y = a³(p + qx). For sufficiently large n differentiation at the nodes is exact on this space. Each term of a y″ + b y′ + c y is divisible by a, with quotient uniformly bounded for |p|² + |q|² = 1. The normalized residual is O(n⁻²) at every node, including nodes with a = 0 where the numerator vanishes. The sampled vector norm is bounded below by a constant times √n, since the Chebyshev-weighted Gram matrix of a³ and xa³ is positive definite. The singular-value min–max principle now implies

    σ_min(T) ≤ σ_second-smallest(T) = O(n⁻²).

This upper bound on the second-smallest value does not assume a true eigenfrequency or simple root. It describes a resolution-dependent small-singular-value problem in these coordinates.

### What follows for these circuits

The explicit row circuit has scale √n. The two values above therefore map to x_s = σ/√n = O(n⁻⁵ᐟ²). Suppose a filter must retain unit amplitude at zero and reduce probability to at most 1/2 at x_s. A bounded QSP amplitude in θ = asin(x_s) has trigonometric degree at most the number m of encoding calls. Bernstein's inequality implies

    m ≥ (1 − 1/√2) / asin(x_s).

The row circuit uses exactly 2n(n−1) CNOTs per call for n a power of two with no pruning. Its explicit implementation therefore costs Ω(n^4.5) CNOTs for this fixed-contrast task. This count assumes separately executed oracle calls. A change of basis, preconditioning, joint synthesis, or bypassing this contrast requirement could change the conclusion. The clock response also requires length Ω(1/x_s) for a fixed drop. For the randomized filter a drop to 1/2 occurs only asymptotically. Even a drop to 3/4 requires mean length Ω(1/x_s) by the explicit response below.

An ordinary dense classical residual at fixed trial parameters takes O(n³) arithmetic operations by elimination or SVD. Finding a complete root has additional iteration costs for both approaches. Comparing these exponents gives no case for asymptotic advantage for the specified dense filter subroutine. It is not a wall-clock crossover theorem for all QNM solvers. A search can use smaller differences, several probes, or a different observable. No necessity of the stated contrast for every successful search has been proved.

### Numerical check

We evaluated the radial matrix at six spins and two branches, using the same fixed fine-grid frequency for all radial sizes. At the offset z → 1.01 z, λ is recomputed at 13 angular nodes. All SVD diagnostics are offline. Across 12 configurations the median second-smallest normalized value near the reference fell from 0.05326 at n = 8 to 0.00001131 at n = 256. At the offset the median smallest normalized value fell from 0.001049 to 0.0000001982. The conditional QSP cost floor at the latter point is about 2.20 × 10¹¹ CNOTs per filter at n = 256. This is a calculated bound for the contrast task, not a run of that circuit.

## Sources

- [Destounis, Cardoso and Hintz, separated Kerr–Newman equations](https://arxiv.org/abs/2610.07142).
- [Yoder, Low and Chuang, fixed-point quantum search](https://doi.org/10.1103/PhysRevLett.113.210501), especially Eq. (11).
- [Gilyén et al., singular value transformation](https://arxiv.org/abs/1806.01838).
- [Weideman and Reddy, differentiation matrices](https://doi.org/10.1145/365723.365727).
- [Queffélec and Zarouf, Bernstein's inequality](https://arxiv.org/abs/1903.10801).
