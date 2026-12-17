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
