# Cost of Schur-free Kerr–Newman filters · 17 December 2026

## Protocol

Retain the angular component preparation and the fixed ten-round search from SCHUR-FREE.md. Run ℓ = m = 2, negative spin description, Q/M = 0.4, both branches, spins 0.20, 0.30, 0.35, 0.40, 0.45, 0.50. Use 24 fresh independent streams per cell (9001–9024), 64 shots at each of 100 probes. No target eigenvalue enters a proposal. All spin values have been seen before. Compare six arms at equal shots, recording unequal gate work.

1. Original zero-phase clock with the dense T/8 oracle.
2. Row preparation with one padding qubit, T/4 and half the clock length.
3. Fixed-point Chebyshev QSP on each of the dense and row encodings.
4. A randomized rational response on both encodings, with the expected cost of random walk lengths included.

Rows have unit norm. Without padding the row oracle encodes T/√8 up to irrelevant left diagonal phases. Set the response curvature near singular value zero to match that of the original filter, with odd-degree rounding for QSP. Use fixed-point parameter c = 2.5. Retain the original gate implementation and also price a common improved phase decomposition. Report both complex errors, near-opposite-branch outcomes, logical CNOTs and limitations. A joint hit requires relative errors ≤1% in both Mω and λ and the intended nearer frequency. Repeat at 0.1%. We do not prespecify statistical equivalence or a quantum speedup.
