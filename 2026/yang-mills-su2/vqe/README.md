# Five-qubit benchmark on one open cube

This is a noiseless CPU state-vector experiment with an exact real-amplitude
ansatz. It uses NumPy, SciPy and the shared SymPy spin-network construction in
`../cube_reference/cube.py`. Run from the project root.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python vqe/cube_vqe.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python vqe/test_vqe.py
```

The first command regenerates the three CSV files. Use `--out another_folder`
to keep the original results, or `--x 0.5 1 4` to change the couplings.
The tests reconstruct the Pauli operator, check all 31 derivatives against
finite differences, repeat a variational calculation and replay the saved angles.

## Encoding and ansatz

We use the dimensionless operator
\(h=x\sum_\ell j_\ell(j_\ell+1)/2 - \sum_p \operatorname{Tr}_f U_p/x\)
with \(x=g_0^2\), fundamental trace 2 at identity, and \(j_{\max}=1/2\).
Each vertex is trivalent and its singlet has zero or two occupied links.
The resulting cycles have five independent binary labels because
\(12-8+1=5\). In the face order of the reference code, bit \(k\) selects
face \(k\) for \(0\le k<5\). XOR the selected boundaries to get the twelve
link occupations. Selecting all five produces the omitted face. We explicitly
verify bijectivity against the singlet basis. All 32 computational states
obey Gauss's law.

For a Pauli word \(P\) the coefficient is \(\operatorname{Tr}(Ph)/32\).
We reconstruct the Hamiltonian once from the 61 nonzero Pauli terms and
evaluate expectations by dense multiplication. There is no sampling noise.
Pauli words are written from bit 4 through bit 0.

A circuit starts at a reference bitstring \(r\). For each other bitstring
\(b\) in ascending order it rotates only the pair \((r,b)\) with the real
two-level matrix \(R_y(\theta_b)\). This can be implemented by a reversible
bit permutation mapping the pair to neighbors, one four-control rotation,
and the inverse permutation. The code simulates the pair rotation directly.
The remaining reference amplitude is the product of previous cosines.
Each new amplitude equals that remaining amplitude times
\(\sin(\theta_b/2)\). Thus 31 angles cover all normalized real states,
at an exponential cost in qubit count.

## Optimization and limitations

BFGS with exact reverse-mode gradients minimizes the ground energy from
three independent small random starts at the vacuum anchor. VQD adds
\(\beta |\psi_0\rangle\langle\psi_0|\) to the Hamiltonian, with
\(\beta=2\|h\|_\infty+1\) above the spectral width by the row-sum bound.
The six excited starts use one plaquette each. We select the lowest objective
at each stage and evaluate both energies using the original operator.
Only then do we diagonalize it for comparison. The first excited state may
be degenerate. The residual checks compare energies and the eigenvalue
equation without imposing any particular eigenvector in that eigenspace.

| x | VQE/VQD gap | Absolute discrepancy from diagonalization |
|---:|---:|---:|
| 1 | 2.3130679853 | 1.8 × 10⁻¹⁵ |
| 2 | 3.2305905003 | 1.3 × 10⁻¹⁵ |
| 4 | 6.0310673254 | 9.8 × 10⁻¹⁵ |
| 10 | 15.0019996964 | 1.8 × 10⁻¹⁵ |

These roundoff-level energy differences apply to the bundled run only.
The maximum eigenvector residual was below 6.8 × 10⁻⁸. All selected BFGS
runs returned status 0 with a gradient tolerance of 5 × 10⁻⁸.
`vqe.csv` records energies, errors, squared overlaps, selected anchors and
iterations. `angles.csv` stores angles in radians. `pauli.csv` stores each
coefficient. Machine and library differences can change the selected start.

This calculation checks the variational method inside one truncated model.
Subtracting two variational energy estimates gives no general lower bound
on their difference. An imperfect deflation state can also shift the
excited energy. No hardware run, quantum advantage or continuum extrapolation
is implied.
