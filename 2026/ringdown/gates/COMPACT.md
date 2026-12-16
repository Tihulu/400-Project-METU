# A smaller circuit for the residual

The quantity driving the search is a probability on one flag qubit. A literal encoding of the radial matrix uses 10 CX gates in this construction. For the probability alone, 7 suffice. Including state preparation and majority readout, the compiled query uses 15 CX gates compared with 26 for the dense dilation.

This reduction has a substantial classical cost. At every trial frequency we compute the complete singular value decomposition (SVD) of a four-by-four matrix. Its smallest singular value and right singular vector already solve the fixed-frequency state minimization. A direct classical calculation is practical here. This experiment examines sensitivity to circuit structure and noise and establishes no quantum advantage.

## Two circuits from one decomposition

At a trial complex frequency, let $B=T/2=U\Sigma V^\dagger$. Each row of $T$ has unit norm, so $\|B\|_2\leq\|B\|_F=1$. The diagonal entries $s_j$ of $\Sigma$ lie in $[0,1]$. Define $D=\sqrt{I-\Sigma^2}$. With the flag first in the displayed tensor ordering and $j$ the two-qubit system basis index, the controlled rotations form

$$
R=\sum_{j=0}^3 R_y(2\arccos s_j)\otimes |j\rangle\langle j|
=\begin{pmatrix}\Sigma&-D\\D&\Sigma\end{pmatrix}.
$$

In [compact.py](../compact.py) the system is on wires 0 and 1. The target of Qiskit's [uniformly controlled Y rotation](https://quantum.cloud.ibm.com/docs/en/api/qiskit/qiskit.circuit.library.UCRYGate) is wire 2, supplied first in the instruction's wire list. The equations use the basis order $|q_2 q_1 q_0\rangle$.

The full circuit applies $V^\dagger$ to the system, then $R$, then $U$ to the system.

$$
W_{\rm full}=(I_2\otimes U)R(I_2\otimes V^\dagger)
=\begin{pmatrix}B&-UDV^\dagger\\UDV^\dagger&B\end{pmatrix}.
$$

Its upper-left block is exactly $B$. The unitary completion differs from the original dense dilation. In particular, there is no requirement that the other three blocks match those of the dense circuit.

The search uses $W_{\rm flag}=R(I_2\otimes V^\dagger)$, whose upper-left block is $A=\Sigma V^\dagger$. In the CSVs this encoder is called `flag`. Its search label is `compact`. It generally produces a different conditional system state. For any system density matrix $\rho$ and initial flag zero, its probability is

$$
A^\dagger A=V\Sigma^2 V^\dagger=B^\dagger B,\qquad
P(0)=\operatorname{Tr}(A^\dagger A\rho)
=\tfrac14\operatorname{Tr}(T^\dagger T\rho).
$$

Thus it measures the same ideal residual for every input state. Algorithms that consume the encoded output $B|\psi\rangle$ need the full version.

The [classical SVD](https://numpy.org/doc/stable/reference/generated/numpy.linalg.svd.html) supplies the gates in both variants. Each synthesis call has access to $4\min_j s_j^2$, the lowest possible cost at that trial frequency, as well as a minimizing state. The encoder returns only a circuit. No singular value, singular vector or exact probability is sent to the optimizer as a cost, a proposed state or a frequency target. The original classical QR preconditioner still guides the choice of probes.

## Resource audit

These values were compiled at the common starting points for both modes with basis RZ, SX, X, CX, seed 19, optimization level 1 and unrestricted connectivity. Depth includes the final measurements. The two-qubit state preparation uses six CX gates. A vote adds two CX gates from the flag to auxiliary wires 3 and 4.

| Encoding | Encoder CX | Three-qubit CX | Three-qubit depth | Five-qubit CX | Five-qubit depth |
|---|---:|---:|---:|---:|---:|
| Dense dilation | 18 | 24 | 109 | 26 | 109 |
| Full SVD | 10 | 16 | 72 | 18 | 72 |
| Flag only | 7 | 13 | 57 | 15 | 59 |

The SVD circuits use three CX gates for $V^\dagger$, four for the controlled rotations and, in the full circuit, three for $U$. These counts describe the present decompositions. Hardware routing, native gates and other compilations can change them. For background see [Bergholm et al. on uniformly controlled gates](https://doi.org/10.1103/PhysRevA.71.052330) and [Vatan and Williams on two-qubit gate synthesis](https://doi.org/10.1103/PhysRevA.69.032315).

[compact_checks.csv](compact_checks.csv) covers two modes, three parameter points, three encoders and two readouts. For each matrix comparison the phase comes from the full Hilbert–Schmidt inner product between the compiled and analytic unitaries. We apply a **single global phase** before checking blocks. Fitting each block separately would conceal relative phase errors. For eventual controlled use of an entire exported unitary, its global phase must be tracked because it becomes a relative phase under control.

- `operator_error` is the Frobenius distance from the compiled encoder to its analytic eight-dimensional unitary. `query_error` checks the complete compiled circuit against its logical circuit before measurement.
- `block_error` compares the upper-left block with its intended target. `literal_error` always compares with $B$. The maximum full-block discrepancy is $3.79\times10^{-14}$ or less. The flag-only literal discrepancy exceeds 1.45 on all six trial matrices.
- `gram_error` compares the upper-left block's Gram matrix with $T^\dagger T/4$. The largest flag-only error is below $1.46\times10^{-15}$. `probability_error` compares the decoded probability for the prepared state against its direct squared residual divided by four.
- `qasm_error` evaluates each start circuit after a strict OpenQASM 2 round trip. The eight [compact exports](compact_qasm/) complement the four dense start probes in [qasm](qasm/). The `file` field identifies the corresponding circuit. Other parameter points have no new exports. These are fixed logical probes for the [optional device protocol](README.md), with no hardware results.

## What changes under noise?

Consider any local trace-preserving channel $\mathcal E$ on the system after its last interaction with the flag. For their joint state $\rho_{fs}$,

$$
\operatorname{Tr}_s[(I_f\otimes\mathcal E_s)(\rho_{fs})]
=\operatorname{Tr}_s\rho_{fs}.
$$

Here $I_f$ denotes the identity channel. This follows from the Kraus completeness relation. The discarded $U$ and its local noisy gates can therefore leave the entire distribution of subsequent flag measurements unchanged. This argument assumes the same earlier operations, no additional coupling to the system and no noise such as idle decay caused by a longer schedule. The [controlled simulation](compact_stress.csv) found a largest full-versus-flag probability difference below $1.22\times10^{-16}$ across 72 matched comparisons. Different decompositions of operations **before** the last flag interaction can affect measurement probabilities, as the dense circuit illustrates.

The table reports the fitted-state zero probability and predicted separation in sampling standard deviations for the fitted state versus a 5% frequency offset. Each calculation uses the [same two candidates, channel and resolution formula](README.md) with majority readout and 1% independent assignment errors. The model budgets 9,216 shots per candidate. We computed the probabilities from density matrices without drawing additional shots.

| Mode | Per-CX mixing | Dense fitted probability | Flag fitted probability | Dense separation | Flag separation |
|---|---:|---:|---:|---:|---:|
| 220 | 0.001 | 0.009856 | 0.005272 | 0.284 | 0.322 |
| 221 | 0.001 | 0.009883 | 0.005272 | 0.084 | 0.096 |
| 220 | 0.005 | 0.046312 | 0.024629 | 0.205 | 0.144 |
| 221 | 0.005 | 0.046438 | 0.024629 | 0.060 | 0.043 |

A lower background does not guarantee better discrimination. At mixing 0.005 the dense circuit distorts the contrast upwards. In mode 220 the gap rises from about 0.000355 with ideal CX gates to 0.000637. The compact gap stays closer to the ideal value at 0.000330, yet its gap divided by its sampling uncertainty is smaller. This fixed-point comparison cannot predict the endpoint of a joint search. The 0.005 compact cases belong only to this control.

## Reproduce

From the directory containing `compact.py`, use the pinned Python environment.

```bash
python gates/compact_checks.py
python tests/test_compact.py
```

The tests also exercise rank-deficient, degenerate and non-normal inputs. They verify the measurement map and unitary of each compact export, evolve the exported start circuits independently with a gate-by-gate partial trace, and check agreement with the dense control archive. Neither script submits jobs or updates an optimizer.
