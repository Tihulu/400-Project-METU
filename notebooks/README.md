
# VQE for oscillator and Schwarzschild-inspired Hamiltonians

**[Türkçe](README.tr.md)** · [2022 poster](../Project%20poster%20400.pdf) · [Slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Theory](../docs/model.md)

**Four qubits are the worked example on the poster.** The number of qubits is determined by the encoding. The 2022 project already considered a 16-state oscillator and a two-dimensional, 256-state system. Here you can try both and see why increasing the number of qubits changes the structure of the radial problem.

| Start here | What to try |
|---|---|
| **[Variable-width VQE](variable-width.ipynb)** | Run 4, 5, 6, 7 and 8 qubits. Compare two different eight-qubit Hamiltonians, examine entanglement and choose your own width and radius. |
| [The poster example](VQE.ipynb) | Work through the four-qubit derivation, SLSQP and SPSA, 39 radii and the crossing in the archived plots. |

Both notebooks include executed cells, tables and plots. To rerun them from the repository root in an activated Python 3.12 environment, use

```bash
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/variable-width.ipynb
```

Choose **Kernel → Restart Kernel and Run All Cells**. The notebooks run independently and offline after installation. The new experiments use noiseless statevectors on a CPU.

## What changes with the number of qubits?

The new variable-width experiment keeps the overlapping tensor factors in [the radial script](../hawkingrad.py#L32-L63) and changes the Fourier grid to $n=2^{q-2}$ points. The resulting matrices have $4n=2^q$ rows. This defines one extension of the example. It changes both the grid and the overlap between momentum terms.

| Logical qubits $q$ | Grid points $n$ | Nonzero Pauli terms | Exact $E_0(K_q)$ | Schmidt rank across the middle cut |
|---:|---:|---:|---:|---:|
| 4 | 4 | 8 | 0.196350 | 1 |
| 5 | 8 | 22 | 0.391338 | 2 |
| 6 | 16 | 64 | 0.784834 | 4 |
| 7 | 32 | 190 | 1.646325 | 4 |
| 8 | 64 | 568 | 3.285342 | 8 |

The four-qubit ground state is a product of single-qubit states. At five qubits the two groups on either side of the cut are entangled. At any fixed width the radius still multiplies the whole operator by a positive scalar, so one variational state can be reused throughout the sweep. The table gives model energies **before** radial scaling. The rows describe different operators.

## Which results come from the archive?

- **[Oscillator](../workingcopyofharmonicosc.ipynb).** `Hmtrx2D` has $16\times16=256$ basis states, which would fit on eight qubits. The saved spectrum comes from `numpy.linalg.eig`. The VQE calls use the 1D operator `Hp` with four Pauli factors. The eight-qubit VQE calculation in the new notebook is a separate experiment.
- **[Radial scan](../hawkingradipytsim.ipynb).** The stored code calls `aer_simulator` and `statevector_simulator`. Slide 13 introduces the four-qubit example and slide 14 names Aer.
- **Hardware provenance.** These records do not establish the number of qubits used in a physical processor job. A saved circuit paired with a backend and job result could establish its logical width. The transpiled layout would also identify the physical qubits. Device capacity alone does not identify either.

[Project overview](../README.md) · [Original contributions and license scope](../README.md#license) · [AGPL-3.0-only](../LICENSE)
