# VQE for oscillator and Schwarzschild-inspired Hamiltonians

**[Türkçe](README.tr.md)** · [2022 poster](../Project%20poster%20400.pdf) · [Slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Theory](../docs/model.md)

**Four qubits are the worked example on the poster.** The number of qubits is determined by the encoding. The 2022 project already considered a 16-state oscillator and a two-dimensional, 256-state system. Here you can try both and see why increasing the number of qubits changes the structure of the radial problem.

| Start here | What to try |
|---|---|
| **[Start here · From bases to a device](bases-to-device.ipynb)** | Derive the Fourier matrix, project onto Pauli strings and recover an energy from counts. Run the entire example offline and inspect the optional IBM code. |
| **[Variable-width VQE](variable-width.ipynb)** | Run 4, 5, 6, 7 and 8 qubits. Compare two different eight-qubit Hamiltonians, examine entanglement and choose your own width and radius. |
| [The poster example](VQE.ipynb) | Work through the four-qubit derivation, SLSQP and SPSA, 39 radii and the crossing in the archived plots. |

## Read or rerun the experiments

[Interactive guide](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#guide) · [Short Python example](../web/vqe_example.py) · [Compare the saved scans](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#runs)

The three notebooks include saved outputs. In **[From bases to a device](bases-to-device.ipynb)**, each code cell follows the equation it implements. Sections 1–3 compare the oscillator with the discrete Fourier grid, 4–6 build and solve the Pauli operator, 7–9 train and measure the circuit, and 10 tests the radius sweep. Try changing the relative phase [in your browser](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#step-2) before opening section 3.

From the repository root in an activated Python 3.12 environment, run

```bash
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/bases-to-device.ipynb
```

Choose **Kernel → Restart Kernel and Run All Cells**. After installation, each notebook runs independently on a CPU. Statevector expectations, finite sampling and compilation for a simulated device exercise different parts of the calculation. The saved runs use no physical processor.

<a name="ibm" id="ibm"></a>

## Optional IBM environment

Use a **separate** Python 3.12 environment for the IBM Runtime dependencies. The IBM Cloud SDK needs a different version of `python-dateutil` from the default environment. From a new terminal at the repository root, install [requirements-ibm.txt](requirements-ibm.txt) alone.

```bash
python3.12 -m venv .venv-ibm
source .venv-ibm/bin/activate
python -m pip install -r notebooks/requirements-ibm.txt
python -m jupyterlab notebooks/bases-to-device.ipynb
```

Leave `SEND_TO_QPU = False` for the first run. Section 9 uses an asymmetric probe to test the readout mapping after routing. For an actual job, [configure IBM access](https://quantum.cloud.ibm.com/docs/en/guides/initialize-account) outside the notebook, check your quota and costs, then enable submission and execute that cell **once**. Run the separate result cell in the same session. Restore `False` before saving. Keep the device, job ID, physical layout, shots and counts with the experiment. Keep account credentials private.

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
