# Four-qubit VQE in a Schwarzschild-inspired model

**[Türkçe](README.tr.md)**  ·  **[Jupyter walkthrough](notebooks/VQE.ipynb)**  ·  [Research poster](Project%20poster%20400.pdf)  ·  [18 slides](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf)  ·  [Derivation](docs/model.md)  ·  [Reproduce the results](#reproduce-the-results)

**Çağıl Benibol** · Department of Physics, Middle East Technical University · 2022  
Project advisor · Dr. Osman Barış Malcıoğlu

**Can a four-qubit circuit recover the ground energy of a Hamiltonian that depends on radius?** This METU 400 project starts with the harmonic oscillator, where the answer is known, then uses a discrete momentum operator to explore a model motivated by Schwarzschild geometry. The variational quantum eigensolver (VQE) adjusts a circuit to lower its energy. Direct diagonalization provides an independent check.

The key to the radius scan is that **the energy changes, but the ground state stays the same**. In the poster model, radius multiplies the entire matrix by a positive number. That makes all 39 radii a useful test of whether the classical and quantum calculations are solving the same problem.

![Left, energy for the poster, doubled and cumulative operators. Right, best energy error for SLSQP and SPSA on one fixed operator.](reproduction/reference/comparison-en.svg)

**A** compares the exact minima of the poster model, the same model with doubled coefficients, and the archived loop with its cumulative scaling. **B** shows the best energy error seen so far in a new Qiskit statevector run. The [original Aer plots](#reading-the-2022-plots) are preserved below.

## Reproduce the results

Use **Python 3.12** and Git. The reference run used a Linux CPU and needs no IBM account, quantum hardware or notebook server.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r reproduction/requirements.txt
python reproduction/test_model.py -v
python reproduction/run.py
```

On Windows PowerShell, create the environment with `py -3.12 -m venv .venv` and activate it with `.\.venv\Scripts\Activate.ps1`. If you already have a checkout, start in its root and skip the first two commands.

### Work through the calculation in Jupyter

Open the executed notebook in **[English](notebooks/VQE.ipynb)** or **[Turkish](notebooks/VQE.tr.ipynb)** to read the ten steps with the outputs in place. Build the Hamiltonian, prepare the exact state by hand, then see how close two optimizers get. Try reversing the radius scan to explain the crossing on slide 14.

To run it locally, use the activated Python 3.12 environment above. Run the following commands from the repository root. The notebook runs independently of the command-line calculation.

```bash
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/VQE.ipynb
```

In JupyterLab choose **Kernel → Restart Kernel and Run All Cells**. The last experiment lets you change the mass and radius while keeping the reference run intact.

### Check your results

The six tests check the oscillator, the archived Pauli coefficients, the spectrum and the radius sweep. Expect oscillator minima of 0.5 and 1.0, followed by eight Pauli terms for the radial model. The run writes CSVs and figures to `reproduction/output/`. Compare them with the [reference files](reproduction/reference/) or use `--out PATH` for a separate run.

| Reference run | Ground energy of the fixed operator $K$ | Absolute error | Energy evaluations |
| --- | ---: | ---: | ---: |
| Exact diagonalization | 0.196349541 | 0 | — |
| VQE · SLSQP | 0.196349541 | $1.88\times10^{-13}$ | 561 |
| VQE · SPSA | 0.197972053 | 0.001622512 | 2,051 |

Both optimizers start from the same 16 angles (seed 50) and use the same circuit of $R_y$ rotations and controlled-Z gates. The counts include every recorded energy evaluation, including SPSA calibration. This is one noiseless comparison. Optimizer paths and final digits can vary across platforms.

[39 radii](reproduction/reference/radius.csv) · [Eight Pauli coefficients](reproduction/reference/pauli.csv) · [Optimization history](reproduction/reference/evaluations.csv) · [Run script](reproduction/run.py)

## What the model predicts

The code sets $G=1$ and $M=5$. With the poster's normalization, the four-qubit kinetic operator $K$ has minimum eigenvalue $\pi/16$. The lowest energy at each radius is therefore

$$
H(r)=\frac{1}{2}\left(1+\frac{5}{2r}\right)^{1/4}K,\qquad
E_0(r)=\frac{\pi}{32}\left(1+\frac{5}{2r}\right)^{1/4}.
$$

At $r=1$, the prediction is **0.134281723** in model units. All eight Pauli strings contain only $I$ and $X$. Trying the 16 combinations of $X$ eigenstates gives the unique ground state $|{+}{-}{+}{-}\rangle$ in left-to-right tensor order. The new run optimizes $K$ once per method and scales each estimate across the grid. It also diagonalizes all 39 matrices separately.

The code uses overlapping qubit pairs to represent three momentum terms. The radius is an external parameter. This finite model tests a ground-state calculation. It does not simulate the emission of Hawking radiation or determine what happens to information at an event horizon.

[From the metric to the matrix, with a worked example and sources →](docs/model.md)

## Reading the 2022 plots

These are the saved images from [the radial notebook](hawkingradipytsim.ipynb) shown on the poster and slide 14. Red marks Aer estimates and blue marks direct diagonalization. **The vertical scales differ.**

| SLSQP · Aer | SPSA · Aer |
| :---: | :---: |
| ![Archived SLSQP results with a high peak near the start of the sweep](reproduction/reference/archive-slsqp.png) | ![SPSA estimates approach zero as the blue curve levels off](reproduction/reference/archive-spsa.png) |

Why do the red points fall below the blue curve? The notebook starts VQE with `Hp` equal to **twice** the matrix `HmtrxP`. It then replaces `Hp` with the scaled operator at every step. Each new radius inherits the earlier factors. The blue curve starts from the original matrix every time.

At $r=3.9$, the minimum of the accumulated operator is about $1.8\times10^{-8}$, while the poster model gives **0.111117**. The mismatch alone can drive the red curve toward zero. It prevents a direct test of the variational bound against the blue points. The [calculation notes](docs/model.md#the-archived-sweep) explain the fit on slide 15 and the limits of replaying the notebook.

## Explore the project

| Question | Where to look |
| --- | --- |
| How was the method checked? | [Oscillator notebook](workingcopyofharmonicosc.ipynb) · 1D and 2D ground energies of 0.5 and 1.0, followed by a four-qubit VQE run in 1D |
| How do matrices become qubit observables? | [Pauli decomposition notebook](Qiskit-Pauli_decomposing.ipynb) · [unnormalized traces](harmonicoscilatordeneme.py) |
| What changed between experiments? | [Radial notebook](hawkingradipytsim.ipynb) · [alternative circuit](hawkingrad.py) · [file-by-file guide](docs/model.md#archive-guide) |
| Which files should I run today? | [Reproduction code](reproduction/) · [pinned packages](reproduction/requirements.txt) · [tests](reproduction/test_model.py) |

The presentation credits Osman Barış Malcıoğlu for supervision, Sadi Turgut for help with the Pauli decomposition, and Bayram Tekin for discussions on energy eigenvalues.

## License

Copyright © 2022 Çağıl Benibol ([Tihulu](https://github.com/Tihulu)).

The original contributions by Çağıl Benibol in the files below are licensed under the [GNU Affero General Public License, version 3 only](LICENSE) (`AGPL-3.0-only`). The grant is limited to rights held by the author. The license includes a disclaimer of warranty.

| Files | Covered material |
| --- | --- |
| `harmonicoscilatordeneme.py`, `targethamiltonian.py`, `tensor const.py`, `untitled4.py` | Original Python code |
| `hawkingrad.py`, `runhamiltonian.py`, `hawkingradipytsim.ipynb`, `workingcopyofharmonicosc.ipynb` | Original project code and modifications to examples |
| `Estimatıng Hamiltonian in a 3+0 Schwarzchild Metric with.pdf`, `Project poster 400.pdf` | The author's original text and figures in the presentation and poster |

The new reproduction code, [Jupyter walkthroughs](notebooks/) and documentation are also available under `AGPL-3.0-only`. The archived images retain the scope of their source materials.

## Third-party material

The following material is outside this grant. Its existing terms and copyright notices remain in effect.

- **Qiskit.** The VQE scripts and notebooks adapt the initial-point and simulator examples from [Advanced VQE usage](https://github.com/Qiskit/qiskit-tutorials/blob/e0d553f110eeb6779f0a4d23e7d3ac59863e0a96/tutorials/algorithms/04_vqe_advanced.ipynb) for the project Hamiltonians. The original Qiskit code is © IBM 2017, 2021 and is licensed under the [Apache License 2.0](LICENSES/Apache-2.0.txt).
- **Other contributions.** `Qiskit-Pauli_decomposing.ipynb` and `.idea/` were contributed by [osbama](https://github.com/osbama).
- **Reference code.** The [SC18 project directory](simulating-mss-qc-on-quantum-computers-master/) and `matmetcode.txt` are excluded. The code in `matmetcode.txt` matches the examples in the [Mathematica notebook](simulating-mss-qc-on-quantum-computers-master/mathematica_code/save_hamiltonian_clean.nb) in that directory.
- **Embedded material.** Third-party examples, including the underlying curve-fitting example in `hawkingradipytsim.ipynb`, and third-party figures, quotations, templates and logos in the PDFs are excluded.

Where no separate license is stated, this notice grants no permission to reuse excluded material.
