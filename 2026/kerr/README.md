# A particle in Kerr spacetime

Çağıl Benibol · University of Cologne · 2026

**[Step-by-step source code](https://tihulu.github.io/400-Project-METU/source-code/)** · [All 41 notebook and Python pairs](../../walkthroughs/) · [Environment](../../walkthroughs/requirements.txt)

Each study includes an executed notebook and a Python script with the same calculations and explanatory comments. For *A particle in Kerr spacetime*, open the [notebook](../../walkthroughs/2026/kerr/Kerr-VQE.ipynb) or the [Python source](../../walkthroughs/2026/kerr/Kerr-VQE.py).

**[Interactive experiment](https://tihulu.github.io/400-Project-METU/2026/)** · [Notebook](Kerr-VQE.ipynb) · [Paper](paper/Kerr-VQE.pdf) · [Türkçe](README.tr.md)

If a quantum circuit finds the minimum of a four-mode Hamiltonian, how close is it to the original spatial energy? I place a unit-mass particle between two walls at radii 4 and 16 in equatorial Kerr coordinates. At spin 0.9 and angular momentum +3 the 16-site minimum is 0.95896832. Projecting onto four sine modes raises it to 0.95900625. The two-qubit circuit reproduces the latter.

**[A Two-Qubit Search for Kerr Ringdown Modes](https://tihulu.github.io/400-Project-METU/2026/ringdown/)** · The follow-up replaces the confined particle with gravitational perturbations and compares the decay of two modes with GW250114. [Notebook](../ringdown/Ringdown.ipynb)

## Try it

1. Set the spin to zero and reverse the angular momentum. The two energies coincide.
2. Restore the spin to 0.9. Compare the full radial state with one, two, four and eight modes.
3. Choose IZ to follow a Pauli coefficient through the diagonal of the projected matrix.
4. Adjust a rotation and replay Rotosolve. Compare its ideal energy with the recorded SLSQP solution.
5. Redistribute a finite budget across five measurement settings. Compare the exact state with one independent readout. The separate results panel uses the saved runs from the paper.

## Reproduce the study

Run the following in this directory with Python 3.12.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-kerr.txt
python -m jupyter lab Kerr-VQE.ipynb
```

All calculations are local. The notebook runs without reading external files. Set `SAVE=True` to rewrite the [CSV tables](kerr-results/) and [figures](paper/kerr-figures/) for the chosen parameters. Run `tectonic Kerr-VQE.tex` in the paper directory to rebuild the PDF. The paper text describes the default settings.

| Table | Contents |
|---|---|
| [scan.csv](kerr-results/scan.csv) | 96 ideal fits with Rotosolve or SLSQP at six spins, four grid sizes and two signs of L. The active register always has two qubits. |
| [basis.csv](kerr-results/basis.csv) | Classical projection errors for 8 through 512 sites. |
| [pauli.csv](kerr-results/pauli.csv) | Ten nonzero Pauli coefficients in the worked example. |
| [aer.csv](kerr-results/aer.csv) | Five Qiskit Aer measurement circuits with 4,096 shots each. |
| [trials.csv](kerr-results/trials.csv) | 192 Rotosolve fits with 27 training calls and one independent estimate. Each call uses 2,048 multinomial samples including pilot shots. |
| [summary.csv](kerr-results/summary.csv) | Training medians, readout RMSE and paired bootstrap intervals. |
| [scattering.csv](kerr-results/scattering.csv) and [checks.csv](kerr-results/checks.csv) | Separate checks for waves and astronomical examples. |

The browser computes the grid operator, projection, Pauli expansion and ideal Rotosolve steps locally. The SLSQP comparison, Aer check and finite-shot training results come from the tables. The seed used for browser sampling is shown alongside the estimate. It is independent of NumPy and Aer.

To refresh the site from the repository root, run `python web/2026/build.py` followed by `node web/2026/test.cjs`. Serve `web/` with any static server and open `/2026/`. The guide uses the existing local fonts in `web/type.css`. The English and Turkish guides share the same engine and data.

The paper studies a radial model with reflecting walls. It does not predict emitted radiation. The notebook distinguishes this calculation from open-boundary wave scattering and observations. No job was sent to a physical processor.

Code by Çağıl Benibol. See [AGPL-3.0-only](../../LICENSE). Published data and third-party software retain their own attribution and terms.
