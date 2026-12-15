# Running the two PHYS 400 scripts today

[Licence, notices and project credit](NOTICE.md) · [Executed notebook](two-scripts.ipynb) · [2022 poster](../../Project%20poster%20400.pdf) · [Project home](../../README.md)

I started with an oscillator because I knew its ground energy. Then I tried to estimate a particle's lowest kinetic energy in a model inspired by the Schwarzschild metric. The easiest way to follow the two calculations is to open [the notebook](two-scripts.ipynb). I left the outputs in place so you can check the numbers without installing Qiskit.

| What to inspect | Original at `add2ed1` | Current root file with notice | Runnable example |
| --- | --- | --- | --- |
| Oscillator, Pauli coefficients and SPSA | [runhamiltonian.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/runhamiltonian.py) | [runhamiltonian.py](../../runhamiltonian.py) | [runhamiltonian.py](runhamiltonian.py) |
| Fourier grid, radial scaling and SLSQP | [hawkingrad.py](https://github.com/Tihulu/400-Project-METU/blob/add2ed1b980913eff8ef74ce39177acca4312e91/hawkingrad.py) | [hawkingrad.py](../../hawkingrad.py) | [hawkingrad.py](hawkingrad.py) |

For a source record, use the **original** column and [NOTICE.md](NOTICE.md). The last column contains new code. It runs locally on Qiskit 2.2.3. I changed the measurement and optimization procedures and included exact checks of both archived operators. The old files still use `opflow` and `QuantumInstance`.

## Get the originals

If you want the source files as they were recorded, download them from the original column or run the following from the root of a current checkout. This step uses only the Python standard library.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3 examples/phys400/originals.py --export phys400-2022
```

[originals.py](originals.py) removes the four lines added to each root file, restores its original line endings and verifies both SHA-256 hashes before writing anything. The new directory contains both original scripts plus the accompanying notice and licence texts. These accompanying documents were added later. Omit `--export phys400-2022` to check the hashes only. The command refuses to overwrite an existing directory.

## Run the examples

Use Python 3.12. On macOS or Linux, continue in the same checkout.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab examples/phys400/two-scripts.ipynb
```

Choose **Kernel → Restart Kernel and Run All Cells**. Keep the checkout together. The notebook reads the root files as text and uses [a separate transmission table](../../further/scattering.csv) at the end. You can also run the two new scripts on their own in the activated environment. If you skip Jupyter, [reproduction/requirements.txt](../../reproduction/requirements.txt) is sufficient.

```bash
python examples/phys400/runhamiltonian.py --steps 100 --seed 50
python examples/phys400/runhamiltonian.py --steps 100 --shots 4096 --seed 50
python examples/phys400/hawkingrad.py --mass 5 --seed 50 --shots 4096 \
    --out results/radial.csv --plot results/radial.png
```

All three commands use local statevectors. The oscillator samples at every evaluation when `--shots` is positive. The radius example samples the fitted state once at the end. Neither script submits jobs.

## Check the numbers

**Oscillator.** The active Pauli sum in the old file equals $16H_{\rm osc}$. Its minimum is 8. Dividing the traces by the matrix dimension gives the expected $1/2$. In my seeded, 100-step run the noiseless SPSA state reached 0.53655. Training with 4096 shots per evaluation gave 0.52020 for the final state's exact mean and 0.51880 for a fresh readout. A single run cannot rank the two methods.

**Radius.** At $M=5$, $r=1$, the CSV has three useful comparisons.

| Column | Expected value | How to read it |
| --- | ---: | --- |
| `exact` | 0.134282 | Lowest eigenvalue of the dense reference at this radius |
| `vqe` | ≈ 0.134282 | One fitted kinetic energy times the radius factor |
| `doubled` | 0.268563 | Original Pauli coefficients scaled once |
| `legacy_min` | 0.044639 | Exact minimum after multiplying by every preceding scale factor from 0.1 through 1.0 |

The last column reconstructs the operator history. For the actual plots saved in 2022, see [the original radial notebook](../../hawkingradipytsim.ipynb) and [the analysis of the runs](../../notebooks/radius-study.ipynb).

## Why the name `hawkingrad.py`?

With $M$ the source mass, $r$ the scan parameter and $G=1$, the two normalizations give

$$
E_5=\frac{\pi}{32}\left(1+\frac{M}{2r}\right)^{1/4},\qquad E_{11}=E_{12}=2E_5.
$$

$$
H(2M,2r)=H(M,r),\qquad T_H(M)=\frac{1}{8\pi M},\quad T_H(2M)=T_H(M)/2.
$$

I named the script after the [paper that got me started](https://arxiv.org/abs/2112.15508). The VQE calculation returns a test-particle energy. Doubling both mass and radius leaves that energy unchanged, while the Hawking temperature at infinity halves. The [last section of the notebook](two-scripts.ipynb) works through this example and computes a spectrum using a thermal law and scattering probabilities supplied separately. You can also [vary the parameters in your browser](https://tihulu.github.io/400-Project-METU/#hawking).

The new examples and notebook are available under the [GNU AGPL v3 only](../../LICENSE). See [the source record](NOTICE.md) for the scope of my contributions and the separate Qiskit notices.
