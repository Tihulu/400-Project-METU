# Website maintenance and technical reference

[Return to the study](README.md)

## Experiments

**[Circuit costs in Kerr ringdown searches](2026/crossover/index.html)**

The independent [crossover supplement](../2026/crossover/) retains the 1,440 simulated search histories and 20 compiled Aer checks. The two radial cutoff designs and the archived count tables are documented there. Update the archived figures, notebook and manifest before rebuilding an altered study. From the repository root:

```bash
(cd 2026/crossover && KERR_FULL_REPLAY=1 python -m unittest discover -s tests -v && node explorer/check.cjs)
python web/source/sync-crossover.py
python web/source/paper-pages.py crossover
python web/source/build-home.py
```

The sync script also attaches a link to the new experiment on the two hosted Ringdown pages. It preserves their original data and should be rerun after `sync-ringdown.py`. The paper reader includes all six pages. Publish the entire new `web/2026/crossover/` directory and the new paper preview images alongside the landing pages.


**[Kerr ringdown](2026/ringdown/index.html) · [Kerr titreşimleri](2026/ringdown/tr.html)**

Edit the English guide in `2026/ringdown/template.html` and `2026/ringdown/interactive/` at the repository root. The Turkish page in `web/2026/ringdown/` preserves the earlier fixed-state study and links to the English follow-up. The [study](../2026/ringdown/) contains the measurements, independent checks, notebooks, LaTeX and single-file offline guide. To refresh the data and ZIP after changing the study, run the commands below from the repository root with its Python dependencies and PyMuPDF and Pillow installed.

```bash
(cd 2026/ringdown && python verify.py && python strain/check_strain.py && python gates/test_stress.py && python -m unittest discover -s tests -v)
python web/source/sync-ringdown.py
python web/source/paper-pages.py ringdown
python web/source/build-home.py
python web/source/check-home.py
```

Update the prose, figures and controls if the model grid or measurements change. Re-execute the English notebook and compile the paper before rebuilding an altered experiment. The ZIP is generated from named study files only.

**[2026 · Waves in curved space](https://tihulu.github.io/400-Project-METU/2026/cavities/) · [Eğri uzayda dalgalar](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr)**

The [cavity lab](2026/cavities/) computes the standing waves and the four-point Hamiltonian in the browser. The remaining experiments use the [notebook results](../2026/results/). After running the notebook, rebuild the data and check the calculations from the repository root.

```bash
python3 web/2026/cavities/build_data.py
node web/2026/cavities/check.js
```

Copy `2026/paper/Matched-Cavities.pdf` to `web/2026/cavities/Matched-Cavities.pdf` when you revise the paper. Publish `web/2026/cavities/` alongside the shared `web/type.css`.

**[Compare measured source bands](https://tihulu.github.io/400-Project-METU/observatory/?mass=8.54419721439e36#source-bands) · [Kaynakların gözlem bantlarını karşılaştır](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=8.54419721439e36#source-bands)**

The guide, observatory and lab share one [source comparison](source/source-bands.js). Orange points show the photon number peak in vacuum. The observed spectrum displays $\nu F_\nu$ with the epochs, flux limits and integrated measurements available in the table. The chart excludes per-beam limits and integrated fluxes. The [29 published data points and limits](../further/observatory/README.md#source-bands) keep their own masses while the trial mass changes. Choose **Use this mass** to move the trial to the selected source. The CSV export includes both band edges where published.

Üç sayfa aynı veriyi kullanıyor. **Frekans farkları** görünümünde turuncu noktalar, vakumda hesaplanan Hawking tepesini gösteriyor. **Gözlenen tayflar** görünümünde akı yoğunluğu ve frekansın çarpımını çizdim. Bant integralleri ve ışın başına sınırlar tabloda. 10 Güneş kütlesindeki örneğin ölçülmüş akısı yok. **Bu kütleyi kullan** seçeneğiyle gözlem yaptığın sistemin kütlesine geçebilirsin.

To rebuild, run `node web/source/stellar.cjs` before bundling the three pages. It invokes `python3 further/source_bands.py --json` with the local photon grid. Set `PYTHON` to choose another interpreter. Test the data with `python -m unittest further.test_source_bands` and the three user interfaces with `python web/source/check-source-bands.py`.

**[From the shell to observations](https://tihulu.github.io/400-Project-METU/lab/#observations) · [Kabuktan gözlemlere](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations)**

At [10 solar masses](https://tihulu.github.io/400-Project-METU/reference.html?skyMass=star#sky-lab), compare the vacuum photon peak with the plasma cutoff. Choose Gaia BH3 to see four ground spectra and the energy scale fixed by the orbit. Move the wall and compare the change in energy with the unchanged photon peak. Select Sgr A* for a check of the angular shadow. The [source](source/stellar.js) replays 96 peak-mode VQE fits alongside 96 direct controls. The button for one more fit samples the same ideal pair statistics in the browser independently of Qiskit. [Derivations and data](../further/stellar.md).

Üç sayfada da aynı kütleyle başlayabilirsin. 10 Güneş kütlesi için plazma yoğunluğunu değiştir. Gaia BH3’te yıldızın ölçülen ve hesaplanan hızlarını, Sgr A*’ta gölge çapını karşılaştır. [Adım adım defter](../notebooks/stellar.tr.ipynb) iki kuantum deneyini yerel olarak tekrarlıyor.

[English](https://tihulu.github.io/400-Project-METU/) · [Türkçe](https://tihulu.github.io/400-Project-METU/tr.html) · [Presentation](https://tihulu.github.io/400-Project-METU/reference.html#presentation) · [Sunum](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation) · [Executed notebooks](../notebooks/)

**[VQE lab](https://tihulu.github.io/400-Project-METU/lab/) · [VQE laboratuvarı](https://tihulu.github.io/400-Project-METU/lab/tr.html)**

[Slides 49–50](https://tihulu.github.io/400-Project-METU/reference.html#presentation-shell) present the fixed-width shell and the limit set by readout noise. [Compare the two samplers](https://tihulu.github.io/400-Project-METU/lab/#discussion) or [inspect the four measured histograms](https://tihulu.github.io/400-Project-METU/lab/?backend=aer&s=4096&batch=0#counts). In the nearest shell the geometry shifts the energy by about 155 single-readout standard errors. Mixing in the second sine mode gains less than half of one. These scales refer to 4,096 simulated shots at the ideal angle.

The [radial experiment](../lab/) has its own pages and plots. After installing the site dependencies, run `node web/source/research.cjs` from the repository root to rebuild both pages, copy the reports and embed the simulation tables. Run `node web/source/research-test.cjs` to check the browser calculations and every saved histogram against the embedded data. Publish the entire `web/lab/` directory alongside the main site. It uses the parent directory’s fonts, equations stylesheet and icon.

For a local browser test, use a Python environment with Playwright, install Chromium with `python -m playwright install chromium`, then run [check-lab.py](source/check-lab.py) via `python web/source/check-lab.py`. The test serves the static site on the loopback interface and checks the slide links, saved histograms, charts, language switch, manual angle, browser replay, CSV downloads and reset in both languages.

The reference page preserves the original two-curve comparison. The [50-slide presentation](https://tihulu.github.io/400-Project-METU/reference.html#presentation) supports arrow keys, swipes and Escape. The [original slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) are still available.

| Panel | Where the values come from |
| --- | --- |
| [Particle calculator](https://tihulu.github.io/400-Project-METU/reference.html#particle-lab) · [Slide 43](https://tihulu.github.io/400-Project-METU/reference.html#presentation-particle) | Select a rest mass and momenta, switch between proper distance and areal radius, then compare the local and conserved energy. [Source](source/particle.js) · [Python](../further/particle.py) |
| [Multi-Wavelength Hawking Observatory](https://tihulu.github.io/400-Project-METU/observatory/) · [Türkçe](https://tihulu.github.io/400-Project-METU/observatory/tr.html) | Start at 392 kHz. Change the distance and beam, then select 5 MeV and switch from COMPTEL to INTEGRAL/SPI. Compare simulated shot budgets or open [OGLE](https://tihulu.github.io/400-Project-METU/observatory/#ogle) to test abundance independently of the emission model. [Data and equations](../further/observatory/) · [Executed notebook](../notebooks/observatory.ipynb) |
| [EGRET comparison](https://tihulu.github.io/400-Project-METU/reference.html#sky-lab) · [Slide 45](https://tihulu.github.io/400-Project-METU/reference.html#presentation-sky) | Transfer the mass or [start at 10 M☉](https://tihulu.github.io/400-Project-METU/reference.html?skyMass=star#sky-lab). Follow the peak from 737 Hz into the gamma-ray band as you reduce the mass. Export the single-source spectrum or choose **Compare** for a population at 2 × 10¹² kg. [The browser](source/sky.js) integrates [spin-one transmission](../further/photon_barrier.csv) in the bins of [Strong et al. (2004), Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4). Change the abundance and compare the ratio of the two lowest bins. Download the ten bands as CSV. |
| [Gaussian packet](https://tihulu.github.io/400-Project-METU/reference.html#packet-lab) | Change the phase $\phi_j=2\pi k_0 j/16$. The four-qubit inverse QFT samples signed mode $k$. The calculator adds $kh/B$ to the selected local radial momentum for box length $B$ and holds the transverse momentum fixed. |
| [Photon occupation](https://tihulu.github.io/400-Project-METU/reference.html#qsky-panel) | Six qubits form three $R_y$–CX pairs. The angles come directly from $q=e^{-8\pi w}$ without VQE training. Read the three least significant bits as $n=0,\ldots,7$. The sky integral stays classical. |
| [Which calculation?](https://tihulu.github.io/400-Project-METU/reference.html#simulation-map) · [Slide 9](https://tihulu.github.io/400-Project-METU/reference.html#presentation-equations) | Eq. 5 defines the particle energy. Eq. 12 measures the matrix in 11. Compare one fit of $K$ with 39 fits of $s_i K$ and the archived loop. [Bilingual source](source/simulation-map.in) |
| [Equations 1–16](https://tihulu.github.io/400-Project-METU/reference.html#equations) | Compare $H_5=sK$ and $H_{11}=H_{12}=2sK$ at three radii. Here $s=(1+M/(2r))^{1/4}/2$ and $K$ is the four-qubit kinetic matrix. Expand the metric, Fourier matrix, Pauli terms and variational bound in place. |
| [Hamiltonian from the action](https://tihulu.github.io/400-Project-METU/reference.html#hamiltonian) | [100 radii](../further/hamiltonian.csv) compare $sK$ and $2sK$ with $K/(m\psi^4)$. Expand the radial example to inspect [seven pairs of grid calculations](../further/shell.csv). The signed static chart is restricted to the selected exterior for the energy at infinity. |
| [Model](https://tihulu.github.io/400-Project-METU/reference.html#model) | The browser multiplies the exact $K_q$ minima from the [width study](../notebooks/variable-width.ipynb) by the radial scale. The CSV spans 0.1 to 6.0 in steps of 0.05. |
| [Paper and code](https://tihulu.github.io/400-Project-METU/reference.html#paper) | Use the four sign buttons to test which terms contribute to the energy. Compare two masses at a fixed radius or fixed radius-to-mass ratio. |
| [Five targets](https://tihulu.github.io/400-Project-METU/reference.html#check) · [Slides 41–42](https://tihulu.github.io/400-Project-METU/reference.html#presentation-targets) | Default $M=5$, $r=1$. Each curve has its own $H=aK$, exact minimum $a\pi/16$ and independent ideal and sampled fits. The page reads [3,003 pairs](../further/radial_targets.csv), overlays resolved 2022 image points only on the matching scan and exports the selected scan. [Reproduce in Jupyter](../notebooks/radial-targets.ipynb). |
| [Is dividing by two enough?](https://tihulu.github.io/400-Project-METU/reference.html#normalization) | Compare four exact minima and the [39 statevector estimates](../further/PHYS400-39-radius.csv) at fixed mass. [Slides 19–20](https://tihulu.github.io/400-Project-METU/reference.html#presentation-normalization) show the correction at $r=1$. The [standalone report](PHYS400-Rapor.html) contains the Turkish notebook, Python script and data for offline use. |
| [Sampling](https://tihulu.github.io/400-Project-METU/reference.html#sampling) | [Nine shot budgets](../further/modern.csv) on the radial shell. [Rebuild the four-mode matrix](../notebooks/modes.ipynb). |
| [VQE measurements](https://tihulu.github.io/400-Project-METU/reference.html#measurements) | Choose a frequency or radius and a shot budget. Compare the median and the 10th to 90th percentiles with [4,320 saved field readouts](../further/field_counts.csv) or [117 particle summaries](../further/radius_shots.csv). Click a graph or use its slider. Download a CSV including the counts of the selected run. |
| [Hawking lab](https://tihulu.github.io/400-Project-METU/reference.html#hawking-lab) | Six saved tables connect the [inverse QFT](../notebooks/horizon-qft.ipynb) to the power spectrum, compare four [optimizers](../notebooks/thermal-optimizers.ipynb), evolve [pairs](../notebooks/squeezing.ipynb) and scatter a [wave packet](../notebooks/wave-packet.ipynb). The plots use local data. [Start at slide 33](https://tihulu.github.io/400-Project-METU/reference.html#presentation-hawking). |
| [Thermal VQE](https://tihulu.github.io/400-Project-METU/reference.html#thermal-vqe) | [Six-qubit data](../further/pair_vqe.csv) beside an analytic cutoff control. The slider picks one frequency. [Notebook](../notebooks/hawking-vqe.ipynb). |
| [Hawking spectrum](https://tihulu.github.io/400-Project-METU/reference.html#hawking) | A new calculation for a massless scalar field using [30 sampled frequencies](../further/hawking.csv). The tab switches between number and energy spectra. |
| [2022 results](https://tihulu.github.io/400-Project-METU/reference.html#runs) | Six saved plots up to 3.9. Their radius cursor is independent of the model above. [Pixel measurements](../further/radius_audit.csv) include a two-pixel tolerance for comparison. |
| [Optimizers](https://tihulu.github.io/400-Project-METU/reference.html#optimizers) and [Lanczos](https://tihulu.github.io/400-Project-METU/reference.html#lanczos) | I ran 120 fits and 13 eigenvalue calculations locally. The browser reads the results embedded at build time. |
| [Reversibility](https://tihulu.github.io/400-Project-METU/reference.html#purity) and [scattering](https://tihulu.github.io/400-Project-METU/reference.html#waves) | The purity follows the analytic expression for two qubits. Transmission and reflection come from 90 numerical integrations in the Schwarzschild exterior. |
| [Theory and code](https://tihulu.github.io/400-Project-METU/reference.html#guide) | Seven Python examples with fixed inputs, a position and momentum demo and an interactive calculation of Pauli eigenvalues. |

The [measurement panel](source/measurements.js) also runs fresh, seeded Monte Carlo fits in the browser, sampling the disjoint pair or product-state probabilities. The copy-link button preserves the controls and the run seed. The Python sweeps stay fixed. A browser run is independent of the Aer runs and uses a different random generator. Power and occupation share the same counts, as do the raw and corrected readouts at 1% noise. [Jump to slide 39](https://tihulu.github.io/400-Project-METU/reference.html#presentation-shots).

## Lab 16b · Optimizers and shot budgets

[Compare the optimizers](https://tihulu.github.io/400-Project-METU/lab/#optimizer-lab) · [Plan a readout](https://tihulu.github.io/400-Project-METU/lab/#measurement-plan) · [Yöntemleri karşılaştır](https://tihulu.github.io/400-Project-METU/lab/tr.html#optimizer-lab) · [Ölçüm planı oluştur](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan)

The [bilingual template](source/budget.in) adds five views after step 16. The [controls](lab/planner.js) retain selections when the language changes and export the shot plan as CSV. The [builder](source/budget.cjs) runs [budget.py](../lab/budget.py) with Python 3 and the standard library, then inserts the localized equations and versioned assets. It reads the saved results in the full repository. No IBM account is needed. The [English](../lab/budget.ipynb) and [Turkish](../lab/budget.tr.ipynb) notebooks show the five plots and generate the overview figures.

From the repository root with the site dependencies installed, run the following. For browser tests install Node Playwright and its Chromium build, or set `CHROME` to the browser executable.

```bash
node web/source/research.cjs
python -m unittest lab.test_budget
node web/source/check-budget.cjs
node web/source/check-course.cjs
```

16b’de poster, küresel kabuk ve ısıl devre sonuçlarını aynı sayfada karşılaştırabilirsin. Ölçüm planlayıcısı iki hedefi yan yana gösterir. Birinde en az bir uyarılma görmek, diğerinde ortalama doluluğu belirli bir hassasiyetle kestirmek istiyorum. [Veriler ve denklemler](../lab/README.tr.md#lab16b)

## From the calculator to Qiskit and back

[Choose a circuit](https://tihulu.github.io/400-Project-METU/reference.html#quantum-bridge) · [Notebook](../notebooks/quantum-bridge.ipynb) · [Python](../further/quantum_bridge.py)

Download `experiment.json` into the repository root. In the [notebook environment](../notebooks/README.md), run

```bash
python further/quantum_bridge.py experiment.json --out counts.json
```

Qiskit’s `StatevectorSampler` samples locally. Import `counts.json` into the same panel at the original settings. Both settings and counts can be downloaded. For real hardware, use the [separate IBM environment](../notebooks/README.md#ibm), save your account locally and check your quota and costs. Append `--ibm BACKEND`, replacing `BACKEND` with the processor name. Keep credentials off the website.

## GitHub Pages

The public site is served from the root of [`gh-pages`](https://github.com/Tihulu/400-Project-METU/tree/gh-pages). I keep the editable sources here on `main`. For a new release, build and verify locally, then publish `web/lab/`, `web/observatory/`, `web/2026/` and `web/papers/` in full, plus the runtime files listed below at the root of `gh-pages` alongside `.nojekyll`. Keep the existing branch history. Both languages use paths relative to this project, including [tr.html](https://tihulu.github.io/400-Project-METU/reference.tr.html#paper).

```text
index.html  tr.html  lab.js  lab-data.js  lab.css  math.css  type.css  stellar.js  stellar.css
home.css  home.js  reader.css  reader.js  reference.html  reference.tr.html  reference.css
schwarzschild.webp  orbit.svg  licenses.txt  vqe_example.py  PHYS400-Rapor.html
```

[Slides 47–48](https://tihulu.github.io/400-Project-METU/reference.html#presentation-circuits) follow the bits from the two new circuits to the measured quantities. The builder appends a SHA-256 content revision to each CSS and JavaScript URL. This lets a returning browser load changed code with the new HTML. Publish the pages and their assets together. `verify.py` checks the revisions against the built files.

## Local copy

Run this from the repository root and open [the local page](http://127.0.0.1:8000/). The HTML, equations, fonts, JavaScript and illustrations are self-contained in this directory. Links to GitHub and external references require internet access.

```bash
python -m http.server 8000 --bind 127.0.0.1 --directory web
```

The Turkish homepage is `/tr.html`. The calculators are under `/reference.tr.html`. For a preset, try `/reference.tr.html?M=5&r=1&q=6#model`. Append `#step-2` to either page to open the Fourier experiment. The model explorer and the archive viewer use independent controls.

In the [photon comparison](https://tihulu.github.io/400-Project-METU/reference.html?skyMass=star#sky-lab), changing the mass, band, foreground, fraction, redshift or source axis updates the page URL. On the hosted site these settings survive a reload and the language switch. The source CSV includes all tabulated frequencies. In the band CSV, an empty model entry with `support=0` marks the numerical cutoff. Empty circuit fields mark bands without overlap with the simulated modes.

## Verify or regenerate

Use the repository's [Python 3.12 notebook environment](../notebooks/README.md). Only rebuilding the HTML and fonts requires Node.js and npm.

```bash
python web/vqe_example.py
python web/source/verify.py
```

For an optional browser check, install Python Playwright and its Chromium browser, then run `python web/source/check-sky.py`. The [test](source/check-sky.py) serves the built files on localhost and checks the spectra, language switch, mass presets and both CSV downloads on desktop and mobile layouts.

Run `python web/source/check-observatory.py` with the same browser setup for both languages, the 30 sky points, fitted references, exports, shot distributions and lens limits. The sky test also follows the link into the observatory and back. The [builder](source/observatory.cjs) reads the first line of the newly built `lab.js` and the [observational CSVs](../further/observatory/). Edit the [bilingual template](source/observatory.in), [physics](observatory/physics.js), [controls](observatory/view.js) and [styles](observatory/style.css) directly. Rebuild both languages after any change so cached assets get new content hashes.

Run `python web/source/check-stellar.py` with Playwright, NumPy and SciPy installed to follow the same mass through the three tools in English and Turkish. Edit the [shared markup](source/stellar.in), [calculator](source/stellar.js) and [stylesheet](stellar.css). The [builder](source/stellar.cjs) verifies each pair of saved histograms and produces `web/stellar.js`. Build this asset before the three pages that load it.

The verifier recomputes five spectra with NumPy, compares the archived PNGs byte-for-byte, checks internal links and confirms that the seven displayed Python blocks match [the script](vqe_example.py). It also compares the numerical panels to six CSV tables in [further](../further/). Keep those tables and the original radial notebook in the checkout. The [paper comparison](source/paper.in) includes the four-sign calculation and the mass comparison. The [experiment templates](source/experiments.in), [JavaScript](source/experiments.js) and [styles](source/experiments.css) are bundled by `make.py`. To update the generated files after editing [the templates and code](source/), run

```bash
npm ci --prefix web/source --ignore-scripts
python web/source/figures.py
node web/source/stellar.cjs
python web/source/make.py
node web/source/bundle.cjs
node web/source/observatory.cjs
node web/source/research.cjs
node web/source/research-test.cjs
python web/source/verify.py
```

- [figures.py](source/figures.py) reads saved PNGs without running the old notebook. It estimates the coordinate scale from tick marks, locates red points by color and checks the two statevector scans against the cumulative scaling rule. A covered marker is left unresolved. These readings have finite image resolution.
- [make.py](source/make.py) combines the bilingual [page](source/page.template), [lessons](source/guide.py), [basis experiment](source/basis.in) and [archive](source/archive.in). Edit the source files and `web/vqe_example.py`, then rebuild. [bundle.cjs](source/bundle.cjs) renders KaTeX, applies Python highlighting and bundles local font data.
- [render_hero.py](source/render_hero.py) integrates Schwarzschild null geodesics for the header illustration. Disk emission, colors, glow and stars are stylized. The image is independent of the VQE output. To render a new copy with about 1 GiB of RAM, run `python web/source/render_hero.py my-render.webp`.

## Türkçe kullanım

[49 ve 50. slaytlarda](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-shell) öz genişliği sabit kabuğu ve ölçüm hatasını ele aldım. [İlk üç ölçüm dizisinden](https://tihulu.github.io/400-Project-METU/lab/tr.html?backend=aer&s=4096&batch=0#counts) elde edilen açıyla dördüncü ölçümü karşılaştır. [Tartışmada](https://tihulu.github.io/400-Project-METU/lab/tr.html#discussion) geometri etkisinin neden kolayca seçildiğini, ikinci modu eklemenin sağladığı iyileşmeyi ölçmenin neden daha zor olduğunu gösteriyorum.

[Beş hedefi karşılaştır](https://tihulu.github.io/400-Project-METU/reference.tr.html#check) · [41–42. slaytlar](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-targets) · [Defter](../notebooks/radial-targets.tr.ipynb)

Başlangıçta $M=5$, $r=1$. Hedefleri ayrı ayrı açıp kapatabilir, her $H=aK$ için $a\pi/16$ ile VQE sonucunu karşılaştırabilirsin. Arşiv grafiği yalnız $M=5$ için 0,1’den başlayan taramaya ait. Pembe eğri $m=1$ için $K/\psi^4$ uzaysal kinetik terimini gösteriyor.

[Hawking Gözlemevi](https://tihulu.github.io/400-Project-METU/observatory/tr.html) kütleyi, karanlık madde payını ve kırmızıya kayma sınırını EGRET panelinden alıyor. Radyo örneğinde uzaklığı iki katına çıkar. Ardından 5 MeV’de aynı kütle için COMPTEL ve SPI sonuçlarını incele. [Türkçe defter](../notebooks/observatory.tr.ipynb) hesapları adım adım gösteriyor.

[Parçacık hesabında](https://tihulu.github.io/400-Project-METU/reference.tr.html#particle-lab) kara deliğin kütlesini [EGRET karşılaştırmasına](https://tihulu.github.io/400-Project-METU/reference.tr.html#sky-lab) aktar. [10 M☉ örneğinde](https://tihulu.github.io/400-Project-METU/tr.html?skyMass=star#sky-lab) 737 Hz civarındaki tepeyi bul. Kütleyi azalt ve tepenin gama ışınlarına doğru nasıl kaydığını izle. **Karşılaştır** ile 2 × 10¹² kg için 30–50 MeV bandını aç. İlk bandı eşleştirdikten sonra ikincisine bak. [43. slayt](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-particle) ve [45. slayt](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-sky) bu iki hesabı özetliyor.

[VQE ölçümlerinde](https://tihulu.github.io/400-Project-METU/reference.tr.html#measurements) grafiğe tıkla ya da sürgüyü kullan. Kayıtlı bir denemenin sayımlarını açabilir, yeni deneme çalıştırabilir, CSV indirebilir ve o denemenin bağlantısını paylaşabilirsin. Tarayıcıda çalışan Monte Carlo benzetimi devre olasılıklarından örnek alır. Kayıtlı Python sonuçları sabit kalır. %1 hata ve düzeltilmiş okuma aynı ham sayımları kullanır.

[Hangi hesap hangi enerjiyi veriyor?](https://tihulu.github.io/400-Project-METU/reference.tr.html#simulation-map) · [9. slayt](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-equations)

5. denklem parçacık enerjisini tanımlar. 12. denklem 11’deki matrisin Pauli açılımıdır. Mavi eğri $s_i k_0$, yeşil $2s_i k_0$. Mor ve turuncuda $s_i$ yerini o ana kadarki çarpıma bırakır. Bu dört çizginin hepsi operatörlerin kesin minimumlarını gösterir. Arşivdeki kırmızı noktalar ise VQE tahminleridir.

[Hawking deneylerinde](https://tihulu.github.io/400-Project-METU/reference.tr.html#hawking-lab) önce frekansı değiştir. İdeal sıcaklığı sonlu sayımla karşılaştır, dört optimizasyon yöntemini dene ve dalga paketinin ne kadarının geçtiğine bak. [Sunumun bu kısmı](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-hawking) 33. slayttan başlıyor. [Verileri üretmek için](../further/README.tr.md#hawking-studies) altı tabloyu oluşturan komutları ekledim.

[Denklemler](https://tihulu.github.io/400-Project-METU/reference.tr.html#equations) bölümünde $s=\tfrac12(1+M/(2r))^{1/4}$ için $H_5=sK$ ve $H_{11}=H_{12}=2sK$ sonuçlarını üç yarıçapta dene. Altındaki başlıklar metriği, momentum matrisini, Pauli terimlerini ve varyasyon ilkesini aynı sayfada açar.

Ana klasörde yukarıdaki yerel sunucu komutunu çalıştırıp [Türkçe sayfayı](http://127.0.0.1:8000/tr.html) aç. Kütle, yarıçap ve kübit sayısı üstteki enerji grafiğini belirler. Eski sonuçların sürgüsü bu ayarlardan bağımsızdır. Sunumda ok tuşlarını kullanabilir veya ekranı kaydırabilirsin. Esc sunumu kapatır. [Yeni deneyler](https://tihulu.github.io/400-Project-METU/reference.tr.html#further) bölümünde [Hamiltonyenleri karşılaştırabilir](https://tihulu.github.io/400-Project-METU/reference.tr.html#hamiltonian), altı optimizasyon yöntemini karşılaştırabilir, kübit sayısını 16’ya kadar artırabilir, saflığın zamanla değişimini ve dalganın ne kadarının ufka ulaştığını inceleyebilirsin. [Isıl VQE](https://tihulu.github.io/400-Project-METU/reference.tr.html#thermal-vqe) bölümünde doluluk düzeylerini, [örneklemede](https://tihulu.github.io/400-Project-METU/reference.tr.html#sampling) ölçüm sayısını değiştir. Sayfalara veriyi [hesaplama betiklerinin](../further/README.tr.md) ürettiği tablolardan aktardım.

[Defter ortamında](../notebooks/README.tr.md) `python web/source/verify.py` komutu beş spektrumu yeniden hesaplar, görselleri özgün kayıtla ve sitedeki kodu betikle karşılaştırır. Kaynak şablonlarını değiştirirsen yukarıdaki yeniden üretim komutlarını sırayla çalıştır. [Makale karşılaştırmasında](https://tihulu.github.io/400-Project-METU/reference.tr.html#paper) dört işareti değiştirerek hangi çiftin enerjiye katkı verdiğini, [spektrumda](https://tihulu.github.io/400-Project-METU/reference.tr.html#hawking) parçacık sayısı ile enerji arasındaki farkı görebilirsin. Kapaktaki yığılma diski temsili bir görselleştirmedir.

[Sıfır kütle deneyinde](https://tihulu.github.io/400-Project-METU/reference.tr.html#check) 39 yarıçapı iki yönde de tarayabilirsin. [Defterde](../notebooks/hamiltonian-check.tr.ipynb) aynı deneyi NumPy ile tekrarlayıp deneme parçacığının eyleminden Hamiltonyene nasıl geçildiğini inceleyebilirsin.

### Hesaplayıcıdaki devreyi Qiskit ile çalıştır

[Devreyi seç](https://tihulu.github.io/400-Project-METU/reference.tr.html#quantum-bridge) · [Defter](../notebooks/quantum-bridge.tr.ipynb) · [Python](../further/quantum_bridge.py)

[Dört kübitli dalga paketinde](https://tihulu.github.io/400-Project-METU/reference.tr.html#packet-lab) fazı değiştir ve ters kuantum Fourier dönüşümünden sonra momentum modunun işaretine bak. [Altı kübitli foton devresinde](https://tihulu.github.io/400-Project-METU/reference.tr.html#qsky-panel) en düşük basamaklı üç bit doluluğu verir. Açılar VQE eğitimi gerektirmeden $q=e^{-8\pi w}$ ile belirlenir. Enerji hesabı ve gökyüzü integrali klasiktir.

`experiment.json` dosyasını deponun ana klasörüne indir. Yerel `StatevectorSampler` benzetimi için `python further/quantum_bridge.py experiment.json --out counts.json` komutunu çalıştır. Ayarları değiştirmeden aynı panelde `counts.json` dosyasını içe aktar. Hem ayarları hem sayımları indirebilirsin. Gerçek işlemci kullanmak istersen [IBM ortamını](../notebooks/README.tr.md#ibm) kur, hesabını bilgisayarına kaydet, kotanı ve ücretleri kontrol et. Komuta `--ibm BACKEND` ekleyip `BACKEND` yerine işlemcinin adını yaz. Siteye erişim bilgilerini girme.

## Licensing

Original site code, documentation and illustration are provided under [AGPL-3.0-only](../LICENSE). The [project license scope](../README.md#license) applies to archived material. See [licenses.txt](licenses.txt) for KaTeX, Highlight.js, DM Sans and Newsreader. GitHub’s mark identifies the linked repository.

## Archive distribution

Copy the web files to the second public site. In that copy only, replace the download with the portable archive built by `python 2026/ringdown/package_release.py --portable /path/to/second-site/2026/ringdown/Kerr-Ringdown.zip`. It includes all observations, histograms, checkpoints and schedules. The two optional coordinate caches can be regenerated as described in [the study](../2026/ringdown/ALLOCATION.md). Keep the original ZIP from `sync-ringdown.py` in the local web tree. Run `python web/source/pages-downloads.py` last for GitHub Pages. The primary buttons serve the portable archive. The GitHub Pages mirror divides the complete archive into study materials, six raw histogram logs from the first two experiments, and four compiled-search logs plus two coordinate caches. Unpack all three into a shared directory and verify the combined tree with `sha256sum -c SHA256SUMS.txt`. A repository checkout already includes every file under `2026/ringdown`.
