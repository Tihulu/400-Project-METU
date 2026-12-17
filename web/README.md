# Particles and waves in curved space

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/)

[Nine interactive experiments](https://tihulu.github.io/400-Project-METU/#contents) · [Search all 41 studies](https://tihulu.github.io/400-Project-METU/#all-studies) · [Türkçe](https://tihulu.github.io/400-Project-METU/tr.html#contents) · [Python and Jupyter](../walkthroughs/)

## Reading the project

Pick an experiment in the [directory](https://tihulu.github.io/400-Project-METU/#contents) or open one of the [seven papers](https://tihulu.github.io/400-Project-METU/#papers). The **Interactive site** link below each paper also appears inside the reader.

The physics guide starts with the [corrected four-qubit calculation](https://tihulu.github.io/400-Project-METU/#study). Change the radius, inspect the Hamiltonian and compare the energy with 39 independent fits. The [geometry studies](https://tihulu.github.io/400-Project-METU/#geometry-guide) let a wave occupy a finite region.

The [radiation chapter](https://tihulu.github.io/400-Project-METU/#thermal-story) follows the Hawking temperature to the observatory. The [ringdown chapter](https://tihulu.github.io/400-Project-METU/#study-ringdown) follows two decaying modes of a merger remnant. The [circuit comparisons](https://tihulu.github.io/400-Project-METU/#new-studies) test the cost of finding those modes.

The [2022 archive](https://tihulu.github.io/400-Project-METU/#origins) preserves the original loop, its correction, the poster and the presentation.

### Adding a study

The home pages use the same [code catalogue](../walkthroughs/catalog.json) as the [source index](https://tihulu.github.io/400-Project-METU/source-code/). Add the matching Python path to [routes.json](source/routes.json) with its chapter number, Turkish title, English destination, Turkish destination and bilingual search terms. Entries appear in file order within each chapter. Run `python web/source/build-code-index.py` and `python web/source/build-home.py`. The latter checks that every catalogue entry has one destination in each language.

The `sites` mapping in [build-home.py](source/build-home.py) supplies the links for both the experiment directory and the [paper cards](source/reader.in). The reader reuses each card’s destination. Existing links to `#studies` open the directory. Use `#geometry-guide` for the geometry chapter.

The illustrated [topic list](source/contents.in), [original radius check](source/origins.in), [mass calculator](source/radiation.in) and [resource links](source/library-links.in) are included by the bilingual [home template](source/home.in). Keep older fragment identifiers available through the reference guide. Verify links on the deployed site as well as in a local checkout.

## Latest study · What limits a quantum search for Kerr–Newman modes?

**[Explore the two mode families](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/)** · [Read the paper](../2026/spectral-barriers/Spectral-Barriers.pdf) · [Replay a search](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/#replay) · [Executed notebook](../2026/spectral-barriers/Spectral-Barriers.ipynb) · [Code and data](../2026/spectral-barriers/) · [Download ZIP](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/Spectral-Barriers.zip)

Changing radial coordinates can make a small singular value easier to resolve while moving the prepared quantum state away from its singular vector. We tested this trade-off in **2,880 simulated searches** for the frequency and angular separation constant of a charged, rotating black hole.

On six held-out spins, choosing the radial method by mode family reduced mean logical CNOTs by **31.82%**. The gravity-led branch lost 15 hits at 1% tolerance. The electromagnetic-led branch gained 27. The pooled change from 524/576 to 536/576 remains uncertain. At 0.1% tolerance, hits rose from 74 to 142. A classical banded solver reached both targets in all 12 configurations. **No quantum advantage was established.**

[Conditional bounds and assumptions](../2026/spectral-barriers/PROOFS.md) · [Comparison with earlier work](../2026/spectral-barriers/RELATED-WORK.md) · [Statistical checks](../2026/spectral-barriers/VALIDATION.md) · [Research log](../2026/research-notes/2026-12-17/)

## Circuit costs in Kerr ringdown searches

Can a larger register beat the classical continued fraction? We compare dense SVD readout with a tridiagonal block encoding across 4–64 retained radial amplitudes. The sparse circuit first uses fewer CNOTs at 32 rows (248 versus 455), and at 64 rows uses **464 versus 1,847**, a 74.9% reduction. These counts exclude state preparation and routing. The two encoders use one and two flag qubits respectively.

At fixed radial cutoff N = 192 and a common budget of 1,566,720 simulated shots per search, recovery within 1% becomes less reliable as the register grows. The study contains **864 primary searches, 96 exploratory radius trials and 480 full finite-matrix searches** using ideal binomial counts, alongside 20 separately compiled Qiskit Aer measurement checks. The warmed scalar solver takes about 1 ms for either target mode. The gate-count crossover offers a practical circuit-design result. No end-to-end quantum advantage or hardware result is established.

[Interactive study](https://tihulu.github.io/400-Project-METU/2026/crossover/) · [Paper](../2026/crossover/paper/Crossover.pdf) · [Executed notebook](../2026/crossover/Crossover.ipynb) · [Code and all results](../2026/crossover/) · [Complete ZIP](https://tihulu.github.io/400-Project-METU/2026/crossover/Kerr-Crossover.zip)

**[Start the experiment](https://tihulu.github.io/400-Project-METU/#study)** · [Türkçe](https://tihulu.github.io/400-Project-METU/tr.html#study) · [Read all seven papers](https://tihulu.github.io/400-Project-METU/#papers)

**[Kerr ringdown · GW250114](https://tihulu.github.io/400-Project-METU/2026/ringdown/)** · [Türkçe](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html) · [Code, notebooks and data](../2026/ringdown/)

[Compare compact circuits and adaptive measurements](https://tihulu.github.io/400-Project-METU/2026/ringdown/#adaptive-search) across 320 searches and 40 controls. [Inspect the method and all results](../2026/ringdown/ALLOCATION.md).

[Compare three and five qubits under gate noise](https://tihulu.github.io/400-Project-METU/2026/ringdown/#gate-search) across 480 compiled searches. Follow the two decaying modes, test the overtone switch and [compare the 480 ideal-gate simulations](https://tihulu.github.io/400-Project-METU/2026/ringdown/#replication) with the original 240 searches. [Inspect GWOSC recordings and change the fit window](https://tihulu.github.io/400-Project-METU/2026/ringdown/#strain). [All follow-up studies](https://tihulu.github.io/400-Project-METU/#new-studies) are accessible from the home page.

Choose a radius, build the Hamiltonian and highlight its Pauli terms. Flip four signs to find the ground state. Then compare the prediction with [39 independent statevector fits](../further/PHYS400-39-radius.csv). The [notebook](../study/Ground-State-Energy.ipynb) and [paper](../study/paper/Ground-State-Energy.pdf) work independently of the website.

## Where the physics leads

At fixed radius a single factor scales the energy. Give the particle room to move in a [spherical shell](https://tihulu.github.io/400-Project-METU/lab/#geometry). From there, compare [field modes](https://tihulu.github.io/400-Project-METU/2026/cavities/) or reverse the angular momentum in [Kerr spacetime](https://tihulu.github.io/400-Project-METU/2026/).

The [technical reference](https://tihulu.github.io/400-Project-METU/reference.html) keeps the calculators, slides and historical material together. Earlier links to individual panels still work. Radiation and telescope data have their own [observatory](https://tihulu.github.io/400-Project-METU/observatory/).

## Refresh the Kerr–Newman study

The [study directory](../2026/spectral-barriers/) contains the verified snapshot. Build scripts preserve the earlier studies. After updating and verifying the research manifest, run these commands from the repository root.

```sh
python web/source/sync-spectral-barriers.py
python web/source/paper-pages.py spectral-barriers
python web/source/build-home.py
python web/source/check-home.py
```

The existing Pages-specific Ringdown archive step still applies after rebuilding the home page. The Kerr–Newman archive is identical on both hosts.

## Build and check

Edit the bilingual [study](source/home.in) and [paper reader](source/reader.in). From the repository root, run `python web/source/build-home.py` to regenerate both landing pages. To serve a local copy, run `python -m http.server 8000 --bind 127.0.0.1 --directory web` and open [the homepage](http://127.0.0.1:8000/).

After changing the main paper, run the following with PyMuPDF, Pillow, Playwright and Chromium installed.

```bash
python web/source/paper-pages.py energy --from-study
python web/source/build-home.py
python web/source/check-home.py
```

The browser check covers both languages, the search and filters, the repeated-radius and temperature calculations, the 16 sign patterns, all 39 energies, each paper page and the archived Hawking experiments. [Maintenance](Maintenance.md#github-pages) lists the release files, build dependencies and separate laboratory tests.

[License scope](../Reference.md#license) · [Third-party credits](licenses.txt)

