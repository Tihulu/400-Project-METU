# Interactive guide · METU Physics 400

[English](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/) · [Türkçe](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr) · [Presentation](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#presentation) · [Sunum](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#presentation) · [Executed notebooks](../notebooks/)

I built this page around the two curves in my 2022 talk. The [13-slide presentation](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#presentation) supports arrow keys, swipes and Escape. The [original slides](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) are still available.

| Panel | Where the values come from |
| --- | --- |
| [Model](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#model) | The browser multiplies the exact $K_q$ minima from the [width study](../notebooks/variable-width.ipynb) by the radial scale. The CSV spans 0.1 to 6.0 in steps of 0.05. |
| [2022 results](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#runs) | Six saved plots up to 3.9. Their radius cursor is independent of the model above. [Pixel measurements](../further/radius_audit.csv) include a two-pixel tolerance for comparison. |
| [Optimizers](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#optimizers) and [Lanczos](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#lanczos) | I ran 120 fits and 13 eigenvalue calculations locally. The browser reads the results embedded at build time. |
| [Reversibility](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#purity) and [scattering](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#waves) | The purity follows the analytic expression for two qubits. Transmission and reflection come from 90 numerical integrations in the Schwarzschild exterior. |
| [Theory and code](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#guide) | Seven Python examples with fixed inputs, a position and momentum demo and an interactive calculation of Pauli eigenvalues. |

## Local copy

Run this from the repository root and open [the local page](http://127.0.0.1:8000/). The HTML, equations, fonts, JavaScript and illustrations are self-contained in this directory. Links to GitHub and external references require internet access.

```bash
python -m http.server 8000 --bind 127.0.0.1 --directory web
```

The local Turkish page is `/tr.html`. For a preset, try `/tr.html?M=5&r=1&q=6#model`. Append `#step-2` to either page to open the Fourier experiment. The model explorer and the archive viewer use independent controls.

## Verify or regenerate

Use the repository's [Python 3.12 notebook environment](../notebooks/README.md). Only rebuilding the HTML and fonts requires Node.js and npm.

```bash
python web/vqe_example.py
python web/source/verify.py
```

The verifier recomputes five spectra with NumPy, compares the archived PNGs byte-for-byte, checks internal links and confirms that the seven displayed Python blocks match [the script](vqe_example.py). It also compares the numerical panels to the three CSV tables in [further](../further/). Keep those tables and the original radial notebook in the checkout. The [experiment templates](source/experiments.in), [JavaScript](source/experiments.js) and [styles](source/experiments.css) are bundled by `make.py`. To update the generated files after editing [the templates and code](source/), run

```bash
npm ci --prefix web/source --ignore-scripts
python web/source/figures.py
python web/source/make.py
node web/source/bundle.cjs
python web/source/verify.py
```

- [figures.py](source/figures.py) reads saved PNGs without running the old notebook. It estimates the coordinate scale from tick marks, locates red points by color and checks the two statevector scans against the cumulative scaling rule. A covered marker is left unresolved. These readings have finite image resolution.
- [make.py](source/make.py) combines the bilingual [page](source/page.template), [lessons](source/guide.py), [basis experiment](source/basis.in) and [archive](source/archive.in). Edit the source files and `web/vqe_example.py`, then rebuild. [bundle.cjs](source/bundle.cjs) renders KaTeX, applies Python highlighting and bundles local font data.
- [render_hero.py](source/render_hero.py) integrates Schwarzschild null geodesics for the header illustration. Disk emission, colors, glow and stars are stylized. The image is independent of the VQE output. To render a new copy with about 1 GiB of RAM, run `python web/source/render_hero.py my-render.webp`.

## Türkçe kullanım

Ana klasörde yukarıdaki yerel sunucu komutunu çalıştırıp [Türkçe sayfayı](http://127.0.0.1:8000/tr.html) aç. Kütle, yarıçap ve kübit sayısı üstteki enerji grafiğini belirler. Eski sonuçların sürgüsü bu ayarlardan bağımsızdır. Sunumda ok tuşlarını kullanabilir veya ekranı kaydırabilirsin. Esc sunumu kapatır. [Yeni deneyler](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#further) bölümünde altı optimizasyon yöntemini karşılaştırabilir, kübit sayısını 16’ya kadar artırabilir, saflığın zamanla değişimini ve dalganın ne kadarının ufka ulaştığını inceleyebilirsin. Sayfalara veriyi [hesaplama betiklerinin](../further/README.tr.md) ürettiği tablolardan aktardım.

[Defter ortamında](../notebooks/README.tr.md) `python web/source/verify.py` komutu beş spektrumu yeniden hesaplar, görselleri özgün kayıtla ve sitedeki kodu betikle karşılaştırır. Kaynak şablonlarını değiştirirsen yukarıdaki yeniden üretim komutlarını sırayla çalıştır. Kapaktaki yığılma diski temsili bir görselleştirmedir.

## Licensing

Original site code, documentation and illustration are provided under [AGPL-3.0-only](../LICENSE). The [project license scope](../README.md#license) applies to archived material. See [licenses.txt](licenses.txt) for KaTeX, Highlight.js, DM Sans and Newsreader. GitHub’s mark identifies the linked repository.
