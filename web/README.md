# Interactive guide · METU Physics 400

[English](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/) · [Türkçe](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr) · [Presentation](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/#presentation) · [Sunum](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#presentation) · [Executed notebooks](../notebooks/)

The static site includes a model explorer, a basis-change experiment, a Pauli eigenstate calculator, seven Python lessons and six archived plots with a movable cursor. The presentation supports arrow keys, swipes and Escape. The browser evaluates the radius factor using the five exact diagonalization results from [the width study](../notebooks/variable-width.ipynb). The model page and CSV use a 0.1–6.0 radius range. The 2022 scans end at 3.9. The Python guide uses fixed inputs independently of the sliders.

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

The verifier recomputes five spectra with NumPy, compares the archived PNGs byte-for-byte, checks internal links and confirms that the seven displayed Python blocks match [the script](vqe_example.py). To update the generated files after editing [the templates and code](source/), run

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

Ana klasörde yukarıdaki yerel sunucu komutunu çalıştırıp [Türkçe sayfayı](http://127.0.0.1:8000/tr.html) aç. Kütle, yarıçap ve kübit sayısı üstteki enerji grafiğini belirler. Eski sonuçların sürgüsü bu ayarlardan bağımsızdır. Sunumda ok tuşlarını kullanabilir veya ekranı kaydırabilirsin. Esc sunumu kapatır.

[Defter ortamında](../notebooks/README.tr.md) `python web/source/verify.py` komutu beş spektrumu yeniden hesaplar, görselleri özgün kayıtla ve sitedeki kodu betikle karşılaştırır. Kaynak şablonlarını değiştirirsen yukarıdaki yeniden üretim komutlarını sırayla çalıştır. Kapaktaki yığılma diski temsili bir görselleştirmedir.

## Licensing

Original site code, documentation and illustration are provided under [AGPL-3.0-only](../LICENSE). The [project license scope](../README.md#license) applies to archived material. See [licenses.txt](licenses.txt) for KaTeX, Highlight.js, DM Sans and Newsreader. GitHub’s mark identifies the linked repository.
