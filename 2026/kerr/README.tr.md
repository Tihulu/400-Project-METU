# Kerr geometrisinde radyal hareket

Çağıl Benibol · University of Cologne · 2026

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [41 çalışmanın tamamı](../../walkthroughs/) · [Kurulum](../../walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 493 kod hücresinin çıktıları kayıtlı. A particle in Kerr spacetime için [notebook’u aç](../../walkthroughs/2026/kerr/Kerr-VQE.ipynb) veya [Python kodunu incele](../../walkthroughs/2026/kerr/Kerr-VQE.py).

**[Etkileşimli deney](https://tihulu.github.io/400-Project-METU/2026/tr.html)** · [English](README.md)

[Çalıştırılmış Türkçe defter](Kerr-VQE.tr.ipynb) · [İngilizce makale](paper/Kerr-VQE.pdf) · [LaTeX kaynağı](paper/Kerr-VQE.tex)

Bu klasörde, dönen bir kara deliğin ekvatorunda iki duvar arasına koyduğum test parçacığının en düşük enerjisini hesaplıyorum. Hamiltonyeni önce konum bazında kuruyor, ardından ilk dört sinüs modunda iki kübitle temsil ediyorum. Bu iki çözüm arasındaki farkı, VQE’nin kendi hatasından ve sonlu ölçümlerin getirdiği belirsizlikten ayırıyorum.

**[İki kübitle Kerr titreşim modlarını aramak](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html)** · Devam çalışmasında iki duvar arasındaki parçacıktan kütleçekim pertürbasyonlarına geçiyor, iki modun sönümünü GW250114 ile karşılaştırıyoruz. [Jupyter defteri](../ringdown/Ringdown.tr.ipynb)

## Nasıl okurum?

Defterin 1–12. bölümleri makalenin tamamını adım adım yeniden üretir. Tek başına defter dosyası yeterli. İlk çalıştırmada hiçbir çıktı dosyası yazmaz. Son hücrede spin, açısal momentum ve mod sayısı değiştirilebilir.

13–15. bölümlerde Kerr saçılması, Schwarzschild dalga paketi, Gaia BH3 ve gama ışını sınırı bulunur. Bu örnekler parçacık modelinin nerede bittiğini gösterir. Gözlemsel hesaplar VQE enerjisine uyum yapmaz.

## Temiz ortam

Python 3.12 ile `2026/kerr/` dizininde şu komutları çalıştır.

```bash
python3.12 -m venv .venv-kerr
source .venv-kerr/bin/activate
python -m pip install -r requirements-kerr.txt
python -m jupyter lab Kerr-VQE.tr.ipynb
```

Çekirdeği yeniden başlatıp hücreleri sırayla çalıştır. IBM hesabı veya ağ erişimi gerekmez. Paketlerin ilk kurulumu internet gerektirebilir. Elle girilen sürümler denenen ortama karşılık gelir. BLAS, derleyici veya paket sürümü değişirse son basamaklar, SLSQP çağrı sayıları ve tekil rastgele sayımlar değişebilir.

**Çıktı üretmek için** ilk hücrede `KAYDET = True` seç. Bu ayar yalnızca `kerr-results/` ve `paper/kerr-figures/` altındaki aynı adlı sonuçları yeniler. Varsayılan veri ve grafikler pakette hazırdır. Mevcut başka bir çalışmanın `results/` dizinine yazılmaz. Makaledeki sayılar sabit deney içindir ve yeni parametrelerle kendiliğinden güncellenmez.

## Makaleyi derleme

```bash
cd paper
tectonic Kerr-VQE.tex
```

Alternatif olarak UTF-8 destekli XeLaTeX ile `xelatex Kerr-VQE.tex` komutunu iki kez çalıştırabilirsin. Kullanılan LaTeX paketleri geometry, amsmath, amssymb, booktabs, graphicx, fancyhdr ve hyperref. Kaynakla birlikte kerr-figures dizinini de taşı.

## Tablolar

| Dosya | İçerik |
|---|---|
| [pauli.csv](kerr-results/pauli.csv) | 16 konum, a = 0.9, L = +3 için dört modlu operatörün sıfırdan farklı katsayıları |
| [scan.csv](kerr-results/scan.csv) | Dört ızgara, altı spin, iki yön ve iki ideal optimizasyon yöntemi. q konum etiketinin genişliği, active devredeki kübit sayısı |
| [basis.csv](kerr-results/basis.csv) | 8–512 nokta ve 1–16 modla klasik yakınsama kontrolü |
| [aer.csv](kerr-results/aer.csv) | Beş Qiskit Aer devresinden 20.480 ham okumanın bit dizilerine göre sayımları |
| [trials.csv](kerr-results/trials.csv) | 192 sonlu ölçümlü Rotosolve eğitimi, açılar, tam beklenti, bağımsız okuma ve üç turluk ideal kontrol |
| [summary.csv](kerr-results/summary.csv) | Eğitim farkı, son okuma RMSE değeri ve eşleştirilmiş bootstrap sonuçları |
| [scattering.csv](kerr-results/scattering.csv) | İki yönde açık sınır skaler dalga çözümü |
| [checks.csv](kerr-results/checks.csv) | Dalga paketi, koşullu BH3 kütlesi ve gama ışını nicelikleri |

**Denetim.** Koşulların her birinde 32 başlangıç var. Ölçüm planları başlangıçları paylaşıyor ve bağımsız sayım akışları kullanıyor. Her çağrıya ön ölçümler dahil 2048 okuma ayrılıyor. Eşik toleransları ve sınamalar ilgili hücrelerde bulunuyor. Bütün Qiskit hesapları yerel benzetimlerdir.

## Kaynak ve kapsam

İlk Kerr deneyindeki 96 ideal çözümü burada yeniden hesapladım. [Sonuç tablosunu](kerr-results/scan.csv) etkileşimli deneyle karşılaştırabilirsin. Aynı Kerr operatörüne sonlu ölçüm bütçesi uygulanarak 192 ek eğitim yapıldı. Eski kabuk benzetiminin iki kayıtlı ortalaması ve seçili saçılma noktaları defterde açıkça işaretli. Gökbilim verilerinin kaynağı ve hazır foton şablonu son bölümde verilmiştir.

Kod, Çağıl Benibol’un [2022’deki çalışmasının](https://github.com/Tihulu/400-Project-METU/tree/main/2022) devamıdır. Projedeki kodun AGPL-3.0-only koşulları ve üçüncü tarafların kendi bildirimleri korunur. Lisans metni için [LICENSE](../../LICENSE) dosyasına bak.
