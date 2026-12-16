# Eğri uzayda parçacıklar ve dalgalar · 2026

**Çağıl Benibol** · University of Cologne

[English](README.md) · **Türkçe** · [Ana sayfa](../README.tr.md)

[İlk modelde](../study/README.tr.md) yarıçap yalnızca enerji ölçeğini belirler. [Küresel kabukta](../lab/README.tr.md) ise parçacık iki duvar arasında hareket eder. Burada iki farklı soruyu inceliyoruz. Parçacığın yerine bir alan koyarsak geometrinin izini hangi dalgalarda görebiliriz? Kaynak dönüyorsa parçacığın enerjisi nasıl değişir?

| Çalışma | Etkileşimli rehber | Notebook | Makale |
|---|---|---|---|
| Küresel boşluklar | [Eğri uzayda dalgalar](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr) | [Frekans oranları](PHYS400-2026.tr.ipynb) | [PDF](paper/Matched-Cavities.pdf) |
| [Kerr geometrisi](kerr/README.tr.md) | [Dönen bir kara deliğin çevresinde](https://tihulu.github.io/400-Project-METU/2026/tr.html) | [Kerr VQE](kerr/Kerr-VQE.tr.ipynb) | [PDF](kerr/paper/Kerr-VQE.pdf) |

## Kerr geometrisi

Dönen bir kara deliğin yakınında açısal momentumu ters çevirdiğimizde parçacığın enerjisi nasıl değişir? [Kerr çalışmasında](kerr/README.tr.md) metrikten başlayıp iki kübitlik devrenin Qiskit Aer sayımlarına kadar ilerliyoruz.

[Simülasyon verileri](kerr/kerr-results/) · [LaTeX kaynağı](kerr/paper/Kerr-VQE.tex) · [Site kaynak kodu](../web/2026/)

## Küresel bir boşluğun titreşimleri geometrisini ele verir mi?

**[Eğri uzayda dalgalar · Etkileşimli laboratuvarı aç](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr)**

Aynayı kaydır, Hamiltonyeni Pauli terimlerinden oluştur ve bir ölçüm simülasyonunda hangi frekansların iki geometriyi ayırt etmeye yaradığını dene.

[Çalıştırılmış Türkçe notebook](PHYS400-2026.tr.ipynb) · [İngilizce makale](paper/Matched-Cavities.pdf) · [LaTeX kaynağı](paper/Matched-Cavities.tex) · [Sonuçlar](results/)

İki küresel ayna arasına hapsolan bir dalga belirli frekanslarda duran dalgalar oluşturur. Yalnızca frekansların oranlarını biliyorsak aynaların konumunu ve aralarındaki uzayın geometrisini bulabilir miyiz?

Notebook'ta Klein–Gordon denkleminden başlıyor, radyal Hamiltonyeni kuruyor, Pauli operatörlerine ayırıyor ve kuantum devrelerinin sonuçlarını bağımsız sayısal çözümlerle karşılaştırıyoruz. İki örnekte de 2022’deki parçacık enerjisi hesabında 1/2 katsayısının nereden geldiğini gösteriyoruz.

İngilizce sürüm için [ana sayfaya](README.md) veya doğrudan [İngilizce notebook'a](PHYS400-2026.ipynb) geçebilirsin.

### Üç deney

| Deney | Neyi değiştiriyoruz? | Ne buluyoruz? |
|---|---|---|
| A · Schwarzschild | Öz genişliği veya optik uzunluğu sabit tutarak iç duvarı kaydırıyoruz. | İkinci frekansın birincinin iki katından en büyük sapması, iki referans taramasında sırasıyla %7,527 ve %4,650 oluyor. |
| B · Konum | İkinci radyal oranı aynı olan iki duvar konumu buluyoruz. | Üçüncü radyal oran iki konumda 0,911720 ve 0,921512 değerlerini alıyor. |
| C · Geometri | Schwarzschild ve Damour–Solodukhin dış bölgelerinde iki radyal oranı eşleştiriyoruz. | Genişlik biliniyorsa ilk dipol modu iki modeli dördüncü radyal moddan daha iyi ayırıyor. Genişliği serbest bıraktığımızda ayrım zorlaşıyor. |

C deneyinde yaklaşık %0,03 frekans hatası eklediğimizde, dipol modu iki eşleşmede %91,5 ve %73,0 dengeli doğruluk sağladı. Dördüncü radyal mod iki eşleşmede de yaklaşık %50'de kaldı. Sonuçlar seçilen çiftlere, genişliğe ve hata modeline bağlı.

### Notebook'u çalıştırma

Python 3.12 kullandık. Linux veya macOS'ta `2026` klasöründe şu komutları çalıştır.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install jupyterlab
python -m jupyter lab
```

JupyterLab’de [Türkçe defteri](PHYS400-2026.tr.ipynb) aç ve hücreleri sırayla çalıştır. İki dil sürümü de bağımsız çalışır. Dış veriye veya eski proje dosyalarına gerek yok. İkisi de aynı `results/` ve `paper/` klasörlerindeki CSV dosyalarını ve şekilleri yeniler. Makale metnindeki sayılar varsayılan deneyler içindir. Parametreleri değiştirirsen metin kendiliğinden güncellenmez. Süreler makineye, son basamaklar sayısal kütüphanelere göre değişebilir.

#### Simülatörde hangi hesaplar yapılıyor?

VQE, SSVQE ve VQD hesaplarında dört sinüs fonksiyonunu iki kübite kodluyoruz. Ayrı bir testte 4–12 kübitlik konum ızgarasında Pauli ayrışımını, durum hazırlamayı ve kapı sayılarını inceliyoruz. İdeal durum vektörleriyle eniyileme yapıyoruz. Son ölçümleri Qiskit Aer ve tekrarlı çok terimli örnekleme ile sınıyoruz.

Yayımlanan hesapların tamamı klasik bilgisayarda yürütüldü. İsteğe bağlı fiziksel işlemci hücresi kapalıdır. Bu hücreyi kullanmak için IBM Quantum hesabı, uygun cihaz seçimi ve uyumlu `qiskit-ibm-runtime` kurulumu gerekir. Önce kullanım bütçeni kontrol et ve erişim bilgilerini notebook'a yazma.

### Tabloları okuma

| CSV dosyaları | İçerik |
|---|---|
| [scan](results/scan.csv), [peaks](results/peaks.csv), [positions](results/positions.csv) | Konum taraması, tepe noktaları ve ikinci oranı aynı olan iki konum |
| [matched_modes](results/matched_modes.csv), [matched_sweep](results/matched_sweep.csv) | İki referans çifti, yakın parametrelerde 18 eşleşme, saat oranları ve sayısal denetimler |
| [profile_fit](results/profile_fit.csv), [frequency_noise](results/frequency_noise.csv) | Sabit veya değişken genişlikte uyum ve frekans hatalarıyla model seçimi |
| [grid_pauli](results/grid_pauli.csv), [embedding](results/embedding.csv) | Pauli terim sayıları, durum hazırlama maliyeti ve ızgara hataları |
| [algorithms](results/algorithms.csv), [basis_size](results/basis_size.csv), [gap_bias](results/gap_bias.csv) | Eniyileme hatası, sinüs sayısı ve kesmenin modeller arası farka etkisi |
| [aer_counts](results/aer_counts.csv), [shot_trials](results/shot_trials.csv) | İki okuma koşulunda 80 devrenin ham sayımları ve devre olasılıklarından yinelenen denemeler |

Boyutsuz frekansları Mω, uzunlukları M biriminde veriyoruz. CSV dosyalarında ondalık ayırıcı noktadır. `balanced` alanı iki sınıfın doğru seçim oranlarının ortalamasını 0–1 aralığında verir. `frequency_noise.csv` için her modelin yarıçapını yeniden uyduruyoruz. `shot_trials.csv` için konumları sabit tutuyoruz. İki test farklı soruları yanıtlıyor.

### Makaleyi derleme

İki sütunlu İngilizce makalenin Methods bölümünde yöntemi sekiz adımda anlatıyoruz. [modes](paper/modes.pdf), [spectrum](paper/spectrum.pdf) ve [accuracy](paper/accuracy.pdf) şekillerini LaTeX kaynağıyla aynı klasörde tut.

```bash
cd paper
tectonic Matched-Cavities.tex
```

XeLaTeX ile iki kez derlemek de mümkün. Kaynakça metnin içinde.

Bu çalışma sentetik verilere dayanıyor. Modlar yalnızca aynalar arasındaki bölgeyi örnekliyor. İç aynanın ötesinde bir olay ufku veya solucan deliği boğazı bulunup bulunmadığını kanıtlayamaz ve Hawking ışınımını ölçmezler.
