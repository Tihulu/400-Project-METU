# Eğri uzayda parçacıklar ve dalgalar · 2026

**Çağıl Benibol** · University of Cologne

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [42 çalışmanın tamamı](../walkthroughs/) · [Kurulum](../walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 512 kod hücresinin çıktıları kayıtlı. Kerr–Newman spectral barriers için [notebook’u aç](../walkthroughs/2026/spectral-barriers/Spectral-Barriers.ipynb) veya [Python kodunu incele](../walkthroughs/2026/spectral-barriers/Spectral-Barriers.py).

## Yeni çalışma · SU(2) kafesinde kütle aralığı · Açık plaket zincirleri

**[Zinciri incele](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/index.html?lang=tr)** · [Taslak (PDF, 21 sayfa)](yang-mills-su2/SU2-Gap-Note.pdf) · [Çalıştırılmış defter (19 adım)](yang-mills-su2/SU2-Walkthrough.ipynb) · [Python](yang-mills-su2/SU2-Walkthrough.py) · [Kod ve veri](yang-mills-su2/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/yang-mills-su2.zip)

**Tüm zincir uzunlukları ve bağlaşımlar için ortak bir pozitif alt sınır var mı?** Yan yana $N$ karenin oluşturduğu, uçları açık $1\times N$ şeridi $\eta=1$ için inceliyoruz. Bağ spinlerine üst sınır koymuyoruz. Her sabit $N$ için tüm $x=g_0^2>0$ değerlerinde $a\Delta_N\ge b_N>0$ elde ediyoruz. Zincir uzadıkça $b_N$ sıfıra yaklaşıyor. Tüm bağlaşımlarda üç kare için $a\Delta_3\ge 3/4$, dört kare için $a\Delta_4\ge 1/8$ elde ediyoruz.

$x\ge 10/3$ olduğunda $a\Delta_N\ge 291x/400$ sınırı her $N$ için geçerli. Zayıf bağlaşımda $a\Delta_N\ge 1$ sonucunu zincir uzadıkça daralan $0<x\le 10^{-6}/N^4$ aralığında elde ediyoruz. Hem $N$’den hem de $x$’ten bağımsız pozitif bir alt sınır henüz kanıtlanmadı. Süreklilik limitinde kütle aralığı sorusu da açık.

## Kerr–Newman modlarını kuantum algoritmalarıyla bulmak neden zor?

**[İki mod ailesini karşılaştır](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/)** · [Makale](spectral-barriers/Spectral-Barriers.pdf) · [Bir aramayı adım adım izle](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/#replay) · [Çalıştırılmış notebook](spectral-barriers/Spectral-Barriers.ipynb) · [Kod ve veriler](spectral-barriers/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/Spectral-Barriers.zip)

Radyal koordinatları değiştirmek, küçük bir tekil değeri ayırt etmeyi kolaylaştırırken hazırlanan kuantum durumunun ilgili tekil vektörle örtüşmesini azaltabiliyor. Bu etkiyi elektrik yüklü ve dönen bir kara delik için **2.880 simüle edilmiş aramada** inceledik.

Altı yeni spin değerinde mod ailesine göre yöntem seçmek ortalama mantıksal CNOT sayısını **%31,82** azalttı. %1 toleransta kütleçekim ağırlıklı dalda 15 başarı kaybettik, elektromanyetik ağırlıklı dalda 27 başarı kazandık. Toplamdaki 524/576 → 536/576 değişimi belirsizlik içinde kaldı. %0,1 toleransta başarı sayısı 74’ten 142’ye yükseldi. Klasik çözücü 12 koşulun tamamında iki hedefe de ulaştı. **Kuantum avantajı gösterilmedi.**

[İspatlar ve varsayımlar](spectral-barriers/PROOFS.md) · [Literatür karşılaştırması](spectral-barriers/RELATED-WORK.md) · [İstatistiksel kontroller](spectral-barriers/VALIDATION.md) · [Araştırma kaydı](research-notes/2026-12-17/)

## Kerr devre maliyeti ve ölçeklenebilirlik

**[Etkileşimli crossover araştırması](https://tihulu.github.io/400-Project-METU/2026/crossover/)** — SVD kullanmayan üç köşegenli kodlama, 32 satırda 455 yerine 248 CNOT ve 64 satırda 1.847 yerine 464 CNOT kullanıyor. Karşılaştırılan devreler sırasıyla bir ve iki yardımcı kübit kullanıyor. 864 ana arama, 96 ek ölçüm aralığı denemesi ve 480 tam sonlu matris araması ideal binom örneklemesiyle gerçekleştirildi. Ayrı 20 devre Qiskit Aer'de çalıştırıldı. Klasik Leaver çözümü yaklaşık 1 ms sürdü. Devre maliyetinde crossover gözlendi, toplam hesaplama süresinde kuantum avantajı gösterilmedi.

[İngilizce makale](crossover/paper/Crossover.pdf) · [Çalıştırılmış notebook](crossover/Crossover.ipynb) · [Kod ve veriler](crossover/) · [Tam ZIP](https://tihulu.github.io/400-Project-METU/2026/crossover/Kerr-Crossover.zip)

[English](README.md) · **Türkçe** · [Ana sayfa](../README.tr.md)

[İlk modelde](../study/README.tr.md) yarıçap yalnızca enerji ölçeğini belirler. [Küresel kabukta](../lab/README.tr.md) ise parçacık iki duvar arasında hareket eder. Önce duvarları koruyoruz. Parçacığın yerine bir alan koyarsak geometrinin izini hangi dalgalarda görebiliriz? Kaynak dönüyorsa parçacığın enerjisi nasıl değişir?

| Çalışma | Etkileşimli rehber | Notebook | Makale |
|---|---|---|---|
| [Kerr titreşimleri](ringdown/README.tr.md) | [GW250114](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html) | [220 / 221](ringdown/Ringdown.tr.ipynb) | [PDF](ringdown/paper/Ringdown.pdf) |
| Küresel boşluklar | [Eğri uzayda dalgalar](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr) | [Frekans oranları](PHYS400-2026.tr.ipynb) | [PDF](paper/Matched-Cavities.pdf) |
| [Kerr geometrisi](kerr/README.tr.md) | [Dönen bir kara deliğin çevresinde](https://tihulu.github.io/400-Project-METU/2026/tr.html) | [Kerr VQE](kerr/Kerr-VQE.tr.ipynb) | [PDF](kerr/paper/Kerr-VQE.pdf) |

## İki kübitle Kerr titreşim modlarını aramak

Birleşmeden sonra kalan kara delik hangi frekanslarda titreşir? GW250114 için seçilen kütle ve spinde iki modun frekansları **247,53 ve 241,84 Hz**. İlk üstton, temel moddan yaklaşık üç kat hızlı sönüyor. [İki kübitlik simülasyonu](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html#data) LIGO–Virgo–KAGRA’nın yayımladığı sonuçlarla karşılaştırdık. Ham dedektör verilerine yeniden model uydurmadık.

Algoritma denklemi çok küçük bir hatayla çözüp yine de başka bir modu bulabiliyor. [Spini 0,85’ten 0,90’a çıkar](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html#tracking), sonra 0,875 ara adımını dene. Çözüm 222’den hedeflenen 221 moduna geçiyor.

[Etkileşimli çalışma](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html) · [İngilizce makale](ringdown/paper/Ringdown.pdf) · [Jupyter defteri](ringdown/Ringdown.tr.ipynb) · [Kod ve sayımlar](ringdown/README.tr.md) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown.zip)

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
