# Kara deliğin dışında bir kuantum parçacığı

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · Fizik yüksek lisans öğrencisi · [English](README.md)

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [41 çalışmanın tamamı](../walkthroughs/) · [Kurulum](../walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 493 kod hücresinin çıktıları kayıtlı. A particle between two walls için [notebook’u aç](../walkthroughs/lab/walkthrough.ipynb) veya [Python kodunu incele](../walkthroughs/lab/walkthrough.py).

[İlk modelde](../study/README.tr.md) yarıçap yalnızca enerji ölçeğini belirler. Bu deneyde parçacık iki küresel duvar arasında hareket edebiliyor. Duvarları aralarındaki öz uzaklığı sabit tutarak birlikte kaydırdığımızda temel durum enerjisi nasıl değişir?

| | Etkileşimli laboratuvar | Sekiz sayfalık rapor | Çalıştırılmış defter |
|---|---|---|---|
| Türkçe | [Deneyi incele](https://tihulu.github.io/400-Project-METU/lab/tr.html) | [report.tr.pdf](report.tr.pdf) | [walkthrough.tr.ipynb](walkthrough.tr.ipynb) |
| English | [Explore the experiment](https://tihulu.github.io/400-Project-METU/lab/) | [report.pdf](report.pdf) | [walkthrough.ipynb](walkthrough.ipynb) |

## Posterden gökyüzüne

1. [Poster ve beş hedef](https://tihulu.github.io/400-Project-METU/lab/tr.html#poster-tests) — 4 kübit. Önce $M=0$ seçip taramayı tersine çevir. $s=(1+M/(2r))^{1/4}/2$ sabitken yalnızca eski döngünün çarpımları sırayı hatırlıyor. Her hedef için ayrı Rotosolve sonuçlarını [kaydettiğim tablodan](../further/radial_targets.csv) okuyorum.
2. [Parçacık enerjisi](https://tihulu.github.io/400-Project-METU/lab/tr.html#particle-lab) — Elektronu $R=2R_s$ konumunda tut. Yerel enerjisi 511,00 keV, sonsuzdaki enerjisi 361,33 keV. Aynı noktadan geçen, sonsuzdan durgun bıraktığım elektronun yerel enerjisi 722,66 keV. [Karşılaştırma](https://tihulu.github.io/400-Project-METU/lab/tr.html#compare-masses) proton, nötron ve müonu da aynı yerde gösteriyor. [Dalga paketi](https://tihulu.github.io/400-Project-METU/lab/tr.html#packet-lab) bu konumdaki momentum dağılımını dört kübitte örnekliyor.
3. [Küresel kabuk](https://tihulu.github.io/400-Project-METU/lab/tr.html#geometry) — İç duvar için $R_{\rm in}/M=2R/R_s$ oranını kullanabilirsin. Yalnızca geometrik oran aktarılıyor. Kabuk hesabında $G=c=\hbar=m=1$, $M=5$ ve öz genişlik $L=20$. Önce dört kübitli deneyi, ardından [3–8 kübit taramasını](https://tihulu.github.io/400-Project-METU/lab/tr.html#resolution) ve [ham sayımları](https://tihulu.github.io/400-Project-METU/lab/tr.html#readout) incele.
4. [Hawking modları](https://tihulu.github.io/400-Project-METU/lab/tr.html#hawking) — Isıl alanın doluluğunu kabuğun temel durumundan bağımsız hesaplıyorum. [Tek kaynağın akısı](https://tihulu.github.io/400-Project-METU/lab/tr.html#detector) için $F_N=\dot N_\gamma/(4\pi d^2)$. Kaynağı iki kat uzağa koyduğumda akı dörtte bire iner. Burada uzak alan için $d\ge100R_s$ kullandım. Soğurmayı, kozmolojik etkileri ve algılayıcının verimini dışarıda bıraktım.
5. [EGRET](https://tihulu.github.io/400-Project-METU/lab/tr.html#sky-lab) — Tek kaynak akısı ile gökyüzü şiddetinin birimleri farklı. [Kayıtlı spektrumlara](https://tihulu.github.io/400-Project-METU/lab/tr.html#observation) geçerken aynı kütleyi, kırmızıya kayma sınırını, bolluğu, ön plan uyumunu ve bandı seç. [Qiskit adımında](https://tihulu.github.io/400-Project-METU/lab/tr.html#quantum-bridge) dalga paketi ve ısıl mod devrelerini dışarı aktarabilirsin.
6. [Yıldız kütleli kara delikler](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) — Gaia BH3’ü seç. Aynı kütleyle kabuk enerjisini, foton tayfının tepesini ve yörünge hesabından gelen hız farklarını incele. [Çalıştırılmış defter](../notebooks/stellar.tr.ipynb)
7. **[10 M☉ ve 1 kpc ile başla](https://tihulu.github.io/400-Project-METU/lab/tr.html#diagnostics)** · [Çalıştırılmış defter](modes.tr.ipynb) — Kaynağın uzaklığını değiştir. Devre açılarını sabit tutup üç foton modunu karşılaştır. Gaia BH3 ve M87* için açısal ölçekleri kontrol et.
8. [Yöntem karşılaştırması ve ölçüm planı](https://tihulu.github.io/400-Project-METU/lab/tr.html#optimizer-lab) — Eğitim bütçesini değiştir, son okumanın maliyetini karşılaştır ve [planı CSV olarak kaydet](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan). [Çalıştırılmış defter](budget.tr.ipynb)

[Gözlemevi karşılaştırması](https://tihulu.github.io/400-Project-METU/lab/tr.html#bands) aynı kütlede RAE-2, INTEGRAL/SPI, COMPTEL ve EGRET verilerine bakıyor. Radyoda seçtiğin uzaklıkta tek kaynağı 1 sr içindeki arka planla karşılaştırıyorum. Gama ışınlarında bir topluluğun katkısını hesaplıyorum. OGLE sınırı mikro merceklenmeye dayanıyor. [Kaynaklar ve birimler](../further/observatory/README.md) · [Çalıştırılmış defter](../notebooks/observatory.tr.ipynb)

[Çalıştırılmış genişletilmiş defter](extended.tr.ipynb) · [Kayıtlar](data/) · [Tartışma](https://tihulu.github.io/400-Project-METU/lab/tr.html#synthesis) · [Sonuç](https://tihulu.github.io/400-Project-METU/lab/tr.html#conclusion)

## Teleskoplar bu kaynakları hangi bantlarda gözledi?

[Ölçülen kütleleri karşılaştır](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) · [Sgr A* gözlem bantlarını aç](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=8.54419721439e36#source-bands) · [Defter](../notebooks/source-bands.tr.ipynb) · [29 veri satırı](../further/observatory/sources.csv) · [Kaynaklar ve birimler](../further/observatory/README.md#source-bands)

Önce 10 Güneş kütleli örneği seç. Foton sayısı tayfı 736,7 Hz’de tepe yapıyor. Uzaklık deneyine iki seçenek daha ekledim. [V404 Cyg için 2,39 kpc](https://arxiv.org/abs/0910.5253), [Sgr A* için 8,277 kpc](https://arxiv.org/abs/2112.07478) kullandım. Kayıtlı beş örnek aynı kaldı. Uzaklık, boşlukta tepe frekansında alacağımız akıyı etkiliyor. Aşağıdaki frekans karşılaştırması içinse kütle ve gözlem frekansı yeterli.

| Sistem | Beklenen tepe | Gözlemlerden bir örnek |
|---|---:|---|
| V404 Cyg · 9,0 M☉ | 818,6 Hz | Temmuz 2003’te VLA, 4,86 GHz’de 0,201 ± 0,010 mJy ölçtü. |
| Cygnus X-1 · 21,2 M☉ | 347,5 Hz | Mayıs 2005’te RXTE verilerine yapılan uyumdan 3–20 keV bandında $1{,}19\times10^{-11}$ W m⁻² elde edildi. |
| Gaia BH3 · 32,7 M☉ | 225,3 Hz | Mayıs 2024’te Chandra’nın 2–10 keV bandında verdiği %90 güven düzeyindeki üst sınır $3{,}25\times10^{-18}$ W m⁻². |
| Sgr A* · 4,297 milyon M☉ | 1,715 mHz | Nisan 2017’de 213–229 GHz aralığındaki ortalama 2,4 ± 0,2 Jy. Temsilî frekans, hesapladığım tepe frekansının $1{,}28\times10^{14}$ katı. |
| M87* · 6,5 milyar M☉ | 1,133 µHz | Nisan 2017’deki EHT ve VLBI verilerine göre 230 GHz’de kompakt bileşenin akı yoğunluğu $0{,}66^{+0{,}16}_{-0{,}10}$ Jy. |

Bu ölçümlerin ve üst sınırların tümü Hawking tayfının beklenen tepe frekansının çok üzerinde. Jy cinsinden akı yoğunluğu, tayfın bir noktasındaki $\nu F_\nu$ ve bant boyunca alınan toplam akı farklı nicelikler. Sakin dönem ile parlama verilerini ayrı değerlendirmek gerekiyor. Frekans oranlarını ve her satırdaki en düşük frekans için Planck çarpanını yeniden hesaplamak istersen depo kökünde `python further/source_bands.py --csv results/source-bands.csv` çalıştır.

## Uzaklığı iki katına çıkarırsam ne değişir?

**[10 M☉ ve 1 kpc ile başla](https://tihulu.github.io/400-Project-METU/lab/tr.html#diagnostics)** · [Çalıştırılmış defter](modes.tr.ipynb) · [Beş örnek](data/modes_sources.csv) · [384 Aer okuması](data/modes_counts.csv) · [Python](modes.py)

10 Güneş kütlesinde Hawking sıcaklığını 6,17 nK buldum. Fotonlar için spin-1 geçiş tablosunu kullandığımda birim frekans başına yayılan foton sayısı **737 Hz** civarında en yüksek değerini alıyor. Projeye aldığım ilk RAE-2 ölçümü 250 kHz’de, yani bu frekansın yaklaşık 339 katında. Kütleyi 100 Güneş kütlesine çıkardığımda tepe 73,7 Hz’e iniyor. Kütleyi artırdıkça ölçüm bandından uzaklaşıyorum.

| Kütle ve uzaklık | Modeldeki tepe | Gözlem bize ne söylüyor? |
|---|---:|---|
| 10 M☉ · 1 kpc | 736,7 Hz | Varsayımsal bir örnek. Tepedeki vakum akı yoğunluğu $2{,}33\times10^{-73}$ W m⁻² Hz⁻¹. |
| [Cygnus X-1](https://arxiv.org/abs/2102.09091) · 21,2 M☉ · 2,22 kpc | 347,5 Hz | Radyo astrometrisi ve optik verilerden 21,2 ± 2,2 M☉ kütle elde edilmiş. |
| [Gaia BH3](https://arxiv.org/html/2404.10486v1#S2.T2) · 32,7 M☉ · 590 pc | 225,3 Hz | Görünen yıldızın yörüngesinin açısal yarı büyük eksenini **27,42 mas** buldum. Gaia’nın birleşik çözümü 27,39 ± 0,49 mas. |
| [M87*](https://arxiv.org/abs/1906.11243) · 6,5 milyar M☉ · 16,8 Mpc | 1,13 µHz | Kütleçekim yarıçapının açısal karşılığını **3,82 µas** buldum. EHT’nin çıkardığı değer 3,8 ± 0,4 µas. [Parlak halkanın çapı](https://arxiv.org/abs/1906.11238) ise 42 ± 3 µas. |

Bütün örneklerde dönmeyen, yüksüz bir kara delik varsaydım. Frekanslar modelin öngörüsü. Yörünge ve açısal yarıçap hesaplarında yayımlanan çözümlerin girdilerini tekrar kullandım. Bu uyum, ölçeği doğru kurduğumu kontrol etmemi sağlıyor. Bu ölçümlerden Hawking ışıması tespiti çıkaramam.

Boyutsuz frekansı $w=2\pi GM\nu/c^3$ olarak tanımladım. Bu ızgarada foton sayı spektrumunun tepesi $w_*=0{,}228$ noktasında.

$$
T_H=\frac{\hbar c^3}{8\pi GM k_B},\qquad \nu_*=\frac{w_*c^3}{2\pi GM},\qquad
F_{\nu_*}=\frac{2h\nu_*\, W(w_*)}{4\pi d^2\left(e^{8\pi w_*}-1\right)}.
$$

İki kutuplanma, paydaki 2 çarpanını veriyor. $W$ geçiş olasılıklarının $2\ell+1$ ile ağırlıklandırılmış toplamı. Uzaklığı iki katına çıkarınca vakum akısı dörtte bire iniyor. Soğuk ve manyetik alansız plazmada kesim frekansı yaklaşık $\nu_p=8980\sqrt{n_e/\mathrm{cm}^{-3}}$ Hz. Örnek olarak $n_e=0{,}08$ cm⁻³ alınca 2.540 Hz buluyorum. Tepe bu sınırın altında kalıyor. [Voyager’dan aldığım yoğunluk ölçeği](https://www.jpl.nasa.gov/images/pia17441-observed-change-in-density-shows-voyager-is-in-interstellar-space/) yalnızca bir örnek. Gerçek bir kaynak için görüş hattı boyunca plazmayı ayrıca modellemek gerekir. Ölçüm bandı dışında sinyalin arka plana oranını boş bırakıyorum.

**Altı kübitle neyi ayırt edebiliyorum?** $w$ sabitken kütleyi değiştirsem de $\langle n\rangle=1/(e^{8\pi w}-1)$ aynı kalıyor. Üç dolanık çift kullandım. Her mod için Rotosolve ile bir kez optimizasyon yapıp dışarı giden modu Qiskit Aer’de örnekledim. Tepede Bose ve VQE ortalamaları 0,00325679’a yuvarlanıyor. 256 ölçümlük 32 denemenin 19’unda yalnızca vakum gördüm. 4.096 ölçümde bu sayı sıfıra indi. Bunlar yerel devre benzetiminin sayımları. Isıl dağılımı maliyet fonksiyonuna ben verdim.

Depo kökünden Python 3.12 ile yeniden çalıştırabilirsin.

```bash
python -m pip install -r lab/requirements-extended.txt
python -m lab.modes --out fresh-modes
python -m unittest lab.test_modes
python -m jupyterlab lab/modes.tr.ipynb
```

<a id="lab16b"></a>

## 16b · Kaç ölçüm ayırayım?

[Planlayıcıyı aç](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan) · [Jupyter’da beş grafik](budget.tr.ipynb) · [Hesap kodu](budget.py) · [Testler](test_budget.py)

| Deney | Sabit tuttuğum koşullar | Neyi karşılaştırıyorum? |
|---|---|---|
| [Poster](https://tihulu.github.io/400-Project-METU/lab/tr.html#optimizer-lab) · 4 kübit | 16 açı, aynı on başlangıç, deneme başına en fazla 768 çağrı | [120 çalıştırmada](../further/optimizers.csv) ideal ve örneklemeli eğitimden sonra $\Delta E=\langle K\rangle-\pi/16$. Örneklemede her çağrıda ortak X bazında 1.024 ölçüm var. |
| [Küresel kabuk](https://tihulu.github.io/400-Project-METU/lab/tr.html#shell-errors) · 3–8 kübit | 40 duvar konumu, yöntem karşılaştırmasında dört modlu deneme uzayı | [Izgara tablolarında](data/) her ideal optimizasyonu bir kez saydım. İki ve dört modlu çözümü kendi ızgarasının kesin enerjisiyle, ızgarayı da 2.048 noktalı çözümle karşılaştırdım. |
| [Isıl devre](https://tihulu.github.io/400-Project-METU/lab/tr.html#thermal-fit) · 6 kübit | Beş frekans, iki ölçüm bütçesi, dört yöntem ve [2.560 optimizasyon](../further/thermal_optimizers.csv) | 64 başlangıçtaki ortanca mutlak hatayı 8.192 bağımsız son ölçümden önce ve sonra hesapladım. Üç çift bağımsız olduğu için paralel Rotosolve dokuz ayarla çalışıyor. |
| [Tepe](https://tihulu.github.io/400-Project-METU/lab/tr.html#readout-cost) · 6 kübit | [Her okuma boyutu için 24 çift](../further/peak_vqe.csv) | Doğrudan hazırlama $S$ ölçüm kullanıyor. Paralel Rotosolve için eğitimde $9S$, son okumada $S$ ölçüm gerekiyor. Grafikte yalnızca son okuma sayıları eşit. |
| [Planlayıcı](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan) · 6 kübit | Açılar sabit, [384 Aer okuması](data/modes_counts.csv) | Her mod ve bütçe için 32 tekrarın kaçında yalnızca vakum gördüğümü saydım. Ölçüm sayısını değiştirdiğinde kuramsal tahmin yenilenir, kayıtlı noktalar sabit kalır. |

Tek yazmacın $n=0,\ldots,7$ doluluk düzeylerini kullanıyorum. $w=2\pi GM\nu/c^3$ için $q=e^{-8\pi w}$ ve $p_n=(1-q)q^n/(1-q^8)$. Bağımsız ölçümlerde en az bir uyarılma görme olasılığı $1-p_0^S$. Örnek ortalamasının bağıl RMSE değeri $\sqrt{\mathrm{Var}(n)/S}/\langle n\rangle$. Bu iki hedefin gerektirdiği en küçük ölçüm sayıları farklı.

$$
S_P=\left\lceil\frac{\ln(1-P)}{\ln p_0}\right\rceil,\qquad
S_\epsilon=\left\lceil\frac{\mathrm{Var}(n)}{\epsilon^2\langle n\rangle^2}\right\rceil .
$$

$w=0{,}228$ için $P=0{,}95$ hedefine 922 ölçümle, $\epsilon=0{,}10$ hedefine 30.806 ölçümle ulaşıyorum. İkincisi ortalama karesel hatanın kareköküne dayanıyor, bir güven aralığı vermiyor. $w$ sabitken kütleyi değiştirince fiziksel frekans değişiyor, devrenin dağılımı aynı kalıyor. Planlayıcı bağımsız ideal ölçümleri varsayıyor. Eğitimi, cihaz gürültüsünü ve teleskop yanıtını hesaba katmıyor.

İlk iki komut Python’un standart kütüphanesini kullanıyor. Defter aynı kayıtlı verileri okuyor. Depo kökünden Python 3.12 ortamında çalıştırabilirsin.

```bash
python -m unittest lab.test_budget
python lab/budget.py --out fresh-budget.js
python -m pip install -r lab/requirements-extended.txt
python -m jupyterlab lab/budget.tr.ipynb
```

## Dört kübitli kabuk deneyi

**Bir kutuyu genişletmeden kara delikten uzaklaştırırsam içindeki parçacığın temel durum enerjisi nasıl değişir?** Spinsiz bir deneme parçacığını iç içe iki küresel duvar arasına hapsettim. Aynı öz genişliğe sahip düz uzaydaki kutuyla karşılaştırınca, 16 noktalı ızgarada enerjinin ilk konumda **%5,70**, son konumda **%0,10** daha yüksek olduğunu buldum.

[Her ayarda 4.096 ölçüm aldığım Aer sonuçlarını aç](https://tihulu.github.io/400-Project-METU/lab/tr.html?backend=aer&s=4096#results). En soldaki noktayı seç, **Enerji** görünümünden **Hata** görünümüne geç. İlk grafikte neredeyse üst üste binen eğrilerin arasındaki farkı ve denemeler arasındaki saçılmayı görebilirsin. Biraz aşağıda tek bir denemenin sayımları var.

[Kütleyi değiştir ve gözlemleri incele](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) · [Çalıştırılmış defterin 12. ve 13. adımları](walkthrough.tr.ipynb) · [Yıldız kütleli kara delikler ve Hawking fotonları](../notebooks/stellar.tr.ipynb)

## 1. Duvarlar arasındaki öz uzaklığı sabit tutuyorum

Schwarzschild geometrisinde zamanın sabit olduğu bir uzay kesiti seçtim. $G=c=\hbar=1$ birimlerinde kara deliğin kütlesi $M=5$, parçacığın kütlesi $m=1$. İç duvarı $2{,}2M$ ile $10M$ arasında taşıyorum. Her adımda radyal doğrultudaki öz uzaklığı $s$ ile ölçüp dış duvarın yerini buluyorum.

$$
s(R)=\int_{R_{\rm in}}^R\frac{dR'}{\sqrt{1-2M/R'}},\qquad s(R_{\rm out})=L=20.
$$

Açısal momentum sıfırken radyal hacim çarpanını $u=R\psi$ dönüşümüyle dalga fonksiyonuna katıyorum. Uzaysal kinetik enerji operatörü $-\Delta_\Sigma/(2m)$ bu değişkenle şu biçimi alıyor.

$$
H_\Sigma u=\frac{1}{2m}\left[-u''(s)+\frac{M}{R(s)^3}u(s)\right],\qquad u(0)=u(L)=0.
$$

Pozitif terim $R''/R$ oranından geliyor. Duvarlar uzaklaştıkça bu terim ızgaranın her noktasında küçülüyor. Enerjinin düşmesinin nedeni bu. Her konumda göreli olmayan bir parçacığın ayrı bir durağan durumunu inceliyorum. Serbest düşüş, parçacığın geometri üzerindeki etkisi ve Hawking ışıması bu modelin dışında kalıyor.

## 2. Durumu hazırlayıp ölçüyorum

Duvarlar arasına $h=L/17$ aralıkla 16 nokta yerleştiriyorum. Sonlu farklarla yazdığım kinetik enerji matrisinde $t=1/(2mh^2)$ olmak üzere köşegen elemanları $2t$, komşu noktaları bağlayan elemanlar $-t$. Köşegenin her elemanına $V_j=M/(2mR_j^3)$ terimini ekliyorum. Düz uzaydaki kutuda $V_j=0$.

Dört kübitle konumu kodluyorum. Sıfırıncı kübite bir dönüş, ardından tüm yazmaca ayrık sinüs dönüşümü uygulayarak ilk iki duran dalga modunun süperpozisyonunu hazırlıyorum.

$$
u_j(\theta)=S_{j1}\cos(\theta/2)+S_{j2}\sin(\theta/2),\qquad
S_{jk}=\sqrt{\frac{2}{17}}\sin\frac{jk\pi}{17}.
$$

Kinetik enerji bu bazda köşegen olduğu için beklenen değerini analitik olarak hesaplayabiliyorum.

$$
T(\theta)=\lambda_1\cos^2(\theta/2)+\lambda_2\sin^2(\theta/2),\qquad
\lambda_k=\frac{1-\cos(k\pi/17)}{mh^2}.
$$

Geometriden gelen katkıyı ise her açıda aldığım $S$ ölçümden buluyorum. Örneğin **0111** bit dizisinin sayı değeri 7. Bu yüzden sekizinci noktaya karşılık gelen $C_7$ sayacını bir artırıyorum.

$$
\widehat E(\theta)=T(\theta)+\frac{1}{S}\sum_{i=0}^{15}C_i V_{i+1},\qquad \sum_i C_i=S.
$$

1. [measured.py](measured.py) dört kübitli devreleri `measure_all()` ile yerel Qiskit Aer benzeticisinde çalıştırıyor. Varyasyonel kuantum özdeğer çözücüsü (VQE) önce $0,+\pi/2,-\pi/2$ açılarında ölçüm alıyor.
2. Klasik bilgisayarda üç enerji tahminine $c+a\cos\theta+b\sin\theta$ eğrisini uyduruyorum. Rotosolve, minimumun açısını $\operatorname{atan2}(-b,-a)$ ile buluyor. Bu adımda temel durumun kesin enerjisini kullanmıyorum.
3. Bulduğum açıda dördüncü ve bağımsız bir ölçüm dizisiyle enerjiyi tahmin ediyorum. Her ayarda $S=4096$ ölçüm alınca bir denemede toplam **16.384 benzetim ölçümü** yapıyorum.

Tüm devrelerde kapılar ideal. Rastgelelik sonlu sayıda ölçüm almaktan geliyor. Fiziksel bir kuantum işlemcisine iş göndermedim. Gerçek bir aygıtta sinüs dönüşümünü işlemcinin desteklediği kapılara ayırmak gerekir. Bu boyuttaki problemi klasik bilgisayarda da doğrudan çözebiliyorum.

## 3. Kuramla ölçümleri karşılaştırıyorum

**Izgaradaki kesin değeri** 16 noktalı matrisin tamamını köşegenleştirerek buldum. **İdeal VQE** iki modlu deneme uzayında beklenen enerjiyi örnekleme yapmadan en aza indiriyor. Son iki sütun, her ayarda 4.096 ölçüm aldığım **32 bağımsız Aer denemesini** özetliyor. Enerjiler model birimlerinde.

| $R_{\rm in}/M$ | Izgarada kesin | İdeal VQE | Aer ortancası | Aer 10.–90. yüzdelikler |
|---:|---:|---:|---:|---:|
| 2,2 | 0,013003094 | 0,013003141 | 0,013002646 | 0,012996525–0,013007442 |
| 3 | 0,012568736 | 0,012568743 | 0,012568265 | 0,012566633–0,012569951 |
| 5 | 0,012374397 | 0,012374397 | 0,012374469 | 0,012374065–0,012374736 |
| 10 | 0,012314312 | 0,012314312 | 0,012314311 | 0,012314282–0,012314332 |

**Eğriler neden bu kadar yakın?** İç duvar $2{,}2M$ konumundayken iki modla yetinmek enerjiyi yalnızca $4{,}68\times10^{-8}$ kadar yükseltiyor. Örneklemenin etkisi daha büyük. Ayar başına ölçüm sayısını 256’dan 4.096’ya çıkarınca ızgaradaki kesin değere göre hesapladığım hata karelerinin ortalamasının karekökü (RMSE) $1{,}71\times10^{-5}$ değerinden $4{,}87\times10^{-6}$ değerine düştü.

**Ölçüm sonucu minimumun altına inebilir mi?** $2{,}2M$ ve 4.096 ölçüm için 32 tahminin 18’i minimumun altında kaldı. Varyasyon ilkesi durumun gerçek enerji beklentisi için geçerli. Sonlu örneklem bu değerin iki yanına da düşebilir. Taralı alan denemelerin ortadaki %80’ini gösteriyor. Ortalama için güven aralığı bulmak ayrı bir hesap gerektirir.

**Izgara ne kadar fark yaratıyor?** Aynı yarıçapta 512 noktaya geçince temel durum enerjisi 0,013003094’ten 0,013038162’ye çıkıyor. Her iki değerden de **kendi çözünürlüğündeki** düz kutunun enerjisini çıkarınca 0,000701158 ve 0,000701195 buluyorum. **Eğrilik etkisi** görünümünde bu enerji farkını izleyebilirsin.

## 4. Tek bir denemeyi sayımlardan takip et

[measured.csv](measured.csv) içinde `x=2.2, shots=4096, seed=0` satırını bul. `seed` sütunu denemeleri 0’dan 31’e kadar numaralandırıyor. Aer dört ölçüm dizisinin her birinde ayrı bir rastgele sayı tohumu kullanıyor. `z*`, `p*` ve `m*` sütun gruplarının her biri bir deneme açısındaki 16 sayımı tutuyor. Bunlardan $\theta=-0{,}01535335$ radyan buluyorum. Son ölçümde en çok sekizinci nokta çıktı (`c7` = 514). `c0` ile `c15` arasındaki sayımların tamamından gelen enerji katkısı 0,000700025. Kinetik terimi de (0,012304086) ekleyince bu denemenin sonucu **0,013004111** oluyor.

- [measured-summary.csv](measured-summary.csv), 3.840 Aer denemesini 40 duvar konumu ve üç ölçüm sayısına (256, 1.024 ve 4.096) göre grupluyor. Her grupta 32 tekrar var. `position_se` ve `pauli_se` sütunları ideal açıyı sabit tutarak son ölçümün standart hatasını veriyor. Açıyı seçerken oluşan belirsizlik bu hesaba girmiyor.
- [experiment.py](experiment.py) ile ikinci bir tarama yaptım. Qiskit durum vektörünün olasılıklarından NumPy ile konum örnekledim. [runs.csv](runs.csv) üç deneme enerjisini ve son sayımları saklıyor. [results.csv](results.csv) bu 3.840 denemeyi özetliyor. [Rapordaki 1.024 ölçümlü NumPy örneğini aç](https://tihulu.github.io/400-Project-METU/lab/tr.html?backend=numpy&s=1024#results). Doğrudan karşılaştırmak için iki benzetimde de aynı ölçüm sayısını seç. Rastgele örneklemler farklı.
- Etkileşimli sayfa kayıtlı sonuçları okuyor. Tarayıcıda başlattığın yeni deneme kendi örneklerini yerel olarak üretiyor. Kayıtlı tarama aynı kalıyor.

## 5. Deneyi yeniden çalıştır

Depo kökünden başlayarak laboratuvarı deponun yanına yeni bir klasöre kopyala. Hedef klasör zaten varsa yeni bir ad seç. Kopyanın içinde Python 3.12 ortamını kurup kayıtlı verileri denetle.

```bash
python3.12 -c "import shutil; shutil.copytree('lab', '../shell-lab-run', ignore=shutil.ignore_patterns('.venv', '__pycache__'))"
cd ../shell-lab-run
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v test_experiment test_measured test_scale
```

Windows PowerShell’de `python3.12` yerine `py -3.12` kullanıp ortamı `.\.venv\Scripts\Activate.ps1` ile etkinleştir. Yalnızca yukarıdaki tek denemeyi tekrarlamak için `python -c "import measured; print(measured.batch(2.2, 4096, repeats=1)[0])"` komutunu çalıştır.

Tam tarama için kopyanın içinde her iki veri kümesini, kontrol deneyini ve raporları yeniden üret. Defter açılınca **Run All Cells** ile tüm hücreleri çalıştır.

```bash
python experiment.py --out .
python measured.py --out .
python control.py --out control.csv
python -m unittest -v test_experiment test_measured test_scale
python report.py
python -m jupyter lab walkthrough.tr.ipynb
```

[test_experiment.py](test_experiment.py) geometriyi, devreyi ve Pauli açılımını denetliyor. [test_measured.py](test_measured.py) Aer kayıtlarını kontrol ediyor. [report.py](report.py) iki dildeki raporları tablolardan oluşturuyor.

## 6. Tek bir çözümü ne zaman tekrar kullanabilirim?

[Ayrı bir kontrol deneyinde](control.py) $H(r)=s(r)K$ ve $s(r)>0$. Burada $r$ yalnızca aynı matrisin ölçeğini değiştiriyor. Rotosolve’u 39 yarıçapta bağımsız çalıştırdığımda 519.168 ölçüm kullandım. Mutlak bağıl hatanın ortancası %0,78, en yüksek değeri %15,23 çıktı. $K$’nın bütün terimleri X bazında köşegen olduğu için kübit başına iki açıyı deneyip tek çözümü tüm eğriye taşıyabildim. Böylece eğri başına 9.216 ölçüm yeterli oldu. Bu eğrideki noktalar aynı tahminin belirsizliğini paylaşıyor. [control.csv](control.csv) bağımsız denemeleri ve tek çözümü ölçeklediğim iki yöntemin 32 eşleştirilmiş tekrarını özetliyor. Küresel kabukta ise duvarlar yer değiştirince geometrik terimin konuma bağlılığı da değişiyor. Bu nedenle her yarıçapta açıyı yeniden seçiyorum.

## 7. Ölçülen bir kütleyle ne hesaplayabilirim?

[Yörüngesinden](https://arxiv.org/abs/2404.10486) Gaia BH3’ün kütlesini $32{,}70\pm0{,}82\,M_\odot$ olarak biliyoruz. Böyle bir kara deliğin çevresinde aynı deneyi yapsaydım kutunun genişliği ve parçacığın enerjisi ne olurdu?

[Ölçek hesabında](scale.py) $r_g=GM_{\rm BH}/c^2$ tanımladım. Yarıçap taramasında kutunun öz genişliğini sabit tuttum. Farklı kütleleri karşılaştırırken ise $R_{\rm in}/r_g=2{,}2$ ve $L/r_g=4$ sabit. Böylece kutu kara deliğin kütlesiyle birlikte büyüyor. Sayısal modelin $m=1$ ve $M=5$ değerleriyle boyutsuz özdeğer $\epsilon=mM^2E_{\rm kod}=25 E_{\rm kod}$ oluyor. Elektron kütlesinde, spinsiz ve yüksüz bir deneme parçacığı için

$$
E_{\rm kabuk}=\epsilon\,\frac{\hbar^2}{m_e r_g^2}.
$$

| Kütle | Öz genişlik (km) | 16 noktalı ızgara (eV) | İdeal VQE (eV) | Aer ortancası (eV) |
|---|---:|---:|---:|---:|
| 10 Güneş kütlesi | 59,07 | 1,136055e−28 | 1,136059e−28 | 1,136015e−28 |
| Gaia BH3 | 193,14 | 1,062438e−29 | 1,062442e−29 | 1,062402e−29 |
| Sgr A\* · VLTI | 25.380.231 | 6,152739e−40 | 6,152761e−40 | 6,152527e−40 |

Kütle yalnızca enerji ölçeğini değiştiriyor. Üç satır için de aynı 32 Aer denemesini kullandım. Görünen basamaklar hesapları karşılaştırmaya yarıyor. Gaia BH3 için kütle aralığının uçları hesapladığım ızgara enerjisini **%4,83 düşürüyor ve %5,21 yükseltiyor**. Merkezî kütlede 4.096 ölçümlü denemelerin 10. ve 90. yüzdelikleri ise aynı değere göre **−%0,051 ve +%0,033**. Daha çok ölçüm almak yörüngeden gelen belirsizliği azaltmaz.

**Hangi hesabı doğrudan gözlemle karşılaştırabilirim?** [Sgr A\* için yıldız yörüngelerinden](https://arxiv.org/pdf/2311.08680#page=8) $M_{\rm BH}=4{,}297\times10^6 M_\odot$ ve $\theta_g=r_g/D=5{,}125$ mikro yay saniyesi alıyorum. [Boşlukta ışığın izlediği yollar](https://arxiv.org/abs/2105.07101) Schwarzschild gölgesinin açısal çapı için $6\sqrt3\,\theta_g=53{,}26$ mikro yay saniyesi veriyor. Bu değer EHT’nin görüntüden çıkardığı **gölge çapı** $48{,}7\pm7{,}0$ mikro yay saniyesi aralığında. Parlak halkanın çapı ayrı bir ölçüm. Bu karşılaştırma ışığın yayıldığı geometriyle ilgili. Kabuk duvarları kuramsal bir seçim. Ne Gaia ne de EHT bu duvarlar arasındaki parçacığın enerjisini ölçtü.

`lab` içinde `python scale.py 32.7 --x 2.2 --shots 4096` ile hesabı tekrarlayabilirsin. [Kontrol kodu](test_scale.py) matrisi fiziksel birimlerle yeniden kuruyor. [Yıldız kütleleri defterinde](../notebooks/stellar.tr.ipynb) aynı kütlelerin Hawking ışıması için ne anlama geldiğini ayrı bir hesapla inceliyorum.

## Genişletilmiş deneyler

[Betik](shell_study.py) · [Işınım](radiation.py) · [Testler](test_extended.py) · [Veri](data/)

![Altı sayısal kontrol](Shell-Hawking.tr.png)

### Kutuyu kaç kübitle çözebiliyorum?

Ufkun dışına iki Dirichlet duvarı koydum. Spinsiz parçacığın s dalgası için uzaysal Laplace–Beltrami kinetik operatörünü öz uzaklık $s$ üzerinden yazıyorum. $G=c=\hbar=1$ birimlerinde $M=5$, $m=1$. Öz genişlik $L=20$. Aşağıdaki sayılar $R_{\rm in}/M=2{,}2$ için.

$$H_\Sigma=-\frac{1}{2m}\partial_s^2+\frac{M}{2m R(s)^3},\qquad \frac{dR}{ds}=\sqrt{1-2M/R}.$$

| Kübit | Nokta | Izgara minimumu | Rotosolve, 4 mod | Aer, 8 tekrar ort. |
|---:|---:|---:|---:|---:|
| 3 | 8 | 0,0129132571 | 0,0129132577 | 0,0129166417 |
| 4 | 16 | 0,0130030937 | 0,0130030943 | 0,0130025220 |
| 5 | 32 | 0,0130288772 | 0,0130288778 | 0,0130299702 |
| 6 | 64 | 0,0130357971 | 0,0130357976 | 0,0130339283 |
| 7 | 128 | 0,0130375904 | 0,0130375909 | 0,0130398406 |
| 8 | 256 | 0,0130380469 | 0,0130380474 | 0,0130378255 |

Son sütunda 1.024’er konum ölçümüyle analitik kinetik enerjiyi birleştirdim. İki bazı da ölçtüğüm hesapta ayrıca 1.024 sinüs modu ölçümü kullandım. İki tahmin aynı konum örneğini paylaşıyor. Varyasyon ilkesi durumun kesin ortalamasını sınırlar. Sonlu ölçüm tahmini minimumun altına inebilir. Burada 2.048 noktalı referans 0,0130381982. Sekiz kübitli ızgaranın kalan farkı, dört modlu varyasyon farkının yaklaşık 280 katı.

### Optimizer ne yaptı?

İlk sinüs modunda başlayıp üç $R_y$ dönüşümü ve bir CX ile dört gerçek genlik hazırlıyorum. Ayrık sinüs dönüşümü tüm $q$ kübit üzerinde. Kübit ekleyince ızgara sıklaşıyor. Aranan alt uzay dört modda kalıyor. İdeal maliyet iki etkin mod bitinin Qiskit durum vektörü ve klasik izdüşüm matrisinden geliyor. Son durumu ölçmeden önce tam matrisle kontrol ediyorum. Yoğun sinüs kapısının işlemci maliyeti nedeniyle kuantum avantajı iddiam yok.

240 kutu ve çözünürlük birleşiminde ortanca çağrı sayısı üç turlu Rotosolve için 27, parametre kaydırmalı SLSQP için 31, COBYLA için 91 oldu. Dört modlu Ritz minimumundan en büyük sapma $5\times10^{-17}$ altında kaldı. Bu devrede öngörülebilir maliyeti nedeniyle Rotosolve’u seçerdim. Gerçek cihaz gürültüsünde sıralamayı ayrıca sınamak gerekir.

- 960 ideal eğitim iki modlu kontrolü de kapsıyor. Her eğitimden sekiz son okuma aldım.
- 1.920 ek Aer eğitiminde tek turda dokuz ayrı 1.024 ölçümlük konum dizisi kullandım. Bu satırda eğitim de her seferinde tekrarlanıyor.
- 9.600 çift son histogram konumu ve modu ayrı ayrı ölçüyor. Kabuk taramasında eğitim dahil toplam 37.355.520 ölçüm aldım.
- data/shellQ.csv içinde x iç duvarın M’ye oranı. Sırasıyla two iki modlu kontrol, roto, slsqp ve cobyla dört modlu ideal çözümler, aer ölçümle eğitilen çözüm. Her x için bu sırayla beş yöntem ve her yöntemde sekiz tekrar yer alıyor.
- countsQ.npz içinde sites ve modes dizileri [yarıçap, 8 × yöntem_indisi + tekrar, sonuç], training ise [yarıçap, tekrar, deneme açısı, konum] düzeninde. γ, β, α için üçer deneme sırasıyla merkez, +π/2 ve −π/2. İkili tam sayı i konum veya mod i+1 anlamına geliyor. Başlangıç tohumları CSV’de, her ölçüme eklenen değerler kodda.
- Tarayıcıda tekrar eğitim bağımsız bir sayı dizisi kullanıyor. Kayıtlı Qiskit koşuları korunuyor.

### Teleskopla neyi sınayabilirim?

Alan için $w=M\omega$ ve $\bar n=(e^{8\pi w}-1)^{-1}$. Ayrı ters QFT kontrolünde ufuk yakınındaki ışın modelinden bir oran kestiriyorum. Isıl deneyde yarı klasik sıcaklığı baştan veriyorum. Çift projektörlerinin Hamiltonyenini Rotosolve ile en aza indirip yazmaçlardan birini Aer ile ölçüyorum. Toplam 4, 6 ve 8 kübit sırasıyla 4, 8 ve 16 seviye veriyor. $w=0{,}02$ için sonlu ortalamalar 0,913, 1,385 ve 1,526. Sonsuz seviyede 1,531. $w=0{,}60$ noktasında her genişlikte 4.096 ölçümlük 16 okumanın tamamı sıfır verdi. Düşük frekansta seviye sayısı, yüksek frekansta nadir sayım önemli.

Alan deneyinde skaler bariyeri kullanıyorum. EGRET için iki kutuplanmalı spin-1 foton bariyerine geçip kırmızıya kayma ve gözlenen enerji üzerinden integral alıyorum. Yalnızca doluluk ortak. Devre $0{,}02\le w\le0{,}60$ aralığını kapsıyor. Kestirilen doluluğun Bose değerine oranını doğrusal aradeğerliyor, frekanslar arasında bilinen ısıl şekli kullanıyorum. Önceki sky.csv ayrı bir aradeğerleme ve ışınlardan çıkarılan doluluğu kullanıyor. Tam bant modelleri doğrudan karşılaştırılabilir. Devre sonuçlarını her deneyin kendi penceresinde okuyorum.

- thermal.csv içinde 90 ideal eğitim ve her ayarda 16 tekrar var. 256, 1.024 ve 4.096 ölçüm bütçelerinde 4.320 Aer okuması, toplam 7.741.440 ölçüm aldım.
- bands.csv kütle, kırmızıya kayma, enerji bandı, kübit ve ölçüm sayısı için 1.350 birleşim içeriyor. 16 spektrumda farklı kütle ve bantlarda aynı ölçülmüş dolulukları kullandım. Tahminler birbiriyle ilişkili. 10. ve 90. yüzdelikler dağılımı betimliyor.
- $M=2\times10^{12}$ kg, $f=10^{-7}$, $z_{\max}=5$ için birincil foton modeli 30–50 MeV bandında $3{,}393\times10^{-7}$ foton cm⁻² s⁻¹ sr⁻¹ veriyor. EGRET değeri $1{,}68\times10^{-5}$. İlk banda uyması için f’yi artırınca ikinci bandın yalnızca %5,24’ü açıklanıyor. Artığa başka kaynaklar da katkı yapıyor. Kütle evrimini, ikincil fotonları ve Galaktik haloyu modellemedim. Buradan bir keşif, topluluk bolluğu sınırı veya bilgi kaybı sonucu çıkarmıyorum.

## Tartışma

### Duvarların payını nasıl ayırdım?

Kabuğu uzaklaştırdığımda enerjinin neden sıfıra yaklaşmadığını görmek için aynı kutuyu önce düz uzayda çözdüm. İki duvar arasındaki öz uzaklık $L=20$ olarak kaldı. Duvarlarda sıfıra giden en düşük mod, kütleçekimi olmasa da bir kinetik enerji taşıyor. Bu nedenle iki hesabı aynı ızgarada karşılaştırdım.

$$h=\frac{L}{N+1},\qquad E^{\rm flat}_N=\frac{2}{mh^2}\sin^2\!\left(\frac{\pi}{2(N+1)}\right),\qquad
\Delta E_N=E_N-E^{\rm flat}_N.$$

| 8 kübit, 256 nokta | $R_{\rm in}/M=2{,}2$ | $R_{\rm in}/M=10$ | Azalma |
|---|---:|---:|---:|
| Kabukta temel enerji | 0,0130380469 | 0,0123492286 | %5,28 |
| Düz kutuda temel enerji | 0,0123368519 | 0,0123368519 | %0 |
| İki temel enerji arasındaki fark | 0,0007011950 | 0,0000123767 | %98,23 |

Yüzdelerin paydaları farklı. İlk satırda başlangıçtaki toplam enerjiyi, son satırda ise düz kutunun üzerindeki başlangıç farkını kullandım. Bu fark, dalga fonksiyonunun değişimini de içeriyor. Tek bir durum üzerinden hesaplanan potansiyel ortalamasıyla özdeş olması gerekmiyor.

İç duvarı dışarı taşıyınca her sabit öz uzaklık noktasında $R$ büyüyor. Dolayısıyla $M/(2mR^3)$ terimi azalırken kinetik matris sabit kalıyor. Her deneme durumunun enerjisi azaldığı için minimumun da azalmasını bekliyorum. Altı ızgaranın her birinde 40 konum arasındaki 39 geçişin tamamında kesin özdeğer bu yönde değişti.

### VQE eğrisi teoriye bu kadar yakınken neyi ölçebildim?

İç duvar $2{,}2M$ konumundayken sekiz kübit ve dört sinüs moduyla Rotosolve, ızgara minimumunun $5{,}39\times10^{-10}$ üzerinde kaldı. İki modda bu fark $4{,}55\times10^{-8}$ idi. Dört moda geçerek farkı yaklaşık 84 kat küçülttüm. Aynı noktada 256 ve 2.048 noktalı ızgaraların minimumları arasında $1{,}51\times10^{-7}$ var. İnce ızgarayı sayısal referans olarak kullanıyorum.

Analitik kinetik enerjiyle 1.024 konum ölçümünü birleştirdiğim sekiz Aer tekrarında örnek standart sapması $8{,}09\times10^{-6}$ çıktı. Üç kestirim kesin minimumun altında kaldı. Varyasyon ilkesi, hazırladığım durumun kesin beklenen enerjisini sınırlar. Sonlu örneklerden hesaplanan ortalama iki yönde de dalgalanabilir. Bu ölçüm bütçesiyle, durum vektöründe görülen 84 katlık iyileşmeyi ölçümlerden tek başına ayırt edemiyorum.

Üç ideal yöntem de dört modlu alt uzayın minimumuna ulaştı. Ortanca enerji değerlendirmesi sayıları Rotosolve için 27, parametre kaydırmalı SLSQP için 31 ve COBYLA için 91 oldu. Bu ölçütle Rotosolve en az çağrıyı kullandı. Dört modlu matrisin klasik çözümü ucuz. Sinüs dönüşümünün kapı maliyeti ve cihaz gürültüsü de hesaba girmeden kuantum hızlanması iddiasında bulunamam.

### Işınım ve teleskop verisi neyi sınadı?

Kabukta bir parçacığın uzaysal temel enerjisini buldum. Ayrı alan hesabında Hawking sıcaklığını girdi olarak verdim ve bir modun doluluğunu ölçtüm. $w=M\omega=0{,}02$ için termal ortalama 1,531. Sonlu yazmaçta dört kübit 0,913, sekiz kübit 1,526 verdi. Burada seviyeleri artırmak işe yarıyor.

Yüksek frekansta tek bir kuantum görmek bile güçleşiyor. $a=e^{-8\pi w}$ ve $D=2^{q/2}$ için $S$ ölçümlük 16 bağımsız tekrarın hepsinde yalnızca vakum görme olasılığı

$$P_{\rm vakum}=\left(\frac{1-a}{1-a^D}\right)^{16S}.$$

$w=0{,}60$, $q=8$ ve $S=4096$ için bu olasılık %98,17. Bütün tekrarların sıfır vermesi beklenen bir sonuç. Tek başına bu gözlem, ortalama doluluğun sıfır olduğunu göstermiyor.

Fotonların tam bant hesabında $M=2\times10^{12}$ kg, $z_{\max}=5$ ve $f=10^{-7}$ seçtim. Model, [EGRET’in 30–50 MeV bandındaki artığının](https://arxiv.org/pdf/astro-ph/0405441#page=4) %2,02’sini açıklıyor. Bolluğu bu banda uydurduğumda 50–70 MeV bandının %5,24’üne ulaşıyorum. Her iki bant aynı $f$ ile çarpıldığı için bu ikinci kontrol spektrumun şekline duyarlı. Başka kaynakların katkısı, kütle evrimi, ikincil fotonlar ve Galaktik halo hesaba katılmadan bu karşılaştırmadan bir keşif ya da bolluk sınırı çıkaramam.

## Sonuç

Sabit öz genişlikli kabuğu kara delikten uzaklaştırınca parçacığın temel enerjisi düz kutunun değerine yaklaşıyor. Sekiz kübitli taramada toplam enerjinin büyük kısmı iki duvar arasındaki hapsolmadan geliyor. Geometriye duyarlı değişimi en açık biçimde aynı genişlikteki düz kutuyu çıkardığımda görüyorum.

Bu sistemde temel durumu dört sinüs moduyla iyi temsil edebildim. Bir sonraki karşılaştırmada hedef enerji hatasını sabit tutup VQE için gereken ölçüm sayısını ve kapı maliyetini, üç köşegenli matrisi doğrudan çözen klasik yöntemle karşılaştırırdım.

Isıl devre düşük frekansta sonlu seviye sayısının, yüksek frekansta ise nadir sayımların etkisini gösterdi. Gözlemle karşılaştırmada tek bir bolluk seçimi ilk iki bandı birlikte açıklayamadı. Bu hesapta kara deliğin buharlaşma geçmişini ve yayılan farklı modlar arasındaki korelasyonları izlemediğim için bilgi kaybı sorusu açık kalıyor.

### Bu sürümü yeniden çalıştırma

Genişletilmiş deneyin kayıtlarını Qiskit 2.2.3 ve Aer 0.17.2 ile oluşturdum. Dört kübitli yeni Aer deneyinin ortamını ayrı tut. Aşağıdaki komutları depo kökünde çalıştır. Testler depodaki kayıtları okur, yeni denemeler ayrı dizine yazılır.

~~~bash
python3.12 -m venv .venv-extended
source .venv-extended/bin/activate
python -m pip install -r lab/requirements-extended.txt
python lab/shell_study.py --out results-extended
python lab/radiation.py --out results-extended
python -m unittest -v lab.test_experiment lab.test_extended
python -m jupyter lab lab/extended.tr.ipynb
~~~

[Strong, Moskalenko & Reimer · EGRET Table 2](https://arxiv.org/pdf/astro-ph/0405441#page=4) · [Ballesteros et al.](https://arxiv.org/abs/1906.10113) · [Traschen](https://arxiv.org/abs/gr-qc/0010055) · [Rotosolve](https://arxiv.org/abs/1905.09692)

## Laboratuvar sayfasını oluşturma

Kayıtlı verilerden sayfayı oluşturmak için depo kökünde, Node.js ve Python ortamlarıyla aşağıdaki komutları çalıştır. Son iki denetim Playwright ve Chromium gerektiriyor. Sistem tarayıcısını seçmek için CHROME değişkenini kullanabilirsin.

~~~bash
npm ci --prefix web/source
python lab/pack.py
node web/source/stellar.cjs
node web/source/research.cjs
node web/source/research-test.cjs
npm install --prefix web/source --no-save --package-lock=false playwright
web/source/node_modules/.bin/playwright install chromium
node web/source/lab-browser.cjs
node web/source/check-course.cjs
~~~
