# Ek hesaplar ve sayısal kontroller

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · Fizik yüksek lisans öğrencisi

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [41 çalışmanın tamamı](../walkthroughs/) · [Kurulum](../walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 493 kod hücresinin çıktıları kayıtlı. Photon peak training and readout için [notebook’u aç](../walkthroughs/further/peak_vqe.ipynb) veya [Python kodunu incele](../walkthroughs/further/peak_vqe.py).

[Ana çalışmada](../study/README.tr.md) her yarıçap için temel durum enerjisini hesaplıyoruz. Burada hesap sırasının sonucu etkileyip etkilemediğini, devre ölçümlerinin hassasiyetini ve bir alanın ışımasını ayrı ayrı inceliyoruz.

[English](README.md) · [Proje](../README.tr.md) · [Arşiv grafikleri ve operatörler](../notebooks/radius-study.tr.ipynb) · [Kaynaklarım ve slaytlara ilişkin düzeltmelerim](sources.tr.md)

**[Yıldız kütlelerindeki çalışma](../notebooks/stellar.tr.ipynb)** · [Veriler ve yöntem](stellar.md) · [Etkileşimli deney](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations). Kabuk deneyindeki saçılmayı gözlenen kütlenin belirsizliğiyle karşılaştırdım, Gaia BH3’ün yörüngesini sınadım ve ayrı bir ısıl mod için [96 VQE koşusu ve 96 kontrol](peak_vqe.csv) yaptım.

**[Teleskoplar hangi bantlarda ölçüm yaptı?](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=8.54419721439e36#source-bands)** 10 M☉ için 736,7 Hz olan foton sayısı tayfının tepesi, Sgr A* kütlesinde 1,715 mHz’e iner. [Gözlem defterinde](../notebooks/source-bands.tr.ipynb) V404 Cyg, Cygnus X-1, Gaia BH3, Sgr A* ve M87* için [29 ölçüm ve üst sınırı](observatory/sources.csv) karşılaştırıyorum. 10 M☉, ölçüm atamadığım bir referans kütle.

[Isıl VQE defteri](../notebooks/hawking-vqe.tr.ipynb) · [Dört mod ve örnekleme defteri](../notebooks/modes.tr.ipynb) · [Hawking ışıması için dört yeni deney](#hawking-studies) · [VQE ölçümleri](#measurements) · [Deneyleri GitHub Pages’te aç](https://tihulu.github.io/400-Project-METU/reference.tr.html#further)

## Arşiv grafiğini nasıl okumalı?

[2022’deki sunumumun](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) 15. slaytında özellikle küçük yarıçaplardaki sapmalara dikkat çekmiştim. Grafiğe yeniden baktığımda üç ayrı etki görüyorum. **Mavi ve kırmızı eğriler için farklı operatörler kullanmışım. Kırmızı eğri tarama sırasına bağlı. Bazı deneme durumlarının enerjisi de kendi operatörlerinin alt sınırının epey üzerinde kalmış.** Posterdeki modelde $r=1$ noktasında bir eşik yok. $r$ değerini [izotropik koordinat](https://arxiv.org/pdf/gr-qc/9608050#page=4) olarak yorumlasam bile bu taramada boğaz $r=M/2=2{,}5$ noktasında.

## VQE’den hangi enerjiyi bulmasını istedim?

[M ve r’yi değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#check) · [Etkileşimli slayt](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-targets) · [Düz uzay kontrolü](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-flat) · [Çalıştırılmış defter](../notebooks/radial-targets.tr.ipynb) · [Python](radial_targets.py) · [Sayımlar ve açılar](radial_targets.csv)

Eskiden tek bir mavi eğriyle kırmızı noktaları karşılaştırmışım. Şimdi her devreyi kendi operatörünün kesin minimumuyla karşılaştırıyorum. $M=5$ ve $r=1$ için $0{,}1$’den başlayınca onuncu adıma geliyorum. Kodumda her seferinde tek bir şeyi değiştirirsem ne olur?

$$
\psi_i=1+\frac{M}{2r_i},\quad s_i=\tfrac12\psi_i^{1/4},\quad A_i=\prod_{j=1}^{i}s_j,\quad
K=\tfrac12\sum_a P_a^2,\quad k_0=\lambda_{\min}(K)=\frac{\pi}{16}.
$$

| Hedef | Hamiltonyen | Kesin minimum | İdeal VQE | VQE · 1.024 ölçüm |
|---|---|---:|---:|---:|
| Old 2022 code · iki hata birlikte | $2A_i K$ | 0,04463915 | 0,04463915 | 0,04468274 |
| Yalnızca ikiye böl | $A_i K$ | 0,02231957 | 0,02231957 | 0,02277730 |
| Yalnızca baştan kur · Denklem 12 | $2s_i K$ | 0,26856345 | 0,26856345 | 0,26856345 |
| **Düzeltilmiş poster · Denklem 5** | $s_i K$ | 0,13428172 | 0,13428172 | 0,13428172 |
| Schwarzschild uzay kesiti | $K/\psi_i^4$ | 0,00130845 | 0,00130845 | 0,00131356 |

“Old 2022 code” satırında o zamanki döngümün ürettiği matrisi kullandım. İki VQE sütunu da yeni Qiskit benzetimlerinden geliyor. Kırmızı çarpıları 2022’deki SLSQP durum vektörü grafiğinden okuyabildiğim noktalara koydum. Örneğin $r=1$ için görüntüden yaklaşık 0,0445 okuyorum. Son satırda ise fiziksel soruyu değiştiriyorum. $r=\rho$ ve $m=1$ alıp koordinat momentumlarını sabit tutunca ters uzay metriği $\gamma^{ab}=\psi^{-4}\delta^{ab}$ bana [karesel kinetik terimi](hamiltonian.tr.md) veriyor. Her hesapta metriği o yarıçapta sabitliyorum. Bu eğri uzay kesitindeki deneme parçacığına ait. Işıma spektrumu için ayrıca alan hesabı gerekiyor.

Her hedef için [Rotosolve](https://arxiv.org/abs/1905.09692) ile biri kesin ortalamalarla, diğeri örneklemeyle iki ayrı optimizasyon yaptım. Tüm terimler X bazında köşegen olduğundan temel duruma dört bağımsız dönmeyle ulaşabiliyorum. Eğitimde 12 ayar, son okumada ayrı bir ayar kullandım. Örneklemeli hesapta her ayarda 1.024 ölçüm aldım. Her hücrede tek bir çalıştırma var. Düzeltilmiş hedef için sonuçların ne kadar dağıldığını [tekrarlı ölçümlerde](https://tihulu.github.io/400-Project-METU/reference.tr.html#measurements) gösteriyorum.

İki birikimli kontrolü iki yönde de çalıştırdım. Diğer üç hedef yalnızca $M$ ve $r$’ye bağlı. Her koşuya yeni açılarla başladım. Kütle 0’dan 10’a kadar tüm tamsayıları alıyor.

$$
11\times39\times(3+2\times2)=3003,\qquad 2\times3003=6006.
$$

CSV’de ideal sütunu kesin ortalamalarla, sampled sütunu ise eğitimden sonraki yeni ölçümlerle hesaplandı. theta0 ile theta3 arasındaki sütunlar örneklemeli devrenin açılarını kübit sırasıyla veriyor. c0 ile c15 arasındaki sayımların bit sırası $q_3q_2q_1q_0$. $U=H_{\rm Had}^{\otimes4}$ alarak enerjiyi hesaplıyorum.

$$
\widehat E =\frac{a}{1024}\sum_{b=0}^{15} c_b(U^\dagger K U)_{bb}.
$$

[Defter ortamını](../notebooks/README.tr.md) kurduktan sonra ana klasörde çalıştır

~~~bash
python further/radial_targets.py --out results/radial_targets.csv
python -m unittest further.test_radial_targets
~~~

**Neden $M=0$ denedim?** Kaynağı kaldırınca her yerde $\psi=1$ oluyor. Izgara ve $k_0$ sabit kalıyor. Yalnızca birikimli çarpım adım sayısına bağlı. Taramayı tersine çevirince düşüşün yön değiştirdiğini görebilirsin.

$$
s_i=\frac12,\quad A_i=2^{-i},\quad E_5=\frac{\pi}{32},\quad
E_{12}=E_\Sigma=\frac{\pi}{16},\quad E_i^{\rm old}=2E_i^{\rm half}=\frac{\pi}{8}2^{-i}.
$$

## İki düzeltmeyi nasıl ayırdım?

[Özgün betikte](../hawkingrad.py#L59-L89) $B=P^2$ ve $K=(B_x+B_y+B_z)/2$. Dört kübit için $k_0=\lambda_{\min}(K)=\pi/16$. $s_i=\tfrac12(1+5/(2r_i))^{1/4}$ alıp $r=0{,}1$ noktasından başlıyorum. $r=1$ onuncu adım.

| Değişiklik | Kesin minimum | $r=1$ |
|---|---|---:|
| Özgün döngü | $2k_0\prod_{j=1}^i s_j$ | 0,04463915 |
| Yalnızca Pauli katsayılarını yarıya indir | $k_0\prod_{j=1}^i s_j$ | 0,02231957 |
| Yalnızca operatörü baştan kur | $2s_i k_0$ | 0,26856345 |
| İkisini birlikte uygula | $s_i k_0$ | 0,13428172 |

[Betik](hawkingrad_fixed.py) özgün dosyayı çalıştırmadan sekiz katsayıyı denetliyor. Yalnızca son satır için SLSQP ile gürültüsüz durum vektörü hesabı yaptım. [39 sonuçta](PHYS400-39-radius.csv) en büyük mutlak VQE hatası $4{,}59\times10^{-13}$. Depo kökünden çalıştırmak için

```bash
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
```

[Karşılaştırma](https://tihulu.github.io/400-Project-METU/reference.tr.html#normalization) · [Çalıştırılmış defter](../notebooks/normalization.tr.ipynb) · [İki slayt](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-normalization)

## Hangi deneyde neyi hesaplıyorum?

[Denklemler ve deneyler](https://tihulu.github.io/400-Project-METU/reference.tr.html#simulation-map) · [Sunumda aç](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-equations) · [Rehber](../docs/model.tr.md#simulation-map)


| Hesap | Nicelik | Neyi karşılaştırıyorum? |
|---|---|---|
| [Osilatör](../examples/phys400/runhamiltonian.py) | $H=(P^2+Q^2)/2$ | Bilinen $E_0=1/2$ değeriyle iz normalizasyonunu sınıyorum. |
| [Optimizasyon](optimizers.py) | $\lvert\langle K\rangle-\pi/16\rvert$ | Altı yöntem kesin veya örneklemeli ortalama kullanıyor. Bulunan durumu $s$ ile çarpmadan değerlendiriyorum. |
| [Kübit sayısı](../notebooks/variable-width.tr.ipynb) · [Lanczos](lanczos.py) | $\lambda_{\min}(K_q)$ | 4–8 kübit için VQE ve matris çözümü. Klasik Lanczos ile matrisi saklamadan 16 kübitlik ızgaraya çıkıyorum. |
| [Tersinirlik](https://tihulu.github.io/400-Project-METU/reference.tr.html#purity) | $\mathrm{Tr}(\rho_A^2)$ | $e^{-i\tau K}$ evriminde iki kübitin saflığı. Hangi kübitleri izleyeceğimi ben seçiyorum. |
| [Parçacık eylemi](hamiltonian.py) · [Modlar](modern.py) | $T_\Sigma=K/(m\psi^4)$, $H_{\rm shell}u=(-u''+Mu/R^3)/(2m)$ | Önce yarıçapı sabit tutuyorum. Kabukta dalga fonksiyonu tüm aralığa yayılıyor. Modlarla ve örneklenen alt uzaylarla kabuğun en düşük enerjisini bulmaya çalışıyorum. |
| [Dalgalar](scattering.py) · [Paket](wave_packet.py) | $\Gamma_\ell(\omega)$ | Tek frekansta geçen akı oranı ve paketin frekans dağılımına göre ortalanmış geçiş olasılığı. |
| [Isıl VQE](pair_vqe.py) · [Eğitim](thermal_optimizers.py) | $\langle H_{\rm prep}\rangle$, $\bar n=\langle N_A\rangle$ | $T_H=1/(8\pi M)$ sıcaklığını veriyorum. Hazırlama maliyetini en aza indirip doluluğu ayrıca ölçüyorum. |
| [Ufuk](horizon_qft.py) · [Çiftler](squeezing.py) | $q=P(-\nu)/P(+\nu)$ yüksek frekansta, $\tanh z=e^{-\omega/(2T_H)}$ | Işın modelinde ters QFT ile ısıl oranı kestiriyorum. Ayrı bir deneyde sıcaklığı girdi olarak verip sıkıştırmayla çiftler üretiyorum. |
| [Spektrum](hawking.py) | $\frac{d^2N}{dt\,d\omega}=\frac{\bar n}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell$ | Skaler alan için sonlu bir bantta doluluk ve geçiş olasılığını birleştiriyorum. Poster enerjisi akı hesabına girmiyor. |
| [Parçacığın enerjisi](#particle-lab) | $H_\infty=\alpha E_{\rm yerel}$ | Sabit bir yarıçapta durgun tutulan elektron ve aynı noktadan serbest düşüşte geçen elektron. |
| [Fotonlar ve EGRET](#sky-lab) | $I_i$ | İlksel kara deliklerin doğrudan yaydığı fotonların her enerji aralığındaki şiddeti ve galaksi dışı gama ışını arka planı. |

## 2022’de atladığım adım

Önce Fourier matrisini ve sekiz Pauli terimini basılı denklemlerle karşılaştırdım. İki kat fark 5. denklemden 11’e geçerken ortaya çıkıyor. Bir adım daha geriye gidince ters metrikten −4 üssü geliyor. Uzay kesitinin ve zaman evriminin Hamiltonyenlerini ayrı ayrı türetip özgün ızgarada karşılaştırdım. Sonra radyal sınır değer problemini iki bağımsız koordinatta çözdüm. [Dört kübitli yeni VQE denemesinde](../notebooks/hamiltonian.tr.ipynb) bu kez dalga fonksiyonunun radyal biçimini değiştiriyorum.

Alt indisler makaledeki denklem numaralarını gösteriyor. $M$ kaynağın kütlesi, $r$ taradığım yarıçap. $G=1$ alıyorum. Üç denklemde de aynı $s$ çarpanı var. Her $B_i$, $P_i^2$ teriminin ızgaradaki matris karşılığı.

$$
s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad K=\tfrac12(B_x+B_y+B_z).
$$

$$
\begin{aligned}
H_5&=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK,\\[4pt]
H_{11}&=s(B_x+B_y+B_z)=2sK.
\end{aligned}
$$

**12. denklem.** On iki terimdeki tekrarları birleştirince sekiz farklı Pauli dizgesi kalıyor. Soldan sağa $q_3$’ten $q_0$’a doğru okuyorum. $I$ biti olduğu gibi bırakıyor, $X$ tersine çeviriyor. Örneğin $\mathrm{XXII}=X\otimes X\otimes I\otimes I$.

$$
\begin{aligned}
H_{12}=\frac{s\pi}{16}\big[&9\,\mathrm{IIII}+\mathrm{XIII}\\
&+3\,\mathrm{IXII}+3\,\mathrm{IIXI}\\
&+2\,\mathrm{IIIX}+2\,\mathrm{XXII}\\
&+2\,\mathrm{IXXI}+2\,\mathrm{IIXX}\big].
\end{aligned}
$$

**İki kat fark Pauli açılımından önce ortaya çıkıyor.** $H_5$’te parantez içindeki üç terimi de ikiye bölüyorum. $H_{11}$’de bu bölenler yok. Aynı ızgarada ve yarıçapta $H_{12}=H_{11}=2H_5$ elde ediyorum. Özdeğerler iki katına çıkıyor, özvektörler aynı kalıyor.

Aynı ızgarada $\psi=1+M/(2\rho)$ ile ters uzay metriği $\gamma^{ij}=\psi^{-4}\delta^{ij}$ oluyor. $\rho$’yu sabit tutunca $m$ kütleli parçacık için üçüncü bir operatör elde ediyorum, $H_{\Sigma,\mathrm{grid}}=K/(m\psi^4)$.

$$
\begin{aligned}
k_0&=\min\operatorname{spec}(K)=\pi/16,\\
E_5&=s k_0,\qquad E_{11}=E_{12}=2s k_0,\\
T_0&=k_0/(m\psi^4).
\end{aligned}
$$

[Türetim ve sonuçlar](hamiltonian.tr.md) · [Etkileşimli karşılaştırma](https://tihulu.github.io/400-Project-METU/reference.tr.html#hamiltonian) · [Python](hamiltonian.py) · [100 yarıçap](hamiltonian.csv) · [Yedi ızgara](shell.csv)

## 1 · Arşivdeki altı grafikten ne okuyabiliyorum?

Dört kübitli örnekte $H(r)=s(r)K$ yazıyorum. Ölçek çarpanını [Dhaulakhandi ve Behera’nın 5. denkleminden](https://arxiv.org/pdf/2112.15508#page=2) aldım. Kinetik enerji operatörü $K$’nin sekiz Pauli terimi de $X$ bazında köşegen. Olası 16 işaret dizisini taradığımda en küçük özdeğeri $|{+}{-}{+}{-}\rangle$ durumu için $k_0=\pi/16$ buluyorum. Model birimlerinde $M=5$ alırsam [mavi referansı](../hawkingrad.py#L164-L170) ve [VQE döngüsünde](../hawkingrad.py#L115-L121) ulaşılabilecek en düşük enerjiyi ayrı ayrı yazabilirim.

$$
s_i=\frac12\left(1+\frac{5}{2r_i}\right)^{1/4},\qquad
E_i^{\text{mavi}}=s_i k_0,\qquad
E_i^{\text{döngü}}=2k_0\prod_{j=1}^i s_j .
$$

[Başlangıçta kullandığım katsayılar](../hawkingrad.py#L82-L89) $2K$ operatörünü veriyor. Her adımda ölçeklenmiş operatörü yeniden `Hp` değişkenine yazınca önceki çarpanlar birikiyor. $r=1$ için mavi eğrinin değeri **0,134282**. Döngünün en küçük enerjisi ise 0,1’den başlayıp 0,1’er ilerlersem **0,044639**, doğrudan 1’den başlarsam **0,268563** oluyor. Varyasyon ilkesi her operatör için ayrı ayrı geçerli.

[Özgün defterdeki](../hawkingradipytsim.ipynb) PNG görsellerinin düşey ölçeklerini ayrı ayrı belirledim. [Grafikleri okuyan kod](radius_audit.py) kırmızı işaretlerin yüksekliklerini ölçmeden önce her görselin SHA-256 özetini denetliyor. [216 konumun](radius_audit.csv) 79’unda enerji okunabiliyor. İşaretlerin üst üste geldiği veya çözünürlüğün yetmediği yerlerde `red` sütununu boş bıraktım. İki pikseli her grafiğin kendi ölçeğinde bir uzaklık ölçütü olarak kullandım. Bu ölçüt istatistiksel belirsizlik vermiyor.

| $r<1$ bölgesini kapsayan dört tarama | Döngü minimumuna uzaklık en fazla iki piksel | Minimumun iki pikselden fazla üzerinde |
| --- | ---: | ---: |
| SLSQP · Aer | 0 | 9 |
| SLSQP · durum vektörüyle iyileştirme | 9 | 0 |
| SPSA · Aer | 9 | 0 |
| SPSA · durum vektörüyle iyileştirme | 8 | 1 |

$r=0{,}2$ için SLSQP’nin Aer grafiğinden yaklaşık **1,84** okuyorum. Mavi eğri 0,188 değerini veriyor. Döngüdeki operatörün spektrumu 0,425–5,099 aralığında. Arşivdeki eğri uyumunun öngörüsü ise 0,848. $E=a(b+c/r)^{1/4}$ ifadesinin dördüncü kuvvetini alınca yalnızca $a^4b$ ve $a^4c$ birleşimlerini belirleyebildiğim görülüyor. $r=0{,}3$ noktasında SPSA’nın durum vektörüyle iyileştirilmiş sonucu yaklaşık 0,744. Bu, ilk uyarılmış düzeyin enerjisine (0,743) çok yakın. Tek bir beklenen değer, durumu belirlememe yetmiyor.

**Algoritma başlangıç noktasının yakınında kalmış olabilir mi?** Tohum değeri 50, başlangıç açıları $[-2\pi,2\pi]$ aralığında olan bir devreyi $X$ bazında 1.024 kez ölçerek bu olasılığı sınadım. Her açıyı sırayla $2^{-26}$ kadar değiştirip aynı rastgele sayıları kullandığımda 16 denemenin hiçbirinde sayımlar değişmedi. Oysa kesin gradyanın normu 0,689’du. Başlangıçtaki enerji kestirimini döngü çarpanlarıyla ölçekleyince 0,2–0,9 arasındaki sekiz SLSQP Aer noktasıyla fark en çok 0,57 piksel çıktı. İlk noktada fark 29,2 pikseldi. Örnekleyici, [osilatör defterinde](../workingcopyofharmonicosc.ipynb) kayıtlı iki histogramı da yeniden üretti. Yarıçap grafiklerinden eski çalıştırmanın açılarını, ölçüm sayısını veya optimizasyon adımlarını kesinleştiremiyorum.

## 2 · Her adımda yeni ölçümler alırsam hangi yöntem daha iyi çalışıyor?

[Yeni benzetimde](optimizers.py) altı yöntemi aynı on başlangıçtan çalıştırdım. 50–59 arasındaki her tohum için 16 açıyı $[-\pi,\pi]$ aralığından seçtim. Kalibrasyon dahil her çalıştırmaya en fazla 768 enerji hesabı ayırdım. Her hesapta ya kesin beklenen değeri ya da 1.024 yeni ölçümü kullandım. Son açıların enerjisini hem kesin olarak hem de bağımsız 4.096 ölçümle değerlendirdim. [121 satırlık tabloda](optimizers.csv) 120 optimizasyon ve analitik olarak hazırlanan bir çarpım durumu var. Aşağıdaki değerler, on başlangıç için enerji farkının ($\langle K\rangle-k_0$) ortancası. Farkı her iki durumda da kesin beklenen değerle hesapladım.

| Yöntem | Kesin değerle optimizasyon | Ölçümle optimizasyon | Ölçümle bağıl hata ≤ %1 |
| --- | ---: | ---: | ---: |
| SLSQP | 9,93e−10 | 0,588 | 0/10 |
| Shift-SLSQP | 6,30e−5 | 0,00331 | 2/10 |
| COBYLA | 1,84e−6 | 0,162 | 0/10 |
| SPSA | 0,0169 | 0,0132 | 3/10 |
| Rotosolve | 0,000107 | 0,00104 | 10/10 |
| Checked-Rotosolve | 0,000107 | 0,00885 | 1/10 |

Her açı tek bir $R_y$ kapısında yer alıyor. Diğer açıları sabit tutunca enerji $E(\delta)=C+A\cos\delta+B\sin\delta$ biçimini alıyor. [Parametre kaydırma yöntemi](https://arxiv.org/abs/1811.11184) türevi $B=[E(\pi/2)-E(-\pi/2)]/2$ olarak veriyor. [Rotosolve](https://arxiv.org/abs/1905.09692) minimumu bulmak için ayrıca $E(0)$ değerini kullanıyor. Denediğim ek kontrolde her aday için iki ölçüm kümesi daha aldım. Yalnızca beklenen kazanç birleşik standart hatayı aşarsa açıyı değiştirdim. Aynı bütçeyle 256 yerine 153 aday sınayabildim ve ortanca hata arttı. Bu sonuçlar tek bir devreye ve belirli bir hesap bütçesine ait. Benzetimde donanım hatası yok.

## 3 · Kodlamayı değiştirirsem ne olur?

Poster örneğinde [momentumun karesini](../docs/model.tr.md) temsil eden $B=P_d^2$ matrisini ortak kübit kullanan üç çifte yerleştirdim. Dörder noktalı üç eksene bağımsız yazmaçlar ayırırsam altı kübit gerekir. Üç eksenin de momentumu aynı anda sıfır olabildiğinden **en düşük enerji sıfıra iner**. [Kübit sayısı deneyinde](../notebooks/variable-width.tr.ipynb) ise örtüşen yerleşimi koruyarak ızgaradaki nokta sayısını $n=2^{q-2}$ olarak seçtim.

Her kübit sayısı farklı bir matris verdiğinden, enerjilerin artması tek başına sürekli bir limite yakınsamayı göstermez. Bu hesabı [Lanczos yöntemiyle](https://doi.org/10.6028/jres.045.026) genişlettim. Burada $F$ ayrık Fourier dönüşümü, $D$ ise momentum değerlerini içeren köşegen matris. [Kodda](lanczos.py) $Bv=F^\dagger D^2Fv$ işlemini $(1,n,4)$, $(2,n,2)$ ve $(4,n,1)$ biçimindeki dizilerin orta ekseninde üniter hızlı Fourier dönüşümleriyle uyguluyorum. Üç sonucun toplamının yarısı $K_qv$ değerini veriyor. 16 kübit için yoğun gerçel matrisi saklamak 32 GiB, tek vektörü saklamak 512 KiB gerektiriyor. [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html) bu vektörlerden birkaçını tuttuğu için bellek ihtiyacı hâlâ $q$ ile üstel artıyor.

[13 farklı kübit sayısında](lanczos.csv) ikişer başlangıç vektörü denedim. $B$ matrisinin köşegenlerini analitik olarak hesaplayıp özdeğer denklemini bağımsız olarak denetledim. En büyük bağıl artık $\lVert K_qv-Ev\rVert_2/|E|$ için $5{,}95\times10^{-14}$ buldum. 4–8 kübit aralığında doğrudan köşegenleştirmeyle fark en çok $1{,}47\times10^{-14}$ oldu. 16 kübit için CPU üzerinde operatörü 217 kez uygulayarak $E=841{,}235238$ elde ettim. Artığın küçük olması bir özdeğere yakınlığı gösteriyor. Tek başına daha düşük bir düzey bulunmadığını kanıtlamıyor.

## 4 · Bilgi ve dalgalar hakkında ne öğrenebilirim?

[Defterde](../notebooks/radius-study.tr.ipynb) boyutsuz zaman değişkeni olarak $\tau=st$ seçtim. $|0000\rangle$ durumuna $U=e^{-i\tau K}$ evrimini uygulayıp sağdaki iki kübit üzerinden kısmi iz alıyorum. İki çifti birbirine bağlayan tek bir $XX$ etkileşimi var. Soldaki çiftin saflığı $\operatorname{Tr}(\rho_A^2)=1-\tfrac12\sin^2(\pi\tau/8)$. Bu değer $\tau=4$ anında ½’ye düşüyor. Yine de dört kübite birden $U^\dagger$ uygulayınca başlangıç durumuna kesin olarak dönüyorum. Kübitleri ikiye ayırırken olay ufkuna göre bir konum tanımlamadım.

Ufuk yakınındaki bir dalgayı incelemek için ayrı bir hesapta Schwarzschild kara deliğinin dışında [klasik kütlesiz skaler alan denklemini](scattering.py) çözüyorum. Burada $y=R/M>2$ tanımında alan yarıçapı $R$ kullanılıyor. $x=y+2\log(y/2-1)$ ve $w=M\omega$ alındığında, açısal momentum kuantum sayısı $\ell$ olan dalga için denklem şöyle yazılabilir.

$$
\frac{d^2u}{dx^2}+
\left[w^2-\left(1-\frac2y\right)
\left(\frac{\ell(\ell+1)}{y^2}+\frac2{y^3}\right)\right]u=0.
$$

Ufuk yakınında içeri doğru giden dalganın genliğini bir alıyorum. [Uzak bölgede çözümü](https://arxiv.org/abs/1308.0018) gelen ve yansıyan dalgalarla eşleştirerek $A$ ve $B_{\rm out}$ genliklerini buluyorum. Geçen akının payı $T=1/|A|^2$, yansıyanınki $\mathcal R=|B_{\rm out}/A|^2$. $w=0{,}2$ için açısal momentum engeli yükseldikçe geçen akının payı azalıyor. $\ell=0,1,2$ için sırasıyla 0,909, 0,0344 ve 0,0000230 buldum.

[90 kipin](scattering.csv) tamamı $T\geq\operatorname{sech}^2[(2\ell(\ell+1)+1)/(8w)]$ [alt sınırını](https://arxiv.org/pdf/0806.2209#page=2) sağladı. Akı dengesindeki $|T+\mathcal R-1|$ sapmasının en büyük değeri $2{,}28\times10^{-12}$ oldu. İki sınırı da kaydırdığımda $T$ en fazla $2{,}36\times10^{-12}$ değişti. $w=10^{-5}$ için $T_0/(16w^2)=1{,}000063$ sonucu [düşük frekans limitiyle](https://arxiv.org/pdf/hep-th/9609052#page=2) uyumlu. Bu kontroller klasik saçılma hesabını sınar. Buradan ısıl ışıma veya kara delikte bilgi kaybı sonucu çıkaramam.

## 5 · Sonsuza ulaşan parçacıkları saymak

[Makaleyi](sources.tr.md) okurken ışıma hesabı için VQE enerjisinin yanında hangi bilgilere ihtiyacım olduğunu merak ettim. Yukarıdaki klasik geçiş olasılıklarını gri cisim çarpanları $\Gamma_\ell$ olarak kullandım. Bu dalga denkleminde iki yöndeki geçiş olasılıkları aynı. Gerçel, kütlesiz tek bir skaler alan seçtim. Sonsuzdan gelen bir ısıl banyo yok. [Hawking doluluk sayısını](https://doi.org/10.1007/BF02345020) ayrıca **girdi olarak verdim**. $G=c=\hbar=k_B=1$ birimlerinde [manyetik modları toplayınca](https://arxiv.org/pdf/hep-ph/0309054#page=6) sonsuzdaki spektrumun ilk üç açısal moddan gelen kısmını buluyorum.

$$
F_N(w)=\frac{d^2N}{dt\,d\omega}\simeq
\frac{\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w)}{2\pi(\exp(8\pi w)-1)},
\quad M\frac{d^2E}{dt\,d\omega}=wF_N(w),\quad w=M\omega.
$$

[30 noktalı ızgarada](hawking.csv) sayı spektrumu 0,08’de, enerji spektrumu 0,12’de en yüksek değerini alıyor. $wF_N$’nin 0,02 ile 0,60 arasındaki integrali için yamuk kuralıyla $M^2P_{\rm bant}=7{,}4011\times10^{-5}$, Simpson kuralıyla $7{,}4128\times10^{-5}$ buldum. Aradaki fark yalnızca sayısal integrasyonla ilgili. Kütle değişince fiziksel frekans aralığı da değişiyor. Daha yüksek açısal modları ve bant dışını toplama katmadım. Geometriyi sabit tuttum. Bu hesapta dört kübitten bulduğum enerji hiç kullanılmıyor. [Spektrumu incele](https://tihulu.github.io/400-Project-METU/reference.tr.html#hawking) · [Kod ve kontroller](hawking.py)

## 6 · Küçük bir devrede ısıl dağılımı elde edebilir miyim?

Schwarzschild geometrisini ve yukarıdaki saçılma hesabını korudum. Bu kez alanın **tek bir modu** için doğru doluluk olasılıklarını veren bir durum hazırlıyorum. $G=c=\hbar=k_B=1$ birimlerinde $T_H=(8\pi M)^{-1}$ sıcaklığını girdi olarak alıyorum. Her ek $\omega$ enerjili kuanta, olasılığı $q$ ile çarpıyor. Doluluk sayısı için $b$, kopyası için de $b$ kübit kullanıyorum.

$$
q=e^{-\omega/T_H},\quad D=2^b,\quad
|\Psi_D\rangle=\sqrt{\frac{1-q}{1-q^D}}\sum_{n=0}^{D-1}q^{n/2}|n\rangle_B|n\rangle_A.
$$

Bu, [ısıl çift durumunun](https://arxiv.org/abs/1811.11528) sonlu boyutlu bir örneği. İkinci yazmaç ilk yazmacın karışık durumunu daha büyük uzayda saf bir durumla temsil etmeye yarıyor. Bu yardımcı yazmaca ufkun arkasında bir konum atamıyorum. $n$ sayısını ikili yazınca genlikler kübit çiftlerine ayrılıyor. Aşağıdaki Hamiltonyeni, aradığım çift durumlarının hazırlama maliyeti sıfır olacak şekilde seçtim.

$$
t_j=q^{2^j/2},\qquad |\phi_j\rangle=\frac{|00\rangle+t_j|11\rangle}{\sqrt{1+t_j^2}},\qquad
H_{\rm prep}=\sum_{j=0}^{b-1}(I-|\phi_j\rangle\langle\phi_j|).
$$

Her çifti $|00\rangle$ ile başlatıyorum. İlk kübite $R_y(\theta_j)$, ardından ikinciye kontrollü X uyguluyorum. [Rotosolve](https://arxiv.org/abs/1905.09692) her açı için $0,\pm\pi/2$ noktalarındaki üç ideal Pauli beklenti değerinden sinüs eğrisini buluyor. Çiftler bağımsız olduğu için tek tur yetiyor. Maliyet, durumu ne kadar iyi hazırladığımı gösteriyor. Işıma için A yazmacındaki sayı operatörünü ölçüp ortalamasını açısal geçiş toplamıyla çarpıyorum.

$$
N_A=\sum_{j=0}^{b-1}2^j\frac{I-Z_j}{2},\qquad
\langle N_A\rangle_D=\frac{q}{1-q}-\frac{Dq^D}{1-q^D}.
$$

$$
F_N^{(D)}=\frac{\langle N_A\rangle_D}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell,\qquad F_E^{(D)}=\omega F_N^{(D)}.
$$

Varsayılan **altı kübit** için $D=8$. 30 frekansta ideal devreyle sonlu dağılım arasındaki en büyük mutlak fark $1{,}34\times10^{-15}$ değerinin altında. $M\omega=0{,}02$ noktasında sınırsız dağılımla 1,53115, sekiz düzeyle 1,38508 buldum. Dışarıda kalan düzeyler %9,54’lük farkı açıklıyor. Yazmaç başına dört bit seçince analitik fark %0,34’e iniyor. Altı kübitle yaptığım bağımsız 8.192 ölçümde ise 1,35388 buldum. Örnekleme belirsizliğiyle kesme hatasını böylece ayrı ayrı izleyebiliyorum.

İdeal devre ortalamasını ve aynı yamuk kuralını kullanınca $M^2P_{\rm bant}=7{,}3964571\times10^{-5}$ buldum. Bu değer aynı ızgaradaki sınırsız Bose sonucundan yaklaşık %0,063 düşük. $T_H$ bağıntısı ve geçiş çarpanları bu hesabın girdileri. Burada ısıl bir modu nasıl temsil ettiğimi sınadım. Bu sonuçla Hawking sıcaklığını bağımsız olarak türetmiş olmuyorum. Bilgi kaybı konusunda da bir çıkarım yapamıyorum.

[Çalıştırılmış defter](../notebooks/hawking-vqe.tr.ipynb) · [Kod](pair_vqe.py) · [Veri](pair_vqe.csv) · [Düzey sayısını değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#thermal-vqe) · [Testler](test_pair_vqe.py)

## 7 · Bazı değiştirince ne kazanıyorum?

Radyal kabuk için dört ayrı modun ve altı eşit ağırlıklı ikili süperpozisyonun enerjisini hesapladım. Matris gerçel ve simetrik olduğundan köşegen dışındaki elemanları doğrudan bulabiliyorum.

$$
|+\rangle_{ij}=\frac{|i\rangle+|j\rangle}{\sqrt2},\qquad H_{ij}={}_{ij}\langle+|H|+\rangle_{ij}-\frac{H_{ii}+H_{jj}}2.
$$

Dört modla 0,007884176710, 16 noktalı ızgaranın tamamında 0,007884175626 elde ettim. Hata, iki modlu VQE hatasının yaklaşık ellide biri. Ölçümde gördüğüm konumlarda örneklemeye dayalı köşegenleştirmeyi de denedim. 64 ölçümden sonra artık vektörüne bakarak iki konum eklediğimde çoğu kez tüm baza ulaştım. Yalnızca ortancayı verirsem kötü sonuçları gözden kaçırabilirim. [Ayrıntılı karşılaştırmada](modern.tr.md) yüzde 90’lık dilime de bakabilirsin. Bu hesapların hepsini yerel benzetimde yaptım.

[Defter](../notebooks/modes.tr.ipynb) · [Kod](modern.py) · [Veri](modern.csv) · [Ölçüm sayısını değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#sampling) · [Testler](test_modern.py)

<a name="hawking-studies"></a>

## 8 · Isıl dağılım nereden geliyor?

2022’de bir test parçacığının en düşük enerjisini aramıştım. Hawking ışıması için başka bir soruyla başladım. **Uzaktaki gözlemcinin tek frekansta gördüğü dalgayı geriye doğru izlersem yıldız çökmeden önce hangi frekansları görürüm?** İlk VQE hesabındaki enerji bu hesaba girmiyor. Aşağıda $G=c=\hbar=k_B=1$ ve $w=M\omega$ alıyorum.

[Traschen’in geç zaman yaklaşımında](https://arxiv.org/pdf/gr-qc/0010055#page=21) dışarı giden ışınları $u$, içeri gelenleri $v$ ile etiketliyorum. Dışarı kaçabilen son ışının sınır değeri $v_H$. Yüzey çekimi $\kappa=1/(4M)$ için dalgayı geriye doğru izleyince sabit bir faz dışında şu bağıntıyı elde ediyorum.

$$
z=\kappa(v_H-v)\propto e^{-\kappa u},\qquad
e^{-i\omega u}\propto z^{ia},\qquad a=\omega/\kappa.
$$

Gelen dalganın frekansı $\Omega>0$ ise $\nu=\Omega/\kappa$ için $e^{-i\Omega v}\propto e^{+i\nu z}$. Dolayısıyla Fourier katsayısını hesaplarken üstelde **eksi** işaretini kullanıyorum. Sayısal hesapta dalgayı $e^{-z}$ ile yumuşak biçimde sönümlendiriyorum. Bu seçimle [frekansların karışımını](https://arxiv.org/pdf/gr-qc/0010055#page=22) yarı sonsuz aralıkta analitik olarak da kontrol edebiliyorum.

$$
F_\pm(\nu)=\int_0^\infty e^{-z}z^{ia}e^{\mp i\nu z}\,dz
=\frac{\Gamma(1+ia)}{(1\pm i\nu)^{1+ia}},
\qquad
\log\frac{|F_-|^2}{|F_+|^2}=-4a\arctan\nu
\xrightarrow{\nu\to\infty}-2\pi a .
$$

$0<z<20$ aralığındaki genlikleri klasik bilgisayarda hazırlayıp ters kuantum Fourier dönüşümünü (QFT) devrede benzetiyorum. $k=12,\ldots,64$ ve $\nu=2\pi k/20$ için oranın logaritmasına $c_0+c_1/\nu+c_3/\nu^3$ eğrisini uyduruyorum. Serbest bıraktığım $c_0$ katsayısından $q=e^{c_0}$ ve $MT=-w/c_0$ çıkıyor. $w=0{,}12$ için 14 kübitlik durum vektöründen **0,0397864** buldum. Beklenen değer $1/(8\pi)=0{,}0397887$. Işınlar arasındaki logaritmik bağıntı ve yüzey çekimi modelin fiziksel girdileri. Aralığın uzunluğu, ızgara çözünürlüğü ve dışa kestirim hassasiyeti sınırlıyor.

**Elimde yalnızca ölçüm sonuçları varsa ne olur?** Aynı frekansta 8.192 ölçüm yaptığımda 53 negatif frekans aralığından ortalama 19’unun boş kalmasını bekliyorum. Her frekans çiftinde artı ve eksi işaretli sonuçların sayılarını, yukarıdaki arktanjant bağıntısına dayanan koşullu binom modeliyle değerlendiriyorum. $w=0{,}60$ için bu ölçüm sayısıyla 64 tekrarın hiçbirinde sonlu ve pozitif bir sıcaklık elde edemedim. Tablodaki boş hücrelerin nedeni bu.

Her frekans için **ideal durum vektöründen** bulduğum $q$ değerini 6. bölümdeki altı kübitli VQE’ye veriyorum. Ardından 4. bölümdeki klasik geçiş olasılıklarını kullanıyorum. 5. bölümdeki ızgara ve yamuk kuralıyla $M^2P_{\rm bant}=7{,}39667\times10^{-5}$ buldum. Aynı $q$ değerleriyle sekiz düzey sınırını kaldırınca sonuç $7{,}40135\times10^{-5}$ oluyor. Böylece düzey sayısından gelen hatayı Fourier hesabındaki hatadan ayırabiliyorum.

[Defter](../notebooks/horizon-qft.tr.ipynb) · [Kod](horizon_qft.py) · [Kestirimler](horizon_qft.csv) · [Sayımlar](horizon_counts.csv) · [Spektrum](horizon_flux.csv) · [Testler](test_horizon_qft.py)

## 9 · Bu durumda VQE için ölçüm yapmaya değer mi?

Yöntemleri karşılaştırmak için 6. bölümdeki bilinen $q=e^{-8\pi w}$ değerine döndüm. Her kübit çiftinin genlikleri doğru açıyı zaten veriyor. Yazmaç başına üç bit seçince üç döndürme ve üç CX kapısı yetiyor.

$$
\theta_j=2\arctan\!\left(q^{2^j/2}\right),\qquad
\epsilon=\left|n_{\rm kestirim}-\langle N_A\rangle_8\right|.
$$

Beş frekansta, optimizasyon başına 3.456 veya 27.648 ölçüm ayırarak ideal $X,Y,Z$ sonuçlarını örnekledim. Her yöntemi aynı 64 başlangıç noktasından çalıştırdım. Tabloda $w=0{,}12$ için yüksek ölçüm bütçesiyle elde ettiğim mutlak hataların ortancası var. Önce bulunan açılardaki beklenti değerini tam olarak hesapladım. Sonra aynı durumu 8.192 bağımsız ölçümle okudum. İki sütunda da hedef, sekiz düzey için 0,051525.

| Hazırlama yöntemi | Devre ve baz ayarı sayısı | Bulunan açılarla tam hesap | Son ölçüm |
|---|---:|---:|---:|
| Doğrudan açılar | 0 | 0 | 0,00189 |
| Çiftleri paralel çözme | 9 | 0,00183 | 0,00220 |
| [Parametre kaydırmalı gradyan inişi](https://arxiv.org/abs/1811.11184) | 216 | 0,00215 | 0,00330 |
| [SPSA](https://doi.org/10.1109/9.119632) | 216 | 0,00438 | 0,00482 |
| Sıralı [Rotosolve](https://arxiv.org/abs/1905.09692) | 27 | 0,00628 | 0,00635 |

Bu durum için açıları doğrudan hesaplardım. Paralel yöntemde her çiftin maliyetini ayrı tutup üç açıyı aynı anda kaydırıyorum. Çiftler bağımsız olduğundan üç açı seçimini üç bazda ölçmek yetiyor. Çiftler birbirleriyle etkileşseydi bu kestirme geçerliliğini yitirirdi. Son sütunda doğrudan hazırladığım devrede bile örnekleme hatası var.

[Defter](../notebooks/thermal-optimizers.tr.ipynb) · [Kod](thermal_optimizers.py) · [45 karşılaştırma](thermal_optimizers.csv) · [Testler](test_thermal_optimizers.py)

## 10 · Çiftleri vakumdan üretirsem ne değişir?

Bir başka yol da vakumdan başlayıp [iki modlu sıkıştırmayı](https://arxiv.org/pdf/2209.09980#page=3) benzetmek. Hawking sıcaklığını bu kez sıkıştırma parametresi $s$ üzerinden veriyorum. CSV dosyasında bu parametrenin adı `r`. Burada $a$ ve $b$ kendi modlarında birer kuantum yok eden operatörler.

$$
|\Psi\rangle=e^{sG}|0,0\rangle,\qquad
G=a^\dagger b^\dagger-ab,\qquad \tanh s=e^{-4\pi w}.
$$

$$
G|n,n\rangle=(n+1)|n+1,n+1\rangle-n|n-1,n-1\rangle .
$$

İki modun doluluk sayıları her adımda eşit kalıyor. Ortak $n$ değerini Gray koduyla yazınca komşu düzeyler yalnızca bir bitte ayrılıyor. Geçişleri alt düzeyin tek ya da çift olmasına göre ayırıp [simetrik olarak](https://arxiv.org/pdf/1901.00564#page=9) yarım, tam, yarım adımlarla uyguluyorum. İkili gösterime dönünce CX kapılarıyla $|0,n\rangle$ durumunu $|n,n\rangle$ durumuna taşıyorum.

$w=0{,}02$ için dört farklı ortalama doluluk buldum.

| Hesap | Ortalama |
|---|---:|
| Altı kübit, 32 adım, fiziksel bağlantılara uyarlamadan önce 393 CX | 1,480198 |
| Sekiz düzeyle sınırlı üretecin tam matris üsteli | 1,481605 |
| 6. bölümdeki gibi sonsuz durumun ilk sekiz düzeyini tutup yeniden normlama | 1,385084 |
| Sınırsız durum, $\sinh^2 s$ | 1,531149 |

**İşlem sırası sonucu değiştiriyor.** Üreteci kesersem 7’den 8’e geçişi evrim boyunca kaldırmış oluyorum. Son durumu kesersem yalnızca en sonda hangi düzeyleri tutacağıma karar veriyorum. Adımları küçülttükçe ilk satır ikinciye yaklaşıyor. Kesme hatasını incelemek için düzey sayısını ayrıca değiştiriyorum.

[Defter](../notebooks/squeezing.tr.ipynb) · [Kod](squeezing.py) · [90 devre](squeezing.csv) · [Testler](test_squeezing.py)

## 11 · Dalga paketinin ne kadarı engeli geçiyor?

Spektrumdaki diğer çarpan geçiş olasılığı. [Skaler alanın gördüğü potansiyel engeline](https://arxiv.org/pdf/0806.2209#page=1) ufuk tarafından bir Gauss dalga paketi gönderiyorum. 4. bölümdeki $x=r_*/M$ ve $y=R/M$ koordinatlarında durağan denklem şu biçimi alıyor.

$$
(-\partial_x^2+U_\ell)u=w^2u,\qquad
U_\ell=\left(1-\frac2y\right)
\left(\frac{\ell(\ell+1)}{y^2}+\frac2{y^3}\right).
$$

Potansiyel konum bazında, kinetik terim momentum bazında köşegen. $F$ negatif üslü Fourier dönüşümüyse [operatörü ayırarak](https://arxiv.org/pdf/0801.2986#page=2) tek adımı şöyle yazabiliyorum.

$$
e^{-iU_\ell\Delta\tau/2}F^\dagger e^{-ik^2\Delta\tau}F e^{-iU_\ell\Delta\tau/2}.
$$

Burada $\tau$ saçılmayı hesaplamak için kullandığım yardımcı bir parametre. Schwarzschild zamanındaki fiziksel evrim için göreli dalga denklemini çözmek gerekir. Bir adımı Qiskit ile benzetip uzun hesaplarda klasik hızlı Fourier dönüşümü kullanıyorum. Yansıyan ve geçen paketler ayrılınca $x\ge0$ bölgesindeki olasılığı topluyorum. Karşılaştırma için durağan geçiş olasılığının, gelen paketin momentum dağılımına göre ağırlıklı ortalamasını alıyorum.

$w=0{,}12$ ve $\ell=0$ için momentum dağılımı dar paketi 12 kübitlik ızgarada 22.000 adım ilerletince **0,481854** buldum. Bağımsız ortalama **0,481857**, tek frekans için sonuç 0,482123. $\ell=2$ olduğunda geçiş olasılığı o kadar küçük ki başlangıçtaki Gauss dağılımının kuyruğu bile sonucu etkiliyor. Paketin merkezini $-480$ konumundan $-640$ konumuna taşıdığım [ek hesapta](wave_packet.py#L22-L32) sonuç $3{,}47503\times10^{-7}$ değerinden $3{,}46675\times10^{-7}$ değerine indi. Bu deney, gelen dalganın ne kadarının geçtiğini ölçüyor. Işımayı bulmak için ayrıca modların nasıl karıştığını hesaplamak gerekiyor.

[Defter](../notebooks/wave-packet.tr.ipynb) · [Kod](wave_packet.py) · [30 saçılma hesabı](wave_packet.csv) · [Testler](test_wave_packet.py)

<a name="measurements"></a>

## 12 · Daha çok ölçüm yaparsam okuma hatası gider mi?

[Ayarları değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#measurements) · [Defteri çalıştır](../notebooks/measurements.tr.ipynb) · [Grafikleri çiz](plot_measurements.py)

Optimizasyonda yalnızca ölçüm sonuçlarını kullandım. Açıları belirledikten sonra devreyi bu açılarda yeniden ölçtüm. **Her devre ayarı için** $S=256$, $1\,024$ veya $4\,096$ ölçüm yaptım. Grafikteki her nokta, son okuma da dahil olmak üzere baştan sona tekrarladığım deneylerin özeti. Bantlar 10. ile 90. yüzdelikler arasını gösteriyor. Buradan deneyi tekrarladığımda sonuçların ne kadar değişebileceğini görebiliyorum.

### Altı kübit · tek bir alan modunun doluluğu

Her frekansta $q$ değerini 8. bölümdeki [14 kübitli Fourier hesabından](horizon_flux.csv) alıp sabit tuttum. Örneklemeye 6. bölümdeki altı kübitli devreyle başladım. Açıları 9. bölümdeki paralel Rotosolve yöntemiyle belirledim. Üç ayrı açı seçimini $X,Y,Z$ bazlarının her birinde ölçmek için toplam $9S$ ölçüm gerekiyor. Sonra $Z$ bazında $S$ yeni ölçüm aldım. A yazmacındaki $n=0,\ldots,7$ doluluklarının her birini kaç kez gördüğümü $c_n$ ile gösteriyorum. Güç spektrumu için yine klasik geçiş olasılıklarını kullandım.

$$
\widehat n=\frac{1}{S}\sum_{n=0}^7 n c_n,\qquad
M\frac{dP}{d\omega}=\frac{w\widehat n}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w).
$$

Her ayarda optimizasyonu Qiskit Aer ile 24 kez tekrarladım. Bir seride **hem eğitimde hem son okumada** her biti diğerlerinden bağımsız olarak $p=0{,}01$ olasılıkla yanlış okudum. İkinci seride $p=0$ aldım. Kapıları ideal tuttum. Bu benzetimde okuma hatasının olasılığını baştan biliyorum.

![Frekansa ve ölçüm sayısına göre skaler alanın ortalama doluluğu ve yüzde bir okuma hatasının etkisi](measurements.tr.png)

Üç bitin ağırlığı 1, 2 ve 4. Vakumu kusursuz hazırlasam bile %1 okuma hatasıyla beklenen değer $7p=0{,}07$ oluyor. Bulduğum açılarda devrenin gerçek ortalama doluluğuna $n_{\rm fit}$ dersem okumanın beklenen değerini ve düzeltmeyi şöyle yazabilirim.

$$
\eta=1-2p,\qquad
\mathbb E[\widehat n\mid n_{\rm fit}]=\eta n_{\rm fit}+7p,\qquad
\widehat n_{\rm corr}=\frac{\widehat n-7p}{\eta}.
$$

Ölçülen ortalama vakum için beklediğim kaymanın altında kalırsa düzeltilmiş kestirim negatif çıkabiliyor. Bu değerleri sıfıra yuvarlamak ortalamayı yukarı çekeceği için oldukları gibi bıraktım.

**Düzeltmeden sonra neden hâlâ fark var?** Eğitimde tek bir işaretin beklenen değeri $\eta$ ile çarpılıyor. İki işaretin çarpımında bu katsayı $\eta^2$ oluyor. $t_j=q^{2^j/2}$ için $j$ çiftine ait maliyetin beklenen değeri şu biçimi alıyor.

$$
x_j=\frac{2t_j}{1+t_j^2},\qquad z_j=\frac{1-t_j^2}{1+t_j^2},
$$

$$
\mathbb E[C_j(\theta_j)]=\frac34-
\frac{\eta^2+2\eta z_j\cos\theta_j+2\eta^2 x_j\sin\theta_j}{4}.
$$

Minimumun yeri $\theta_j^\star=\operatorname{atan2}(\eta x_j,z_j)$ açısına kayıyor. Bu açıları $n_{\rm fit}=\sum_{j=0}^2 2^j\sin^2(\theta_j^\star/2)$ ifadesine koyarak **ölçüm sayısı sonsuza giderken** ne beklediğimi hesaplayabilirim. $w=0{,}12$ ve $p=0{,}01$ için ham ortalama 0,118725’e yaklaşıyor. Yalnızca son okumayı düzeltince 0,049719 buluyorum. Sekiz düzeyli hedef 0,051515. Eğitim sırasındaki hata açılara yansımış durumda.

[Benzetim](field_shots.py) · [180 özet](field_shots.csv) · [4.320 son okumanın histogramları](field_counts.csv)

### Dört kübit · deneme parçacığının enerjisi

Karşılaştırmak için $M=5$ alıp posterdeki matrisin düzeltilmiş biçimine, $H=sK$ hesabına döndüm. Sekiz Pauli teriminin tümünü $X$ bazında ölçebiliyorum. Her $b_3 b_2 b_1 b_0$ sonucu için $u_j=(-1)^{b_j}$ yazıyorum. Her ölçümde sekiz terimi birlikte hesaplayarak aralarındaki bağıntıları koruyorum.

$$
E(b)=\frac{s\pi}{32}\left[9+u_3+3u_2+3u_1+2u_0+
2(u_3u_2+u_2u_1+u_1u_0)\right],\qquad
\widehat E=\frac1S\sum_b c_b E(b).
$$

Dört açıyı $0,2,1,3$ sırasıyla tek tek değiştirdim. Eğitim için $12S$ ölçüm yaptım. Sonra $X$ bazında $S$ yeni ölçüm aldım. Kapıları ve okumayı ideal tutup Qiskit durum vektörünün olasılıklarından örnekler çektim. Her ölçüm bütçesi için 39 yarıçapın her birinde deneyi 32 kez tekrarladım. [Yarıçap tablosunun](radius_shots.csv) her satırında ilk denemenin açılarını ve 16 olası sonucun sayımlarını da sakladım.

$r=1$ için ilk denemedeki 256 ölçümde `0001` bir kez, `0100` dört kez, `0101` ise 251 kez çıktı. Diğer sonuçların sayımı sıfırdı. Buradan

$$
\widehat E = \frac{s\pi}{32}\frac{16+4(10)+251(2)}{256}=0{,}146346
$$

buluyorum. Ölçüm sayısını artırdığımda 32 denemenin ortancası sırasıyla 0,139265, 0,135200 ve 0,134593 çıktı. Kesin minimum 0,134282. Bu örnekte her bit dizisi bir özdeğere karşılık geldiğinden tek bir ölçüm bile minimumun altında enerji veremez. Bu kontrol, ortak ölçüm bazı sayesinde mümkün.

[Parçacık benzetimi](radius_shots.py) · [Kesin minimumlar](PHYS400-39-radius.csv) · [Ölçüm defteri](../notebooks/measurements.tr.ipynb)

<a name="particle-lab"></a>

## 13 · Düşen elektronun enerjisi gözlemciye göre nasıl değişir?

[Parçacığı ve uzaklığı değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#particle-lab) · [Defter](../notebooks/particle.tr.ipynb) · [Hesaplayıcı](particle.py) · [15 yarıçap](particle.csv)

Burada alan yarıçapını kullanıyorum, $R>R_s=2GM/c^2$. $\alpha=\sqrt{1-R_s/R}$ yazarsam sabit bir gözlemcinin ölçtüğü radyal momentum $\alpha p_R$, enine momentum ise $L/R$ olur. [Schwarzschild zamanına göre Hamiltonyen](https://arxiv.org/pdf/1801.02378#page=5), durgunluk enerjisi dâhil sonsuzdaki gözlemciye göre toplam enerjiyi verir.

$$
H_\infty=\alpha E_{\rm yerel}
=\alpha\sqrt{m^2c^4+c^2\left(\alpha^2p_R^2+L^2/R^2\right)}.
$$

$R=2R_s$ konumunda durgun tutulan bir elektron için $H_\infty=361{,}33$ keV buluyorum. Sonsuzda durgun hâlden radyal düşüşe başlayan elektronun $H_\infty=511{,}00$ keV değeri ise düşüş boyunca korunuyor. Aynı yarıçapta bekleyen gözlemci, yanından geçen bu elektronun enerjisini **722,66 keV** ölçüyor. Yerel momentumu sabit tutup $R$’yi değiştirirsem her noktada ayrı hazırlanmış parçacıkları karşılaştırmış oluyorum.

Hesaplayıcıda parçacığı klasik olarak ele aldım. Spini ve elektromanyetik kuvvetleri ihmal ettim. Varsayılan kara delik kütlesi on Güneş kütlesi. Üçüncü örnekte parçacığın kütlesini $\mathrm{eV}/c^2$ cinsinden giriyorum. Sabit Schwarzschild zamanı kesitinde ufuktan ölçülen öz uzaklığı 50 km, enine momentumu $2000\,\mathrm{eV}/c$ seçiyorum.

```bash
python further/particle.py --particle electron --x 2
python further/particle.py --particle electron --x 2 --energy-ev 510998.95069
python further/particle.py --particle 1.5e6 --proper-m 50000 --p-transverse 2000
```

<a name="sky-lab"></a>

## 14 · İlksel kara deliklerin gama ışını arka planına katkısı ne kadar olabilir?

[Kütleyi ve karanlık maddedeki payı değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#sky-lab) · [Defter](../notebooks/sky.tr.ipynb) · [Foton geçişi](photon_barrier.py) · [Gökyüzü integrali](sky.py) · [Sonuçlar](sky.csv)

[Geçiş olasılıklarını](photon_barrier.csv) spin 1 için yeniden hesapladım. Fotonun iki kutuplanması var ve ışıma yapan ilk mod $\ell=1$. Yayım anındaki foton enerjisine $E'$, boyutsuz frekansa $w=GME'/(\hbar c^3)$ dersem bir kara deliğin doğrudan yaydığı fotonların sayı spektrumunu şöyle buluyorum.

$$
Q_\gamma(E')=\frac{d^2N}{dt\,dE'}\simeq
\frac{2\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell(w)}
{2\pi\hbar[\exp(8\pi w)-1]}.
$$

Bugünkü soğuk karanlık madde yoğunluğunun ($\rho_{\rm DM}$) $f$ kadarlık bölümünün aynı $M$ kütleli kara deliklerden oluştuğunu varsayıyorum. [Evrenin genişleme hızı](https://arxiv.org/abs/1807.06209) için $H(z)=H_0\sqrt{0{,}315(1+z)^3+0{,}685}$ alıyorum. Sonra [kırmızıya kayma üzerinden](https://arxiv.org/abs/1906.10113) ve gözlenen her enerji aralığında integral alıyorum.

$$
I_i=\frac{cf\rho_{\rm DM}}{4\pi M}
\int_{E_i}^{E_{i+1}}dE\int_0^5\frac{Q_\gamma((1+z)E)}{H(z)}\,dz.
$$

$M=2\times10^{12}$ kg ve $f=10^{-7}$ için 30–50 MeV aralığında $3{,}39\times10^{-7}$ foton $\mathrm{cm}^{-2}\,\mathrm{s}^{-1}\,\mathrm{sr}^{-1}$ buldum. Bu, EGRET verilerinden çıkarılan galaksi dışı arka planın **%2,02’si**. Samanyolu halesini, kütle değişimini, soğurmayı ve ikincil fotonları hesaba katmadım. Bu karşılaştırmadan tek başına Hawking ışıması tespiti ya da istatistiksel bir üst sınır çıkaramam. Benzetimlerden yalnızca doluluk sayısını alıyorum. `vqe` ve `sampled` sütunlarını aynı frekans aralığındaki analitik sonuçla (`shared`) karşılaştır.

**Veri kaynağı.** [Strong, Moskalenko ve Reimer (2004), Tablo 2](https://arxiv.org/pdf/astro-ph/0405441#page=4) içindeki ilk on satırı [egret.csv](egret.csv) dosyasına aktardım. İlk üç sütun enerji aralıklarını, $10^\circ<|b|<80^\circ$ için galaksi dışı arka plan kestirimini ve bağıl sistematik hatayı veriyor. Aynı gözlemlerin tüm gökyüzü için yapılan “Total” uyumunu da ekledim. Şiddet ve istatistiksel hatalara tablodaki $10^{-6}$ çarpanını uyguladım.

<a name="dört-hesabı-yeniden-çalıştırma"></a>

<a name="beş-hesabı-yeniden-çalıştırma"></a>

## Hesapları yeniden çalıştırma

Deponun ana klasöründe [Python 3.12 ortamını](../notebooks/README.tr.md) etkinleştirip aşağıdaki komutları Bash’te çalıştır. Defterler depodaki tabloları kullanıp seçili hesapları tekrarlar. Aşağıdaki komutlar 23 tabloyu ve ölçüm grafiğinin iki dildeki sürümlerini `results/` klasöründe yeniden üretir. `horizon_qft.py` içindeki `--flux` seçeneği [depodaki saçılma tablosunu](scattering.csv) okur. [Kurulum listesine](../notebooks/requirements.txt) Qiskit Aer 0.17.2’yi ekledim. Bu benzeticiyi kullanan `field_shots.py` girdilerini [depodaki Fourier sonuçlarından](horizon_flux.csv) alır. `sky.py` girdilerini depodaki `photon_barrier.csv`, `horizon_flux.csv`, `field_shots.csv` ve `egret.csv` dosyalarından okur. `egret.csv` yayımlanmış gözlem verilerini içerdiği için 23 çıktının dışında.

```bash
python -m pip install -r notebooks/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1
mkdir -p results
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
python further/hamiltonian.py --out results
python -m unittest discover -s further
python further/radius_audit.py --out results/radius_audit.csv
python further/optimizers.py --check
python further/optimizers.py --out results/optimizers.csv
python further/lanczos.py --max-q 16 --out results/lanczos.csv
python further/scattering.py --out results/scattering.csv
python further/hawking.py --input results/scattering.csv --out results/hawking.csv
python further/pair_vqe.py --input results/scattering.csv --out results/pair_vqe.csv
python further/modern.py --out results
python further/horizon_qft.py --out results/horizon_qft.csv \
    --readout results/horizon_counts.csv --flux results/horizon_flux.csv
python further/thermal_optimizers.py --out results/thermal_optimizers.csv
python further/squeezing.py --out results/squeezing.csv
python further/wave_packet.py --out results/wave_packet.csv
python further/field_shots.py --out results/field_shots.csv --counts results/field_counts.csv
python further/radius_shots.py --out results/radius_shots.csv
python further/radial_targets.py --out results/radial_targets.csv
python further/particle.py --out results/particle.csv
python further/photon_barrier.py --out results/photon_barrier.csv
python further/sky.py --mass-kg 2e12 --fraction 1e-7 --out results/sky.csv
python further/plot_measurements.py --input results/field_shots.csv --out results/
python -m jupyterlab notebooks/radius-study.tr.ipynb
```

`--check` seçeneği, kayıtlı optimizasyon sonuçlarındaki açıları, olasılıkları, sayımları ve enerjileri Qiskit ve Fourier matrisiyle denetler. Enerjileri ve artıkları buradaki tablolarla karşılaştırabilirsin. Komut sırasıyla ilk on tabloda başlık dışında 39, 100, 7, 216, 121, 13, 90, 30, 30 ve 9 satır var. Üç Fourier tablosunda 15, 10 ve 30 satır bulunuyor. Ardından 45 optimizasyon karşılaştırması, 90 sıkıştırma devresi ve 30 dalga paketi hesabı geliyor. Sonraki üç dosyada alan için 180 özet ve 4.320 sayım kaydı ile yarıçap taramasından 117 özet var. Beş hedefi karşılaştıran tabloda 3.003 satır var. Son üç tabloda 15 yarıçap, 532 foton frekansı ve gözlenen 10 enerji aralığı yer alıyor. Son basamaklar ve optimizasyonun izlediği yol platforma göre değişebilir.
