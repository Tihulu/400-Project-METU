# Çalıştırılmış Jupyter defterleri

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · Fizik yüksek lisans öğrencisi · [English](README.md) · [Ana sayfa](../README.tr.md)

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [41 çalışmanın tamamı](../walkthroughs/) · [Kurulum](../walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 493 kod hücresinin çıktıları kayıtlı. From a change of basis to a circuit için [notebook’u aç](../walkthroughs/notebooks/bases-to-device.ipynb) veya [Python kodunu incele](../walkthroughs/notebooks/bases-to-device.py).

**[Temel durum enerjisi hesabıyla başla](../study/Ground-State-Energy.tr.ipynb)** · [Kurulum](../study/README.tr.md#run) · [Makale (İngilizce PDF)](../study/paper/Ground-State-Energy.pdf)

## Kayıtlı sonuçlarıyla deneyler

1. **[Yarıçapı değiştir](../study/Ground-State-Energy.tr.ipynb).** Kinetik enerji matrisini kur, Pauli terimlerine ayır ve 39 yarıçap için simülasyon sonuçlarını kesin değerlerle karşılaştır.
2. **[Parçacığı iki duvar arasına yerleştir](../lab/walkthrough.tr.ipynb).** Duvarlar arasındaki öz uzaklık aynı kalırken yerlerini değiştir. [3–8 kübitlik defterde](../lab/extended.tr.ipynb) ızgarayı sıklaştırıp sonuçları [laboratuvarda](https://tihulu.github.io/400-Project-METU/lab/tr.html) incele.
3. **Deneyi değiştir.** [Alan modlarıyla](../2026/PHYS400-2026.tr.ipynb) iki küresel boşluğu ayırt etmeyi dene veya [Kerr geometrisinde](../2026/kerr/Kerr-VQE.tr.ipynb) parçacığın açısal momentumunu ters çevir.
4. **[İki kübitle Kerr titreşim modlarını aramak](../2026/ringdown/Ringdown.tr.ipynb).** Duvarları kaldır. Temel modu ve ilk üsttonu izle. Eşit ölçüm sayısıyla Pauli ve yardımcı kübit yöntemlerini karşılaştır. [Kurulum](../2026/ringdown/README.tr.md)

[Ölçülmüş kütlelerle yapılan hesapta](stellar.tr.ipynb) kabuk enerjilerini eV’ye çeviriyoruz. Ayrı bir hesapta altı kübitlik bir foton modunu inceliyoruz. [Etkileşimli sürümde](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) aynı ölçüm sonuçlarını kullanabilirsin.

| Nereden başlamalı? | Neler deneyebilirsin? |
|---|---|
| **[Gözlem bantları tayfın tepesini kapsıyor mu?](source-bands.tr.ipynb)** | 10 Güneş kütleli örneği V404 Cyg ve M87* dâhil beş gerçek sistemle karşılaştır. [Sgr A* verilerini incele](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=8.54419721439e36#source-bands) |
| **[Hangi yöntemi kullanırdım?](../lab/budget.tr.ipynb)** | Altı yöntemi karşılaştır, ızgara ve örnekleme hatalarını ayır ve [sonraki ölçümü planla](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan). |
| **[Uzaklığı iki katına çıkarırsam ne değişir?](../lab/modes.tr.ipynb)** | [10 M☉ ve 1 kpc ile başla](https://tihulu.github.io/400-Project-METU/lab/tr.html#diagnostics) · Gaia BH3 · M87* · OGLE · Qiskit Aer |
| **[Yarıçap 1’in altına inince](radius-study.tr.ipynb)** | Makalenin 12. denklemini kur. Enerjinin hangi kübit çiftinden geldiğini bul. Eski grafikleri ve altı optimizasyon yöntemini incele. VQE sonucuyla ayrı hesapladığım Hawking spektrumunu karşılaştır. |
| **[Bazlardan işlemciye](bases-to-device.tr.ipynb)** | Fourier matrisini ve Pauli katsayılarını hesapla. Ölçüm sayılarından enerjiyi bul. Tüm hesabı çevrimdışı çalıştırıp isteğe bağlı IBM kodunu incele. |
| **[Değişken kübit sayısıyla VQE](variable-width.tr.ipynb)** | 4, 5, 6, 7 ve 8 kübitli devreleri çalıştır. Sekiz kübit kullanan iki farklı Hamiltonyeni karşılaştır, dolanıklığı incele, kübit sayısını ve yarıçapı kendin seç. |
| **[VQE’den hangi enerjiyi bulmasını istedim?](radial-targets.tr.ipynb)** | $s_iK$, $2s_iK$, $A_iK$, $2A_iK$ ve $K/\psi_i^4$ için ayrı VQE hesaplarını çalıştır. 2022 grafiğini, 1.024 ölçümü ve düz uzay kontrolünü karşılaştır. |
| [Posterdeki örnek](VQE.tr.ipynb) | Dört kübitli çözümü adım adım türet. SLSQP ve SPSA yöntemlerini, 39 yarıçapı ve arşiv grafiklerindeki kesişmeyi incele. |
| **[Eylemden Hamiltonyene](hamiltonian.tr.ipynb)** | 5 ve 12. denklemleri ters metrikle karşılaştır. Dört kübitli radyal VQE örneğini dene. Özgün katsayıları okumak için deponun tamamını indir. |
| **[Hangi Hamiltonyen?](hamiltonian-check.tr.ipynb)** | Makalenin (5), (11) ve (12) numaralı denklemlerini karşılaştır. Eski döngüyü kütleyi sıfırlayarak sına. Parçacığın eyleminden başlayıp küresel kabukta ayrı bir özdeğer problemi çöz. |
| **[İkiye bölmek yeterli mi?](normalization.tr.ipynb)** | Eski Pauli katsayılarını ve döngüyü ayrı ayrı değiştir. Dört minimumu karşılaştır, düzeltilmiş Hamiltonyenle 39 bağımsız VQE hesabı yap. |
| **[Dört mod mu, on altı konum mu?](modes.tr.ipynb)** | Dört modlu matrisi benzetimde kur. Örneklemeye dayalı kuantum köşegenleştirmede tek bir eksik konumun enerjiyi nasıl değiştirdiğini incele. |
| **[Düşen elektronun enerjisi artar mı?](particle.tr.ipynb)** | Serbest düşen tek bir elektronla her yarıçapta durgun hazırlanan elektronları karşılaştır. Yerel enerjiyi ve sonsuzdaki gözlemciye göre enerjiyi hesapla. [Parçacığı ve uzaklığı değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#particle-lab) · [Hamiltonyenin Python kodu](../further/particle.py) |

**Denklemleri okurken.** Numaralar [Dhaulakhandi ve Behera’nın makalesinden](https://arxiv.org/pdf/2112.15508#page=2). $M$ kaynak kütlesi, $r$ yarıçap parametresi, $K$ dört kübitli kinetik enerji matrisi. 5. denklem enerjiyi tanımlıyor. 11’de içteki yarım çarpanlar kayboluyor. 12. denklem 11 ile aynı operatörü ölçüme uygun biçimde veriyor. 5 ile karşılaştırırken katsayıları yarıya indiriyorum.

$$
s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad K=\tfrac12(P_x^2+P_y^2+P_z^2).
$$

$$
H_5=sK,\qquad H_{11}=H_{12}=2sK.
$$

Dört kübit için $k_0=\lambda_{\min}(K)=\pi/16$. Burada $i$ seçilen taramanın başından itibaren adımları sayar.


### Grafikler nasıl okunur?

[2022 posteri](../Project%20poster%20400.pdf) · [Sunum](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Kuramsal açıklama](../docs/model.tr.md)

| Hesap | Operatör veya çıktı | Sayıyı nasıl buluyorum? |
|---|---|---|
| [Poster eğrisi](https://tihulu.github.io/400-Project-METU/reference.tr.html#model) | $E_i=s_i k_0$ | Seçilen ızgaranın en küçük özdeğeri. Dört kübitte 16 X işaret düzenini tek tek de deneyebilirim. |
| [Denklem 12, tek adım](https://tihulu.github.io/400-Project-METU/reference.tr.html#check) | $2s_i k_0$ | Özgün sekiz katsayıyla yalnızca o yarıçap için hesaplanan minimum. |
| [2022 döngüsü](https://tihulu.github.io/400-Project-METU/reference.tr.html#runs) | $2k_0\prod_{j=1}^i s_j$ | Birikimli matrisin kesin minimumu. Kırmızı noktalar kayıtlı grafiklerden okuduğum VQE tahminleri. |
| [Yalnızca katsayıları yarıya indir](https://tihulu.github.io/400-Project-METU/reference.tr.html#check) | $k_0\prod_{j=1}^i s_j$ | Bu kontrolde geçmiş çarpanları korudum. Kütle sıfırken bile her yeni adım enerjiyi yarıya indiriyor. |
| [K’yı bir kez çöz](../notebooks/VQE.tr.ipynb) | $s_i\langle K\rangle_{\theta_*}$ | Her yöntem K’yı bir kez en aza indiriyor. Tüm çarpanlar pozitif olduğu için 39 noktada aynı sonucu ölçekliyorum. |
| [39 bağımsız VQE hesabı](../notebooks/normalization.tr.ipynb) | $\langle s_i K\rangle_{\theta_i^*}$ | Her yarıçapta matrisi yeniden kurup SLSQP’yi aynı açılardan başlatıyorum. Her tahmini $s_i k_0$ ile karşılaştırıyorum. |

**Çalıştırma adları ne anlama geliyor?** Devre açılarını SLSQP ve SPSA seçiyor. Defterimdeki grafiklerde Aer, örneklemeli aşamanın etiketi. İkinci aşamada bulunan açılardan başlayıp ideal durum vektörünün beklenti değerleriyle yeniden optimizasyon yapıyorum. Her iki aşama da benzetim. Döngünün kesin minimumunu bunlardan bağımsız hesaplıyorum.

[Denklemler ve deneyler](https://tihulu.github.io/400-Project-METU/reference.tr.html#simulation-map) · [Sunumda aç](https://tihulu.github.io/400-Project-METU/reference.tr.html#presentation-equations) · [Tüm çıktılar](../docs/model.tr.md#simulation-map)

[Üç yarıçapta dene](https://tihulu.github.io/400-Project-METU/reference.tr.html#equations)

**İki eski Python betiği için** ayrıca [İngilizce bir uygulama defteri](../examples/phys400/two-scripts.ipynb) hazırladım. 2022’de kullandığım Pauli katsayılarını doğrudan dosyalardan okuyup yeni hesaplarla karşılaştırıyorum. [Eski sürümler ve çalıştırma komutları](../examples/phys400/).

## 16b · Hatanın ne kadarı son okumadan geliyor?

[Yıldız kütleli kara delikler](stellar.tr.ipynb) defterinin ardından [beş grafiği çalıştır](../lab/budget.tr.ipynb). Önce altı yöntemin son enerjilerini kontrol ediyorum. Sonra kabukta deneme uzayını değiştiriyorum. Altı kübitli ısıl durumda [eğitimi](https://tihulu.github.io/400-Project-METU/lab/tr.html#thermal-fit), [toplam ölçüm maliyetini](https://tihulu.github.io/400-Project-METU/lab/tr.html#readout-cost) ve [sabit açılarla okumayı](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan) ayrı ayrı inceleyebilirsin. $w=0{,}228$ için 1.024 ölçümü dene. Bir uyarılma görme olasılığı yüksek, ama ortalamanın bağıl RMSE değeri hâlâ yaklaşık %55. Defter CSV dosyalarını depodaki konumlarından okuyor.

## Uzaktaki gözlemciye kaç kuantum ulaşır?

2022’de bir deneme parçacığının modeldeki en düşük enerjisini hesaplamıştım. Hawking ışımasıyla ilgili deneylerde ise sabit Schwarzschild geometrisinde kütlesiz bir skaler alanı inceliyorum. Açısal frekansı $\omega$ olan tek bir mod için ortalama doluluk sayısını $\bar n$ ve eğrilik engelini aşma olasılığını $\Gamma_\ell$ bilmem gerekiyor. $G=c=\hbar=k_B=1$ birimlerinde yarı klasik kuram şu sonucu veriyor.

$$
\bar n(\omega)=\frac{1}{e^{8\pi M\omega}-1},\qquad
\frac{d^2N_{\ell m}}{dt\,d\omega}=\frac{\Gamma_\ell(\omega)}{2\pi}\,\bar n(\omega).
$$

Önce altı kübitli VQE hesabını aç. Burada sıcaklığı $T_H=1/(8\pi M)$ olarak veriyorum, geçiş olasılıklarını da tablodan okuyorum. Sonraki dört defterde bu iki girdinin nereden geldiğini ve devrede hangi adımların sonucu etkilediğini inceleyebilirsin.

| Deney | Neler deneyebilirsin? |
|---|---|
| **[VQE ile ısıl doluluk](hawking-vqe.tr.ipynb)** | Skaler alanın tek bir modunu hazırla. Doluluk sayısını ölçüp geçiş olasılığıyla birlikte akıyı hesapla. Yazmacı sekiz düzeyle sınırlamanın etkisini incele. |
| **[Isıl çarpan nereden geliyor?](horizon-qft.tr.ipynb)** | Dışarı giden bir ışını geriye doğru izle. Kuantum Fourier dönüşümüyle pozitif ve negatif frekansları ayır. Bulduğun ısıl oranı ikinci devredeki VQE hesabına aktar. |
| **[Hangi optimizasyon yöntemini seçerdim?](thermal-optimizers.tr.ipynb)** | Seri ve paralel Rotosolve, gradyan inişi ve SPSA için aynı sayıda eğitim ölçümü kullan. Hataları, bilinen açılarla doğrudan hazırladığın devrenin hatasıyla karşılaştır. |
| **[Vakumdan başlayınca](squeezing.tr.ipynb)** | İki boş moda sıkıştırma dönüşümü uygula. Doluluğu VQE sonucuyla karşılaştır. İki modda aynı sayıda kuantum ölçmenin dolanıklığı kanıtlamaya yetip yetmediğini sına. |
| **[Dalga paketinin ne kadarı engeli geçer?](wave-packet.tr.ipynb)** | Yayılımın bir adımını altı kübitli devrede sına. Tüm evrimi klasik hızlı Fourier dönüşümüyle hesapla. Geçiş olasılığını paketin frekans dağılımına göre ağırlıklandırılmış ortalamayla karşılaştır. |

## Uzaklığı iki katına çıkarırsam ne değişir?

**[10 M☉ ve 1 kpc ile başla](https://tihulu.github.io/400-Project-METU/lab/tr.html#diagnostics)** · [Çalıştırılmış defter](../lab/modes.tr.ipynb) · [Beş örnek](../lab/data/modes_sources.csv) · [384 Aer okuması](../lab/data/modes_counts.csv) · [Python](../lab/modes.py)

10 Güneş kütlesinde Hawking sıcaklığını 6,17 nK buldum. Fotonlar için spin-1 geçiş tablosunu kullandığımda birim frekans başına yayılan foton sayısı **737 Hz** civarında en yüksek değerini alıyor. Projeye aldığım ilk RAE-2 ölçümü 250 kHz’de, yani bu frekansın yaklaşık 339 katında. Kütleyi 100 Güneş kütlesine çıkardığımda tepe 73,7 Hz’e iniyor. Kütleyi artırdıkça ölçüm bandından uzaklaşıyorum.

Foton geçiş tablosundan plazma kesimine kadar frekansı takip et. Gaia BH3 ve M87* için yörünge ve görüntü ölçeklerini ölçümlerle karşılaştır. Altı kübitli durumu kur, bir Aer okumasını tekrarla ve OGLE sınırlarını kontrol et.

Depo kökünden Python 3.12 ile yeniden çalıştırabilirsin.

```bash
python -m pip install -r lab/requirements-extended.txt
python -m lab.modes --out fresh-modes
python -m unittest lab.test_modes
python -m jupyterlab lab/modes.tr.ipynb
```

## Gözlem bantları Hawking tayfının tepesinden ne kadar uzakta?

[10 Güneş kütleli örnekte](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) 736,7 Hz ile başla. [Kaynakları karşılaştıran defterde](source-bands.tr.ipynb) her sistemin ölçülen kütlesinden kendi tepe frekansını hesapla. V404 Cyg ile Cygnus X-1’i karşılaştır, Gaia BH3 için radyo ve X-ışını üst sınırlarını incele. Ardından Sgr A* ve M87* için benzer dalga boylarındaki sonuçlara bak. Sgr A* için seçtiğim 220 GHz, beklenen 1,715 mHz’lik tepe frekansının $1{,}28\times10^{14}$ katı.

[29 satırlık tabloda](../further/observatory/sources.csv) gözlem tarihlerini, birimleri, yayımlanan belirsizlikleri ve üst sınırları bulabilirsin. Farklı nicelikleri karşılaştırmadan önce [veri kılavuzuna](../further/observatory/README.md#source-bands) bak. Frekans oranını hesaplarken temsilî frekansı, ısıl bastırmayı incelerken varsa bandın alt sınırını kullandım. Hesap, kayıtlı spin-1 geçiş tablosuyla çalışıyor ve yeni devre ölçümü gerektirmiyor.

## Hawking ışımasını gama ışını verileriyle karşılaştırabilir miyiz?

**[Hawking fotonlarını hangi teleskopla arardım?](observatory.tr.ipynb)** · [Gözlemevini aç](https://tihulu.github.io/400-Project-METU/observatory/tr.html). Radyo örneğinde 1 pc uzaktaki tek bir kaynaktan başlıyorum. SPI, COMPTEL ve EGRET için Galaksi içindeki ve evrendeki kara delik topluluklarına geçiyorum. Altı kübitli devreyi Bose dağılımıyla sınayıp aynı kütlede OGLE’nin üç mikro merceklenme sınırını hesaplıyorum. Sayısal örnekler için depo kökünde `python further/observatory.py` çalıştırabilirsin.

**[Gökyüzü defterinde](sky.tr.ipynb)** skaler alandan fotonlara geçiyorum. İlksel kara deliklerin doğrudan yaydığı fotonların beklenen şiddetini [EGRET’in galaksi dışı gama ışını verilerindeki](../further/egret.csv) on enerji aralığında hesaplıyorum. [Kara delik kütlesini ve karanlık maddedeki payını değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#sky-lab). Modelin hangi aralıkta gözlenen arka plana yaklaştığını incele. Bu karşılaştırma tek başına Hawking ışımasının gözlendiğini göstermez.

## Sayımlardan ne öğrenebilirim?

**[Ölçüm defterinde](measurements.tr.ipynb)** devrelerin açılarını sonlu sayıda ölçümle belirliyorum. Bulduğum açılarda devreyi yeniden ölçüyorum. Dört kübitli devrede $X$ bazındaki sonuçlardan parçacığın enerjisini 39 yarıçapta kestiriyorum. Altı kübitli devrede skaler alanın tek bir modundaki kuantaları sayıyorum. $S$ ölçümde üç doluluk bitinin $n$ sayısını kaç kez verdiğine $c_n$ dersek ortalamayı şöyle buluyorum.

$$
\widehat n=\frac{1}{S}\sum_{n=0}^7 n\,c_n.
$$

[Grafikleri aç](https://tihulu.github.io/400-Project-METU/reference.tr.html#measurements). $M\omega=0{,}12$ için ayar başına ölçüm sayısını 256’dan 4.096’ya çıkar. Ardından %1 okuma hatasını aç. Dağılım ne kadar daralıyor, ortanca hangi değere yaklaşıyor? [Açıklamayı ve ham sayımları incele](../further/README.tr.md#measurements).

## Kendi sayımlarımı hesaplayıcıda nasıl kullanırım?

**[Qiskit defterinde](quantum-bridge.tr.ipynb)** iki devre kuruyorum. [Dört kübitli Gauss dalga paketinde](https://tihulu.github.io/400-Project-METU/reference.tr.html#packet-lab) fazı değiştirip ters kuantum Fourier dönüşümünden sonra momentum modunun işaretine bak. [Altı kübitli foton devresinde](https://tihulu.github.io/400-Project-METU/reference.tr.html#qsky-panel) en düşük basamaklı üç bit doluluğu veriyor. VQE eğitimini atlayıp açıları doğrudan $q=e^{-8\pi w}$ ile belirliyorum. Parçacığın enerjisini ve gökyüzü modelinin integralini klasik olarak hesaplıyorum.

1. [Deneyi seç](https://tihulu.github.io/400-Project-METU/reference.tr.html#quantum-bridge) ve `experiment.json` dosyasını deponun ana klasörüne indir.
2. [Betiği](../further/quantum_bridge.py) `python further/quantum_bridge.py experiment.json --out counts.json` komutuyla çalıştır. Qiskit’in `StatevectorSampler` benzetimi bilgisayarında çalışır.
3. Ayarları değiştirmeden aynı panelde `counts.json` dosyasını içe aktar. Karşılaştırmayı tekrarlamak için iki dosyayı da sakla.

Gerçek işlemci kullanmak istersen [IBM ortamını](#ibm) kur, hesabını bilgisayarına kaydet, kotanı ve ücretleri kontrol et. Komuta `--ibm BACKEND` ekleyip `BACKEND` yerine işlemcinin adını yaz. Siteye erişim bilgilerini girme.

## Deneyleri incele veya yeniden çalıştır

[Etkileşimli rehber](https://tihulu.github.io/400-Project-METU/reference.tr.html#guide) · [Kısa Python örneği](../web/vqe_example.py) · [Arşiv taramalarını karşılaştır](https://tihulu.github.io/400-Project-METU/reference.tr.html#runs)

Yirmi defterin de çıktıları kayıtlı. **Deneyler için `further/` klasörüyle birlikte deponun tamamını indir.** Yarıçap incelemesinde özgün defterdeki görselleri okuyup [beş hesaplama betiğini](../further/README.tr.md) içe aktarıyorum. Seçtiğim örnekleri defterde yeniden hesaplıyorum. Taramaların tamamını CSV dosyalarından okuyorum. 120 optimizasyonu, 13 farklı kübit sayısıyla yaptığım hesabı, 90 saçılma hesabını ve iki yeni ölçüm taramasını [bu komutlarla](../further/README.tr.md#beş-hesabı-yeniden-çalıştırma) tekrarlayabilirsin.

**[Bazlardan işlemciye](bases-to-device.tr.ipynb)** defterinde her kod hücresinden önce uyguladığı denklem var. 1–3. bölümlerde osilatör ve ayrık Fourier ızgarası, 4–6. bölümlerde Pauli ayrışımı ve kesin çözüm, 7–9. bölümlerde devre optimizasyonu ve ölçüm, 10. bölümde yarıçap taraması inceleniyor. 3. bölüme geçmeden önce [tarayıcıda bağıl fazı değiştir](https://tihulu.github.io/400-Project-METU/reference.tr.html#step-2).

Altı kübitli okuma deneyi için Qiskit Aer 0.17.2’yi [kurulum listesine](requirements.txt) ekledim. Depo kökünde etkinleştirilmiş bir Python 3.12 ortamında şu komutları çalıştır.

```bash
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/quantum-bridge.tr.ipynb
# veya
python -m jupyterlab notebooks/particle.tr.ipynb
# veya
python -m jupyterlab notebooks/stellar.tr.ipynb
python -m jupyterlab notebooks/source-bands.tr.ipynb

python -m jupyterlab notebooks/observatory.tr.ipynb
python -m jupyterlab notebooks/sky.tr.ipynb
# veya
python -m jupyterlab notebooks/radial-targets.tr.ipynb
# veya
python -m jupyterlab notebooks/measurements.tr.ipynb
# veya
python -m jupyterlab notebooks/hamiltonian-check.tr.ipynb
# veya
python -m jupyterlab notebooks/hamiltonian.tr.ipynb
# veya
python -m jupyterlab notebooks/radius-study.tr.ipynb
# veya
python -m jupyterlab notebooks/bases-to-device.tr.ipynb
# veya
python -m jupyterlab notebooks/hawking-vqe.tr.ipynb
# veya
python -m jupyterlab notebooks/modes.tr.ipynb
# veya tüm defterlerin bulunduğu klasörü aç
python -m jupyterlab notebooks/
```

JupyterLab’de **Kernel → Restart Kernel and Run All Cells** seçeneğini kullan. Kurulumdan sonra defterler birbirinden bağımsız olarak bilgisayarının işlemcisinde çalışır. Durum vektöründeki beklenen değer, sonlu sayıda ölçüm ve bir aygıt modeli için devre derleme, hesabın farklı aşamalarını sınar. Kayıtlı yeni sonuçlar yerel benzetimden elde edildi.

<a name="ibm" id="ibm"></a>

## İsteğe bağlı IBM ortamı

IBM Runtime bağımlılıkları için **ayrı** bir Python 3.12 ortamı oluştur. IBM Cloud SDK, varsayılan ortamdan farklı bir `python-dateutil` sürümü gerektiriyor. Depo kökünde yeni bir terminal açıp yalnızca [requirements-ibm.txt](requirements-ibm.txt) listesini kur.

```bash
python3.12 -m venv .venv-ibm
source .venv-ibm/bin/activate
python -m pip install -r notebooks/requirements-ibm.txt
python -m jupyterlab notebooks/bases-to-device.tr.ipynb
```

[Bazlardan işlemciye defterini](bases-to-device.tr.ipynb) ilk kez çalıştırırken `SEND_TO_QPU = False` kalsın. 9. bölümde, derlenmiş devredeki ölçüm bitlerinin sırası asimetrik bir durumla sınanıyor. Gerçek bir iş göndermek istersen [IBM erişimini](https://quantum.cloud.ibm.com/docs/en/guides/initialize-account) defter dışında yapılandır. Kotanı ve ücretleri kontrol ettikten sonra gönderimi etkinleştirip ilgili hücreyi **bir kez** çalıştır. Aynı oturumda ayrı sonuç hücresini çalıştır. Kaydetmeden önce seçeneği yeniden `False` yap. İşlemci adını, iş kimliğini, fiziksel kübit yerleşimini, toplam ölçüm sayısını ve sonuçların dağılımını sakla. Erişim bilgilerini deftere yazma.

## Kübit sayısı artınca ne değişiyor?

Yeni deneyde [yarıçap betiğindeki](../hawkingrad.py#L32-L63) ortak kübit kullanan tensör çarpımlarını koruyup Fourier ızgarasına $n=2^{q-2}$ nokta yerleştirdim. Elde edilen matrislerin satır sayısı $4n=2^q$. Bu, örneği daha fazla kübite genişletmenin olası yollarından biri. Hem ızgara hem de momentum terimlerinin kaç kübiti ortak kullandığı değişiyor.

| Mantıksal kübit $q$ | Izgara noktası $n$ | Sıfırdan farklı Pauli terimi | Kesin $E_0(K_q)$ | Ortadan ikiye ayırınca Schmidt rankı |
|---:|---:|---:|---:|---:|
| 4 | 4 | 8 | 0,196350 | 1 |
| 5 | 8 | 22 | 0,391338 | 2 |
| 6 | 16 | 64 | 0,784834 | 4 |
| 7 | 32 | 190 | 1,646325 | 4 |
| 8 | 64 | 568 | 3,285342 | 8 |

Dört kübitli temel durum, tek kübit durumlarının çarpımı olarak yazılabilir. Beş kübitli örnekte iki grup arasında dolanıklık var. Kübit sayısını sabit tuttuğumda yarıçap hâlâ tüm operatörü pozitif bir katsayıyla çarpıyor. Böylece aynı varyasyonel durumu bütün tarama boyunca kullanabiliyorum. Tablodaki enerjiler **yarıçap çarpanı uygulanmadan önceki** değerlerdir. Her satır farklı bir operatörü gösteriyor.

## Hangi sonuçlar arşivden geliyor?

- **[Osilatör](../workingcopyofharmonicosc.ipynb).** `Hmtrx2D` ile tanımlanan sistemin $16\times16=256$ baz durumu sekiz kübitle kodlanabilir. Kayıtlı spektrum `numpy.linalg.eig` ile hesaplanmış. VQE çağrıları dört Pauli çarpanlı tek boyutlu `Hp` operatörünü kullanıyor. Yeni defterdeki sekiz kübitli VQE hesabı ayrı bir deney.
- **[Yarıçap taraması](../hawkingradipytsim.ipynb).** Kayıtlı kod `aer_simulator` ve `statevector_simulator` çağrılarını içeriyor. 13. slaytta dört kübitli örnek, 14. slaytta Aer sonuçları yer alıyor.
- **Fiziksel donanım.** Bu kayıtlardan gerçek işlemcideki bir çalıştırmanın kaç kübit kullandığı belirlenemiyor. Cihaz ve sonuç kaydıyla eşleştirilmiş devreden mantıksal kübit sayısı, derlenmiş devrenin yerleşiminden de hangi fiziksel kübitlerin kullanıldığı okunabilir. Cihazın toplam kapasitesi tek başına bu bilgileri vermez.

[Proje özeti ve lisans kapsamı](../README.tr.md) · [AGPL-3.0-only](../LICENSE)
