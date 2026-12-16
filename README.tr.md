# Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry

[English](README.md) · **Türkçe** · Çağıl Benibol · ODTÜ Fizik · PHYS 400

**[Düzeltilmiş 2022 deneyini aç](https://tihulu.github.io/400-Project-METU/tr.html#corrected)** · [İngilizce makale (PDF)](2022/paper/Corrected-PHYS400.pdf) · [Defter](notebooks/normalization.tr.ipynb) · [Kodu çalıştır](2022/README.tr.md)

Belirli bir yarıçapta deneme parçacığının en düşük kinetik enerjisi nedir? İki yöntemle hesaplayınca farklı eğriler buldum. Nedenini görmek için kaynak kütlesini $M=5$ alıp sırayla $r=1$, $0{,}1$ ve $1$ seç. Eski döngüde $r=1$ için ikinci seferde farklı bir enerji çıkıyor. Düzeltilmiş hesapta her iki seferde de model biriminde **0,134281723** buluyoruz.

## 2022 deneyini 2026’da nasıl düzelttim?

1. **Referans matrisi kurdum.** Dört kübit 16 genliği temsil ediyor. Momentumun karesini veren $B_x$, $B_y$ ve $B_z$ operatörleri komşu kübit çiftlerine etki ediyor. Yan yana iki çift bir kübiti paylaşıyor. Toplamlarının yarısını $K=(B_x+B_y+B_z)/2$ olarak tanımladım.
2. **Pauli katsayılarını denetledim.** [2022’deki betiğimde](hawkingrad.py#L82-L89) etkin olan katsayılar $2K$ veriyordu. Sekiz katsayıyı da ikiye bölünce matris hesabında kullandığım $K$ operatörünü elde ettim.
3. **Her yarıçapı bağımsız hesapladım.** Her $r_i$ için $s_i=\frac12(1+M/(2r_i))^{1/4}$ çarpanını hesaplayıp değişmeyen $K$ matrisine uyguladım. Böylece $H_i=s_iK$ oldu. Eski döngü önceki tüm yarıçapların çarpanlarını da taşıyordu.
4. **İki çözümü karşılaştırdım.** Her matrisi köşegenleştirdim. Bağımsız bir hesapta, varyasyonel kuantum özdeğer çözücüsüyle (VQE) devrenin enerjisini en aza indirdim. [39 gürültüsüz simülasyonda](further/PHYS400-39-radius.csv) en büyük mutlak fark $4{,}59\times10^{-13}$ oldu.

Böylece aynı sonlu matris için iki çözümün uyuştuğunu görüyoruz. Dördüncü dereceden kök, modelin bir varsayımı. Işımayı öngörmek için ayrıca bir alan hesabı gerekiyor. [Düzeltmeleri ayrı ayrı dene](https://tihulu.github.io/400-Project-METU/tr.html#normalization) · [Özgün poster ve sunum](#2022-arşivi)

## Bağlantılı çalışmalar

[Etkileşimli çalışma rehberi](https://tihulu.github.io/400-Project-METU/tr.html#studies) · [PDF’leri sitede oku](https://tihulu.github.io/400-Project-METU/tr.html#papers) · [Kurulum](#sonuçları-yeniden-üret)

| Deney | Ne değişiyor? | Kaynaklar |
|---|---|---|
| [Küresel kabukta parçacık](https://tihulu.github.io/400-Project-METU/lab/tr.html) | İki duvarı aralarındaki öz uzaklığı koruyarak kaydır. Dört kübit enerji farkını ayırt edebiliyor mu? | [Rapor](lab/report.tr.pdf) · [Defter](lab/walkthrough.tr.ipynb) · [Kod](lab/README.tr.md) |
| [Eğri uzayda dalgalar](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr) | Parçacığın yerine bir alan koy. Frekans oranları eşleşen iki geometriyi hangi dalga ayırt ediyor? | [Makale](2026/paper/Matched-Cavities.pdf) · [Defter](2026/PHYS400-2026.tr.ipynb) · [Veriler](2026/README.tr.md) |
| [Kerr geometrisi](https://tihulu.github.io/400-Project-METU/2026/tr.html) | Dönen bir kara deliğin yakınında parçacığın açısal momentumunu ters çevir. Enerji nasıl değişiyor? | [Makale](2026/kerr/paper/Kerr-VQE.pdf) · [Defter](2026/kerr/Kerr-VQE.tr.ipynb) · [Veriler](2026/kerr/README.tr.md) |
| [Optimizasyon](https://tihulu.github.io/400-Project-METU/lab/tr.html#optimizer-lab) | Altı yöntemi aynı başlangıçlardan ve aynı hesap bütçesiyle karşılaştır. | [Defter](lab/budget.tr.ipynb) · [Ölçüm planı](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan) |
| [Hawking ışıması](https://tihulu.github.io/400-Project-METU/tr.html#thermal-vqe) | Isıl modun ortalama doluluğunu hesapla ve eğrilik engelinden geçişi hesaba kat. | [Defter](notebooks/hawking-vqe.tr.ipynb) · [Denklemler](further/README.tr.md#hawking-studies) |
| [Gözlenen kütleden tahmine](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) | Aynı kütleyle parçacık enerjisini ve foton tayfının tepesini ayrı ayrı hesapla. | [Defter](notebooks/stellar.tr.ipynb) · [Hesaplar](further/stellar.md) |
| [Hawking Gözlemevi](https://tihulu.github.io/400-Project-METU/observatory/tr.html#source-bands) | Beş sistemin gözlem bantlarını kuramsal tepe frekanslarıyla karşılaştır. | [Defter](notebooks/source-bands.tr.ipynb) · [29 ölçüm ve üst sınır](further/observatory/sources.csv) |

Örnek olarak [Sgr A* gözlemlerini öngörülen tepeyle karşılaştır](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=8.54419721439e36#source-bands). Akı ölçümleri ve üst sınırlar gözlenen kaynaklar hakkında bilgi veriyor. Bu veriler Hawking ışımasının saptandığını göstermiyor.

## Proje rehberi ve önceki hesaplar

*Schwarzschild geometrisinden esinlenen bir modelde deneme parçacığının temel durum enerjisinin varyasyonel kuantum yöntemiyle kestirimi*

2022’de bu PHYS 400 bitirme projesiyle Orta Doğu Teknik Üniversitesi Fizik Bölümünden mezun oldum. Şimdi [Köln Üniversitesi Fizik Bölümünde](https://physik.uni-koeln.de/en/) yüksek lisans yapıyorum. İlk çalışmada bir deneme parçacığının enerjisini hesaplamıştım. O zamandan beri projeye küresel kabuk modelini, Hawking ışıması deneylerini ve gözlemsel karşılaştırmaları ekledim.

[Ana sayfa](https://tihulu.github.io/400-Project-METU/tr.html) · [50 slaytlık sunum](https://tihulu.github.io/400-Project-METU/tr.html#presentation) · [Denklemler](https://tihulu.github.io/400-Project-METU/tr.html#equations) · [Hangi benzetim?](#simulation-map) · [Beş hedef](#radial-targets) · [2022 sonuçları](https://tihulu.github.io/400-Project-METU/tr.html#runs) · [VQE ölçümleri](https://tihulu.github.io/400-Project-METU/tr.html#measurements)

**2022 bitirme projesi** · ODTÜ Fizik Bölümü · PHYS 400  
Bitirme projesi danışmanım · Dr. Osman Barış Malcıoğlu

**Yarıçapı değiştirdiğimde bir deneme parçacığının en düşük kinetik enerjisi nasıl değişir?** Fizik 400 projemde bu soruyu Schwarzschild geometrisinden esinlenen sonlu bir modelle ele aldım. Kara deliğin kütlesini kod birimlerinde $M=5$ aldım. Seçtiğim 39 yarıçapta aynı enerjiyi iki yoldan bulmaya çalıştım. NumPy ile matrisi köşegenleştirdim. Qiskit’te ise varyasyonel kuantum özdeğer çözücüsüyle (VQE) devrenin ortalama enerjisini en aza indirdim.

Posterdeki dört kübit, on altı genlikli bir kuantum durumunu temsil ediyor. Her çalıştırmadan önce yarıçapı ben veriyorum. Grafikteki her nokta ayrı bir statik hesap. Düşey eksende gösterdiğim enerji bu şekilde modellediğim parçacığa ait. İki eğri uyuşmayınca denklemlere ve koduma geri döndüm.

[İki örneği birlikte çalıştırdığım defterde](examples/phys400/two-scripts.ipynb) osilatör hesabı ile yarıçap taramasını yan yana görebilirsin. [Betikleri çalıştırabilir](examples/phys400/README.md), [Hamiltonyeni eylemden türetebilir](notebooks/hamiltonian.tr.ipynb) ya da [konum bazından ölçüme kadar devreyi kurabilirsin](notebooks/bases-to-device.tr.ipynb).

> [!WARNING]
> Eski betikleri karşılaştırma için sakladım. [hawkingrad.py](hawkingrad.py#L75-L89) içinde devreye referans operatörünün iki katını vermişim. Üstelik [her yarıçapın çarpanı bir sonraki adıma taşınıyor](hawkingrad.py#L115-L121). [runhamiltonian.py](runhamiltonian.py) içinde ise osilatörün Pauli izlerini doğrudan kullanmışım. İzleri $2^4=16$ ile bölünce minimum $8$’den $1/2$’ye iniyor. Yeni deneyler için [düzeltilmiş yarıçap taramasını](examples/phys400/hawkingrad.py) ve [osilatör örneğini](examples/phys400/runhamiltonian.py) kullan.

Çıkış noktam [Hawking ışıması üzerine bir makaleydi](https://arxiv.org/abs/2112.15508). [Sunumumun üçüncü slaytında](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) bilgi kaybı sorusunu da gündeme getirmiştim. 2022’de enerji ile yarıçap arasındaki ilişkiyi incelemekle yetindim. [Skaler alanın ışıma spektrumunu](https://tihulu.github.io/400-Project-METU/tr.html#hawking) daha sonra, ısıl dağılım ve geçiş olasılıklarıyla ayrı bir hesap olarak ekledim.

Örneğin $M=5$ ve $r=1$ için posterdeki modelde **0,134282** buluyorum. Bu sayı model biriminde. Temel durumda üç momentum karesinin katkısı sırasıyla $0,\pi/8,0$. Ortadaki terim iki komşusuyla da kübit paylaştığı için onlar sıfırken kendisi sıfıra inemiyor. [Dört işareti değiştirerek deneyebilirsin.](https://tihulu.github.io/400-Project-METU/tr.html#paper) Üç eksene ayrı yazmaçlar verince minimum sıfıra düşüyor. Kodlama seçiminin fiziksel yorumu nasıl etkilediğini en iyi bu örnekte görebiliyorum.

**İlgili deneyler.** [Elektronu sabit tutup sonra serbest bırak](https://tihulu.github.io/400-Project-METU/tr.html#particle-lab). Aynı yarıçapta farklı enerjiler bulacaksın. Ardından kara deliğin kütlesini [EGRET karşılaştırmasına aktar](https://tihulu.github.io/400-Project-METU/tr.html#sky-lab). Yıldız kütlesinden ilksel kara deliklere geçince hangi fotonlar gözlem bandına giriyor? [Seçtiğin devreyi Qiskit ile çalıştır](#kuantum-işlemcisinde-ne-çalıştırabilirim).

## Makaleden ne aldım, ben ne yaptım?

| Dhaulakhandi ve Behera (2021) | Benim 2022’deki çalışmam |
| --- | --- |
| [5–12. denklemlerde](https://arxiv.org/pdf/2112.15508#page=2) model, Fourier ızgarası ve Pauli gösterimi veriliyor. | Matrisi NumPy ile kurdum. Pauli terimlerini Qiskit’e verdim. İki gösterim arasındaki iki kat fark makalenin kendi denklemlerinde de var. |
| Yazarlar SPSA ile üç deneme devresini karşılaştırıp kütleyi ve uzaklığı değiştirdiler. | Önce cevabını bildiğim harmonik osilatörle başladım. Sonra $M=5$ alıp yarıçapı tararken SLSQP ve SPSA’yı karşılaştırdım. |
| [V. bölümde](https://arxiv.org/pdf/2112.15508#page=4) enerjiye uydurulan eğriler ve bilinen kütle bağıntıları kullanılarak sıcaklık ve güç grafikleri çiziliyor. | Ben enerjinin yarıçapla nasıl değiştiğini inceledim ve bir taramaya eğri uydurdum. Dördüncü dereceden kök bağıntısını doğrudan operatörden de kontrol edebiliyorum. |

V. bölümde yazarlar ilk eğriyi sabit $r$, ikincisini sabit $M$ için uyduruyor. İki uyumun katsayılarını ayrı harflerle gösterdim. Enerjiden kütleye dönebilmek için yarıçapı ve uyum katsayılarını bilmek gerekiyor. Doğal birimlerde sıcaklık ve güç bağıntılarını ayrıca kullanıyoruz.

$$
\begin{aligned}
E(M)&=a(b+cM)^{1/4}, & E(r)&=A(B+C/r)^{1/4},\\
M&=\frac{(E/a)^4-b}{c}, & T_H&=\frac{1}{8\pi M},\quad P\propto M^{-2}.
\end{aligned}
$$

Işımayı neden ayrı hesapladığımı küçük bir örnekle anlatabilirim. $(M,r)$ için $(5,5)$ ve $(10,10)$ seçersem $M/r$ değişmiyor. İki durumda da **aynı matrisi** ve aynı minimumu, 0,108648’i buluyorum. Oysa doğal birimlerde sonsuzdaki Hawking sıcaklığı $T_H=1/(8\pi M)$ olduğundan yarıya iniyor. Spektrumu bulmak için ek fiziksel bilgiye ihtiyacım var. [Denklemler, varsayımlar ve kaynaklar](further/sources.tr.md)

<a id="simulation-map"></a>

## Hangi hesap hangi denklemi kullanıyor?

Denklem numaralarını [Dhaulakhandi ve Behera’dan](https://arxiv.org/pdf/2112.15508#page=2) aldım. 5. denklem modelin kinetik enerjisini tanımlıyor. 12. denklem, **11’de yazılan matrisi** hangi Pauli ölçümleriyle elde edebileceğimi gösteriyor. Her iki matrisi de köşegenleştirebilir veya VQE ile çözebilirim. Çözücüleri karşılaştırırken normalizasyonu aynı tutuyorum.

| Denklem | Görevi | Hesapta kullandığım ifade |
|---|---|---|
| 1–4 | Geometriyi tanımla, iki yarıçapı ilişkilendir | $R=\rho(1+M/(2\rho))^2$ alan yarıçapını izotropik yarıçapa bağlar. $G=c=1$ aldım. |
| 5 | Seçilen yarıçapta kinetik enerjiyi tanımla | $H_5=s\sum_a P_a^2/2$, $s=\tfrac12(1+M/(2r))^{1/4}$ |
| 6–10 | Sonlu konum ve momentum matrislerini kur | $Q_{jj}=\sqrt{\pi/(2N)}(j-N/2)$, $P=F^\dagger QF$, $B=P^2$ |
| 11 | B’yi üç komşu kübit çiftine yerleştir | $H_{11}=s(B_x+B_y+B_z)=2sK$ |
| 12 | Bu matrisi ölçülebilir Pauli dizgelerine aç | $H_{12}=\sum_W c_W W=H_{11}$, $c_W=\mathrm{Tr}(W H_{11})/16$ |
| 13–14 | Normalize edilmiş deneme durumunun kesin ortalama enerjisine alt sınır koy | $\langle H\rangle_\theta=\sum_n p_n E_n\ge E_0(H)$, $\sum_n p_n=1$ |
| 15–16 | Makaledeki deneme durumlarını hazırla | Makalede $U_3$ ve CNOT tanımlanıyor. Arşivdeki yarıçap defterimde $R_y$ ve CZ kullandım. |

İçteki ½ çarpanları 5’ten 11’e geçerken kayboluyor. 12’deki Pauli açılımı 11’in spektrumunu koruyor. Dört kübitli ızgaramda $K=(B_x+B_y+B_z)/2$ ve $k_0=\lambda_{\min}(K)=\pi/16$. Poster için $H_5^{(d)}=H_{12}/2=sK$ kullanıyorum.

[Beş hedefi karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#check) · [9. slaytı aç](https://tihulu.github.io/400-Project-METU/tr.html#presentation-equations) · [Kapılar dahil tüm denklemler](https://tihulu.github.io/400-Project-METU/tr.html#equations)

2022 grafiklerinde mavi eğri $s_i k_0$ matris referansı. Kırmızı VQE noktalarını üreten döngüde operatörün minimumu $2k_0\prod_{j=1}^i s_j$ idi. [Poster defterimde](notebooks/VQE.tr.ipynb) her yöntemle $K$’yı bir kez çözüp sonucu ölçekliyorum. [Bağımsız kontrolde](notebooks/normalization.tr.ipynb) VQE’yi her yarıçapta yeniden başlatıyorum. Isıl deneylerde mod doluluğunu ve akıyı ayrıca hesaplıyorum.

[Kod ve çıktılarıyla deney rehberi](docs/model.tr.md#simulation-map)

## İki hesapta aynı Hamiltonyeni mi kullandım?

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

$M=5$, $r=1$ örneğinde $K$’nin minimumu $\pi/16$. Bunu $s$ ile çarpınca $H_5$ için **0,13428172** buluyorum. $H_{11}$ ve $H_{12}$ için sonuç **0,26856345**. [Üç yarıçapta dene](https://tihulu.github.io/400-Project-METU/tr.html#equations)

- **Makale.** Momentumları, kübit yerleşimini ve enerji birimini aynı tuttuğumda [(5)’teki](https://arxiv.org/pdf/2112.15508#page=2) iç ½ çarpanları [(11)’e](https://arxiv.org/pdf/2112.15508#page=3) geçerken kayboluyor. (12), (11)’in doğru Pauli açılımı. [Kodda kullandığım sekiz katsayının](hawkingrad.py#L82-L89) her biri $K$’dakinin iki katı. Temel durum korunuyor ama bütün enerjiler iki katına çıkıyor. Posteri yeniden üretirken (5)’i esas aldım. Yazarların hangi ölçeği amaçladığı denklemlerden kesin olarak anlaşılmıyor.
- **Benim kodum.** [`Hp = Hmtrxcm`](hawkingrad.py#L115-L121) satırı bir önceki matrisi sonraki adıma taşıyor. [Kütleyi sıfırlayıp dene.](https://tihulu.github.io/400-Project-METU/tr.html#check) Her yarıçapta aynı matrisi elde etmem gerekirken, doğrudan köşegenleştirmeyle bile enerji her adımda yarıya iniyor.
- **Fiziksel yorum.** $\gamma_{ij}=\psi^4\delta_{ij}$ ise tersinde $\psi^{-4}$ var. Yalnızca tersini alarak (5)’teki $\psi^{1/4}$ çarpanına ulaşamıyorum. Parçacık yorumu kinetik terimleri anlamlandırıyor. Dinamiği türetmek için hangi zamanı ve hangi eylemi kullandığımı da belirtmem gerekiyor.

[Denklemleri sına ve küresel kabuk deneyini çalıştır](notebooks/hamiltonian-check.tr.ipynb) · [Parçacık eyleminden Hamiltonyene](docs/model.tr.md#particle-action) · [Makaleyi kodumla karşılaştır](further/sources.tr.md#normalization)

### Pauli katsayılarını ikiye bölmek yeterli mi?

$M=5$ ve dört kübitle taramaya $r=0{,}1$ noktasından başladım. Sekiz katsayıyı yarıya indirince ilk noktada doğru enerjiyi buldum. İkinci noktada eğriler yeniden ayrıldı. Nedenini görmek için katsayıları ve döngüyü ayrı ayrı değiştirdim.

[Özgün kodda](hawkingrad.py#L59-L89) `Ppos2 = np.matmul(Ppos,Ppos)`, yani $B=P^2$. `HmtrxP` zaten $K=(B_x+B_y+B_z)/2$ değerini taşıyor. Bu yüzden yalnızca $2K$ veren etkin Pauli toplamını bir kez ikiye böldüm. $s_i$ içindeki dış çarpanı korudum. [Dosyanın sonunda](hawkingrad.py#L175-L184) katsayıların yarıya indirilmiş hâli de var. Bu satırlar üç tırnak arasında kaldığı için `Hp`’ye atanmıyordu.

$$
H_i=s_i\frac{H_p^{\rm eski}}{2}=s_iK,\qquad
s_i=\frac12\left(1+\frac{5}{2r_i}\right)^{1/4}.
$$

| Operatörün kesin minimumu | $r=0{,}1$ | $r=0{,}2$ | $r=1$ |
|---|---:|---:|---:|
| Eski döngü | 0,44337707 | 0,42493908 | 0,04463915 |
| Yalnızca katsayıları ikiye bölünce | 0,22168853 | 0,21246954 | 0,02231957 |
| Yalnızca her adımda baştan kurunca | 0,44337707 | 0,37636856 | 0,26856345 |
| **İki düzeltme birlikte** | **0,22168853** | **0,18818428** | **0,13428172** |

Tablodaki değerleri dört operatörü köşegenleştirerek buldum. [2022’deki çalıştırmalar](https://tihulu.github.io/400-Project-METU/tr.html#runs) arşivde duruyor. Eski döngüde $s_i$ yerine $\prod_{j=1}^i s_j$ kalıyor. Katsayıları ikiye bölmek eğriyi her noktada yarıya indiriyor. Önceki yarıçapların etkisini kaldırmak için de her adımda sabit operatörden başlıyorum.

```python
Hp_fixed = 0.5 * Hp_old
for r in RADII:
    H_r = float(scale(r)) * Hp_fixed
```

Son satırdaki Hamiltonyenle **39 bağımsız VQE hesabı** yaptım. Her seferinde SLSQP’yi aynı açılardan başlattım. Gürültüsüz Qiskit durum vektörüyle toplam 25.761 enerji değerlendirmesinde, 39 sonucun doğrudan matris çözümünden en büyük mutlak sapması $4{,}59\times10^{-13}$ oldu.

[39 yarıçapı karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#normalization) · [Sunumda 19 ve 20. slaytlar](https://tihulu.github.io/400-Project-METU/tr.html#presentation-normalization) · [Çalıştırılmış defter](notebooks/normalization.tr.ipynb) · [Python](further/hawkingrad_fixed.py) · [CSV](further/PHYS400-39-radius.csv) · [Tek dosyalık rapor](https://tihulu.github.io/400-Project-METU/PHYS400-Rapor.html)

<a id="radial-targets"></a>

## VQE’den hangi enerjiyi bulmasını istedim?

[M ve r’yi değiştir](https://tihulu.github.io/400-Project-METU/tr.html#check) · [Etkileşimli slayt](https://tihulu.github.io/400-Project-METU/tr.html#presentation-targets) · [Düz uzay kontrolü](https://tihulu.github.io/400-Project-METU/tr.html#presentation-flat) · [Çalıştırılmış defter](notebooks/radial-targets.tr.ipynb) · [Python](further/radial_targets.py) · [Sayımlar ve açılar](further/radial_targets.csv)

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

![M = 5 için kesin eğriler, VQE sonuçları ve 2022 görselinden okunan noktalar](further/radial-targets.tr.png)

“Old 2022 code” satırında o zamanki döngümün ürettiği matrisi kullandım. İki VQE sütunu da yeni Qiskit benzetimlerinden geliyor. Kırmızı çarpıları 2022’deki SLSQP durum vektörü grafiğinden okuyabildiğim noktalara koydum. Örneğin $r=1$ için görüntüden yaklaşık 0,0445 okuyorum. Son satırda ise fiziksel soruyu değiştiriyorum. $r=\rho$ ve $m=1$ alıp koordinat momentumlarını sabit tutunca ters uzay metriği $\gamma^{ab}=\psi^{-4}\delta^{ab}$ bana [karesel kinetik terimi](further/hamiltonian.tr.md) veriyor. Her hesapta metriği o yarıçapta sabitliyorum. Bu eğri uzay kesitindeki deneme parçacığına ait. Işıma spektrumu için ayrıca alan hesabı gerekiyor.

**Neden $M=0$ denedim?** Kaynağı kaldırınca her yerde $\psi=1$ oluyor. Izgara ve $k_0$ sabit kalıyor. Yalnızca birikimli çarpım adım sayısına bağlı. Taramayı tersine çevirince düşüşün yön değiştirdiğini görebilirsin.

$$
s_i=\frac12,\quad A_i=2^{-i},\quad E_5=\frac{\pi}{32},\quad
E_{12}=E_\Sigma=\frac{\pi}{16},\quad E_i^{\rm old}=2E_i^{\rm half}=\frac{\pi}{8}2^{-i}.
$$

Her hedef için [Rotosolve](https://arxiv.org/abs/1905.09692) ile biri kesin ortalamalarla, diğeri örneklemeyle iki ayrı optimizasyon yaptım. Tüm terimler X bazında köşegen olduğundan temel duruma dört bağımsız dönmeyle ulaşabiliyorum. Eğitimde 12 ayar, son okumada ayrı bir ayar kullandım. Örneklemeli hesapta her ayarda 1.024 ölçüm aldım. Her hücrede tek bir çalıştırma var. Düzeltilmiş hedef için sonuçların ne kadar dağıldığını [tekrarlı ölçümlerde](https://tihulu.github.io/400-Project-METU/tr.html#measurements) gösteriyorum.

## Yarıçap 1’in altına inince eğriler neden ayrıldı?

[Postere](Project%20poster%20400.pdf) koyduğum iki grafik aşağıda. Mavi eğri matrisin en küçük özdeğerini, kırmızı noktalar VQE ile bulduğum tahmini gösteriyor. İki grafiğin düşey eksenlerinde farklı ölçekler kullandım.

| SLSQP · Aer | SPSA · Aer |
| :---: | :---: |
| ![SLSQP eğrisinde 0,2 yarıçapında yaklaşık 1,84’e ulaşan tepe](reproduction/reference/archive-slsqp.png) | ![Farklı düşey ölçekte SPSA sonuçları](reproduction/reference/archive-spsa.png) |

[Eski grafiklerde bir nokta seç](https://tihulu.github.io/400-Project-METU/tr.html#runs) · [Hesabı Jupyter’de tekrarla](notebooks/radius-study.tr.ipynb)

<a name="2022-grafiklerini-okumak"></a>

## 0,2’de ne oldu?

[Eski defterime](hawkingradipytsim.ipynb) dönüp döngüyü adım adım izleyince iki hesapta farklı Hamiltonyenler kullandığımı gördüm.

| $M=5$ ve $r=0{,}2$ için, taramaya 0,1’den başlarsam | Model birimlerinde enerji |
| --- | ---: |
| Her adımda baştan kurduğum matrisin minimumu, mavi eğri | 0,188184 |
| [Koda yazdığım Pauli katsayılarıyla](hawkingrad.py#L82-L89) elde edilen minimum | 0,376369 |
| [Döngüde](hawkingrad.py#L115-L121) önceki çarpanı da taşıyınca elde edilen minimum | 0,424939 |
| Grafikten okuduğum kırmızı SLSQP noktası, Aer | ≈ 1,84 |
| Durum vektörüyle yeniden optimizasyon yaptığım grafikteki nokta | ≈ 0,427 |

Başlangıçta Pauli katsayılarını referansın iki katı almışım. Sonraki her adımda yeni çarpanı bir önceki adımın operatörüne uygulamışım. Bu yüzden **taramaya nereden başladığım** bile sonucu değiştiriyor. Örneğin $r=1$’de döngünün minimumu, 0,1’den gelirsem 0,044639, doğrudan 1’den başlarsam 0,268563. Mavi eğride her ikisi için de 0,134282 buluyorum.

Yine de 0,2’deki kırmızı nokta kendi minimumunun 4,33 katı. Bunu araştırmak için yeni bir denemede örnekleme sırasında kullanılan rastgele sayıları sabit tuttum. SLSQP’nin eğimi hesaplamak için açılarda yaptığı küçük değişiklikler 16 açının hiçbirinde ölçüm sayılarını değiştirmedi. Algoritma 17 enerji hesabından sonra 1,837’de durdu. Aynı tahmini döngüdeki çarpanlarla ölçekleyince ilk dokuz noktanın sekiziyle uyuştu. İlk nokta tutmadı. Elimde altı grafik var, özgün çalıştırmanın ara adımları yok. [Görsellerden ne kadarını çıkarabildiğimi](further/README.tr.md) ayrıca yazdım.

<a name="model-ne-öngörüyor"></a>

## Peki ufka yaklaşıyor muydum?

Kodda $r$’yi dışarıdan veriyorum. Yarıçap, sabit bir matrisi çarpan tek bir sayının içinde geçiyor. [Posterde kullandığım modele](https://arxiv.org/pdf/2112.15508#page=2) göre $G=1$ aldığımda dört kübitli örnekte

$$
H(r,M)=s(r,M)K,\qquad s(r,M)=\frac12\left(1+\frac{M}{2r}\right)^{1/4},
\qquad E_0(r,M)=s(r,M)\frac{\pi}{16}.
$$

Dördüncü dereceden kök bu modelin bir varsayımı. Sunumda beş Güneş kütlesinden söz etmiştim. Kodda bu dönüşümü yapmadan model birimlerinde $M=5$ almışım. $r$ azaldıkça enerji düzgün biçimde artıyor. Küçük $r$ limitinde artış $r^{-1/4}$ ile orantılı. Özvektörler değişmiyor. 1’de özel bir eşik yok.

Bir de hangi yarıçaptan söz ettiğimiz var. $r$’yi izotropik koordinat $\rho$ olarak yorumlarsam kürenin alanı $4\pi R^2$ oluyor. Burada

$$
R=\rho\left(1+\frac{M}{2\rho}\right)^2.
$$

$M=5$ için [iki dal](https://arxiv.org/pdf/gr-qc/9608050#page=4) $\rho=2{,}5$ ve $R=10$’da birleşiyor. **1’den 0,2’ye indiğimde alan yarıçapı 12,25’ten 36,45’e çıkıyor.** Yani bu dalda boğazdan uzaklaşıyorum. [Kütleyi değiştirip deneyebilirsin.](https://tihulu.github.io/400-Project-METU/tr.html#model)

Sunumun özetinde dalga fonksiyonunun olay ufkunda sıfırlandığını yazmıştım. [Atıf verdiğim çalışmada](https://arxiv.org/abs/1110.6204) belirli koşullarda $r=0$ için bir sıfırdan söz ediliyor. Buradaki izotropik kesitte $\rho\to0^+$ iken öteki uçta $R\to\infty$ oluyor. Eğrilik tekilliği $R=0$ bu koordinatların dışında. Benim enerji taramamda içeri düşen bir durumun ya da yayılan ışınımın zaman içindeki gelişimini izlemiyorum. Bu sonuçlardan bilginin kaybolduğu ya da kuantum mekaniğinin geçerliliğini yitirdiği sonucunu çıkaramam. [Düzeltmeleri sunumdaki ve posterdeki kaynaklarla birlikte](further/sources.tr.md) derledim.

<a name="jupyter-ile-adım-adım-hesap"></a>

## Parçacığı kübitlere nasıl kodladım?

Konum bazındaki genlikleri Fourier dönüşümüyle momentum bazına taşıyorum. Köşegen $D$ matrisini uygulayıp geri dönüyorum. $B=P_d^2$ ve $I=I_2$ dersem [kodda kurduğum operatörü](hawkingrad.py#L22-L80) şöyle yazabilirim.

$$
F_{jk}=\tfrac12 e^{2\pi i jk/4},\quad D_{jj}=\sqrt{\pi/8}(j-2),\quad P_d=F^\dagger D F,\quad j,k=0,\ldots,3.
$$

$$
K=\tfrac12(B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B).
$$

Her $B$ **iki kübite** etki ediyor. Komşu çiftler birer kübiti paylaşıyor. Dörder noktalı üç bağımsız eksene ayrı yazmaçlar verirsem altı kübit gerekiyor. Bu kez üç momentum da aynı anda sıfır olabiliyor ve en düşük enerji sıfıra iniyor. Posterde bulduğum sıfırdan büyük alt sınır, problemi nasıl kodladığıma bağlı.

Bir $P$ Pauli dizisinin katsayısı $c_P=2^{-q}\operatorname{Tr}(PK)$. Dört kübit için [geriye kalan sekiz terimde](reproduction/reference/pauli.csv) yalnızca $I$ ve $X$ var. Olası 16 işaret dizisini elle bile kontrol edebilirim. En düşük enerjiyi veren $\lvert{+}{-}{+}{-}\rangle$ durumuna Hadamard kapılarını uygulayıp ölçersem Qiskit sırasıyla `0101` okurum. Bu sonuçla devreyi optimizasyona gerek kalmadan da sınayabilirim.

[Konum ve momentumdan IBM Quantum’a](notebooks/bases-to-device.tr.ipynb) · [Python ile yedi adım](https://tihulu.github.io/400-Project-METU/tr.html#guide) · [Ayrıntılı türetim](docs/model.tr.md)

## Posterden sonra ne denedim?

[Diğer deneyleri incele](https://tihulu.github.io/400-Project-METU/tr.html#studies) · [Makaleleri aç](https://tihulu.github.io/400-Project-METU/tr.html#papers)

### Eylemden başlarsam ne buluyorum?

Uzaysal kinetik enerji için $\psi=1+M/(2\rho)$ ile $H_\Sigma=\psi^{-4}p^2/(2m)$ elde ediyorum. 2022’de makaledeki dördüncü dereceden kökü kullanmışım. Aynı momentum ızgarasında $M=5$, $m=1$ ve $\rho=1$ seçince **0,00130845** buluyorum. 5. denklem **0,13428172**, 12. denklem **0,26856345** veriyor. Hesaplar daha optimizasyona başlamadan ayrılıyor. Sonsuzdaki gözlemcinin enerjisinde ayrıca kırmızıya kayma çarpanı ve durgun kütle var.

$$
\begin{aligned}
k_0&=\min\operatorname{spec}(K)=\pi/16,\\
E_5&=s k_0,\qquad E_{11}=E_{12}=2s k_0,\\
T_0&=k_0/(m\psi^4).
\end{aligned}
$$

Burada $k_0$, dört kübitli sabit $K$ matrisinin en küçük özdeğeri. $T_0$, sabit $\rho$’da ters metrikle elde ettiğim minimum. $\rho>M/2$ dış dalında kütleli bir parçacığın durgun kütleyi de içeren korunumlu enerjisi ise

$$
\alpha=\frac{1-M/(2\rho)}{\psi},\qquad E_\infty=\alpha\sqrt{m^2+2mH_\Sigma}.
$$

Sonra dalga fonksiyonunu ufkun dışında iki duvar arasında çözdüm. 16 radyal noktada iki modlu VQE ile 0,00788423, köşegenleştirmeyle 0,00788418 buldum. Duvarları $R/M=2{,}5$ ve $6$’da sabit tutup öz uzaklık, alan yarıçapı ve izotropik yarıçapta eşit aralıklı [üç ızgarayla](notebooks/hamiltonian-check.tr.ipynb) hesabı tekrarladım. 1.024 iç noktada üçü de sekiz ondalık basamakta 0,00790568 veriyor. Enerjinin ölçeği seçtiğim duvarlara bağlı.

[Eğrileri karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#hamiltonian) · [Türetim](further/hamiltonian.tr.md) · [Çalıştırılmış defter](notebooks/hamiltonian.tr.ipynb) · [100 yarıçap](further/hamiltonian.csv) · [Izgara yakınsaması](further/shell.csv)

### Elektronun enerjisini kim ölçüyor?

[Parçacık hesabı](https://tihulu.github.io/400-Project-METU/tr.html#particle-lab) · [Çalıştırılmış defter](notebooks/particle.tr.ipynb) · [Python](further/particle.py) · [15 yarıçap](further/particle.csv) · [43–44. slaytlar](https://tihulu.github.io/400-Project-METU/tr.html#presentation-particle)

Elektronun kara deliğe uzaklığını bilmek tek başına yeterli mi? Bunu denemek için [Schwarzschild zamanına karşılık gelen Hamiltonyeni](https://arxiv.org/pdf/1801.02378#page=5) yazdım. Buradaki $R$ bir kürenin alanını $4\pi R^2$ yapan yarıçap. Posterde kullandığım izotropik koordinatı $\rho$ diye yazarsam $R=\rho(1+GM/(2c^2\rho))^2$. Dış bölgede $R>R_s=2GM/c^2$. Hesaplayıcıya ufuktan özuzaklığı da girebilirsin.

$$
\alpha=\sqrt{1-R_s/R},\quad
H_\infty(R,p_R,L)=\alpha\underbrace{\sqrt{m^2c^4+c^2(\alpha^2p_R^2+L^2/R^2)}}_{E_{\rm yerel}}.
$$

$p_R$ kanonik radyal momentum, $L$ açısal momentum. Sabit duran gözlemci momentumun radyal bileşenini $\alpha p_R$, enine bileşenini $L/R$ ölçer. $R=2R_s$ için durgunluk enerjisini de hesaba kattım.

| Elektron | O noktada sabit duran gözlemci | Sonsuzdaki enerji |
| --- | ---: | ---: |
| Orada tutuluyor | 511,00 keV | 361,33 keV |
| Sonsuzda durgun halden düşüyor | 722,66 keV | 511,00 keV |

İlk satırda her yarıçapta elektronu tutacak bir kuvvet gerekiyor. İkinci satırda aynı parçacığın hareketi boyunca $H_\infty$ korunuyor. Elektron, proton, müon, nötron ya da kendi girdiğin kütleyle deneyebilirsin. Foton için ışın yaklaşımını kullanıyorum. Noktasal deneme parçacığının spinini, elektromanyetik kuvvetleri ve geometriye etkisini ihmal ettim.

Defterde küçük bir laboratuvarda $\alpha$ sabitken bir elektron dalga paketini de hazırladım. Dört kübitlik yerel operatörü 28 Pauli terimine ayırdım. Ters kuantum Fourier dönüşümünden sonra 8.192 ölçümle paket için ortalama **363,220 ± 0,012 keV** buldum. Doğrudan hesap **363,198 keV** veriyor. Belirsizlik örneklemeden geliyor. Bu, sonlu bir kutudaki paket için bir ortalama. 2022’de aradığım temel durumun enerjisiyle farklı soruları yanıtlıyor.

### Özgün matriste hangi yöntem daha iyi çalıştı?

[Altı yönteme](https://tihulu.github.io/400-Project-METU/tr.html#optimizers) aynı on başlangıç noktasını verdim. Her denemede en fazla 768 enerji hesabına izin verdim. Kesin beklenen değerlerle en küçük ortanca hata SLSQP’deydi. Her adımda 1.024 yeni ölçüm aldığımda bu devrede en iyi sonucu Rotosolve verdi. Aşağıdaki tabloda her yöntemin bulduğu son açılardaki enerjiyi kesin olarak hesaplayıp $\pi/16$ ile karşılaştırdım.

| Ölçümle optimizasyon | Ortanca enerji hatası | %1 içinde kalan |
| --- | ---: | ---: |
| SLSQP | 0,58758 | 0/10 |
| SPSA | 0,01315 | 3/10 |
| Rotosolve | 0,00104 | 10/10 |

Son devreleri 4.096 bağımsız ölçümle tekrar değerlendirdiğimde on Rotosolve sonucunun sekizi %1 içinde kaldı. Parametre kaydırma, COBYLA ve Rotosolve için denediğim ek kabul kontrolünü de [tüm sonuçlarla birlikte](further/README.tr.md) paylaştım.

- **[Daha fazla kübit](https://tihulu.github.io/400-Project-METU/tr.html#lanczos)** · [4–8 kübitlik hesabı](notebooks/variable-width.tr.ipynb) hızlı Fourier dönüşümü ve Lanczos yöntemiyle klasik bilgisayarda 16 mantıksal kübite genişlettim. Kübit sayısıyla birlikte operatör de değişiyor.
- **[Tersinirlik](https://tihulu.github.io/400-Project-METU/tr.html#purity)** · Dört kübitin ikisine bakınca saflığın ½’ye düştüğünü görebiliyorum. Dördünün evrimini birlikte tersine çevirince başlangıç durumunu geri alıyorum.
- **[Ufka ulaşan dalga](https://tihulu.github.io/400-Project-METU/tr.html#waves)** · Ayrı bir klasik skaler dalga hesabında gelen akının ne kadarının ufka ulaştığını inceledim. $M\omega=0{,}30$ için $\ell=0$ modunda %99,36 olan oran $\ell=2$ modunda %0,15’e düşüyor. Bu hesap saçılmayı gösteriyor. Geçiş olasılıklarını bir sonraki hesapta kullanıyorum.
- **[Hawking spektrumu](https://tihulu.github.io/400-Project-METU/tr.html#hawking)** · Kütlesiz bir skaler alan için yarı klasik doluluk bağıntısını girdi olarak alıp geçiş olasılıklarıyla birleştirdim. Izgaramda parçacık sayısı spektrumunun tepesi $M\omega=0{,}08$’de, enerjininki 0,12’de. Bu [sınırlı hesapta](further/hawking.py) üç açısal mod ve sonlu bir frekans aralığı kullandım. VQE’den parçacık üretimi türetmedim.

### Aynı VQE adımlarıyla Hawking ışımasını hesaplayabilir miyim?

Pauli ayrışımını, parametreli devreyi ve optimizasyon döngüsünü yeniden kullandım. Bu kez ölçmek istediğim nicelik farklı. Sıcaklığı $T_H$ olarak dışarıdan verip gerçel, kütlesiz bir skaler alanın **tek bir ısıl modunu** hazırlıyorum. İlk üç kübit $n=0,\ldots,7$ doluluk sayısını, diğer üçü bu sayının bir kopyasını tutuyor. Hazırlama maliyeti sıfıra iniyor. Dışarıya ulaşan akıyı ilk yazmaçta ölçtüğüm ortalama doluluk belirliyor.

$$
q=e^{-8\pi w},\quad p_n=\frac{(1-q)q^n}{1-q^8},\quad
\bar n_8=\sum_{n=0}^7 n p_n.
$$

$$
F_N^{(8)}=\frac{\bar n_8}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell(w),\qquad F_E^{(8)}=\omega F_N^{(8)}.
$$

Burada $q$ Boltzmann çarpanı, $w=M\omega$ ve $\Gamma_\ell$ dalganın eğrilik engelini geçme olasılığı. $w=0{,}02$ için sekiz düzeyle **1,38508**, tüm düzeylerle **1,53115** kuanta buldum. Devre sonlu dağılımı sayısal duyarlılık içinde veriyor. Özellikle düşük frekanslarda dışarıda kalan yüksek doluluklar önemli. [Düzey sayısını değiştir](https://tihulu.github.io/400-Project-METU/tr.html#thermal-vqe) · [Çalıştırılmış defter](notebooks/hawking-vqe.tr.ipynb) · [Python](further/pair_vqe.py) · [30 frekans](further/pair_vqe.csv)

### Sıcaklığı baştan vermezsem ne olur?

İlk devrede sıcaklığı zaten $q$ ile vermiştim. Peki bu oranı nereden bulabilirim? [İkinci deneyde](notebooks/horizon-qft.tr.ipynb) dışarı giden bir dalgayı geriye, kaçabilen son ışına doğru izledim. [Geç zaman yaklaşımında](https://arxiv.org/pdf/gr-qc/0010055#page=21) gelen ışınların zaman koordinatı $v$, sınır değer $v_H$’ye yaklaşıyor. Giden ışını $u$ ile gösteriyorum. Yüzey çekimi $\kappa=1/(4M)$.

$$
x=\kappa(v_H-v),\quad u\simeq u_0-\frac{\ln x}{\kappa},\qquad e^{-i\omega u}\propto x^{4iw}.
$$

Bu faza sayısal bir pencere uygulayıp ters kuantum Fourier dönüşümünü benzetimde çalıştırdım. Gelen dalganın aynı büyüklükteki pozitif ve negatif frekans bileşenlerini karşılaştırdım. Oranın yüksek frekanstaki sınırından ayrıntılı denge yoluyla sıcaklığa geçtim.

$$
\hat q=\lim_{\nu\to\infty}\frac{P(-\nu)}{P(+\nu)},\qquad M\widehat T=-\frac{w}{\ln\hat q}.
$$

$w=0{,}12$ için 14 kübitlik durum vektöründen **0,0397864** buldum. Referans değer $1/(8\pi)=0{,}0397887$. Sonra $\hat q$ değerini ayrı bir altı kübitlik VQE devresine verdim. Ölçtüğüm doluluğu klasik geçiş olasılıklarıyla birleştirince $0{,}02\le w\le0{,}60$ bandında ve $\ell\le2$ için $M^2P=7{,}39667\times10^{-5}$ çıktı. Aynı ızgaradaki Bose integrali $7{,}40113\times10^{-5}$ veriyor.

En zor kısım seyrek çıkan frekansları saymak oldu. $w=0{,}60$ için 8.192 ölçümlük 64 denemenin hiçbirinden sonlu bir sıcaklık elde edemedim. Kırmızıya kaymayı ışın bağıntısıyla modele ben verdim. Giriş genliklerini hazırlama ve sonuçlara eğri uydurma işlemleri klasik. Bu benzetimler gerçek bir ufuktan gelen ışımayı ölçmüyor ve kuantum donanımında hız üstünlüğü göstermiyor.

| Neyi değiştirdim? | Ne öğrendim? |
| --- | --- |
| [Yöntem ve ölçüm bütçesi](notebooks/thermal-optimizers.tr.ipynb) | 2.560 optimizasyon yaptım. On ayarın hepsinde dört yöntem arasındaki en düşük ortanca doluluk hatasını paralel Rotosolve verdi. Kübit çiftleri bağımsız. $q$ biliniyorsa açıları doğrudan $\theta_j=2\arctan(q^{2^j/2})$ seçebilirim. |
| [Vakumdan çift üretimi](notebooks/squeezing.tr.ipynb) | $w=0{,}02$ için sekiz düzeyli üreteçle evrim 1,482 kuanta veriyor. Isıl dağılımı sonda kesersem 1,385 buluyorum. Devre adımlarını artırmak yalnızca ilk hesabı iyileştiriyor. |
| [Dalga paketinin geçişi](notebooks/wave-packet.tr.ipynb) | $w=0{,}12$, $\ell=0$ ve $\sigma_x=40$ için geçiş olasılığını 0,481135 buldum. Aynı paketin ağırlıklarıyla alınan durağan ortalama 0,481138. Altı kübitlik bir adımı Qiskit ile sınadım, uzun evrimi klasik FFT ile hesapladım. |

[Deneyleri değiştir](https://tihulu.github.io/400-Project-METU/tr.html#hawking-lab) · [33–38. slaytlar](https://tihulu.github.io/400-Project-METU/tr.html#presentation-hawking) · [Türetimler ve veriler](further/README.tr.md#hawking-studies)

### Devreleri tek tek ölçünce ne değişti?

[Yeni bir deneme çalıştır](https://tihulu.github.io/400-Project-METU/tr.html#measurements) · [Çalıştırılmış defter](notebooks/measurements.tr.ipynb) · [Ham sayımlar](further/field_counts.csv) · [39. ve 40. slaytlar](https://tihulu.github.io/400-Project-METU/tr.html#presentation-shots)

Her frekansta Fourier deneyinden gelen $q$ oranını sabit tuttum. Altı kübitli devreyi Qiskit Aer ile yalnızca ölçüm sonuçlarını kullanarak eğittim. Dokuz devreyi eğitim için kullandım. Onuncu devrede doluluğu bağımsız olarak ölçtüm. 30 frekans, üç ölçüm bütçesi ve iki okuma koşulunun her birinde 24 kez baştan başladım.

$M\omega=0{,}12$ ve devre başına 1.024 ölçüm için hedef **0,05152** kuantaydı. Ortancayı **0,05176** buldum. Her biti bilerek %1 olasılıkla ters okuttuğumda bu sayı **0,12061** oldu. Doluluğu kodlayan üç bitin ağırlıkları 1, 2 ve 4. Bu okuma hatasıyla vakumda bile ortalama $7p=0{,}07$ kuanta sayıyorum.

$$
\widehat n_{\rm ham}=\frac{1}{N}\sum_{n=0}^7 n C_n,\qquad
\widehat n_{\text{düz}}=\frac{\widehat n_{\rm ham}-7p}{1-2p}.
$$

Yalnızca son okumayı düzeltince ortanca **0,05164** oldu. Ölçüm sayısını artırınca sonuçların dağılımı daralıyor. Eğitim sırasında oluşan sistematik hata kalabiliyor. Buradaki %1 hata olasılığını benzetim için ben seçtim.

![Frekansa ve ölçüm sayısına göre doluluk, okuma hatasının etkisi ve tekrarlanan deneylerin 10. ile 90. yüzdelikleri](further/measurements.tr.png)

**Tek bir frekanstaki uyum tüm spektruma taşınmadı.** Okuma hatası eklemeden, ayar başına 4.096 ölçümle her frekanstaki 24 sonucun ortalamasını aldım. 30 noktadaki integrali hesaplayınca $M^2P=1{,}13604\times10^{-4}$ buldum. Bu değer sekiz düzeyli ideal devrenin sonucundan %53,6 yüksek. Yüksek frekansta doluluk çok küçükken eğitimdeki açı hataları sayımlara belirgin katkı yapıyor. [Güç spektrumunu incele](https://tihulu.github.io/400-Project-METU/tr.html?msObs=power&msN=4096#measurements).

[Deneme parçacığı](further/radius_shots.csv) için düzeltilmiş dört kübitlik operatöre döndüm. Çarpım durumunu X bazında ölçtüm. Her yarıçapta 32 deneme yaptım. Ayar başına ölçüm sayısı 256’dan 4.096’ya çıkınca 39 yarıçaptaki ortalama bağıl enerji hatası **%6,78’den %0,46’ya** düştü. [Ölçüm notlarında](further/README.tr.md#measurements) tek bir histogramdan enerjiyi nasıl bulduğumu gösterdim.

### Hawking fotonlarını gözlemle karşılaştırabilir miyim?

**[Çok Dalga Boylu Hawking Gözlemevi](https://tihulu.github.io/400-Project-METU/observatory/tr.html)** · [Çalıştırılmış defter](notebooks/observatory.tr.ipynb) · [Kod](further/observatory.py) · [Veriler, birimler ve kaynaklar](further/observatory/)

Önce $3{,}73\times10^{28}$ kg kütleli bir kara deliğe baktım. Foton sayısı tayfı **392 kHz** civarında, RAE-2’nin iki radyo kanalı arasında tepe yapıyor. Kaynak 1 pc uzakta, antenin gördüğü katı açı 1 sr ise beklenen akı yoğunluğu, gökyüzü arka planına uydurulan eğrinin yalnızca **$1{,}73\times10^{-43}$** katı. Peki bu kütledeki cisimlerin sayısını başka yoldan sınırlayabilir miyiz? [OGLE’nin mikro merceklenme verileriyle](https://tihulu.github.io/400-Project-METU/observatory/tr.html#ogle) bu cisimlerin karanlık maddedeki payına bakabiliyoruz. Yayımlanan eğrilerde komşu kütleler arasından hesapladığım %95 üst sınır, en sıkı varsayımla **%0,28**. Diğer iki modelde **%0,73** ve **%0,62** buldum.

Sonra [5 MeV örneğini aç](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=1.21e13). Bu enerji hem INTEGRAL/SPI hem COMPTEL aralığında. İkisi arasında geçiş yapınca Galaksi merkezi doğrultusu ile yüksek Galaktik enlemlerdeki arka plan için neden farklı hesaplar gerektiğini görebilirsin. Sinyalin arka plana oranında analitik tayfı kullandım. Devrenin örneklediği frekanslarda ise Bose dağılımını, ideal VQE sonucunu ve 24 Qiskit Aer tekrarını karşılaştırdım. Kübitlerle mod doluluğunu tahmin ettim. Geometriyi, foton geçiş olasılığını ve kırmızıya kaymayı ayrıca hesaba kattım.

#### EGRET bantlarına yakından bakalım

[EGRET ile karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#sky-lab) · [Çalıştırılmış defter](notebooks/sky.tr.ipynb) · [Gözlem tablosu](further/egret.csv) · [Hesap](further/sky.py) · [On bant](further/sky.csv) · [45–46. slaytlar](https://tihulu.github.io/400-Project-METU/tr.html#presentation-sky)

[Önce 10 Güneş kütleli bir kara deliğe bak](https://tihulu.github.io/400-Project-METU/tr.html?skyMass=star#sky-lab). Hawking sıcaklığı **6,17 nanokelvin**. Yayılan fotonların sayı spektrumu yaklaşık **737 Hz**’de tepe yapıyor. Buna karşılık gelen dalga boyu **407 km**. EGRET’in ilk bandı 30 MeV’de, tepe enerjisinin yaklaşık 19 mertebe üzerinde başlıyor. Kütle kaydırıcısını sola çektikçe turuncu noktanın mavi banda yaklaştığını görebilirsin.

Bu kez [geçiş olasılıklarını foton için](further/photon_barrier.py) hesapladım. İlk mod $\ell=1$ ve iki kutuplanma var. $E'$ yayım anındaki enerji, $Q_\gamma$ saniye ve MeV başına foton sayısı.

$$
w=\frac{GME'}{\hbar c^3},\quad
Q_\gamma(E')=\frac{\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell(w)}
{\pi\hbar[\exp(8\pi w)-1]}.
$$

[Geçiş olasılıklarını hesapladığım noktalarda](further/photon_barrier.csv) tepe $w\simeq0{,}228$ değerinde. Buradan $E'_{\rm tepe}\simeq5{,}73\,k_BT_H$ çıkıyor. $Q_\gamma$ fonksiyonunu tablodaki aralık boyunca integre ettiğimde, yalıtılmış bu kara delikten her yöne toplam **saniyede yaklaşık 3 foton** yayıldığını buluyorum. Bir teleskoba bunların ancak küçük bir kısmı ulaşabilir. [Etkileşimli hesapta](web/source/sky.js) spektrumu hem enerji hem frekans cinsinden indirebilirsin.

**Karşılaştır** düğmesi çok daha küçük kara deliklerden oluşan varsayımsal bir topluluğa geçiyor ve 30–50 MeV bandını seçiyor. $M=2\times10^{12}$ kg için $k_BT_H=\hbar c^3/(8\pi GM)=5{,}29$ MeV. Kozmolojik kırmızıya kaymadan önce tepe **30,29 MeV**’de. Topluluk integralini $100\,k_BT_H$ değerinde kesiyorum. Bu sınırın ötesinde başlayan bantlar için grafiğe kısa çizgi koyuyor, CSV’de model değerini boş bırakıyorum.

Karanlık maddenin $f=10^{-7}$ kadarını bu kara deliklere ayırdım. [Kırmızıya kaymayı hesaba katarak](https://arxiv.org/pdf/1906.10113#page=2) $z=0$ ile $5$ arasında, EGRET’in enerji aralıklarında integral aldım. Şiddetler bant başına foton $\mathrm{cm}^{-2}\,\mathrm{s}^{-1}\,\mathrm{sr}^{-1}$ cinsinden.

| Enerji | Birincil fotonlar | EGRET arka plan tahmini | Model / EGRET |
| --- | ---: | ---: | ---: |
| 30–50 MeV | $3{,}39\times10^{-7}$ | $1{,}68\times10^{-5}$ | %2,02 |
| 50–70 MeV | $1{,}12\times10^{-8}$ | $1{,}06\times10^{-5}$ | %0,106 |

İlk bandı tutturmak için $f$ değerini artırırsam ikincinin ancak **%5,24**’ünü açıklayabiliyorum. Çünkü iki bandın oranı $f$ değerinden bağımsız. Modelde 0,0331, [Strong, Moskalenko ve Reimer’in EGRET verilerinden çıkardığı arka planda](https://arxiv.org/pdf/astro-ph/0405441#page=4) 0,631. Bu sonuç seçtiğim kütledeki topluluğun tek başına bu iki değeri açıklamakta zorlandığını gösteriyor.

Ana hesapta Bose dağılımını kullandım. [Devreden gelen doluluğu](further/README.tr.md#sky-lab) yalnızca ortak frekans aralığında sınadım. İlk bantta ideal devre analitik şiddete %0,05 içinde yaklaşırken sonlu ölçümlerle 4,73 katını buldum. **EGRET sonucu Hawking ışıması tespiti değil.** Kütle kaybını, ikincil fotonları, Galaksi halesini, soğurmayı, diğer kaynakları ve ön plan hatalarını birlikte ele almadan bu hesaptan istatistiksel bir üst sınır çıkarmıyorum.

### Kuantum işlemcisinde ne çalıştırabilirim?

[Devreyi seç](https://tihulu.github.io/400-Project-METU/tr.html#quantum-bridge) · [İki devreyi adım adım kur](notebooks/quantum-bridge.tr.ipynb) · [Python](further/quantum_bridge.py)

- **[Parçacık, dört kübit](https://tihulu.github.io/400-Project-METU/tr.html#packet-lab).** Gauss dalga paketinin $\phi_j=2\pi k_0 j/16$ fazında $k_0$’ın işaretini değiştir. Ters kuantum Fourier dönüşümünden sonra dört biti işaretli mod sayısı $k$ olarak okuyorum. Örneğin `1111` sonucu $-1$ demek. $B$ uzunluğundaki bir kutuda seçtiğim yerel radyal momentuma $kh/B$ ekliyorum. Teğetsel momentumu sabit tutup enerjiyi klasik olarak hesaplıyorum.
- **[Fotonlar, altı kübit](https://tihulu.github.io/400-Project-METU/tr.html#qsky-panel).** Üç $R_y$–CX çiftinin açılarını VQE ile eğitmeden doğrudan $q=e^{-8\pi w}$ ile belirliyorum. Yalnızca en düşük basamaklı üç biti okuyorum. Bu kez `111` sonucu tek bir modda yedi kuantum demek. Geçiş olasılığını ve gökyüzü modelinin integralini klasik olarak hesaplıyorum.

İki panelden birini seçip `experiment.json` dosyasını deponun ana klasörüne indir. [Python ortamını](#sonuçları-yeniden-üret) etkinleştirip şu komutu çalıştır.

```bash
python further/quantum_bridge.py experiment.json --out counts.json
```

Qiskit’in `StatevectorSampler` benzetimi bilgisayarında çalışır. Ayarları değiştirmeden aynı panelde `counts.json` dosyasını içe aktar. Hem ayarları hem sayımları kaydedebilirsin. Gerçek işlemci için [ayrı IBM ortamını](notebooks/README.tr.md#ibm) kur, hesabını bilgisayarına kaydet, kotanı ve ücretleri kontrol et. Komuta `--ibm BACKEND` ekleyip `BACKEND` yerine işlemcinin adını yaz. Siteye erişim bilgilerini girme. Buradaki örnekler benzetimle çalıştırıldı.

### Aynı radyal ızgarada daha iyi bir sonuç alabilir miyim?

16 noktalı kabukta on ideal devre beklenti değeriyle **dört modlu** bir matris kurdum. Temel durum enerjisinin ızgaradaki kesin değerden farkı $1{,}08\times10^{-9}$. Bu, iki modlu VQE hatasının yaklaşık ellide biri. Izgarayı sıklaştırınca sonuç hâlâ yaklaşık $2\times10^{-5}$ değişiyor. Bir de **örneklemeye dayalı kuantum köşegenleştirmeyi** denedim. 64 ölçümlük her denemede en az bir konum eksik kaldı. Klasik olarak en fazla iki konum ekleyince 64 denemenin 35’inde tüm baza ulaştım. Bu denemelerde matrisin tamamını klasik bilgisayarda çözüyorum. [Ölçüm sayısını değiştir](https://tihulu.github.io/400-Project-METU/tr.html#sampling) · [Yöntem ve kod](further/modern.tr.md) · [Çalıştırılmış defter](notebooks/modes.tr.ipynb)

## İki küresel duvar arasındaki parçacık

Dört kübitle ne kadar küçük bir enerji farkını ayırt edebilirim? Bunu sınamak için spinsiz bir deneme parçacığını Schwarzschild kara deliğinin dışında iki küresel duvar arasına hapsettim. Duvarları kara delikten uzaklaştırırken aralarındaki öz uzaklığı sabit tuttum. Böylece kutunun genişlemesinden kaynaklanabilecek enerji değişimini devreden çıkardım.

Schwarzschild zamanının sabit olduğu bir uzay kesitinde kinetik enerji operatörü olarak $-\Delta_\Sigma/(2m)$ seçtim. Açısal momentum sıfırken $u=R\psi$ dönüşümüyle şu denklemi elde ediyorum.

$$
H_\Sigma u=\frac{1}{2m}\left(-\frac{d^2u}{ds^2}+\frac{M}{R(s)^3}u\right),
\qquad u(0)=u(L)=0,\qquad \frac{dR}{ds}=\sqrt{1-\frac{2M}{R}}.
$$

Burada $s$ iç duvardan itibaren ölçülen öz uzaklık, $R$ alansal yarıçap ve $L=20$ kutunun öz genişliği. $G=c=\hbar=1$ birimlerinde $M=5$ ve $m=1$ aldım. Pozitif terim kara deliğin yakınında daha büyük. 16 noktalı ızgarada en yakın konumun temel durum enerjisi **düz kutudakinden %5,70 yüksek**. En uzak konumda bu fark **%0,10**. Bu hesap uzay kesitinde hapsedilmiş parçacığa ait. Serbest düşen parçacığın enerjisini ve Hawking spektrumunu ayrı ele aldım.

[3–8 kübitlik defterde](lab/extended.tr.ipynb) 11. bölüm aynı hesabı beş yöntemle denemeye açıyor. Burada sekiz tekrarın ortalamasını alıyorum. [Dört kübitli temel deneyde](lab/walkthrough.tr.ipynb) 32 tekrarın ortancasını kullanıyorum. İki deneyi de [19 adımlı laboratuvarda](https://tihulu.github.io/400-Project-METU/lab/tr.html) inceleyebilirsin.

### Devreden sonuca

1. [Matrisi türetip](https://tihulu.github.io/400-Project-METU/lab/tr.html#geometry) karşılaştırma için köşegenleştiriyorum. Bu sonucu en iyi açıyı arayan algoritmaya vermiyorum.
2. İlk iki duran dalgayı karıştıran [açıyı buluyorum](https://tihulu.github.io/400-Project-METU/lab/tr.html#landscape). Düz kutunun kinetik enerjisini analitik olarak, konuma bağlı katkıyı ise ölçülen bit dizilerinden hesaplıyorum.
3. [Dört histogramı sırayla incele](https://tihulu.github.io/400-Project-METU/lab/tr.html?backend=aer&s=4096&batch=0#counts). $0,+\pi/2,-\pi/2$ açılarında aldığım üç ölçüm dizisiyle en iyi açıyı seçiyorum. Bağımsız bir dördüncü ölçüm dizisiyle enerjiyi buluyorum. En yakın konumdaki ilk denemede **0,013004111** çıktı. Grafikteki turuncu nokta ise 32 denemenin ortancası.

[Qiskit Aer](lab/measured.py) ile yerel olarak **3.840 dört kübitli VQE denemesi** yaptım. Ölçüm komutları içeren 15.360 devrede toplam 27.525.120 ölçüm benzettim. [İkinci bir taramada](lab/experiment.py) Qiskit durum vektöründen hesapladığım olasılıkları NumPy ile örnekledim. İki hesapta da kapıları ideal aldım. IBM donanımına iş göndermedim.

| İç yarıçap / M | Izgara minimumu | İdeal iki modlu VQE | Aer ortancası | Aer 10.–90. yüzdelikler |
|---:|---:|---:|---:|---:|
| 2,2 | 0,013003094 | 0,013003141 | 0,013002646 | 0,012996525–0,013007442 |
| 3 | 0,012568736 | 0,012568743 | 0,012568265 | 0,012566633–0,012569951 |
| 5 | 0,012374397 | 0,012374397 | 0,012374469 | 0,012374065–0,012374736 |
| 10 | 0,012314312 | 0,012314312 | 0,012314311 | 0,012314282–0,012314332 |

Enerjiler model biriminde. Her satırda ayar başına 4.096 ölçüm var. [Hata grafiği](https://tihulu.github.io/400-Project-METU/lab/tr.html?backend=aer&s=4096&view=error#results) · [Özet](lab/measured-summary.csv) · [Ham sayımlar](lab/measured.csv) · [49 ve 50. slaytlar](https://tihulu.github.io/400-Project-METU/tr.html#presentation-shell)

### Eğrilerin bu kadar yakın olması ne anlatıyor?

$R_{\rm in}/M=2{,}2$ konumunda geometri, düz kutuya göre enerjiyi $701{,}16\times10^{-6}$ artırıyor. İkinci sinüs modunu eklemek ise yalnızca ilk modu kullanmaya göre en düşük enerjiyi $2{,}16\times10^{-6}$ azaltıyor. İdeal açıda 4.096 ölçümlük tek dizinin standart hatası $4{,}52\times10^{-6}$. **Geometrinin etkisini açıkça görebiliyorum. Açıyı optimize etmenin getirdiği iyileşmeyi ölçmek daha zor.**

Ayar başına ölçüm sayısını 256’dan 1.024’e ve sonra 4.096’ya yükselttim. Aer için 40 yarıçap üzerinden hesapladığım hata kareleri ortalamasının karekökü sırasıyla $4{,}53$, $2{,}28$ ve $1{,}19$ oldu. Değerler enerji biriminin milyonda biri cinsinden. Ortanca yalnızca 20 konumda her iki adımda da kesin sonuca yaklaştı. Bu yüzden denemelerin dağılımını ızgara minimumuyla, 16 noktalı çözümü de 512 noktalı hesapla karşılaştırıyorum. Bu boyuttaki problemi klasik bilgisayarda da hızla çözebiliyorum. [Tartışmayı oku](https://tihulu.github.io/400-Project-METU/lab/tr.html#discussion) · [Deneyi tekrarla](lab/README.tr.md#5-deneyi-yeniden-çalıştır)

Bilgisayarda 10 Güneş kütleli bir kara deliğin çevresine bir kutu yerleştirebiliyorum. Peki gökyüzünde ne görebilirim? İki ayrı hesapta aynı kara delik kütlesini kullandım. Kutunun duvarını hareket ettirdiğimde parçacığın enerjisi değişiyor, foton tayfı aynı kalıyor.

## 10 Güneş kütlesine ve üstüne çıkınca ne değişiyor?

[Kütleyi değiştir](https://tihulu.github.io/400-Project-METU/tr.html?skyMass=star#sky-lab) · [İki deneyi karşılaştır](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) · [Gözlem hesabını tekrarla](further/stellar.py)

Yukarıdaki taramada kara delik kütlesini sabit tutup duvarları hareket ettirdim. Burada kütleyi değiştirirken **kutunun biçimini** koruyorum. $r_g=GM/c^2$ olmak üzere öz genişlik $L=4r_g$. [Enerjiyi eV’ye çevirirken](lab/scale.py) elektron kütlesinde, yüksüz ve spinsiz bir parçacık aldım. Başlangıçtaki ızgarada $M=5$ ve $m=1$ olduğu için fiziksel enerji birimine geçerken 25 çarpanı geliyor.

$$
E_{\rm kabuk}=25 E_{\rm grid}\frac{\hbar^2}{m_e r_g^2},\qquad
\nu_*=\frac{0.228\,c^3}{2\pi GM}.
$$

Kütleyi iki katına çıkarınca kara deliğin toplam enerjisi $Mc^2$ de iki katına çıkıyor. Aynı anda kabuktaki parçacığın enerjisi dörtte bire, tayfın tepesindeki foton enerjisi $h\nu_*$ ise yarıya düşüyor. Frekansı [birim frekans aralığındaki foton sayısının](further/photon_barrier.csv) en büyük olduğu noktadan hesapladım. Her sistem için yayımlanan merkezî kütle değerini aldım. Boşluktaki bu hesapta dönmeyi ve madde yığılmasını ihmal ettim.

| Kütle girdisi | Izgara minimumu (eV) | Dört kübitli Aer ortancası (eV) | Foton tayfının tepesi | OGLE sıkı üst sınırı |
|---|---:|---:|---:|---:|
| [10 Güneş kütlesi](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) | 1,136055e−28 | 1,136015e−28 | 736,7 Hz | %1,172 |
| [Cygnus X-1 · 21,2](https://tihulu.github.io/400-Project-METU/lab/tr.html?mass=4.21542892588e31#observations) | 2,527711e−29 | 2,527624e−29 | 347,5 Hz | %1,550 |
| [Gaia BH3 · 32,7](https://tihulu.github.io/400-Project-METU/lab/tr.html?mass=6.50210027718e31#observations) | 1,062438e−29 | 1,062402e−29 | 225,3 Hz | %1,848 |
| [Sgr A* · 4,297 milyon](https://tihulu.github.io/400-Project-METU/lab/tr.html?mass=8.54419721439e36#observations) | 6,152739e−40 | 6,152527e−40 | 1,715 mHz | Tablo dışında |

Her satırda $R_{\rm in}/r_g=2{,}2$ ve ayar başına 4.096 ölçüm için aynı 32 koşuyu yeniden ölçekledim. Fazladan basamakları hesaplar arasındaki farkı görebilmek için bıraktım. [Gaia BH3](https://arxiv.org/abs/2404.10486) için ±0,82 Güneş kütlelik belirsizlik enerjiyi yaklaşık %5 değiştiriyor. Simülasyonların ortadaki %80’inde ızgaradan sapma %0,052’yi geçmiyor. [Cygnus X-1](https://arxiv.org/abs/2102.09091) kütlesinin belirsizliği ±2,2 Güneş kütlesi. [OGLE](https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt) aynı kütledeki kompakt cisimlerden oluşan bir topluluğun karanlık maddedeki payına %95 düzeyinde üst sınır veriyor.

**Teleskoba ne ulaşabilir?** 10 Güneş kütlesinde Hawking sıcaklığı 6,17 nK. [Voyager 1’in](https://doi.org/10.1126/science.1241681) ölçümünden çıkarılan yerel yoğunluk örneğinde soğuk plazmanın kesim frekansı 2,54 kHz. Bu yaklaşımda 737 Hz’lik enine dalga o plazmada yayılamıyor. Farklı bir görüş doğrultusunda yoğunluk değişebilir. Ayrıca [mikrodalga arka planı](https://arxiv.org/abs/0911.1955) kara delikten çok daha sıcak. Grafikte yalnızca yayımı hesapladım, bu ortamdan gelen soğurmayı hesaba katmadım.

Kütleçekimiyle iki öngörüyü sınadım. Gaia BH3’ün yayımlanan yörüngesinden [uyuma alınmayan dört tarihteki radyal hızları](further/observatory/gaia.csv) hesapladım. Ölçümle farkın RMS değeri **0,44 km/s** çıktı. Galaksi merkezindeki yıldız yörüngelerinden hesapladığım Schwarzschild gölge çapı **53,26 μas**. [EHT’nin parlak halkadan çıkardığı gölge çapı 48,7 ± 7,0 μas](https://doi.org/10.3847/2041-8213/ac6674). Bu sonuçlar yörüngeyi ve ışığın bükülmesini sınıyor. Gözlemler varsayımsal kutudaki enerji düzeyini ölçmüyor ve Hawking ışımasını saptadığımızı göstermiyor.

### Teleskopların gözlem bantları tayfın tepesine ne kadar yakın?

[10 Güneş kütleli örnekte](https://tihulu.github.io/400-Project-METU/lab/tr.html#observations) foton sayısı tayfının tepesi **736,7 Hz**’de. Bu kütleye yakın gerçek bir ikili sistem olan [V404 Cyg](https://arxiv.org/abs/1004.5358) için 9,0 Güneş kütlesini kullandım. Tablodaki en düşük radyo frekansı, bu sistem için hesapladığım tepe frekansının **1,71 milyon katı**. [Sgr A* için milimetre dalga boylarındaki gözlemlerde](https://tihulu.github.io/400-Project-METU/observatory/tr.html?mass=8.54419721439e36#source-bands) fark 14 büyüklük mertebesine çıkıyor.

| Sistem | Modeldeki tepe | Gözlem frekansı | Yayımlanan akı yoğunluğu | Frekans / tepe |
|---|---:|---|---:|---:|
| V404 Cyg | 818,6 Hz | WSRT · 1,40 GHz | 0,18 ± 0,08 mJy | $1{,}71\times10^6$ |
| Cygnus X-1 | 347,5 Hz | JCMT · 146 GHz | 8,9 ± 2,1 mJy | $4{,}20\times10^8$ |
| Gaia BH3 | 225,3 Hz | VLA · 12–18 GHz | <2,3 µJy/beam (3,5σ) | $6{,}66\times10^7$ |
| Sgr A* | 1,715 mHz | ALMA/SMA · 213–229 GHz | 2,4 ± 0,2 Jy | $1{,}28\times10^{14}$ |
| M87* | 1,133 µHz | EHT ve VLBI · 230 GHz | $0{,}66^{+0{,}16}_{-0{,}10}$ Jy (kompakt bileşen) | $2{,}03\times10^{17}$ |

Son sütunda frekansları karşılaştırdım. Gaia BH3 için 15 GHz’i, Sgr A* için 220 GHz’i seçtim. Bu enerjilerde Hawking modlarının beklenen doluluğu üstel olarak bastırılıyor. Gözlemler kara deliklerin çevresindeki plazma ve jetler hakkında bilgi veriyor. [Defterde](notebooks/source-bands.tr.ipynb) optik, morötesi, yakın kızılötesi ve X-ışını verilerini de inceleyebilirsin. Farklı tarihlerdeki gözlemleri, sakin dönemleri ve parlamaları ayrı tuttum. Üst sınırları ölçümlerden, tek frekanstaki tayf değerlerini bant boyunca alınan toplam akıdan ayırdım. [Kaynaklar, birimler ve hesap yöntemi](further/observatory/README.md#source-bands)

### Foton tayfının tepesinde ikinci bir VQE deneyi

Devreye $q=\exp(-8\pi\times0{,}228)$ verdim. Üç kübit çiftiyle modun ortalama doluluğunu hesapladım. **Ayar başına 4.096 ölçümde** 24 bağımsız Aer koşusunun ortalaması VQE ile **0,00351969**, doğrudan hazırlamayla **0,00367228** çıktı. Bose dağılımı ve ideal sekiz düzeyli durum, gösterilen basamaklarda **0,00325679** veriyor. Doğrudan yöntemde açılar bilindiği için toplam ölçüm maliyeti onda bir. 16.384 ölçümde bu yöntem analitik sonuca daha çok yaklaştı. [Dört ölçüm sayısını karşılaştır](further/stellar.md). Bu deneyde ısıl dağılımı belirleyen yasayı girdi olarak kullandım.

[Tepe hesabı](further/peak_vqe.py) · [96 VQE koşusu ve 96 kontrol](further/peak_vqe.csv) · [Ölçümlerle birlikte adım adım defter](notebooks/stellar.tr.ipynb)

[Defter ortamını](notebooks/README.tr.md) kurduktan sonra depo kökünde çalıştırabilirsin.

```bash
python further/stellar.py
python further/source_bands.py --csv results/source-bands.csv
python further/peak_vqe.py --out results/peak_vqe.csv
python -m jupyterlab notebooks/stellar.tr.ipynb
```

### 14c · Uzaklığı iki katına çıkarırsam ne değişir?

**[10 M☉ ve 1 kpc ile başla](https://tihulu.github.io/400-Project-METU/lab/tr.html#diagnostics)** · [Çalıştırılmış defter](lab/modes.tr.ipynb) · [Beş örnek](lab/data/modes_sources.csv) · [384 Aer okuması](lab/data/modes_counts.csv) · [Python](lab/modes.py)

10 Güneş kütlesinde ve 1 kpc uzaklıkta tepedeki vakum akı yoğunluğunu $F_{\nu_*}=2{,}33\times10^{-73}$ W m⁻² Hz⁻¹ buldum. Uzaklığı 2 kpc’ye çıkarınca $F_{\nu_*}=L_{\nu_*}/(4\pi d^2)$ gereği bu değer dörtte bire iniyor. Tepe 737 Hz’de kalıyor. Kullandığım ilk RAE-2 noktası 250 kHz’de. Radyo arka planını ölçüm aralığının dışına uzatmadım.

Son ölçümdeki saçılmayı ayırmak için altı kübitli devreyi üç frekansta Rotosolve ile birer kez eğittim. Açıları sabit tutup her ölçüm sayısı için Aer’de 32 okuma aldım. Tepede, 256 ölçümlük 32 denemenin 19’unda yalnızca vakum çıktı. 4.096 ölçümde bu sayı sıfıra indi. Yukarıdaki 24 denemelik karşılaştırmada eğitim sırasında da ölçüm yapıyordum.

Uzaklık, gökyüzündeki açısal ölçeği de belirliyor. [Gaia BH3](https://arxiv.org/html/2404.10486v1#S2.T2) için görünen yıldızın yörüngesinin açısal yarı büyük eksenini 27,42 mas buldum. Birleşik çözüm 27,39 ± 0,49 mas veriyor. [M87*](https://arxiv.org/abs/1906.11243) için $GM/(D_A c^2)$ hesabından 3,82 µas elde ettim. EHT’nin sonucu 3,8 ± 0,4 µas. Her iki hesapta da aynı çalışmalarda belirlenen kütleleri kullandım. [Denklemler, varsayımlar ve yeniden çalıştırma](lab/README.tr.md)

### 16b · Bugün hangi optimizasyon yöntemini kullanırdım?

Posterdeki dört kübitli devreyi bu kez altı yöntemle, aynı on başlangıçtan çalıştırdım. Her denemeye en fazla 768 enerji hesabı ayırdım. Eğitimde örnekleme kullansam da son durumun enerjisini tam hesapladım. Beklenti değerini tam bildiğimde en düşük ortanca hatayı **SLSQP** verdi. Çağrı başına 1.024 ölçüme geçince **Rotosolve** on denemenin hepsinde %1 hata sınırının içinde kaldı. Model biriminde ortanca hata Rotosolve ile 0,001044, SPSA ile 0,01315 çıktı.

![Dört kübitte enerji hatası, 3–8 kübitte kabuk için hesap sayısı ve altı kübitte doluluk hatası](web/lab/comparison.tr.png)

[Küresel kabukta](https://tihulu.github.io/400-Project-METU/lab/tr.html#shell-errors) üç yöntem de dört modlu uzayda aynı minimuma ulaştı. Ortanca enerji hesabı sayısı Rotosolve için 27, Shift-SLSQP için 31, COBYLA için 91. [Isıl devrede](https://tihulu.github.io/400-Project-METU/lab/tr.html#thermal-fit) üç kübit çiftinin bağımsız olması sayesinde açıları paralel bulabiliyorum. [Foton tayfının tepesinde](https://tihulu.github.io/400-Project-METU/lab/tr.html#readout-cost) iki yöntemde de son okuma için $S$ ölçüm kullandım. Eğitimi ekleyince VQE toplamda $10S$ ölçüm gerektiriyor. Dağılımı bildiğim için doğrudan hazırlama $S$ ölçümle bitiyor.

$w=0{,}228$ için **922** ideal ölçümde en az bir uyarılma görme olasılığı %95’e ulaşıyor. Ortalama doluluğu %10 bağıl RMSE ile kestirmek içinse **30.806** ölçüm gerekiyor. [Ölçüm planlayıcısında](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan) bu hesabı üç modda kaydettiğim 384 Aer okumasıyla karşılaştırabilirsin. Burada devrenin kaç kez ölçüleceğini hesaplıyorum. Teleskoptaki sayım hızına geçmek için yayılımı, uzaklığı ve algılayıcıyı da hesaba katmak gerekiyor.

[Beş grafiği incele](https://tihulu.github.io/400-Project-METU/lab/tr.html#optimizer-lab) · [Defteri çalıştır](lab/budget.tr.ipynb) · [Veriler ve denklemler](lab/README.tr.md#lab16b)

## 2026’da eklediğim iki çalışma

**[Kutunun içinde bir dalga varsa ne değişir?](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr)** İkinci ve üçüncü radyal frekans oranları eşleşen iki çift küresel boşluk seçtim. Genişlik bilinirken ve simülasyondaki frekans hatası %0,03 iken ilk dipol moduyla çiftlerin birinde %91,5, diğerinde %73,0 oranında doğru geometriyi seçtim. Dördüncü radyal modla bu oran yaklaşık %50’de kaldı. [İki çifti incele](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr#geometry) · [Verileri karşılaştır](2026/results/)

**[Kara delik dönüyorsa ne değişir?](https://tihulu.github.io/400-Project-METU/2026/tr.html)** Kara deliğin spinini sabit tutup parçacığın açısal momentumunu ters çevirdim. Bir enerji tahminindeki hatayı izlemek için önce tüm ızgaranın sonucunu daha küçük bir bazın sonucuyla karşılaştırdım. Ardından devrenin bu bazda en düşük enerjiye ne kadar yaklaştığına, son olarak da okuma sonuçlarının ne kadar saçıldığına baktım. [192 simülasyon denemesini incele](2026/kerr/kerr-results/trials.csv) · [Yöntemi oku](2026/kerr/README.tr.md)

## Sonuçları yeniden üret

[Defterlerdeki](notebooks/README.tr.md) grafik ve tabloları kaydettim. Yeniden çalıştırmak için deponun tamamı ve Python 3.12 gerekiyor. Linux ve macOS’ta şu komutları kullanabilirsin.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/radius-study.tr.ipynb
```

PowerShell’de ortamı `py -3.12 -m venv .venv` ile oluşturup `.\.venv\Scripts\Activate.ps1` ile etkinleştir. JupyterLab’de **Kernel → Restart Kernel and Run All Cells** seçeneğini kullan. Kurulumdan sonra defterler çevrimdışı çalışıyor. Yarıçap defterinde seçtiğim örnekleri yeniden hesaplıyorum, taramaların tamamını CSV dosyalarından okuyorum.

<a name="sonuçlarını-denetle"></a>

```bash
python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
python further/radial_targets.py --out results/radial_targets.csv
python -m unittest discover -s examples/phys400
python -m unittest discover -s further
python reproduction/test_model.py -v
python reproduction/run.py
python web/vqe_example.py
python further/optimizers.py --check
python further/horizon_qft.py --out results/horizon_qft.csv --readout results/horizon_counts.csv --flux results/horizon_flux.csv
python further/particle.py --particle electron --x 2
python further/sky.py --mass-kg 2e12 --fraction 1e-7 --out results/sky.csv
python web/source/verify.py
```

Çıktıyı [39 yarıçap için referans değerlerle](reproduction/reference/radius.csv) ve [iki gürültüsüz denemeyle](reproduction/reference/comparison-tr.svg) karşılaştırabilirsin. [23 tabloyu üretmek](further/README.tr.md#beş-hesabı-yeniden-çalıştırma) ve [siteyi derlemek](web/README.md) için komutları ilgili klasörlere koydum. [IBM Quantum örneğinde](notebooks/README.tr.md#ibm) `SEND_TO_QPU = False` bıraktım. Gerçek işlemciye iş göndermeden önce kotanı ve ücretleri kontrol et.

<a name="projede-yolunu-bul"></a>

## 2022 arşivi

[Poster](Project%20poster%20400.pdf) · [18 slayt](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Osilatör defteri](workingcopyofharmonicosc.ipynb) · [Yarıçap defteri](hawkingradipytsim.ipynb) · [Pauli defteri](Qiskit-Pauli_decomposing.ipynb) · [Betikler ve diğer dosyalar](docs/model.tr.md#dosya-rehberi) · [Posterdeki örneğin çözümü](notebooks/VQE.tr.ipynb)

Osilatör defterinde SLSQP ile Aer’de 7,77344 elde ettim. O açılardan başlayıp durum vektörüyle yeniden optimizasyon yapınca 0,500000093 buldum. Aynı defterdeki 256 durumlu osilatörün spektrumunu NumPy ile hesapladım. Kayıtlı çalıştırmalarda simülatörleri doğrulayabildim. Bu kayıtlardan fiziksel işlemciyi veya bir donanım çalıştırmasında kullandığım kübit sayısını doğrulayamadım.

Proje danışmanım Osman Barış Malcıoğlu’na, Pauli ayrışımındaki yardımları için Sadi Turgut’a ve enerji özdeğerleri üzerine tartışmalarımız için Bayram Tekin’e teşekkür ederim.

[İki betiğin 2022 sürümlerini, güncel örnekleri ve çalıştırma komutlarını](examples/phys400/) yan yana koydum. [İngilizce defterde](examples/phys400/two-scripts.ipynb) eski katsayıları doğrudan dosyalardan okuyup yeni matrislerle karşılaştırıyorum. [Kaynak notunda](examples/phys400/NOTICE.md) eski sürümlerin lisans kapsamını, Qiskit örneklerini ve atıf bilgisini bulabilirsin.

## Lisans

Telif hakkı © 2022 Çağıl Benibol ([Tihulu](https://github.com/Tihulu)). [GNU Affero Genel Kamu Lisansı, yalnızca sürüm 3](LICENSE) (`AGPL-3.0-only`), yazarın altı Python dosyası ve iki özgün defterdeki katkılarıyla posterdeki ve sunumdaki kendi metin ve şekillerini kapsar. Yeni hesap kodu, [Jupyter defterleri](notebooks/), belgeler, [özgün site kodu ve kapak görseli](web/) de aynı lisansla sunuluyor. [Yazı tipleri ve harici kütüphaneler](web/licenses.txt) kendi lisanslarını koruyor.

Qiskit’ten alınan bölümler [Apache 2.0](LICENSES/Apache-2.0.txt) kapsamında. Diğer katkıcının defteri ve `.idea/` klasörü, SC18 arşivi, `matmetcode.txt` ve üçüncü taraf içerikleri bu lisans beyanının dışında kalıyor. [Dosya bazında kapsam ve özgün bildirimler](README.md#license).
