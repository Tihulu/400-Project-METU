# Deneme parçacığı modeli ve dört kübitli gösterimi

[Projeye dön](../README.tr.md) · [English](model.md) · [Poster](../Project%20poster%20400.pdf) · [Sunum](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf)

Artık [iki parçacık Hamiltonyenini de türetiyorum](../further/hamiltonian.tr.md) ve [iki ızgarayı karşılaştırıyorum](../notebooks/hamiltonian.tr.ipynb). Aşağıda dördüncü dereceden kök posterdeki seçimi gösteriyor.

2022’deki sunuma tersinirlik sorusuyla başlamıştım. Schwarzschild uzayzamanının bir uzay kesitinde serbest bir parçacık alıp kuantum devresiyle ne hesaplayabileceğime baktım. Seçtiğim nicelik, farklı yarıçap değerleri için sonlu boyutlu bir Hamiltonyenin en küçük özdeğeriydi. Referans matrisini her noktada baştan kurdum. Eski devre döngüsünde ise önceki çarpanları yanlışlıkla ileri taşıdım. Dolayısıyla bir noktadan öbürüne geçerken ufka düşen bir parçacığın durumunu izlemiyordum.

3. slayttaki bir cümlemi de düzeltmem gerekiyor. [Kohli](https://arxiv.org/abs/1110.6204), dalga fonksiyonunun belirli koşullarda kendi gösterimindeki $r=0$ noktasında sıfıra gitmesini tartışıyor ve geometrik yaklaşımın sınırını belirtiyor. Ben bu ifadeyi olay ufkuna taşımışım. Burada kullandığım izotropik yarıçap için $\rho\to0^+$ iken $R=\rho(1+M/(2\rho))^2$ sonsuza gidiyor. Kesitin iki asimptotik ucu ve $\rho=M/2$ noktasında bir boğazı var. Eğrilik tekilliği $R=0$ bu koordinatların dışında kalıyor. Dalga fonksiyonunun bir noktada sıfır olması ya da iki enerji eğrisinin uyuşmaması, buharlaşma sırasında üniterliğin bozulduğunu göstermez. [Sunum ve posterdeki kaynaklara](../further/sources.tr.md) bu gözle yeniden baktım.

[Altı taramayı karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#runs) · [Yeni hesabı çalıştır](../notebooks/radius-study.tr.ipynb) · [Sonuçlar ve yöntemler](../further/README.tr.md)

## 1. Bilinen bir spektrumla başlamak

[Osilatör defterinde](../workingcopyofharmonicosc.ipynb) alçaltma operatörünün sıfırdan farklı elemanları $n=1,\ldots,15$ için $a_{n-1,n}=\sqrt n$ biçiminde tanımlanıyor. Osilatör birimlerinde konum, momentum ve enerji operatörleri şöyle yazılıyor.

$$
Q=\frac{a+a^\dagger}{\sqrt{2}},\qquad
P=\frac{a-a^\dagger}{i\sqrt{2}},\qquad
H_1=\frac{P^2+Q^2}{2}.
$$

16 boyutlu matris dört kübite sığıyor. İlk köşegen elemanı $1/2$. Merdiven operatörlerini **karelerini almadan önce** 16 düzeyle sınırlayınca 15. düzeyden 16. düzeye geçiş kayboluyor. Bu yüzden son köşegen elemanı $15{,}5$ yerine $7{,}5$ çıkıyor. İki boyutlu denemede kullanılan $H_1\otimes I_{16}+I_{16}\otimes H_1$ operatörünün en küçük özdeğeri ise 1.

| Defterde kayıtlı hesap | Tek boyutta enerji |
| --- | ---: |
| Doğrudan köşegenleştirme | 0,500000 |
| Aer ile SPSA | 0,862305 |
| Aer ile SLSQP | 7,773438 |
| Bir önceki Aer sonucunun açılarıyla başlatılan durum vektörü hesabı, SLSQP | 0,500000093 |

Son iki satır, başlangıç açılarının ve enerjiyi hesaplama yönteminin önemini gösteriyor. Her satır tek bir çalıştırmaya ait. Yeni betik osilatörün bir ve iki boyuttaki temel durum enerjilerini yeniden hesaplıyor. İki optimizasyon yöntemini ise **yarıçapa bağlı model** üzerinde karşılaştırıyor.

## 2. Geometriden modele geçerken yapılan varsayım

Sunumun 7–9. slaytlarında Schwarzschild çözümü anlatılıyor. $G=c=1$ birimlerinde, sabit zamanlı uzaysal kesitte bir kürenin alanını $4\pi R^2$ yapan yarıçap $R$ ile izotropik yarıçap $\rho$ arasındaki ilişki şöyledir.

$$
\psi=1+\frac{M}{2\rho},\qquad R=\rho\psi^2,\qquad
\gamma_{ij}=\psi^4\delta_{ij}.
$$

$R=2M$ küresi $\rho=M/2$ değerine karşılık gelir. İzotropik koordinatın bu değerin iki yanında kalan dalları da $R\geq 2M$ aralığını kapsar ([Brügmann, bölüm 2](https://arxiv.org/pdf/gr-qc/9608050#page=4)). Bu nedenle koddaki yarıçap parametresinin küçük olması, tek başına kara deliğin iç bölgesine girildiğini göstermez.

Posterdeki “3+0” ifadesi burada, zaman evrimi izlenmeden uzaysal bir kesit üzerinde hesap yapıldığını anlatıyor. Uzaysal metriğin tersinde $\psi^{-4}$ çarpanı bulunur. Kodun kullandığı **dördüncü dereceden kök**, [Dhaulakhandi ve Behera’nın 5. denkleminden](https://arxiv.org/pdf/2112.15508#page=2) alınan bir model varsayımıdır. Yalnızca metriğin tersini almak bu ifadeyi vermez. [Kohli’nin kendi notu](https://arxiv.org/abs/1110.6204) da slaytlarda atıf yapılan geometrik yaklaşımın bir sınırına dikkat çekiyor.

$$
s=\frac12\left(1+\frac{M}{2r}\right)^{1/4},\qquad G=1,
$$

$$
H_5=s\left(\frac{P_x^2}{2}+\frac{P_y^2}{2}+\frac{P_z^2}{2}\right)=sK.
$$

Aşağıda $r$, kodda dışarıdan verilen tarama parametresi. Kod $G=1$ ve $M=5$ kullanıyor. Sunumda beş Güneş kütlesinden söz edilse de kodda Güneş kütlesinden model birimlerine veya enerjiden SI birimlerine dönüşüm bulunmuyor. Sayısal sonuçlar model birimlerinde veriliyor.

<a name="particle-action"></a>

### Parçacığın eyleminden hangi Hamiltonyen çıkıyor?

Kara deliğin kütlesini $M$, deneme parçacığının durgun kütlesini $\mu>0$ ile gösteriyorum. $p^2=\delta^{ij}p_i p_j$ kanonik momentum bileşenlerinin karelerinin toplamı. İzotropik koordinatlara geçmek için açılarla birlikte radyal değişkeni de dönüştürmek gerekiyor. Statik dış bölgede $\rho>M/2$ için [çizgi elemanı](https://arxiv.org/pdf/gr-qc/9608050#page=4)

$$
ds^2=-\alpha^2dt^2+\gamma_{ij}dx^i dx^j,\qquad
\alpha=\frac{1-M/(2\rho)}{1+M/(2\rho)},\qquad \gamma_{ij}=\psi^4\delta_{ij}.
$$

Koordinat zamanı $t$ ve $v^i=dx^i/dt$ ile çalışırsam göreli parçacık eylemi $S=-\mu\int d\tau$ olur. [Legendre dönüşümünü](https://arxiv.org/pdf/1508.06755#page=5) uyguladığımda

$$
L=-\mu\sqrt{\alpha^2-\gamma_{ij}v^iv^j},\qquad
H_t=p_iv^i-L=\alpha\sqrt{\mu^2+\psi^{-4}p^2}
$$

elde ederim. Bu, $t$ zamanına eşlenik klasik enerjidir. Yerel momentum küçükken ilk terimler $\alpha\mu+\alpha\psi^{-4}p^2/(2\mu)$ olur. Durgun kütleden gelen terim konuma bağlıdır. Korunan enerji $E$ sabitken izinli bölgedeki Jacobi metriği de $(E^2/\alpha^2-\mu^2)\gamma_{ij}$ olur [Gibbons, (2.11)](https://arxiv.org/pdf/1508.06755#page=6).

Uzaysal bir manifold üzerinde göreli olmayan bir parçacık seçmek ayrı bir problem. $L_{\rm sp}=\mu\gamma_{ij}\dot x^i\dot x^j/2$ ile başlarsam $H_{\rm sp}=\psi^{-4}p^2/(2\mu)$ bulurum. [Laplace–Beltrami sıralamasını](https://arxiv.org/pdf/hep-th/9602095#page=3) ve $\hbar=1$ seçimini kullanıp ek eğrilik terimi koymazsam uzaysal operatör skaler dalga fonksiyonu $f$ üzerine şöyle etki eder.

$$
\widehat H_{\rm sp} f=-\frac{1}{2\mu\psi^6}\nabla\cdot(\psi^2\nabla f),
\qquad dV=\psi^6d^3x .
$$

Türev, konuma bağlı $\psi$ çarpanına da etki ediyor. Bu yüzden eski matrisin önündeki üssü değiştirmekle yetinemem. [Çalıştırılmış defterde](../notebooks/hamiltonian-check.tr.ipynb) aynı $2{,}5<R/M<6$ kabuğunda, bu kez izotropik yarıçapta eşit aralıklı üçüncü bir ızgara kullanarak, her iki sınırda sıfır olan bir radyal dalga fonksiyonunu ele aldım. Duvarların yeri ve operatör sıralaması benim seçimim. Böylece düz uzay limitini bildiğim bir özdeğer problemini sınayabildim. Posterde böyle duvarlar yoktu.

## 3. Ayrık operatörü kurmak

12. slaytta ve [matrisleri kuran kodda](../hawkingrad.py#L22-L80) dört nokta kullanılıyor. $j,k=0,1,2,3$ için konum operatörü ve ayrık Fourier dönüşümü, momentum operatörünü belirliyor.

$$
Q_d=\sqrt{\frac{\pi}{8}}\operatorname{diag}(-2,-1,0,1),\qquad
F_{jk}=\frac{1}{2}e^{2\pi i jk/4},\qquad
P_d=F^\dagger Q_d F.
$$

$B=P_d^2$ olsun ve $I$ iki boyutlu birim matrisi göstersin. Aşağıdaki $16\times16$ boyutlu $K$ matrisi, özgün koddaki `HmtrxP` değişkenidir.

$$
K=\frac{B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B}{2}.
$$

$$
H(r)=s(r)K,\qquad s(r)=\frac12\left(1+\frac{5}{2r}\right)^{1/4}.
$$

$B$ her terimde **iki** kübit üzerinde etki ediyor. Soldan sayıldığında bu çiftler (1,2), (2,3) ve (3,4). Her birinde dört nokta bulunan üç bağımsız eksen için $4^3=64$ durum ve altı kübit gerekirdi. [Yeni hesap](../reproduction/model.py) özgün projenin dört kübitlik gösterimini koruyor.

Bunu kontrol etmek için aynı küre alanını veren iki izotropik koordinatı karşılaştırdım. $r=\rho$ alırsam

$$
\frac{dR}{d\rho}=1-\frac{M^2}{4\rho^2},\qquad R(\rho)=R\left(\frac{M^2}{4\rho}\right).
$$

$M=5$ için $R(1)=R(6{,}25)=12{,}25$. Oysa aynı iki noktada modelin verdiği enerjiler 0,134282 ve 0,106790. Kullandığım çarpan hangi dalda olduğuma bağlı. Enerjiyi yalnız kürenin alanından çıkaramıyorum. $\rho=2{,}5$ değerinin altında $\rho$ küçüldükçe $R$ büyüyor. $\rho=0{,}2$ için alan yarıçapı 36,45’e ulaşmış oluyor. Öte yandan $E_0(r)$, $r$ azaldıkça düzgün biçimde artıyor ve $r\ll M$ için $r^{-1/4}$ ile orantılı hâle geliyor. Bu iki bağıntıda da 1’in özel bir yeri yok.

### Kinetik enerji hangi sisteme ait?

`Px2_`, `Py2_` ve `Pz2_` adları Kartezyen bileşenleri çağrıştırıyor. Dört kübitli uzayda bu terimler kübit paylaşan üç çifte etki ediyor. $B$’yi Pauli bazında açınca her çift için şu ifadeyi buluyorum.

$$
B=\frac{\pi}{16}\left(3I_4+X\otimes I+2I\otimes X+2X\otimes X\right).
$$

$(+,+),(+,-),(-,+),(-,-)$ işaret çiftleri için özdeğerler sırasıyla $\pi/2,0,\pi/8,\pi/8$. Yalnız $(+,-)$ çiftinde sıfır elde ediyorum. Komşu iki çiftin aynı anda bu işaretleri alması imkânsız. Temel durumda üç beklenen değer $(0,\pi/8,0)$ oluyor. $K$ içindeki yarım çarpanıyla $\pi/16$ kalıyor. Dört düzeyli üç bağımsız yazmaçta ise bütün momentumları aynı anda sıfır seçebilirim. [İşaretleri değiştirerek dene.](https://tihulu.github.io/400-Project-METU/tr.html#paper)

Tek başına $K$’yı, parçacığın kütlesini birim aldığım bir kinetik enerji terimi olarak okuyorum. Ayrıca $s$ içinde de bir ½ olduğundan posterdeki ifade $M=0$ için $K/2$ veriyor. Diğer kütle $M$ arka plan geometrisine ait. Modelde bir parçacık türü tanımlamadım veya ızgaraya fiziksel bir dalga boyu ölçeği vermedim. Dört kübitte hazırladığım deneme durumuyla sonlu bir kinetik enerji operatörünün minimumunu arıyorum. Bu değer, kaynağın enerjisinden de yayılan bir kuantanın $\hbar\omega$ enerjisinden de farklı. [Makale karşılaştırmasında](../further/sources.tr.md) ve [ayrı ışıma hesabında](../further/hawking.py) hangi girdileri kullandığımı açıkladım.

## 4. Aynı problemi iki yoldan çözmek

**Pauli ayrışımı.** 13. slayttaki baz değişiminde, Pauli dizilerinin iz iç çarpımına göre dik olmasından yararlanılıyor. Dört kübitlik her $S$ dizisinin katsayısı $c_S=\operatorname{Tr}(SK)/16$. Olası 256 terimden [sekizinin katsayısı sıfırdan farklı](../reproduction/reference/pauli.csv). İndisler soldan sağa, Qiskit’in ekrana yazdığı $q_3q_2q_1q_0$ sırasını izliyor.

$$
\frac{32K}{\pi}=9I_{16}+X_1+3X_2+3X_3+2X_4+2(X_1X_2+X_2X_3+X_3X_4).
$$

**Kesin çözüm.** Her $X_j$ yerine onun $x_j=\pm1$ özdeğerini yazabiliriz. $(+,-,+,-)$ işaretleri için $9+1-3+3-2-6=2$ bulunur. [16 olasılığı tek tek denemek](../reproduction/test_model.py), bu değerin tek minimum olduğunu doğruluyor. Dolayısıyla $E_0(K)=\pi/16$. Temel durum tek kübit durumlarının tensör çarpımı olduğundan en düşük enerjiye ulaşmak için bu örnekte dolaşıklık gerekmiyor.

**Varyasyonel çözüm.** Devre, normu bir olan bir deneme durumu hazırlıyor. Klasik optimizasyon algoritması devredeki açıları değiştirerek şu beklenen değeri en aza indirmeye çalışıyor.

$$
E(\theta)=\langle\psi(\theta)|K|\psi(\theta)\rangle\geq E_0(K).
$$

[Yeni Qiskit hesabında](../reproduction/run.py) dört $R_y$ katmanı var. Aralarındaki üç CZ katmanının her biri tüm kübit çiftlerini bağlıyor. SLSQP yerel gradyan bilgisinden yararlanıyor. SPSA ise her adımda açıları rastgele seçilmiş bir doğrultuda iki zıt yönde değiştirerek enerjiyi yokluyor. Başlangıç açıları aynı, üst sınır iki yöntem için de 1.000 yineleme. SLSQP’nin fonksiyon toleransı $10^{-12}$. SPSA otomatik kalibrasyon kullanıyor.

Beklenen değerler durum vektöründen hesaplandığı için sonlu sayıda ölçüm yapmaktan kaynaklanan örnekleme gürültüsü yok. [B grafiği](../reproduction/reference/comparison-tr.svg), deneme noktaları dahil o ana kadar görülen en düşük hatayı izliyor. [Yeni karşılaştırmada](../further/README.tr.md) enerji hesabı sayısına ayrı bir üst sınır koydum ve sonlu örneklemeyi de denedim.

$s(r)>0$ olduğundan enerjiyi bu çarpanla ölçeklemek minimumu veren açıları değiştirmez. Bu nedenle her yöntemin bulduğu durum bütün yarıçaplarda yeniden kullanılıyor. Betik, analitik öngörüyü 39 bağımsız köşegenleştirme sonucuyla $10^{-12}$ mutlak toleransla karşılaştırıyor.

## Arşivdeki tarama

[Poster](../Project%20poster%20400.pdf) ve defterdeki doğrudan matris hesabı $K$ kullanıyor. [Koda girilen sekiz katsayı](../hawkingrad.py#L82-L89) ise $2K$ veriyor. Aynı katsayı farkı makalenin 5. denklemi ile [11 ve 12. denklemleri](https://arxiv.org/pdf/2112.15508#page=3) arasında da görülüyor. Buna ek olarak [döngü](../hawkingrad.py#L116-L121) her sonucu tekrar `Hp` değişkenine yazıyor. Böylece 0,1’den başlatılan bir taramanın $i$. adımında VQE’ye verilen operatör $2K\prod_{j=1}^{i}s(r_j)$ oluyor.

Burada $B_i=P_i^2$ ve $s=s(r)$. İçteki çarpanların kaybolduğu adımı iki operatörü alt alta yazarak görebilirsin.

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

2022 betiğinde `HmtrxP`, $K$ matrisini tutuyor. İlk çarpımdan önce `Hp` değişkeninin değeri $H_{12}/s=2K$. Bunu $s$ ile bir kez çarpınca $H_{12}$ elde ediyorum.

| $r$ | Poster modeli | Yalnızca iki kat katsayı | İki kat katsayı ve birikimli çarpım |
| ---: | ---: | ---: | ---: |
| 0,1 | 0,221689 | 0,443377 | 0,443377 |
| 1,0 | 0,134282 | 0,268563 | 0,044639 |
| 2,0 | 0,120239 | 0,240478 | 0,000500 |
| 3,9 | 0,111117 | 0,222233 | 0,000000018 |

Sütunlarda her operatörün **hesaplanmış en küçük özdeğeri** var. Kırmızı noktalar grafikten okunmadı. [Tarama testinde](../reproduction/test_model.py) yarıçapları ters sırada dolaştığımızda belirli bir yarıçap için yalnızca birikimli sonuç değişiyor. Yarıçap büyüdükçe poster modelinin öngörüsü $\pi/32$ değerine yaklaşıyor.

**15. slayttaki eğri uyumu.** Defterde Aer ile elde edilen SLSQP noktalarına $E=a(b+c/r)^{1/4}$ biçiminde bir eğri uydurulmuş. Yaklaşık değerler $a=0{,}808$, $b=-0{,}065$ ve $c=0{,}255$. Dördüncü kuvvet alındığında $E^4=a^4b+a^4c/r$ elde ediliyor. Dolayısıyla verilerden yalnızca iki bağımsız katsayı bileşimi belirlenebilir. Ayrıca $r=3{,}9$ civarında kök içi sıfıra yaklaşıyor ve sonrasında negatif oluyor. Defterde geçersiz üs alma uyarısı da kayıtlı. Bu uyum tek bir çalıştırmayı betimliyor, tarama dışına taşınabilecek bir fizik yasası vermiyor.

**Çarpanları hesaba katınca geriye ne kalıyor?** $r=0{,}2$ için ilk Aer taramasında SLSQP noktasını yaklaşık 1,84 okudum. Döngünün minimumu 0,424939. Durum vektörüyle yeniden optimizasyon yaptığım grafikte ise aynı nokta yaklaşık 0,427. [Örnekleri sabit tuttuğum deneyde](../further/README.tr.md) tepeyi yeniden elde edebildim. Kesin gradyanın normu 0,689 iken 16 açının tamamında sonlu fark sıfır çıktı. Eski taramanın ilk noktası bu denemeyle uyuşmuyor. Özgün çalıştırmanın ara adımları kaydedilmemiş.

Tersinirliği incelemek için [dört kübitin zaman evrimini](https://tihulu.github.io/400-Project-METU/tr.html#purity) hesapladım. İki kübitin saflığıyla dört kübitin birlikte ilk duruma dönme olasılığını karşılaştırdım. [Saçılma içinse](https://tihulu.github.io/400-Project-METU/tr.html#waves) ayrı bir klasik dalga denklemi çözdüm. Bu iki hesapta da ışınımın kuantum durumu ya da değişen bir kara delik kütlesi yok.

## Dosya rehberi

| Dosyalar | Hesapla ilişkisi |
| --- | --- |
| [İlk matrisler](../targethamiltonian.py), [tensör çarpımları](../tensor%20const.py), [bağlı osilatörler](../untitled4.py) | Osilatör çalışmasına uzanan baz, potansiyel ve tensör çarpımı denemeleri. |
| [Elle ayrışım](../harmonicoscilatordeneme.py), [VQE denemesi](../runhamiltonian.py) | İlk betik ham izleri hesaplıyor. İkinci betikte çalışan `H2_op` ifadesi $16H_1$ verdiğinden minimum 8. [Osilatör defteri](../workingcopyofharmonicosc.ipynb) ise $1/16$ çarpanını içeriyor ve PennyLane ile karşılaştırma sunuyor. |
| [Pauli defteri](../Qiskit-Pauli_decomposing.ipynb) | [osbama](https://github.com/osbama) tarafından eklenen tensör çarpımı, ölçüm ve Qiskit Operator Flow örnekleri. |
| [Yarıçap taraması](../hawkingradipytsim.ipynb) | Posterdeki grafikler Aer üzerinde $R_y$ ve CZ ile elde edilmiş. Her iki yöntemde de Aer’in bulduğu açılarla durum vektörü üzerinde ikinci bir optimizasyon yapılıyor. Defterde taramanın tüm sayısal dizileri yerine grafikler kayıtlı. |
| [Yarıçap betiği](../hawkingrad.py) | Ayrı bir devre denemesi. $R_x,R_y,R_z$ dönüşleriyle birlikte Aer aşamasında CZ, durum vektörü aşamasında CX kullanılıyor. |
| [SC18 klasörü](../simulating-mss-qc-on-quantum-computers-master/), [Mathematica kodu](../matmetcode.txt) | Osilatör ve kozmoloji modelleri için dış kaynaklar. Klasördeki Qiskit ACQUA ayarları ve sonuçları o projeye ait. |

**Neden ayrı bir çalıştırma betiği var?** Özgün defterler eski `opflow` ve `QuantumInstance` arayüzlerini kullanıyor. Yarıçap defterinde 30 ve 39 noktalı diziler karışıyor, bazı değişkenler önceki taramaların değerlerini taşıyor ve çalıştırılmamış son hücrede söz dizimi hatası var. Hücrelerin çalışma numaraları farklı oturumlara işaret ediyor. Yeni betik, arşivdeki iki grafiği hücreleri çalıştırmadan çıkarıyor. Matrisleri yeniden kurup kontrollü bir karşılaştırma yapıyor. Özgün rastgele ölçüm dizilerini birebir yeniden üretmek için yeterli kayıt bulunmuyor.

Ek okumalar · [Peruzzo ve çalışma arkadaşları, VQE](https://arxiv.org/abs/1304.3061) · [Joseph ve çalışma arkadaşları, ayrık kozmoloji modelleri](https://arxiv.org/abs/2105.13849) · [Çalıştırma komutları](../README.tr.md#sonuçları-yeniden-üret)
