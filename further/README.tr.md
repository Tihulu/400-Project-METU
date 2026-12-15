# Yarıçap 1’in altına inince enerji neden yükseldi?

[English](README.md) · [Proje](../README.tr.md) · [Adım adım Jupyter defteri](../notebooks/radius-study.tr.ipynb) · [Kaynaklarım ve slaytlara ilişkin düzeltmelerim](sources.tr.md)

[Isıl VQE defteri](../notebooks/hawking-vqe.tr.ipynb) · [Dört mod ve örnekleme defteri](../notebooks/modes.tr.ipynb) · [Deneyleri GitHub Pages’te aç](https://tihulu.github.io/400-Project-METU/tr.html#further)

[2022’deki sunumumun](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) 15. slaytında özellikle küçük yarıçaplardaki sapmalara dikkat çekmiştim. Grafiğe yeniden baktığımda üç ayrı etki görüyorum. **Mavi ve kırmızı eğriler için farklı operatörler kullanmışım. Kırmızı eğri tarama sırasına bağlı. Bazı deneme durumlarının enerjisi de kendi operatörlerinin alt sınırının epey üzerinde kalmış.** Posterdeki modelde $r=1$ noktasında bir eşik yok. $r$ değerini [izotropik koordinat](https://arxiv.org/pdf/gr-qc/9608050#page=4) olarak yorumlasam bile bu taramada boğaz $r=M/2=2{,}5$ noktasında.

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

[Karşılaştırma](https://tihulu.github.io/400-Project-METU/tr.html#normalization) · [Çalıştırılmış defter](../notebooks/normalization.tr.ipynb) · [İki slayt](https://tihulu.github.io/400-Project-METU/tr.html#presentation-normalization)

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

[Türetim ve sonuçlar](hamiltonian.tr.md) · [Etkileşimli karşılaştırma](https://tihulu.github.io/400-Project-METU/tr.html#hamiltonian) · [Python](hamiltonian.py) · [100 yarıçap](hamiltonian.csv) · [Yedi ızgara](shell.csv)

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

[30 noktalı ızgarada](hawking.csv) sayı spektrumu 0,08’de, enerji spektrumu 0,12’de en yüksek değerini alıyor. $wF_N$’nin 0,02 ile 0,60 arasındaki integrali için yamuk kuralıyla $M^2P_{\rm bant}=7{,}4011\times10^{-5}$, Simpson kuralıyla $7{,}4128\times10^{-5}$ buldum. Aradaki fark yalnızca sayısal integrasyonla ilgili. Kütle değişince fiziksel frekans aralığı da değişiyor. Daha yüksek açısal modları ve bant dışını toplama katmadım. Geometriyi sabit tuttum. Bu hesapta dört kübitten bulduğum enerji hiç kullanılmıyor. [Spektrumu incele](https://tihulu.github.io/400-Project-METU/tr.html#hawking) · [Kod ve kontroller](hawking.py)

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

[Çalıştırılmış defter](../notebooks/hawking-vqe.tr.ipynb) · [Kod](pair_vqe.py) · [Veri](pair_vqe.csv) · [Düzey sayısını değiştir](https://tihulu.github.io/400-Project-METU/tr.html#thermal-vqe) · [Testler](test_pair_vqe.py)

## 7 · Bazı değiştirince ne kazanıyorum?

Radyal kabuk için dört ayrı modun ve altı eşit ağırlıklı ikili süperpozisyonun enerjisini hesapladım. Matris gerçel ve simetrik olduğundan köşegen dışındaki elemanları doğrudan bulabiliyorum.

$$
|+\rangle_{ij}=\frac{|i\rangle+|j\rangle}{\sqrt2},\qquad H_{ij}={}_{ij}\langle+|H|+\rangle_{ij}-\frac{H_{ii}+H_{jj}}2.
$$

Dört modla 0,007884176710, 16 noktalı ızgaranın tamamında 0,007884175626 elde ettim. Hata, iki modlu VQE hatasının yaklaşık ellide biri. Ölçümde gördüğüm konumlarda örneklemeye dayalı köşegenleştirmeyi de denedim. 64 ölçümden sonra artık vektörüne bakarak iki konum eklediğimde çoğu kez tüm baza ulaştım. Yalnızca ortancayı verirsem kötü sonuçları gözden kaçırabilirim. [Ayrıntılı karşılaştırmada](modern.tr.md) yüzde 90’lık dilime de bakabilirsin. Bu hesapların hepsini yerel benzetimde yaptım.

[Defter](../notebooks/modes.tr.ipynb) · [Kod](modern.py) · [Veri](modern.csv) · [Ölçüm sayısını değiştir](https://tihulu.github.io/400-Project-METU/tr.html#sampling) · [Testler](test_modern.py)

<a name="dört-hesabı-yeniden-çalıştırma"></a>

<a name="beş-hesabı-yeniden-çalıştırma"></a>

## Hesapları yeniden çalıştırma

Deponun ana klasöründe [Python 3.12 ortamını](../notebooks/README.tr.md) etkinleştirip aşağıdaki komutları Bash’te çalıştır. Defter, depodaki CSV dosyalarını okur ve seçilen hesapları tekrarlar. Betikler dokuz tablonun tamamını ayrı bir klasörde yeniden üretir.

```bash
python -m pip install -r notebooks/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p results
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
python -m jupyterlab notebooks/radius-study.tr.ipynb
```

`--check` seçeneği, kayıtlı optimizasyon sonuçlarındaki açıları, olasılıkları, sayımları ve enerjileri Qiskit ve Fourier matrisiyle denetler. Ürettiğin dokuz tablonun satır sayılarını (100, 7, 216, 121, 13, 90, 30, 30, 9), enerjilerini ve artıklarını buradaki dosyalarla karşılaştırabilirsin. Son basamaklar ve optimizasyonun izlediği yol platforma göre değişebilir.
