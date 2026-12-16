# 2022’deki sonuçlarımı kaynaklarla karşılaştırdım

[English](sources.md) · [Yarıçap incelemesi](README.tr.md) · [Proje](../README.tr.md) · [Sunum](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Poster](../Project%20poster%20400.pdf) · [Türetim](../docs/model.tr.md)

**[Kaynak gözlemleri](observatory/README.md#source-bands)** · [29 ölçüm ve üst sınır](observatory/sources.csv) · [Karşılaştırmayı yeniden hesapla](../notebooks/source-bands.tr.ipynb). Veri kılavuzu her satırı yayınına, aygıtına, gözlem tarihine ve birimine bağlıyor. Farklı tarihlerde ölçülen [Cygnus X-1](https://arxiv.org/pdf/astro-ph/9910184#page=2) ve [Sgr A*](https://doi.org/10.3847/2041-8213/ac6675) milimetre akı yoğunluklarını Dünya’daki değerleriyle karşılaştırdım. Hawking tepesini ise her sistemin kütlesinden hesapladım.

Artık [iki parçacık Hamiltonyenini de türetiyorum](../further/hamiltonian.tr.md) ve [iki ızgarayı karşılaştırıyorum](../notebooks/hamiltonian.tr.ipynb). Aşağıda dördüncü dereceden kök posterdeki seçimi gösteriyor.

Sunumun üçüncü slaytında ve posterin özetinde, varyasyonel kuantum özdeğer çözücüsüyle (VQE) tahmin ettiğim temel durum enerjisinin yarıçapla nasıl değiştiğini sordum. Beni bu deneye yönelten, kuantum mekaniğinde tersinirlik ve bilgi kaybı üzerine sorulardı. Deneyde her yarıçap için sonlu boyutlu bir Hamiltonyenin beklenen değerini hesapladım. Aşağıdaki kontrolleri projeyi yeniden incelerken yaptım. Sayfa numaralarını verirken her PDF’in ilk sayfasını 1 olarak aldım.

5. denklemdeki enerjiyi 11’deki matrise ve 12’deki ölçüm katsayılarına kadar izliyorum. Pauli açılımı kendisine verilen matrisi koruyor. Fark 11. denklemde zaten var.

$$
H_5^{(d)}=sK,\qquad H_{11}=H_{12}=2sK
$$

[Denklemler ve deneyler](https://tihulu.github.io/400-Project-METU/tr.html#simulation-map) · [Sunumda aç](https://tihulu.github.io/400-Project-METU/tr.html#presentation-equations) · [Yöntemler ve çıktılar](../docs/model.tr.md#simulation-map)

## Hangi Hamiltonyenle hesap yaptım?

Posterin sol sütunundaki son denklem, Dhaulakhandi ve Behera’nın [1] çalışmasındaki [5. denklemle (s. 2)](https://arxiv.org/pdf/2112.15508#page=2) aynı. Sunumun 12. slaytında aynı çalışmanın [2. ve 3. sayfalarında, (6)–(10) numaralı denklemlerde](https://arxiv.org/pdf/2112.15508#page=3) verilen Fourier dönüşümünü kullandım. Katsayıları karşılaştırmak için şu gösterimi seçtim.

**6–10. denklemler.** $Q_d$ konum bazında köşegen. $F$ genlikleri momentum bazına taşıyor. Her iki indis de $0$’dan $N-1$’e kadar gidiyor.

$$
\begin{aligned}
(Q_d)_{jj}&=\sqrt{\frac{\pi}{2N}}\,(j-N/2),\\
F_{jk}&=N^{-1/2}e^{2\pi i jk/N},\quad P=F^\dagger Q_d F,\\
Q_d\big|_{N=4}&=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1).
\end{aligned}
$$

Dört nokta için ortak çarpanı dışarı alınca momentum matrisini şöyle yazabiliyorum.

$$
P=\frac{\sqrt\pi}{4\sqrt2}
\begin{pmatrix}
-1 & -1-i & -1 & -1+i\\
-1+i & -1 & -1-i & -1\\
-1 & -1+i & -1 & -1-i\\
-1-i & -1 & -1+i & -1
\end{pmatrix} .
$$

Karesini alarak $B$’yi elde ediyorum. Komşu kübit çiftlerinin her birine bu matrisin bir kopyasını yerleştiriyorum.

$$
\begin{aligned}
B&=(F^\dagger Q_d F)^2,\qquad s(r)=\tfrac12(1+M/(2r))^{1/4},\\
K&=\tfrac12(B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B).
\end{aligned}
$$

Burada $G=1$. [Kodda](../hawkingrad.py#L32-L63) dört noktalı bir ızgara ve $I=I_2$ birim matrisini kullandım. Her $B$ iki kübite etki ediyor. Üç kübit çifti ortak kübitler içerdiği için durum vektöründe 16 genlik var. Her birinde dört nokta bulunan üç bağımsız eksen için 64 genlik gerekirdi.

**5 ve 11. denklemler.** Yukarıdaki üç tensör çarpımına sırayla $B_x,B_y,B_z$ diyorum. Bunlar $P_x^2,P_y^2,P_z^2$ momentum karelerini temsil ediyor. $s(r)$ yerine kısaca $s$ yazıyorum.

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

| Karşılaştırdığım hesap | İlgili adımda kullanılan operatör | $M=5$, $r=1$ için kesin minimum |
| --- | --- | ---: |
| Poster, [1]’deki Denklem (5) ve [tam matrisle yaptığım hesap](../hawkingrad.py#L164-L170) | $s(r)K$ | 0,134282 |
| [1]’deki [Denklem (11) ve (12), s. 3](https://arxiv.org/pdf/2112.15508#page=3) ve [koda doğrudan yazdığım Pauli terimlerinin](../hawkingrad.py#L75-L89) bir kez ölçeklenmiş hâli | $2s(r)K$ | 0,268563 |
| 0,1’den başlayıp 0,1’lik adımlarla ilerleyen [özgün döngü](../hawkingrad.py#L115-L121) | $2K\prod_{j=1}^{i}s(r_j)$ | 0,044639 |

Denklem (5)’te her momentum bileşeninin karesi **köşeli parantezin içinde** ikiye bölünüyor. Denklem (11)’de bu bölenler yok. Örneğin Denklem (12)’de parantez içindeki birim matris terimlerinin katsayıları toplamı $9\pi/16$ ediyor. Bu, [$K$’daki katsayının](../reproduction/reference/pauli.csv) iki katı. Üstelik döngüde her adımda operatörün üzerine ölçeklenmiş hâlini yazmışım. Tablodaki sayılar üç operatörün de en küçük özdeğerlerini gösteriyor. Bu değerler optimizasyonun başarısından bağımsız.

<a name="normalization"></a>

### Hangi farkı hata olarak adlandırabilirim?

Momentum tanımını, kübit yerleşimini ve enerji birimini aynı tuttuğumda [arXiv:2112.15508v1](https://arxiv.org/abs/2112.15508v1) içinde (5)’ten (11)’e geçişte bir normalizasyon tutarsızlığı var. (8)’deki Fourier matrisi (10)’daki momentumu veriyor. (12)’deki on iki terim birleşince sekiz terim kalıyor ve (11) elde ediliyor. $s$ çarpanından önce boyuta bölünmüş iz $9\pi/32$’den $9\pi/16$’ya çıkıyor. Üniter bir baz değişimi izi değiştiremez. İki kat fark temel durum uzayını koruyor, her enerji aralığını ikiye katlıyor. Enerji birimi değiştirilseydi bu çarpan açıklanabilirdi. Bu adımda böyle bir dönüşüm göremedim.

$$
\begin{aligned}
\frac{1}{16}\operatorname{Tr}(H_5/s)&=\frac{9\pi}{32},\\
\frac{1}{16}\operatorname{Tr}(H_{11}/s)&=\frac{1}{16}\operatorname{Tr}(H_{12}/s)=\frac{9\pi}{16}.
\end{aligned}
$$

$x=r/(GM)=10$ için (5)’ten 0,099380, (12)’den 0,198759 elde ettim. [Şekil 4(b)](https://arxiv.org/pdf/2112.15508#page=6) sağ uçta yaklaşık 0,10’luk kırmızı referans ve 0,20 civarında mavi tahminler gösteriyor. Benim posterimde renkler ters. Bu yaklaşık uyumdan yazarların her çalıştırmada hangi operatörü kullandığını kesin olarak çıkaramam.

$$
E_5(x)=\frac{\pi}{32}\left(1+\frac{1}{2x}\right)^{1/4},\qquad E_{12}(x)=2E_5(x).
$$

Kendi döngümde en açık sınamayı $M=0$ veriyor. Fiziksel girdi aynıysa matris değişmemeli. Oysa $i=1$’den başlayınca $i$. adımın matrisi $2^{1-i}K$ oluyor. [Sıfır kütle deneyi](https://tihulu.github.io/400-Project-METU/tr.html#check) bu kod hatasını optimizasyona gerek kalmadan gösteriyor.

**Dördüncü dereceden kök** ayrı bir sorun. Makalenin atıf yaptığı [Kohli’de (8)–(11)](https://arxiv.org/pdf/1110.6204#page=3) ifadelerine baktım. (10)’da Laplasyenin önünde $\psi^{1/4}$ yazıyor. Laplasyeni yalnız bıraktığımda karşı tarafa $\psi^{-1/4}$ geçmesi gerekirken (11)’de $\psi^4$ yazılmış. Metrik imzasını değiştirmek bu uyuşmazlığı gidermez. [Parçacık eyleminden](../docs/model.tr.md#particle-action) yola çıkarak iki farklı modelde hangi ters metriğin, saatin ve kütlenin hesaba girdiğini gösterdim. [Posteri yeniden üretirken](../notebooks/hamiltonian-check.tr.ipynb) özgün ölçeği korudum.

$$
p^2=-\hbar^2\nabla^2,\qquad \hat H_K=-\tfrac12\psi^{1/4}p^2,\qquad H_5=+\tfrac14\psi^{1/4}p^2.
$$


Kohli’nin işaret seçimini aynı sembollerle yazayım. $\psi=1+M/(2\rho)$ ve $\nabla^2=\partial_x^2+\partial_y^2+\partial_z^2$. Uzay-zaman metriğinin uzaysal kısmındaki eksi işareti $H_K$’ye taşınıyor. Kuantum operatörüne geçerken $p_i=-i\hbar\partial_i$ koyuyorum.

$$
\begin{aligned}
(8)\quad d\ell_K^2&=-\psi^4(dx^2+dy^2+dz^2),\\
(9)\quad H_K&=-\tfrac12\psi^{1/4}(p_x^2+p_y^2+p_z^2),\\
(10)\quad \hat H_K&=+\tfrac12\psi^{1/4}\hbar^2\nabla^2 .
\end{aligned}
$$

Pozitif uzay metriği için $+\psi^4\delta_{ij}$ kullanıyorum. Tersinde $\psi^{-4}$ var, çünkü $\psi^{-4}\psi^4=1$. İşareti ve üssü ayrı ayrı sınamak gerekiyor.

Dalga fonksiyonuna $\chi$ diyorum, böylece metrikteki $\psi$ ile karışmıyor. İlk satır Kohli’nin basılı 11. denklemi. İkinci satırı $\hat H_K\chi=E\chi$ eşitliğini (10)’daki çarpana bölerek elde ediyorum.

$$
\begin{aligned}
(11)\qquad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{4}\chi,\\
(10)\ \Longrightarrow\quad \nabla^2\chi &= \frac{2E}{\hbar^2}\psi^{-1/4}\chi .
\end{aligned}
$$

## Makaleden ne aldım, kendim neyi sınadım?

Çıkış noktam Dhaulakhandi ve Behera’nın [*Quantum Simulation of Hawking Radiation Using VQE Algorithm on IBM Quantum Computer*](https://arxiv.org/abs/2112.15508) başlıklı ön baskısıydı. Posterde bu çalışmadaki enerji hesabını yeniden kurup bağımsız bir yoldan kontrol etmek istedim. Dördüncü dereceden kök, ızgara ve dört kübitli operatör makalede var. Benim inceleyebildiğim kısım, kullandığım iki operatörün ne kadar uyuştuğu, optimizasyon yönteminin sonucu nasıl etkilediği ve bu enerjiden hangi fiziksel sonuçları çıkarabileceğim.

| Soru | Dhaulakhandi ve Behera | 2022’deki hesabım |
| --- | --- | --- |
| Devrede neyi en aza indirdik? | Ön baskıda (12) ile verilen dört kübitli operatörün beklenen değeri | Aynı Pauli terimlerinden başladım. Döngümde ayrıca her adımın çarpanı bir sonrakine taşındı. |
| Neyi değiştirdik? | SPSA ile üç deneme devresi, kara delik kütlesi ve uzaklık | Posterde $M=5$ alıp $R_y$ ve CZ kapılı devrede SLSQP ile SPSA’yı karşılaştırdım. Betikte başka bir devre de denedim. |
| Yatay eksen neydi? | [Şekil 4b](https://arxiv.org/pdf/2112.15508#page=6) üzerinde $GM$ cinsinden uzaklık | Doğrudan `r` sayısı. $M=5$ ve $G=1$ için birimler uyumluysa `r=1`, 0,2 oranına karşılık geliyor. |
| Ne elde ettik? | Enerji tahminleri, ardından eğri uyumuyla ve kütleye bağlı bilinen bağıntılarla sıcaklık ve güç grafikleri | Matrisin minimumu, varyasyonel tahmin ve bir tarama için eğri uyumu. Önce harmonik osilatörün bilinen spektrumuyla hesabı sınadım. |

**Enerji hangi sisteme ait?** Makalede bu operatöre kara deliğin Hamiltonyeni deniyor. Benim kodda ona verebildiğim anlam daha sınırlı. Dört kübit, on altı genlikli bir durum vektörünü temsil ediyor. Terimler, kütlesi birim seçilmiş bir deneme parçacığının kinetik enerjisine benziyor. $M$ ise dışarıdan verdiğim kaynak kütlesi. Devrede kütleçekim alanının dinamik değişkenleri, foton sayısı veya kaynaktan aktarılan enerji yok. Hesaplayabildiğim nicelik, bu şekilde kodladığım kinetik enerji operatörünün en küçük özdeğeri. Daha yüksek çıkan tahminleri yorumlarken hazırladığım duruma, operatörün normalizasyonuna ve tahminin doğruluğuna bakıyorum.

### Sıcaklık hesabına bir kontrol

[V. bölümde ve Şekil 3–5’te](https://arxiv.org/pdf/2112.15508#page=5) yazarlar enerji değerlerine uydurdukları eğriden kütleyi bulup sıcaklık ve gücün kütleye bağlılığını kullanıyorlar. Sabit $r$ için $E=a(b+cM)^{1/4}$ yazarsam $ac\ne0$ koşulunda $M=((E/a)^4-b)/c$ elde ediyorum. Sabit $b$ terimini korumak gerekiyor. Dört kübitli referansta eğri uydurmadan da tersini alabiliyorum. Doğal birimlerde iki bağıntıyı yan yana yazayım.

$$
M=2r\left[\left(\frac{32E_5}{\pi}\right)^4-1\right],\qquad T_H=\frac{1}{8\pi M}.
$$

İlk bağıntı, yarıçapı ve normalizasyonu biliyorsam matrise verdiğim kütleyi geri veriyor. İkincisi için [Hawking’in sonucunu](https://doi.org/10.1007/BF02345020) ayrıca kullanmam gerekiyor. $(M,r)=(5,5)$ ve $(10,10)$ için matrisin tamamı aynı ve iki durumda da $E_5=0{,}108648$. Oysa sonsuzdaki Hawking sıcaklığı yarıya iniyor. Kütleyi sabit tutup yarıçap sürgüsünü oynatırsam da sonsuzdaki sıcaklık sabit kalıyor. Yerel bir termometrenin ne göstereceğini sormak için gözlemciyi ve alanın durumunu belirtmek gerekir. [Karşılaştırmada](https://tihulu.github.io/400-Project-METU/tr.html#paper) iki girdiyi birlikte ya da ayrı değiştirebilirsin. [Spektrum hesabında](https://tihulu.github.io/400-Project-METU/tr.html#hawking) ısıl dağılımı ayrıca veriyorum.

## Grafiklerden hangi sonuçları çıkarabilirim?

Sunumun 14. slaytında ve posterin sonuç bölümünde **Aer benzetimlerini** gösterdim. Solda SLSQP, sağda SPSA var. 15. slaytta $r=1$’in altındaki sapmalara dikkat çekmiştim. Eğriler bu değerin üstünde de birbirinden ayrılıyor. Sekiz Pauli terimi de $X$ bazında köşegen olduğundan 16 olası özdeğer kombinasyonunu tek tek kontrol edebiliyorum. Böylece $E_0(K)=\pi/16$ buluyorum. Posterdeki Hamiltonyen için temel durum enerjisi şu biçimi alıyor.

$$
E_0(r)=\frac{\pi}{32}\left(1+\frac{5}{2r}\right)^{1/4}.
$$

Bu fonksiyon tüm $r>0$ değerlerinde düzgün. Hamiltonyeni pozitif bir sayıyla çarptığımda temel durum değişmiyor. $r=1$’de bir eşik yok. Verilere eğri uydururken [1]’in [4. sayfasında, V. bölümde](https://arxiv.org/pdf/2112.15508#page=4) verilen $E=a(b+c/r)^{1/4}$ biçimini kullandım. Her iki tarafın dördüncü kuvvetini alınca $E^4=a^4b+a^4c/r$ elde ediyorum. Dolayısıyla veriden yalnızca $a^4b$ ve $a^4c$ çarpımlarını belirleyebiliyorum. 15. slaytta beş Güneş kütlesinden söz etmiştim. Kodda bu kütleyi model birimlerine dönüştüren bir adım bulunmadığı için sonuçları model birimleriyle veriyorum.

## Geometri ve bilgi kaybı sorusu

* **7. slayt.** [Mushotzky’nin ders notlarında, PDF’in 6. sayfasında](https://www.astro.umd.edu/~richard/ASTRO350/Astro350_2020_class08.pdf#page=6) olay ufkunun alansal yarıçapı $R=2GM/c^2$ olarak veriliyor. Kütleçekimsel kırmızıya kayma açıklaması, uzaktaki bir gözlemcinin sabit konumlardaki saatleri karşılaştırmasına dayanıyor.
* **8. slayt ve poster.** İki farklı yarıçapı aynı harfle göstermişim. [Brügmann’ın 4. sayfadaki (2)–(6) numaralı denklemleri](https://arxiv.org/pdf/gr-qc/9608050#page=4) geometrik birimlerde $R=\rho\psi^2$ ve $\psi=1+M/(2\rho)$ bağıntılarını veriyor. İzotropik koordinatın iki dalı da $R\geq2M$ bölgesini kapsıyor ve $\rho=M/2$’de birleşiyor. $\rho\to0$ iken $R\to\infty$ oluyor. Taramada $r$’yi dışarıdan verdiğim bir parametre olarak kullandım. Bu sayıyı küçülterek kara deliğe düşen bir parçacığın yörüngesini izleyemem.

$$
\begin{aligned}
\rho^2&=x^2+y^2+z^2,\quad \psi=1+\frac{M}{2\rho},\\
R&=\rho\psi^2,\qquad \alpha=\frac{1-M/(2\rho)}{\psi},\\
ds^2&=-\alpha^2dt^2+\psi^4(dx^2+dy^2+dz^2),\\
\gamma_{ij}&=\psi^4\delta_{ij},\qquad \gamma^{ij}=\psi^{-4}\delta^{ij}.
\end{aligned}
$$

* **9. slayt.** Kohli [3], [3. sayfadaki (8)–(10) numaralı denklemlerde](https://arxiv.org/pdf/1110.6204#page=3) konum gösterimine geçerken $\hbar^2\nabla^2$ teriminin önüne artı işareti koyuyor. Oysa $p^2=-\hbar^2\nabla^2$ olduğundan bu terimle posterdeki pozitif kinetik enerji teriminin işaretleri ters. Pozitif uzaysal metrik $\gamma_{ij}=\psi^4\delta_{ij}$ için ters metrik $\psi^{-4}\delta^{ij}$ çıkıyor. Bu yüzden [1]’deki dördüncü dereceden kökü bir model varsayımı olarak ele alıyorum.
* **3. slayt.** [Kohli, 5–6. sayfalarda](https://arxiv.org/pdf/1110.6204#page=5) dalga fonksiyonunun belirli koşullarda $r=0$’da sıfır olmasını tartışıyor. Yukarıdaki izotropik koordinatta $\rho\to0^+$ iken uzaysal kesitin öbür ucunda $R\to\infty$ oluyor. Özette dalga fonksiyonunun olay ufkunda sıfırlandığını söylerken bu savın ötesine geçmişim. [Kohli de eklediği notta](https://arxiv.org/abs/1110.6204) geometrik yaklaşımın sınırına işaret ediyor. Dalga fonksiyonunun tek bir noktada sıfır olması, üniterliğin bozulduğunu göstermeye yetmez. [Isıl ışımayı](https://doi.org/10.1007/BF02345020) veya [bilgi kaybını](https://doi.org/10.1103/PhysRevD.14.2460) sınamak için bu statik enerji hesabının ötesine geçip sistemin zaman içindeki evrimini ve ilgili gözlenebilirleri incelemem gerekir.

## Diğer kaynakları nasıl kullandım?

* **3–6. slaytlar.** [Joseph ve çalışma arkadaşları, s. 1–3](https://arxiv.org/pdf/2105.13849#page=3) [2] kuantum kozmolojisinde VQE kullanımını anlatıyor. [Microsoft Azure](https://azure.microsoft.com/en-us/overview/what-is-a-qubit/#introduction) [4] kübit kavramını tanıtıyor. Bu projede hesaplama hızında bir artış ölçmedim.
* **10. slayt.** 17. slaytta hem Mushotzky’nin hem Illinois Üniversitesi’nin ders notlarına [6] numarasını vermişim. Posterdeki [6], [Illinois Üniversitesi’nin notlarına, s. 1–3, Denklem (2)–(5)](https://courses.physics.illinois.edu/phys485/fa2015/web/variational.pdf#page=3) karşılık geliyor. [Toffoli’nin özgün ders notuna](http://www.physics.metu.edu.tr/~hande/teaching/741-lectures/lecture-01.pdf) [5] erişemedim. $H$ sabitken deneme durumunu değiştirdiğimde enerjinin beklenen değeri değişiyor. Bu değerin alt sınırı temel durum enerjisi.

Illinois ders notlarındaki türetimde $b_n$, deneme durumunun $H$’nin $n$. özdurumundaki genliği. Enerji, toplamı bir olan ve negatif değer almayan ağırlıklarla hesaplanan ortalama.

$$
\begin{aligned}
H|\psi_n\rangle&=E_n|\psi_n\rangle,\qquad E_n\ge E_0,\\
|\tilde\psi\rangle&=\sum_n b_n|\psi_n\rangle,\qquad \sum_n|b_n|^2=1,\\
\tilde E&=\langle\tilde\psi|H|\tilde\psi\rangle=\sum_n |b_n|^2 E_n\ge E_0 .
\end{aligned}
$$

* **11–13. slaytlar.** [Peruzzo ve çalışma arkadaşları, s. 2, Şekil 1](https://arxiv.org/pdf/1304.3061#page=2) ölçüm ve optimizasyon döngüsünü gösteriyor. 13. slayttaki ifadeyi düzelttiğimde bir $S$ Pauli dizisinin katsayısı $2^{-n}\operatorname{Tr}(SH)$ oluyor. İz içindeki çarpım olağan matris çarpımı. Dört kübitlik devrenin altında bunun **harmonik osilatör örneği** olduğunu belirtmiştim. Posterde $R_y$ ve CZ kapılarını anlattım. [Yarıçap taramasının kodunda](../hawkingrad.py#L125-L153) başka dönme ve dolanıklık kapılarını da denedim.
