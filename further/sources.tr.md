# 2022’deki sonuçlarımı kaynaklarla karşılaştırdım

[English](sources.md) · [Yarıçap incelemesi](README.tr.md) · [Proje](../README.tr.md) · [Sunum](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Poster](../Project%20poster%20400.pdf) · [Türetim](../docs/model.tr.md)

Sunumun üçüncü slaytında ve posterin özetinde, varyasyonel kuantum özdeğer çözücüsüyle (VQE) tahmin ettiğim temel durum enerjisinin yarıçapla nasıl değiştiğini sordum. Beni bu deneye yönelten, kuantum mekaniğinde tersinirlik ve bilgi kaybı üzerine sorulardı. Deneyde her yarıçap için sonlu boyutlu bir Hamiltonyenin beklenen değerini hesapladım. Aşağıdaki kontrolleri projeyi yeniden incelerken yaptım. Sayfa numaralarını verirken her PDF’in ilk sayfasını 1 olarak aldım.

## Hangi Hamiltonyenle hesap yaptım?

Posterin sol sütunundaki son denklem, Dhaulakhandi ve Behera’nın [1] çalışmasındaki [5. denklemle (s. 2)](https://arxiv.org/pdf/2112.15508#page=2) aynı. Sunumun 12. slaytında aynı çalışmanın [2. ve 3. sayfalarında, (6)–(10) numaralı denklemlerde](https://arxiv.org/pdf/2112.15508#page=3) verilen Fourier dönüşümünü kullandım. Katsayıları karşılaştırmak için şu gösterimi seçtim.

$$
\begin{aligned}
B&=(F^\dagger Q_d F)^2,\qquad s(r)=\tfrac12(1+M/(2r))^{1/4},\\
K&=\tfrac12(B\otimes I\otimes I + I\otimes B\otimes I + I\otimes I\otimes B).
\end{aligned}
$$

Burada $G=1$. [Kodda](../hawkingrad.py#L32-L63) dört noktalı bir ızgara ve $I=I_2$ birim matrisini kullandım. Her $B$ iki kübite etki ediyor. Üç kübit çifti ortak kübitler içerdiği için durum vektöründe 16 genlik var. Her birinde dört nokta bulunan üç bağımsız eksen için 64 genlik gerekirdi.

| Karşılaştırdığım hesap | İlgili adımda kullanılan operatör | $M=5$, $r=1$ için kesin minimum |
| --- | --- | ---: |
| Poster, [1]’deki Denklem (5) ve [tam matrisle yaptığım hesap](../hawkingrad.py#L164-L170) | $s(r)K$ | 0,134282 |
| [1]’deki [Denklem (11) ve (12), s. 3](https://arxiv.org/pdf/2112.15508#page=3) ve [koda doğrudan yazdığım Pauli terimlerinin](../hawkingrad.py#L75-L89) bir kez ölçeklenmiş hâli | $2s(r)K$ | 0,268563 |
| 0,1’den başlayıp 0,1’lik adımlarla ilerleyen [özgün döngü](../hawkingrad.py#L115-L121) | $2K\prod_{j=1}^{i}s(r_j)$ | 0,044639 |

Denklem (5)’te her momentum bileşeninin karesi **köşeli parantezin içinde** ikiye bölünüyor. Denklem (11)’de bu bölenler yok. Örneğin Denklem (12)’de parantez içindeki birim matris terimlerinin katsayıları toplamı $9\pi/16$ ediyor. Bu, [$K$’daki katsayının](../reproduction/reference/pauli.csv) iki katı. Üstelik döngüde her adımda operatörün üzerine ölçeklenmiş hâlini yazmışım. Tablodaki sayılar üç operatörün de en küçük özdeğerlerini gösteriyor. Bu değerler optimizasyonun başarısından bağımsız.

## Grafiklerden hangi sonuçları çıkarabilirim?

Sunumun 14. slaytında ve posterin sonuç bölümünde **Aer benzetimlerini** gösterdim. Solda SLSQP, sağda SPSA var. 15. slaytta $r=1$’in altındaki sapmalara dikkat çekmiştim. Eğriler bu değerin üstünde de birbirinden ayrılıyor. Sekiz Pauli terimi de $X$ bazında köşegen olduğundan 16 olası özdeğer kombinasyonunu tek tek kontrol edebiliyorum. Böylece $E_0(K)=\pi/16$ buluyorum. Posterdeki Hamiltonyen için temel durum enerjisi şu biçimi alıyor.

$$
E_0(r)=\frac{\pi}{32}\left(1+\frac{5}{2r}\right)^{1/4}.
$$

Bu fonksiyon tüm $r>0$ değerlerinde düzgün. Hamiltonyeni pozitif bir sayıyla çarptığımda temel durum değişmiyor. $r=1$’de bir eşik yok. Verilere eğri uydururken [1]’in [4. sayfasında, V. bölümde](https://arxiv.org/pdf/2112.15508#page=4) verilen $E=a(b+c/r)^{1/4}$ biçimini kullandım. Her iki tarafın dördüncü kuvvetini alınca $E^4=a^4b+a^4c/r$ elde ediyorum. Dolayısıyla veriden yalnızca $a^4b$ ve $a^4c$ çarpımlarını belirleyebiliyorum. 15. slaytta beş Güneş kütlesinden söz etmiştim. Kodda bu kütleyi model birimlerine dönüştüren bir adım bulunmadığı için sonuçları model birimleriyle veriyorum.

## Geometri ve bilgi kaybı sorusu

* **7. slayt.** [Mushotzky’nin ders notlarında, PDF’in 6. sayfasında](https://www.astro.umd.edu/~richard/ASTRO350/Astro350_2020_class08.pdf#page=6) olay ufkunun alansal yarıçapı $R=2GM/c^2$ olarak veriliyor. Kütleçekimsel kırmızıya kayma açıklaması, uzaktaki bir gözlemcinin sabit konumlardaki saatleri karşılaştırmasına dayanıyor.
* **8. slayt ve poster.** İki farklı yarıçapı aynı harfle göstermişim. [Brügmann’ın 4. sayfadaki (2)–(6) numaralı denklemleri](https://arxiv.org/pdf/gr-qc/9608050#page=4) geometrik birimlerde $R=\rho\psi^2$ ve $\psi=1+M/(2\rho)$ bağıntılarını veriyor. İzotropik koordinatın iki dalı da $R\geq2M$ bölgesini kapsıyor ve $\rho=M/2$’de birleşiyor. $\rho\to0$ iken $R\to\infty$ oluyor. Taramada $r$’yi dışarıdan verdiğim bir parametre olarak kullandım. Bu sayıyı küçülterek kara deliğe düşen bir parçacığın yörüngesini izleyemem.
* **9. slayt.** Kohli [3], [3. sayfadaki (8)–(10) numaralı denklemlerde](https://arxiv.org/pdf/1110.6204#page=3) konum gösterimine geçerken $\hbar^2\nabla^2$ teriminin önüne artı işareti koyuyor. Oysa $p^2=-\hbar^2\nabla^2$ olduğundan bu terimle posterdeki pozitif kinetik enerji teriminin işaretleri ters. Pozitif uzaysal metrik $\gamma_{ij}=\psi^4\delta_{ij}$ için ters metrik $\psi^{-4}\delta^{ij}$ çıkıyor. Bu yüzden [1]’deki dördüncü dereceden kökü bir model varsayımı olarak ele alıyorum.
* **3. slayt.** [Kohli, 5–6. sayfalarda](https://arxiv.org/pdf/1110.6204#page=5) dalga fonksiyonunun belirli koşullarda $r=0$’da sıfır olmasını tartışıyor. Özette dalga fonksiyonunun olay ufkunda sıfırlandığını söylerken bu savın ötesine geçmişim. [Kohli de eklediği notta](https://arxiv.org/abs/1110.6204) geometrik yaklaşımın sınırına işaret ediyor. Dalga fonksiyonunun tek bir noktada sıfır olması, üniterliğin bozulduğunu göstermeye yetmez. [Isıl ışımayı](https://doi.org/10.1007/BF02345020) veya [bilgi kaybını](https://doi.org/10.1103/PhysRevD.14.2460) sınamak için bu statik enerji hesabının ötesine geçip sistemin zaman içindeki evrimini ve ilgili gözlenebilirleri incelemem gerekir.

## Diğer kaynakları nasıl kullandım?

* **3–6. slaytlar.** [Joseph ve çalışma arkadaşları, s. 1–3](https://arxiv.org/pdf/2105.13849#page=3) [2] kuantum kozmolojisinde VQE kullanımını anlatıyor. [Microsoft Azure](https://azure.microsoft.com/en-us/overview/what-is-a-qubit/#introduction) [4] kübit kavramını tanıtıyor. Bu projede hesaplama hızında bir artış ölçmedim.
* **10. slayt.** 17. slaytta hem Mushotzky’nin hem Illinois Üniversitesi’nin ders notlarına [6] numarasını vermişim. Posterdeki [6], [Illinois Üniversitesi’nin notlarına, s. 1–3, Denklem (2)–(5)](https://courses.physics.illinois.edu/phys485/fa2015/web/variational.pdf#page=3) karşılık geliyor. [Toffoli’nin özgün ders notuna](http://www.physics.metu.edu.tr/~hande/teaching/741-lectures/lecture-01.pdf) [5] erişemedim. $H$ sabitken deneme durumunu değiştirdiğimde enerjinin beklenen değeri değişiyor. Bu değerin alt sınırı temel durum enerjisi.
* **11–13. slaytlar.** [Peruzzo ve çalışma arkadaşları, s. 2, Şekil 1](https://arxiv.org/pdf/1304.3061#page=2) ölçüm ve optimizasyon döngüsünü gösteriyor. 13. slayttaki ifadeyi düzelttiğimde bir $S$ Pauli dizisinin katsayısı $2^{-n}\operatorname{Tr}(SH)$ oluyor. İz içindeki çarpım olağan matris çarpımı. Dört kübitlik devrenin altında bunun **harmonik osilatör örneği** olduğunu belirtmiştim. Posterde $R_y$ ve CZ kapılarını anlattım. [Yarıçap taramasının kodunda](../hawkingrad.py#L125-L153) başka dönme ve dolanıklık kapılarını da denedim.
