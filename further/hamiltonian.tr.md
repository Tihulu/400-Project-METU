# Hamiltonyeni metrikten türetince ne değişiyor?

[English](hamiltonian.md) · [Çalıştırılmış defter](../notebooks/hamiltonian.tr.ipynb) · [Etkileşimli karşılaştırma](https://tihulu.github.io/400-Project-METU/tr.html#hamiltonian) · [Python](hamiltonian.py) · [CSV](hamiltonian.csv) · [Izgara testi](shell.csv)

9. slaytta metrikten doğrudan Hamiltonyene geçmişim. Kodumda üs $+1/4$, uzaysal metriğin tersinde ise $-4$. Kodu değiştirmeden önce hangi enerjiyi hesaplamak istediğimi netleştirmem gerekti.

$G=c=\hbar=1$ alıyorum. Kaynağın kütlesi model biriminde $M=5$. Spini sıfır olan deneme parçacığının kütlesini $m=1$ seçtim, geometriye geri etkisini ihmal ettim. Metrik imzam $(-,+,+,+)$. Önce posterde “3+0” dediğim uzaysal kesitin geometrisini ele aldım. Ardından uzaktaki gözlemcinin enerji dediği niceliği türettim. İki sorunun cevabı farklı.

## 1 · Hangi yarıçap?

Bir kürenin alanını $4\pi R^2$ yazıyorum. Uzay metriğini izotropik biçime getirmek için açısal ve radyal terimleri ayrı ayrı eşitliyorum. $f=1-2M/R$ için

$$
\frac{dR^2}{f}+R^2d\Omega^2
=\psi^4(d\rho^2+\rho^2d\Omega^2),
\qquad \frac{dR}{R\sqrt f}=\frac{d\rho}{\rho}
\quad (\rho>M/2).
$$

Seçtiğim sonsuzda $R/\rho\to1$ koşuluyla integrali alınca aşağıdaki bağıntılar çıkıyor. $R$’nin türevini alarak kontrol edebilirsin.

$$
\psi=1+\frac{M}{2\rho},\quad R=\rho\psi^2,\quad
\frac{dR}{d\rho}=1-\frac{M^2}{4\rho^2},\quad
\alpha=\frac{1-M/(2\rho)}{\psi},\quad \alpha^2=f.
$$

[Makalenin 1–3. denklemleri](https://arxiv.org/pdf/2112.15508#page=2) arasında bu ek yarıçap dönüşümüne ihtiyaç var. Yalnızca açılardan Kartezyen koordinatlara geçmek yeterli olmuyor. $\rho$ ve $M^2/(4\rho)$, [Schwarzschild köprüsünün](https://arxiv.org/pdf/gr-qc/0612097#page=3) iki yanında eşit alanlı küreler veriyor. İkisinde de $R\ge2M$. Zaman koordinatını kullanırken $\rho>M/2$ dış bölgesini seçtim. Eski taramada öbür taraftan da noktalar var.

## 2 · Uzaysal kinetik enerji

Bu üç boyutlu Riemann geometrisinde serbest bir parçacık ve yardımcı bir $\lambda$ evrim parametresi seçiyorum. Hızı $\gamma_{ij}=\psi^4\delta_{ij}$ ile ölçüyorum. Bu bölümde nokta $d/d\lambda$ demek.

$$
L_\Sigma=\frac{m}{2}\gamma_{ij}\dot x^i\dot x^j,\quad
p_i=m\gamma_{ij}\dot x^j,\quad
\dot x^i=\frac{\gamma^{ij}p_j}{m}.
$$

$$
H_\Sigma=p_i\dot x^i-L_\Sigma
=\frac{\gamma^{ij}p_i p_j}{2m}
=\psi^{-4}\frac{\delta^{ij}p_i p_j}{2m}.
$$

Ters metriğin $\gamma^{ik}\gamma_{kj}=\delta^i{}_j$ sağlaması gerekiyor. VQE makalesinin atıf verdiği [Kohli’nin 8–9. denklemlerinde](https://arxiv.org/pdf/1110.6204#page=3) de dördüncü dereceden kök yazıyor. İşaret seçimi $\psi^{1/4}\psi^4=1$ eşitliğini sağlayamaz. Bu uzaysal hesap posterdeki soruyu açıkça seçtiğim kinetik enerji modeli içinde yanıtlıyor.

## 3 · Sonsuzdaki gözlemci hangi enerjiyi ölçer?

Şimdi zaman olarak Schwarzschild koordinatı $t$’yi kullanıyorum. Zamansı bir dünya çizgisinde $S=-m\int d\tau$ eylemi aşağıdaki Lagrange fonksiyonunu veriyor. Burada $v^i=dx^i/dt$.

$$
D=\sqrt{\alpha^2-\gamma_{ij}v^iv^j},\quad L_t=-mD,\quad
p_i=\frac{m\gamma_{ij}v^j}{D},\quad
p_i v^i-L_t=\frac{m\alpha^2}{D}.
$$

Hızı yok ederek ya da $g^{\mu\nu}p_\mu p_\nu=-m^2$ koşulunun pozitif enerjili dalını seçerek aynı sonuca ulaşıyorum. Parçacık kütlesini geri koyduğumda bu, kayma vektörü sıfırken [Bacchini ve arkadaşlarının 12. denklemiyle](https://arxiv.org/pdf/1801.02378#page=5) uyuşuyor.

$$
E_\infty=-p_t=\alpha\sqrt{m^2+2mH_\Sigma},\qquad
\Delta E_\infty=E_\infty-\alpha m
=\alpha H_\Sigma+O(H_\Sigma^2/m).
$$

Bu, durgun kütleyi de içeren korunumlu klasik enerji. Yerel karşılaştırma için aynı yarıçapta duran bir parçacığın enerjisini çıkarıyorum. Fiziksel momentum $p_{\rm loc}^2=\gamma^{ij}p_ip_j$ sabit tutulursa yerel kinetik enerji de sabit kalır. Eski ızgaram koordinat momentumlarını sabit tutuyor. Eğrinin şekli bu seçime bağlı.

## 4 · Basılı Pauli katsayılarını elde edebiliyor muyum?

[9–12. denklemlerdeki](https://arxiv.org/pdf/2112.15508#page=3) dört noktayı kullanıyorum. $F_{jk}=e^{2\pi ijk/4}/2$ ve $Q=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1)$ ile momentum $P=F^\dagger QF$. Burada posterdeki **ortak kübitli** çiftleri koruyorum.

$$
B=P^2,\quad K=\tfrac12(B_{32}+B_{21}+B_{10}),\qquad
c_W=2^{-4}\operatorname{Tr}(WK).
$$

10. denklemdeki momentum matrisi bu Fourier tanımıyla uyuşuyor. 5. denklemdeki iç bölümler 11. denklemde kayboluyor. 12. denklemdeki Pauli açılımı 11 ile tutarlı. [Eski betiğimdeki](https://github.com/Tihulu/400-Project-METU/blob/main/hawkingrad.py#L80-L89) sekiz sayıyı metin olarak okudum. Burada eski betiği çalıştırmıyorum.

$$
H_5=\tfrac12\psi^{1/4}K,\quad H_{11}=H_{12}=\psi^{1/4}K,\quad
T_{\rm grid}=\psi^{-4}K/m .
$$

Üç ifadede de yarıçap dışarıdan verilen bir sayı. Düz uzay limitinde $m=1$ ile sırasıyla $K/2,K,K$ elde ediyorum. Sonuncusu yerel katsayıyı sınamak için. Dalga fonksiyonu boyunca metrik değişimini henüz içermiyor.

## 5 · Her yarıçapta aynı 16 genlik

Özgün 39 yarıçapta her matrisi ayrı köşegenleştirdim ve taramayı 10’a kadar uzattım. Yalnızca loop_min sütununda eski döngünün önceki çarpanlarını taşıyorum. $K$’nin minimumu $k_0=\pi/16$. $\rho>M/2$ için bu momentumdaki göreli enerjiyi de hesaplıyorum. Diğer noktalarda bu sütun boş.

$$
E_5=\psi^{1/4} k_0/2,\quad E_{12}=2E_5,\quad
T_0=k_0/(m\psi^4),\quad E_{\infty,0}=\alpha\sqrt{m^2+2mT_0}.
$$

| $\rho$ | $R$ | $E_5$ | $E_{12}$ | $T_0$ | $E_{\infty,0}$ |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 36.45 | 0.18818428 | 0.37636856 | 0.00000591 | — |
| 1 | 12.25 | 0.13428172 | 0.26856345 | 0.00130845 | — |
| 2.5 | 10 | 0.11675014 | 0.23350027 | 0.01227185 | — |
| 3 | 10.08333 | 0.11423791 | 0.22847582 | 0.01738058 | 0.09247565 |
| 5 | 11.25 | 0.10864824 | 0.21729649 | 0.03878509 | 0.34602026 |

1’den 0,2’ye inince poster eğrim %40,1 yükseliyor, uzaysal değer ise 221,3 kat küçülüyor. Bu dalda $\rho$ küçüldükçe küre büyüyor. Sabit koordinat ızgarası daha küçük fiziksel momentumları örnekliyor. İki eğride de kuantum mekaniğinin bozulduğunu gösteren bir bulgu yok.

## 6 · VQE bu farkı görür mü?

$K$’nin her pozitif katında aynı varyasyonel durumu kullanabilirim. Dört $R_y$ açısını ideal Qiskit durum vektörleriyle bir kez optimize edip sonucu her noktada üç matrisle sınadım. Bir çiftin sıfır enerjiye inmesi için $X$ işaretleri $(+,-)$ olmalı. Dört kübitte iki dış çifti sıfırlayınca ortada $\pi/8$ kalıyor. Üç eksene ikişer kübit verdiğimde üçü birden sıfıra inebilir. Bu altı kübitli kontrol, yalnızca katsayıyı değiştirerek evrensel bir pozitif temel durum enerjisi elde edemeyeceğimi gösteriyor.

$$
E(\theta)=\langle 0000|U^\dagger K U|0000\rangle,\qquad
K_6=\tfrac12(B\otimes I_4\otimes I_4+I_4\otimes B\otimes I_4+I_4\otimes I_4\otimes B).
$$

## 7 · Metrik dalga fonksiyonu boyunca değişirse

Uzaysal metriğin hacim ölçüsüyle birlikte en yalın Laplace–Beltrami kinetik operatörünü seçtim. Konuma bağlı bir katsayıyla çarpma ve türev alma işlemlerinin sırası genel olarak sonucu değiştiriyor. Diverjans biçimi bir sıralama seçiyor ve belirlediğim duvarlarda simetrik bir operatör veriyor.

$$
\hat H_\Sigma=-\frac{1}{2m\sqrt{\gamma}}\partial_i
(\sqrt{\gamma}\gamma^{ij}\partial_j)
=-\frac{\psi^{-6}}{2m}\nabla\cdot(\psi^2\nabla),\qquad
dV=\psi^6 d^3x .
$$

u|^2 ds$. Since $R'=\sqrt f$ and $R''=M/R^2$, the radial operator is|Dış bölgede öz radyal uzaklığı $ds=dR/\sqrt{1-2M/R}$ ile ölçüyorum. Kesitte metrik $ds^2+R(s)^2d\Omega^2$ biçimine geliyor. Sıfır açısal momentum için $\Phi=u(s)Y_{00}/R(s)$ yazınca normun karesi $\int |u|^2 ds$ oluyor. $R'=\sqrt f$ ve $R''=M/R^2$ kullandığımda

$$
\frac1{R^2}\frac{d}{ds}\left(R^2\frac{d}{ds}\frac{u}{R}\right)
=\frac1R\left(u''-\frac{R''}{R}u\right),
\qquad H_u=\frac1{2m}\left[-\frac{d^2}{ds^2}+\frac{M}{R(s)^3}\right].
$$

Ayrık bir deneme spektrumu elde etmek için $R_a=2{,}5M$ ve $R_b=6M$ noktalarında $u=0$ koşuluyla iki yansıtıcı duvar seçtim. İkisi de ufkun dışında. Duvarların konumu, aralarındaki uzaklık ve $m$ sonucu etkiliyor. Bunları shell fonksiyonunda değiştirebilirsin. Artık ayrı bir sınır değer problemi çözüyorum. Bir sonraki bölümdeki sayının poster enerjisinden farkı bir hata tahmini olarak kullanılamaz.

$$
s(R)=\sqrt{R(R-2M)}+2M\operatorname{arcosh}\sqrt{R/(2M)},\quad
L=s(R_b)-s(R_a),\quad h=L/(N+1).
$$

## 8 · Aynı bölge, iki farklı ızgara

Bağımsız bir kontrol için eşit aralıklı $R$ ızgarasında akıyı yarım adımlarda hesaplıyorum. Ağırlık $w=R^2/\sqrt f$. $A\Phi=E W\Phi$ yazıp $W^{-1/2} A W^{-1/2}$ matrisini köşegenleştiriyorum. Öz uzaklık ızgarasında $u$ için ikinci fark kullanıyorum. İki hesapta da fiziksel duvarlar aynı. Düz uzayda karşılaştırma için öz uzunluğu $L$ sabit tutuyorum.

$$
-\frac{1}{2m}\partial_R(R^2\sqrt f\,\partial_R\Phi)=E w\Phi,\quad
E_{\rm flat}=\frac{\pi^2}{2m L^2}.
$$

1.024 iç noktada 0,0079056764 ve 0,0079056801 buluyorum. Çözünürlüğü iki katına çıkarınca fark yaklaşık dörtte bire iniyor. Bu genişlikteki düz uzay değeri 0,0075565903. Yaklaşık %4,62’lik artış, pozitif $M/R^3$ terimiyle uyumlu.

## 9 · Dalga fonksiyonunun biçimini değiştiren bir VQE

16 iç noktalı bölgede düz uzay kutusunun ilk iki sinüs modunu karıştırıyorum. 0. kübitte bir dönüş ve ardından ayrık sinüs dönüşümü durumu hazırlıyor. İdeal durum vektöründe 31 Pauli teriminin beklenen değerini tek bir açıya göre en aza indiriyorum. Yoğun sinüs matrisi bu küçük hesap için elverişli. Ölçeklenebilirlik iddiasında bulunmuyorum.

$$
S_{jk}=\sqrt{\frac{2}{17}}\sin\frac{\pi jk}{17},\qquad
u_\theta=\cos(\theta/2)S_1+\sin(\theta/2)S_2,\qquad 1\le j,k\le16.
$$

Optimizasyonu iki modlu izdüşümü doğrudan çözerek sınadım. VQE sonucu 0,0078842298. Bu, aynı 16 noktadaki kesin minimum 0,0078841756’nın yaklaşık $5{,}41\times10^{-8}$ üzerinde. Izgarayı sıklaştırınca değer yaklaşık $2{,}15\times10^{-5}$ değişiyor. Burada ızgaranın etkisi kalan varyasyon hatasından daha büyük.

## Ne öğrendim?

VQE verdiğim matrisi çözebiliyor. Hangi metriği, saati, kübit düzenini veya sınır koşulunu kastettiğime karar veremiyor. İki kat fark basılı denklemler arasında cebirsel bir tutarsızlık. Dördüncü dereceden kök için ayrıca fiziksel bir gerekçe gerekiyor. Yazarların her grafikte hangi ifadeyi kullandığını bu karşılaştırmadan çıkaramam.

Bu iki parçacık hesabından Hawking akısı çıkmıyor. [Ayrı ışıma hesabında](https://tihulu.github.io/400-Project-METU/tr.html#hawking) yayılan bir alan, açık saçılma problemi ve girdi olarak ısıl doluluk kullanıyorum. İki yansıtıcı duvar arasındaki durağan durumla buharlaşmada bilgi kaybını sınayamam.

## Hesabı tekrarla

Deponun tamamını indirip ana klasörde Python 3.12 ortamında çalıştır. Betik iki tabloyu çıktı klasörüne yazar ve ideal VQE kontrolünü ekrana basar.

~~~bash
python -m pip install -r reproduction/requirements.txt
python further/hamiltonian.py --out results
python -m unittest discover -s further -p test_hamiltonian.py
~~~
