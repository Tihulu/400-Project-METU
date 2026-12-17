# Schwarzschild geometrisinden esinlenen bir modelde deneme parçacığının temel durum enerjisinin varyasyonel kuantum yöntemiyle kestirimi

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · [English](README.md) · **Türkçe** · [Ana sayfa](../README.tr.md)

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [41 çalışmanın tamamı](../walkthroughs/) · [Kurulum](../walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 493 kod hücresinin çıktıları kayıtlı. Ground-state energy at fixed radius için [notebook’u aç](../walkthroughs/study/Ground-State-Energy.ipynb) veya [Python kodunu incele](../walkthroughs/study/Ground-State-Energy.py).

[Etkileşimli çalışma](https://tihulu.github.io/400-Project-METU/tr.html#study) · [Makale (İngilizce PDF)](paper/Ground-State-Energy.pdf) · [LaTeX kaynağı](paper/Ground-State-Energy.tex) · [Çalıştırılmış Türkçe defter](Ground-State-Energy.tr.ipynb)

## Temel durum enerjisi neden sıfırdan büyük?

Üç yönde de momentumu sıfır olan bir parçacığın kinetik enerjisi sıfır olurdu. Dört kübit kullandığımızda ise komşu momentum bileşenleri aynı kübiti paylaşır. Defterde bu kısıtın sonucu nasıl etkilediğini adım adım hesaplıyoruz.

1. **Tek yönden başla.** Dört noktalı bir ızgarada köşegen momentum matrisi $D$’yi Fourier matrisi $F$ ile başka bir bazda yazıp $P=F^\dagger D F$ elde ediyoruz. Karesini alınca $B=P^2$ oluyor. Dört boyutlu bu uzayı iki kübitle temsil edebiliriz.
2. **Üç yönü birleştir.** $B$’nin birer kopyasını $(q_3,q_2)$, $(q_2,q_1)$ ve $(q_1,q_0)$ kübit çiftlerine yerleştiriyoruz. Böylece $16\times16$ boyutlu kinetik enerji matrisini $K=(B_x+B_y+B_z)/2$ olarak kuruyoruz.
3. **Pauli terimlerini bul.** Dört kübitlik her Pauli dizisi $W$ için katsayıyı $\mathrm{Tr}(WK)/16$ ile hesaplıyoruz. Yalnızca sekiz katsayı sıfırdan farklı. Her terimde sadece birim operatör ve $X$ yer aldığı için tek bir ölçüm bazı yeterli.
4. **En düşük enerjiyi bul.** Bir çiftin enerjiye katkısı yalnızca $X$ özdeğerleri $(+1,-1)$ olduğunda sıfır olur. İki komşu çiftin bunu aynı anda sağlaması için ortak kübitin iki zıt işaret alması gerekirdi. Toplamı en aza indiren $(+1,-1,+1,-1)$ dizilimiyle $\lambda_{\min}(K)=\pi/16$ buluyoruz. Üç bağımsız çift kullansaydık bu değer sıfır olurdu.
5. **Yarıçapı değiştir.** Modelde $H=sK$ ve $s=\frac{1}{2}(1+M/(2r))^{1/4}$ alıyoruz. Bu ölçek çarpanı modelin bir varsayımı. $s>0$ olduğu için özvektörler ve enerji düzeylerinin sırası değişmiyor.

$$
E_0(r,M)=\frac{\pi}{32}\left(1+\frac{M}{2r}\right)^{1/4}.
$$

## Formülü nasıl sınıyoruz?

$M=5$ için yarıçapı 0,1’den 3,9’a kadar 0,1’lik adımlarla değiştiriyoruz. Tüm eğriyi bulmak için matrisi bir kez köşegenleştirmek yeterli. Devreyi bağımsız olarak sınamak için her yarıçapta varyasyonel kuantum özdeğer çözücüsünü (VQE) baştan çalıştırıyoruz. Simülatör ortalama enerjiyi doğrudan durum vektöründen hesapladığı için örnekleme gürültüsü oluşmuyor.

[Kayıtlı hesapta](../further/PHYS400-39-radius.csv) $r=1$ için enerji **0,134281723**. En büyük mutlak VQE hatası model birimleriyle $4{,}59\times10^{-13}$. Tabloda `dense` köşegenleştirme sonucunu, `vqe` devreyle bulunan en düşük enerjiyi, `abs_error` ikisi arasındaki mutlak farkı gösterir. Son basamaklar hesaplama ortamına göre değişebilir.

<a id="run"></a>

## Defteri çalıştır

Depo ana dizininde Python 3.12 kullan. macOS veya Linux’ta şu komutları çalıştır.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python -m jupyter lab study/Ground-State-Energy.tr.ipynb
```

Windows’ta PowerShell’i açıp ilk iki komutun yerine sırasıyla `py -3.12 -m venv .venv` ve `.\.venv\Scripts\Activate.ps1` kullan. JupyterLab’de **Run → Run All Cells** seçeneğiyle tüm hücreleri çalıştır. Hesaplar kendi bilgisayarında yürür. Kuantum işlemcisine bağlanman gerekmez.

## İki duvarı birlikte kaydırarak ne öğrenebiliriz?

Bu hesapta enerji yalnızca $M/r$ oranına bağlı. Kaynağın kütlesini iki katına çıkarmakla yarıçapı yarıya indirmek aynı sonucu veriyor. İkisini birden iki katına çıkarırsak enerji değişmiyor. [Küresel kabukta](https://tihulu.github.io/400-Project-METU/lab/tr.html) ise parçacık farklı yarıçaplarda bulunabiliyor. Dalga fonksiyonu iki duvarda da sıfır olmalı. Duvarları aralarındaki öz uzaklığı sabit tutarak birlikte kaydırmayı dene.

[Kabuk defteri](../lab/walkthrough.tr.ipynb) · [Alan modları ve dönme](../2026/README.tr.md) · [Kodun doğrulanması](../2022/README.tr.md)
