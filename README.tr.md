# Schwarzschild geometrisinden esinlenen bir modelde deneme parçacığının temel durum enerjisinin varyasyonel kuantum yöntemiyle kestirimi

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · [English](README.md) · **Türkçe**

**Yarıçap değiştiğinde deneme parçacığının temel durumu da değişir mi, yoksa yalnızca enerjisi mi değişir?**

Bu dört kübitlik modelde temel durum aynı kalır. Yarıçap küçüldükçe Hamiltonyenin tamamını çarpan pozitif katsayı büyür. Böylece en düşük enerji de artar. Bu enerjinin neden sıfırdan büyük olduğunu ise kübitlerin nasıl paylaşıldığı açıklar.

**[Yarıçapı değiştir](https://tihulu.github.io/400-Project-METU/tr.html#study)** · [Makaleyi oku (İngilizce PDF)](study/paper/Ground-State-Energy.pdf) · [Türkçe defteri aç](study/Ground-State-Energy.tr.ipynb)

## Hamiltonyenden temel duruma

1. **Parçacığı modelle.** Momentumun üç bileşeninin her biri için iki kübit kullanıyoruz. Komşu çiftler bir kübiti paylaştığı için toplam dört kübit yetiyor. Bileşenlerin karelerini toplayıp ikiye bölünce kinetik enerji operatörü $K$ elde ediliyor.
2. **Yarıçapı seç.** Kaynağın kütlesi $M$, yarıçap $r$ olsun. Modelde $H=sK$ ve $s=\frac{1}{2}(1+M/(2r))^{1/4}$ alıyoruz. Dördüncü dereceden kök bu modelin bir varsayımı.
3. **Matrisi Pauli terimlerine ayır.** Birim operatör ile Pauli $X$ operatöründen oluşan sekiz terimin ağırlıklı toplamı $K$’yı verir. İki komşu çift ortak kübitte zıt işaretler gerektirdiği için enerjileri aynı anda sıfır olamaz. Temel durum enerjisini $E_0=s\pi/16$ buluyoruz.
4. **Öngörüyü sına.** 39 yarıçapın her birinde devreyi bilgisayarda simüle ediyor, varyasyonel kuantum özdeğer çözücüsüyle (VQE) en düşük enerjiyi arıyoruz. Her sonucu aynı matrisin en küçük özdeğeriyle karşılaştırıyoruz.

$M=5$ ve $r=1$ için temel durum enerjisi model birimleriyle **0,134281723**. [39 gürültüsüz simülasyonda](further/PHYS400-39-radius.csv) iki yöntem arasındaki en büyük mutlak fark $4{,}59\times10^{-13}$ oldu.

## Parçacık hareket edebilirse ne değişir?

İlk hesapta yarıçap her adımda sabit bir parametre. [Küresel kabukta](https://tihulu.github.io/400-Project-METU/lab/tr.html#geometry) ise parçacık iki duvar arasında hareket edebiliyor. Duvarları aralarındaki öz uzaklığı sabit tutarak birlikte kaydırırsak temel durum enerjisi nasıl değişir?

Kabuk modeli bizi iki farklı soruya götürüyor.

- **[Eğri uzayda dalgalar](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr)** — Parçacığın yerine bir alan koyalım. İki boşlukta bazı dalgaların frekans oranları eşleşiyorsa bunları ayırt etmek için başka hangi dalgayı ölçmeliyiz?
- **[Kerr geometrisinde dönme](https://tihulu.github.io/400-Project-METU/2026/tr.html)** — Şimdi de dönen bir kaynağın yakınındaki parçacığı düşünelim. Parçacığın açısal momentumunu ters çevirirsek enerjisi nasıl değişir?

[Çalışmaları karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#studies) · [Tüm makaleleri oku](https://tihulu.github.io/400-Project-METU/tr.html#papers)

## Ölçümler ve ışıma

[Ölçüm planında](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan) devreyi kaç kez çalıştırdığımızın ölçüm hassasiyetini nasıl etkilediğini görebilirsin. [Hawking ışıması](notebooks/hawking-vqe.tr.ipynb) için ayrı bir alan hesabı gerekir. [Gözlemevinde](https://tihulu.github.io/400-Project-METU/observatory/tr.html#source-bands) öngörülen tepe frekanslarını teleskopların gözlem bantlarıyla karşılaştırabilirsin.

## Sonuçları yeniden üret

[Bilgisayarında çalıştır](study/README.tr.md#run) · [Ek komutlar](Reference.tr.md#sonuçları-yeniden-üret) · [Kaynaklar](https://tihulu.github.io/400-Project-METU/tr.html#resources) · [Teknik başvuru ve arşiv](Reference.tr.md)

## Lisans

Yazarın özgün katkıları [belirtilen kapsamda](Reference.tr.md#lisans) [AGPL-3.0-only](LICENSE) ile lisanslanmıştır. [Katkılar ve üçüncü tarafların lisans koşulları](Reference.md#third-party-material)
