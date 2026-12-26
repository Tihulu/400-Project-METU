# Eğri uzayda parçacıklar ve dalgalar

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · [English](README.md) · **Türkçe**

[10 etkileşimli çalışma](https://tihulu.github.io/400-Project-METU/tr.html#contents) · [8 makale ve siteleri](https://tihulu.github.io/400-Project-METU/tr.html#papers) · [Düzeltilmiş VQE](https://tihulu.github.io/400-Project-METU/tr.html#study) · [42 çalışmada ara](https://tihulu.github.io/400-Project-METU/tr.html#all-studies)

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [42 çalışmanın tamamı](walkthroughs/) · [Kurulum](walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 512 kod hücresinin çıktıları kayıtlı. Kerr–Newman spectral barriers için [notebook’u aç](walkthroughs/2026/spectral-barriers/Spectral-Barriers.ipynb) veya [Python kodunu incele](walkthroughs/2026/spectral-barriers/Spectral-Barriers.py).

## Yeni çalışma · SU(2) kafesinde kütle aralığı · Açık plaket zincirleri

**[Zinciri incele](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/index.html?lang=tr)** · [Taslak (PDF, 21 sayfa)](2026/yang-mills-su2/SU2-Gap-Note.pdf) · [Çalıştırılmış defter (19 adım)](2026/yang-mills-su2/SU2-Walkthrough.ipynb) · [Python](2026/yang-mills-su2/SU2-Walkthrough.py) · [Kod ve veri](2026/yang-mills-su2/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/yang-mills-su2.zip)

**Tüm zincir uzunlukları ve bağlaşımlar için ortak bir pozitif alt sınır var mı?** Yan yana $N$ karenin oluşturduğu, uçları açık $1\times N$ şeridi $\eta=1$ için inceliyoruz. Bağ spinlerine üst sınır koymuyoruz. Her sabit $N$ için tüm $x=g_0^2>0$ değerlerinde $a\Delta_N\ge b_N>0$ elde ediyoruz. Zincir uzadıkça $b_N$ sıfıra yaklaşıyor. Tüm bağlaşımlarda üç kare için $a\Delta_3\ge 3/4$, dört kare için $a\Delta_4\ge 1/8$ elde ediyoruz.

$x\ge 10/3$ olduğunda $a\Delta_N\ge 291x/400$ sınırı her $N$ için geçerli. Zayıf bağlaşımda $a\Delta_N\ge 1$ sonucunu zincir uzadıkça daralan $0<x\le 10^{-6}/N^4$ aralığında elde ediyoruz. Hem $N$’den hem de $x$’ten bağımsız pozitif bir alt sınır henüz kanıtlanmadı. Süreklilik limitinde kütle aralığı sorusu da açık.

## Kerr–Newman modlarını kuantum algoritmalarıyla bulmak neden zor?

**[İki mod ailesini karşılaştır](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/)** · [Makale](2026/spectral-barriers/Spectral-Barriers.pdf) · [Bir aramayı adım adım izle](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/#replay) · [Çalıştırılmış notebook](2026/spectral-barriers/Spectral-Barriers.ipynb) · [Kod ve veriler](2026/spectral-barriers/) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/Spectral-Barriers.zip)

Radyal koordinatları değiştirmek, küçük bir tekil değeri ayırt etmeyi kolaylaştırırken hazırlanan kuantum durumunun ilgili tekil vektörle örtüşmesini azaltabiliyor. Bu etkiyi elektrik yüklü ve dönen bir kara delik için **2.880 simüle edilmiş aramada** inceledik.

Altı yeni spin değerinde mod ailesine göre yöntem seçmek ortalama mantıksal CNOT sayısını **%31,82** azalttı. %1 toleransta kütleçekim ağırlıklı dalda 15 başarı kaybettik, elektromanyetik ağırlıklı dalda 27 başarı kazandık. Toplamdaki 524/576 → 536/576 değişimi belirsizlik içinde kaldı. %0,1 toleransta başarı sayısı 74’ten 142’ye yükseldi. Klasik çözücü 12 koşulun tamamında iki hedefe de ulaştı. **Kuantum avantajı gösterilmedi.**

[İspatlar ve varsayımlar](2026/spectral-barriers/PROOFS.md) · [Literatür karşılaştırması](2026/spectral-barriers/RELATED-WORK.md) · [İstatistiksel kontroller](2026/spectral-barriers/VALIDATION.md) · [Araştırma kaydı](2026/research-notes/2026-12-17/)

## Kerr devre maliyeti ve ölçeklenebilirlik

**[Etkileşimli crossover araştırması](https://tihulu.github.io/400-Project-METU/2026/crossover/)** — SVD kullanmayan üç köşegenli kodlama, 32 satırda 455 yerine 248 CNOT ve 64 satırda 1.847 yerine 464 CNOT kullanıyor. Karşılaştırılan devreler sırasıyla bir ve iki yardımcı kübit kullanıyor. 864 ana arama, 96 ek ölçüm aralığı denemesi ve 480 tam sonlu matris araması ideal binom örneklemesiyle gerçekleştirildi. Ayrı 20 devre Qiskit Aer'de çalıştırıldı. Klasik Leaver çözümü yaklaşık 1 ms sürdü. Devre maliyetinde crossover gözlendi, toplam hesaplama süresinde kuantum avantajı gösterilmedi.

[İngilizce makale](2026/crossover/paper/Crossover.pdf) · [Çalıştırılmış notebook](2026/crossover/Crossover.ipynb) · [Kod ve veriler](2026/crossover/) · [Tam ZIP](https://tihulu.github.io/400-Project-METU/2026/crossover/Kerr-Crossover.zip)

**Yeni çalışma** · [İki kübitle Kerr titreşim modlarını aramak](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html)

Birleşmeden sonra kalan kara delik hangi frekanslarda titreşir? GW250114 için seçilen kütle ve spinde iki modun frekansları **247,53 ve 241,84 Hz**. İlk üstton, temel moddan yaklaşık üç kat hızlı sönüyor. [İki kübitlik simülasyonu](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html#data) LIGO–Virgo–KAGRA’nın yayımladığı sonuçlarla karşılaştırdık. Ham dedektör verilerine yeniden model uydurmadık.

Algoritma denklemi çok küçük bir hatayla çözüp yine de başka bir modu bulabiliyor. [Spini 0,85’ten 0,90’a çıkar](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html#tracking), sonra 0,875 ara adımını dene. Çözüm 222’den hedeflenen 221 moduna geçiyor.

[Etkileşimli çalışma](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html) · [İngilizce makale](2026/ringdown/paper/Ringdown.pdf) · [Jupyter defteri](2026/ringdown/Ringdown.tr.ipynb) · [Kod ve sayımlar](2026/ringdown/README.tr.md) · [Tam ZIP](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/2026/ringdown/Kerr-Ringdown.zip)

## Parçacıktan kütleçekim dalgalarına

İlk deneyde $H(r)=s(r)K$ ve $s(r)>0$. Bütün enerjiler aynı katsayıyla çarpıldığı için özdurumlar ve enerji oranları, geometrinin dalga fonksiyonu boyunca nasıl değiştiğini gösteremiyor. Sonraki deneylerde uzaysal modeli değiştirip hangi farkları ölçebileceğimizi sınadık.

| Deney | Ne değişiyor? | Sonuç |
|---|---|---|
| [Sabit yarıçapta parçacık](#ground-state) | Dört kübitlik modelde yarıçapı değiştiriyoruz. | 39 hesabın hepsi aynı enerji ölçeklemesini izliyor. |
| [Küresel kabuk](https://tihulu.github.io/400-Project-METU/lab/tr.html#geometry) | İki duvarı aralarındaki öz uzaklığı sabit tutarak taşıyoruz. | 16 noktalı ızgarada temel enerjinin düz uzay değerini aşma oranı %5,70’ten %0,10’a düşüyor. |
| [Duran dalgalar](https://tihulu.github.io/400-Project-METU/2026/cavities/?lang=tr) | Farklı geometrilerde iki radyal frekans oranını eşleştiriyoruz. | Genişlik bilinirken ve simüle frekans hatası %0,03 iken dipol modu iki örnek çifti %91,5 ve %73,0 dengeli doğrulukla ayırt ediyor. |
| [Kerr geometrisinde parçacık](https://tihulu.github.io/400-Project-METU/2026/tr.html) | Açısal momentumu ters çeviriyoruz. | Dönme enerji düzeylerini ayırıyor. Tam ızgarayla karşılaştırma, dört moda indirgeme hatasını gösteriyor. |
| [Kerr titreşimleri](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html) | Kütleçekim dalgaları ufka giriyor ya da sonsuza yayılıyor. | Referans değerlerinde 220 ve 221 modlarının sönüm süreleri 4,13 ve 1,37 ms. |
| [Devre maliyeti](https://tihulu.github.io/400-Project-METU/2026/crossover/) | Kerr bağıntısında tutulan katsayı sayısını artırıyoruz. | Seyrek kodlama 32 satırda daha az CNOT kullanmaya başlıyor. |
| [Kerr–Newman modları](https://tihulu.github.io/400-Project-METU/2026/spectral-barriers/) | Yüklü kara delik için radyal gösterimi ve filtreyi değiştiriyoruz. | Kapı sayısı azalırken kütleçekim dalında arama başarısı düşebiliyor. |

<a id="ground-state"></a>

## Schwarzschild geometrisinden esinlenen bir modelde deneme parçacığının temel durum enerjisinin varyasyonel kuantum yöntemiyle kestirimi

**Yarıçap değiştiğinde deneme parçacığının temel durumu da değişir mi, yoksa yalnızca enerjisi mi değişir?**

Bu dört kübitlik modelde temel durum aynı kalır. Yarıçap küçüldükçe Hamiltonyenin tamamını çarpan pozitif katsayı büyür. Böylece en düşük enerji de artar. Bu enerjinin neden sıfırdan büyük olduğunu ise kübitlerin nasıl paylaşıldığı açıklar.

**[Yarıçapı değiştir](https://tihulu.github.io/400-Project-METU/tr.html#study)** · [Makaleyi oku (İngilizce PDF)](study/paper/Ground-State-Energy.pdf) · [Türkçe defteri aç](study/Ground-State-Energy.tr.ipynb)

## Hamiltonyenden temel duruma

1. **Parçacığı modelle.** Momentumun üç bileşeninin her biri için iki kübit kullanıyoruz. Komşu çiftler bir kübiti paylaştığı için toplam dört kübit yetiyor. Bileşenlerin karelerini toplayıp ikiye bölünce kinetik enerji operatörü $K$ elde ediliyor.
2. **Yarıçapı seç.** Kaynağın kütlesi $M$, yarıçap $r$ olsun. Modelde $H=sK$ ve $s=\frac{1}{2}(1+M/(2r))^{1/4}$ alıyoruz. Dördüncü dereceden kök bu modelin bir varsayımı.
3. **Matrisi Pauli terimlerine ayır.** Birim operatör ile Pauli $X$ operatöründen oluşan sekiz terimin ağırlıklı toplamı $K$’yı verir. İki komşu çift ortak kübitte zıt işaretler gerektirdiği için enerjileri aynı anda sıfır olamaz. Temel durum enerjisini $E_0=s\pi/16$ buluyoruz.
4. **Öngörüyü sına.** 39 yarıçapın her birinde devreyi bilgisayarda simüle ediyor, varyasyonel kuantum özdeğer çözücüsüyle (VQE) en düşük enerjiyi arıyoruz. Her sonucu aynı matrisin en küçük özdeğeriyle karşılaştırıyoruz.

$M=5$ ve $r=1$ için temel durum enerjisi model birimleriyle **0,134281723**. [39 gürültüsüz simülasyonda](further/PHYS400-39-radius.csv) iki yöntem arasındaki en büyük mutlak fark $4{,}59\times10^{-13}$ oldu.

[Çalışmaları karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#studies) · [Tüm makaleleri oku](https://tihulu.github.io/400-Project-METU/tr.html#papers)

## Ölçümler ve ışıma

[Ölçüm planında](https://tihulu.github.io/400-Project-METU/lab/tr.html#measurement-plan) devreyi kaç kez çalıştırdığımızın ölçüm hassasiyetini nasıl etkilediğini görebilirsin. [Hawking ışıması](notebooks/hawking-vqe.tr.ipynb) için ayrı bir alan hesabı gerekir. [Gözlemevinde](https://tihulu.github.io/400-Project-METU/observatory/tr.html#source-bands) öngörülen tepe frekanslarını teleskopların gözlem bantlarıyla karşılaştırabilirsin.

## Sonuçları yeniden üret

[Bilgisayarında çalıştır](study/README.tr.md#run) · [Ek komutlar](Reference.tr.md#sonuçları-yeniden-üret) · [Kaynaklar](https://tihulu.github.io/400-Project-METU/tr.html#resources) · [Teknik başvuru ve arşiv](Reference.tr.md) · [2022 arşivi](https://tihulu.github.io/400-Project-METU/tr.html#origins)

## Lisans

Yazarın özgün katkıları [belirtilen kapsamda](Reference.tr.md#lisans) [AGPL-3.0-only](LICENSE) ile lisanslanmıştır. [Katkılar ve üçüncü tarafların lisans koşulları](Reference.md#third-party-material)
