# Eğri uzayda parçacıklar ve dalgalar

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · [English](README.md) · **Türkçe**

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [42 çalışmanın tamamı](https://github.com/Tihulu/400-Project-METU/tree/main/walkthroughs/) · [Kurulum](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 512 kod hücresinin çıktıları kayıtlı. Kerr–Newman spectral barriers için [notebook’u aç](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/2026/spectral-barriers/Spectral-Barriers.ipynb) veya [Python kodunu incele](https://github.com/Tihulu/400-Project-METU/blob/main/walkthroughs/2026/spectral-barriers/Spectral-Barriers.py).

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

**Yarıçap değiştiğinde parçacığın durumu mu değişiyor, enerjisi mi?** Dört kübitlik ilk modelde yarıçap yalnızca enerjiyi ölçekliyor. Dalga fonksiyonunun geometriye nasıl tepki verdiğini görmek için bir sonraki adımda parçacığa hareket alanı açıyoruz.

Açık sınır koşullarıyla [Kerr titreşimlerini](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html) inceleyen çalışma, 220 ve 221 modlarını GW250114 ile karşılaştırıyor. [Kod ve sayımlar](https://github.com/Tihulu/400-Project-METU/tree/main/2026/ringdown/) · [Jupyter defteri](https://github.com/Tihulu/400-Project-METU/blob/main/2026/ringdown/Ringdown.tr.ipynb) · [İngilizce makale](https://github.com/Tihulu/400-Project-METU/blob/main/2026/ringdown/paper/Ringdown.pdf)

1. [Taban enerjisini bul](https://tihulu.github.io/400-Project-METU/tr.html#study). Hamiltonyeni Pauli terimlerine ayır, ardından 39 VQE hesabını incele. [Makale](https://github.com/Tihulu/400-Project-METU/blob/main/study/paper/Ground-State-Energy.pdf) · [Defter](https://github.com/Tihulu/400-Project-METU/blob/main/study/Ground-State-Energy.tr.ipynb)
2. [Küresel kabuğu taşı](https://tihulu.github.io/400-Project-METU/lab/tr.html#geometry). İki duvar arasındaki öz uzaklığı sabit tutarak parçacığın yayıldığı bölgeyi değiştir.
3. [Alan modlarını karşılaştır](2026/README.tr.md). Bu daldaki üç deneyde frekans oranlarının geometri hakkında ne söylediğini incele. [Defter](2026/PHYS400-2026.tr.ipynb) · [Makale](2026/paper/Matched-Cavities.pdf)

Parçacığı koruyup kaynağı döndürürsek [Kerr deneyine](https://tihulu.github.io/400-Project-METU/2026/tr.html) geçeriz. [Tüm çalışmalar](https://tihulu.github.io/400-Project-METU/tr.html#studies) · [Makaleler](https://tihulu.github.io/400-Project-METU/tr.html#papers) · [Teknik başvuru](Reference.tr.md)

## Lisans

[AGPL-3.0-only](LICENSE) · [Kapsam ve atıflar](Reference.tr.md#lisans)
