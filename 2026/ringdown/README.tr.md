# Kerr kara deliğinin sönümlü titreşim modlarını iki kübitle aramak

Çağıl Benibol · University of Cologne · Aralık 2026

## Yeni araştırma · Kerr devre maliyeti ve ölçeklenebilirlik

**[Etkileşimli crossover araştırması](https://tihulu.github.io/400-Project-METU/2026/crossover/)** — SVD kullanmayan üç köşegenli kodlama, 32 satırda 455 yerine 248 CNOT ve 64 satırda 1.847 yerine 464 CNOT kullanıyor. Karşılaştırılan devreler sırasıyla bir ve iki yardımcı kübit kullanıyor. 864 ana arama, 96 ek ölçüm aralığı denemesi ve 480 tam sonlu matris araması ideal binom örneklemesiyle gerçekleştirildi. Ayrı 20 devre Qiskit Aer'de çalıştırıldı. Klasik Leaver çözümü yaklaşık 1 ms sürdü. Devre maliyetinde crossover gözlendi, toplam hesaplama süresinde kuantum avantajı gösterilmedi.

[İngilizce makale](../crossover/paper/Crossover.pdf) · [Çalıştırılmış notebook](../crossover/Crossover.ipynb) · [Kod ve veriler](../crossover/) · [Tam ZIP](https://tihulu.github.io/400-Project-METU/2026/crossover/Kerr-Crossover.zip)

[English](README.md) · **Türkçe** · [Etkileşimli çalışma](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html) · [ZIP](https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown.zip)

İki kara deliğin birleşmesiyle oluşan kara delik hangi frekanslarda titreşir? Her titreşimin genliği ne kadar sürede azalır? Bu soruları Kerr geometrisindeki kütleçekim pertürbasyonlarıyla inceliyoruz. Ufukta yalnızca içeri giren, sonsuzda ise yalnızca dışarı yayılan dalgalara izin veriyoruz. Dalgaları hapseden yansıtıcı duvarları kaldırıyoruz.

- [Ringdown.html](Ringdown.html) dosyasını tarayıcıda açarak kütleyi ve spini değiştirebilir, üç gözlemsel analizi karşılaştırabilir ve yüksek spinde algoritmanın nasıl başka bir moda geçtiğini inceleyebilirsin. İngilizce sayfa çevrimdışı çalışır. Makale ve sayısal sonuçların özeti sayfaya gömülüdür.
- [İngilizce makalede](paper/Ringdown.pdf) fiziksel modeli, yöntemi, ölçüm deneyini ve çalışmanın sınırlarını bulabilirsin. [LaTeX kaynak dosyası](paper/Ringdown.tex) ve [vektörel grafikler](paper/figures/) de pakette yer alıyor.
- [Türkçe Jupyter defterinde](Ringdown.tr.ipynb) denklemleri adım adım izleyebilir ve GW250114 için iki modu yeniden arayabilirsin. [İngilizce sürümde](Ringdown.ipynb) de aynı kod ve kayıtlı çıktılar var. Python modüllerinin ve veri dosyalarının bulunabilmesi için defteri bu klasörden çalıştır.

Algoritma denklemi çok küçük bir hatayla çözüp yine de başka bir modu bulabiliyor. [Spini 0,85’ten 0,90’a çıkar](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html#tracking), sonra 0,875 ara adımını dene. Çözüm 222’den hedeflenen 221 moduna geçiyor.

## Modu ve ölçümü ayrı ayrı denetle

İki kübit Leaver açılımının ilk dört karmaşık genliğini temsil eder. Kalan terimler klasik bir sürekli kesirle hesaba katılır. Arama, $T(\omega)^\dagger T(\omega)$ operatörünün beklenen değerini en aza indirir. İki farklı fiziksel modun da artığı sıfıra yaklaşabildiği için çözümün hangi dala ait olduğunu ayrıca kontrol ediyoruz.

[36.864 ölçümlük deneyde](https://tihulu.github.io/400-Project-METU/2026/ringdown/tr.html#shots) bütçe her aday içindir. İki sabit adayı 100 kez karşılaştırdık. Adaylardan birinin frekansını %5 artırdık ve sönüm hızını koruduk.

| Okuma yöntemi | 220 doğru sıralama | 221 doğru sıralama | Devre başına CX |
|---|---:|---:|---:|
| İki kübit, Pauli | 53/100 | 47/100 | 6 |
| Üç kübit, yardımcı kübit | 100/100 | 98/100 | 24 |

Bu sayılar ideal devrelerde iki adayın sıralanmasını ölçer. Gözlemde bir mod saptama olasılığı olarak yorumlanamaz.

## GW250114 ile karşılaştırma

Kırmızıya kaymış kütleyi 68,4 Güneş kütlesi, boyutsuz spini 0,68 alıyoruz. Dedektör çerçevesinde bu kütleye karşılık gelen zaman birimi $t_M = 0{,}336904$ ms. Boyutsuz karmaşık frekansı $\Omega = u - iv$ biçiminde yazdığımızda frekans $f = u/(2\pi t_M)$, sönüm hızı $\gamma = v/t_M$ ve sönüm süresi $\tau = 1/\gamma$ olur. Yalnızca salınım frekansına geçerken $2\pi$ çarpanı gerekir.

| Mod | Kerr frekansı | İki kübitle bulunan frekans | Kerr sönüm süresi | İki kübitle bulunan sönüm süresi |
|---|---:|---:|---:|---:|
| 220 | 247,528470 Hz | 247,528470 Hz | 4,133146 ms | 4,133146 ms |
| 221 | 241,843568 Hz | 241,843567 Hz | 1,366590 ms | 1,366590 ms |

Tablodaki basamak sayısı iki hesabın sayısal uyumunu gösteriyor. Fiziksel girdilerin hassasiyeti çok daha düşük. Altı nokta tahmininin her biri [observations.csv](data/observations.csv) dosyasında verilen ilgili marjinal aralığın içinde kalıyor. Analizler aynı olayın verilerini kullandığı için sonuçları bağımsız ölçümler gibi birleştiremeyiz.

- [LVK 2025, PRL 135, 111403](https://doi.org/10.1103/kw5g-d732), s. 3–5. Referans zaman ölçeği ve spin için yuvarlanmış değerleri kullandık. Temel modun kestirimi, sinyalin tepe noktasından $10{,}5t_M$ sonra başlayan tek modlu analizden geliyor. İlk üsttonun kestirimi ise $6t_M$ sonra başlayan ve iki mod için aynı Kerr kütlesini ve spinini kullanan analize dayanıyor. Makalede Hz cinsinden verilen sönüm hızlarını s⁻¹ olarak kaydettik.
- [LVK 2026, PRL 136, 041403](https://doi.org/10.1103/6c61-fm1n), s. 5. pSEOBNR analizi sinyalin tamamını kullanıyor ve parametreli bir modelle baskın modun frekansını ve sönüm süresini çıkarıyor.
- Altı satırdaki özet değerleri makalelerden elle aktardık. Alt ve üst sınırları, yayımlanan belirsizlikleri merkezî değerden çıkarıp bu değere ekleyerek bulduk. Dedektörlerin ölçtüğü gerinim verisine veya sonsal dağılımdan alınan örneklere yeniden model uydurmadık. Başlangıç genliği bir olan eğriler, modelin davranışını gösteriyor.

## Hesapları yeniden çalıştırma

Python 3.12 kullan. Arşivden çıkardığın çalışma klasöründe aşağıdaki komutları çalıştır. İlk kullanımda `qnm` paketinin sayısal hesap rutinlerini derlemesi biraz sürebilir. IBM hesabı, kuantum işlemcisi ya da haricî bir mod önbelleği gerekmez.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export QISKIT_PARALLEL=FALSE
python verify.py
```

Defteri çalıştırmak için düzenleyicinde bu sanal ortamı Jupyter çekirdeği olarak seçebilirsin. JupyterLab kullanmak istersen `python -m pip install jupyterlab` ile kurup `python -m jupyterlab Ringdown.tr.ipynb` komutuyla Türkçe defteri açabilirsin.

Kayıtlı hesapları tekrarlamak için klasörün bir kopyasında çalış. Aşağıdaki komutlar üretilen tabloların, grafiklerin ve web sayfasının üzerine yazar. Gözlemsel kaynak verileri korunur.

```bash
python study.py
python readout.py
python verify.py
python figures.py
(cd paper && tectonic Ringdown.tex)
python build_site.py
```

Makaleyi derlemek için Tectonic gibi bir LaTeX kurulumu gerekir. Hazır PDF de pakette bulunuyor. Web sayfasını oluşturan betik PDF’yi sayfaya gömer. Grafikler CSV verilerinden üretilir. Makalenin metni bu özel hesaplamanın sonuçlarını özetler. Parametreleri değiştirirsen metindeki sayıları, grafik aralıklarını ve doğrulama koşullarını da gözden geçir.

## Hesabın aşamaları

1. [ringdown.py](ringdown.py), [qnm](https://doi.org/10.21105/joss.01683) paketinin açısal özdeğer çözücüsünü ve radyal katsayılarını kullanır. Sürekli kesir, serinin yüksek indisli terimlerinin etkisini dört satırlı matrisin son köşegen elemanına taşır. Sınır koşulları için [Leaver](https://doi.org/10.1098/rspa.1985.0119) ile [Cook ve Zalutskiy](https://doi.org/10.1103/PhysRevD.90.124021) çalışmalarını izliyoruz.
2. [study.py](study.py) taramaya sıfır spinden başlar. İlk dört genliği iki kübitle kodlar ve altı kapı açısıyla karmaşık frekansın iki bileşenini birlikte değiştirir. Amaç fonksiyonunun her değerlendirmesinde Qiskit durum vektörü kullanılır. Gradyan hesabında genliklere klasik olarak erişir, radyal matrisin türevini merkezî farkla hesaplarız. Sürekli kesir yöntemine dayalı klasik referansı ayrıca hesaplarız. İki yöntem de aynı katsayı rutinlerini kullanır.
3. Her iki mod için de eniyilenmiş durumu, sönüm hızını sabit tutup frekansı %5 artırdığımız bir adayla karşılaştırırız. İkinci aday için en küçük tekil değere karşılık gelen sağ tekil vektörü klasik yöntemle hesaplarız. İki kübitli devreyi dokuz ortak Pauli bazında ölçeriz. [readout.py](readout.py) üçüncü bir kübit ekler ve 8 × 8 boyutlu üniter bir matris yardımıyla denklem artığının normunun karesini ölçer. Her ayarı 100 kez tekrarlarız. Her tekrarda aday başına 2.304, 9.216, 36.864 veya 147.456 ölçüm yaparız. İki deneyde toplam **156.672.000 ölçüm** simüle edildi. Defterdeki kısa ölçümler bu sayıya dahil değil.
4. [verify.py](verify.py) ham sayımlardan tüm Pauli kestirimlerini yeniden hesaplar. Yardımcı kübitin sonuçlarını, gradyanları ve matrisleri kontrol eder. İki mod dalını da referansla karşılaştırır ve öngörülerin gözlemsel aralıklarda kalıp kalmadığını sınar.

## Veri dosyaları ve çalışmanın sınırları

| `data/` altındaki CSV dosyaları | İçerik |
|---|---|
| [modes](data/modes.csv) | Kaydedilen 46 çözüm, başlangıç değerleri, BFGS durum kodları, fonksiyon çağrılarının sayıları, hatalar, açılar ve dedektör çerçevesindeki değerler. Son altı sütundaki `u,v,w,p,q,r`, makalede `a,b,c,p,q,r` ile gösterilen radyan cinsinden açılardır. Frekans bileşenlerinin adları `ref` veya `vqe` ile biter. |
| [branches](data/branches.csv) | 0,85’ten doğrudan 0,90’a geçiş ile 0,875 üzerinden izlenen yolun son adımı. Doğrudan geçişte algoritma 222 modunu buldu. Her iki sonuç da kayıtlı. |
| [convergence](data/convergence.csv) | Üç farklı spin için radyal ve açısal kesme sınırlarını değiştirerek klasik yöntemle bulduğumuz determinant kökleri. |
| [trace](data/trace.csv), [pauli](data/pauli.csv) | Spin 0,68 için optimizasyon geçmişi ve son gözlenebilirin katsayıları. `trace` dosyasındaki maliyet, işaretli kayan noktalı sayıların toplamı olduğu için sıfıra yakınken yuvarlama hataları görülebilir. `modes` dosyasındaki son maliyeti doğrudan normun karesinden hesapladık. |
| [observations](data/observations.csv) | Yayımlanan aralıklar, birimler, model, analizin başlangıç zamanı, makalenin DOI numarası ve sayfa numarası. |
| [counts](data/counts.csv), [sampling](data/sampling.csv), [ordering](data/ordering.csv) | Pauli bazlarında bit dizilerine göre ham sayımlar, rastgele sayı üreteci için başlangıç değerleri, istatistikler ve doğru sıralama sayıları. `shots` sütunu baz başına ölçüm sayısını verir. |
| [ancilla_counts](data/ancilla_counts.csv), [ancilla](data/ancilla.csv) | Yardımcı kübitin bit sayımları, olasılıklar, rastgele sayı üretecinin başlangıç değerleri, derlemeden sonraki kapı sayıları ve özet istatistikler. `budget` sütunu aday başına toplam ölçüm sayısını verir. |

46 BFGS aramasının altısında SciPy, hassasiyet kaybı uyarısı verdi (durum kodu 2). Kaydedilen çözümlerin tamamı ayrıca yapılan artık ve mod dalı kontrollerini geçti. 0,875 ara adımını, algoritmanın başka bir moda geçtiğini gördükten sonra ekledik. Sayısal kütüphanelerin sürümleri yerel optimizasyonu ve büyük spin adımında ulaşılan kökü etkileyebilir. Farklı bir sonuç elde edersen önce sayısal toleransları ve mod etiketlerini karşılaştır.

Simülasyonda kapı gürültüsü yok. Ölçüm deneyi iki sabit durumu karşılaştırıyor. İdeal optimizasyonu ayrı yürüttük. Bu hesaplardan kuantum hız avantajı sonucu çıkarmıyoruz.

Aday başına 36.864 ölçümle, 100 deneme çiftinin kaçında frekansı %5 yüksek olan adayı ayırt edebildik?

| Ölçüm yöntemi | 220 | 221 | Devre başına CNOT kapısı |
|---|---:|---:|---:|
| Pauli | 53 | 47 | 6 |
| Yardımcı kübit | 100 | 98 | 24 |

Eşitlikleri başarısız saydık. Ölçüm bütçesi 2.304’e düştüğünde yardımcı kübit 221 modu için yalnızca 24 çiftte doğru sıralama verdi. Başarı olasılığı %50 civarındayken 100 denemenin verdiği başarı oranının standart hatası yaklaşık 5 yüzde puanıdır. Kapı sayılarını tüm kübit çiftlerinin doğrudan bağlanabildiği bir düzende derleme yaparak elde ettik. Problem büyüdükçe yoğun bir üniter matrisi devreye dönüştürmenin maliyeti artabilir.

İleride kütle ve spinin ortak sonsal dağılımından örnekler alarak belirsizlikleri sonuçlara yansıtabilir, gerinim verisini farklı başlangıç zamanlarında yeniden analiz edebilir ve frekans aramasının her adımını gürültülü bir işlemcideki ölçümlerle yürütebiliriz.

## Bu hesapta neyi sınadık?

Tayf hesabında [Leaver yöntemini](https://doi.org/10.1098/rspa.1985.0119) ve [klasik qnm çözücüsünü](https://doi.org/10.21105/joss.01683) kullandık. [Xie ve arkadaşları](https://doi.org/10.1007/s11467-023-1382-3) Hermit olmayan özdeğer problemlerinde benzer bir karesel artık kullanıyor. [qnmlab 0.1.1](https://pypi.org/project/qnmlab/0.1.1/) Schwarzschild uzayzamanında Leaver matrisinin tekilleştiği frekansları varyasyonel yöntemle arıyor.

Burada **dönen Kerr kara deliğinin** iki modunu spin boyunca izledik. Büyük adımın yanlış üsttona götürdüğü denemeyi sakladık ve aynı ölçüm bütçesiyle iki okuma yöntemini karşılaştırdık. Bu örnekler literatürde öncelik ya da kuantum hızlanması göstermiyor.

### Qiskit kurmadan kayıtları denetle

Bu klasörde Python 3.10 veya üzeriyle `python3 check_records.py` çalıştır. [Bağımsız doğrulama](check_records.py) standart kütüphaneyle açısal ve radyal denklemleri, artıkları, mod etiketlerini ve ölçüm istatistiklerini yeniden hesaplar. BFGS aramasını tekrarlamaz. Tam Qiskit denetimi için `python verify.py` çalıştır.

Geç başlayan analizde 220 modunun sönüm hızı **221 (+39, −32) s⁻¹**, yani aralık [189, 260] s⁻¹ ([LVK 2025, s. 4](https://doi.org/10.1103/kw5g-d732)). İlk çevrimdışı sürümdeki alt sınır düzeltildi. Hesaplanan frekanslar ve sayımlar aynı kaldı.

Depodaki [lisans kapsamı](https://github.com/Tihulu/400-Project-METU/blob/main/Reference.tr.md#lisans) ve üçüncü taraf koşulları geçerlidir. Gözlemsel değerlerin kaynakları her satırda DOI ile belirtilmiştir.
