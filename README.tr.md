# Schwarzschild geometrisinden esinlenen bir modelde dört kübitli VQE

**[English](README.md)**  ·  **[Jupyter defteri](notebooks/VQE.tr.ipynb)**  ·  [Araştırma posteri](Project%20poster%20400.pdf)  ·  [18 slaytlık sunum](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf)  ·  [Kuramsal açıklama](docs/model.tr.md)  ·  [Sonuçları yeniden üret](#sonuçları-yeniden-üret)

**Çağıl Benibol** · Orta Doğu Teknik Üniversitesi, Fizik Bölümü · 2022  
Proje danışmanı · Dr. Osman Barış Malcıoğlu

**Dört kübitlik bir devre, yarıçapa bağlı bir Hamiltonyenin temel durum enerjisini ne kadar doğru hesaplayabilir?** Bu ODTÜ 400 projesinde yöntem önce çözümü bilinen harmonik osilatör üzerinde sınandı. Ardından ayrık bir momentum operatörü kurularak Schwarzschild geometrisinden esinlenen bir modele geçildi. Varyasyonel kuantum özdeğer çözücüsü (VQE), enerjiyi düşürmek için devrenin açılarını ayarlar. Aynı matrisin doğrudan köşegenleştirilmesi, elde edilen sonucu bağımsız olarak denetlemeyi sağlar.

Bu hesapta **yarıçap değiştikçe enerji değişiyor, temel durum aynı kalıyor.** Posterdeki modelde yarıçapa bağlı tek bir pozitif çarpan, matrisin tamamını aynı oranda ölçekliyor. Böylece 39 farklı yarıçapta yapılan tarama, klasik hesapla kuantum devresinin aynı problemi çözüp çözmediğini sınamanın bir yolunu sunuyor.

![Solda üç farklı ölçekleme için temel durum enerjisi, sağda aynı operatör üzerinde SLSQP ve SPSA ile ulaşılan en küçük enerji hatası.](reproduction/reference/comparison-tr.svg)

**A** üç hesabın en küçük özdeğerlerini karşılaştırıyor. Yeşil eğri poster modeline, kesikli mavi eğri iki kat katsayılı modele, turuncu eğri ise çarpanların biriktiği özgün döngüye ait. **B** yeni Qiskit durum vektörü benzetiminde o ana dek ulaşılan en küçük enerji hatasını gösteriyor. [2022’de kaydedilen Aer grafikleri](#2022-grafiklerini-okumak) aşağıda yer alıyor.

## Sonuçları yeniden üret

Kurulum için **Python 3.12** ve Git gerekiyor. Referans sonuçları Linux’ta yalnızca CPU kullanılarak elde edildi. IBM hesabı, kuantum bilgisayarı veya Jupyter sunucusu gerekmiyor.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r reproduction/requirements.txt
python reproduction/test_model.py -v
python reproduction/run.py
```

Windows PowerShell’de sanal ortamı `py -3.12 -m venv .venv` ile oluşturup `.\.venv\Scripts\Activate.ps1` ile etkinleştir. Depoyu daha önce indirdiysen ana klasörde ilk iki komutu atlayabilirsin.

### Jupyter ile adım adım hesap

Çalıştırılmış defteri **[Türkçe](notebooks/VQE.tr.ipynb)** veya **[İngilizce](notebooks/VQE.ipynb)** açarak on adımı kayıtlı çıktılarla birlikte okuyabilirsin. Önce Hamiltonyeni kurup temel durumu elle hazırla. Ardından iki algoritmanın bu çözüme ne kadar yaklaştığını gör. 14. slayttaki kesişmeyi açıklamak için yarıçap taramasını ters yönde dene.

Kendi bilgisayarında çalıştırmak için yukarıdaki Python 3.12 ortamını etkinleştirip deponun ana klasöründe şu iki komutu çalıştır. Defter, komut satırındaki hesaplamanın çıktılarına ihtiyaç duymaz.

```bash
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/VQE.tr.ipynb
```

JupyterLab’de **Kernel → Restart Kernel and Run All Cells** seçeneğini kullan. Son deneyde referans hesabı koruyarak kütle ve yarıçapı değiştirebilirsin.

### Sonuçlarını denetle

Altı test osilatör hesabını, arşivdeki Pauli katsayılarını, özdeğerleri ve yarıçap taramasını denetler. Ekranda önce osilatör için 0,5 ve 1,0 değerlerini, ardından yarıçap modeli için sekiz Pauli terimi bulunduğunu görmelisin. Program CSV dosyalarını ve grafikleri `reproduction/output/` klasörüne yazar. Sonuçlarını [referans dosyalarıyla](reproduction/reference/) karşılaştırabilirsin. Farklı bir klasöre kaydetmek için son komuta `--out KLASÖR` ekleyebilirsin.

| Referans çalıştırması | Sabit $K$ operatörünün temel durum enerjisi | Mutlak hata | Enerji hesabı sayısı |
| --- | ---: | ---: | ---: |
| Doğrudan köşegenleştirme | 0,196349541 | 0 | — |
| VQE · SLSQP | 0,196349541 | $1{,}88\times10^{-13}$ | 561 |
| VQE · SPSA | 0,197972053 | 0,001622512 | 2.051 |

Her iki yöntem de aynı 16 başlangıç açısıyla (tohum değeri 50) çalışıyor. Ortak devre $R_y$ dönüşlerinden ve kontrollü Z kapılarından oluşuyor. Sayılara SPSA’nın kalibrasyon sırasında yaptığı enerji hesapları da dahil. Tablo, gürültüsüz tek bir çalıştırmayı gösteriyor. Yakınsama adımları ve son basamaklar platforma göre değişebilir.

[39 yarıçap](reproduction/reference/radius.csv) · [Sekiz Pauli katsayısı](reproduction/reference/pauli.csv) · [Optimizasyon geçmişi](reproduction/reference/evaluations.csv) · [Çalıştırma betiği](reproduction/run.py)

## Model ne öngörüyor?

Kodda $G=1$ ve $M=5$ alınmış. Posterdeki katsayılarla kurulan dört kübitlik kinetik enerji operatörü $K$ için en küçük özdeğer $\pi/16$. Buradan her yarıçap için temel durum enerjisi doğrudan bulunuyor.

$$
H(r)=\frac{1}{2}\left(1+\frac{5}{2r}\right)^{1/4}K,\qquad
E_0(r)=\frac{\pi}{32}\left(1+\frac{5}{2r}\right)^{1/4}.
$$

Örneğin $r=1$ için sonuç model birimlerinde **0,134281723**. Sekiz Pauli teriminin tümü yalnızca $I$ ve $X$ içeriyor. Dört kübitin $X$ bazındaki 16 olasılığı tek tek denendiğinde en düşük enerjiyi yalnızca $|{+}{-}{+}{-}\rangle$ durumu veriyor. İşaretler tensör çarpımındaki soldan sağa sırayı izliyor.

Yeni hesapta her yöntem $K$ için bir kez çalışıyor. Bulunan enerji her yarıçapın katsayısıyla çarpılıyor. Bağımsız bir kontrol için 39 matrisin her biri ayrıca köşegenleştiriliyor.

Kod, üç momentum terimini bazı kübitleri ortak kullanan çiftlerle temsil ediyor. Yarıçap ise dışarıdan verilen bir parametre. Bu sonlu modelle temel durum enerjisi sınanabiliyor. Hawking ışımasının yayılımı ve olay ufkunda bilginin akıbeti hesabın kapsamı dışında kalıyor.

[Metrikten matrise, adım adım hesap ve kaynaklar →](docs/model.tr.md)

## 2022 grafiklerini okumak

Posterde ve sunumun 14. slaytında yer alan bu iki grafik [yarıçap taraması defterinden](hawkingradipytsim.ipynb) alındı. Kırmızı noktalar Aer tahminlerini, mavi noktalar doğrudan köşegenleştirme sonuçlarını gösteriyor. **İki grafiğin düşey eksen ölçekleri farklı.**

| SLSQP · Aer | SPSA · Aer |
| :---: | :---: |
| ![SLSQP taramasının başında yüksek bir tepe görülüyor.](reproduction/reference/archive-slsqp.png) | ![Kırmızı SPSA noktaları sıfıra yaklaşırken mavi eğri yataylaşıyor.](reproduction/reference/archive-spsa.png) |

Kırmızı noktalar neden mavi eğrinin altına iniyor? Defterde VQE’nin başlangıç operatörü `Hp`, `HmtrxP` matrisinin **iki katı**. Ayrıca döngü her adımda ölçeklenmiş operatörü tekrar `Hp` değişkenine yazıyor. Böylece önceki yarıçapların çarpanları sonraki adıma taşınıyor. Mavi eğri ise her adımda başlangıç matrisinden hesaplanıyor.

$r=3{,}9$ değerine gelindiğinde birikimli operatörün en küçük özdeğeri yaklaşık $1{,}8\times10^{-8}$ iken poster modeli **0,111117** veriyor. Bu fark tek başına kırmızı eğriyi sıfıra yaklaştırabiliyor. İki eğri farklı operatörlere ait olduğu için aralarındaki farktan varyasyon ilkesinin ihlal edildiği sonucu çıkarılamaz. [Hesap notlarında](docs/model.tr.md#arşivdeki-tarama) 15. slayttaki eğri uyumunun ve özgün defteri tekrar çalıştırmanın sınırları da yer alıyor.

## Projede yolunu bul

| Soru | İlgili dosyalar |
| --- | --- |
| Yöntem nasıl sınandı? | [Osilatör defteri](workingcopyofharmonicosc.ipynb) · Bir ve iki boyutta 0,5 ve 1,0 temel durum enerjileri, ardından tek boyut için dört kübitli VQE |
| Matrislerden kübitlerde ölçülebilen niceliklere nasıl geçildi? | [Pauli ayrışımı defteri](Qiskit-Pauli_decomposing.ipynb) · [Normalleştirilmemiş izler](harmonicoscilatordeneme.py) |
| Denemeler arasında neler değişti? | [Yarıçap taraması](hawkingradipytsim.ipynb) · [Farklı devre tasarımı](hawkingrad.py) · [Dosya rehberi](docs/model.tr.md#dosya-rehberi) |
| Bugün hangi dosyalar çalıştırılmalı? | [Yeni hesap](reproduction/) · [Paket sürümleri](reproduction/requirements.txt) · [Testler](reproduction/test_model.py) |

Sunumda Osman Barış Malcıoğlu’na danışmanlığı, Sadi Turgut’a Pauli ayrışımındaki desteği ve Bayram Tekin’e enerji özdeğerlerinin fiziksel anlamı üzerine tartışmalar için teşekkür ediliyor.

## Lisans

Telif hakkı © 2022 Çağıl Benibol ([Tihulu](https://github.com/Tihulu)). [GNU Affero Genel Kamu Lisansı, yalnızca sürüm 3](LICENSE) (`AGPL-3.0-only`), yazarın altı Python dosyası ve iki özgün defterdeki katkılarıyla posterdeki ve sunumdaki kendi metin ve şekillerini kapsar. Yeni hesap kodu, [Jupyter defterleri](notebooks/) ve belgeler de aynı lisansla sunuluyor.

Qiskit’ten alınan bölümler [Apache 2.0](LICENSES/Apache-2.0.txt) kapsamında. Diğer katkıcının defteri ve `.idea/` klasörü, SC18 arşivi, `matmetcode.txt` ve üçüncü taraf içerikleri bu lisans beyanının dışında kalıyor. [Dosya bazında kapsam ve özgün bildirimler](README.md#license).
