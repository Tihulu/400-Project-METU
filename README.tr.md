# Schwarzschild geometrisinden esinlenen bir modelde kuantum temel durumları

**[English](README.md)** · **[Etkileşimli deney](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr)** · [Sunum](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#presentation) · [Çalıştırılmış Jupyter defteri](notebooks/bases-to-device.tr.ipynb) · [2022 arşivi](#2022-arşivi) · [Yerel kurulum](#sonuçları-yeniden-üret)

**Çağıl Benibol** · Orta Doğu Teknik Üniversitesi, Fizik Bölümü · PHYS 400 · 2022  
Proje danışmanı · Dr. Osman Barış Malcıoğlu

**Yarıçap değişince kuantum durumuna ne olur?** Bu modelde tüm enerjiler aynı oranda değişirken temel durum aynı kalıyor. 2022’deki projede varyasyonel kuantum özdeğer çözücüsü (VQE) önce harmonik osilatör üzerinde sınandı. Ardından Schwarzschild geometrisinden esinlenen sonlu boyutlu bir Hamiltonyene uygulandı. Özgün grafiklerde ikinci bir soru ortaya çıkıyor. İki tarama *aynı* yarıçapta neden farklı enerjiler verdi?

Bu depoda iki soruyu da inceleyebilirsin. Özgün kodlar, defterler, [poster](Project%20poster%20400.pdf) ve [18 slaytlık sunum](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) korunuyor. Yeni defterler fiziksel varsayımları, kübitlere kodlama adımlarını ve sayısal sınamaları ayrı ayrı gösteriyor.

<a name="jupyter-ile-adım-adım-hesap"></a>

## Nereden başlamalı?

| Ne yapmak istiyorsun? | İlgili kaynak |
| --- | --- |
| Kütleyi, yarıçapı ve kübit sayısını değiştirip eğriyi CSV olarak indir. | [Etkileşimli model](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#model) · [Sekiz slaytlık sunum](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#presentation) |
| Konum genliklerinden Fourier dönüşümüne, oradan ölçülen enerjiye geç. | **[Bazlardan işlemciye](notebooks/bases-to-device.tr.ipynb)** · [Python örnekli yedi ders](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#guide) · [Çalışan betik](web/vqe_example.py) |
| Bağıl faz değişirken konum olasılıklarının nasıl aynı kalabildiğini incele. | [Konum ve momentum](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#step-2) · [X bazındaki 16 sonucu dene](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#step-4) |
| Kodlamayı değiştirip dolanıklığı, spektrumları ve VQE sonuçlarını karşılaştır. | [4–8 kübit deneyleri](notebooks/variable-width.tr.ipynb) · [Defter rehberi](notebooks/README.tr.md) |
| Posterdeki hesabı tekrarla, SLSQP ve SPSA’yı karşılaştır. | [Poster örneği](notebooks/VQE.tr.ipynb) · [Yarıçap seçerek özgün grafikleri incele](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#runs) |
| Varsayımları incele veya kodu kendi çalışmanda kullan. | [Türetim ve kaynaklar](docs/model.tr.md) · [Python kodu](reproduction/) · [Sitenin kaynakları ve kurulumu](web/) |

<a name="model-ne-öngörüyor"></a>

## Fiziksel model ve kübitlere kodlama

Harmonik osilatörde çözümü önceden biliyoruz. $\hbar=m=\omega=1$ birimlerinde, sonlu boyutlu bazda kurulan operatörlerle $H_1=(P^2+Q^2)/2$ için temel durum enerjisi $1/2$ bulunur. İki bağımsız kopya için $H_2=H_1\otimes I+I\otimes H_1$ olur ve en düşük enerji $1$ çıkar. Özgün defterdeki $256\times256$ boyutlu matris klasik olarak köşegenleştiriliyor. Bu sistemin 256 baz durumu sekiz kübite sığar.

Yarıçapa bağlı problemde farklı bir gösterim kullanılıyor. $n$ noktalı ızgarada, üstelinde artı işareti bulunan Fourier dönüşümü konum genliklerini momentum genliklerine çeviriyor. Momentum bazında köşegen olan operatörü konum bazında yazmak için ters dönüşümü kullanıyoruz.

$$
F_{jk}=\frac{e^{2\pi i jk/n}}{\sqrt n},\qquad
D_{jj}=\sqrt{\frac{\pi}{2n}}\left(j-\frac n2\right).
$$

$$
\psi_p=F\psi_x,\quad P_d=F^\dagger D F.
$$

$B=P_d^2$ olsun. [Özgün koddaki](hawkingrad.py#L22-L80) üç terim bazı kübitleri ortak kullanıyor. Posterdeki $n=4$ örneğinde $B$ matrisinin üç kopyası komşu kübit çiftlerine etki ediyor. Yeni deneyde birim matrislerin boyutlarını sabit tutup $q$ mantıksal kübit için $n=2^{q-2}$ seçiyoruz.

$$
K_q=\frac12\left(B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B\right).
$$

$$
H(r,M)=s(r,M)K_q,\qquad
s(r,M)=\frac12\left(1+\frac{M}{2r}\right)^{1/4}.
$$

Geometrik birimlerde izotropik yarıçap $\rho$ ile kürenin alanını belirleyen yarıçap $R$ arasında $R=\rho(1+M/(2\rho))^2$ ilişkisi vardır. $s$ içindeki dördüncü dereceden kök bir [model varsayımıdır, Denklem 5](https://arxiv.org/pdf/2112.15508#page=2). Sitede geometriyi enerji hesabıyla birlikte göstermek için $\rho=r$ seçiliyor. Statik özdeğerler model birimlerindedir. Hawking ışıması, bilgi kaybı veya olay ufkunun içindeki hareket hakkında sonuç çıkarmak için ek fizik gerekir.

$s>0$ olduğundan sabit $q$ için her yarıçapta aynı durum enerjiyi en aza indirir. $q$ değişince ızgara ve operatör de değişir. **Dört kübit posterdeki örnektir.** Yeni benzetimler 4–8 kübiti kapsıyor. Sıfırdan farklı Pauli terimlerinin sayısı 8’den 568’e çıkıyor. Beş kübitlik sistemi ortadan ikiye ayırdığımızda bile temel durumda iki bölüm arasında dolanıklık görüyoruz.

### Hamiltonyenden ölçüm sayılarına

İz iç çarpımı her Pauli dizgesinin katsayısını verir. VQE, beklenen enerjiyi en aza indirmek için devredeki dönme açılarını ayarlar.

$$
K_q=\sum_{P\in\{I,X,Y,Z\}^{\otimes q}} c_P P,\qquad c_P=2^{-q}\operatorname{Tr}(P K_q).
$$

$$
E(\theta)=s\sum_P c_P\langle\psi(\theta)|P|\psi(\theta)\rangle.
$$

$q=4$ için [sıfırdan farklı sekiz terimde](reproduction/reference/pauli.csv) yalnızca $I$ ve $X$ bulunur. Ölçümden önce Hadamard kapıları uygulayınca tek bir ölçüm bazı yeterli olur. Qiskit’in $q_3q_2q_1q_0$ sıralamasında $|{+}{-}{+}{-}\rangle$ temel durumu `0101` verir. Bir terimde $X$ olan konumda ölçülen her 1, o terimin işaretini değiştirir. İşaretli toplamların tüm ölçümler üzerinden ortalamasını alıp $s$ ile çarparak enerjiyi buluruz.

| Denetim | Sonuç |
| --- | ---: |
| Kesin $E_0(K_4)$ | $\pi/16 \simeq 0{,}196349541$ |
| $M=5$, $r=1$ için kesin $E_0(H)$ | 0,134281723 |
| Aynı noktada yeni gürültüsüz VQE · SLSQP | 0,134281723 |
| En iyi açılarla ideal simülatörde yapılan ölçümler | 4.096 ölçümün 4.096’sında `0101` |

Bu çarpım durumu VQE sonucunu doğrudan denetleme imkânı veriyor. Yeni defter, derlenmiş devredeki ölçüm bitlerinin 24 olası sıralamasını birbirinden ayırt edebilen asimetrik bir durumla ek bir sınama yapıyor.

## Sonuçları yeniden üret

Git ve Python 3.12 kullan. Linux ve macOS’ta aşağıdaki komutlarla temiz bir ortam oluşturabilirsin. Depoyu daha önce indirdiysen ana klasörden başla ve ilk iki komutu atla.

```bash
git clone https://github.com/Tihulu/400-Project-METU.git
cd 400-Project-METU
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/bases-to-device.tr.ipynb
```

Windows PowerShell’de ortamı `py -3.12 -m venv .venv` ile oluşturup `.\.venv\Scripts\Activate.ps1` ile etkinleştir. JupyterLab’de **Kernel → Restart Kernel and Run All Cells** seçeneğini kullan. Kurulumdan sonra varsayılan deney hesap açmadan, çevrimdışı çalışır. 21 kod hücresinin her birinden önce ilgili matematiksel açıklama var. Kayıtlı şekil ve tabloları defteri çalıştırmadan da inceleyebilirsin.

Terminalden çalıştırmak için aynı ortamda deponun ana klasörüne geç. Son komut sitedeki enerji değerlerini, arşiv görsellerini ve Python örneklerini denetliyor.

```bash
python web/vqe_example.py
python reproduction/test_model.py -v
python reproduction/run.py
python web/source/verify.py
```

<a name="sonuçlarını-denetle"></a>

Altı test osilatörü, Pauli katsayılarını, spektrumu ve taramayı denetler. Karşılaştırma çıktıları `reproduction/output/` klasörüne yazılır. [39 yarıçapı](reproduction/reference/radius.csv), [optimizasyon geçmişini](reproduction/reference/evaluations.csv) ve [referans şekillerini](reproduction/reference/) inceleyebilirsin. Yalnızca `reproduction/` betiklerini çalıştıracaksan [bu paket listesi](reproduction/requirements.txt) yeterli.

![Üç ölçekleme kuralının verdiği kesin temel durum enerjileri ve iki algoritmanın sabit operatör üzerindeki yakınsaması](reproduction/reference/comparison-tr.svg)

**A** her adımda yeniden kurulan matrisin, iki kat katsayılı matrisin ve birikimli döngünün en küçük özdeğerlerini karşılaştırıyor. **B** yeni gürültüsüz benzetimde $K_4$ için o ana kadar bulunan en küçük enerji hatasını gösteriyor. Aynı 16 açıdan başlandığında (tohum 50) SLSQP 561 enerji hesabıyla 0,196349541’e, SPSA kalibrasyon dâhil 2.051 hesapla 0,197972053’e ulaştı. İzlenen yol ve son basamaklar platforma göre değişebilir.

### İsteğe bağlı IBM Quantum deneyi

[Defterin 9. bölümünde](notebooks/bases-to-device.tr.ipynb) ölçüm devresi çevrimdışı derlenip sınanıyor. [IBM ortamını](notebooks/README.tr.md#ibm) ayrı kur. Hesabını defter dışında yapılandır ve `SEND_TO_QPU` seçeneğini açmadan önce kotanı ve ücretleri kontrol et. İşlemciye yalnızca açıları önceden ayarlanmış devre gönderilir. İşlemci adını, iş kimliğini, kübit yerleşimini, ölçüm sayılarını ve toplam ölçüm sayısını sakla. Bu sayfadaki yeni sonuçlar yerel benzetimden elde edildi.

<a name="2022-grafiklerini-okumak"></a>
<a name="projede-yolunu-bul"></a>

## 2022 arşivi

**[Poster](Project%20poster%20400.pdf) · [Özgün sunum](Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Dosya rehberi](docs/model.tr.md#dosya-rehberi) · [Altı tarama ve eğri uyumu](https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/tr#runs)**

[Osilatör defterinde](workingcopyofharmonicosc.ipynb) Aer, SPSA ile 0,8623046875 ve SLSQP ile 7,7734375 verdi. SLSQP’nin son açılarını sabit tutup ideal beklenen değeri hesaplarsak yaklaşık 7,71793 buluyoruz. Aynı açılardan başlayarak durum vektörüyle **yeniden optimizasyon** yapıldığında 282 enerji hesabının sonunda 0,500000093 elde edildi. Örnekleme ile kesin beklenen değerleri karşılaştırırken bu fark önemli.

[Yarıçap defterinde](hawkingradipytsim.ipynb) mavi referans her adımda `HmtrxP` ile başlıyor. VQE’ye verilen `Hp` ise bu matrisin iki katıyla başlıyor ve her adımda daha önce ölçeklenmiş operatörü yeniden kullanıyor. Baştan başlatılan ileri taramanın $j$. adımındaki kesin minimum bu yüzden $(\pi/8)\prod_{i=1}^{j}s_i$ oluyor. Durum vektörüyle yapılan iki SLSQP taramasını $r=1$ noktasında karşılaştırabiliriz.

| İlk yarıçap | Kayıtlı grafikten okunan kırmızı nokta | Döngünün öngördüğü minimum | Her adımda yeniden kurulan referans |
| ---: | ---: | ---: | ---: |
| 0,1 | ≈ 0,0445 | 0,044639 | 0,134282 |
| 1,0 | ≈ 0,269 | 0,268563 | 0,134282 |

Başlangıç noktasına bağımlılığı döngü açıklıyor. Varyasyon ilkesi **aynı operatörün** enerjilerini karşılaştırırken geçerli. Görsellerden okunan değerler yaklaşık. [Özgün taramanın ve 15. slayttaki eğri uyumunun incelemesi](docs/model.tr.md#arşivdeki-tarama) hesap ayrıntılarını içeriyor.

| SLSQP · Aer | SPSA · Aer |
| :---: | :---: |
| ![SLSQP tahminlerinin küçük yarıçaptaki yüksek tepesi](reproduction/reference/archive-slsqp.png) | ![Sıfıra yaklaşan SPSA tahminleri](reproduction/reference/archive-spsa.png) |

Bu iki özgün **Aer** grafiğinde düşey eksenlerin ölçekleri farklı. Defterlerde kaydı doğrulanabilen çalıştırmalar simülatör kullanıyor. Başka deneylerde hangi fiziksel işlemcinin veya kaç fiziksel kübitin kullanıldığı bu kayıtlardan belirlenemiyor.

Özgün uygulamalar için [Pauli ayrışımı defterine](Qiskit-Pauli_decomposing.ipynb), [iz hesabına](harmonicoscilatordeneme.py), [VQE betiğindeki Pauli katsayılarına](runhamiltonian.py#L26-L45) ve [alternatif devreye](hawkingrad.py) bakabilirsin. Sunumda Osman Barış Malcıoğlu’na danışmanlığı, Sadi Turgut’a Pauli ayrışımındaki desteği ve Bayram Tekin’e enerji özdeğerleri üzerine tartışmalar için teşekkür ediliyor.

## Lisans

Telif hakkı © 2022 Çağıl Benibol ([Tihulu](https://github.com/Tihulu)). [GNU Affero Genel Kamu Lisansı, yalnızca sürüm 3](LICENSE) (`AGPL-3.0-only`), yazarın altı Python dosyası ve iki özgün defterdeki katkılarıyla posterdeki ve sunumdaki kendi metin ve şekillerini kapsar. Yeni hesap kodu, [Jupyter defterleri](notebooks/), belgeler, [özgün site kodu ve kapak görseli](web/) de aynı lisansla sunuluyor. [Yazı tipleri ve harici kütüphaneler](web/licenses.txt) kendi lisanslarını koruyor.

Qiskit’ten alınan bölümler [Apache 2.0](LICENSES/Apache-2.0.txt) kapsamında. Diğer katkıcının defteri ve `.idea/` klasörü, SC18 arşivi, `matmetcode.txt` ve üçüncü taraf içerikleri bu lisans beyanının dışında kalıyor. [Dosya bazında kapsam ve özgün bildirimler](README.md#license).
