# Dört sinüs modu on altı konumdan daha iyi sonuç verebilir mi?

[English](modern.md) · [Kabuğun Hamiltonyeni](hamiltonian.tr.md) · [Python](modern.py) · [Örnekleme sonuçları](modern.csv) · [Testler](test_modern.py)

Düz bir kutunun ilk sinüs modu, eğri uzaydaki kabuğun temel durumuna zaten çok yakın. O hâlde bu durumu 64 kez ölçüp gördüğüm bütün konumları hesaba kattığımda enerji neden bu kadar sapıyor?

Nedeni örgü üzerinde görmek kolay. Örneklemede kaçırdığım her noktada deneme dalga fonksiyonunu sıfıra zorluyorum. Ortadaki tek bir eksik nokta bile kutuyu ikiye bölebiliyor. Oysa birkaç sinüs modu en başından kutunun tamamına yayılıyor.

**Karşılaştırdığım nicelikler** 16 konumlu radyal kabuğun en küçük özdeğerini yaklaşık olarak buluyorum. İkinci türevi öz uzaklığa göre alıyorum. Sinüs modlarına izdüşümü ölçümle konum seçimiyle karşılaştırıyorum. Buradaki dört kübit konumları kodluyor. 12. denklemde aynı sayıda kübit örtüşen üç momentum bloğunu taşıyordu.

$$
H_{\rm shell}u=\frac{-u^{\prime\prime}+(M/R^3)u}{2m}
$$

[Denklemler ve deneyler](https://tihulu.github.io/400-Project-METU/tr.html#simulation-map) · [Sunumda aç](https://tihulu.github.io/400-Project-METU/tr.html#presentation-equations) · [Yöntemler ve çıktılar](../docs/model.tr.md#simulation-map)

## Tek Hamiltonyen, iki baz

Sabit bir uzay kesitinde spinsiz bir test parçacığı ele alıyorum. $G=c=\hbar=1$ birimlerinde parçacığın kütlesi $m=1$, kaynağın kütlesi $M=5$. Radyal dalga fonksiyonu $R/M=2.5$ ve $6$ konumlarındaki duvarlarda sıfır. Açısal momentum $\ell=0$ için radyal kısmı $u(s)/R(s)$ olarak yazıyorum. Burada $s$ iç duvardan itibaren ölçülen öz uzaklık.

$$
ds=\frac{dR}{\sqrt{1-2M/R}},\qquad
Hu=\frac{1}{2m}\left(-u''+\frac{M}{R^3}u\right).
$$

İki duvar arasına 16 iç nokta yerleştiriyorum. Örgü aralığı $h$, duvarlar arasındaki öz uzaklığın 17’ye bölümü. Matrisin sıfırdan farklı elemanları şunlar.

$$
H_{jj}=\frac{2/h^2+M/R_j^3}{2m},\qquad
H_{j,j+1}=H_{j+1,j}=-\frac{1}{2mh^2}.
$$

Referansım **bu 16 noktalı matrisin** en küçük özdeğeri $E_0=0.007884175626$. Dört kübitten okunan her bit dizisi bir konuma karşılık geliyor. Örneğin `0101`, Python’da 5 numaralı indis, yani altıncı iç nokta. Denklemde indisleri $j,k=1,\ldots,16$ alırsam düz kutunun modları ve ilk modu ölçtüğümde her konumun olasılığı şöyle yazılıyor.

$$
S_{jk}=\sqrt{\frac{2}{17}}\sin\frac{\pi jk}{17},
\qquad p_j=|S_{j1}|^2 .
$$

## Ölçümde neleri kaçırıyorum?

[Örneklemeye dayalı kuantum köşegenleştirme](https://arxiv.org/abs/2405.05068) (SQD) yönteminin en sade hâlini denedim. Kabuğun VQE devresinde açıyı sıfıra ayarlayınca Qiskit devresi $S_1$ durumunu hazırlıyor. İdeal durum vektörünü konum bazında örnekliyorum. Burada her bit dizisi geçerli. Gördüğüm farklı konumları $A$ kümesinde topluyor, bu konumların katsayılarını klasik bilgisayarda buluyorum.

$$
H_{AA}c=E_Ac,\qquad
u_A=c,\quad u_{\bar A}=0,\qquad
r=Hu-E_Au .
$$

En küçük özdeğeri alıp ona karşılık gelen $c$ vektörünü birim uzunluğa getiriyorum. Varyasyon ilkesinden $E_A\ge E_0$ gelir. Artık vektörü $r$’yi yalnızca $A$ üzerinde kontrol etseydim tek nokta bile kusursuz görünürdü. Tüm uzayda hesaplanan $\lVert r\rVert_2$ normu dışarıda bıraktığım konumlarla etkileşimi gösteriyor.

İkinci hesapta [Miura’nın etkin seçim kuralını](https://arxiv.org/abs/2603.13536) uyarladım. Her çözümden sonra en yüksek puanı alan eksik noktayı ekleyip matrisi yeniden köşegenleştiriyorum. İki nokta ekleyince veya bağlaşım kalmayınca duruyorum.

$$
a_k=\frac{|r_k|^2}{\max(|H_{kk}-E_A|,10^{-12})},\qquad k\notin A.
$$

İki hesap da aynı ölçümleri kullanıyor. İkinci hesapta klasik bilgisayarda en çok iki ek özdeğer problemi çözüyorum. Küçük matrislere NumPy yetiyor. Gürültülü örnekleri düzeltmek için [Qiskit SQD paketinde](https://qiskit.github.io/qiskit-sqd/) ek yöntemler var.

## 64 tekrarda ne çıktı?

400’den 463’e kadar her rastgele sayı tohumu için 2.048 örnek aldım. Daha az ölçümlü denemelerde aynı dizinin ilk bölümünü kullanıyorum. Tablodaki hatalar model birimlerinde $|E_A-E_0|$ değerinin medyanı. “Tam” sütunları 16 noktanın tamamına ulaşılan tekrar sayısını gösteriyor. $10^{-14}$ altındaki değerleri ≈0 olarak yazdım.

| Ölçüm | Örnekleme hatası | Tam | En çok iki ekleme sonrası hata | Tam |
|---:|---:|---:|---:|---:|
| 16 | 0.03634 | 0/64 | 0.01046 | 0/64 |
| 32 | 0.007613 | 0/64 | 0.003475 | 3/64 |
| 64 | 0.003520 | 0/64 | ≈0 | 35/64 |
| 128 | 0.002075 | 16/64 | ≈0 | 59/64 |
| 256 | 0.0009365 | 31/64 | ≈0 | 64/64 |
| 512 | ≈0 | 52/64 | ≈0 | 64/64 |

64 ölçümde eklemelerden sonra medyan sıfıra iniyor ama hatanın 90. yüzdelik değeri hâlâ 0.002075. Üstelik 16 nokta da hesaba girdiğinde zaten matrisin tamamını çözüyorum. [CSV dosyasında](modern.csv) dokuz ölçüm sayısının tümü var. `sqd` ve `active` için `dim`, `err` ve `res` sırasıyla alt uzay boyutunun, mutlak enerji hatasının ve tüm uzaydaki artık normunun medyanları. `p90` hatanın 90. yüzdelik değeri, `full` ise tam baza ulaşan tekrar sayısı.

## Bu kabukta dört kübiti nasıl daha iyi kullanabilirim?

Sinüs bazında aynı başlangıç durumu tek bir koordinata karşılık geliyor. Seçim kuralını klasik bilgisayarda $S^\mathsf{T}HS$ matrisine uyguladığımda sırasıyla 2, 3 ve 4. modlar seçiliyor. Bunu bağımsız olarak sınamak için ilk dört modun oluşturduğu gerçel simetrik $B$ bloğunu Qiskit ile yeniden kurdum. Her enerjiyi aynı 31 terimli Pauli operatörünün ideal beklenen değeri olarak hesapladım.

$$
\begin{aligned}
B_{ii}&=\langle S_i|H|S_i\rangle,\\
|v_{ij}\rangle&=(|S_i\rangle+|S_j\rangle)/\sqrt2,\\
B_{ij}&=\langle v_{ij}|H|v_{ij}\rangle-(B_{ii}+B_{jj})/2.
\end{aligned}
$$

Dört modu tek tek ve altı farklı ikili süperpozisyon hâlinde hazırlayarak enerjiyi toplam on kez hesaplıyorum. Burada [çok durumlu VQE](https://arxiv.org/abs/1901.01234) çalışmasındaki girişim fikrini sabit bir bazda kullanıyorum. Ardından $B$’yi doğrudan köşegenleştiriyorum. Aşağıdaki enerjilerin hepsi aynı örgüye ait.

| Alt uzay | Enerji | Mutlak hata |
|---|---:|---:|
| İlk mod | 0.007885493339 | $1.32\times10^{-6}$ |
| İki modlu VQE | 0.007884229764 | $5.41\times10^{-8}$ |
| Üç mod, klasik izdüşüm | 0.007884182604 | $6.98\times10^{-9}$ |
| Dört mod, kuantum devresi | 0.007884176710 | $1.08\times10^{-9}$ |

Dört modda hata iki moda göre yaklaşık 50 kat azaldı. Buradaki kazanım, fiziksel probleme uygun bir alt uzayı genişletmekten geliyor. Tek açılı VQE bu denemede 33 enerji hesabı yaptı. Bu iki sayıdan donanımda gereken ölçüm sayısını veya çalışma süresini çıkaramayız. Sinüs dönüşümünü ve bütün durum vektörlerini yerel olarak simüle ettim. Bu üç köşegenli matris için önce klasik çözücüyle [örgüyü sıklaştırırdım](shell.csv). 16 noktadan 1.024 noktaya geçmek bile referans enerjiyi yaklaşık $2.15\times10^{-5}$ değiştiriyor.

## Çalıştırma

Deponun kök dizininde Python 3.12 kullanıyorum. Program mod karşılaştırmasını ekrana yazıyor, örnekleme sonuçlarını `results/modern.csv` dosyasına kaydediyor. Cihaz hesabı gerekmiyor.

~~~bash
python -m pip install -r reproduction/requirements.txt
python further/modern.py --out results
python -m unittest discover -s further -p test_modern.py
~~~

Tek bir denemeyi incelemek için aşağıdaki kodu çalıştırabilirsin. Her eklemeden önce ve sonra seçilen indisleri (sıfırdan başlayarak), alt uzayın en düşük enerjisini ve tüm uzaydaki artık normunu gösterir. 400 numaralı tohumda iç örgünün iki uç noktası da ölçümlerde eksik kaldı. Önce 15, sonra 0 numaralı indisi ekleyince enerji 0.01000978’den 0.00882067’ye, ardından 0.00788418’e indi.

~~~python
import numpy as np
from further import hamiltonian, modern

H, sine, exact = modern.shell_problem()
state = hamiltonian.trial(0, sine)
sites = modern.sample_sites(state, shots=64, seed=400)
for fit in modern.expand(H, sites):
    print(fit.indices, fit.energy, np.linalg.norm(fit.residual))
~~~
