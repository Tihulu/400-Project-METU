# Kara deliğin dışında bir kuantum parçacığı

**Çağıl Benibol · ODTÜ Fizik · PHYS 400** · [English](README.md)

| | Etkileşimli laboratuvar | Grafikli rapor | Çalıştırılmış defter |
|---|---|---|---|
| Türkçe | [Deneyi incele](https://tihulu.github.io/400-Project-METU/lab/tr.html) | [report.tr.pdf](report.tr.pdf) | [walkthrough.tr.ipynb](walkthrough.tr.ipynb) |
| English | [Explore the experiment](https://tihulu.github.io/400-Project-METU/lab/) | [report.pdf](report.pdf) | [walkthrough.ipynb](walkthrough.ipynb) |

**Bir kutuyu genişletmeden kara delikten uzaklaştırırsam içindeki parçacığın en düşük enerjisi nasıl değişir?** Spinsiz bir deneme parçacığını iç içe iki küresel duvar arasına hapsettim. Aynı öz genişliğe sahip düz uzaydaki kutuyla karşılaştırınca, 16 noktalı ızgarada enerjinin ilk konumda **%5,70**, son konumda **%0,10** daha yüksek olduğunu buldum.

## 1. Duvarlar arasındaki öz uzaklığı sabit tutuyorum

Schwarzschild geometrisinde zamanın sabit olduğu bir uzay kesiti seçtim. $G=c=\hbar=1$ birimlerinde kara deliğin kütlesi $M=5$, parçacığın kütlesi $m=1$. İç duvarı $2{,}2M$ ile $10M$ arasında taşıyorum. Her adımda radyal doğrultudaki öz uzaklığı $s$ ile ölçüp dış duvarın yerini buluyorum.

$$
s(R)=\int_{R_{\rm in}}^R\frac{dR'}{\sqrt{1-2M/R'}},\qquad s(R_{\rm out})=L=20.
$$

Açısal momentum sıfırken radyal hacim çarpanını $u=R\psi$ dönüşümüyle dalga fonksiyonuna katıyorum. Uzaysal kinetik enerji operatörü $-\Delta_\Sigma/(2m)$ bu değişkenle şu biçimi alıyor.

$$
H_\Sigma u=\frac{1}{2m}\left[-u''(s)+\frac{M}{R(s)^3}u(s)\right],\qquad u(0)=u(L)=0.
$$

Pozitif terim $R''/R$ oranından geliyor ve duvarlar uzaklaştıkça küçülüyor. Hesapladığım nicelik, bu uzay kesitinde hapsolmuş parçacığın göreli olmayan kinetik enerjisi. Parçacığın geometri üzerindeki etkisini ihmal ediyorum. Serbest düşüş ve Hawking ışıması bu modelin dışında kalıyor.

## 2. Devreyi kurup açıyı seçiyorum

Dört kübitle duvarlar arasındaki 16 noktayı kodluyorum. Sıfırıncı kübite bir dönüş, ardından tüm yazmaca ayrık sinüs dönüşümü uygulayarak en düşük iki duran dalga modunu karıştırıyorum. Kinetik katkıyı $T(\theta)$ analitik olarak hesaplıyorum. Konumla değişen terimi ise ölçümlerden buluyorum. Okuduğum dört bitin sayı değeri $i$ ise $i+1$ konumuna karşılık gelen $C_i$ sayacını bir artırıyorum.

$$
\widehat E(\theta)=T(\theta)+\frac{1}{B}\sum_{i=0}^{15}C_i\frac{M}{2mR_{i+1}^3}.
$$

Varyasyonel kuantum özdeğer çözücüsü (VQE), $0,+\pi/2,-\pi/2$ açılarında enerjiyi örnekleyip üç noktaya bir sinüs eğrisi uyduruyor. Eğrinin minimumundaki açıda bağımsız bir ölçüm dizisi daha alıyorum. Her denemede toplam $4B$ ölçüm var. İdeal kapılarla Qiskit’in durum vektörü olasılıklarını hesaplıyor, NumPy ile çok terimli dağılımdan örnek çekiyorum. Gerçek bir işlemcide sinüs dönüşümünü aygıtın kapılarına ayırmak gerekir. Bu boyuttaki problemi klasik bilgisayarda da doğrudan çözebiliyorum.

## 3. Kuramla ölçümleri karşılaştırıyorum

[Sonuçları aç](https://tihulu.github.io/400-Project-METU/lab/tr.html?s=1024#results) ve $B=1024$ seç. Her satır 32 denemeyi özetliyor. Kesin değeri 16 noktalı matrisin tamamını köşegenleştirerek buldum. İdeal VQE’de iki modlu deneme uzayında beklenen değerleri doğrudan hesapladım.

| $R_{\rm in}/M$ | Kesin | İdeal VQE | Ölçümlerin ortancası | 10.–90. yüzdelikler |
|---:|---:|---:|---:|---:|
| 2,2 | 0,013003094 | 0,013003141 | 0,013000118 | 0,012987118–0,013015676 |
| 3 | 0,012568736 | 0,012568743 | 0,012568047 | 0,012565089–0,012571730 |
| 5 | 0,012374397 | 0,012374397 | 0,012374352 | 0,012373721–0,012374983 |
| 10 | 0,012314312 | 0,012314312 | 0,012314320 | 0,012314258–0,012314429 |

İç duvar $2{,}2M$ konumundayken 32 tahminin 22’si ızgaradaki kesin minimumun altında kaldı. Sonlu sayıda ölçüm, tahmini iki yönde de kaydırabilir. Varyasyon ilkesi durumun gerçek enerji beklentisi için geçerli. Izgarayı 512 noktaya çıkardığımda referans 0,013038162 oluyor. Eğriliğin etkisini hesaplarken bu yüzden **aynı çözünürlükteki** düz kutunun enerjisini çıkarıyorum.

Raporda her ayar için 1.024 ölçüm kullandım. Defter ve [etkileşimli tarama](https://tihulu.github.io/400-Project-METU/lab/tr.html?s=4096#results) 4.096 ile açılıyor. Bir ayardaki ölçüm sayısını raporda $B$, sayfada $S$ ile gösteriyorum. Her iki durumda da üç diziyle açıyı seçiyor, dördüncü diziyle enerjiyi ölçüyorum.

## 4. Deneyi yeniden çalıştır

Depo kökünden `lab/` dizinine geç. Aşağıdaki Python 3.12 komutları üç CSV dosyasını ve iki raporu aynı konumda yeniden oluşturur. Testler betiklerin yanındaki tabloları okur.

```bash
cd lab
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python experiment.py --out .
python control.py --out control.csv
python -m unittest -v test_experiment
python report.py
python -m jupyter lab walkthrough.tr.ipynb
```

Windows PowerShell’de ortamı `py -3.12 -m venv .venv` ile kurup `.\.venv\Scripts\Activate.ps1` ile etkinleştir. Kayıtlı dosyaları korumak istersen komutları klasörün bir kopyasında çalıştır.

- [experiment.py](experiment.py), 40 duvar konumu ve üç ölçüm bütçesi için [results.csv](results.csv) tablosunu üretir. Her dizide 256, 1.024 veya 4.096 ölçüm var. Tabloda ızgara referanslarını, deneme istatistiklerini ve sabit açıda son okumanın standart hatalarını bulabilirsin.
- [runs.csv](runs.csv) dosyasında 3.840 denemenin üçer eğitim enerjisi (0, +π/2, −π/2), açıları, enerjileri ve son ölçüm histogramları var. Rapordaki örneği bulmak için `x=2.2, shots=1024, seed=0` satırına bak. Tarayıcıdaki benzetimin kendi rastgele sayı üreteci var.
- [test_experiment.py](test_experiment.py) sayımlardan her enerjiyi yeniden hesaplar, geometriyi, devreyi ve Pauli açılımını denetler. [report.py](report.py) grafikleri kayıtlı verilerden çizer.

## 5. Ayrı bir kontrol deneyi

[control.py](control.py) dosyasında $H(r)=s(r)K$ ve $s(r)>0$. Burada $r$ yalnızca aynı matrisin ölçeğini değiştiriyor. Rotosolve’u 39 yarıçapta bağımsız çalıştırdığımda 519.168 ölçüm kullandım. Mutlak bağıl hatanın ortancası %0,78, en yüksek değeri %15,23 çıktı. $K$’nın bütün terimleri X bazında köşegen olduğu için kübit başına iki açıyı deneyip tek çözümü tüm eğriye taşıyabildim. Böylece eğri başına 9.216 ölçüm yeterli oldu. Bu eğrideki noktalar aynı tahminin belirsizliğini paylaşıyor. [control.csv](control.csv) bağımsız denemeleri ve tek çözümü ölçeklediğim iki yöntemin 32 eşleştirilmiş tekrarını özetliyor. Küresel kabukta ise duvarlar yer değiştirince enerjiyi yeniden en aza indirmek gerekiyor.
