# Kara deliğin dışında bir kuantum parçacığı

**Çağıl Benibol · ODTÜ Fizik · PHYS 400** · [English](README.md)

| | Etkileşimli laboratuvar | Grafikli rapor | Çalıştırılmış defter |
|---|---|---|---|
| Türkçe | [Deneyi incele](https://tihulu.github.io/400-Project-METU/lab/tr.html) | [report.tr.pdf](report.tr.pdf) | [walkthrough.tr.ipynb](walkthrough.tr.ipynb) |
| English | [Explore the experiment](https://tihulu.github.io/400-Project-METU/lab/) | [report.pdf](report.pdf) | [walkthrough.ipynb](walkthrough.ipynb) |

**Bir kutuyu genişletmeden kara delikten uzaklaştırırsam içindeki parçacığın temel durum enerjisi nasıl değişir?** Spinsiz bir deneme parçacığını iç içe iki küresel duvar arasına hapsettim. Aynı öz genişliğe sahip düz uzaydaki kutuyla karşılaştırınca, 16 noktalı ızgarada enerjinin ilk konumda **%5,70**, son konumda **%0,10** daha yüksek olduğunu buldum.

[Her ayarda 4.096 ölçüm aldığım Aer sonuçlarını aç](https://tihulu.github.io/400-Project-METU/lab/tr.html?backend=aer&s=4096#results). En soldaki noktayı seç, **Enerji** görünümünden **Hata** görünümüne geç. İlk grafikte neredeyse üst üste binen eğrilerin arasındaki farkı ve denemeler arasındaki saçılmayı görebilirsin. Biraz aşağıda tek bir denemenin sayımları var.

## 1. Duvarlar arasındaki öz uzaklığı sabit tutuyorum

Schwarzschild geometrisinde zamanın sabit olduğu bir uzay kesiti seçtim. $G=c=\hbar=1$ birimlerinde kara deliğin kütlesi $M=5$, parçacığın kütlesi $m=1$. İç duvarı $2{,}2M$ ile $10M$ arasında taşıyorum. Her adımda radyal doğrultudaki öz uzaklığı $s$ ile ölçüp dış duvarın yerini buluyorum.

$$
s(R)=\int_{R_{\rm in}}^R\frac{dR'}{\sqrt{1-2M/R'}},\qquad s(R_{\rm out})=L=20.
$$

Açısal momentum sıfırken radyal hacim çarpanını $u=R\psi$ dönüşümüyle dalga fonksiyonuna katıyorum. Uzaysal kinetik enerji operatörü $-\Delta_\Sigma/(2m)$ bu değişkenle şu biçimi alıyor.

$$
H_\Sigma u=\frac{1}{2m}\left[-u''(s)+\frac{M}{R(s)^3}u(s)\right],\qquad u(0)=u(L)=0.
$$

Pozitif terim $R''/R$ oranından geliyor. Duvarlar uzaklaştıkça bu terim ızgaranın her noktasında küçülüyor. Enerjinin düşmesinin nedeni bu. Her konumda göreli olmayan bir parçacığın ayrı bir durağan durumunu inceliyorum. Serbest düşüş, parçacığın geometri üzerindeki etkisi ve Hawking ışıması bu modelin dışında kalıyor.

## 2. Durumu hazırlayıp ölçüyorum

Duvarlar arasına $h=L/17$ aralıkla 16 nokta yerleştiriyorum. Sonlu farklarla yazdığım kinetik enerji matrisinde $t=1/(2mh^2)$ olmak üzere köşegen elemanları $2t$, komşu noktaları bağlayan elemanlar $-t$. Köşegenin her elemanına $V_j=M/(2mR_j^3)$ terimini ekliyorum. Düz uzaydaki kutuda $V_j=0$.

Dört kübitle konumu kodluyorum. Sıfırıncı kübite bir dönüş, ardından tüm yazmaca ayrık sinüs dönüşümü uygulayarak ilk iki duran dalga modunun süperpozisyonunu hazırlıyorum.

$$
u_j(\theta)=S_{j1}\cos(\theta/2)+S_{j2}\sin(\theta/2),\qquad
S_{jk}=\sqrt{\frac{2}{17}}\sin\frac{jk\pi}{17}.
$$

Kinetik enerji bu bazda köşegen olduğu için beklenen değerini analitik olarak hesaplayabiliyorum.

$$
T(\theta)=\lambda_1\cos^2(\theta/2)+\lambda_2\sin^2(\theta/2),\qquad
\lambda_k=\frac{1-\cos(k\pi/17)}{mh^2}.
$$

Geometriden gelen katkıyı ise her açıda aldığım $S$ ölçümden buluyorum. Örneğin **0111** bit dizisinin sayı değeri 7. Bu yüzden sekizinci noktaya karşılık gelen $C_7$ sayacını bir artırıyorum.

$$
\widehat E(\theta)=T(\theta)+\frac{1}{S}\sum_{i=0}^{15}C_i V_{i+1},\qquad \sum_i C_i=S.
$$

1. [measured.py](measured.py) dört kübitli devreleri `measure_all()` ile yerel Qiskit Aer benzeticisinde çalıştırıyor. Varyasyonel kuantum özdeğer çözücüsü (VQE) önce $0,+\pi/2,-\pi/2$ açılarında ölçüm alıyor.
2. Klasik bilgisayarda üç enerji tahminine $c+a\cos\theta+b\sin\theta$ eğrisini uyduruyorum. Rotosolve, minimumun açısını $\operatorname{atan2}(-b,-a)$ ile buluyor. Bu adımda temel durumun kesin enerjisini kullanmıyorum.
3. Bulduğum açıda dördüncü ve bağımsız bir ölçüm dizisiyle enerjiyi tahmin ediyorum. Her ayarda $S=4096$ ölçüm alınca bir denemede toplam **16.384 benzetim ölçümü** yapıyorum.

Tüm devrelerde kapılar ideal. Rastgelelik sonlu sayıda ölçüm almaktan geliyor. Fiziksel bir kuantum işlemcisine iş göndermedim. Gerçek bir aygıtta sinüs dönüşümünü işlemcinin desteklediği kapılara ayırmak gerekir. Bu boyuttaki problemi klasik bilgisayarda da doğrudan çözebiliyorum.

## 3. Kuramla ölçümleri karşılaştırıyorum

**Izgaradaki kesin değeri** 16 noktalı matrisin tamamını köşegenleştirerek buldum. **İdeal VQE** iki modlu deneme uzayında beklenen enerjiyi örnekleme yapmadan en aza indiriyor. Son iki sütun, her ayarda 4.096 ölçüm aldığım **32 bağımsız Aer denemesini** özetliyor. Enerjiler model birimlerinde.

| $R_{\rm in}/M$ | Izgarada kesin | İdeal VQE | Aer ortancası | Aer 10.–90. yüzdelikler |
|---:|---:|---:|---:|---:|
| 2,2 | 0,013003094 | 0,013003141 | 0,013002646 | 0,012996525–0,013007442 |
| 3 | 0,012568736 | 0,012568743 | 0,012568265 | 0,012566633–0,012569951 |
| 5 | 0,012374397 | 0,012374397 | 0,012374469 | 0,012374065–0,012374736 |
| 10 | 0,012314312 | 0,012314312 | 0,012314311 | 0,012314282–0,012314332 |

**Eğriler neden bu kadar yakın?** İç duvar $2{,}2M$ konumundayken iki modla yetinmek enerjiyi yalnızca $4{,}68\times10^{-8}$ kadar yükseltiyor. Örneklemenin etkisi daha büyük. Ayar başına ölçüm sayısını 256’dan 4.096’ya çıkarınca ızgaradaki kesin değere göre hesapladığım hata karelerinin ortalamasının karekökü (RMSE) $1{,}71\times10^{-5}$ değerinden $4{,}87\times10^{-6}$ değerine düştü.

**Ölçüm sonucu minimumun altına inebilir mi?** $2{,}2M$ ve 4.096 ölçüm için 32 tahminin 18’i minimumun altında kaldı. Varyasyon ilkesi durumun gerçek enerji beklentisi için geçerli. Sonlu örneklem bu değerin iki yanına da düşebilir. Taralı alan denemelerin ortadaki %80’ini gösteriyor. Ortalama için güven aralığı bulmak ayrı bir hesap gerektirir.

**Izgara ne kadar fark yaratıyor?** Aynı yarıçapta 512 noktaya geçince temel durum enerjisi 0,013003094’ten 0,013038162’ye çıkıyor. Her iki değerden de **kendi çözünürlüğündeki** düz kutunun enerjisini çıkarınca 0,000701158 ve 0,000701195 buluyorum. **Eğrilik etkisi** görünümünde bu enerji farkını izleyebilirsin.

## 4. Tek bir denemeyi sayımlardan takip et

[measured.csv](measured.csv) içinde `x=2.2, shots=4096, seed=0` satırını bul. `seed` sütunu denemeleri 0’dan 31’e kadar numaralandırıyor. Aer dört ölçüm dizisinin her birinde ayrı bir rastgele sayı tohumu kullanıyor. `z*`, `p*` ve `m*` sütun gruplarının her biri bir deneme açısındaki 16 sayımı tutuyor. Bunlardan $\theta=-0{,}01535335$ radyan buluyorum. Son ölçümde en çok sekizinci nokta çıktı (`c7` = 514). `c0` ile `c15` arasındaki sayımların tamamından gelen enerji katkısı 0,000700025. Kinetik terimi de (0,012304086) ekleyince bu denemenin sonucu **0,013004111** oluyor.

- [measured-summary.csv](measured-summary.csv), 3.840 Aer denemesini 40 duvar konumu ve üç ölçüm sayısına (256, 1.024 ve 4.096) göre grupluyor. Her grupta 32 tekrar var. `position_se` ve `pauli_se` sütunları ideal açıyı sabit tutarak son ölçümün standart hatasını veriyor. Açıyı seçerken oluşan belirsizlik bu hesaba girmiyor.
- [experiment.py](experiment.py) ile ikinci bir tarama yaptım. Qiskit durum vektörünün olasılıklarından NumPy ile konum örnekledim. [runs.csv](runs.csv) üç deneme enerjisini ve son sayımları saklıyor. [results.csv](results.csv) bu 3.840 denemeyi özetliyor. [Rapordaki 1.024 ölçümlü NumPy örneğini aç](https://tihulu.github.io/400-Project-METU/lab/tr.html?backend=numpy&s=1024#results). Doğrudan karşılaştırmak için iki benzetimde de aynı ölçüm sayısını seç. Rastgele örneklemler farklı.
- Etkileşimli sayfa kayıtlı sonuçları okuyor. Tarayıcıda başlattığın yeni deneme kendi örneklerini yerel olarak üretiyor. Kayıtlı tarama aynı kalıyor.

## 5. Deneyi yeniden çalıştır

Depo kökünden başlayarak laboratuvarı deponun yanına yeni bir klasöre kopyala. Hedef klasör zaten varsa yeni bir ad seç. Kopyanın içinde Python 3.12 ortamını kurup kayıtlı verileri denetle.

```bash
python3.12 -c "import shutil; shutil.copytree('lab', '../metu-lab-run', ignore=shutil.ignore_patterns('.venv', '__pycache__'))"
cd ../metu-lab-run
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v test_experiment test_measured
```

Windows PowerShell’de `python3.12` yerine `py -3.12` kullanıp ortamı `.\.venv\Scripts\Activate.ps1` ile etkinleştir. Yalnızca yukarıdaki tek denemeyi tekrarlamak için `python -c "import measured; print(measured.batch(2.2, 4096, repeats=1)[0])"` komutunu çalıştır.

Tam tarama için kopyanın içinde her iki veri kümesini, kontrol deneyini ve raporları yeniden üret. Defter açılınca **Run All Cells** ile tüm hücreleri çalıştır.

```bash
python experiment.py --out .
python measured.py --out .
python control.py --out control.csv
python -m unittest -v test_experiment test_measured
python report.py
python -m jupyter lab walkthrough.tr.ipynb
```

[test_experiment.py](test_experiment.py) geometriyi, devreyi ve Pauli açılımını denetliyor. [test_measured.py](test_measured.py) Aer kayıtlarını kontrol ediyor. [report.py](report.py) iki dildeki raporları tablolardan oluşturuyor.

## 6. Tek bir çözümü ne zaman tekrar kullanabilirim?

[Ayrı bir kontrol deneyinde](control.py) $H(r)=s(r)K$ ve $s(r)>0$. Burada $r$ yalnızca aynı matrisin ölçeğini değiştiriyor. Rotosolve’u 39 yarıçapta bağımsız çalıştırdığımda 519.168 ölçüm kullandım. Mutlak bağıl hatanın ortancası %0,78, en yüksek değeri %15,23 çıktı. $K$’nın bütün terimleri X bazında köşegen olduğu için kübit başına iki açıyı deneyip tek çözümü tüm eğriye taşıyabildim. Böylece eğri başına 9.216 ölçüm yeterli oldu. Bu eğrideki noktalar aynı tahminin belirsizliğini paylaşıyor. [control.csv](control.csv) bağımsız denemeleri ve tek çözümü ölçeklediğim iki yöntemin 32 eşleştirilmiş tekrarını özetliyor. Küresel kabukta ise duvarlar yer değiştirince geometrik terimin konuma bağlılığı da değişiyor. Bu nedenle her yarıçapta açıyı yeniden seçiyorum.
