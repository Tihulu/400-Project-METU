# PHYS 400 · Küresel boşlukların frekanslarından geometriye

[Çalıştırılmış Türkçe notebook](PHYS400-2026.ipynb) · [İngilizce makale](paper/Matched-Cavities.pdf) · [LaTeX kaynağı](paper/Matched-Cavities.tex) · [Sayısal sonuçlar](results/)

İki küresel duvar arasındaki kütlesiz alanın ilk frekanslarından duvar konumunu ve dış metriği ne ölçüde çıkarabiliriz? Defter, bu soruyu üç deneyle ele alıyor. Eski PHYS 400 hesabıyla bağını birim zaman bileşeni üzerinden kuruyor ve parçacık enerjisindeki 1/2 katsayısını iki örnekle denetliyor.

| Deney | Test | Sonuç |
|---|---|---|
| A · Schwarzschild | Öz genişlik veya optik uzunluk sabit tutularak duvarlar kaydırılıyor. | İkinci harmonikten sapma, seçilen iki ayarda %7,527 ve %4,650 ile tepe yapıyor. |
| B · Konum | Aynı ikinci frekans oranına sahip iki yarıçap bulunuyor. | Üçüncü oran 0,911720 ve 0,921512 değerlerini alıyor. |
| C · Geometri | İki radyal oran Schwarzschild ve Damour–Solodukhin dış bölgelerinde eşleştiriliyor. | İlk dipol modu, bilinen genişlikte dördüncü radyal moddan daha ayırt edici. Genişlik serbest bırakıldığında ayrım zayıflıyor. |

## Çalıştırma

Python 3.12 ile bu klasörde bir sanal ortam oluştur. Komutlar Linux ve macOS içindir.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install jupyterlab
python -m jupyter lab PHYS400-2026.ipynb
```

Defterin tamamını üstten aşağıya çalıştır. Eski projeyi, makaleyi veya veri dosyalarını önceden indirmek gerekmez. Kod, results ve paper klasörlerini oluşturur ve aynı adlı sayısal tablolarla şekilleri yeniler. Makale metnindeki sayılar varsayılan deneyler içindir. Parametreleri değiştirirsen metindeki sayılar kendiliğinden güncellenmez. Derleme süreleri makineye, son basamaklar sayısal kütüphanelere göre değişebilir.

**Kuantum hesabı.** Dört sinüs fonksiyonuyla kurulan iki kübitlik operatörde VQE, SSVQE ve VQD çalışır. Ayrı bir testte 4–12 kübitlik konum ızgarasında Pauli katsayıları, durum hazırlama ve devre maliyeti incelenir. Optimizasyon ideal durum vektörleriyle yapılır. Son ölçümler Qiskit Aer ve çok terimli örnekleme ile sınanır. Gerçek kuantum işlemcisine iş gönderilmedi. İsteğe bağlı cihaz hücresi varsayılan olarak kapalıdır. Bu hücre için ayrıca IBM Quantum hesabı, uygun cihaz seçimi ve uyumlu qiskit-ibm-runtime kurulumu gerekir. Erişim bilgilerini deftere koyma.

## Tabloları okuma

| Dosya grubu | İçerik |
|---|---|
| scan, peaks, positions | Konum taraması, tepe araması ve aynı ikinci oranı veren A/B konumları |
| matched_modes, matched_sweep | İki referans çifti, yakın parametrelerde 18 yeniden eşleşme, saat oranı ve sayısal denetimler |
| profile_fit, frequency_noise | Genişlik ve konum uyumu, ham logaritmik frekans hatasıyla model seçimi |
| grid_pauli, embedding | Konum bazında terim sayıları, durum hazırlama kapıları ve en büyük hata |
| algorithms, basis_size, gap_bias | Eniyileme, sinüs sayısı ve iki model arasındaki farkın kesme hatası |
| aer_counts, shot_trials | 80 devrenin iki koşulda ham okumaları, devre olasılıklarından yinelenen sayım denemeleri |

Frekanslar Mω, uzunluklar M birimindedir. CSV dosyalarında ondalık ayırıcı noktadır. balanced alanı iki sınıfın doğru seçim oranlarının ortalamasıdır ve 0–1 aralığındadır. frequency_noise verisinde konum tekrar uydurulur. shot_trials verisinde konum sabittir. Aynı satırdaki yüzdeler farklı hata modelleri arasında doğrudan çevrilemez.

## Makaleyi derleme

```bash
cd paper
tectonic Matched-Cavities.tex
```

Alternatif olarak XeLaTeX ile iki kez derle. Kaynakça metnin içindedir. İki sütunlu makalenin Methods bölümünde deneyler sekiz adımda anlatılıyor. Derleme için modes.pdf, spectrum.pdf ve accuracy.pdf dosyalarını LaTeX kaynağıyla aynı klasörde tut. İlk şekil radyal dalgaları, ikinci şekil konum taramasını, üçüncü şekil iki farklı hata deneyini gösteriyor.

Bu çalışmada gökbilimsel veri kullanılmadı. Dış duvarlar arasındaki normal modlardan olay ufku, solucan deliği veya Hawking akısı gözlendiği sonucu çıkarılamaz. Sonuçlar seçilmiş parametre çiftleri ve belirtilen hata varsayımlarıyla sınırlıdır.
