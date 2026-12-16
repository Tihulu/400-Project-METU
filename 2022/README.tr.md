# 2022’deki yarıçap taramasını yeniden sınamak

**Çağıl Benibol** · [University of Cologne](https://physik.uni-koeln.de/en/) · Fizik yüksek lisans öğrencisi

[English](README.md) · **Türkçe** · [Proje ana sayfası](../README.tr.md)

[Etkileşimli anlatım](https://tihulu.github.io/400-Project-METU/tr.html#corrected) · [İngilizce makale (PDF)](paper/Corrected-Radius-Scan.pdf) · [LaTeX kaynağı](paper/Corrected-Radius-Scan.tex) · [Çalıştırılmış defter](../notebooks/normalization.tr.ipynb) · [39 yarıçapın sonuçları](../further/PHYS400-39-radius.csv)

**Bir yarıçaptaki enerji, önce hangi yarıçapı seçtiğime bağlı mı?** 2022’de her nokta için dört kübitle ayrı bir statik hesap yapıyordum. Aynı yarıçapa döndüğümde aynı enerjiyi bulmam gerekir. 2026’da [arşivdeki betiği](../hawkingrad.py) bu beklentiyle yeniden inceledim.

## 1. Aynı yarıçapa iki kez uğra

Depoyu indirip ana klasöründe Python 3.12 ile [defter ortamını](../notebooks/README.tr.md) kur. Linux ve macOS’ta şu komutları çalıştır.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r notebooks/requirements.txt
python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1
```

Windows’ta PowerShell ile ortamı `py -3.12 -m venv .venv` komutuyla oluştur. `.\.venv\Scripts\Activate.ps1` ile etkinleştirip son iki komutu aynen çalıştır.

| Sırayla seçilen yarıçap | Tam çözüm | VQE | Eski operatörün minimumu |
|---:|---:|---:|---:|
| 1 | 0,134281723 | 0,134281723 | 0,268563446 |
| 0,1 | 0,221688534 | 0,221688534 | 0,303221675 |
| 1 | 0,134281723 | 0,134281723 | 0,207370635 |

[Kısa örnekte](../examples/phys400/hawkingrad.py) temel operatör $K$ için en düşük enerjiyi veren durumu bir kez buluyoruz. Pozitif $s_i=\frac12(1+M/(2r_i))^{1/4}$ çarpanı enerjiyi değiştirirken bu durumu koruyor. Son sütun, eski operatörün tam minimumunu bu ziyaret sırası için yeniden hesaplıyor.

## 2. İki düzeltmeyi ayrı ayrı dene

Arşivdeki Pauli toplamı $2K$ veriyordu. Ayrıca döngü her yeni çarpanı önceki matrise uyguluyordu. Sekiz katsayıyı ikiye bölünce ilk sorun çözülüyor. Her noktada aynı $K$ matrisinden başlayınca ikinci sorun da ortadan kalkıyor. Hedefimiz $H_i=s_iK$.

Her değişikliğin etkisini görmek için [dört operatörü karşılaştır](https://tihulu.github.io/400-Project-METU/tr.html#normalization) veya [denklem rehberini aç](../README.tr.md#simulation-map). [Osilatör örneğinde](../examples/phys400/runhamiltonian.py) ayrı bir normalizasyon var. Dört kübit için Pauli izlerini 16’ya bölmek gerekiyor.

## 3. VQE’yi 39 yarıçapta ayrı ayrı çalıştır

```bash
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
```

[Doğrulama betiği](../further/hawkingrad_fixed.py) arşivdeki katsayıları metin olarak okuyor. Yarıçap sırasını ters çevirip aynı değeri tekrarlayarak sonucu kontrol ediyor. Ardından her yarıçapta SLSQP’yi aynı başlangıç açılarından yeniden çalıştırıyor. `results/PHYS400-39-radius.csv` dosyasını [kayıtlı sonuçlarla](../further/PHYS400-39-radius.csv) karşılaştır. `fixed` ile `dense` sütunları sayısal duyarlılık içinde uyuşmalı. Kayıtlı gürültüsüz simülasyonda VQE’nin en büyük mutlak hatası model biriminde $4{,}59\times10^{-13}$.

Dördüncü dereceden kök, posterdeki modelin bir varsayımı. [Uzaysal Hamiltonyen](../notebooks/hamiltonian-check.tr.ipynb) ve [ışıma tayfı](../notebooks/hawking-vqe.tr.ipynb) ayrı hesaplar gerektiriyor. [Özgün poster ve sunum](../README.tr.md#2022-arşivi) · [Kaynak ve lisans notları](../examples/phys400/NOTICE.md)
