
# Osilatör ve Schwarzschild geometrisinden esinlenen Hamiltonyenler için VQE

**[English](README.md)** · [2022 posteri](../Project%20poster%20400.pdf) · [Sunum](../Estimat%C4%B1ng%20Hamiltonian%20in%20a%203%2B0%20Schwarzchild%20Metric%20with.pdf) · [Kuramsal açıklama](../docs/model.tr.md)

**Posterde dört kübit örnek olarak kullanılıyor.** Gereken kübit sayısını problemin kodlanışı belirler. 2022 projesinde 16 durumlu bir osilatör ve 256 durumlu iki boyutlu bir sistem incelenmişti. Bu defterlerde her ikisini de deneyebilir, kübit sayısını artırınca yarıçap modelinin yapısının nasıl değiştiğini görebilirsin.

| Nereden başlamalı? | Neler deneyebilirsin? |
|---|---|
| **[Değişken kübit sayısıyla VQE](variable-width.tr.ipynb)** | 4, 5, 6, 7 ve 8 kübitli devreleri çalıştır. Sekiz kübit kullanan iki farklı Hamiltonyeni karşılaştır, dolanıklığı incele, kübit sayısını ve yarıçapı kendin seç. |
| [Posterdeki örnek](VQE.tr.ipynb) | Dört kübitli çözümü adım adım türet. SLSQP ve SPSA yöntemlerini, 39 yarıçapı ve arşiv grafiklerindeki kesişmeyi incele. |

İki defterde de çalıştırılmış hücreler, tablolar ve grafikler var. Tekrar çalıştırmak için deponun ana klasöründe Python 3.12 ortamını etkinleştirip aşağıdaki komutları kullan.

```bash
python -m pip install -r notebooks/requirements.txt
python -m jupyterlab notebooks/variable-width.tr.ipynb
```

JupyterLab’de **Kernel → Restart Kernel and Run All Cells** seçeneğini kullan. Kurulumdan sonra defterler birbirinden bağımsız ve çevrimdışı çalışır. Yeni deneyler, bilgisayarın işlemcisi üzerinde gürültüsüz durum vektörü benzetimi kullanıyor.

## Kübit sayısı artınca ne değişiyor?

Yeni deneyde [yarıçap betiğindeki](../hawkingrad.py#L32-L63) ortak kübit kullanan tensör çarpımlarını koruyup Fourier ızgarasına $n=2^{q-2}$ nokta yerleştiriyoruz. Elde edilen matrislerin satır sayısı $4n=2^q$. Bu, örneği daha fazla kübite genişletmenin olası yollarından biri. Hem ızgara hem de momentum terimlerinin kaç kübiti ortak kullandığı değişiyor.

| Mantıksal kübit $q$ | Izgara noktası $n$ | Sıfırdan farklı Pauli terimi | Kesin $E_0(K_q)$ | Ortadan ikiye ayırınca Schmidt rankı |
|---:|---:|---:|---:|---:|
| 4 | 4 | 8 | 0,196350 | 1 |
| 5 | 8 | 22 | 0,391338 | 2 |
| 6 | 16 | 64 | 0,784834 | 4 |
| 7 | 32 | 190 | 1,646325 | 4 |
| 8 | 64 | 568 | 3,285342 | 8 |

Dört kübitli temel durum, tek kübit durumlarının çarpımı olarak yazılabilir. Beş kübitli örnekte iki grup arasında dolanıklık var. Kübit sayısını sabit tuttuğumuzda yarıçap hâlâ tüm operatörü pozitif bir katsayıyla çarpıyor. Böylece aynı varyasyonel durumu bütün tarama boyunca kullanabiliyoruz. Tablodaki enerjiler **yarıçap çarpanı uygulanmadan önceki** değerlerdir. Her satır farklı bir operatörü gösteriyor.

## Hangi sonuçlar arşivden geliyor?

- **[Osilatör](../workingcopyofharmonicosc.ipynb).** `Hmtrx2D` ile tanımlanan sistemin $16\times16=256$ baz durumu sekiz kübitle kodlanabilir. Kayıtlı spektrum `numpy.linalg.eig` ile hesaplanmış. VQE çağrıları dört Pauli çarpanlı tek boyutlu `Hp` operatörünü kullanıyor. Yeni defterdeki sekiz kübitli VQE hesabı ayrı bir deney.
- **[Yarıçap taraması](../hawkingradipytsim.ipynb).** Kayıtlı kod `aer_simulator` ve `statevector_simulator` çağrılarını içeriyor. 13. slaytta dört kübitli örnek, 14. slaytta Aer sonuçları yer alıyor.
- **Fiziksel donanım.** Bu kayıtlardan gerçek işlemcideki bir çalıştırmanın kaç kübit kullandığı belirlenemiyor. Cihaz ve sonuç kaydıyla eşleştirilmiş devreden mantıksal kübit sayısı, derlenmiş devrenin yerleşiminden de hangi fiziksel kübitlerin kullanıldığı okunabilir. Cihazın toplam kapasitesi tek başına bu bilgileri vermez.

[Proje özeti ve lisans kapsamı](../README.tr.md) · [AGPL-3.0-only](../LICENSE)
