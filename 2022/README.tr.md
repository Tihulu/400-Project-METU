# Yarıçap taramasının kodunu doğrulama

**[Adım adım kaynak kodları](https://tihulu.github.io/400-Project-METU/source-code/)** · [41 çalışmanın tamamı](../walkthroughs/) · [Kurulum](../walkthroughs/requirements.txt)

Her çalışma aynı hesapları içeren bir Jupyter notebook’u ve açıklamalı bir Python betiğiyle sunuluyor. 493 kod hücresinin çıktıları kayıtlı. The two 2022 programs revisited için [notebook’u aç](../walkthroughs/examples/phys400/two-scripts.ipynb) veya [Python kodunu incele](../walkthroughs/examples/phys400/two-scripts.py).

[English](README.md) · **Türkçe** · [Ana çalışma](../study/README.tr.md) · [Makale (İngilizce PDF)](../study/paper/Ground-State-Energy.pdf) · [LaTeX kaynağı](../study/paper/Ground-State-Energy.tex)

[Ana defterde](../study/Ground-State-Energy.tr.ipynb) modeli en baştan kuruyoruz. Bu teknik notta [2022’deki betiğin](../hawkingrad.py) hangi adımlarda modelden ayrıldığını denetleyebilirsin.

## Aynı yarıçapa neden geri dönüyoruz?

Her $r$ değeri ayrı bir statik problemi tanımlar. Aynı yarıçapa döndüğümüzde yine aynı en düşük enerjiyi bulmalıyız. [Defter ortamını kurduktan](../study/README.tr.md#run) sonra depo ana dizininde şu komutu çalıştır.

```bash
python examples/phys400/hawkingrad.py --mass 5 --radii 1 0.1 1
```

| Sırasıyla yarıçap | Kesin değer | VQE | Arşivdeki operatörün en küçük özdeğeri |
|---:|---:|---:|---:|
| 1 | 0,134281723 | 0,134281723 | 0,268563446 |
| 0,1 | 0,221688534 | 0,221688534 | 0,303221675 |
| 1 | 0,134281723 | 0,134281723 | 0,207370635 |

[Kısa örnek](../examples/phys400/hawkingrad.py) devreyi $K$ için bir kez optimize eder ve bulduğu en düşük enerjiyi her yarıçapta yeniden ölçekler. Son sütunda arşivdeki kodun kurduğu operatörün en küçük özdeğeri yer alır. Buradaki farkın iki nedeni var.

- **Pauli katsayıları.** Arşivdeki sekiz katsayıyla kurulan operatör $2K$ idi. Katsayıları ikiye bölünce kinetik enerji matrisi $K$ elde edilir.
- **İşlem sırası.** Eski döngü her yeni çarpanı önceki matrise uyguluyordu. Her adımda aynı $K$ matrisinden başlayıp $H_i=s_iK$ kurduğumuzda sonuç işlem sırasından bağımsız olur.

[İki etkiyi karşılaştır](https://tihulu.github.io/400-Project-METU/reference.tr.html#normalization) · [Katsayıları denetle](../notebooks/normalization.tr.ipynb) · [Denklem rehberi](../Reference.tr.md#simulation-map)

## 39 bağımsız hesabı tekrarla

```bash
python further/hawkingrad_fixed.py --source hawkingrad.py --out results
```

[Doğrulama betiği](../further/hawkingrad_fixed.py) arşivdeki katsayıları metin olarak okur. Tarama sırasını tersine çevirip bazı yarıçapları tekrarlayarak sonucu denetler. Ardından devreyi her yarıçap için baştan optimize eder. `results/PHYS400-39-radius.csv` dosyasını [kayıtlı sonuçlarla](../further/PHYS400-39-radius.csv) karşılaştır.

[Harmonik osilatör örneğinde](../examples/phys400/runhamiltonian.py) ayrı bir normalizasyon kontrolü var. Dört kübit için Pauli katsayılarını hesaplarken matris izlerini 16’ya bölmek gerekiyor.

[Özgün poster, sunum ve teşekkür](../Reference.tr.md#2022-arşivi) · [Kaynak ve lisans notları](../examples/phys400/NOTICE.md)
