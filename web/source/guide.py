# SPDX-License-Identifier: AGPL-3.0-only
"""Seven bilingual lessons paired with the runnable example, in execution order."""

from pathlib import Path
import re


_STEPS = (
    (
        "Oscillator",
        "«Oscillator|Osilatör»",
        "«My first check was the oscillator|İlk olarak osilatörü sınadım»",
        r"""
<div class="operation">«Calibration · known spectrum|Kalibrasyon · bilinen spektrum»</div>
<p>«In units where ℏ = m = ω = 1, the harmonic oscillator has energies n + ½. Use its first 16 levels to check the matrix calculation. The lowering operator a takes level n to level n − 1 with amplitude √n. That places its entries just above the diagonal.|ℏ = m = ω = 1 birimlerinde harmonik osilatörün enerjileri n + ½ biçimindedir. Matris hesabını ilk 16 düzeyle sınayalım. Alçaltma operatörü a, n düzeyini √n genliğiyle n − 1 düzeyine taşır. Bu nedenle elemanları ana köşegenin hemen üstünde yer alır.»</p>
<div class="eq">[[tex:Q=\frac{a+a^\dagger}{\sqrt{2}},\qquad P=\frac{a-a^\dagger}{i\sqrt{2}}]]</div>
<p>«The dagger takes the complex conjugate and transposes the matrix. Here a is real, so <code>a.T</code> suffices. Use matrix multiplication <code>@</code> to square the position and momentum operators.|Hançer işareti matrisin karmaşık eşleniğinin devriğini gösterir. Burada a gerçel olduğu için <code>a.T</code> yeterli. Konum ve momentum operatörlerinin karesini matris çarpımıyla <code>@</code> alıyoruz.»</p>
<div class="eq">[[tex:H_1=\tfrac12(P^2+Q^2),\qquad E_0=\tfrac12]]</div>
<p>«Four qubits can encode these 16 states. The original two-dimensional oscillator combined two such spaces, giving 256 states that fit on eight qubits. Its saved eigenvalue calculation used NumPy.|Bu 16 durum dört kübite sığar. Özgün iki boyutlu osilatör hesabında bu uzaylardan ikisi birleştirildi. Böylece sekiz kübite sığan 256 durum elde edildi. Kayıtlı özdeğer hesabı NumPy ile yapıldı.»</p>
""",
        "«The smallest eigenvalue is 0.5 to machine precision. The cutoff affects the highest level, while the ground energy survives this check.|En küçük özdeğer makine hassasiyetinde 0,5. Sonlu baz en üst düzeyi etkiliyor, temel durum enerjisi ise beklediğimiz değerde kalıyor.»",
    ),
    (
        "Fourier",
        "«Fourier transform|Fourier dönüşümü»",
        "«One state, two bases|Bir durum, iki baz»",
        r"""
<div class="operation">«Eqs. 6–10 · build the momentum block|Denklem 6–10 · momentum bloğunu kur»</div>
<p>«For the radial model, switch to four grid points indexed by j = 0, 1, 2, 3. The Fourier matrix F converts position amplitudes into momentum amplitudes. Its columns have unit norm and are mutually orthogonal, so its inverse is its adjoint.|Yarıçapa bağlı model için j = 0, 1, 2, 3 ile numaralanan dört ızgara noktasına geçelim. Fourier matrisi F, konum genliklerini momentum genliklerine dönüştürür. Sütunları birim uzunlukta ve birbirine dik olduğundan tersi eşleniğinin devriğidir.»</p>
<div class="eq">[[tex:F_{jk}=\tfrac12 e^{2\pi i jk/4},\qquad F^\dagger F=I_4]]</div>
<p>«Let D list the four momentum values on its diagonal. To apply momentum to a position vector, transform with F, multiply by D, then transform back. Read the matrix product from right to left.|D matrisinin köşegenine dört momentum değerini yazalım. Konum bazındaki bir vektöre momentum operatörünü uygulamak için önce F ile baz değiştirir, sonra D ile çarpar ve başlangıç bazına döneriz. Matris çarpımını sağdan sola oku.»</p>
<div class="eq">[[tex:D_{jj}=\sqrt{\pi/8}\,(j-2),\qquad P_d=F^\dagger D F]]</div>
<p>«Put all the amplitude at grid point 1. Its transform is the second column of F. Each entry has magnitude ½, so squaring the magnitudes gives equal probabilities.|Genliğin tamamını 1 numaralı noktaya yerleştir. Dönüşüm sonucunda F matrisinin ikinci sütununu elde ederiz. Her elemanın mutlak değeri ½ olduğu için karelerini alınca eşit olasılıklar buluruz.»</p>
""",
        "«Each momentum has probability ¼. Applying the inverse transform recovers the initial position state.|Her momentumun olasılığı ¼. Ters dönüşüm başlangıçtaki konum durumunu geri veriyor.»",
    ),
    (
        "Hamiltonian",
        "«Hamiltonian|Hamiltonyen»",
        "«Why I used four qubits|Neden dört kübit kullandım?»",
        r"""
<div class="operation">«Eq. 5 on the grid · exact minimum|Izgarada denklem 5 · kesin minimum»</div>
<p>«Momentum squared gives B = P<sub>d</sub>². Its four rows correspond to two qubits. Place it on the left, middle and right pairs of a four-qubit register. Each identity leaves the remaining qubits alone. The tensor product <code>np.kron</code> combines the factors.|Momentumun karesini alarak B = P<sub>d</sub>² matrisini buluruz. Dört satırı iki kübite karşılık gelir. B’yi dört kübitin soldaki, ortadaki ve sağdaki çiftlerine sırayla yerleştirelim. Birim matrisler diğer kübitleri olduğu gibi bırakır. Çarpanları <code>np.kron</code> ile tensör çarpımında birleştiririz.»</p>
<div class="eq">[[tex:\begin{aligned}2K={}&B\otimes I_2\otimes I_2\\&+I_2\otimes B\otimes I_2\\&+I_2\otimes I_2\otimes B\end{aligned}]]</div>
<p>«I used the two middle qubits more than once. With three independent axes I would need six qubits, and all three momenta could be zero at once. I checked this in the <a href="ROOT_URLnotebooks/radius-study.ipynb">new calculation</a>. The positive floor π/16 depends on this encoding.|Ortadaki iki kübiti birden fazla kez kullandım. Üç bağımsız eksen için altı kübit gerekirdi. O durumda üç momentum da aynı anda sıfır olabiliyor. Bunu <a href="ROOT_URLnotebooks/radius-study.tr.ipynb">yeni hesapta</a> sınadım. π/16 alt sınırı seçtiğim kodlamaya bağlı.»</p>
<div class="eq">[[tex:H=sK,\quad s=\tfrac12\left(1+\frac{M}{2r}\right)^{1/4}]]</div>
<p>«The poster follows Eq. 5. Eq. 11 adds the three B blocks without dividing each by two. Eq. 12 writes that larger operator in Pauli form. The code here takes the first line.|Posterde 5. denklemi kullandım. 11. denklemde üç B bloğu ikiye bölünmeden toplanıyor. 12. denklem bu büyük operatörü Pauli bazında yazıyor. Buradaki kod ilk satırı kullanıyor.»</p>
<div class="eq">[[tex:\begin{aligned}H_5&=sK\\ H_{11}=H_{12}&=s(B_x+B_y+B_z)=2sK\end{aligned}]]</div>
<p>«The positive factor s scales every eigenvalue and preserves their order. We can diagonalize K once and multiply its lowest eigenvalue by s.|Pozitif s çarpanı tüm özdeğerleri aynı oranda ölçekler ve sıralarını korur. K matrisini bir kez köşegenleştirip en küçük özdeğeri s ile çarpmak yeterli.»</p>
""",
        "«For four qubits the minimum of K is π/16. With M = 5 and r = 1 the minimum of H is 0.134281723 in model units.|Dört kübit için K’nin en küçük özdeğeri π/16. M = 5 ve r = 1 için H’nin en küçük özdeğeri model birimlerinde 0,134281723.»",
    ),
    (
        "Pauli",
        "«Pauli terms|Pauli terimleri»",
        "«Four signs determine the energy|Enerjiyi belirleyen dört işaret»",
        r"""
<div class="operation">«Eqs. 11–12 · compare the coefficients with K|Denklem 11–12 · katsayıları K ile karşılaştır»</div>
<p>«Choose I, X, Y or Z at each qubit. The 256 possible products form an orthogonal basis for four-qubit operators. Multiplying K by a product S and taking the trace isolates its coefficient. Divide by the dimension because the trace of S² is 16.|Her kübit için I, X, Y veya Z seç. Olası 256 çarpım dört kübitli operatörler için dik bir baz oluşturur. K’yi bir S çarpımıyla çarpıp izini aldığımızda o terimin katsayısını ayırırız. S² matrisinin izi 16 olduğu için sonucu bu boyuta böleriz.»</p>
<div class="eq">[[tex:K=\sum_S c_S S,\qquad c_S=\frac{\operatorname{Tr}(SK)}{16}]]</div>
<p>«In this four-qubit example only I and X appear. Give each X its eigenvalue +1 or −1. Label the signs x₁ through x₄ from left to right, in Qiskit order q₃ q₂ q₁ q₀. For instance, IXXI contributes the product x₂x₃ times its coefficient.|Dört kübitli bu örnekte yalnızca I ve X kalıyor. Her X için +1 veya −1 özdeğerini seç. Qiskit’in q₃ q₂ q₁ q₀ sırasını izleyerek işaretleri soldan sağa x₁’den x₄’e numaralandır. Örneğin IXXI teriminin katkısı, katsayısı ile x₂x₃ çarpımıdır.»</p>
<div class="eq">[[tex:\begin{aligned}\frac{32E_K}{\pi}={}&9+x_1+3x_2+3x_3+2x_4\\&+2(x_1x_2+x_2x_3+x_3x_4)\end{aligned}]]</div>
<p>«I get the same eight terms for the Hamiltonian in Eq. 12 by doubling each coefficient of sK. Here X₁ acts on the leftmost qubit and I acts on all four.|12. denklemdeki Hamiltonyeni elde etmek için sK’nin sekiz katsayısını ikiyle çarpıyorum. X₁ en soldaki kübite etki ediyor. I dört kübitin birim operatörü.»</p>
<div class="eq">[[tex:\begin{aligned}
H_{12}=\frac{s\pi}{16}\big[&9I+X_1+3X_2+3X_3\\
&+2X_4+2X_1X_2\\
&+2X_2X_3+2X_3X_4\big]
\end{aligned}]]</div>
<p>«Try changing a sign. Which of the 16 arrangements gives the lowest energy? For larger grids, recompute the coefficients first. At five qubits Y terms already appear.|Bir işareti değiştir. 16 dizilimden hangisi en düşük enerjiyi veriyor? Daha büyük ızgaralarda önce katsayıları yeniden hesaplamak gerekir. Beş kübitte Y terimleri de ortaya çıkıyor.»</p>
BITLAB
""",
        "«Eight terms reconstruct K. The signs (+, −, +, −) give 9 + 1 − 3 + 3 − 2 − 6 = 2 in units of π/32, recovering π/16.|Sekiz terim K matrisini geri veriyor. (+, −, +, −) işaretleri π/32 biriminde 9 + 1 − 3 + 3 − 2 − 6 = 2 sonucunu veriyor. Böylece π/16 değerini yeniden buluyoruz.»",
    ),
    (
        "Variational",
        "«Variational circuit|Varyasyonel devre»",
        "«Can a circuit find the same minimum?|Devre aynı minimumu bulabilir mi?»",
        r"""
<div class="operation">«Eqs. 13–14 · ideal VQE on K|Denklem 13–14 · K üzerinde ideal VQE»</div>
<p>«Expand a normalized trial state in the eigenstates of K. Each squared amplitude is a probability. The mean energy is a weighted average, so it cannot fall below the smallest eigenvalue of K.|Normu bir olan deneme durumunu K’nin özdurumları cinsinden açalım. Her genliğin mutlak değerinin karesi bir olasılıktır. Enerjinin beklenen değeri bir ağırlıklı ortalama olduğundan K’nin en küçük özdeğerinin altına inemez.»</p>
<div class="eq">[[tex:\begin{aligned}\lvert\psi(\theta)\rangle&=\sum_n a_n(\theta)\lvert E_n\rangle\\\langle K\rangle_\theta&=\sum_n \lvert a_n(\theta)\rvert^2 E_n\ge E_0(K)\end{aligned}]]</div>
<p>«The variational quantum eigensolver (VQE) prepares the trial state using four layers of Y rotations. Between layers, controlled Z gates connect every qubit pair. There are 16 adjustable angles. The seed fixes their starting values.|Varyasyonel kuantum özdeğer çözücüsü (VQE) deneme durumunu dört katman Y dönüşüyle hazırlar. Katmanların arasında kontrollü Z kapıları her kübit çiftini birbirine bağlar. Ayarlanabilir 16 açı vardır. Rastgele sayı tohumu bu açıların başlangıç değerlerini belirler.»</p>
<p>«The statevector estimator computes the mean energy at each trial point. SLSQP uses nearby values to decide how to change the angles. Once it finishes, multiply by s to compare with the energy of H.|Durum vektörü benzetimi her denemede ortalama enerjiyi hesaplar. SLSQP yakın noktalardaki değerlere bakarak açıları nasıl değiştireceğine karar verir. Sonucu H’nin enerjisiyle karşılaştırmak için s ile çarp.»</p>
""",
        "«The seeded run gives about 0.134281723. Digits near the numerical tolerance can vary across platforms.|Bu başlangıçla yaklaşık 0,134281723 elde ediyoruz. Sayısal toleransa yakın basamaklar platforma göre değişebilir.»",
    ),
    (
        "Readout",
        "«Measurement|Ölçüm»",
        "«Turn measured bits into an energy|Ölçülen bitlerden enerjiye geçelim»",
        r"""
<div class="operation">«Simulated shots · estimate s⟨K⟩|Benzetimde ölçüm · s⟨K⟩ tahmini»</div>
<p>«A Hadamard gate on each qubit maps the X eigenstates + and − to the bits 0 and 1. Read the four bits from left to right in the same order as the Pauli terms. For IXXI, only the middle two bits count. Matching bits give +1 and different bits give −1.|Her kübite uygulanan Hadamard kapısı + ve − ile gösterilen X özdurumlarını sırasıyla 0 ve 1 bitlerine dönüştürür. Dört biti soldan sağa, Pauli terimleriyle aynı sırada oku. IXXI için yalnızca ortadaki iki bit önemlidir. Aynı değerdeki bitler +1, farklı bitler −1 verir.»</p>
<div class="eq">[[tex:\chi_S(b)=(-1)^{\sum_{j:\,S_j=X} b_j}]]</div>
<p>«For bit string b, let N<sub>b</sub> be its count in N shots. Average the sign for each term using the observed frequencies, then multiply by the coefficients and the scale. All eight terms can use the same shots here.|N ölçümde b bit dizisini N<sub>b</sub> kez gözlemlediğimizi düşünelim. Her terimin işaretini gözlenen sıklıklarla ağırlıklandırıp ortalamasını al. Ardından katsayılarla ve ölçek çarpanıyla çarp. Bu örnekte sekiz terim için aynı ölçümleri kullanabiliriz.»</p>
<div class="eq">[[tex:\widehat E=s\sum_S c_S\sum_b\frac{N_b}{N}\chi_S(b)]]</div>
""",
        "«The seeded simulation returned 0101 in all 4,096 shots, giving 0.134281723. This bit string corresponds to (+, −, +, −) in the X basis.|Bu benzetimde 4.096 ölçümün tamamında 0101 elde edildi. Enerji 0,134281723 çıktı. Bu bit dizisi X bazında (+, −, +, −) durumuna karşılık gelir.»",
    ),
    (
        "Device",
        "«Quantum hardware|Kuantum donanımı»",
        "«How would a hardware run differ?|Gerçek donanımda ne değişir?»",
        r"""
<div class="operation">«Optional hardware · same observable|İsteğe bağlı donanım · aynı gözlenebilir»</div>
<p>«The circuit still has four logical qubits even if the device has many more physical qubits. The transpiler maps logical wires to physical sites and adapts gates to the available connections. Check the printed final layout. The measurement instructions retain the logical order of the classical bits.|Aygıtta çok daha fazla fiziksel kübit bulunsa bile devre dört mantıksal kübit kullanır. Derleyici, devre hatlarını fiziksel kübitlere eşler ve kapıları mevcut bağlantılara uyarlar. Yazdırılan son eşlemeyi kontrol et. Ölçüm komutları klasik bitlerin mantıksal sırasını korur.»</p>
<p>«Keep the angles and readout rule fixed when comparing local and hardware samples. Compare the energy estimated from hardware counts with the exact reference. Finite sampling, gate errors and readout errors can all affect this difference.|Yerel benzetim ve donanım sonuçlarını karşılaştırırken açıları ve ölçüm kuralını sabit tut. Donanımdan gelen sayımlarla kestirilen enerjiyi kesin referansla karşılaştır. Sınırlı ölçüm sayısı, kapı hataları ve okuma hataları bu farkı etkileyebilir.»</p>
<div class="eq">[[tex:\Delta E=\widehat E_{\mathrm{QPU}}-s\,\frac{\pi}{16}]]</div>
<p>«<strong>Optional hardware submission.</strong> The switch defaults to <code>False</code>. To submit a real job, use the <a href="#hardware">separate IBM environment</a>, configure your IBM account outside the script and check your access and usage limits before enabling the switch. Keep credentials private. Record the device, layout, job ID and counts with the result.|<strong>İsteğe bağlı donanım çalıştırması.</strong> Başlangıçta anahtar <code>False</code> değerindedir. Gerçek bir iş göndermek için <a href="#hardware">ayrı IBM ortamını</a> kur, IBM hesabını betik dışında yapılandır ve anahtarı açmadan önce erişimini ve kullanım sınırlarını kontrol et. Erişim bilgilerini gizli tut. Sonuçla birlikte aygıt adını, eşlemeyi, iş kimliğini ve sayımları kaydet.»</p>
""",
        "«With the switch off, no job is submitted and no hardware result is printed. The optional block measures an already optimized circuit once per shot.|Anahtar kapalıyken iş gönderilmez ve donanım sonucu yazdırılmaz. İsteğe bağlı bölüm, açıları önceden ayarlanmış devreyi her denemede bir kez ölçer.»",
    ),
)


def guide():
    """Return the topic controls and lessons before translation and math rendering."""
    source = (Path(__file__).resolve().parents[1] / "vqe_example.py").read_text(encoding="utf-8")
    fields = re.split(r"^# %% ([^\n]+)\n", source, flags=re.MULTILINE)
    if fields[1::2] != [lesson[0] for lesson in _STEPS]:
        raise ValueError("Update lesson ordering to match vqe_example.py")
    topics, lessons = [], []
    for index, (lesson, code) in enumerate(zip(_STEPS, fields[2::2], strict=True)):
        _, label, title, explanation, result = lesson
        number = f"{index + 1:02d}"
        pressed = "false" if index else "true"
        hidden = " hidden" if index else ""
        topics.append(
            f'<button data-step="{index}" aria-pressed="{pressed}">'
            f'<span>{number}</span>{label}</button>'
        )
        lessons.append(
            f'<article data-lesson="{index}"{hidden}><h3>{title}</h3>\n'
            f'{explanation.strip()}\n'
            f'<div class="snippet"><div><span>Python · {number}</span>'
            '<button class="copy">ICON(copy)«Copy|Kopyala»</button></div>'
            f'<pre><code>[[py:{code.strip()}]]</code></pre></div>\n'
            f'<p class="result">{result}</p></article>'
        )
    return "\n".join(topics), "\n".join(lessons)
