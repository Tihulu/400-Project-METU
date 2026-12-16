from pathlib import Path
import re, json, csv
from guide import guide
src=Path(__file__).resolve().parent
dist=src.parent
repo='https://github.com/Tihulu/400-Project-METU'
icons={
'github':'<path fill="currentColor" stroke="none" d="M12 .7a11.5 11.5 0 0 0-3.63 22.4c.57.11.78-.24.78-.55v-2.16c-3.2.7-3.87-1.36-3.87-1.36-.52-1.34-1.28-1.7-1.28-1.7-1.05-.7.08-.7.08-.7 1.15.08 1.76 1.2 1.76 1.2 1.03 1.75 2.69 1.25 3.35.95.1-.74.4-1.25.73-1.54-2.55-.29-5.22-1.27-5.22-5.68 0-1.25.44-2.27 1.18-3.07-.12-.29-.51-1.46.11-3.05 0 0 .97-.31 3.16 1.17a11 11 0 0 1 5.76 0c2.2-1.48 3.15-1.17 3.15-1.17.63 1.59.24 2.76.12 3.05a4.42 4.42 0 0 1 1.18 3.07c0 4.42-2.68 5.39-5.24 5.67.42.36.78 1.06.78 2.13v3.19c0 .31.21.67.79.55A11.5 11.5 0 0 0 12 .7Z"/>',
'menu':'M3 5h18M3 12h18M3 19h18',
'sliders':'M3 7h3m5 0h10M3 17h10m5 0h3M11 7a2.5 2.5 0 1 1-5 0 2.5 2.5 0 1 1 5 0M18 17a2.5 2.5 0 1 1-5 0 2.5 2.5 0 1 1 5 0',
'play':'M6 4q0-1 1-.5L20 11.4q.8.6 0 1.2L7 20.5q-1 .5-1-.5Z',
'wave':'M1 12h4l4-9 5 18 4-9h5',
'reset':'M3 5v6h6M3.3 10a9 9 0 1 1 2.2 8',
'download':'M12 2v13m-5-5 5 5 5-5M4 16v5h16v-5',
'book':'M12 6Q8 3 2 4v15q6-1 10 2 4-3 10-2V4q-6-1-10 2Zm0 0v15',
'copy':'<rect x="8" y="8" width="13" height="13" rx="2"/><path d="M4 16Q2 16 2 14V4q0-2 2-2h10q2 0 2 2"/>',
'close':'M5 5l14 14m0-14L5 19',
'file':'M5 2h9l5 5v15H5V2m9 0v6h5M9 12h6m-6 4h6',
'chart':'M3 3v18h18M6 15l4-4 3 2 6-7',
'code':'M8 6l-6 6 6 6M16 6l6 6-6 6M14 3l-4 18'}
def icon(m):
 path=icons[m[1]]
 if path[:1]!='<':path='<path d="'+path+'"/>'
 return '<svg class="icon" aria-hidden="true" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round">'+path+'</svg>'
dist.joinpath('orbit.svg').write_text('''<svg xmlns="http://www.w3.org/2000/svg" width="50" height="50" viewBox="0 0 50 50">
<g transform="rotate(-27 25 25)" fill="none"><circle cx="25" cy="25" r="15" stroke="#ffd19a" stroke-width="2.1"/><ellipse cx="25" cy="25" rx="24.5" ry="6.8" stroke="#ffb267" stroke-width="2"/><path d="M10 25a15 15 0 0 0 30 0" stroke="#ffd19a" stroke-width="2.1"/><circle cx="25" cy="25" r="5.6" fill="#ffbf7e"/></g></svg>''')
topics,lessons=guide()
loc=lessons.index('<div class="snippet">',lessons.index('data-lesson="1"'))
lessons=lessons[:loc]+src.joinpath('basis.in').read_text()+lessons[loc:]
bits=r'''<div class="bitlab"><p>«Click a sign to try another X eigenstate. Each sign is the outcome for one qubit, ordered from q₃ to q₀.|Başka bir X özdurumu denemek için işaretlere tıkla. Her işaret q₃’ten q₀’a doğru bir kübitin ölçüm sonucunu gösteriyor.»</p><div class="bits">'''
for i,x in enumerate([1,-1,1,-1]):
 bits+=f'<button data-sign="{x}" aria-label="q{3-i}" aria-pressed="{str(x<0).lower()}">{"+" if x==1 else "−"}</button>'
bits+='''<output id="bitenergy"></output></div><p class="caption" id="bitnote"></p></div>'''
lessons=lessons.replace('BITLAB',bits)+'''<div class="flex spread guidepager"><button id="back" class="btn">«Back|Geri»</button><small id="pos"></small><button id="forward" class="btn primary">«Next step|Sonraki adım»</button></div>'''
resources=''
for i,(file,title,description) in enumerate([
('source-bands','«Five black holes across the spectrum|Elektromanyetik tayfta beş kara delik»','«Compare 29 published observations with the predicted photon peak, from V404 Cyg to M87*.|V404 Cyg’den M87*’a kadar 29 gözlemi hesaplanan foton tepesiyle karşılaştır.»'),
('stellar','«From a four-qubit shell to the sky|Dört kübitli kabuktan gökyüzüne»','«Run two VQE experiments at a measured mass. Check the Gaia BH3 orbit and the Sgr A* shadow.|Gözlenen bir kütlede iki VQE deneyi yap. Gaia BH3 yörüngesini ve Sgr A* gölgesini sına.»'),
('observatory','«Multi-wavelength observations|Çok dalga boylu gözlemler»','«Compare radio and gamma-ray data and check independent lensing limits.|Radyo ve gama ışını verilerini karşılaştır, mikro merceklenme sınırlarını incele.»'),
('quantum-bridge','«From the graph to a quantum computer|Grafikten kuantum bilgisayarına»','«Run both circuits with Qiskit. Bring the counts back to the same panels. IBM hardware is optional.|İki devreyi Qiskit ile çalıştır. Sayımları aynı panellere geri yükle. IBM donanımı isteğe bağlı.»'),
('radial-targets','«Five targets, five VQE fits|Beş hedef, beş VQE hesabı»','«Fit the 2022 loop, the corrected model, two controls and a spatial Schwarzschild term. Compare exact means with fresh shot counts.|2022 döngüsünü, düzeltilmiş modeli, iki kontrolü ve Schwarzschild uzay kesitini ayrı ayrı çöz. Kesin ortalamalarla yeni sayımları karşılaştır.»'),
('particle','«An electron at a given radius|Belirli bir yarıçapta elektron»','«Choose a particle, its momentum and who measures the energy. Build a local wave packet and measure it with an inverse QFT.|Parçacığı, momentumunu ve enerjiyi kimin ölçtüğünü seç. Yerel bir dalga paketi kurup ters QFT ile ölç.»'),
('sky','«Hawking photons in ten energy bands|On enerji bandında Hawking fotonları»','«Compute the primary photon spectrum, integrate over redshift and compare two adjacent EGRET bands.|Birincil foton spektrumunu hesapla, kırmızıya kayma üzerinden integral al ve komşu iki EGRET bandını karşılaştır.»'),
('measurements','«From bit strings to measurements|Bit dizilerinden ölçümlere»','«Fit a six-qubit circuit in Aer and a four-qubit particle state in Qiskit. Inspect the raw histograms and separate readout bias from sampling noise.|Aer ile altı kübitlik bir devreyi, Qiskit ile dört kübitlik parçacık durumunu eğit. Ham histogramları incele. Okuma hatasının etkisini örnekleme gürültüsünden ayır.»'),
('horizon-qft','«From a ray to a temperature|Işından sıcaklığa»','«Estimate the frequency ratio with an inverse QFT. Feed it to a second circuit to calculate the outgoing flux.|Ters QFT ile frekans bileşenlerinin oranını kestir. Bu oranı ikinci devreye verip dışarı giden akıyı hesapla.»'),
('thermal-optimizers','«Which angles need training?|Hangi açıları öğrenmek gerekiyor?»','«Compare 2,560 fits with direct state preparation. Try to resolve the rare counts at high frequency.|2.560 optimizasyonu doğrudan durum hazırlamayla karşılaştır. Yüksek frekanstaki seyrek sayımları incele.»'),
('squeezing','«How to create pairs|Çiftleri nasıl üretirim?»','«Evolve the vacuum with a finite squeezing generator. Test coherence with three measurement bases.|Vakumu sonlu bir sıkıştırma üreteciyle evrilt. Üç ölçüm bazında kuantum tutarlılığını sına.»'),
('wave-packet','«A packet at the barrier|Engelin önünde bir dalga paketi»','«Check a split-step circuit against the FFT. Compare the transmitted fraction with a stationary calculation.|Bölünmüş adım devresini FFT ile sına. Geçen dalganın payını durağan hesapla karşılaştır.»'),
('hawking-vqe','«Thermal occupation with VQE|VQE ile ısıl doluluk»','«Prepare one field mode on six qubits, count quanta and compare the emitted flux with the semiclassical spectrum.|Altı kübitte tek bir alan modu hazırla. Kuantaları sayıp akıyı yarı klasik spektrumla karşılaştır.»'),
('modes','«Four modes or sixteen positions?|Dört mod mu, on altı konum mu?»','«Use ten energy expectations to solve a shell problem. See why missing a single site matters in a sample.|On enerji beklenti değeriyle kabuk problemini çöz. Ölçümde tek bir konumu kaçırmanın etkisini incele.»'),
('hamiltonian','«Deriving the Hamiltonian|Hamiltonyeni türetmek»','«Start with the action, test the printed equations and solve a radial problem using two grids and a four-qubit circuit.|Eylemden başla, makaledeki denklemleri sına ve radyal problemi iki ızgara ve dört kübitli bir devreyle çöz.»'),
('normalization','«Is dividing by two enough?|İkiye bölmek yeterli mi?»','«Change the coefficients and the loop separately, then run VQE at 39 radii.|Katsayıları ve döngüyü ayrı ayrı değiştir. Ardından 39 yarıçapta VQE çalıştır.»'),
('hamiltonian-check','«Which Hamiltonian?|Hangi Hamiltonyen?»','«Compare sK with 2sK, remove the source mass and derive a particle Hamiltonian from the action. Try a radial wavefunction in a shell.|sK ile 2sK’yi karşılaştır. Kütleyi sıfırlayıp eski döngüyü sına. Parçacık eyleminden Hamiltonyeni türet ve küresel kabukta bir dalga fonksiyonu dene.»'),
('radius-study','«Why the curve rises|Eğri neden yükseliyor?»','«I revisit the peak on slide 14 of my 2022 talk, compare six optimization methods and calculate the outgoing spectrum of a scalar field.|2022 sunumunun 14. slaytındaki tepeyi yeniden inceliyorum. Altı optimizasyon yöntemini karşılaştırıp skaler alanın ışıma spektrumunu hesaplıyorum.»'),
('bases-to-device','«From bases to a device|Bazlardan kuantum işlemcisine»','«Position and momentum, Pauli traces, VQE and a measured circuit. Includes an optional IBM experiment.|Konum ve momentum, Pauli izleri, VQE ve ölçüm devresi. İsteğe bağlı bir IBM deneyi içerir.»'),
('variable-width','«Four to eight qubits|Dört kübitten sekiz kübite»','«Change the register width. Compare spectra, Pauli term counts and entanglement across a cut.|Kübit sayısını değiştir. Spektrumları, Pauli terimlerinin sayılarını ve iki alt sistem arasındaki dolanıklığı karşılaştır.»'),
('VQE','«Revisit the poster|Posterdeki deneyi tekrarla»','«Rebuild the four-qubit operator, compare SLSQP with SPSA and reverse the 39-point sweep.|Dört kübitlik operatörü yeniden kur. SLSQP ile SPSA’yı karşılaştır ve 39 noktalı taramayı tersine çevir.»')
]):
 path='ROOT_URLnotebooks/'+file+'.'
 resources+=f'<div class="resource"><div class="flex">ICON(book)<h3><a href="{path}SUFFIXipynb">{title}</a></h3></div><p>{description}</p><div class="flex"><a href="{path}ipynb">English</a><a href="{path}tr.ipynb">Türkçe</a></div></div>'
def setup(ibm):
 v='.venv-ibm' if ibm else '.venv'
 pre='' if ibm else 'git clone '+repo+'.git\ncd 400-Project-METU\n'
 script=pre+f"""python3.12 -m venv {v}
source {v}/bin/activate
python -m pip install -r notebooks/requirements{'-ibm' if ibm else ''}.txt
python -m jupyterlab notebooks/{"bases-to-device" if ibm else "hamiltonian-check"}.SUFFIXipynb"""
 return '<div class="snippet"><div><span>Linux / macOS</span><button class="copy">ICON(copy)«Copy|Kopyala»</button></div><pre><code>'+script+'</code></pre></div>'
widths=''.join('<button data-width="%d" aria-pressed="%s">%d</button>'%(q,str(q==4).lower(),q) for q in range(4,9))
deck=[
('Variational Quantum Estimation of the Ground-State Energy of a Test Particle in a Schwarzschild-Inspired Geometry',
'«I used VQE to estimate a test particle’s lowest kinetic energy at fixed radii. Why did my circuit and my matrix disagree?|VQE ile bir deneme parçacığının en düşük kinetik enerjisini farklı yarıçaplarda hesapladım. Devrem ve matrisim neden farklı sonuç verdi?»',
'<p class="byline">Çağıl Benibol · «MSc student in Physics, University of Cologne|Köln Üniversitesi · Fizik yüksek lisans öğrencisi»<br>«METU · PHYS 400 graduation project · 2022|ODTÜ · PHYS 400 bitirme projesi · 2022»</p>'),
('«Start with a known answer|Önce çözümünü bildiğimiz bir sistem»',
'«Keep the lowest 16 number states of one oscillator. Its ground energy is ½. Two independent copies give 256 states and ground energy 1.|Bir osilatörün en düşük 16 sayı durumunu alalım. Temel durum enerjisi ½ olur. İki bağımsız kopya için 256 durum elde ederiz ve temel durum enerjisi 1 olur.»',
r'[[tex:H_1=\tfrac12(Q^2+P^2),\quad H_2=H_1\otimes I+I\otimes H_1]]<p>«The 2022 notebook diagonalizes the larger matrix classically. Encoding it would take eight qubits.|2022 defteri büyük matrisi klasik olarak köşegenleştiriyor. Bu matrisi kodlamak için sekiz kübit gerekir.»</p>'),
('«Change the basis|Bazı değiştirelim»',
'«A single occupied position bin has equal probabilities in all four momentum bins. Transforming back recovers the initial amplitudes.|Tek bir konum noktasında yoğunlaşmış durumun dört momentum değerinde de olasılığı eşittir. Ters dönüşüm başlangıç genliklerini geri verir.»',
r'[[tex:F_{jk}=\tfrac12 e^{2\pi i jk/4},\quad \psi_p=F\psi_x]][[tex:P_d=F^\dagger D F,\quad D=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1)]]'),
('«Three overlapping pairs|Ortak kübitli üç çift»',
'«Set B equal to the squared momentum matrix. On four qubits its three copies act on adjacent pairs. The inverse spatial metric contains ψ⁻⁴. The fourth root on my poster needs another argument.|B momentum matrisinin karesi olsun. Dört kübit üzerinde üç kopya, komşu çiftlere etki eder. Ters uzaysal metrikte ψ⁻⁴ var. Posterdeki dördüncü dereceden kök ayrıca gerekçelendirilmeli.»',
r'[[tex:K=\tfrac12(B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B)]][[tex:H(r)=\tfrac12\left(1+\tfrac M{2r}\right)^{1/4}K=sK]]'),
('«Eight Pauli terms survive|Geriye sekiz Pauli terimi kalır»',
'«Project K onto 256 Pauli strings. In the poster example the surviving strings contain only I and X, so one measurement setting suffices.|K operatörünü 256 Pauli dizgesine izdüşürelim. Posterdeki örnekte kalan terimlerde yalnızca I ve X var. Bu yüzden tek bir ölçüm bazı yeterlidir.»',
r'[[tex:c_P=\tfrac1{16}\mathrm{Tr}(PK),\quad K=\sum_P c_P P]][[tex:\left|\psi_0\right\rangle=|{+}{-}{+}{-}\rangle,\quad E_0(K)=\pi/16]]'),
('«Measure the energy|Enerjiyi ölçelim»',
'«SLSQP or SPSA updates the angles. The statevector gives the exact mean for those angles. With shots, I estimate it from repeated X measurements. I compare the final estimate to the lowest eigenvalue of sK.|Açıları SLSQP veya SPSA güncelliyor. Durum vektöründen o açılardaki kesin ortalamayı hesaplıyorum. Örneklemede aynı ortalamayı tekrarlı X ölçümlerinden tahmin ediyorum. Sonucu sK’nın en küçük özdeğeriyle karşılaştırıyorum.»',
r'[[tex:E(\theta)=s\langle \psi(\theta)|K|\psi(\theta)\rangle\ge s\,\pi/16]][[tex:E_0(1)\simeq 0.134282\quad (M=5)]]'),
('«Why do two scans disagree?|İki tarama neden farklı?»',
'«The original loop doubles K and keeps multiplying the previous matrix. At r = 1, starting from 0.1 predicts 0.04464. Starting at 1 predicts 0.26856. Resetting K gives 0.13428 either way.|Eski döngü K’nın iki katıyla başlayıp bir önceki matrisi çarpmayı sürdürüyor. r = 1 için taramaya 0,1’den başlarsak 0,04464, 1’den başlarsak 0,26856 buluyoruz. Her adımda K’ya dönersek iki durumda da 0,13428 elde ediyoruz.»',
r'[[tex:s_i=\tfrac12(1+5/(2r_i))^{1/4}]][[tex:E_j^{\rm loop}=\tfrac{\pi}{8}\prod_{i=1}^{j}s_i,\quad E_j^{\rm fresh}=\tfrac{\pi}{16}s_j]]'),
('«What changes at five qubits?|Beş kübitte ne değişir?»',
'«The wider grid changes the operator. Five qubits require 22 Pauli terms and the ground state is entangled across the middle cut. At any fixed width a positive radial factor still preserves the ground space.|Daha geniş ızgara operatörü değiştirir. Beş kübit için 22 Pauli terimi gerekir ve temel durum ortadan ikiye ayrılan sistemler arasında dolanıktır. Sabit kübit sayısında pozitif çarpan hâlâ temel durum uzayını korur.»',
r'[[tex:n=2^{q-2},\qquad \dim K_q=4n=2^q]]<p>«This experiment studies a static spectrum. Modeling radiation would require additional dynamics.|Bu deney statik bir spektrumu inceliyor. Işımayı modellemek için ek dinamikler gerekir.»</p>')]
deck.insert(1,(
'«Where is the horizon?|Ufuk nerede?»',
'«For M = 5, the two branches meet at ρ = 2.5. Going from 1 down to 0.2 increases the areal radius from 12.25 to 36.45. No horizon lies at the point where my curves diverge.|M = 5 için iki dal ρ = 2,5’te birleşiyor. 1’den 0,2’ye indiğimde alan yarıçapı 12,25’ten 36,45’e çıkıyor. Eğrilerin ayrıldığı yerde ufuk yok.»',
r'[[tex:R(\rho)=\rho(1+M/(2\rho))^2,\quad R_{\min}=2M]]'))
deck.extend([
('«The peak in the 2022 talk|2022 sunumundaki tepe»',
'«At r = 0.2 I read 1.84 from the SLSQP–Aer image. The blue minimum is 0.188. The exact minimum of the loop is 0.425. A fixed-sample test stalled after 17 calls at 1.837. The archive lacks the original iteration history.|r = 0,2’de SLSQP–Aer görselinden 1,84 okudum. Mavi minimum 0,188. Döngünün kesin minimumu 0,425. Sabit örnekli yeni deney 17 çağrı sonunda 1,837’de takıldı. Özgün iterasyon geçmişi arşivde yok.»',
r'[[tex:\frac{1.84}{0.188}\simeq\frac{0.425}{0.188}\times\frac{1.84}{0.425}]]'),
('«Which method worked best?|Hangi yöntem daha iyi sonuç verdi?»',
'«I used ten paired starts with up to 768 calls each. SLSQP had the smallest median error with exact means. At 1,024 shots per call Rotosolve won. Its ten final states were within 1% in exact scoring. Eight passed on fresh readout.|On ortak başlangıç ve her biri için en fazla 768 çağrı kullandım. Kesin ortalamalarla SLSQP, çağrı başına 1.024 ölçümle Rotosolve en küçük ortanca hatayı verdi. Rotosolve’un on son durumu da kesin enerjide %1 içindeydi. Yeni ölçümde sekizi bu sınırı geçti.»',
r'[[tex:E(\theta_j+\delta)=C+A\cos\delta+B\sin\delta]]<p class="cite">«Rotosolve fits A, B and C from three shifts of one angle δ = 0, ±π/2.|Rotosolve tek bir açıyı δ = 0, ±π/2 kadar kaydırıp A, B ve C’yi hesaplar.»</p>'),
('«Can I reverse it?|Geri dönebilir miyim?»',
'«I evolved 0000 under K. At τ = 4 the left pair has purity ½. Reversing the full evolution brings the four qubits back with probability one. Looking at half a system can hide information carried by correlations.|0000 durumuna K ile evrim uyguladım. τ = 4’te sol çiftin saflığı ½. Tüm evrimi tersine çevirdiğimde sistem kesin olarak başa dönüyor. Sistemin yarısına bakınca korelasyonlardaki bilgiyi göremeyebilirim.»',
r'[[tex:U=e^{-i\tau K},\quad\mathrm{Tr}(\rho_A^2)=1-\tfrac12\sin^2(\pi\tau/8)]]'),
('«A wave in the Schwarzschild exterior|Schwarzschild dış bölgesinde bir dalga»',
'«I solved a separate scalar wave equation. At Mω = 0.30 the transmitted flux is about 99.36% for ℓ = 0 and 0.15% for ℓ = 2. To study information loss I would also need a model for the quantum state of radiation during evaporation.|Ayrı bir skaler dalga denklemi çözdüm. Mω = 0,30 iken geçen akı ℓ = 0 için yaklaşık %99,36, ℓ = 2 için %0,15. Bilgi kaybını araştırmak için buharlaşma sırasında ışınımın kuantum durumunu da modellemem gerekir.»',
r'[[tex:\frac{d^2u}{dx^2}+(w^2-U_\ell)u=0,\quad w=M\omega]][[tex:U_\ell=\left(1-\frac2y\right)\left(\frac{\ell(\ell+1)}{y^2}+\frac2{y^3}\right)]][[tex:y=R/M,\quad x=y+2\ln(y/2-1)]]')
])
deck.insert(5,(
'«One energy, two calculations|Bir enerji, iki hesap»',
'«Equation 5 tells me which particle energy to minimize. Equation 12 tells me which Pauli averages to measure for Eq. 11. I can check the circuit by diagonalizing the very same operator. Here the two routes agree after I halve the coefficients in 12.|5. denklem parçacığın hangi enerjisini en aza indireceğimi söylüyor. 12. denklem, 11’deki matris için hangi Pauli ortalamalarını ölçeceğimi gösteriyor. Devreyi aynı matrisi köşegenleştirerek sınayabilirim. Burada iki yol, 12’deki katsayıları yarıya indirince uyuşuyor.»',
r'[[tex:H_5^{(d)}=sK=H_{12}/2]][[tex:\lambda_{\min}(sK)\leq \min_\theta s\langle K\rangle_\theta]][[tex:M=5,\quad r=1:\quad E_0\simeq 0.13428172]]','presentation-equations'))
deck.insert(6,(
'«Where did the halves go?|Paydadaki 2’ler nereye gitti?»',
'«Call the three squared momenta B<sub>x</sub>, B<sub>y</sub> and B<sub>z</sub>. The poster divides each one by two. With the same momenta and the same radial factor, Eq. 11 doubles every energy.|Üç momentum karesine B<sub>x</sub>, B<sub>y</sub> ve B<sub>z</sub> diyelim. Posterde her birini ikiye bölüyorum. Aynı momentumlar ve aynı yarıçap çarpanıyla 11. denklem tüm enerjileri ikiye katlıyor.»',
r'[[tex:s=\tfrac12(1+M/(2r))^{1/4}]][[tex:\begin{aligned}H_{5}&=s\left(\tfrac{B_x}{2}+\tfrac{B_y}{2}+\tfrac{B_z}{2}\right)\\[4pt] H_{11}&=s(B_x+B_y+B_z)=2H_5\end{aligned}]]<p class="cite">Dhaulakhandi &amp; Behera · «Eqs. 5 and 11|Denklem 5 ve 11» · arXiv:2112.15508</p>'))
deck.append((
'«Two masses, one matrix|İki kütle, bir matris»',
'«If I double M and r together the register sees the same Hamiltonian. Yet the Hawking temperature at infinity halves. I need a separate physical input to go from the matrix to radiation.|M ve r’yi birlikte iki katına çıkarırsam yazmaçta aynı Hamiltonyen kalıyor. Oysa sonsuzdaki Hawking sıcaklığı yarıya iniyor. Matristen ışımaya geçmek için ayrı bir fiziksel bilgi gerekiyor.»',
r'[[tex:H(2M,2r)=H(M,r),\quad T_H=\frac{1}{8\pi M}]]'))
deck.append((
'«Counting quanta at infinity|Sonsuzdaki kuantaları saymak»',
'«For one massless scalar I combined the transmission through the barrier with a thermal occupation. On this grid the number spectrum peaks at Mω = 0.08. Weighting by energy shifts the peak to 0.12. I supplied the Hawking law as input.|Kütlesiz tek bir skaler alan için engeli geçme olasılığıyla ısıl doluluk sayısını bir araya getirdim. Bu ızgarada sayı spektrumunun tepesi Mω = 0,08’de. Enerjiyle ağırlıklandırınca tepe 0,12’ye kayıyor. Hawking bağıntısını girdi olarak kullandım.»',
r'[[tex:\frac{d^2N}{dt\,d\omega}\simeq\frac{\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell}{2\pi(e^{8\pi M\omega}-1)}]][[tex:\frac{d^2E}{dt\,d\omega}=\omega\,\frac{d^2N}{dt\,d\omega}]]<p class="cite">«Γℓ is the transmission probability in angular mode ℓ.|Γℓ, ℓ açısal modundaki geçiş olasılığıdır.»</p>'))
deck.insert(7,(
'«From a metric to a kinetic energy|Metrikten kinetik enerjiye»',
'«Inverting the spatial metric gives an inverse fourth power. At ρ = 1 on my original grid I get 0.00130845. The poster gave 0.134282. I hold coordinate momentum fixed in both calculations.|Uzaysal metriğin tersinde üs −4. Özgün ızgaramda ρ = 1 için 0,00130845 buluyorum. Posterdeki sonuç 0,134282 idi. Her iki hesapta koordinat momentumunu sabit tutuyorum.»',
r'[[tex:\psi=1+\frac{M}{2\rho},\quad L_\Sigma=\tfrac{m}{2}\psi^4\dot{\mathbf x}^2]][[tex:\mathbf p=m\psi^4\dot{\mathbf x},\quad H_\Sigma=\frac{\mathbf p^2}{2m\psi^4}]][[tex:m=1,\quad M=5,\quad \rho=1]]'))
deck.insert(8,(
'«A wavefunction between two walls|İki duvar arasında dalga fonksiyonu»',
'«I chose walls outside the horizon. For 16 radial sites a two-mode VQE gives 0.00788423 against 0.00788418 exactly. Refining the grid to 1,024 points raises the result to 0.00790568.|Duvarları ufkun dışında seçtim. 16 radyal noktada iki modlu VQE 0,00788423, kesin çözüm 0,00788418 veriyor. Izgarayı 1.024 noktaya sıklaştırınca sonuç 0,00790568 oluyor.»',
r'[[tex:H_u=\frac1{2m}\left(-\partial_s^2+\frac{M}{R^3}\right)]][[tex:u\big(s(2.5M)\big)=u\big(s(6M)\big)=0]]<p class="cite">«s is proper radial distance. The wave vanishes at both walls.|s öz radyal uzaklık. Dalga fonksiyonu iki duvarda da sıfır.»</p>'))
# Each comparison slide defines its notation where it is used.
deck.insert(9,(
'«Which clock defines the energy?|Enerjiyi hangi saat tanımlıyor?»',
'«A distant observer uses Schwarzschild time. That energy includes the rest mass m. The lapse α relates the clock of a static observer to the one at infinity. I use the exterior ρ > M/2.|Uzaktaki gözlemci Schwarzschild zamanını kullanır. Ölçtüğü enerjide durgun kütle m de var. α, sabit konumdaki gözlemcinin saatini sonsuzdaki saate bağlıyor. Burada ρ > M/2 dış bölgesini seçtim.»',
r'[[tex:\alpha=\frac{1-M/(2\rho)}{1+M/(2\rho)}]][[tex:E_\infty=-p_t=\alpha\sqrt{m^2+2mH_\Sigma}]]<p class="cite">Bacchini et al. · «Eq. 12, zero shift, mass restored|Denklem 12, sıfır kayma ve açık kütle çarpanı» · arXiv:1801.02378</p>'))
deck.insert(7,(
'«What Eq. 12 sends to the circuit|12. denklemde devreye ne veriliyor?»',
'«The same eight strings let me estimate both energies. For XXII I average the product of two X outcomes. Its weight is sπ/8 in Eq. 12 and sπ/16 for the poster. This expansion preserves the spectrum of Eq. 11.|Aynı sekiz dizgeyle iki enerjiyi de hesaplayabilirim. XXII için iki X ölçümünün çarpımını ortalıyorum. Katsayısı 12. denklemde sπ/8, posterde sπ/16. Bu açılım 11. denklemin spektrumunu koruyor.»',
r'[[tex:\begin{aligned}H_{12}=\frac{s\pi}{16}\big[&9\,\mathrm{IIII}+\mathrm{XIII}\\&+3\,\mathrm{IXII}+3\,\mathrm{IIXI}\\&+2\,\mathrm{IIIX}+2\,\mathrm{XXII}\\&+2\,\mathrm{IXXI}+2\,\mathrm{IIXX}\big]\end{aligned}]][[tex:H_{12}=H_{11}=2H_5]]<p class="cite">Dhaulakhandi &amp; Behera · «Eq. 12, grouped terms|Denklem 12, tekrarlar toplandı»</p>'))
deck.insert(4,(
'«The four-by-four momentum matrix|Dört satırlık momentum matrisi»',
'«The Fourier transform gives this Hermitian P. To find the squared momentum, I multiply the matrix by itself. I use the resulting block B three times.|Fourier dönüşümü bu Hermit P matrisini veriyor. Momentumun karesini bulmak için matrisi kendisiyle çarpıyorum. Elde ettiğim B bloğunu üç kez kullanıyorum.»',
r'[[tex:P=a\begin{pmatrix}-1&-1-i&-1&-1+i\\-1+i&-1&-1-i&-1\\-1&-1+i&-1&-1-i\\-1-i&-1&-1+i&-1\end{pmatrix}]][[tex:a=\frac{\sqrt{\pi}}{4\sqrt2},\qquad B=P^2=F^\dagger D^2 F]]<p class="cite">Dhaulakhandi &amp; Behera · «Eq. 10, with a factor of two taken outside|Denklem 10, ortak 2 çarpanı dışarı alındı»</p>'))
deck.insert(2,(
'«The metric and its inverse|Metrik ve tersi»',
'«On a slice of constant time, γ measures spatial distances. The inverse must give the identity when multiplied by γ. This is the first place I can check the power of ψ.|Zamanı sabit tuttuğumda uzaysal uzaklıkları γ ile ölçüyorum. Tersini γ ile çarptığımda birim matrisi elde etmeliyim. ψ’nin üssünü daha burada kontrol edebilirim.»',
r'[[tex:\psi=1+\frac{M}{2\rho},\qquad R=\rho\psi^2]][[tex:\gamma=\psi^4 I_3,\quad\gamma^{-1}=\psi^{-4} I_3]][[tex:\gamma^{-1}\gamma=I_3]]<p class="cite">«Schwarzschild spatial slice · I₃ is the 3 × 3 identity|Schwarzschild uzay kesiti · I₃ üç boyutlu birim matris»</p>'))
deck.insert(16,(
'«Would this happen in flat space?|Düz uzayda da olur mu?»',
'«I set M to zero. At each radius I should get the same matrix. My loop multiplies the preceding matrix by ½ at every step. The energy falls even with no gravity and no optimizer.|M’yi sıfırladım. Her yarıçapta aynı matrisi elde etmeliyim. Döngüm her adımda bir önceki matrisi ½ ile çarpıyor. Kütleçekimi ve optimizasyon olmadan da enerji azalıyor.»',
r'[[tex:s=\tfrac12,\quad E_i^{\rm loop}=2^{1-i}\tfrac{\pi}{16}]][[tex:0.19635\;\to\;0.09817\;\to\;0.04909]]'))
# The two normalizations in the archive have independent causes.
deck.insert(2,(
'«Why did the oscillator give 8?|Osilatör neden 8 verdi?»',
'«I cut the ladder operators off at 16 states before squaring. That changes the top level. A separate mistake in runhamiltonian.py scales every level by 16. The four-qubit Pauli coefficients need the trace divided by 16.|Merdiven operatörlerini karelerini almadan önce 16 durumla sınırladım. Bu seçim en üst düzeyi değiştiriyor. runhamiltonian.py dosyasında ayrıca tüm düzeyleri 16 katına çıkaran bir hatam vardı. Dört kübitin Pauli katsayıları için izi 16’ya bölmek gerekiyor.»',
r'[[tex:H_1=\mathrm{diag}\left(\tfrac12,\tfrac32,\ldots,\tfrac{29}2,\tfrac{15}2\right)]][[tex:c_P=\frac{\mathrm{Tr}(P^\dagger H_1)}{16},\quad E_0(16H_1)=8,\quad E_0(H_1)=\tfrac12]]'))
deck.insert(-2,(
'«Four modes from ten expectation values|On beklenti değeriyle dört mod»',
'«I use the first four sine modes of the radial shell. Four individual energies and six pair superpositions determine the real symmetric matrix. At 16 sites the energy error drops from 5.41 × 10⁻⁸ with two modes to 1.08 × 10⁻⁹. These are ideal expectations.|Radyal kabuğun ilk dört sinüs modunu aldım. Dört ayrı enerji ve altı ikili süperpozisyon gerçel simetrik matrisi belirliyor. 16 noktada iki modla 5,41 × 10⁻⁸ olan enerji hatası 1,08 × 10⁻⁹’a düşüyor. Bunlar ideal beklenti değerleri.»',
r'[[tex:|+\rangle_{ij}=\frac{|i\rangle+|j\rangle}{\sqrt2}]][[tex:H_{ij}={}_{ij}\langle+|H|+\rangle_{ij}-\frac{H_{ii}+H_{jj}}2]]'))
deck.insert(-2,(
'«Which sites did I miss?|Hangi noktaları kaçırdım?»',
'«I diagonalize on the measured sites S, pad the state u with zeros and inspect the residual r. At 64 shots none of the 64 trials sampled all sites. Adding up to two sites classically filled the basis in 35 trials. The full basis means a full classical solve.|Ölçtüğüm S noktalarında köşegenleştiriyorum. Durum vektörü u’nun eksik noktalarına sıfır koyup r’ye bakıyorum. 64 ölçümlük 64 denemenin hiçbirinde tüm noktaları görmedim. Klasik olarak en fazla iki nokta ekleyince 35 denemede tüm baza ulaştım. Bu durumda klasik çözüm tüm matrisi kullanıyor.»',
r'[[tex:H_{SS}u_S=Eu_S,\qquad r=Hu-Eu]][[tex:k=\arg\max_{j\notin S}\frac{|r_j|^2}{\max(|E-H_{jj}|,10^{-12})}]]<p class="cite">«Adapted from Miura (2026) · Alg. 1|Miura (2026) · Algoritma 1’den uyarlandı»</p>'))
deck.insert(-2,(
'«What did the paper add?|Makale hangi ek bilgiyi kullandı?»',
'«At fixed radius a fit maps energy back to mass if a, b and c are known. Temperature and power still require physical laws. The offset b matters when converting the fourth root back into a mass.|Sabit yarıçapta a, b ve c biliniyorsa eğri uyumuyla enerjiden kütleye dönebilirim. Sıcaklık ve güç için ayrıca fizik yasaları gerekiyor. Dördüncü dereceden kökü tersine çevirirken b sabiti sonucu etkiliyor.»',
r'[[tex:E=a(b+cM)^{1/4},\quad M=\frac{(E/a)^4-b}{c}]][[tex:T_H=\frac{1}{8\pi M},\quad P\propto M^{-2}]]<p class="cite">Dhaulakhandi &amp; Behera · «Section V, natural units|Bölüm V, doğal birimler»</p>'))
deck.extend([
('«A thermal state on six qubits|Altı kübitte ısıl durum»',
'«I take the temperature as input. Each binary digit of n has a partner in an auxiliary register. Three rotations and three controlled X gates prepare these pairs. I vary the angles to minimize a cost whose ground state has the desired weights.|Sıcaklığı girdi olarak alıyorum. n’nin her ikili basamağının yardımcı yazmaçta bir eşi var. Üç dönme ve üç kontrollü X kapısıyla bu çiftleri hazırlıyorum. Açıları değiştirerek temel durumu istediğim ağırlıkları taşıyan bir maliyeti en aza indiriyorum.»',
r'[[tex:q=e^{-8\pi M\omega},\quad t_j=q^{2^j/2}]][[tex:|\phi_j\rangle=\frac{|00\rangle+t_j|11\rangle}{\sqrt{1+t_j^2}}]][[tex:H_{\rm prep}=\sum_{j=0}^2\left(I-|\phi_j\rangle\langle\phi_j|\right)]]'),
('«Where did the missing quanta go?|Eksik kuantalar nerede?»',
'«At Mω = 0.02 the ideal circuit gives 1.38508 quanta. Allowing all levels gives 1.53115. The difference is exactly the cost of truncating at n = 7. A separate 8,192-shot readout gives 1.35388. I use the number operator for the flux.|Mω = 0,02 için ideal devre 1,38508 kuanta veriyor. Tüm düzeyleri açınca 1,53115 buluyorum. Fark, n = 7’de kesmenin sonucu. Ayrıca 8.192 ölçümle 1,35388 elde ettim. Akı hesabında sayı operatörünü kullanıyorum.»',
r'[[tex:q=e^{-8\pi M\omega},\quad N_A=\sum_{j=0}^2 2^j\frac{I-Z_j}{2}]][[tex:\langle N_A\rangle=\frac{q}{1-q}-\frac{8q^8}{1-q^8}]][[tex:F_N^{(8)}=\frac{\langle N_A\rangle}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell]]')
])

# The two new slides follow the zero-mass control.
deck[18:18]=[
('«Which half was missing?|Hangi ½ eksikti?»',
'«I squared the momentum to get B. My matrix already divided the sum of three blocks by two. The eight Pauli coefficients in the circuit represented that full sum. I halved them once and kept the outer scale.|Momentumun karesini alıp B’yi buldum. Matriste üç bloğun toplamını zaten ikiye bölmüştüm. Devredeki sekiz Pauli katsayısı toplamın tamamını veriyordu. Katsayıları bir kez yarıya indirdim, dış çarpanı korudum.»',
r'[[tex:B=P^2,\quad K=\frac{B_x+B_y+B_z}{2}]][[tex:H_p^{\rm old}=2K,\quad H_p^{\rm fixed}=\frac{H_p^{\rm old}}{2}=K]][[tex:H_i=s_i K,\quad s_i=\frac12\left(1+\frac{5}{2r_i}\right)^{1/4}]]',
'presentation-normalization'),
('«One radius, four answers|Bir yarıçap, dört sonuç»',
'«The table shows four exact minima at step ten, starting at 0.1. I ran VQE separately at each radius for the bottom right cell. In my poster notebook I fit K once per optimizer and scale the result by s at every radius.|Tabloda 0,1’den başlayan taramanın onuncu adımındaki dört kesin minimum var. Sağ alttaki durum için VQE’yi her yarıçapta ayrı çalıştırdım. Poster defterinde ise her yöntemle K’yı bir kez çözüp sonucu her yarıçapta s ile çarptım.»',
r'<table class="norm-grid"><caption>«Exact minima at r = 1 · M = 5|r = 1 için kesin minimumlar · M = 5»</caption><thead><tr><th scope="col">«Pauli sum|Pauli toplamı»</th><th scope="col">«Carry over|Biriktir»</th><th scope="col">«Start fresh|Baştan kur»</th></tr></thead><tbody><tr><th scope="row">«Original|Eski» · 2K</th><td>«0.04463915|0,04463915»</td><td>«0.26856345|0,26856345»</td></tr><tr><th scope="row">«Halved|Yarısı» · K</th><td>«0.02231957|0,02231957»</td><td class="norm-answer">«0.13428172|0,13428172»</td></tr></tbody></table>[[tex:E_{\rm VQE}\simeq E_0=s_{10}\frac{\pi}{16}\simeq 0.13428172]]<p class="cite">«39 independent statevector runs · SLSQP · Maximum absolute error 4.59 × 10⁻¹³|39 bağımsız durum vektörü hesabı · SLSQP · En büyük mutlak hata 4,59 × 10⁻¹³»</p>')]
deck.extend([
('«Where did the temperature enter?|Sıcaklık hesaba nerede girdi?»',
'«In the first VQE experiment I set the thermal weights myself. This time I trace an outgoing mode backwards. The redshift near the last escaping ray fixes its phase. I use a massless scalar field and keep the geometry fixed.|İlk VQE deneyinde ısıl ağırlıkları kendim belirledim. Bu kez dışarı giden bir modu geriye izliyorum. Kaçabilen son ışının yakınındaki kırmızıya kayma fazı belirliyor. Geometriyi sabit tutup kütlesiz bir skaler alan kullanıyorum.»',
r'[[tex:x=\kappa(v_H-v),\quad M\kappa=\frac14,\quad w=M\omega]][[tex:u\simeq u_0-\frac{1}{\kappa}\ln x]][[tex:e^{-i\omega u}\propto x^{4iw}]]<p class="cite"><a href="https://arxiv.org/pdf/gr-qc/0010055#page=21">Traschen · §5</a></p>',
'presentation-hawking'),
('«Reading the two signs|İki işareti okumak»',
'«I take the inverse quantum Fourier transform of the windowed phase. From 53 pairs of frequencies I estimate a limiting probability ratio. At w = 0.12 an ideal 14-qubit simulation gives MT = 0.0397864. With 8,192 samples almost 19 negative bins are empty on average.|Pencerelenmiş fazın ters kuantum Fourier dönüşümünü alıyorum. 53 frekans çiftinin olasılık oranından sınır değeri kestiriyorum. w = 0,12 için ideal 14 kübitli benzetimde MT = 0,0397864 çıktı. 8.192 ölçümde ortalama 19’a yakın negatif frekans aralığı boş kaldı.»',
r'[[tex:f(x)=e^{-x}x^{4iw},\quad 0<x<20]][[tex:\hat q=\lim_{\nu\to\infty}\frac{P(-\nu)}{P(+\nu)}]][[tex:M\widehat T=-\frac{w}{\ln\hat q},\quad MT_H=\frac{1}{8\pi}]]'),
('«How much reaches infinity?|Sonsuza ne kadarı ulaşıyor?»',
'«I pass the fitted ratio to a separate VQE circuit. Three qubit pairs store up to seven quanta. I combine the measured occupation with classical barrier transmission. Across 30 frequencies the band power is 0.0603% below the Bose integral on the same grid.|Kestirdiğim oranı ayrı bir VQE devresine veriyorum. Üç kübit çifti en çok yedi kuanta tutuyor. Ölçülen doluluğu klasik geçiş olasılıklarıyla birleştiriyorum. 30 frekansta bant gücü aynı ızgaradaki Bose integralinin %0,0603 altında.»',
r'[[tex:\bar n_8=\sum_{j=0}^2 2^jP_j(1)]][[tex:M^2P_{[0.02,0.60]}=\int_{0.02}^{0.60}\frac{w\bar n_8}{2\pi}\sum_{\ell=0}^2(2\ell+1)\Gamma_\ell\,dw]][[tex:7.39667\times10^{-5}\quad\text{vs.}\quad7.40113\times10^{-5}]]'),
('«When would I skip VQE?|VQE’yi ne zaman atlarım?»',
'«Each pair has its own sinusoidal cost. Parallel Rotosolve gave the smallest median occupation error among four optimizers in all ten tests. With the thermal ratio already known, I can set the angles directly and spend every shot on readout.|Her çiftin maliyeti ayrı bir sinüs eğrisi. On karşılaştırmanın tamamında dört yöntem arasında en düşük ortanca doluluk hatasını paralel Rotosolve verdi. Isıl oranı biliyorsam açıları doğrudan ayarlayıp bütün ölçümleri okumaya ayırabilirim.»',
r'[[tex:C_j=c_j+a_j\cos\theta_j+b_j\sin\theta_j]][[tex:\theta_j^\star=2\arctan(q^{2^j/2})]]<p class="cite">«5 frequencies · 2 budgets · 64 trials per method|5 frekans · 2 ölçüm bütçesi · yöntem başına 64 deneme» · <a href="https://arxiv.org/abs/1905.09692">Rotosolve</a></p>'),
('«Where do I cut off the pairs?|Çiftleri nerede kesiyorum?»',
'«Start in vacuum and evolve with a finite generator. At w = 0.02 with eight levels, the mean is 1.482. Cutting the thermal distribution after the evolution gives 1.385. More circuit steps cannot reconcile those two choices.|Vakumdan başlayıp sonlu üreteçle evrildiğimde w = 0,02 ve sekiz düzey için ortalama 1,482 kuanta buluyorum. Isıl dağılımı evrimden sonra kesince 1,385 çıkıyor. Adım sayısını artırmak bu iki seçimi eşdeğer kılmıyor.»',
r'[[tex:U=e^{r(a^\dagger b^\dagger-ab)},\quad \tanh r=e^{-4\pi w}]][[tex:\langle n\rangle_\infty=\frac{1}{e^{8\pi w}-1}\simeq1.531]]<p class="cite"><a href="https://arxiv.org/pdf/2209.09980#page=3">«Two-mode squeezing|İki modlu sıkıştırma»</a></p>'),
('«A wave packet has a bandwidth|Dalga paketinin bir bant genişliği var»',
'«I checked a six-qubit split step in Qiskit and ran the full propagation with the classical FFT. At w = 0.12 and ℓ = 0, 48.1135% crosses the barrier. A stationary calculation weighted by the same packet predicts 48.1138%.|Altı kübitli bir adımı Qiskit ile sınayıp tüm yayılımı klasik FFT ile hesapladım. w = 0,12 ve ℓ = 0 için paketin %48,1135’i engeli geçti. Aynı paketin ağırlıklarıyla alınan durağan ortalama %48,1138 verdi.»',
r'[[tex:y=R/M,\quad x=y+2\ln(y/2-1)]][[tex:U_\ell=(1-2/y)\left[\ell(\ell+1)/y^2+2/y^3\right\rbrack]][[tex:\langle\Gamma_\ell\rangle=\int |A(k)|^2\Gamma_\ell(k)\,dk]]<p class="cite">σ = 40 · Δτ = 0.25 · <a href="https://arxiv.org/abs/0806.2209">«Scalar barrier|Skaler engel»</a></p>')
])
deck.extend([
('«Why did my vacuum fill up?|Vakumda neden kuanta saydım?»',
'«Each measured bit can be misread. The three occupation bits have weights 1, 2 and 4. At a 1% flip rate that alone contributes 0.07 quanta in vacuum. Repeating the circuit makes this offset easier to see.|Okunan her bit yanlış kaydedilebilir. Doluluğu kodlayan üç bitin ağırlıkları 1, 2 ve 4. Her bit %1 olasılıkla ters okunursa vakumda bile ortalama 0,07 kuanta sayıyorum. Tekrar sayısı arttıkça bu kayma belirginleşiyor.»',
r'[[tex:\mathbb E[\hat n_{\rm raw}]=7p+(1-2p)\langle n\rangle]][[tex:\hat n_{\rm corr}=\frac{\hat n_{\rm raw}-7p}{1-2p}]]<p class="cite">«Mω = 0.12 · Median of 24 Aer fits, 1,024 shots per circuit. Raw 0.12061 · corrected 0.05164 · target 0.05152. Training is still noisy.|Mω = 0,12 · 24 Aer denemesinin ortancası, devre başına 1.024 ölçüm. Ham 0,12061 · düzeltilmiş 0,05164 · hedef 0,05152. Eğitimdeki gürültü kalıyor.»</p>',
'presentation-shots'),
('«Back to the 39 radii|Tekrar 39 yarıçap»',
'«For the test particle I estimated the energy from four signs in the X basis. I trained a fresh product state 32 times per radius and budget. With 16 times as many shots per setting the mean relative error fell from 6.78% to 0.46%.|Deneme parçacığının enerjisini X bazında dört işaretten hesapladım. Her yarıçap ve ölçüm bütçesi için çarpım durumunu 32 kez baştan eğittim. Ayar başına ölçüm sayısını 16 katına çıkarınca ortalama bağıl hata %6,78’den %0,46’ya indi.»',
r'[[tex:H=sK,\quad E_0=s\pi/16,\quad M=5]]<table class="norm-grid"><caption>«Median energy at r = 1 · 4 qubits|r = 1 için ortanca enerji · 4 kübit»</caption><thead><tr><th>«Shots|Ölçüm»</th><th>256</th><th>1024</th><th>4096</th></tr></thead><tbody><tr><th>VQE</th><td>«0.13926|0,13926»</td><td>«0.13520|0,13520»</td><td>«0.13459|0,13459»</td></tr></tbody></table><p class="cite">«Exact energy 0.13428 · 12 training circuits and a fresh readout.|Kesin enerji 0,13428 · 12 eğitim devresi ve bağımsız bir son okuma.»</p>')
])
deck.extend([
('«Which curve did I fit?|Hangi eğriyi buldum?»',
'«Each line is an exact minimum. Circles show independent fits, crosses the 2022 image where resolved. Move the sliders to compare at the same M and r.|Çizgiler kesin minimumları, daireler ayrı VQE hesaplarını, çarpılar 2022 görselinden okunabilen noktaları gösteriyor. Sürgülerle aynı M ve r’de karşılaştır.»',
r'''<div class="deck-target">
<div><svg id="deckplot" class="studyplot" viewBox="0 0 510 286" role="img"></svg>
<div class="target-inputs"><label>M<input type="range" min="0" max="10" value="5" id="deckmass"></label><label>r<input type="range" min="1" max="39" value="10" id="deckradius"></label></div>
<div class="jumps"><button id="deckflat">M = 0</button><button id="deckbase">M = 5, r = 1</button></div></div>
<div><div id="deckstatus"></div>
<table class="norm-grid"><thead><tr><th>«Target|Hedef»</th><th>«Theory|Teori»</th><th>VQE</th></tr></thead><tbody id="deckvalues"></tbody></table>
[[tex:\psi_i=1+M/(2r_i),\quad s_i=\psi_i^{1/4}/2]]
[[tex:A_i=\prod_{j\le i}s_j,\quad k_0=\pi/16,\quad E_0=a k_0]]
[[tex:H=aK,\qquad T_\Sigma=K/\psi_i^4\ (m=1)]]
<p id="deckwhy" class="cite"></p></div></div>''','presentation-targets'),
('«Remove the source mass|Kaynak kütlesini sıfırlayınca»',
'«Setting M to zero removes all radius dependence from the metric. My finite grid still has k₀ = π/16. The poster retains its outer half. In the 2022 loop I multiplied by that same half at every step. The fall comes from the step count.|M sıfır olunca metrikte yarıçapa bağlı terim kalmıyor. Sonlu ızgaramda k₀ = π/16. Posterde dıştaki ½ kalıyor. 2022 döngüsünde bu ½ ile her adımda bir daha çarpmışım. Düşüşü adım sayısı belirliyor.»',
r'''[[tex:\psi_i=1,\quad s_i=1/2,\quad A_i=2^{-i}]]
[[tex:E_5=\pi/32,\quad E_{12}=E_\Sigma=\pi/16\quad (m=1)]]
[[tex:E_i^{\rm old}=2E_i^{\rm half}=(\pi/8)2^{-i}]]
<p class="cite">«Step 4 · From 0.1 to 0.4 · Exact minima|4. adım · 0,1’den 0,4’e · Kesin minimumlar»</p>
[[tex:E_5\simeq0.09817477,\quad E_{12}\simeq0.19634954]]
[[tex:E_4^{\rm half}\simeq0.01227185,\quad E_4^{\rm old}\simeq0.02454369]]''','presentation-flat')
])
# The short label identifies what the number on each slide represents.
deck.extend([
('«How much energy does a distant observer assign to an electron?|Uzaktaki gözlemci elektrona hangi enerjiyi atfeder?»',
'«I need a radius, a momentum and a clock. Here R is the areal radius. For a test particle outside a Schwarzschild black hole I use the positive energy branch. An electron held at twice the horizon radius has a local energy of 511.00 keV.|Yarıçapı, momentumu ve hangi saati kullandığımı belirtmem gerekiyor. Burada R alansal yarıçap. Schwarzschild kara deliğinin dışındaki deneme parçacığı için pozitif enerji dalını alıyorum. Ufuk yarıçapının iki katında tutulan elektronun yerel enerjisi 511,00 keV.»',
r'[[tex:\alpha=\sqrt{1-R_s/R},\quad R_s=2GM/c^2]][[tex:H_\infty=\alpha\sqrt{m^2c^4+c^2(\alpha^2p_R^2+L^2/R^2)}]][[tex:H_\infty(2R_s,0,0)=m_ec^2/\sqrt{2}\simeq361.33\,\mathrm{keV}]]','presentation-particle'),
('«Let it fall|Serbest bırakalım»',
'«Now the electron starts at rest at infinity. Its energy at infinity stays fixed. A stationary observer at twice the horizon radius sees the electron rush past at 0.707 c and measures 722.66 keV. Both numbers include the rest energy.|Şimdi elektron sonsuzda durgun halden düşmeye başlıyor. Sonsuzdaki enerjisi korunuyor. Ufuk yarıçapının iki katında duran gözlemci, yanından 0,707 c hızla geçen elektron için 722,66 keV ölçüyor. Her iki değer de durgunluk enerjisini içeriyor.»',
r'[[tex:H_\infty=m_ec^2,\quad E_{\rm loc}=H_\infty/\alpha]][[tex:v^{\hat r}=-c\sqrt{R_s/R},\quad p_{\hat r}=\alpha p_R]]<p class="cite">«Neutral background · Point particle · Spin and electromagnetic interactions omitted|Yüksüz kara delik · Noktasal parçacık · Spin ve elektromanyetik etkileşimler ihmal edildi»</p>'),
('«Which black holes could emit gamma rays?|Hangi kara delikler gama ışınları yayabilir?»',
'«At 10 solar masses I find 6.17 nK. The photon number peak at 737 Hz is below the 2.54 kHz plasma cutoff for 0.08 electrons per cm³. At two trillion kilograms the peak shifts to 30.3 MeV, in the first EGRET band.|10 Güneş kütlesinde 6,17 nK buldum. 737 Hz’lik tepe, cm³ başına 0,08 elektron için 2,54 kHz’lik plazma eşiğinin altında kalıyor. İki trilyon kilogramda tepe ilk EGRET bandına, 30,3 MeV’e kayıyor.»',
r'[[tex:k_BT_H=\hbar c^3/(8\pi GM),\quad w=GME/(\hbar c^3)]][[tex:Q(E)=\frac{\sum_{\ell=1}^{15}(2\ell+1)\Gamma_\ell(w)}{\pi\hbar[\exp(8\pi w)-1\rbrack}]]<p class="cite">«Two polarizations · Rate per MeV|İki kutuplanma · MeV başına yayım hızı» · <a href="lab/«index.html|tr.html»#observations">«10 M☉ experiment|10 M☉ deneyi» ↗</a></p>','presentation-sky'),
('«Can one abundance fit two bands?|Tek bir bolluk iki banda uyuyor mu?»',
'«I integrate the redshifted primary photon flux from 0 to z = 5 at a fixed mass of 2 × 10¹² kg. The EGRET background estimate accounts for emission from the Milky Way. Matching that background in the first band gives only 5.24% of the second. This comparison cannot establish a Hawking detection.|Kütleyi 2 × 10¹² kg alıp kırmızıya kaymış birincil foton akısını z = 0’dan 5’e kadar topladım. EGRET arka plan tahmininde Samanyolu’nun katkısı çıkarılıyor. İlk banttaki arka planı eşleştirince ikincinin yalnızca %5,24’üne ulaştım. Bu karşılaştırma Hawking ışımasını saptadığımız anlamına gelmiyor.»',
r'[[tex:B_i=\int_{E_i}^{E_{i+1}} I(E)\,dE,\qquad C=\frac{B_{50-70}}{B_{30-50}}]][[tex:C_{\rm model}=0.03305,\quad C_{\rm EGRET}=0.63095]]<p class="cite">MeV · <a href="https://arxiv.org/pdf/astro-ph/0405441#page=4">Strong, Moskalenko &amp; Reimer (2004), «Table 2|Tablo 2»</a></p>'),
])
deck.extend([
('«How can four bits give an energy?|Dört bit enerjiyi nasıl veriyor?»',
'«I prepare a wave packet on 16 positions in a local box. The inverse Fourier transform lets me measure momentum. For instance, 1110 means mode −2. I use the radius and momentum to assign an energy to that mode, then average the counts.|Yerel bir kutuda 16 konum üzerinde bir dalga paketi hazırlıyorum. Ters Fourier dönüşümüyle momentumu ölçebiliyorum. Örneğin 1110 sonucu −2 moduna karşılık geliyor. Yarıçap ve momentum bu modun enerjisini veriyor. Ardından sayımlarla ağırlıklı ortalamayı alıyorum.»',
r'[[tex:E_k=\alpha\sqrt{m^2c^4+(cp_{\hat r}+khc/B)^2+c^2p_\perp^2}]][[tex:\widehat E_\infty=\frac1S\sum_{k=-8}^7 C_k E_k]]<p class="cite">«B = 50 pm · R = 2Rₛ · Electron packet centred on k = −2 with zero grid offset. Exact mean 363.198 keV.|B = 50 pm · R = 2Rₛ · k = −2 merkezli elektron paketi, ızgara kayması sıfır. Kesin ortalama 363,198 keV.»</p>',
'presentation-circuits'),
('«Which bits count quanta?|Hangi bitler kuantaları sayıyor?»',
'«I encode one thermal mode with three entangled pairs. Reading one side gives a number from 0 to 7. I can set the angles directly or train them with VQE. I still need the classical photon transmission W to obtain a spectrum.|Bir ısıl modu üç dolanık çiftle kodluyorum. Bir tarafı okuyunca 0 ile 7 arasında bir sayı elde ediyorum. Açıları doğrudan ayarlayabilir ya da VQE ile öğrenebilirim. Spektrumu elde etmek için klasik foton geçiş hesabı W de gerekiyor.»',
r'[[tex:q=e^{-8\pi w},\quad \theta_j=2\arctan(q^{2^j/2})]][[tex:\widehat n=\sum_{n=0}^7n\,C_n/S,\qquad \widehat Q_\gamma=\frac{W(w)}{\pi\hbar}\widehat n]]<p class="cite">«The two new circuits accept counts from Qiskit or IBM Quantum. The browser starts with a simulation.|İki yeni devreye Qiskit veya IBM Quantum sayımlarını yükleyebilirsin. Tarayıcıda önce benzetim çalışıyor.»</p>'),
])
deck.extend([
('«How much does the geometry change the energy?|Geometri enerjiyi ne kadar değiştiriyor?»',
'«I move two spherical walls together, keeping a proper width of 20. The spinless particle occupies the lowest radial state on a fixed Schwarzschild spatial slice. I compare it with a flat box on the same 16 sites.|İki küresel duvarı aralarındaki öz uzaklığı 20’de tutarak birlikte hareket ettiriyorum. Sabit Schwarzschild uzay kesitinde spinsiz parçacığın en düşük radyal durumunu aynı 16 noktadaki düz kutuyla karşılaştırıyorum.»',
r'''[[tex:H_\Sigma u=\frac{1}{2m}\left(-u''+\frac{M}{R(s)^3}u\right)]]
[[tex:M=5,\quad m=1,\quad u(0)=u(20)=0]]
<p class="cite">«Relative to the flat ground energy, I find +5.70% at Rᵢₙ/M = 2.2 and +0.10% at 10.|Düz kutunun temel durumuna göre Rᵢₙ/M = 2,2 için %5,70, 10 için %0,10 artış buldum.»</p>
<p class="cite"><a href="https://tihulu.github.io/400-Project-METU/lab/«index.html|tr.html»#geometry">«Derive the Hamiltonian|Hamiltonyeni türet» ↗</a></p>''','presentation-shell'),
('«Which difference can I resolve in one run?|Tek denemede hangi farkı görebilirim?»',
'«At Rᵢₙ/M = 2.2 I used three circuits to fit an angle, then one to measure it. With 4,096 shots per setting in Qiskit Aer, the median of 32 trials is 0.013002646. The grid minimum is 0.013003094.|Rᵢₙ/M = 2,2 için üç devreyle açıyı seçtim ve dördüncü devreyle enerjiyi ölçtüm. Qiskit Aer’de ayar başına 4.096 ölçümle 32 denemenin ortancası 0,013002646. Izgaradaki minimum 0,013003094.»',
r'''[[tex:E_{16}-E_{\rm flat}\simeq 701.16\times10^{-6}]]
[[tex:E(0)-E(\theta_{\rm ideal})\simeq 2.16\times10^{-6}]]
<p class="cite">«One readout has a standard error of 4.52 × 10⁻⁶ at the ideal angle. The curvature effect stands out. The gain from the second mode is smaller than the sampling error.|İdeal açıda tek okumanın standart hatası 4,52 × 10⁻⁶. Eğriliğin etkisi açıkça seçiliyor. İkinci modun katkısı örnekleme hatasından küçük.»</p>
<p class="cite"><a href="https://tihulu.github.io/400-Project-METU/lab/«index.html|tr.html»#discussion">«Compare both local simulations|İki yerel benzetimi karşılaştır» ↗</a></p>''','presentation-discussion')
])
roles = {
 49:'«Test particle · Spatial kinetic energy|Deneme parçacığı · Uzaysal kinetik enerji»',
 50:'«Discussion · Four-qubit Aer measurements|Tartışma · Dört kübitli Aer ölçümleri»',
 47:'«Wave packet · Inverse QFT|Dalga paketi · Ters QFT»',
 48:'«Hawking mode · Counting|Hawking modu · Sayım»',
 43:'«Schwarzschild exterior · Energy|Schwarzschild dış bölgesi · Enerji»',
 44:'«Radial infall · Conservation|Radyal düşüş · Korunum»',
 45:'«Hawking radiation · Photons|Hawking ışıması · Fotonlar»',
 46:'«EGRET · Spectral shape|EGRET · Spektrumun biçimi»',
 2:'«Eqs. 1–4 · Coordinates|Denklem 1–4 · Koordinatlar»',
 3:'«Oscillator · Trace check|Osilatör · İz kontrolü»',
 4:'«Eqs. 3–4 · Spatial geometry|Denklem 3–4 · Uzay geometrisi»',
 5:'«Oscillator · Known spectrum|Osilatör · Bilinen spektrum»',
 6:'«Eqs. 6–8 · Fourier basis|Denklem 6–8 · Fourier bazı»',
 7:'«Eqs. 9–10 · Four grid points|Denklem 9–10 · Dört ızgara noktası»',
 8:'«Eq. 5 on the grid · K|Izgarada denklem 5 · K»',
 9:'«Eq. 5 and Eq. 12 · Test particle|Denklem 5 ve 12 · Deneme parçacığı»',
 10:'«From 5 to 11 · Normalization|5’ten 11’e · Normalizasyon»',
 11:'«From 11 to 12 · Pauli measurements|11’den 12’ye · Pauli ölçümleri»',
 12:'«Spatial slice · Kinetic energy|Uzay kesiti · Kinetik enerji»',
 13:'«Radial shell · Lowest level|Radyal kabuk · En düşük düzey»',
 14:'«Static exterior · Energy at infinity|Durağan dış bölge · Sonsuzdaki enerji»',
 15:'«Eq. 5 · Pauli coefficients of K|Denklem 5 · K’nın Pauli katsayıları»',
 16:'«Eqs. 13–14 · Variational bound|Denklem 13–14 · Varyasyonel alt sınır»',
 17:'«Eq. 12 at step one · Reconstructed minima|İlk adımda denklem 12 · Hesaplanan minimumlar»',
 18:'«Control · Zero mass|Kontrol · Sıfır kütle»',
 19:'«Corrected circuit · Eq. 12 divided by two|Düzeltilmiş devre · Denklem 12’nin yarısı»',
 20:'«Exact minima and independent VQE|Kesin minimumlar ve bağımsız VQE»',
 21:'«Larger grid · Spectrum of Kq|Geniş ızgara · Kq spektrumu»',
 22:'«Archive · Sampled VQE versus loop minimum|Arşiv · Örneklemeli VQE ve döngü minimumu»',
 23:'«Optimizer benchmark · Error on K|Yöntem karşılaştırması · K üzerindeki hata»',
 24:'«Unitary evolution · Purity|Üniter evrim · Saflık»',
 25:'«Scalar wave · Transmission|Skaler dalga · Geçiş olasılığı»',
 26:'«Shell · Projected energy|Kabuk · İzdüşümle enerji»',
 27:'«Shell · Sampled subspace|Kabuk · Örneklenen alt uzay»',
 28:'«Paper · Energy fit|Makale · Enerjiye eğri uydurma»',
 29:'«Scale test · Energy and temperature|Ölçek kontrolü · Enerji ve sıcaklık»',
 30:'«Semiclassical spectrum · Flux|Yarı klasik spektrum · Akı»',
 31:'«Thermal VQE · Occupation|Isıl VQE · Doluluk»',
 32:'«Finite register · Truncation error|Sonlu yazmaç · Kesme hatası»',
 33:'«Horizon model · Input phase|Ufuk modeli · Giriş fazı»',
 34:'«Inverse QFT · Thermal ratio|Ters QFT · Isıl oran»',
 35:'«Occupation and transmission · Power|Doluluk ve geçiş · Güç»',
 36:'«Thermal circuit · Sampling error|Isıl devre · Örnekleme hatası»',
 37:'«Pair creation · Cutoff|Çift üretimi · Kesme düzeyi»',
 38:'«Wave packet · Transmission|Dalga paketi · Geçiş olasılığı»',
 39:'«Six-qubit VQE · Detector bias|Altı kübitli VQE · Okuma hatası»',
 40:'«Four-qubit VQE · Shot budget|Dört kübitli VQE · Ölçüm sayısı»',
 41:'«Live comparison · Five operators|Etkileşimli karşılaştırma · Beş operatör»',
 42:'«Flat-space test · M = 0|Düz uzay kontrolü · M = 0»',
}
assert set(roles)==set(range(2,len(deck)+1))
slides=''
for i,(title,story,formula,*anchor) in enumerate(deck):
 slide_id=f' id="{anchor[0]}"' if anchor else ''
 role='<div class="slide-role">'+roles[i+1]+'</div>' if i else ''
 slides+='<article'+slide_id+(' hidden' if i else ' class="first"')+'>'+role+'<h2>'+title+'</h2><p>'+story+'</p><div class="slideformula">'+formula+'</div></article>'
s=src.joinpath('page.template').read_text()
for key,value in dict(HOME_CONTENT=src.joinpath('home.in').read_text(),PAPER_READER=src.joinpath('reader.in').read_text(),PAPER_SECTION=src.joinpath('paper.in').read_text(),SIMULATION_MAP=src.joinpath('simulation-map.in').read_text(),EQUATION_WALK=src.joinpath('equations.in').read_text(),SLIDECOUNT=str(len(deck)),PARTICLE_PANEL=src.joinpath('particle.in').read_text(),SKY_PANEL=src.joinpath('sky.in').read_text().replace('STELLAR_PANEL',src.joinpath('stellar.in').read_text()),PACKET_PANEL=src.joinpath('packet.in').read_text(),QSKY_PANEL=src.joinpath('qsky.in').read_text(),QUANTUM_GUIDE=src.joinpath('bridge.in').read_text(),MEASUREMENT_PANEL=src.joinpath('measurements.in').read_text(),HAWKING_LAB=src.joinpath('hawking.in').read_text(),EXPERIMENTS=src.joinpath('experiments.in').read_text(),ARCHIVE=src.joinpath('archive.in').read_text(),WIDTHS=widths,TOPICS=topics,LESSONS=lessons,RESOURCES=resources,SETUP=setup(False),IBMSET=setup(True),SLIDES=slides,ROOT_URL=repo+'/blob/main/',REPO_URL=repo).items():s=s.replace(key,value)
s=re.sub(r'ICON\((\w+)\)',icon,s)
for i,(slug,lang,suff) in enumerate([('index','en',''),('tr','tr','tr.')]):
 t=re.sub('«([^«»|]*)\\|([^«»]*)»',lambda m:m[i+1],s).replace('LANG',lang).replace('SUFFIX',suff)
 assert '«' not in t and '»' not in t
 src.joinpath(slug+'.in').write_text(t)

def rows(name):
    with (dist.parent/'further'/name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))

def numeric_rows(name):
    return [{k: float(v) for k, v in row.items()} for row in rows(name)]

def study_table(name):
    return [{k: (v if k in ('case','method') else float(v) if v else None)
             for k, v in row.items()} for row in rows(name)]

field = numeric_rows('field_shots.csv')
raw_counts = numeric_rows('field_counts.csv')
offset = 0
for point in field:
    point['offset'] = offset
    for j in range(int(point['repeats'])):
        trial = raw_counts[offset+j]
        assert all(trial[key]==point[key] for key in ('w','shots','error')) and trial['trial']==j
    offset += int(point['repeats'])
assert len(raw_counts) == offset == 4320

def target_row(d):
    j = ['fixed','once','half','old','slice'].index(d['target'])
    if d['direction']=='back':
        assert j in (2,3)
        j += 3
    return [int(d['M']), round(float(d['r'])*10), j, float(d['ideal']), float(d['sampled'])]

data = {
    'targets': [target_row(d) for d in rows('radial_targets.csv')],
    'fieldShots': field,
    'egret': numeric_rows('egret.csv'),
    'photons': [[float(d['w']),float(d['weight'])] for d in rows('photon_barrier.csv')],
    'fieldCounts': [[int(d['c'+str(i)]) for i in range(8)] for d in raw_counts],
    'particleShots': numeric_rows('radius_shots.csv'),
    'ray': numeric_rows('horizon_qft.csv'),
    'counts': study_table('horizon_counts.csv'),
    'thermalOpt': study_table('thermal_optimizers.csv'),
    'squeeze': numeric_rows('squeezing.csv'),
    'packet': study_table('wave_packet.csv'),
    'flux': numeric_rows('horizon_flux.csv'),
    'normalization': numeric_rows('PHYS400-39-radius.csv'),
    'pairs': numeric_rows('pair_vqe.csv'),
    'sampling': numeric_rows('modern.csv'),
    'hamiltonian': [[float(d[k]) if d[k] else None for k in ('rho','R','E5','E12','T_slice','E_inf')]
                    for d in rows('hamiltonian.csv')],
    'shell': [[int(d['n']),float(d['proper']),float(d['areal'])] for d in rows('shell.csv')],
    'thermal': [[float(d[k]) for k in ('w','occupation','number','power')] for d in rows('hawking.csv')],
    'sizes': [[int(d['dimension']),float(d['energy']),float(d['residual']),int(d['matvecs'])]
              for d in rows('lanczos.csv')],
    'fits': [[d['mode'],d['method'],float(d['exact_gap']),float(d['heldout_energy'])]
             for d in rows('optimizers.csv') if d['mode']!='analytic'],
    'waves': [[float(d['w']),int(d['ell']),float(d['T']),float(d['R'])]
              for d in rows('scattering.csv')]
}
assert [len(data[k]) for k in ('sizes','fits','waves')]==[13,120,90] and len(data["thermal"])==30
for ext in ('js','css'):
    files = [src/(name+'.'+ext) for name in ('lab','archive','experiments','hawking','measurements','bridge','packet','particle','sky','qsky')]
    values = ('const study='+json.dumps(data,separators=(',',':'))+';\n') if ext=='js' else ''
    (dist/('lab.'+ext)).write_text(values+'\n'.join(f.read_text() for f in files))
