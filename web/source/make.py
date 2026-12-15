from pathlib import Path
import re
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
python -m jupyterlab notebooks/bases-to-device.SUFFIXipynb"""
 return '<div class="snippet"><div><span>Linux / macOS</span><button class="copy">ICON(copy)«Copy|Kopyala»</button></div><pre><code>'+script+'</code></pre></div>'
widths=''.join('<button data-width="%d" aria-pressed="%s">%d</button>'%(q,str(q==4).lower(),q) for q in range(4,9))
deck=[
('«Black holes &amp; quantum states|Kara delikler ve kuantum durumları»',
'«Can a variational circuit recover the lowest energy of a Schwarzschild-inspired Hamiltonian?|Varyasyonel bir devre, Schwarzschild geometrisinden esinlenen bir Hamiltonyenin en düşük enerjisini bulabilir mi?»',
'<p class="byline">Çağıl Benibol · «METU Physics|ODTÜ Fizik» · 2022</p>'),
('«Start with a known answer|Önce çözümünü bildiğimiz bir sistem»',
'«Keep the lowest 16 number states of one oscillator. Its ground energy is ½. Two independent copies give 256 states and ground energy 1.|Bir osilatörün en düşük 16 sayı durumunu alalım. Temel durum enerjisi ½ olur. İki bağımsız kopya için 256 durum elde ederiz ve temel durum enerjisi 1 olur.»',
r'[[tex:H_1=\tfrac12(Q^2+P^2),\quad H_2=H_1\otimes I+I\otimes H_1]]<p>«The 2022 notebook diagonalizes the larger matrix classically. Encoding it would take eight qubits.|2022 defteri büyük matrisi klasik olarak köşegenleştiriyor. Bu matrisi kodlamak için sekiz kübit gerekir.»</p>'),
('«Change the basis|Bazı değiştirelim»',
'«A single occupied position bin has equal probabilities in all four momentum bins. Transforming back recovers the initial amplitudes.|Tek bir konum noktasında yoğunlaşmış durumun dört momentum değerinde de olasılığı eşittir. Ters dönüşüm başlangıç genliklerini geri verir.»',
r'[[tex:F_{jk}=\tfrac12 e^{2\pi i jk/4},\quad \psi_p=F\psi_x]][[tex:P_d=F^\dagger D F,\quad D=\sqrt{\pi/8}\,\mathrm{diag}(-2,-1,0,1)]]'),
('«Three overlapping pairs|Ortak kübitli üç çift»',
'«Set B equal to the squared momentum matrix. On four qubits its three copies act on adjacent pairs. The radial coefficient is a model assumption.|B momentum matrisinin karesi olsun. Dört kübit üzerinde üç kopya, komşu çiftlere etki eder. Yarıçapa bağlı çarpan modelin bir varsayımıdır.»',
r'[[tex:K=\tfrac12(B\otimes I_4+I_2\otimes B\otimes I_2+I_4\otimes B)]][[tex:H(r)=\tfrac12\left(1+\tfrac M{2r}\right)^{1/4}K=sK]]'),
('«Eight Pauli terms survive|Geriye sekiz Pauli terimi kalır»',
'«Project K onto 256 Pauli strings. In the poster example the surviving strings contain only I and X, so one measurement setting suffices.|K operatörünü 256 Pauli dizgesine izdüşürelim. Posterdeki örnekte kalan terimlerde yalnızca I ve X var. Bu yüzden tek bir ölçüm bazı yeterlidir.»',
r'[[tex:c_P=\tfrac1{16}\mathrm{Tr}(PK),\quad K=\sum_P c_P P]][[tex:\left|\psi_0\right\rangle=|{+}{-}{+}{-}\rangle,\quad E_0(K)=\pi/16]]'),
('«Measure the energy|Enerjiyi ölçelim»',
'«VQE tunes rotation angles to minimize the expectation value. Hadamard gates map the X eigenstates to measurable bits. The ideal simulator returned 0101 in all 4,096 shots in our example.|VQE, beklenen değeri en aza indirmek için dönme açılarını ayarlar. Hadamard kapıları X özdurumlarını ölçülebilir bitlere dönüştürür. Örneğimizde ideal simülatör 4.096 ölçümün hepsinde 0101 verdi.»',
r'[[tex:E(\theta)=s\langle \psi(\theta)|K|\psi(\theta)\rangle\ge s\,\pi/16]][[tex:E_0(1)\simeq 0.134282\quad (M=5)]]'),
('«Why do two scans disagree?|İki tarama neden farklı?»',
'«The original loop doubles K and keeps multiplying the previous matrix. At r = 1, starting from 0.1 predicts 0.04464. Starting at 1 predicts 0.26856. Resetting K gives 0.13428 either way.|Eski döngü K’nın iki katıyla başlayıp bir önceki matrisi çarpmayı sürdürüyor. r = 1 için taramaya 0,1’den başlarsak 0,04464, 1’den başlarsak 0,26856 buluyoruz. Her adımda K’ya dönersek iki durumda da 0,13428 elde ediyoruz.»',
r'[[tex:E_j^{\rm loop}=\tfrac{\pi}{8}\prod_{i=1}^{j}s_i,\quad E_j^{\rm fresh}=\tfrac{\pi}{16}s_j]]'),
('«What changes at five qubits?|Beş kübitte ne değişir?»',
'«The wider grid changes the operator. Five qubits require 22 Pauli terms and the ground state is entangled across the middle cut. At any fixed width a positive radial factor still preserves the ground space.|Daha geniş ızgara operatörü değiştirir. Beş kübit için 22 Pauli terimi gerekir ve temel durum ortadan ikiye ayrılan sistemler arasında dolanıktır. Sabit kübit sayısında pozitif çarpan hâlâ temel durum uzayını korur.»',
r'[[tex:n=2^{q-2},\qquad \dim K_q=4n=2^q]]<p>«This experiment studies a static spectrum. Modeling radiation would require additional dynamics.|Bu deney statik bir spektrumu inceliyor. Işımayı modellemek için ek dinamikler gerekir.»</p>')]
slides=''
for i,(title,story,formula) in enumerate(deck):
 slides+='<article'+(' hidden' if i else ' class="first"')+'><h2>'+title+'</h2><p>'+story+'</p><div class="slideformula">'+formula+'</div></article>'
s=src.joinpath('page.template').read_text()
for key,value in dict(ARCHIVE=src.joinpath('archive.in').read_text(),WIDTHS=widths,TOPICS=topics,LESSONS=lessons,RESOURCES=resources,SETUP=setup(False),IBMSET=setup(True),SLIDES=slides,ROOT_URL=repo+'/blob/main/',REPO_URL=repo).items():s=s.replace(key,value)
s=re.sub(r'ICON\((\w+)\)',icon,s)
for i,(slug,lang,suff) in enumerate([('index','en',''),('tr','tr','tr.')]):
 t=re.sub('«([^«»|]*)\\|([^«»]*)»',lambda m:m[i+1],s).replace('LANG',lang).replace('SUFFIX',suff)
 assert '«' not in t and '»' not in t
 src.joinpath(slug+'.in').write_text(t)
for ext in ['js','css']:
 dist.joinpath('lab.'+ext).write_text(src.joinpath('lab.'+ext).read_text()+'\n'+src.joinpath('archive.'+ext).read_text())

