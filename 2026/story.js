// SPDX-License-Identifier: AGPL-3.0-only
'use strict'
const tr=document.documentElement.lang==='tr'
const t=(en,tu)=>tr?tu:en
const $=id=>document.getElementById(id)
const K=Kerr,{sum,arr}=K
const repo='https://github.com/Tihulu/400-Project-METU'
const study=repo+'/tree/main/2026/kerr', book=repo+'/blob/main/2026/kerr/Kerr-VQE'+(tr?'.tr':'')+'.ipynb'
const filename=tr?'tr.html':'index.html'
const home='../'+filename+'#studies', shell='../lab/'+filename+'#geometry'
const ringing='ringdown/'+filename
const cavities='cavities/index.html'+(tr?'?lang=tr':'')
const amber='#ffbc78',mint='#72dfcb',iris='#b8acff',fog='#91a5ba'
const num=(v,n=6)=>Number(v).toFixed(n).replace('.',tr?',':'.')
const signed=(v,n=5)=>(v<0?'−':'+')+num(Math.abs(v),n)
const sci=(v,p=2)=>{if(Math.abs(v)<1e-16)return '0';const [x,e]=v.toExponential(p).split('e');return num(+x,p)+' × 10<sup>'+Number(e)+'</sup>'}
const names=[t('Geometry','Geometri'),t('Grid','Izgara'),t('Modes','Modlar'),'Pauli',t('Circuit','Devre'),t('Shots','Ölçüm'),t('Results','Sonuçlar')]
const ids=['geometry','grid','modes','pauli','circuit','shots','results']
const spins=[0,.25,.5,.75,.9,.99], plans=['uniform','range','adaptive'], labels=[t('Equal','Eşit'),t('Range','Aralık'),t('Adaptive','Uyarlamalı')]
const page=new URL(location.href)
const allowed=(k,options,fallback)=>options.find(x=>String(x)===page.searchParams.get(k))??fallback
let a=allowed('a',spins,.9),L=allowed('L',[-3,3],3),N=allowed('N',[8,16,32,64],16)
let model,theta,steps,selected='IZ',kind='H',cell=[0,0],mode=4,step=36,optimizer='Rotosolve',seed=400,plan='adaptive',recordPlan='adaptive',recordL=L,trial=0
const link=(url,body,cls='')=>'<a class="'+cls+'" href="'+url+'">'+body+'</a>'
const eq=(...rows)=>'<div class="eq">'+rows.map(s=>'<div>'+s+'</div>').join('')+'</div>'
const part=(i,title,desc,content)=>'<section id="'+ids[i]+'" class="part wrap"><div class="number">0'+(i+1)+' / 07 &nbsp; · &nbsp; '+names[i]+'</div><h2>'+title+'</h2><p class="lede">'+desc+'</p>'+content+'</section>'
const pair=(body,extra='')=>'<div class="pair '+extra+'">'+body+'</div>'
const block=(title,body,cls='')=>'<div class="panel '+cls+'"><h3>'+title+'</h3>'+body+'</div>'
const space=(id,cls='')=>'<div id="'+id+'" class="'+cls+'"></div>'
const flow=(...items)=>'<div class="flow">'+items.join('')+'</div>'
const badge=(label,value,extra='')=>'<div class="metric '+extra+'"><small>'+label+'</small><strong>'+value+'</strong></div>'
const line=(x,y)=>'<div class="line"><span>'+x+'</span><b>'+y+'</b></div>'
const range=(id,label,min,max,increment,value)=>'<div class="range"><label for="'+id+'">'+label+'</label><output id="'+id+'Val" for="'+id+'"></output><input type="range" min="'+min+'" max="'+max+'" step="'+increment+'" value="'+value+'" id="'+id+'"></div>'
const btn=(id,label,cls='')=>'<button id="'+id+'" class="'+cls+'">'+label+'</button>'
const group=(id,choices,labels,i=0)=>'<div class="switch" id="'+id+'">'+choices.map((x,j)=>'<button data-v="'+x+'" aria-pressed="'+(j===i)+'">'+labels[j]+'</button>').join('')+'</div>'
const on=(id,value)=>{for(const b of $(id).querySelectorAll('button'))b.setAttribute('aria-pressed',String(b.dataset.v===String(value)))}
const choose=(id,fn)=>{$(id).onclick=e=>{const b=e.target.closest('button');if(b){on(id,b.dataset.v);fn(b.dataset.v)}}}
const note=body=>'<p class="note">'+body+'</p>'
const plain=body=>'<p>'+body+'</p>'
const detail=(title,body)=>'<details><summary>'+title+'</summary>'+body+'</details>'
const radio=(id,values,current)=>group(id,values,values,values.indexOf(current))
const direction=(id,ell)=>group(id,[3,-3],['L = +3','L = −3'],ell===3?0:1)
const table=(head,rows)=>'<div class="scroll"><table><thead><tr>'+head.map(s=>'<th>'+s+'</th>').join('')+'</tr></thead><tbody>'+rows.map(r=>'<tr>'+r.map(s=>'<td>'+s+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>'
const help=t('Paper','Makale'), lang=tr?'EN':'TR'
const brand='<svg viewBox="0 0 42 42" aria-hidden="true"><circle cx="21" cy="21" r="13" fill="none" stroke="currentColor"/><ellipse cx="21" cy="21" rx="21" ry="6" transform="rotate(-32 21 21)" fill="none" stroke="currentColor"/><circle cx="29" cy="9" r="2.8" fill="currentColor"/></svg>'
const prev=t('All studies','Tüm çalışmalar')
const nav='<a class="skip" href="#geometry">'+t('Skip to experiment','Deneye geç')+'</a><div class="wrap head" id="start">'+link(home,brand+'<b>'+prev+'</b>','brand')+'<nav>'+link(shell,t('Fixed-width shell','Sabit genişlikli kabuk'),'opt')+link('Kerr-VQE.pdf',help+' →')+link(ringing,t('Ringdown','Titreşimler'),'opt')+'<a id="language" href="'+(tr?'index.html':'tr.html')+'" hreflang="'+lang.toLowerCase()+'">'+lang+'</a></nav></div>'
const lead='<div class="wrap hero"><article><div class="tag"><i></i>'+t('Kerr spacetime · An interactive study','Kerr geometrisi · Etkileşimli çalışma')+'</div><h1>'+
 t('A particle near a <em>rotating black hole</em>','Dönen bir kara deliğin <em>çevresinde</em>')+'</h1>'+
 plain(t('The shell experiment used a nonrotating black hole. Now let it spin. If we reverse the angular momentum of a particle between two walls, how much does its energy change? Follow one state from the Kerr metric to a two-qubit measurement.','Kabuk deneyinde kara delik dönmüyordu. Şimdi dönmeye başlasın. İki duvar arasındaki parçacığın açısal momentumunu ters çevirince enerjisi ne kadar değişir? Aynı durumu Kerr metriğinden iki kübitli ölçüme kadar izleyelim.'))+
 flow(link('#geometry',t('Start the experiment ↓','Deneye başla ↓'),'button primary'),link(book,t('Open notebook →','Defteri aç →'),'quiet'))+
 '<p class="author">Çağıl Benibol <span>·</span> University of Cologne <span>·</span> 2026</p></article><figure><canvas id="ring" width="1200" height="880" role="img"></canvas><figcaption id="ringcap"></figcaption></figure></div>'
const dock='<div id="dock"><div class="wrap params"><div class="spinlabel"><label for="spin">'+t('Spin','Spin')+' <i>a</i></label><output id="spinVal" for="spin"></output><input type="range" min="0" max="5" step="1" value="'+spins.indexOf(a)+'" id="spin"></div>'+direction('direction',L)+'<label class="gridsel">N <select id="size">'+[8,16,32,64].map(n=>'<option '+(N===n?'selected':'')+'>'+n+'</option>').join('')+'</select></label>'+btn('reset','↺ <span>'+t('Reset','Sıfırla')+'</span>','bare')+'</div><nav class="wrap index">'+ids.map((k,i)=>link('#'+k,'<small>0'+(i+1)+'</small> '+names[i])).join('')+'</nav><div id="progress"></div></div>'
const overview='<div class="wrap metrics" id="metrics"></div>'
const geom=part(0,t('Whose energy is it?','Kimin enerjisi?'),t('I hold the mass and spin of the black hole fixed during a run. The quantity I calculate is the conserved energy of a test particle, using time measured at infinity.','Her hesapta kara deliğin kütlesini ve spinini sabit tutuyorum. Hesapladığım büyüklük, sonsuzdaki gözlemcinin zamanına göre tanımlanan parçacık enerjisi.'),
pair(block(t('From the metric to energy','Metrikten enerjiye'),
plain(t('Use the equatorial plane with G = c = M = μ = ħ = 1. The angular momentum L has a sign. Change it in the bar above.','Ekvator düzleminde G = c = M = μ = ħ = 1 alıyorum. L açısal momentumun işaretini üstteki çubuktan değiştirebilirsin.'))+
eq('Δ = r² − 2r + a²','A = (r² + a²)² − a²Δ','α² = r²Δ/A &nbsp; · &nbsp; ω<sub>d</sub> = 2ar/A','g<sub>φφ</sub> = A/r²')+
detail(t('Show the mass-shell derivation','Kütle kabuğundan nasıl türettim?'),eq('ds² = −α²dt² + (r²/Δ)dr²','+ g<sub>φφ</sub>(dφ − ω<sub>d</sub>dt)²')+plain(t('Substitute pₜ = −E and pφ = L in gⁱʲpᵢpⱼ = −1.','gⁱʲpᵢpⱼ = −1 denkleminde pₜ = −E ve pφ = L yazıyorum.'))+eq('(E − ω<sub>d</sub>L)² / α² = 1 + Δpᵣ²/r² + L²/g<sub>φφ</sub>')+plain(t('Future-directed motion outside the horizon selects the positive root.','Ufkun dışında ilerleyen zamanda pozitif kökü seçiyorum.')))+
eq('V = α²(1 + r² L²/A) &nbsp; · &nbsp; B = Δ²/A','<strong>H<sub>t</sub> = ω<sub>d</sub>L + √(V + Bpᵣ²)</strong>'))+
block(t('Try one classical point','Tek bir klasik noktayı dene'),
range('rad',t('Radius r / M','Yarıçap r / M'),4,16,.1,6)+range('pr',t('Radial momentum pᵣ','Radyal momentum pᵣ'),-1,1,.05,.2)+space('classical')+note(t('This point checks the sign and units. A quantum state occupies many radii. Its minimum is calculated below.','Bu nokta, işareti ve birimleri denetlememizi sağlıyor. Kuantum durumu birçok yarıçapa yayılıyor. Minimumunu aşağıda bulacağız.')))))
const grid=part(1,t('Turn the radius into a matrix','Yarıçaptan matrise'),t('The two walls are fixed at r = 4 and 16. The wave vanishes on each wall. I divide the interval into N + 1 equal steps and keep its N interior sites.','Duvarlar r = 4 ve 16 noktalarında. Dalga her iki duvarda sıfır. Aralığı N + 1 eşit adıma bölüp içerisindeki N konumu tutuyorum.'),
pair(block(t('One row at a time','Satır satır'),
space('gridmeta')+eq('h = 12/(N + 1) &nbsp; · &nbsp; r<sub>j</sub> = 4 + jh','K = V − ∂ᵣ(B ∂ᵣ)','K<sub>jj</sub> = V<sub>j</sub> + (B<sub>j−½</sub> + B<sub>j+½</sub>)/h²','K<sub>j,j+1</sub> = −B<sub>j+½</sub>/h²')+
plain(t('I evaluate B halfway between adjacent sites. This symmetric ordering and the flat measure dr are choices of this radial model.','B değerini komşu noktaların ortasında hesaplıyorum. Simetrik sıralama ve düz dr ölçüsü, bu radyal model için yaptığım seçimler.'))+
eq('K = Q diag(λ) Qᵀ','√K = Q diag(√λ) Qᵀ','<strong>H<sub>N</sub> = L diag(ω<sub>d</sub>) + √K</strong>')+
note(t('Take the square root of the eigenvalues first. Applying a square root separately to every entry would change the operator.','Önce özdeğerlerin karekökünü alıyorum. Matrisin her elemanına ayrı karekök uygulamak operatörü değiştirir.')))+
block(t('Inspect a matrix element','Bir matris elemanını incele'),group('which',['K','root','H'],['K','√K','Hₙ'],2)+'<canvas id="heat" tabindex="0" width="640" height="640"></canvas>'+space('element')+note(t('Click a square or use the arrow keys. Blue means negative, amber positive. The colour scale adjusts to each matrix.','Bir kareye dokun veya yön tuşlarını kullan. Mavi negatif, kehribar pozitif. Renk ölçeği her matriste yenilenir.')))))
const modes=part(2,t('How much do four modes cost?','Dört modla ne kaybediyorum?'),t('Each sine wave fits between the walls. Keeping only the first four lets a pair of qubits store their amplitudes. Compare that approximation with the lowest state of the full grid.','Her sinüs dalgası duvarlara sığıyor. İlk dördünün genliklerini iki kübitte saklayabiliyorum. Bu yaklaşımı tam ızgaranın en düşük enerjili durumuyla karşılaştır.'),
pair(block(t('Where is the particle?','Parçacık nerede?'),group('modeswitch',[1,2,4,8],[1,2,4,8].map(x=>x+' '+t(x===1?'mode':'modes','mod')),2)+space('profile')+space('profinfo'))+
block(t('Changing the basis','Bazı değiştirelim'),eq('S<sub>jk</sub> = √[2/(N+1)] sin[jkπ/(N+1)]','SᵀS = I &nbsp; · &nbsp; H<sub>m</sub> = SᵀH<sub>N</sub>S','E<sub>m</sub> = λ<sub>min</sub>(H<sub>m</sub>) ≥ E<sub>N</sub>')+
space('modegap')+note(t('Changing m here is a classical comparison. The following circuit always keeps four modes. Changing N refines the grid without adding circuit qubits.','Burada m değerini değiştirmek klasik bir karşılaştırma. Sonraki devrede hep dört mod var. N büyüyünce ızgara sıklaşıyor, devrenin kübit sayısı aynı kalıyor.'))))+
block(t('A sign check across six spins','Altı spinde işaret kontrolü'),space('spinplot')+space('spinsummary')+eq('H<sub>N</sub>(+3) − H<sub>N</sub>(−3) = 6 diag(ω<sub>d</sub>)')+
note(t('The lines connect the grid minima. The markers show the recorded Rotosolve energies on two qubits. At zero spin, frame dragging vanishes and the two directions coincide.','Çizgiler ızgara minimumlarını bağlıyor. Noktalar iki kübitli Rotosolve sonuçlarını gösteriyor. Spin sıfırken sürüklenme kayboluyor ve iki yön çakışıyor.')),'wide'))

const pauli=part(3,t('From four modes to Pauli operators','Dört moddan Pauli operatörlerine'),t('I label the modes 00, 01, 10 and 11. The right letter acts on qubit zero. Choose any product below to see how its coefficient is calculated.','Modlara 00, 01, 10 ve 11 etiketlerini veriyorum. Sağdaki harf sıfırıncı kübite etki ediyor. Katsayının nasıl hesaplandığını görmek için bir çarpım seç.'),
pair(block(t('The four-mode Hamiltonian','Dört modlu Hamiltonyen'),space('smallmatrix')+eq('H<sub>red</sub> = Σ c<sub>P</sub> P &nbsp; · &nbsp; P ∈ {I,X,Y,Z}⊗²','Tr(P†Q) = 4 δ<sub>PQ</sub>','<strong>c<sub>P</sub> = Tr(P†H<sub>red</sub>)/4</strong>')+
plain(t('The trace of P†P is four, the dimension of this matrix. That is why I divide by four. A kinetic factor of one half comes from the low-momentum expansion √(1+p²) − 1 ≈ p²/2.','P†P izinin dört olması, matrisin boyutundan geliyor. Bu yüzden dörde bölüyorum. Kinetik enerjideki yarım ise küçük momentum açılımından gelir, √(1+p²) − 1 ≈ p²/2.'))+
space('recheck'))+block(t('Select a Pauli product','Bir Pauli çarpımı seç'),space('products','products')+space('trace')+note(t('One Y gives a purely imaginary, antisymmetric matrix. Its trace against a real symmetric operator vanishes. YY can survive.','Tek Y içeren matris sanal ve ters simetriktir. Reel simetrik operatörle çarpımının izi sıfır olur. YY terimi kalabilir.')))))
const circuit=part(4,t('Can the circuit reach the minimum?','Devre minimuma ulaşabilir mi?'),t('One controlled-X gate and three rotations prepare a real two-qubit state. Move an angle, then let Rotosolve minimize the energy. Compare your state with both recorded optimizers.','Bir kontrollü X kapısı ve üç dönüşle reel bir iki kübit durumu hazırlıyorum. Bir açıyı değiştir, ardından Rotosolve ile enerjiyi düşür. Kendi durumunu iki kayıtlı optimizasyonla karşılaştır.'),
pair(block(t('Prepare the trial state','Deneme durumunu hazırla'),'<svg viewBox="0 0 400 126" role="img" aria-label="Ry 0, CX 0 to 1, Ry 1, Ry 0" class="circuit"><path d="M37 33H392M37 94H392M158 33V94" stroke="currentColor"/><circle cx="158" cy="33" r="5" fill="currentColor"/><circle cx="158" cy="94" r="12" fill="none" stroke="currentColor" stroke-width="2"/><path d="M158 82V106" stroke="currentColor"/><text x="0" y="38">q₀</text><text x="0" y="99">q₁</text>'+[[85,33],[236,94],[324,33]].map(([x,y],i)=>'<rect x="'+(x-35)+'" y="'+(y-20)+'" width="70" height="40" rx="6"/><text text-anchor="middle" x="'+x+'" y="'+(y+5)+'">Rᵧ(θ'+['₀','₁','₂'][i]+')</text>').join('')+'</svg>'+
arr(3,i=>range('angle'+i,'θ'+['₀','₁','₂'][i]+' (rad)',-3.142,3.142,.001,0)).join('')+flow(btn('zero',t('Start at zero','Sıfırdan başla')),btn('solve',t('Optimize ↓','En iyiyi bul ↓'),'primary'))+
eq('E(θ) = ⟨ψ(θ)|H<sub>red</sub>|ψ(θ)⟩','<strong> = Σ c<sub>P</sub> ⟨P⟩<sub>θ</sub></strong>')+
space('liveenergy')+detail(t('Inspect the weighted sum','Ağırlıklı toplamı incele'),space('expectations')))+
block(t('Replay the angle updates','Açıları adım adım değiştir'),space('trainingplot')+range('iteration',t('Rotosolve update','Rotosolve adımı'),0,36,1,36)+space('stepinfo')+
detail(t('How three energies set one angle','Üç enerji bir açıyı nasıl belirliyor?'),plain(t('Each angle occurs once. Fix the others and measure at shifts 0, +π/2 and −π/2. Call those energies z, p and m.','Her açı bir kez geçiyor. Diğerleri sabitken 0, +π/2 ve −π/2 kaymalarındaki enerjilere z, p ve m diyelim.'))+eq('E(x) = C + D cos x + F sin x','x* = atan2(m − p, p + m − 2z)')+
note(t('The slider counts individual angle updates. Each full sweep visits θ₂, θ₁ and θ₀. The curve shows the energy after each update.','Kaydırıcı tek tek açı güncellemelerini sayar. Bir tur θ₂, θ₁ ve θ₀ sırasını izler. Eğri güncelleme sonrasındaki enerjiyi gösterir.')))+
'<hr><h3>'+t('Recorded fits · 2 qubits','Kayıtlı sonuçlar · 2 kübit')+'</h3>'+radio('optimizer',['Rotosolve','SLSQP'],'Rotosolve')+space('optnum')+
btn('usefit',t('Load these angles','Bu açıları yükle'))+
note(t('Both start at zero. Rotosolve uses 12 sweeps. SLSQP uses finite differences with a stopping tolerance of 10⁻¹³. Both final states were checked with Qiskit.','İki yöntem de sıfırdan başlıyor. Rotosolve 12 tur çalışıyor. SLSQP sonlu farklar kullanıyor ve 10⁻¹³ toleransla duruyor. Son durumlar Qiskit ile denetlendi.')))))
const shots=part(5,t('How many shots per basis?','Hangi bazda kaç ölçüm?'),t('A shot gives one bit string. I can reuse the same bits for compatible Pauli terms. Set a budget for one energy estimate of your current circuit, then repeat the measurement.','Bir ölçümden bir bit dizisi gelir. Uyumlu Pauli terimlerinde aynı bitleri tekrar kullanabiliyorum. Şu anki devrenin tek enerji tahmini için bir bütçe belirle ve ölçümü tekrarla.'),
pair(block(t('Browser simulation · 2 qubits','Tarayıcı benzetimi · 2 kübit'),group('plan',plans,labels,2)+range('budget',t('Shots per estimate','Tahmin başına ölçüm'),512,8192,512,2048)+space('allocation')+flow(btn('again',t('Measure again','Tekrar ölç'),'primary'),btn('download',t('Save counts ↓','Sayımları indir ↓')))+space('measured'))+
block(t('What do the five settings mean?','Beş ölçüm ayarı ne anlama geliyor?'),eq('XX → XI, IX, XX &nbsp; · &nbsp; ZZ → ZI, IZ, ZZ','XZ → XZ &nbsp; · &nbsp; ZX → ZX &nbsp; · &nbsp; YY → YY')+
plain(t('Measure Z directly. For X apply a Hadamard first. For Y apply S† followed by a Hadamard. Each 1 on an active site contributes a minus sign. II always gives +1.','Z doğrudan ölçülür. X için önce Hadamard uygula. Y için S† ve ardından Hadamard gerekir. Etkin bir konumdaki her 1 işareti ters çevirir. II daima +1 verir.'))+
eq('Ê = c<sub>II</sub> + Σ<sub>g</sub> Σ<sub>b</sub> n<sub>g</sub>(b) v<sub>g</sub>(b) / n<sub>g</sub>','Var(Ê | n) = Σ<sub>g</sub> σ<sub>g</sub>² / n<sub>g</sub>')+
space('plantext')+detail(t('View all current bit counts','Güncel bit sayımlarını aç'),space('livecounts'))))+
block(t('Independent check · Qiskit Aer','Bağımsız kontrol · Qiskit Aer'),note(t('A separate recorded measurement. The settings stay fixed when you edit the live experiment.','Bu kayıt ayrı bir ölçüme ait. Etkileşimli deneyin ayarlarını değiştirsen de bu tablo sabit kalır.'))+
'<div class="flag">a = 0.90 &nbsp; / &nbsp; L = +3 &nbsp; / &nbsp; N = 16 &nbsp; / &nbsp; Rotosolve &nbsp; / &nbsp; 5 × 4096</div>'+space('aertable')+space('aertext'),'wide'))
const result=part(6,t('Where did the error enter?','Hata nerede oluştu?'),t('I ran three measurement plans from the same 32 starting states in each direction. These 192 saved runs use a = 0.9 and N = 16. Their settings are independent of the live circuit.','Her yönde aynı 32 başlangıçtan üç ölçüm planı denedim. Bu 192 kayıt a = 0,9 ve N = 16 için. Kayıtların ayarları yukarıdaki devreden bağımsız.'),block(t('Recorded experiment · 192 fits','Kayıtlı deney · 192 eğitim'),
flow(direction('recordDir',recordL),group('recordPlan',plans,labels,2),btn('match',t('Use this geometry above ↑','Bu geometriyi yukarıda kullan ↑')))+
note(t('2 qubits · Rotosolve · 3 sweeps · 27 training calls + 1 independent readout · 2,048 shots per call. Counts sampled from ideal probabilities.','2 kübit · Rotosolve · 3 tur · 27 eğitim çağrısı + 1 bağımsız okuma · çağrı başına 2.048 ölçüm. Sayımlar ideal olasılıklardan örneklendi.'))+pair(space('hist')+space('diagnostic'))+space('statistics')+space('interpret'),'wide')+
pair(block(t('Follow a single run','Bir denemeyi izle'),range('trial',t('Starting state','Başlangıç durumu'),1,32,1,1)+space('errorsteps')+eq('Ê − E<sub>N</sub> = (E<sub>red</sub> − E<sub>N</sub>)','+ (E<sub>*</sub> − E<sub>red</sub>) + (Ê − E<sub>*</sub>)')+space('verdict'))+
block(t('What I would change next','Bir sonraki deneyde neyi değiştirirdim?'),plain(t('If an ideal circuit reaches the reduced minimum but the grid energy is lower, I would add spatial modes. At N = 16 and L = −3, going from four to eight modes cuts the projection error by a factor of 11.9 at spin 0.9.','İdeal devre indirgenmiş minimuma ulaştığı halde ızgara enerjisi daha düşükse daha fazla mod kullanırdım. N = 16, L = −3 ve a = 0,9 için dört moddan sekize çıkınca izdüşüm hatası 11,9 kat küçüldü.'))+
plain(t('The independent readings fluctuated more than the typical training errors. I would reserve more shots for a final check with the angles fixed. One unusually low reading can hide a poorly prepared state.','Bağımsız okumalardaki dalgalanma, tipik eğitim hatasından büyük. Açıları sabitledikten sonra son kontrole daha çok ölçüm ayırırdım. Bir kez düşük enerji okumak, kötü hazırlanmış bir durumu gizleyebilir.'))+
note(t('The matrix square root and projection are classical. This small system is a benchmark. All circuits were simulated locally. The walls exclude horizon flux and Hawking emission.','Karekökü ve izdüşümü klasik bilgisayarda hesapladım. Bu küçük sistem bir karşılaştırma deneyi. Bütün devreler yerel benzetimler. Duvarlar ufuk akısını ve Hawking ışınımını bu hesabın dışında bırakıyor.')))))
const footer='<footer><div class="wrap"><div class="number" lang="en">University of Cologne / 2026</div><h2>'+t('Reproduce the calculation','Hesabı yeniden üret')+'</h2>'+
flow(link('Kerr-VQE.pdf',t('Read the paper · PDF','Makaleyi oku · PDF'),'button primary'),link(book,t('Executed notebook','Çalıştırılmış defter'),'button'),link(study+'/kerr-results',t('Tables · CSV','Tablolar · CSV'),'button'),link(study+'/paper',t('LaTeX source','LaTeX kaynağı'),'button'))+
note(t('The notebook also explores an open scattering problem, wave packets, Gaia BH3 and gamma rays. Each uses its own observable.','Defterde ayrıca açık sınırlı saçılma, dalga paketleri, Gaia BH3 ve gama ışınlarını inceliyorum. Her deney farklı bir büyüklük ölçüyor.'))+
flow(link(shell,t('← Fixed-width shell','← Sabit genişlikli kabuk')),link(cavities,t('Can a wave locate the walls? →','Bir dalga duvarların yerini gösterebilir mi? →')))+
plain(t('Remove the walls and let the black hole itself vibrate. Energy can now escape. The real and imaginary parts of each mode tell us how fast the remnant rings and how quickly it fades.','Duvarları kaldırıp kara deliğin kendisinin titreşmesini inceleyelim. Enerji artık sistemden kaçabiliyor. Her modun karmaşık frekansından titreşim ve sönüm hızlarını bulabiliriz.'))+
flow(link(ringing,t('Next · Kerr ringdown and GW250114','Sıradaki · Kerr titreşimleri ve GW250114'),'button primary'))+
flow(link(home,'← '+prev),link(study,'GitHub →'),link('#start',t('Back to top ↑','Başa dön ↑')))+
'</div></footer>'
$('story').innerHTML=nav+lead+dock+overview+geom+grid+modes+pauli+circuit+shots+result+footer

function plot(title,series,{x='',y='',xmin,xmax,ymin,ymax,labels,marker,wide=false,log=false}={}){
 const w=wide?765:466,h=wide?235:253,l=72,r=w-18,b=h-46,top=18
 const all=series.flatMap(s=>s.points)
 const tf=v=>log?Math.log10(Math.max(1e-16,v)):v
 const ys=all.map(p=>tf(p[1]))
 const lo=ymin??Math.min(...ys),hi=ymax??Math.max(...ys)
 const gap=log?0:hi===lo?.01:(hi-lo)*.085
 const min=lo-(ymin===undefined?gap:0),max=hi+gap
 const X=v=>l+(r-l)*(v-xmin)/(xmax-xmin)
 const Y=v=>b-(b-top)*(tf(v)-min)/(max-min)
 let svg='<svg class="chart" role="img" aria-label="'+title+'" viewBox="0 0 '+w+' '+h+'">'
 for(let i=0;i<5;i++){
   const Y0=b-(b-top)*i/4,z=min+(max-min)*i/4
   const label=log?num(z,1):hi>10?num(z,0):Math.max(Math.abs(min),Math.abs(max))<.003?num(z*1e6,0):num(z,3)
   svg+='<path d="M'+l+' '+Y0+'H'+r+'" stroke="#2b404e"/><text x="'+(l-9)+'" y="'+(Y0+4)+'" text-anchor="end">'+label+'</text>'
 }
 for(const v of labels||arr(5,i=>xmin+(xmax-xmin)*i/4))svg+='<text x="'+X(v)+'" y="'+(b+19)+'" text-anchor="middle">'+num(v,Number.isInteger(v)?0:2)+'</text>'
 if(marker!=null)svg+='<path d="M'+X(marker)+' '+top+'V'+b+'" stroke="'+fog+'" stroke-dasharray="3 4"/>'
 for(const s of series){
    if(!s.scatter)svg+='<polyline stroke="'+s.color+'" stroke-width="2.4" points="'+s.points.map(([i,j])=>X(i)+','+Y(j)).join(' ')+'" fill="none" stroke-linejoin="round" '+(s.dash?'stroke-dasharray="6 4"':'')+'/>'
    if(s.dots||s.scatter)for(const [i,j] of s.points){
      svg+='<circle cx="'+X(i)+'" cy="'+Y(j)+'" r="'+(marker===i?5.4:3.3)+'" stroke="'+s.color+'" stroke-width="1.8" fill="'+(s.hollow?'#10212c':s.color)+'"><title>'+s.label+' · '+num(i,2)+' → '+num(j,9)+'</title></circle>'
    }
 }
 svg+='<text x="'+((r+l)/2)+'" y="'+(h-3)+'" text-anchor="middle">'+x+'</text><text x="'+l+'" y="10">'+y+'</text></svg>'
 return '<div class="legend">'+series.filter(s=>s.label).map(s=>'<span class="'+(s.hollow?'hollow':'')+'" style="--c:'+s.color+'">'+s.label+'</span>').join('')+'</div>'+svg
}
function drawRing(){
 const can=$('ring'),c=can.getContext('2d')
 c.clearRect(0,0,1200,880);c.save();c.translate(575,430)
 let seed=127
 const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296}
 for(let i=0;i<1150;i++){
   c.fillStyle='rgba(185,212,225,'+(.03+rnd()**7*.48)+')'
   c.beginPath();c.arc(rnd()*1180-555,rnd()*840-410,rnd()*1.25+.3,0,2*Math.PI);c.fill()
 }
 const rp=1+Math.sqrt(1-a*a),unit=24,horizon=rp*unit
 const ring=(r,col,lw=1)=>{c.strokeStyle=col;c.lineWidth=lw;c.beginPath();c.arc(0,0,r,0,Math.PI*2);c.stroke()}
 const grad=c.createRadialGradient(0,0,horizon*.99,0,0,420)
 grad.addColorStop(0,'#ffd3a0');grad.addColorStop(.023,'#fd9b545c');grad.addColorStop(.15,'#ed92340e');grad.addColorStop(.75,'#297b980e');grad.addColorStop(1,'#0c182000')
 c.fillStyle=grad;c.fillRect(-430,-430,860,860)
 // Each ring is a radial site. Its intensity tracks relative probability, not a 2D density.
 const p=model.state.map(u=>u*u),max=Math.max(...p)
 for(let i=0;i<140;i++){
   const ang=i/140*Math.PI*2
   c.strokeStyle=i%5?'#46678055':'#87abbcaa'
   c.lineWidth=1.5;c.beginPath();c.moveTo(393*Math.cos(ang),393*Math.sin(ang))
   const outer=i%5?398:405;c.lineTo(outer*Math.cos(ang),outer*Math.sin(ang));c.stroke()
 }
 for(let i=0;i<N;i++){
   const r=model.r[i]*unit,bright=p[i]/max
   ring(r,'rgba(109,230,206,'+(.06+.36*bright)+')',1+.6*bright)
   ring(r,'rgba(94,198,181,'+(.06*bright)+')',model.h*unit)
 }
 for(let i=0;i<22500;i++){
   const j=Math.floor(rnd()*N),prob=p[j]/max
   const r=(model.r[j]+(rnd()-.5)*model.h)*unit
   const ang=2*Math.PI*rnd()
   const arc=(.001+.017*rnd()**3)*(.5+prob)
   const intensity=prob**1.25*(.5+.47*Math.cos(ang*3+L*r/108))*(.2+.65*rnd())
   c.beginPath();c.arc(0,0,r,ang,ang+arc)
   c.strokeStyle='rgba('+(rnd()<.15?'247,245,219':'120,243,216')+','+intensity+')'
   c.lineWidth=rnd()*2.9+.5;c.stroke()
 }
 for(let i=0;i<26;i++){
   c.beginPath()
   for(let j=0;j<=120;j++){
     const x=4+j/10,phi=i*Math.PI/13+L*a*.52*(1-4/x),r=x*unit
     c.lineTo(r*Math.cos(phi),r*Math.sin(phi))
   }
   c.strokeStyle='#b9ffff26';c.lineWidth=1.1;c.stroke()
 }
 c.beginPath();c.arc(0,0,horizon,0,Math.PI*2);c.fillStyle='#020811';c.fill()
 ring(horizon,'#ffe7c2',2.4);ring(unit*4,amber,2.4);ring(unit*16,amber,2.4)
 const avg=K.dot(model.r,p)
 c.setLineDash([6,8]);ring(avg*unit,'#d7fff1aa',1.8);c.setLineDash([])
 const call=(radius,ang,label,x,y,color)=>{
   const dx=radius*Math.cos(ang),dy=radius*Math.sin(ang)
   c.beginPath();c.moveTo(dx,dy);c.lineTo(x+(x<0?32:-32),y);c.lineTo(x,y);c.lineWidth=1.5;c.strokeStyle=color;c.stroke()
   c.beginPath();c.arc(dx,dy,5,0,Math.PI*2);c.fillStyle=color;c.fill()
   c.font='500 '+(innerWidth<720?35:25)+'px "DM Sans Variable",sans-serif';c.textAlign=x<0?'right':'left'
   const len=c.measureText(label).width+18;x=Math.sign(x)*Math.min(Math.abs(x),(x<0?552:604)-len)
   c.fillStyle='#0a141eef';c.fillRect(x<0?x-len-3:x+3,y-20,len,40)
   c.fillStyle=color;c.fillText(label,x+(x<0?-12:12),y+8)
 }
 call(16*unit,-.67,'16 M',383,-285,amber)
 call(4*unit,2.53,'4 M',-322,175,amber)
 call(horizon,-2.36,'r₊ = '+num(rp,3),-295,-212,'#ffe3bd')
 call(avg*unit,.68,'⟨r⟩ = '+num(avg,2),357,226,mint)
 c.restore()
 const cap=t('Brighter rings mark more probable radii. The angular texture is illustrative.','Parlak halkalar daha olası yarıçapları gösterir. Açısal desen temsilidir.')
 $('ringcap').innerHTML='<span>'+t('FIG. 01','ŞEK. 01')+'</span> '+cap
 can.setAttribute('aria-label',cap+' ⟨r⟩ = '+num(avg,4))
}
function classical(){
 const r=+$('rad').value,p=+$('pr').value,g=K.metric(r,a,L),root=Math.sqrt(g.V+g.B*p*p)
 $('radVal').textContent=num(r,1);$('prVal').textContent=num(p,2)
 $('classical').innerHTML=line('Δ &nbsp; / &nbsp; A',num(g.D,3)+' &nbsp; / &nbsp; '+num(g.A,3))+line('ω<sub>d</sub>L',signed(g.w*L,8))+line('√(V + Bpᵣ²)',num(root,8))+badge(t('Classical point · Hₜ','Klasik nokta · Hₜ'),num(root+g.w*L,8),'highlight')
}
function heat(){
 const M=model[kind],name=kind==='H'?'Hₙ':kind==='K'?'K':'√K',q=$('heat'),c=q.getContext('2d')
 const mx=Math.max(...M.flat().map(Math.abs)),u=640/N
 const [i,j]=cell
 c.fillStyle='#0b1621';c.fillRect(0,0,640,640)
 for(let x=0;x<N;x++)for(let y=0;y<N;y++){
   const v=M[x][y]
   c.fillStyle='rgba('+(v>=0?'255,184,105':'105,178,255')+','+(.035+.96*(Math.abs(v)/mx)**.42)+')'
   c.fillRect(y*u+1,x*u+1,u-2,u-2)
 }
 c.strokeStyle='#fff';c.lineWidth=3;c.strokeRect(j*u+1.5,i*u+1.5,u-3,u-3)
 const msg=name+' ['+(i+1)+', '+(j+1)+'] = '+num(M[i][j],9)
 $('element').innerHTML=msg;q.setAttribute('aria-label',msg)
}
function profiles(){
 const ref=mode===4?model.red:K.project(model.H,mode)
 const spectrum=u=>[[4,0],...model.r.map((r,j)=>[r,u[j]**2]),[16,0]]
 $('profile').innerHTML=plot(t('Ground-state probability','Temel durum olasılığı'),[
 {points:spectrum(model.state),color:mint,label:t('Grid','Izgara')+' · '+N},
 {points:spectrum(ref.state),color:amber,dash:true,dots:N<=16,label:'m = '+mode}],{xmin:4,xmax:16,ymin:0,x:'r / M',y:'|ψⱼ|²'})
 $('profinfo').innerHTML=line('E<sub>N</sub>',num(model.grid,9))+line('E<sub>m</sub>',num(ref.E,9))+line('E<sub>m</sub> − E<sub>N</sub>',mode===N?'≈ 0':sci(ref.E-model.grid,4))
 const gaps=[1,2,4,8].map(x=>Math.max(0,K.project(model.H,x).E-model.grid))
 $('modegap').innerHTML='<h4>'+t('Projection error','İzdüşüm hatası')+'</h4>'+gaps.map((v,i)=>bar('m = '+2**i,v/gaps[0],N===2**i?'≈ 0':sci(v,2),2**i===mode?amber:mint)).join('')
}
function bar(label,f,value,color){
 return '<div class="bar"><span>'+label+'</span><div><i style="width:'+Math.min(100,f*100)+'%;background:'+color+'"></i></div><b>'+value+'</b></div>'
}
function spinPlot(){
 const series=[]
 for(const dir of [3,-3]){
   const rows=runs.scan.filter(r=>r.L===dir&&r.method==='Rotosolve'&&2**r.q===N)
   const color=dir===3?mint:amber
   const momentum=dir===3?'L = +3':'L = −3'
   series.push({color,points:rows.map(r=>[r.spin,r.grid]),label:t('Grid','Izgara')+' · '+momentum})
   series.push({color,points:rows.map(r=>[r.spin,r.vqe]),scatter:true,hollow:true,label:'VQE · '+momentum})
 }
 $('spinplot').innerHTML=plot(t('Energy against spin','Spine göre enerji'),series,{labels:spins,xmin:0,xmax:.99,x:'a',y:'E',marker:a,wide:window.innerWidth>680})
 const diff=K.box(N,a,3).grid-K.box(N,a,-3).grid
 $('spinsummary').innerHTML=line('E<sub>N</sub>(+3) − E<sub>N</sub>(−3)',num(diff,8))
}
function trace(){
 const p=selected,A=model.red.A,s=K.ops[p]
 $('products').innerHTML=Object.entries(model.coeff).map(([id,c])=>'<button data-v="'+id+'" aria-pressed="'+(p===id)+'" class="'+(Math.abs(c)<1e-13?'dim':'')+'">'+id+'<small>'+num(Math.abs(c)<1e-13?0:c,5)+'</small></button>').join('')
 const terms=s.map((e,i)=>(e.real||-e.imag)*A[i][e.j])
 const imaginary=s[0].imag!==0
 $('trace').innerHTML=eq('P = '+p[0]+' ⊗ '+p[1]+' &nbsp; · &nbsp; c<sub>'+p+'</sub> = Tr(P†H<sub>red</sub>)/4',
  terms.map((v,i)=>(i===2?'<br>':'')+signed(v,7)+(imaginary?'i':'')).join(' '),
  '<strong>Σ / 4 = '+num(Math.abs(model.coeff[p])<1e-13?0:model.coeff[p],9)+'</strong>')+
  note(t('The four addends are the diagonal of P†H, rounded for display.','Dört terim P†H matrisinin köşegeninden alındı. Ekrandaki değerler yuvarlandı.'))
 const labels=['00','01','10','11']
 $('smallmatrix').innerHTML=table(['',...labels],A.map((row,i)=>[labels[i],...row.map((v,j)=>s[i].j===j?'<mark>'+num(v,5)+'</mark>':num(v,5))]))
 const error=Math.max(...A.flatMap((row,i)=>row.map((v,j)=>Math.abs(v-sum(Object.entries(model.coeff).map(([id,c])=>{let e=K.ops[id][i];return j===e.j?c*e.real:0}))))))
 $('recheck').innerHTML=line(t('Nonzero terms','Sıfırdan farklı terim'),Object.values(model.coeff).filter(x=>Math.abs(x)>1e-13).length+' / 16')+line('max |H<sub>red</sub> − Σ c<sub>P</sub>P|',sci(error))
}

let batch
function measurements(){
 const v=K.state(theta),budget=+$('budget').value,actual=K.energy(model.red.A,v)
 batch=K.sample(model.coeff,v,plan,budget,seed)
 $('budgetVal').textContent=budget
 $('allocation').innerHTML=batch.gs.map(g=>bar(g.name,g.n/budget,g.n,mint)).join('')+line(t('Pilot + fresh','Ön + yeni'),batch.pilot+' + '+(budget-batch.pilot)+' = '+budget)
 $('measured').innerHTML=line(t('True expectation','Tam beklenti'),num(actual,8))+line(t('Sampled energy','Örneklenen enerji'),num(batch.E,8))+line(t('Readout error','Okuma hatası'),signed(batch.E-actual,8))+line(t('Predicted standard deviation','Beklenen standart sapma'),num(batch.sd,7))+note(t('Seed ','Tohum ')+seed+' · '+t('Fresh counts use ideal probabilities.','Yeni sayımlar ideal olasılıklardan üretiliyor.'))
 $('livecounts').innerHTML=table(['','00','01','10','11','ΔE'],batch.gs.map(g=>[g.name,...g.c,num(g.term,6)]))
 $('plantext').innerHTML=plain([t('Split the shots as evenly as possible across all five groups.','Ölçümleri beş gruba olabildiğince eşit dağıtıyorum.'),t('Weight each group by its largest possible outcome minus its smallest. This plan needs no preliminary estimates.','Her grubu, olası en büyük ve en küçük çıktısının farkıyla ağırlıklandırıyorum. Bu yöntem ön ölçüm gerektirmiyor.'),t('Use 24 pilot shots per group. Estimate its spread with p̃ = (nᵦ + ½)/26. Allocate the remaining shots in proportion to these standard deviations. Only fresh counts enter the energy.','Her grup için 24 ön ölçüm yapıyorum. p̃ = (nᵦ + ½)/26 ile standart sapmaları kestirip kalan ölçümleri bunlarla orantılı dağıtıyorum. Enerjiye yalnızca yeni sayımlar giriyor.')][plans.indexOf(plan)])
}
const fit=()=>runs.scan.find(r=>r.L===L&&2**r.q===N&&r.method===optimizer&&r.spin===a)
function recorded(){
 const row=fit()
 $('optnum').innerHTML=line('N = '+N+' · a = '+num(a,2)+' · L = '+L,row.calls+' '+t('calls','çağrı'))+line('E<sub>VQE</sub>',num(row.vqe,10))+line('|E<sub>VQE</sub> − E<sub>red</sub>|',sci(Math.abs(row.optimization_gap)))+note('θ = ('+[row.t0,row.t1,row.t2].map(x=>num(x,6)).join(' · ')+')')
}
function current(){
 const v=K.state(theta),e=K.energy(model.red.A,v),gap=e-model.red.E
 theta.forEach((v,i)=>{$('angle'+i+'Val').textContent=num(v,5);$('angle'+i).value=v})
 $('liveenergy').innerHTML=line('E(θ)',num(e,10))+line('E(θ) − E<sub>red</sub>',sci(Math.abs(gap)))+line('|⟨ψ<sub>red</sub>|ψ(θ)⟩|²',num(K.dot(model.red.amps,v)**2,9))
 $('expectations').innerHTML=table(['P','cP','⟨P⟩','cP ⟨P⟩'],Object.entries(model.coeff).filter(([p,c])=>Math.abs(c)>1e-14).map(([p,c])=>{let ex=K.expectation(p,v);return [p,num(c,6),num(ex,6),num(c*ex,7)]}))
 $('metrics').innerHTML=badge(t('Full grid','Tam ızgara')+' · N = '+N,num(model.grid,8))+badge(t('Four modes','Dört mod')+' · E<sub>red</sub>',num(model.red.E,8))+badge(t('Your circuit','Devren')+' · E(θ)',num(e,8),'highlight')+badge(t('Projection error','İzdüşüm hatası'),sci(model.red.E-model.grid,3))
 $('iteration').value=step;$('iterationVal').textContent=step+' / 36'
 $('trainingplot').innerHTML=plot(t('Error by update','Adım başına hata'),[{color:mint,dots:true,label:t('Exact energy error','Tam enerji hatası'),points:steps.map((s,i)=>[i,Math.max(1e-15,s.E-model.red.E)])}],{xmin:0,xmax:36,marker:step,x:t('Angle update','Açı adımı'),y:'log₁₀ ΔE',log:true,ymin:-15,ymax:1})
 $('stepinfo').innerHTML=line(t('Training calls','Eğitim çağrıları'),3*step)+note((step?t('Last update','Son güncelleme')+' θ'+steps[step].j+' · ':'')+t('The chart stops at 10⁻¹⁵. Dragging an angle starts a new trace.','Grafik 10⁻¹⁵ değerinde kesilir. Açıyı değiştirince yeni bir eğri başlar.'))
 measurements()
}
function replay(i){step=i;theta=steps[i].t.slice();current()}
function restart(t,i=0){steps=K.optimize(model.red.A,t);replay(i)}
function results(){
 const set=runs.trials.filter(r=>r.L===recordL&&r.plan===recordPlan)
 const rows=runs.summary.filter(s=>s.L===recordL)
 const r=set[trial],x=K.box(16,.9,recordL)
 $('hist').innerHTML=plot(t('Training errors for 32 starts','32 başlangıç için eğitim hataları'),plans.map((p,i)=>({color:[mint,amber,iris][i],label:labels[i],points:runs.trials.filter(r=>r.L===recordL&&r.plan===p).map(r=>[r.start+1,r.training*1e6]),dots:true,scatter:true})),{xmin:1,xmax:32,labels:[1,8,16,24,32],ymin:0,x:t('Starting state','Başlangıç durumu'),y:'ΔE × 10⁶',marker:trial+1})
 const chosen=rows.find(s=>s.method===recordPlan)
 $('diagnostic').innerHTML='<h3>'+t('Median training error','Ortanca eğitim hatası')+'</h3>'+rows.map((s,i)=>bar(labels[i],s.median/Math.max(...rows.map(s=>s.median)),sci(s.median,2),[mint,amber,iris][i])).join('')+note(t('Each dot is the exact energy of a trained state above the four-mode minimum. Select a starting state below to track one run.','Her nokta, eğitilmiş durumun tam enerjisiyle dört modlu minimum arasındaki farkı gösterir. Bir eğitimi izlemek için aşağıdan başlangıç durumunu seç.'))
 $('statistics').innerHTML=table([t('Plan','Plan'),t('Median ΔE','Ortanca ΔE'),t('Readout RMSE','Okuma RMSE'),t('Ratio to adaptive','Uyarlamalıya oran'),t('95% interval','%95 aralık')],rows.map((s,i)=>[s===chosen?'<mark>'+labels[i]+'</mark>':labels[i],sci(s.median,3),sci(s.rmse,3),num(s.ratio,2),i===2?'—':num(s.lo,2)+' – '+num(s.hi,2)]))
 $('interpret').innerHTML=plain(recordL===3?t('At L = +3 the equal plan has 3.52 times the median training error of the adaptive plan. The interval stays above one.','L = +3 yönünde eşit planın ortanca eğitim hatası uyarlamalının 3,52 katı. Aralık birin üzerinde kalıyor.'):t('At L = −3 the range plan has the lowest sample median. Its ratio to adaptive spans one, so the data cannot reliably rank these two plans.','L = −3 yönünde örnek ortancası en düşük plan aralık yöntemi. Uyarlamalıya oranının belirsizlik aralığı biri içeriyor. İki planı güvenle sıralayamıyorum.'))+note(t('Intervals use 10,000 paired bootstrap resamples of the 32 starts. Each interval describes one comparison. Readout RMSE measures the difference between an independent estimate and the true expectation of the trained state.','Aralıklar, 32 başlangıcın birlikte 10.000 kez yeniden örneklendiği bootstrap hesabından geliyor. Her aralık tek karşılaştırmaya ait. Okuma RMSE değeri, bağımsız tahmin ile eğitilen durumun tam beklentisi arasındaki farkın kareli ortalamasının karekökü.'))
 $('trialVal').textContent=trial+1+' / 32'
 $('errorsteps').innerHTML=line('L = '+recordL,labels[plans.indexOf(recordPlan)])+line('E<sub>N</sub>',num(x.grid,9))+line('E<sub>red</sub>',num(r.ref,9))+line('E<sub>*</sub>',num(r.exact,9))+line('Ê',num(r.estimate,9))+'<hr>'+line(t('Projection','İzdüşüm'),signed(r.ref-x.grid,8))+line(t('Training','Eğitim'),signed(r.training,8))+line(t('Readout','Okuma'),signed(r.readout,8))+line(t('Total','Toplam'),signed(r.estimate-x.grid,8))
 $('verdict').innerHTML=note(r.estimate<r.ref?t('The estimate fell below the variational bound. The exact trained energy still obeys it.','Tahmin varyasyon sınırının altına düştü. Eğitilen durumun tam enerjisi yine de sınırı sağlıyor.'):t('The first two differences are nonnegative. Only the readout can move in either direction.','İlk iki fark negatif olamaz. Yalnızca okuma her iki yönde de oynar.'))
}
function sync(){
 const url=new URL(location.href)
 for(const [k,v] of Object.entries({a,L,N}))url.searchParams.set(k,v)
 try{history.replaceState(null,'',url)}catch{}
 const langUrl=new URL(tr?'index.html':'tr.html',url)
 langUrl.search=url.search;langUrl.hash=url.hash;$('language').href=langUrl
}
function refresh(){
 model=K.box(N,a,L);cell=cell.map(x=>Math.min(x,N-1))
 $('spin').value=spins.indexOf(a);$('spinVal').textContent=num(a,2);$('spin').setAttribute('aria-valuetext',num(a,2))
 $('size').value=N;on('direction',L)
 $('gridmeta').innerHTML=line(t('Sites / grid qubits','Konum / ızgara kübiti'),N+' / '+Math.log2(N))+line('h',num(model.h,6))
 drawRing();classical();heat();profiles();spinPlot();trace();recorded();restart([0,0,0],36);sync()
}
$('spin').oninput=e=>{a=spins[e.target.value];refresh()}
$('size').onchange=e=>{N=+e.target.value;refresh()}
choose('direction',v=>{L=+v;refresh()})
$('reset').setAttribute('aria-label',t('Reset experiment','Deneyi sıfırla'))
$('reset').onclick=()=>{
 a=.9;L=3;N=16;mode=4;selected='IZ';kind='H';cell=[0,0];seed=400;step=36;optimizer='Rotosolve';plan=recordPlan='adaptive';recordL=3;trial=0
 $('rad').value=6;$('pr').value=.2;$('budget').value=2048;$('trial').value=1
 for(const [k,v] of Object.entries({modeswitch:4,which:kind,plan,optimizer,recordPlan,recordDir:3}))on(k,v)
 refresh();results()
}
$('rad').oninput=$('pr').oninput=classical
choose('which',v=>{kind=v;heat()})
$('heat').onclick=e=>{const b=e.currentTarget.getBoundingClientRect();cell=[(e.clientY-b.top)/b.height,(e.clientX-b.left)/b.width].map(f=>Math.min(N-1,Math.max(0,Math.floor(f*N))));heat()}
$('heat').onkeydown=e=>{const d={ArrowLeft:[0,-1],ArrowRight:[0,1],ArrowDown:[1,0],ArrowUp:[-1,0]}[e.key];if(d){e.preventDefault();cell=cell.map((x,i)=>Math.min(N-1,Math.max(0,x+d[i])));heat()}}
choose('modeswitch',v=>{mode=+v;profiles()})
choose('products',v=>{selected=v;trace();$('products').querySelector('[aria-pressed=true]').focus({preventScroll:true})})
for(let i=0;i<3;i++)$('angle'+i).oninput=e=>{theta[i]=+e.target.value;restart(theta)}
$('zero').onclick=()=>restart([0,0,0])
$('solve').onclick=()=>restart(theta,36)
$('iteration').oninput=e=>replay(+e.target.value)
choose('optimizer',v=>{optimizer=v;recorded()})
$('usefit').onclick=()=>{const r=fit();restart([r.t0,r.t1,r.t2])}
choose('plan',v=>{plan=v;measurements()})
$('budget').oninput=measurements
$('again').onclick=()=>{seed++;measurements()}
$('download').onclick=()=>{
 const header='spin,L,N,theta0,theta1,theta2,plan,seed,pilot,basis,n00,n01,n10,n11,term,identity,energy'
 const csv=[header,...batch.gs.map(g=>[a,L,N,...theta,plan,seed,batch.pilot,g.name,...g.c,g.term,model.coeff.II,batch.E].join(','))].join('\n')
 const el=document.createElement('a');el.download='kerr-counts-'+seed+'.csv';el.href=URL.createObjectURL(new Blob([csv],{type:'text/csv'}));el.click();setTimeout(()=>URL.revokeObjectURL(el.href),5000)
}
choose('recordDir',v=>{recordL=+v;results()})
choose('recordPlan',v=>{recordPlan=v;results()})
$('trial').oninput=e=>{trial=+e.target.value-1;results()}
$('match').onclick=()=>{a=.9;N=16;L=recordL;refresh();location.hash='circuit'}
$('aertable').innerHTML=table([t('Basis','Baz'),'00','01','10','11',t('Contribution','Katkı')],runs.aer.map(g=>[g.basis,g.n00,g.n01,g.n10,g.n11,signed(g.term,8)]))
const saved=K.box(16,.9,3)
$('aertext').innerHTML=line('Aer · 20 480',num(saved.coeff.II+sum(runs.aer.map(g=>g.term)),8))+line(t('Exact expectation','Tam beklenti'),num(saved.red.E,8))+note(t('The seed was 400. The expected standard deviation is 0.000479. This sample lies about 1.94 standard deviations above the exact energy.','Tohum 400. Beklenen standart sapma 0,000479. Bu örnek tam enerjinin yaklaşık 1,94 standart sapma üstünde.'))
function track(){
 const h=$('dock').offsetHeight,top=scrollY,limit=document.documentElement.scrollHeight-innerHeight
 document.documentElement.style.setProperty('--dock',h+'px')
 $('progress').style.width=(limit>0?Math.min(100,top/limit*100):0)+'%'
 const idx=ids.findLastIndex(id=>$(id).getBoundingClientRect().top<=h+85)
 document.querySelectorAll('.index a').forEach((el,i)=>{
   if(i===idx&&!el.hasAttribute('aria-current')){
     el.setAttribute('aria-current','location')
     const nav=el.parentElement
     if(nav.scrollWidth>nav.clientWidth)nav.scrollLeft=el.offsetLeft-nav.offsetLeft-(nav.clientWidth-el.offsetWidth)/2
   }else if(i!==idx)el.removeAttribute('aria-current')
 })
}
window.addEventListener('hashchange',sync)
window.addEventListener('scroll',track,{passive:true})
window.addEventListener('resize',()=>{track();spinPlot()})
refresh();results();track()
document.fonts.ready.then(()=>{drawRing();track();const el=$(location.hash.slice(1));if(el&&ids.includes(el.id))el.scrollIntoView({behavior:'instant'})})

