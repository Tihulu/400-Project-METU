/* Spherical cavities · Interactive guide. All model calculations run on the visitor's device. */
(() => {
'use strict';
const data=globalThis.CAVITY_DATA;
const repo='https://github.com/Tihulu/400-Project-METU';
const study=repo+'/tree/main/2026/';
const $=s=>document.querySelector(s), $$=s=>[...document.querySelectorAll(s)];
const param=new URLSearchParams(location.search);
const tr=param.get('lang')==='tr';
const filename=tr?'tr.html':'index.html';
const home='../../'+filename+'#studies', shell='../../lab/'+filename+'#geometry';
const L=(en,turkish)=>tr?turkish:en;
const nfmt=(x,n=4)=>Number(x).toFixed(n).replace('.',tr?',':'.');
const sci=(v,d=2)=>Number(v).toExponential(d).replace('.',tr?',':'.').replace(/e([+-]?\d+)$/,(_,e)=>' × 10<sup>'+Number(e)+'</sup>');
const pct=(x,d=1)=>x.toLocaleString(tr?'tr-TR':'en-US',{style:'percent',minimumFractionDigits:d,maximumFractionDigits:d});
const int=x=>x.toLocaleString(tr?'tr-TR':'en-US');
const path=(d)=>`<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="${d}"/></svg>`;
const up=path('M6 18 18 6M6 6h12v12'),next=path('M4 12h16m-7-7 7 7-7 7'),down=path('M12 4v16m-7-7 7 7 7-7');
const book=path('M5 3h10l4 4v14H5z M14 3v5h5 M9 12h6 M9 16h6');
const pause=path('M8 5v14M16 5v14'),play=path('M7 4v16l12-8z');
const chapters=[
 ['walls',L('Waves','Dalgalar')],['hamiltonian',L('Hamiltonian','Hamiltonyen')],
 ['scan',L('Position','Konum')],['geometry',L('Geometry','Geometri')],
 ['qubits',L('Qubits','Kübitler')],['readout',L('Readout','Ölçüm')]];
const def={d:.2,w:4,p:1,mode:2,ell:0,term:'all',sweep:'proper',scanD:.008424099179927536,
 pair:1,view:'chi',sigma:.0003,width:false,method:'SSVQE',q:8,
 source:'P1_chi',shots:4096,noise:'ideal',basis:'ZZ',ab:false,potential:false};
const st={...def};
for(const [name,v] of Object.entries(def)){
  if(!param.has(name))continue;
  const val=param.get(name);
  if(['d','scanD'].includes(name)){
    const lo=name==='d'?1e-4:1e-7,hi=name==='d'?3:50;
    if(+val>=lo && +val<=hi)st[name]=+val;
  } else if(typeof v==='boolean')st[name]=val==='true';
  else {
    const choices={mode:[1,2,3,4],ell:[0,1],term:['all','II','IZ','ZI','ZZ','IX','XX','YY','sum'],sweep:['proper','optical','unit'],
      pair:[1,2],view:['chi','q4'],sigma:[.0001,.0003,.001],method:['SSVQE','VQE','VQD'],q:[4,5,6,7,8,9,10,11,12],
      source:['AB','P1_chi','P1_q4','P2_chi','P2_q4'],shots:[256,1024,4096,16384],noise:['ideal','flip','fixed'],basis:['ZZ','XX','XZ','ZX','YY'],
      w:[1,2,4,8],p:[1,1/1.01,0]};
    const opt=choices[name]?.find(x=>String(x)===val);
    if(opt!==undefined)st[name]=opt;
  }
}
function urlFor(t=tr) {
  const u=new URL(location.href);
  u.search='';
  if(t) u.searchParams.set('lang','tr');
  for(const [k,v] of Object.entries(st))if(v!==def[k])u.searchParams.set(k,String(v));
  return u.href;
}
function sync() {
  $('#locale').href=urlFor(!tr);
  if(location.protocol!=='file:')try{history.replaceState(null,'',urlFor())}catch{}
  for(const b of $$('[data-key]'))b.setAttribute('aria-pressed',String(String(st[b.dataset.key])===b.dataset.value));
}
const buttons=(key,list,label)=>`<div role="group" aria-label="${label}" class="seg">${list.map(v=>{const [k,name]=Array.isArray(v)?v:[v,v];return `<button type="button" data-key="${key}" data-value="${k}">${name}</button>`}).join('')}</div>`;
const modes=()=>buttons('mode',[1,2,3,4].map(n=>[n,'n = '+n]),L('Radial mode','Radyal mod'));
const note=(title,body)=>`<details><summary>${title}<span aria-hidden="true">+</span></summary><div class="detail">${body}</div></details>`;
const intro=(i,tag,title,copy)=>`<section class="chapter" id="${chapters[i-1][0]}"><div class="wrap"><div class="head"><div class="eyebrow"><span>0${i}</span>${tag}</div><h2>${title}</h2><p>${copy}</p></div>`;
const close=(i)=>`<div class="trail"><a href="#${i<6?chapters[i][0]:'findings'}">${L('Next','Sıradaki')} &nbsp; / &nbsp; ${i<6?chapters[i][1]:L('What we learned','Sonuçlar')} ${next}</a></div></div></section>`;
const field=(title,inner)=>`<div class="field"><div class="label">${title}</div>${inner}</div>`;
const out=(name,value)=>`<div class="metric"><span>${name}</span><b>${value}</b></div>`;
const legend=(color,name)=>`<span class="legend"><i style="background:${color}"></i>${name}</span>`;
const ink='#174a6d',teal='#087d82',orange='#c35b25',violet='#745aab';
const xfile='PHYS400-2026'+(tr?'.tr':'')+'.ipynb';
const paper='Matched-Cavities.pdf';
document.documentElement.lang=tr?'tr':'en';
document.title=L('Waves in curved space','Eğri uzayda dalgalar')+' · University of Cologne';
$('#app').innerHTML=`
<a class="skip" href="#walls">${L('Skip to experiments','Deneylere geç')}</a>
<header><div class="wrap top">
 <a href="${home}" class="brand"><svg viewBox="0 0 42 42" fill="none" aria-hidden="true"><circle cx="21" cy="21" r="15" stroke="#88dfe5" stroke-width="1.6"/><ellipse cx="21" cy="21" rx="21" ry="7" stroke="#88dfe5" transform="rotate(-35 21 21)"/><circle cx="21" cy="21" r="6.8" stroke="#ffba7d" stroke-width="2"/><circle cx="31" cy="10" r="2.5" fill="#fff"/></svg>${L('All studies','Tüm çalışmalar')}</a>
 <nav id="nav" aria-label="${L('Chapters','Bölümler')}">${chapters.map(([id,n],i)=>`<a href="#${id}"><small>0${i+1}</small>${n}</a>`).join('')}</nav>
 <div class="opts"><a id="locale" lang="${tr?'en':'tr'}" href="?lang=${tr?'en':'tr'}">${tr?'English':'Türkçe'}</a>
 <a href="${study}" class="github" target="_blank" rel="noopener">GitHub ${up}</a>
 <button id="menu" aria-label="${L('Menu','Menü')}" aria-expanded="false" aria-controls="nav">${path('M3 6h18M3 12h18M3 18h18')}</button></div>
 </div><div id="progress"></div></header>
<main id="top">
<div class="hero"><canvas id="stars" aria-hidden="true"></canvas><div class="wrap split">
 <div class="pitch">
  <div class="eyebrow"><i></i>${L('A field between mirrors','İki ayna arasındaki alan')} &nbsp; / &nbsp; 2026</div>
  <h1>${L('Waves in<br><em>curved space</em>','Eğri uzayda<br><em>dalgalar</em>')}</h1>
  <p>${L('In the shell experiment we chose the walls and calculated a particle’s energy. Now two spherical mirrors trap a massless field. Can we work backwards from the wave frequencies to locate the mirrors and identify the geometry?','Kabuk deneyinde duvarların yerini seçip bir parçacığın enerjisini hesapladık. Şimdi iki küresel ayna arasına kütlesiz bir alan hapsedelim. Dalganın frekanslarından yola çıkarak aynaların yerini ve aralarındaki uzayın geometrisini bulabilir miyiz?')}</p>
  <div class="actions"><a class="action" href="#walls">${L('Start the experiment','Deneye başla')} ${down}</a><a href="${paper}" class="paper" target="_blank" rel="noopener">${book} ${L('Read the paper','Makaleyi oku')}</a></div>
  <div class="by">Çağıl Benibol <span>·</span> University of Cologne</div>
 </div>
 <div class="instrument">
  <div class="scene"><canvas id="orb" role="img" aria-label="${L('Schematic of a standing radial wave between two spherical walls','İki küresel duvar arasındaki radyal duran dalganın şeması')}"></canvas></div>
  <div class="sceneUI"><div class="read"><span id="modeTitle"></span><strong id="freq"></strong></div>
   <div class="dial"><button id="pause" aria-label="${L('Pause','Duraklat')}">${pause}</button>${modes()}</div>
   <div class="oscillo"><canvas id="scope" aria-hidden="true"></canvas></div>
  </div>
 </div>
</div></div>
${intro(1,L('The cavity','Küresel boşluk'),L('Move a mirror. Watch the wave.','Aynayı kaydır, dalgayı izle.'),L('A standing wave oscillates while its zeros stay in place. The field must vanish at both mirrors. Select a mode n, count the zeros between the mirrors, then move the inner wall and watch the frequency k change.','Duran dalga zamanla titreşir, düğüm noktaları yerinde kalır. İki aynada da genlik sıfır olmalı. Bir n modu seç, aynaların arasında genliğin kaç kez sıfır olduğunu say. Ardından iç duvarı kaydırıp k frekansının değişimini izle.'))}
 <div class="workbench">
  <div class="controls">
   ${field(L('Exterior geometry','Dış geometri'),buttons('p',[[1,'Schwarzschild'],[1/1.01,'DS'],[0,'A = 1']],L('Exterior','Dış bölge')))}
   <div class="field"><label class="label" for="radius">${L('Inner radius','İç yarıçap')} <output id="rin"></output></label><input id="radius" type="range" min="-4" max="0.47712125472" step="any"><div class="scale"><span>2.0001 M</span><span>5 M</span></div></div>
   ${field(L('Proper width','Öz genişlik')+' &nbsp; L/M',buttons('w',[1,2,4,8],'L/M'))}
   ${field(L('Angular sector','Açısal sektör'),buttons('ell',[[0,L('Radial','Radyal')+' ℓ = 0'],[1,L('Dipole','Dipol')+' ℓ = 1']],L('Angular sector','Açısal sektör')))}
   <button class="reset" id="resetWall">↺ &nbsp; ${L('Reset this cavity','Bu boşluğu sıfırla')}</button>
  </div>
  <div class="display">
   <div class="displayHead"><h3>${L('Standing wave','Duran dalga')}</h3>${modes()}</div>
   <div class="legends">${legend(teal,L('Radial profile u','Radyal profil u'))}<button class="tick" id="pot" data-key="potential" data-value="true">${L('Show potential','Potansiyeli göster')}</button></div>
   <div class="plot" id="waveChart"></div>
   <div class="metrics" id="wallStats" aria-live="polite"></div>
   <p class="caption" id="waveNote"></p>
  </div>
 </div>
 <p class="provenance">${L('The wave and the matrix in steps 1–2 update in your browser. Steps 3–6 explore the saved notebook results. All measurements are simulated.','İlk iki adımda dalga ve matris tarayıcıda hesaplanır. 3–6. adımlarda notebook’ta kaydedilen sonuçları inceliyoruz. Tüm ölçümler simülasyondur.')}</p>
 ${note(L('Calculate the ratios for these mirrors','Bu aynalar için oranları hesapla'),'<div id="liveRatios"></div>')}
 ${note(L('What do the two lengths mean?','İki farklı uzunluk ne anlama geliyor?'),L('<p>We use units with G = c = ℏ = 1. We express lengths in units of the gravitational scale M. The radius is x = R/M. The two time and distance factors are A = 1 − 2p/x and B = 1 − 2/x. Schwarzschild uses p = 1, the Damour–Solodukhin (DS) exterior uses p = 1/1.01, and p = 0 sets all stationary clocks to the same rate.</p>','<p>G = c = ℏ = 1 birimlerini kullanıyoruz. Uzunlukları M kütle ölçeği cinsinden yazıyoruz. Yarıçap x = R/M. Zaman ve mesafe çarpanları A = 1 − 2p/x ve B = 1 − 2/x. Schwarzschild için p = 1, Damour–Solodukhin (DS) dış bölgesi için p = 1/1,01. p = 0 iken tüm sabit saatler aynı hızda çalışır.</p>')+
  '<p class="math">w = L/M = ∫ dx/√B &nbsp; &nbsp; X = ∫ dx/√(AB)</p>'+
  L('<p>Integrate between the walls. A radial ruler measures the proper width w. A clock at infinity times a light ray crossing the cavity in X units of M. Changing A alters the travel time even if w stays fixed. The illustration uses optical distance and arbitrary amplitude. Its playback speed is schematic.</p>','<p>İntegraller iki duvar arasındadır. Cetvel öz genişliği (w) ölçer. Sonsuzdaki saate göre bir ışık ışını boşluğu M biriminde X sürede geçer. Öz genişlik aynı kalsa bile A değişince geçiş süresi değişir. Şema optik uzaklığı kullanır. Genlik ölçeği ve oynatma hızı temsilîdir.</p>'))}
${close(1)}
${intro(2,L('From the field to qubits','Alandan kübitlere'),L('How a wave becomes a matrix','Bir dalga nasıl matrise dönüşür?'),L('Start with a massless scalar field. The mirrors fix its value at both ends. The same equation now tells us which frequencies fit between them.','Kütlesiz bir skaler alanla başlıyoruz. Aynalar alanın iki uçtaki değerini belirliyor. Dalga denklemini çözünce hangi frekansların sığdığını buluyoruz.'))}
 <div class="derivation">
  <div><small>01 &nbsp; ${L('Separate','Değişkenleri ayır')}</small><div class="math">Φ = e<sup>−iωt</sup> Y<sub>ℓm</sub> u(R)/R</div><p>${L('Separate the time, angular and radial parts of □Φ = 0. Only the radial shape u remains unknown.','□Φ = 0 denkleminde zamanı, açıyı ve yarıçapı ayır. Geriye radyal biçim u kalır.')}</p></div>
  <div><small>02 &nbsp; ${L('Change coordinates','Koordinatı değiştir')}</small><div class="math">dξ = dx / √(AB)</div><p>${L('Use the optical coordinate ξ. Its endpoints are 0 and X. Each boundary forces u to zero.','Optik koordinat ξ kullan. Uçlar 0 ve X olur. Her iki sınırda u sıfırdır.')}</p></div>
  <div><small>03 &nbsp; ${L('Solve','Çöz')}</small><div class="math">(−d²/dξ² + U<sub>ℓ</sub>) u = k²u</div><p>${L('Diagonalize the Hamiltonian H. The positive square root of each eigenvalue gives k = Mω.','Hamiltonyen H’yi köşegenleştir. Her özdeğerin pozitif karekökü k = Mω verir.')}</p></div>
 </div>
 <div class="card"><div class="displayHead"><h3>${L('Four positions, two qubits','Dört konum, iki kübit')}</h3><span class="tag" id="matStatus"></span></div>
 <p class="caption">${L('Label four interior points from left to right with 00, 01, 10 and 11. Each two-letter Pauli term acts on those two bits. Try XX, then YY, then their sum. What happens to the corners?','Dört iç noktayı soldan sağa 00, 01, 10 ve 11 olarak etiketle. İki harfli Pauli teriminin her harfi bir kübite etki eder. Sırayla XX, YY ve toplamlarını seç. Köşelere ne oluyor?')}</p>
 <div class="matrixrow"><div><div id="matrix"></div><div class="caption center" id="matrixLabel"></div></div>
 <div><div class="termKeys">${buttons('term',[['all',L('Full H','Tam H')],'II','IZ','ZI','ZZ','IX','XX','YY',['sum','XX + YY']],L('Pauli contribution','Pauli katkısı'))}</div>
 <p class="math" id="termMath"></p><p id="termExplain"></p><div class="caption" id="termError"></div></div></div></div>
 ${note(L('How do the Pauli terms build H?','Pauli terimleri H’yi nasıl oluşturur?'),
  L('<p>Each row of H takes twice the field at one point, subtracts its two neighbors and divides by the squared grid spacing. Add the local potential times the field. The mirrors contribute zero at the ends.</p><p>I leaves a bit alone. X swaps 0 and 1. Z changes the sign of a 1. Y flips a bit with a phase of i or −i. For example, IX acts on the last bit, linking 00 to 01. The coefficients tell us how much of each operation to add.</p>','<p>H’nin her satırında o noktadaki alanın iki katından iki komşudaki alanları çıkarıp ızgara adımının karesine bölüyoruz. Ardından yerel potansiyel ile alanın çarpımını ekliyoruz. Uçlardaki aynaların katkısı sıfırdır.</p><p>I biti korur. X sıfırla biri yer değiştirir. Z, bit 1 ise işareti ters çevirir. Y biti değiştirirken i ve −i fazlarını kullanır. Örneğin IX son bite etki eder, 00 ile 01’i bağlar. Katsayılar her işlemi hangi ağırlıkla ekleyeceğimizi verir.</p>'))}
 ${note(L('Where do the factors of ½ come from?','½ katsayıları nereden geliyor?'),'<div class="math">U<sub>ℓ</sub> = Aℓ(ℓ + 1)/x² + (AB)′/(2x)</div>'+
  L('<p>The derivative is with respect to x. It enters because d²x/dξ² = (AB)′/2. With grid spacing h = X/5, put t = 1/h². The diagonal is 2t + U, and adjacent entries are −t.</p><p>In the Pauli sum, c<sub>P</sub> = Tr(PH)/4 for two qubits. The trace picks up two entries for XX and YY, giving −t/2 each. Their unwanted corner terms cancel. In the earlier unit-lapse particle problem the kinetic energy was E = k²/(2mM²). For this field we use k = √(eigenvalue) directly.</p>','<p>Türev x’e göredir. d²x/dξ² = (AB)′/2 olduğu için denkleme girer. Izgara adımı h = X/5 ve t = 1/h² ile köşegen 2t + U, komşu elemanlar −t olur.</p><p>İki kübit için c<sub>P</sub> = Tr(PH)/4. XX ve YY izde ikişer eleman toplar ve her biri −t/2 verir. İstenmeyen köşe terimleri birbirini götürür. Önceki A = 1 parçacık probleminde kinetik enerji E = k²/(2mM²) idi. Bu alan için k = √(özdeğer) kullanıyoruz.</p>'))}
${close(2)}`;


$('main').insertAdjacentHTML('beforeend',`
${intro(3,L('Experiments A & B','A ve B deneyleri'),L('Can one ratio locate the mirrors?','Tek bir oran konumu verir mi?'),L('In a free cavity the second frequency is twice the first. Our ratio q₂ = k₂/(2k₁) would equal 1. The notebook scanned Schwarzschild at fixed mirror separation and fixed light travel time, then repeated the first scan with uniform clocks. Drag along a curve to find the biggest departure from 1.','Serbest bir boşlukta ikinci frekans ilkinin iki katıdır. Bu durumda q₂ = k₂/(2k₁) oranı 1 olur. Notebook’ta Schwarzschild geometrisini önce sabit ayna aralığında, sonra sabit ışık geçiş süresinde taradık. İlk taramayı eş hızlı saatlerle tekrarladık. Eğri üzerinde ilerleyerek 1’den en büyük sapmayı bul.'))}
 <div class="card"><div class="displayHead"><h3>${L('Departure from equal spacing','Eşit aralıklardan sapma')}</h3><span class="tag">D = 1 − q₂</span></div>
 <div class="choiceRow">${buttons('sweep',[['proper',L('Fixed width','Sabit genişlik')+' · w = 4'],['optical',L('Fixed travel time','Sabit geçiş süresi')+' · X ≈ 7.36'],['unit',L('Uniform clocks','Eş hızlı saatler')+' · A = 1']],L('Scan conditions','Tarama koşulları'))}</div>
 <div class="plot scan" id="scanChart"></div>
 <label for="scanInput" class="label">${L('Inner offset d = Rᵢ/M − 2','İç duvarın uzaklığı d = Rᵢ/M − 2')}<output id="offset"></output></label>
 <input id="scanInput" type="range" min="-7" max="1.698970004336" step="any">
 <div class="scale"><span>10⁻⁷</span><span>${L('Logarithmic position','Logaritmik konum')}</span><span>50</span></div>
 <div class="metrics" id="scanStats"></div>
 <div class="row"><button id="findPeak" class="darkbtn">${L('Find the peak','Tepeyi bul')} ${next}</button><p class="caption" id="whyPeak"></p></div>
 </div>
 <div class="card match"><div><div class="eyebrow">${L('Try the inverse problem','Ters problemi dene')}</div>
 <h3>${L('Two positions, the same q₂','İki konum, aynı q₂')}</h3><p>${L('A and B sit on opposite sides of the peak. Their second ratios agree to eight decimals. Which measurement breaks this tie?','A ve B tepenin karşı taraflarında. İkinci oranları virgülden sonra sekiz basamakta aynı. Hangi ölçüm bu eşitliği bozar?')}</p>
 <button class="darkbtn" id="ab"></button></div><div id="abResults"></div></div>
${close(3)}
${intro(4,L('Experiment C','C deneyi'),L('When two geometries agree','İki geometri aynı sonucu verirse'),L('This time we give each exterior its own inner radius. We adjust both until q₂ and q₃ agree. Which fourth measurement helps more, another radial mode or a dipole that changes sign across the sphere?','Bu kez iki dış geometrinin iç yarıçaplarını ayrı seçiyoruz. İkisini de q₂ ve q₃ aynı olana kadar ayarlıyoruz. Dördüncü ölçümde başka bir radyal mod mu, kürede işaret değiştiren dipol mü daha iyi ayırır?'))}
 <p class="bridge">${L('The radial ratio qₙ divides mode n by n times the first radial frequency. The dipole ratio χ divides the first dipole frequency by the first radial frequency. Only the dipole feels the extra potential 2A/x².','Radyal qₙ oranında n. frekansı ilk radyal frekansın n katına bölüyoruz. χ için ilk dipol frekansını ilk radyal frekansa bölüyoruz. Yalnızca dipol 2A/x² ek potansiyelini hissediyor.')}</p>
 <div class="workbench"><div class="controls">
 ${field(L('Matched cavities','Eşleşen boşluklar'),buttons('pair',[[1,L('Pair 1','Çift 1')],[2,L('Pair 2','Çift 2')]],L('Pair','Çift')))}
 ${field(L('Fourth measurement','Dördüncü ölçüm'),buttons('view',[['q4',L('Radial q₄','Radyal q₄')],['chi',L('Dipole χ','Dipol χ')]],L('Fourth frequency','Dördüncü frekans')))}
 ${field(L('Log-frequency error σ','Logaritmik frekans hatası σ'),buttons('sigma',[.0001,.0003,.001].map(x=>[x,pct(x,2)]),'σ'))}
 <p class="caption">${L('Each candidate can move its inner wall to fit the noisy ratios. The proper width is known, w = 4. DS uses λ = 0.1.','Her aday, gürültülü oranları açıklamak için iç duvarı kaydırabilir. Öz genişlik biliniyor, w = 4. DS için λ = 0,1.')}</p>
 </div>
 <div class="display"><div id="comparison"></div><div class="metrics" id="compareStats"></div>
 <div id="freqScore"></div></div></div>
 <div class="card alt"><div><h3>${L('What if the width is uncertain?','Genişliği tam bilmiyorsak?')}</h3><p>${L('Take the exact Schwarzschild ratios and fit the DS model again. Allow the width to vary by up to 5%. The smaller the remaining distance ρ, the closer the two predictions.','Schwarzschild oranlarını hatasız kabul et ve DS modelini yeniden uydur. Genişliğin %5 değişmesine izin ver. Kalan uzaklık ρ küçüldükçe iki tahmin yakınlaşır.')}</p>
 ${buttons('width',[[false,'w = 4'],[true,L('Allow ±5%','±%5 serbest')]],L('Width constraint','Genişlik sınırı'))}</div>
 <div><div id="widthStats"></div><p class="caption">${L('A separate fit with no added noise. The distance ρ is not a classification accuracy.','Bu ayrı uyum testinde gürültü eklenmedi. Uzaklık ρ bir doğruluk yüzdesi vermez.')}</p></div></div>
 ${note(L('How are the 4,000 trials scored?','4.000 denemeyi nasıl puanlıyoruz?'),L('<p>Add independent Gaussian noise to the logarithm of each of four frequencies, then form the three ratios. They share the same denominator. Subtracting one sixth of the sum of the three log ratios from each entry accounts for this correlation. Fit each model along 1,024 segments of its position curve and choose the closest one.</p><p>Balanced accuracy averages the correct selection rates in 2,000 trials per model. The standard error from sampling is at most 0.8 percentage points. The clock ratio Z compares clock rates at the two walls. We keep it out of the fit.</p>','<p>Dört frekansın logaritmasına bağımsız Gauss gürültüsü ekleyip üç oranı kuruyoruz. Ortak paydanın yarattığı bağımlılığı gidermek için her logaritmik orandan üçünün toplamının altıda birini çıkarıyoruz. İki modelin konum eğrisini 1.024 parçada tarayıp en yakın olanı seçiyoruz.</p><p>Dengeli doğruluk, model başına 2.000 denemenin doğru seçim oranlarının ortalamasıdır. Örneklemenin getirdiği standart hata en fazla 0,8 yüzde puandır. İki duvarın saat hızlarını karşılaştıran Z uyuma katılmadı.</p>'))}
${close(4)}
${intro(5,L('Circuit simulation','Devre simülasyonu'),L('Four waves on two qubits','İki kübitte dört dalga'),L('Now the bit strings label four sine waves instead of four positions. Each one already vanishes at the walls. A circuit mixes them with six rotation angles. Compare the methods for the reference cavity at Rᵢ/M = 2.2, w = 4.','Bu kez bit dizileri dört sinüs dalgasını etiketliyor. Hepsi iki uçta da sıfır. Devrede altı açıyla bu dalgaları karıştırıyoruz. Rᵢ/M = 2,2 ve w = 4 referans boşluğunda yöntemleri karşılaştır.'))}
 <div class="card"><div class="displayHead"><h3>${L('Choose a solver','Çözücü seç')}</h3>${buttons('method',['VQE','SSVQE','VQD'],L('Solver','Çözücü'))}</div>
 <div class="solver"><div><p id="methodText"></p><div class="formula" id="cost"></div><p class="caption" id="evals"></p></div><div id="eigen"></div></div></div>
 <div class="card alt"><div><h3>${L('What does a larger grid cost?','Büyük bir ızgaranın maliyeti ne?')}</h3><p>${L('Return to position labels. Each extra qubit doubles the grid. A finer grid lowers the frequency error but loading all the amplitudes takes more gates.','Konum etiketlerine dön. Her ek kübit nokta sayısını ikiye katlar. Daha sık ızgara frekans hatasını azaltır ama genlikleri yüklemek için daha çok kapı gerekir.')}</p>
 <label class="label" for="qubitInput">${L('Grid qubits','Izgara kübitleri')}<output id="qOut"></output></label>
 <input id="qubitInput" type="range" min="4" max="12" step="1"><div class="scale"><span>4</span><span>12</span></div>
 </div><div id="qGrid"></div></div>
 ${note(L('How do we check the answer?','Sonucu nasıl doğruluyoruz?'),L('<p>The live wave uses 20 sines. The two-qubit experiment keeps only the first four, with 768 points for integrating the potential. We optimize the Pauli expectation using BFGS and check the final states with Qiskit. Across eleven operators the optimized frequencies agree with direct four-sine diagonalization to within 10⁻¹². The maximum relative difference from the continuous solution still reaches 0.0125% because we truncated the basis.</p><p>The grid experiment loads classically calculated ground-state amplitudes and reports the gate cost for a fully connected circuit. There is no hardware execution or speedup claim.</p>','<p>Canlı dalgada 20 sinüs var. İki kübitlik deneyde yalnız ilk dördünü tutuyor ve potansiyeli 768 noktada topluyoruz. Pauli beklentisini BFGS ile eniyileyip son durumları Qiskit ile denetliyoruz. On bir operatörde frekanslar, dört sinüslü matrisin doğrudan çözümüyle 10⁻¹² içinde uyuşuyor. Bazı kestiğimiz için sürekli çözüme göre en büyük bağıl fark yine de %0,0125.</p><p>Izgara deneyinde klasik olarak hesaplanan temel durum genlikleri tam bağlı bir devreye yükleniyor. Gerçek işlemci kullanılmadı ve bir hızlanma gösterilmedi.</p>'))}
${close(5)}
${intro(6,L('Measurement','Ölçüm'),L('Will the signal survive readout?','Okuma hatası sinyali gizler mi?'),L('Here the two candidate positions are fixed. We choose between them using one ratio and a threshold halfway between their continuous predictions. Try adding a 1% chance of reading each bit incorrectly.','Burada iki adayın konumu sabit. Sürekli modeldeki iki tahminin ortasını eşik alıp tek bir oranla seçim yapıyoruz. Her bitin %1 olasılıkla yanlış okunmasını dene.'))}
 <div class="workbench">
 <div class="controls"><div class="field"><label class="label" for="which">${L('Candidates and ratio','Adaylar ve oran')}</label><select id="which">${[['AB','A / B · q₃'],...([1,2].flatMap(i=>[['P'+i+'_q4',L('Pair ','Çift ')+i+' · q₄'],['P'+i+'_chi',L('Pair ','Çift ')+i+' · χ']]))].map(([v,n])=>`<option value="${v}">${n}</option>`).join('')}</select></div>
 ${field(L('Shots per setting','Ayar başına ölçüm'),buttons('shots',[256,1024,4096,16384],L('Shots','Ölçüm')))}
 ${field(L('Readout','Okuma'),buttons('noise',[['ideal',L('Ideal','İdeal')],['flip',L('1% flips','%1 hata')],['fixed',L('Corrected','Düzeltilmiş')]],L('Readout','Okuma')))}
 <div class="caption" id="budget"></div>
 </div>
 <div class="display"><div class="displayHead"><h3>${L('Correct selections','Doğru seçimler')}</h3><strong class="big" id="balanced" aria-live="polite"></strong></div>
 <div id="shotBars"></div><p class="caption" id="shotDetail"></p></div></div>
 <div class="card alt counts"><div><div class="eyebrow">Qiskit Aer &nbsp; / &nbsp; 4,096</div>
 <h3>${L('Inspect the simulator’s raw counts','Simülatörün ham sayımlarını incele')}</h3>
 <p id="rawLabel"></p>
 ${buttons('basis',['ZZ','XX','XZ','ZX','YY'],L('Axes','Eksenler'))}</div>
 <div id="counts"></div></div>
 ${note(L('What can calibration fix?','Kalibrasyon neyi düzeltebilir?'),L('<p>Each ratio uses two states, measured in five settings each. We multiply the measured averages by their Pauli coefficients, add the terms and take a square root to recover k. For ZZ, equal bits contribute +1 and unequal bits −1. A bit-flip probability e reduces the mean product of m signs by a factor (1 − 2e)ᵐ. Correction divides by this factor, assuming e is known exactly.</p><p>At 4,096 shots, 1% errors push both mean χ values in pair 1 below the threshold. Correcting restores the means, but the spread is still larger than the dipole gap. The accuracy chart uses 2,000 multinomial trials per class from exact circuit probabilities. The raw counts panel shows a separate Aer run.</p>','<p>Her oran iki durum, her durum beş ölçüm ayarı gerektirir. Ölçüm ortalamalarını Pauli katsayılarıyla çarpıp topluyor, ardından karekök alıp k değerini buluyoruz. ZZ ölçümünde eşit bitler +1, farklı bitler −1 katkı verir. e hata olasılığı, m işaretin ortalama çarpımını (1 − 2e)ᵐ ile çarpar. Düzeltmede e tam biliniyorsa bu çarpana böleriz.</p><p>4.096 ölçümde %1 hata ilk çiftin her iki χ ortalamasını da eşiğin altına düşürür. Düzeltme ortalamaları geri getirse de dağılım dipol farkından daha geniş kalır. Doğruluk grafiği tam devre olasılıklarından sınıf başına 2.000 çok terimli deneme kullanır. Ham sayımlar ayrı bir Aer çalıştırmasına aittir.</p>'))}
${close(6)}
<section id="findings"><div class="wrap"><div class="eyebrow">${L('Conclusion','Sonuç')}</div>
 <h2>${L('Which wave would you measure next?','Sırada hangi dalgayı ölçerdin?')}</h2>
 <p>${L('With a known width and 0.03% frequency noise, the dipole selected the right geometry in 91.5% and 73.0% of trials for the two pairs. Another radial mode gave about 50%. If the width is uncertain, an independent measurement of the mirror separation becomes important.','Ayna aralığı bilinirken ve frekans hatası %0,03 iken dipol ölçümüyle iki çiftte sırasıyla %91,5 ve %73,0 oranında doğru geometriyi seçtik. Dördüncü radyal modda doğruluk yaklaşık %50 kaldı. Aralık belirsizse aynalar arasındaki mesafeyi bağımsız ölçmek önem kazanıyor.')}</p>
 <p class="caveat">${L('The model uses synthetic data and reflecting walls outside 2M. It cannot establish the existence of an event horizon or a wormhole throat. It does not measure Hawking radiation.','Model sentetik veriler ve 2M dışında iki yansıtıcı duvar kullanıyor. Olay ufku ya da solucan deliği boğazı bulunduğunu kanıtlayamaz. Hawking ışınımını ölçmez.')}</p>
 <div class="actions"><a class="action" href="${paper}" target="_blank" rel="noopener">${L('Read the paper','Makaleyi oku')} ${book}</a><a href="${repo}/blob/main/2026/${xfile}" class="paper">${L('Open notebook','Notebook’u aç')} ${up}</a><a class="paper" href="${study}results">${L('All 14 tables','14 sonuç tablosu')} ${up}</a></div>
 <div class="source"><a href="${repo}/blob/main/LICENSE">AGPL-3.0</a><a href="${home}">← ${L('All studies','Tüm çalışmalar')}</a><a href="${repo}/tree/main/web/2026/cavities">${L('Website source','Site kaynak kodu')} ↗</a><a href="${shell}">${L('Fixed-width shell','Sabit genişlikli kabuk')}</a><a href="../${filename}">${L('What changes with rotation?','Dönme neyi değiştirir?')} →</a><a href="#top">${L('Back to top','Başa dön')} ↑</a></div>
 </div></section>`);


// The wave and the four-point matrix are computed locally. All other
// experiments display tables generated by the executed notebook.
let sol,phase=.65,playing=!matchMedia('(prefers-reduced-motion: reduce)').matches;
const heroCanvas=$('#orb');
let drawnWave;
function drawHero(){
 if(!sol)return;
 const box=heroCanvas.getBoundingClientRect();
 const wave=sol.waves[st.mode-1];
 if(drawnWave===wave||box.bottom<0||box.top>innerHeight)return;
 paintCavity(heroCanvas,wave,tr);drawnWave=wave;
}
if('IntersectionObserver' in window)new IntersectionObserver(drawHero).observe(heroCanvas);
else addEventListener('scroll',drawHero,{passive:true});
function setText(sel,text){$(sel).textContent=text}
function html(sel,text){$(sel).innerHTML=text}
function graph(target, series, opts){
  const el=$(target);
  const W=Math.max(254,el.clientWidth||600),H=W<425?222:248;
  const left=34,right=16,bt=H-44,top=17;
  const x=f=>left+(W-left-right)*f;
  const y=v=>bt-(v-opts.min)*(bt-top)/(opts.max-opts.min);
  const lines=opts.ticks.map(v=>`<path stroke="${v===0?'#99afbd':'#dce4e5'}" d="M${left},${y(v)}H${W-right}"/><text x="${left-9}" y="${y(v)+4}" text-anchor="end">${String(v).replace('.',tr?',':'.')}${opts.unit||''}</text>`).join('');
  const xt=opts.xticks.map(([v,str])=>`<text x="${x(v)}" y="${bt+19}" text-anchor="middle">${str}</text>`).join('');
  const curves=series.map(({points,c,dash,alpha,width,fill})=>{
    const d=points.map(([a,b],i)=>(i?'L':'M')+x(a).toFixed(2)+','+y(b).toFixed(2)).join('');
    return (fill?`<path fill="${c}" opacity=".085" d="${d} L${x(1)} ${y(0)} H${x(0)}Z"/>`:'')+`<path d="${d}" fill="none" stroke="${c}" stroke-width="${width||2.6}" opacity="${alpha||1}" stroke-linejoin="round" stroke-dasharray="${dash||'none'}"/>`;
  }).join('');
  let markers='';
  if(opts.cursor){
    let [a,b,c]=opts.cursor;
    markers=`<line x1="${x(a)}" x2="${x(a)}" y1="${top}" y2="${bt}" stroke="${c}" stroke-dasharray="4 4"/><circle cx="${x(a)}" cy="${y(b)}" r="6" fill="${c}" stroke="white" stroke-width="2"/>`;
  }else{
    for(const f of [0,1])markers+=`<path d="M${x(f)} ${top}V${bt}" stroke="#193956" stroke-width="2"/><circle cx="${x(f)}" cy="${y(0)}" r="4" fill="${teal}"/>`;
  }
  el.innerHTML=`<svg role="img" aria-label="${opts.desc}" width="100%" viewBox="0 0 ${W} ${H}">${lines}${xt}${curves}${markers}<text x="${(W+left-right)/2}" y="${H-3}" text-anchor="middle">${opts.xlabel}</text></svg>`;
}
const current=()=>({d:st.d,w:st.w,p:st.p,ell:st.ell});
function updateWall(){
  sol=Cavity.solve(current());
  setText('#rin',nfmt(sol.xi,5)+' M');
  $('#radius').value=Math.log10(st.d);
  $('#radius').setAttribute('aria-valuetext',nfmt(sol.xi,5)+' M');
  updateWave();updateMatrix();
  const radial=st.ell===0?sol:Cavity.solve({...current(),ell:0});
  const dipole=st.ell===1?sol:Cavity.solve({...current(),ell:1});
  const k=radial.k,chi=dipole.k[0]/k[0];
  html('#liveRatios','<p>'+L('For each radial mode n, divide its frequency by n times the first radial frequency. This removes any common scaling of the clock.','Her radyal modun frekansını ilk radyal frekansın n katına böl. Böylece tüm frekansları aynı oranda değiştiren saat çarpanı sadeleşir.')+'</p>'+
   '<div class="formula">q₂ = '+nfmt(k[1],6)+' / (2 × '+nfmt(k[0],6)+') = '+nfmt(radial.q2,6)+'</div>'+
   fillTable(['n',L('Radial k','Radyal k'),L('Dipole k','Dipol k'),'qₙ'],k.map((f,i)=>[i+1,nfmt(f,6),nfmt(dipole.k[i],6),nfmt(f/((i+1)*k[0]),6)]))+
   '<p>'+L('Compare the two frequencies in the first row. The dipole feels an extra potential U₁ − U₀ = 2A/x², so it responds directly to the clock factor A.','İlk satırdaki iki frekansı karşılaştır. Dipol U₁ − U₀ = 2A/x² kadar ek potansiyel gördüğü için A saat çarpanına doğrudan duyarlıdır.')+'</p>'+
   '<div class="formula">χ = '+nfmt(dipole.k[0],6)+' / '+nfmt(k[0],6)+' = '+nfmt(chi,6)+'</div>');

}
function updateWave(){
  const wave=sol.waves[st.mode-1];
  drawHero();
  const k=sol.k[st.mode-1];
  setText('#modeTitle',L('Mode','Mod')+' '+st.mode+'  /  ℓ = '+st.ell);
  setText('#freq','Mω = '+nfmt(k,5));
  const plots=[{points:wave.map((u,j)=>[j/(wave.length-1),u]),c:teal,fill:true}];
  if(st.potential) {
    const peak=Math.max(...sol.V);
    plots.push({points:sol.V.map((v,j)=>[(j+1)/(sol.N+1),v/peak]),c:orange,dash:'6 4',width:2});
  }
  graph('#waveChart',plots,{min:-1.1,max:1.1,ticks:[-1,-.5,0,.5,1],xticks:[[0,'0'],[.25,nfmt(.25,2)],[.5,nfmt(.5,1)],[.75,nfmt(.75,2)],[1,'1']],xlabel:L('Fraction of optical distance ξ/X','Optik yolun kesri ξ/X'),desc:L('Normalized standing wave between the walls','Duvarlar arasındaki normalize duran dalga')});
  html('#wallStats',out(L('Outer radius','Dış yarıçap'),nfmt(sol.xo,4)+' M')+out(L('Optical length','Optik uzunluk')+' X',nfmt(sol.X,4))+out('k = Mω',nfmt(k,6)));
  setText('#waveNote',L('Interior nodes','İç düğüm sayısı')+' = '+(st.mode-1)+'. '+L('The field is zero at both walls. The curve shows the normalized radial profile.','İki duvarda da alan sıfır. Eğri normalize edilmiş radyal profili gösteriyor.')+(st.potential?' '+L('The dashed orange curve gives Uℓ divided by its maximum','Kesikli turuncu eğri, Uℓ değerinin tepe değerine bölümü')+' ('+nfmt(Math.max(...sol.V),5)+').':''));
  drawScope();
}
function drawScope(){
  const c=$('#scope'),r=c.getBoundingClientRect();
  if(!r.width)return;
  const w=Math.round(r.width*2),h=Math.round(r.height*2);
  if(c.width!==w||c.height!==h){c.width=w;c.height=h}
  const a=c.getContext('2d');a.clearRect(0,0,w,h);
  const v=sol.waves[st.mode-1];
  const draw=(z,style,width)=>{
    a.beginPath();v.forEach((y,j)=>a.lineTo(j*w/(v.length-1),h/2-z*y*.44*h));
    a.strokeStyle=style;a.lineWidth=width;a.stroke();
  };
  draw(0,'#527586',1);draw(1,'#38717b',2);draw(-1,'#38717b',2);draw(Math.cos(phase),'#91eaf2',3.4);
}
let lastFrame=0;
function animate(t){
  if(playing && !document.hidden && scrollY<$('.hero').offsetHeight+80 && t-lastFrame>=32){
    phase+=Math.min(.08,(t-lastFrame)/1000)*(1.3+1.6*sol.k[st.mode-1]);lastFrame=t;drawScope();
  }
  if(playing)requestAnimationFrame(animate);
}
function toggle(){
 $('#pause').innerHTML=playing?pause:play;
 $('#pause').setAttribute('aria-label',playing?L('Pause wave','Dalgayı duraklat'):L('Play wave','Dalgayı oynat'));
 if(playing)requestAnimationFrame(animate);
}
function stars(){
 const c=$('#stars'),w=c.clientWidth,h=c.clientHeight;
 const a=c.getContext('2d');c.width=w*2;c.height=h*2;a.scale(2,2);
 let seed=127;
 const rand=()=>{seed=(seed*1664525+1013904223)>>>0;return seed/4294967296};
 for(let j=0;j<w*h/760;j++){
   const x=rand()*w,y=rand()*h;
   a.beginPath();a.arc(x,y,.23+rand()**3*.9,0,Math.PI*2);
   a.fillStyle=rand()<.12?'#edc69c':'#a5e1ff';a.globalAlpha=.12+rand()*.63;a.fill();
 }
}
function updateMatrix(){
 const m=Cavity.grid4(current()), c=m.pauli, names=Object.keys(c);
 const basis={I:[[1,0],[0,1]],X:[[0,1],[1,0]],Z:[[1,0],[0,-1]],Y:[[0,-1],[1,0]]};
 const elem=(s,a,b)=>basis[s[0]][a>>1][b>>1]*basis[s[1]][a%2][b%2]*(s==='YY'?-1:1);
 const part=st.term==='all'?names:st.term==='sum'?['XX','YY']:[st.term];
 const fmt=v=>Math.abs(v)<1e-14?'0':Math.abs(v)>.001&&Math.abs(v)<100?nfmt(v,4):v.toExponential(1).replace('.',tr?',':'.');
 const bits=['00','01','10','11'];
 let error=0;
 const vals=bits.map((_,i)=>bits.map((_,j)=>{
   const sum=l=>l.reduce((acc,s)=>acc+c[s]*elem(s,i,j),0);
   error=Math.max(error,Math.abs(sum(names)-m.H[i][j]));
   return sum(part);
 }));
 const max=Math.max(...vals.flat().map(Math.abs),1e-14);
 html('#matrix',`<table aria-label="Hamiltonian"><thead><tr><th></th>${bits.map(x=>'<th>|'+x+'⟩</th>').join('')}</tr></thead><tbody>${vals.map((row,i)=>`<tr><th>⟨${bits[i]}|</th>${row.map(v=>`<td style="background:rgba(${v>0?'9,143,145':'222,109,48'},${.025+Math.abs(v)/max*.32})" title="${v.toPrecision(10)}">${fmt(v)}</td>`).join('')}</tr>`).join('')}</tbody></table>`);
 setText('#matrixLabel',L('Teal is positive. Orange is negative.','Turkuaz pozitif, turuncu negatif.'));
 setText('#matStatus',L('Live','Canlı')+' · Rᵢ/M = '+nfmt(sol.xi,5)+' · ℓ = '+st.ell);
 setText('#termMath',st.term==='all'?'H = Σ cₚ P':part.map(k=>fmt(c[k])+' '+k).join('  +  ').replace('+ -','− '));
 const desc={
  all:L('H couples neighboring grid points. The two outer corners vanish because the mirrors end the grid.','H komşu ızgara noktalarını bağlar. İki köşe sıfırdır çünkü ızgara aynalarda biter.'),
  II:L('The identity shifts all four diagonal entries equally.','Birim matris dört köşegen elemanına aynı değeri ekler.'),
  IX:L('Flipping the last bit connects 00 with 01 and 10 with 11. The middle link is still missing.','Son biti çevirmek 00 ile 01’i ve 10 ile 11’i bağlar. Ortadaki bağlantı hâlâ eksik.'),
  XX:L('Both bits flip. XX connects the middle pair but also adds an unwanted corner link. Try YY next.','İki bit değişir. XX orta çifti bağlar ama istenmeyen bir köşe terimi de ekler. Şimdi YY’yi dene.'),
  YY:L('The corner terms have the opposite sign to XX. The middle terms have the same sign.','Köşe işaretleri XX ile ters, orta terimlerin işaretleri aynıdır.'),
  sum:L('With both coefficients included, the corners cancel. The 01 ↔ 10 connection remains with weight −t.','İki katsayıyı da ekleyince köşeler birbirini götürür. 01 ↔ 10 bağlantısı −t ağırlığıyla kalır.')};
 setText('#termExplain',desc[st.term]||L('This diagonal term changes signs according to the bits marked Z. Together with II these terms reconstruct 2t + U.','Bu köşegen terimin işareti Z ile işaretlenen bitlere göre değişir. Bu terimler II ile birlikte 2t + U’yu verir.'));
 html('#termError',L('Largest reconstruction error for full H','Tam H için en büyük yeniden kurma hatası')+' &lt; '+sci(Math.max(1e-15,2*error),1));
}
const controls=['proper','optical','unit'],cols=[ink,orange,teal];
const sets=controls.map(label=>data.scan.filter(r=>r.control===label));
const peaks=[data.peaks[2],data.peaks[4],sets[2].reduce((a,b)=>a.D_percent>b.D_percent?a:b)];
const frac=d=>(Math.log10(d)+7)/(Math.log10(50)+7);
function updateScan(){
 const id=controls.indexOf(st.sweep), peak=peaks[id],series=sets[id];
 const r=series.reduce((a,b)=>Math.abs(Math.log(b.d/st.scanD))<Math.abs(Math.log(a.d/st.scanD))?b:a);
 const spot=st.scanD===peak.d?peak:r;
 graph('#scanChart',sets.map((rows,i)=>({points:rows.map(r=>[frac(r.d),r.D_percent]),c:cols[i],width:id===i?3.2:1.6,alpha:id===i?1:.4,dash:i===1?'7 3':i===2?'2 3':''})),{
   min:0,max:8.2,ticks:[0,2,4,6,8],unit:'%',xticks:[[1e-7,'10⁻⁷'],[1e-5,'10⁻⁵'],[1e-3,'10⁻³'],[.1,'0.1'],[10,'10']].map(([d,s])=>[frac(d),s]),cursor:[frac(spot.d),spot.D_percent,cols[id]],
   xlabel:L('Inner offset d','İç duvarın uzaklığı d'),desc:L('Non-monotonic deviation from the second harmonic','İkinci harmonikten sapmadaki tepe')});
 $('#scanInput').value=Math.log10(spot.d);
 setText('#offset',spot.d<.0001?spot.d.toExponential(3):nfmt(spot.d,6));
 $('#scanInput').setAttribute('aria-valuetext', $('#offset').textContent);
 html('#scanStats',out('Rᵢ/M',nfmt(2+spot.d,7))+out('q₂',nfmt(1-spot.D_percent/100,7))+out('D',pct(spot.D_percent/100,4)));
 setText('#whyPeak',[
  L('At w = 4 the peak is 7.527%. Moving further inward brings the ratio back toward 1.','w = 4 için tepe %7,527. Daha da içeri gidince oran tekrar 1’e yaklaşır.'),
  L('Holding light travel time fixed shifts the peak outward. The proper width now varies.','Işığın geçiş süresini sabitlemek tepeyi dışa taşır. Öz genişlik artık değişir.'),
  L('Here all clocks run at the same rate. The highest sampled point is at the inner edge of the scan.','Tüm saatler aynı hızda çalışır. Örneklenen en yüksek değer taramanın iç ucundadır.')][id]);
}
function fillTable(head,rows,active=-1){
 return `<table class="values"><thead><tr>${head.map(x=>`<th>${x}</th>`).join('')}</tr></thead><tbody>${rows.map((r,j)=>'<tr'+(j===active?' class="hit"':'')+'>'+r.map((v,i)=>i?`<td>${v}</td>`:`<th>${v}</th>`).join('')+'</tr>').join('')}</tbody></table>`;
}
function updateAB(){
 const [a,b]=data.positions;
 html('#abResults',fillTable([L('Position','Konum'),'A','B'],[['Rᵢ/M',nfmt(a.Rin_M,8),nfmt(b.Rin_M,8)],['q₂',nfmt(a.q2,8),nfmt(b.q2,8)],['q₃',...data.positions.map(r=>st.ab?nfmt(r.q3,8):'••••')]],st.ab?2:1)
 +`<p class="caption">${st.ab?L('The third mode resolves this pair. With absolute calibration, even the first frequency would distinguish them.','Üçüncü mod bu çifti ayırıyor. Mutlak kalibrasyon olsaydı ilk frekans da yeterdi.'):L('Compare the two values of q₂ before revealing q₃.','q₃’ü açmadan önce iki q₂ değerini karşılaştır.')}</p>`);
 setText('#ab',st.ab?L('Hide the third mode','Üçüncü modu gizle'):L('Reveal the third mode','Üçüncü modu göster'));
 $('#ab').setAttribute('aria-expanded',st.ab);
}
function bar(label,value,col=teal,show=pct(value,2),chance=false){
 return `<div class="bar"><div><span>${label}</span><b>${show}</b></div><div class="track ${chance?'chance':''}"><span style="width:${100*value}%;background:${col}"></span></div></div>`
}
const metricName=key=>key==='chi'?L('Dipole χ','Dipol χ'):L('Fourth radial q₄','Dördüncü radyal q₄');
function updateFit(){
 const r=data.matched_modes.filter(x=>x.pair===st.pair);
 html('#comparison',fillTable([L('Observable','Büyüklük'),'Schwarzschild','DS'],[['Rin_M','Rᵢ/M',7],['q2','q₂',8],['q3','q₃',8],['q4','q₄',9],['chi','χ',9],['Z',L('Clock Z','Saat Z'),6]].map(([k,label,d])=>[label,...r.map(x=>nfmt(x[k],d))]),st.view==='chi'?4:3));
 const vals=data.frequency_noise.filter(a=>a.pair===st.pair&&a.sigma===st.sigma);
 const accuracy=vals.find(a=>a.readout===st.view).balanced;
 html('#compareStats',out(L('Absolute gap','Mutlak fark'),sci(Math.abs(r[0][st.view]-r[1][st.view])))+out(L('Balanced accuracy','Dengeli doğruluk'),pct(accuracy,2)));
 html('#freqScore',vals.map(a=>bar(metricName(a.readout),a.balanced,a.readout===st.view?teal:'#73879a',pct(a.balanced,2),true)).join('')+
  `<p class="caption">${L('4,000 simulated trials · vertical line at 50% chance','4.000 simülasyon denemesi · dikey çizgi %50 şans düzeyinde')}</p>`);
 const fit=data.profile_fit.filter(a=>a.pair===st.pair && a.truth==='S' && a.readout===st.view);
 const f=fit.find(a=>a.free_width===st.width);
 html('#widthStats',`<div class="metrics">${out('w',nfmt(f.fitted_L_M,5))}${out('ρ',sci(f.rho,3))}</div><p>${st.width?L('The residual is smaller by a factor of ','Kalan uzaklığın küçülme katsayısı ')+nfmt(fit.find(a=>!a.free_width).rho/f.rho,2)+'.':L('Only the inner wall can move.','Yalnız iç duvar hareket edebilir.')}</p>`);
}


function updateQ(){
 const rows=data.algorithms.filter(r=>r.case==='anchor' && r.method===st.method);
 const [desc,objective]={
 VQE:[L('VQE changes the circuit angles to minimize the energy of one state. Its square root gives the first frequency.','VQE tek durumun enerjisini en aza indirecek devre açılarını arar. Bu enerjinin karekökü ilk frekansı verir.'),'min ⟨ψ|H|ψ⟩'],
 SSVQE:[L('SSVQE sends four orthogonal inputs through the same circuit. The largest weight rewards the lowest energy, so one fit orders all four states.','SSVQE aynı devreye birbirine dik dört giriş verir. En yüksek ağırlık en düşük enerjiyi ödüllendirir. Böylece tek uyumla dört durumu sıralarız.'),'min (4E₁ + 3E₂ + 2E₃ + E₄)'],
 VQD:[L('VQD finds one mode at a time. It adds a cost for overlapping with earlier solutions so the next search favors a new state.','VQD modları sırayla bulur. Önceden bulunan durumlarla örtüşmeyi maliyete ekler. Böylece sıradaki arama yeni bir durumu tercih eder.'),'min (⟨H⟩ + β Σⱼ |⟨ψⱼ|ψ⟩|²)']
 }[st.method];
 setText('#methodText',desc);setText('#cost',objective);
 setText('#evals',rows[0].total_nfev+L(' objective evaluations · E = k²',' amaç fonksiyonu değerlendirmesi · E = k²'));
 html('#eigen',fillTable(['n','k · '+st.method,L('Continuum k','Sürekli k')],rows.map(r=>[r.n,nfmt(r.k,9),nfmt(r.k_phase,9)])));
 const g=data.grid_pauli.find(r=>r.qubits===st.q),e=data.embedding.find(r=>r.q===st.q);
 $('#qubitInput').value=st.q;setText('#qOut',st.q);
 html('#qGrid','<div class="metrics">'+out(L('Grid points','Nokta sayısı'),int(g.N))+out(L('Pauli terms > 10⁻¹²','Pauli terimi > 10⁻¹²'),int(g['above_1e-12']))+
 out(L('CX gates','CX kapısı'),int(e.CX))+out(L('Circuit depth','Devre derinliği'),int(e.depth))+'</div><p class="caption">'+L('Largest relative error across four grid frequencies','Dört ızgara frekansında en büyük bağıl hata')+' &nbsp; <b>'+sci(g.max_rel_error,3)+'</b></p>');
}
function updateRead(){
 const ab=st.source==='AB',chi=st.source.endsWith('_chi');
 const error=st.noise==='ideal'?0:.01,fix=st.noise==='fixed'?.01:0;
 const rows=data.shot_trials.filter(r=>r.test===st.source&&r.error===error&&r.correction===fix);
 const r=rows.find(x=>x.shots===st.shots);
 const left=ab?'A':'Schwarzschild',right=ab?'B':'DS';
 $('#which').value=st.source;
 setText('#budget',int(10*st.shots)+L(' measurements per ratio · 2 states × 5 settings',' ölçüm / oran · 2 durum × 5 ayar'));
 setText('#balanced',pct(r.balanced,2));
 html('#shotBars',bar(left,r.left,teal,pct(r.left,2),true)+bar(right,r.right,orange,pct(r.right,2),true)+
  '<div class="trend">'+rows.map(x=>`<div class="${x===r?'now':''}"><span>${int(x.shots)}</span><b>${pct(x.balanced,1)}</b></div>`).join('')+'</div>');
 setText('#shotDetail',L('Balanced accuracy by shots per setting. The vertical line marks chance (50%).','Ayar başına ölçüm sayısına göre dengeli doğruluk. Dikey çizgi şans düzeyini (%50) gösterir.')+' '+L('Threshold','Eşik')+' '+nfmt(r.threshold,6)+' · '+L('means','ortalamalar')+' '+nfmt(r.mean_left,6)+' / '+nfmt(r.mean_right,6)+'.');
 const key=ab?'A':st.source.slice(0,2)+'_S_'+(chi?'1':'0'),n=ab?3:chi?1:4;
 const a=data.aer_counts.find(x=>x.case===key&&x.mode===n&&x.axes===st.basis&&x.error===error);
 setText('#rawLabel',(ab?'A':L('Pair ','Çift ')+st.source[1]+' · Schwarzschild')+' · ℓ = '+(chi?1:0)+' · n = '+n+' · '+pct(error,0)+L(' bit error. These raw counts always use 4,096 shots per setting, before correction.',' bit hatası. Bu ham sayımlar her zaman ayar başına 4.096 ölçüm içerir ve düzeltme öncesine aittir.'));
 html('#counts',['00','01','10','11'].map(s=>bar('|'+s+'⟩',a['b'+s]/4096,ink,int(a['b'+s]))).join(''));
}
function closeMenu(){
 $('#nav').classList.remove('open');$('#menu').setAttribute('aria-expanded','false');
}
document.addEventListener('keydown',e=>{if(e.key==='Escape'&&$('#nav').classList.contains('open')){closeMenu();$('#menu').focus()}});
document.addEventListener('click',e=>{
 if(e.target.closest('#menu')){
  $('#menu').setAttribute('aria-expanded',String($('#nav').classList.toggle('open')));return;
 }
 closeMenu();
 const b=e.target.closest('button');
 if(!b)return;
 const key=b.dataset.key;
 if(key){
  const v=b.dataset.value;
  st[key]=key==='potential'?!st[key]:typeof def[key]==='number'?Number(v):typeof def[key]==='boolean'?v==='true':v;
  if(['p','w','ell'].includes(key))updateWall();
  if(['mode','potential'].includes(key))updateWave();
  if(key==='term')updateMatrix();
  if(key==='sweep')updateScan();
  if(['pair','view','width','sigma'].includes(key))updateFit();
  if(['pair','view'].includes(key)){st.source='P'+st.pair+'_'+st.view;updateRead()}
  if(key==='method')updateQ();
  if(['shots','noise','basis'].includes(key))updateRead();
 } else if(b.id==='resetWall'){
  for(const name of ['d','w','p','ell','mode','potential','term'])st[name]=def[name];updateWall();
 }else if(b.id==='ab'){st.ab=!st.ab;updateAB()}
 else if(b.id==='findPeak'){st.scanD=peaks[controls.indexOf(st.sweep)].d;updateScan()}
 else if(b.id==='pause'){playing=!playing;toggle()}
 sync();
});
let pending;
$('#radius').oninput=e=>{
 st.d=10**+e.target.value;
 cancelAnimationFrame(pending);pending=requestAnimationFrame(()=>{updateWall();sync()});
};
$('#scanInput').oninput=e=>{st.scanD=10**+e.target.value;updateScan();sync()};
$('#qubitInput').oninput=e=>{st.q=+e.target.value;updateQ();sync()};
$('#which').onchange=e=>{st.source=e.target.value;updateRead();sync()};
const scan=$('#scanChart');
function dragScan(e){
 const r=scan.getBoundingClientRect();
 const f=Math.min(1,Math.max(0,(e.clientX-r.left-34)/(r.width-50)));
 st.scanD=Math.min(50,10**(-7+f*(Math.log10(50)+7)));
 updateScan();sync();
}
scan.onpointerdown=e=>{scan.setPointerCapture(e.pointerId);dragScan(e)};
scan.onpointermove=e=>{if(scan.hasPointerCapture(e.pointerId))dragScan(e)};
function onScroll(){
 const height=document.documentElement.scrollHeight-innerHeight;
 $('#progress').style.transform='scaleX('+Math.min(1,Math.max(0,scrollY/height))+')';
 const active=chapters.filter(([id])=>$('#'+id).getBoundingClientRect().top<innerHeight*.37).pop();
 for(const a of $$('#nav a')){
  if(active&&a.hash==='#'+active[0])a.setAttribute('aria-current','location');
  else a.removeAttribute('aria-current');
 }
}
let resizeTimer,prevWidth=innerWidth;
addEventListener('resize',()=>{
 if(innerWidth===prevWidth)return;
 prevWidth=innerWidth;clearTimeout(resizeTimer);
 resizeTimer=setTimeout(()=>{stars();updateWave();updateScan();onScroll()},100);
});
addEventListener('hashchange',sync);
addEventListener('scroll',onScroll,{passive:true});
updateWall();updateScan();updateAB();updateFit();updateQ();updateRead();stars();sync();toggle();onScroll();
document.fonts.ready.then(()=>{
 drawnWave=null;drawHero();
 const anchor=document.getElementById(location.hash.slice(1));
 if(anchor)anchor.scrollIntoView({behavior:'instant'});
 onScroll();
});
})();

