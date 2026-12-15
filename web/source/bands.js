// SPDX-License-Identifier: AGPL-3.0-only
// This preview calls the same functions, with the same data, as ../observatory/.
;(()=>{
 const O=Observatory, $=id=>document.getElementById(id),put=(id,v)=>$(id).textContent=v;
 const tr=document.documentElement.lang==='tr',t=(en,turkish)=>tr?turkish:en;
 const num=x=>Number.isFinite(x)?Number(x.toPrecision(5)).toString().replace('.',tr?',':'.'):'—';
 const names=O.names;
 const pc=3.0856775814913673e16;
 const base='../observatory/'+t('index.html','tr.html');
 function render(){
  const m=+$('sk-mass').value, distance=+$('observer-distance').value*({pc,km:1e3,au:149597870700})[$('observer-unit').value]/pc;
  const valid=m>0&&$('sk-mass').validity.valid;
  $('bands').hidden=!valid;
  if(!valid){$('sk-observatory').href=base;return}
  const place=O.locate(m),peak=O.peak(m),instrument=$('lab-instrument').value;
  const id=instrument==='auto'?place.nearest:instrument,radio=id==='radio';
  const geometryOK=$('observer-distance').validity.valid&&distance*pc>=100*2*6.67430e-11*m/299792458**2;
  const shots=+$('lab-shots').value,z=+$('sk-z').value,frac=10**+$('sk-f').value;
  const setup={mass:m,dist:geometryOK?distance:1,beam:1,frac,z,shots,column:.3};
  const data=O.rows(id,setup),target=radio?peak.frequency/1000:peak.energy;
  const score=d=>Math.abs(Math.log(d.x/target));
  const i=data.reduce((best,d,j)=>score(d)<score(data[best])?j:best,0),d=data[i];
  const unit=radio?'W m⁻² Hz⁻¹':id==='egret'?'cm⁻² s⁻¹ sr⁻¹':'cm⁻² s⁻¹ sr⁻¹ MeV⁻¹';
  const label=radio?num(d.x)+' kHz':id==='comptel'?num(d.x)+' MeV':num(d.l)+'–'+num(d.r)+' MeV';
  const supported=!radio||geometryOK;
  const atPeak=place.match.length?place.match.map(i=>names[i]).join(' / '):t('outside all four bands','dört bandın da dışında');
  put('band-status','M = '+num(m)+' kg · '+t('peak','tepe')+' '+num(peak.frequency)+' Hz · '+atPeak);
  put('band-setup',names[id]+' · '+label+' · '+unit+' · '+(radio?'d = '+num(distance)+' pc, Ω = 1 sr':
    'f = '+num(frac)+(id==='spi'?', Σ = 0.3 kg/m²':', zₘₐₓ = '+num(z))+(id==='egret'?', 10° < |b| < 80°':'')));
  const list=[
   [t('Observation','Gözlem'),num(d.y)+' (−'+num(d.minus)+', +'+num(d.plus)+')'+(id==='spi'?' ± '+num(d.sys)+' sys':'')],
   [t('Full model','Tam model'),supported?num(d.full):'—'],
   [t('Model / observation','Model / gözlem'),supported?num(d.ratio):'—'],
   ['Bose · 0.02 ≤ w ≤ 0.60',supported?num(d.shared):'—'],
   [t('Ideal VQE · same window','İdeal VQE · aynı aralık'),supported?num(d.vqe):'—'],
   [t('Aer mean · same window','Aer ort. · aynı aralık'),supported?num(d.mean):'—']
  ];
  $('band-values').replaceChildren(...list.map(([name,value])=>{
   const div=document.createElement('div'),dt=document.createElement('dt'),dd=document.createElement('dd');
   dt.textContent=name;dd.textContent=value;div.append(dt,dd);return div;
  }));
  put('band-comment',radio?t('The radio comparison uses the point source at d and sky brightness in a 1 sr beam. The source flux density scales as 1/d².',
   'Radyoda d uzaklığındaki tek kaynağı 1 sr içindeki gökyüzü arka planıyla karşılaştırıyorum. Kaynağın akı yoğunluğu 1/d² ile ölçekleniyor.'):
   t('Gamma rays use a population at 10¹²–10¹⁴ kg. Distance d only affects the point source. The EGRET preview uses the regional fit.',
   'Gama ışınları için 10¹²–10¹⁴ kg aralığında bir topluluk kullanıyorum. d yalnızca tek kaynağı etkiliyor. EGRET önizlemesi bölgesel uyumu kullanıyor.'));
  const bounds=O.limits(m);
  put('lab-lens','OGLE · '+num(m/O.solar)+' M☉ · '+(!bounds?t('outside the published mass range','yayımlanmış kütle aralığının dışında'):
   bounds[0]>=1?t('no restrictive limit','kısıtlayıcı sınır yok'):'f₉₅ = '+num(bounds[0])+' ('+num(100*bounds[0])+'%)'));
  const query=new URLSearchParams({mass:String(m),fraction:String(frac),z:String(z),shots:String(shots),instrument,point:String(i)});
  const transferable=geometryOK&&distance>=.01&&distance<=1e5;
  if(transferable)query.set('dist',String(distance));
  const rounded=10**(Math.round(Math.log10(distance)*100)/100);
  put('band-transfer',transferable?
   t('The full observatory uses the nearest distance on its logarithmic slider','Gözlemevinin logaritmik sürgüsünde en yakın uzaklık')+' · '+num(rounded)+' pc.':
   t('Distance is outside the observatory slider or the far field. Its radio view will open at 1 pc. The lab keeps your original input.','Uzaklık gözlemevi sürgüsünün veya uzak alanın dışında. Radyo görünümü 1 pc ile açılır. Laboratuvarda girdiğin değer korunur.'));
  $('band-open').href=$('sk-observatory').href=base+'?'+query+'#results';
 }
 window.addEventListener('skymass',render);
 for(const id of ['observer-distance','observer-unit','lab-shots','lab-instrument'])$(id).addEventListener('input',render);
 for(const button of document.querySelectorAll('[data-band]'))button.onclick=()=>{
  $('lab-instrument').value='auto';
  window.dispatchEvent(new CustomEvent('particlemass',{detail:{kg:O.examples[button.dataset.band]}}));
 };
})();
