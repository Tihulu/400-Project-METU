// SPDX-License-Identifier: AGPL-3.0-only
;(()=>{
'use strict';
const $=id=>document.getElementById(id), tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
const put=(id,v)=>$(id).textContent=v, val=id=>+$(id).value;
const num=(n,k=7)=>Number(n.toPrecision(k)).toString().replace('.',tr?',':'.');
const fmt=n=>n.toExponential(5).replace('.',tr?',':'.');
const fire=id=>$(id).dispatchEvent(new Event('input',{bubbles:true}));
const params=new URLSearchParams(location.search);
const ptFields=['particle','mass','kg','m0','mode','p','t','ray','scale','unit','r'].map(key=>'pt-'+key);
const fields=ptFields.concat(['qp-k','qp-box','qp-shots','qp-seed','qsky-w','qsky-shots','qsky-seed','observer-unit','observer-distance','lab-shots','lab-instrument','mo-d','mo-w','mo-s']);
const defaults=Object.fromEntries(fields.map(id=>[id,$(id).value]));
const skyFields=['skyMass','skyBin','skyFit','skyZ','skyF','skyAxis'];
const key=id=>id==='pt-particle'?'ptParticle':id;
let skyParams=params;
function restore(id){
 const raw=params.get(key(id)),el=$(id);
 if(raw===null||raw.length>48)return false;
 if(el.options){
   if(!Array.from(el.options).some(o=>o.value===raw))return false;
   el.value=raw;
 }else{
   if(!/^[+-]?(?:\d+(?:[.,]\d*)?|[.,]\d+)(?:[eE][+-]?\d+)?$/.test(raw))return false;
   const n=Number(raw.replace(',','.'));
   if(!Number.isFinite(n))return false;
   const old=el.value;
   el.value=String(n);
   if(!el.validity.valid){el.value=old;return false}
 }
 return true;
}
fields.slice(ptFields.length).forEach(restore);
window.restoreParticle=()=>{ptFields.slice(0,-1).forEach(restore);return restore('pt-r')};
window.courseParams=url=>{
 window.addChecks(url);
 for(const id of fields){
  const el=$(id);
  if(el.value===defaults[id]&&!(id==='pt-p'&&$('pt-particle').value==='photon'))continue;
  if((el.options||Number.isFinite(Number(el.value.replace(',','.'))))&&el.value!==''&&el.validity.valid&&el.value.length<=48&&el.getAttribute('aria-invalid')!=='true')
   url.searchParams.set(key(id),el.options?el.value:el.value.replace(',','.'));
 }
 for(const id of skyFields)if(skyParams.has(id))url.searchParams.set(id,skyParams.get(id));
};
function sync(){if(window.courseReady)window.dispatchEvent(new Event('lablink'))}
window.addEventListener('skysettings',e=>{skyParams=new URLSearchParams(e.detail);align();sync()});
const species=[
 ['electron',510998.95069],['proton',938272089.43],['neutron',939565421.94],['muon',105658375.5]
];
const nameOf=id=>Array.from($('pt-particle').options).find(o=>o.value===id).text;
let point=null,wallIndex=null;
const shellRatio=i=>window.PhysData.shell[4][i].x/2;
function handoff(){
 const current=shellRatio(val('wall'));
 wallIndex=null;
 if(point&&point.x>=1.1-1e-10&&point.x<=5+1e-10)
    wallIndex=Math.min(39,Math.max(0,Math.round((point.x-1.1)*10)));
 $('set-wall').disabled=wallIndex===null;
 const preview=wallIndex===null?t('The shell covers 1.1 ≤ R/Rₛ ≤ 5.','Kabuk 1,1 ≤ R/Rₛ ≤ 5 aralığını kapsıyor.'):
  t('Nearest saved radius','En yakın kayıtlı yarıçap')+' · R/Rₛ = '+num(shellRatio(wallIndex))+' → Rᵢₙ/M = '+num(2*shellRatio(wallIndex))+'.';
 put('position-link',t('Wall now','Mevcut iç duvar')+' · R/Rₛ = '+num(current)+'. '+preview+' '+
  t('Only the radius ratio transfers to the shell.','Kabuğa yalnızca yarıçap oranı aktarılır.'));
}
window.addEventListener('shellchange',handoff);
window.addEventListener('particlestate',e=>{
 point=e.detail;
 $('same-valid').hidden=!point;
 handoff();
 if(!point){put('same-place',t('Check the position and inputs above.','Yukarıdaki konumu ve ayarları kontrol et.'));return}
 const a=point.alpha;
 put('same-place','R/Rₛ = '+num(point.x,12)+' · R − Rₛ = '+num(point.gap)+' m · D = '+num(point.proper)+' m · α = '+num(a,9));
 const rows=species.slice();
 if($('pt-particle').value==='custom'&&point.m>0)rows.push(['custom',point.m]);
 $('mass-rows').replaceChildren(...rows.map(([id,mass])=>{
   const row=document.createElement('tr'),heading=document.createElement('th');
   heading.scope='row';heading.textContent=nameOf(id);row.append(heading);
   if(id===$('pt-particle').value)row.className='chosen-species';
   const m=mass/1e6;
   for(const v of [m,m*a,m/a,m]){const cell=row.insertCell();cell.textContent=num(v,8)}
   return row;
 }));
 put('light-test',t('Incoming photon with','Gelen foton için')+' H∞ = 1 eV → E(loc) = 1/α = '+num(1/a,8)+' eV. '+
    t('For each massive species the local infall speed is','Her kütleli parçacık için yerel düşüş hızı')+' |v|/c = √(Rₛ/R) = '+num(1/Math.sqrt(point.x))+'.');
 sync();
});
$('use-wall').onclick=()=>{
 $('pt-unit').value='ratio';$('pt-r').value=String(shellRatio(val('wall')));fire('pt-r');
};
$('set-wall').onclick=()=>{
 if(wallIndex===null)return;
 $('wall').value=wallIndex;
 const found=species.find(([id])=>id===$('pt-particle').value);
 if(found)$('dparticle').value=String(found[1]);
 fire('wall');location.hash='geometry';
};
let light=null;
function flux(){
 const scale={km:1e3,au:149597870700,pc:3.0856775814913673e16}[$('observer-unit').value];
 const d=val('observer-distance')*scale;
 const valid=$('observer-distance').validity.valid&&d>0;
 $('double-d').disabled=!valid||val('observer-distance')>5e29;
 $('half-d').disabled=!valid||val('observer-distance')<2e-20;
 const rs=light?2*6.67430e-11*light.mass/299792458**2:0;
 if(!light||!valid||d<100*rs){
  put('detector-value','—');
  put('detector-note',!light||!valid?t('Enter a positive distance and valid mass.','Geçerli bir kütle ve pozitif uzaklık gir.'):
   t('I use the far-field estimate only for d ≥ 100 Rₛ. Increase d to at least ','Uzak alan yaklaşımını yalnızca d ≥ 100 Rₛ için kullanıyorum. En az ')+fmt(100*rs/scale)+' '+$('observer-unit').selectedOptions[0].text+t('.',' seç.'));
  return;
 }
 const F=light.rate/(4*Math.PI*d*d);
 put('detector-value','F = '+fmt(light.rate)+' / [4π × ('+fmt(d)+' m)²] = '+fmt(F)+t(' photons m⁻² s⁻¹',' foton m⁻² s⁻¹'));
 put('detector-note',t('At twice this distance','İki kat uzaklıkta')+' · '+fmt(F/4)+t(' photons m⁻² s⁻¹. Integrated over the source table. No energy cut.',' foton m⁻² s⁻¹. Kaynak tablosunun tamamını kullandım. Ek enerji kesimi yok.'));
}
window.addEventListener('labflux',e=>{light=e.detail;flux()});
window.addEventListener('skymass',e=>{if(!e.detail.kg){light=null;flux()}align()});
for(const id of ['observer-distance','observer-unit'])$(id).addEventListener('input',flux);
for(const [id,factor] of [['double-d',2],['half-d',.5]])$(id).onclick=()=>{$('observer-distance').value=Number((factor*val('observer-distance')).toPrecision(14));fire('observer-distance')};
function skyValues(){
 return {smass:val('sk-mass')/1e12,sz:val('sk-z'),sobs:$('sk-fit').value==='region'?'obs':'all',sband:val('sk-bin'),sf:val('sk-f')};
}
function align(){
 const v=skyValues();
 const covered=[1,1.5,2,3,5].includes(v.smass)&&[1,3,5].includes(v.sz)&&v.sf>=-10&&v.sf<=-3&&Math.abs(v.sf*20-Math.round(v.sf*20))<1e-7;
 const same=covered&&Object.entries(v).every(([k,n])=>typeof n==='number'?Math.abs(val(k)-n)<1e-8:$(k).value===n);
 $('from-sky').disabled=!covered||same;
 $('to-sky').disabled=same;
 put('sky-alignment',same?t('Matched mass, redshift cutoff, abundance, fit and energy band.','Kütle, kırmızıya kayma sınırı, bolluk, ön plan uyumu ve bant eşleşiyor.'):
   covered?t('Different selections. Use either button to match them.','Ayarlar farklı. İki düğmeden biriyle eşleştirebilirsin.'):
   t('Step 14 is outside the saved grid. No rounding applied. Send this grid point back to compare.','14. adım kayıtlı ızgaranın dışında. Değerleri yuvarlamadım. Karşılaştırmak için bu noktayı 14. adıma taşı.'));
}
$('from-sky').onclick=()=>{for(const [k,v] of Object.entries(skyValues()))$(k).value=v;fire('sf');align()};
$('to-sky').onclick=()=>{
 for(const [k,v] of Object.entries({mass:val('smass')*1e12,z:val('sz'),f:val('sf'),bin:val('sband'),fit:$('sobs').value==='all'?'all':'region'}))$('sk-'+k).value=v;
 fire('sk-mass');align();location.hash='sky-lab';
};
for(const id of ['smass','sz','sf','sobs','sband'])$(id).addEventListener('input',align);
$('sreset').addEventListener('click',align);
for(const type of ['click','change','input'])document.addEventListener(type,e=>{
 if(e.target.closest('#diagnostics'))sync();
 if(e.target.closest('#particle-lab,#sky-lab,#observation')){align();sync()}
});
const steps=$('courseSteps'),ids=Array.from(steps.options,o=>o.value);
function progress(){
 let current=0;
 for(let i=1;i<ids.length;i++)if($(ids[i]).getBoundingClientRect().top<=Math.max(135,innerHeight*.19))current=i;
 steps.selectedIndex=current;
 $('prevStep').href='#'+ids[Math.max(0,current-1)];
 $('nextStep').href='#'+(ids[current+1]||'top');
 $('nextStep').textContent=current===ids.length-1?'↑':'→';
}
steps.onchange=()=>{location.hash=steps.value;$(steps.value).scrollIntoView()};
let frame=0;
function queue(){if(!frame)frame=requestAnimationFrame(()=>{frame=0;progress()})}
window.addEventListener('scroll',queue,{passive:true});
window.addEventListener('resize',queue);
window.addEventListener('DOMContentLoaded',()=>{
 window.courseReady=true;align();handoff();sync();progress();
 const anchor=$(location.hash.slice(1));
 if(anchor)for(let el=anchor;el;el=el.parentElement)if(el.tagName==='DETAILS')el.open=true;
});
})();
