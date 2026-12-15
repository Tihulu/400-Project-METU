// SPDX-License-Identifier: AGPL-3.0-only
;(()=>{
'use strict';
const $=id=>document.getElementById(id),put=(id,val)=>$(id).textContent=val;
const tr=document.documentElement.lang==='tr',t=(en,turkish)=>tr?turkish:en;
const num=(n,k=8)=>Number(n.toPrecision(k)).toString().replace('.',tr?',':'.');
const opt=(id,values,current)=>{for(const n of new Set(values))$(id).add(new Option(num(n),n));$(id).value=current};
const row=cells=>{const el=document.createElement('tr');for(const text of cells)el.insertCell().textContent=text;return el};
const median=values=>{const a=values.sort((x,y)=>x-y);return (a[Math.floor((a.length-1)/2)]+a[Math.floor(a.length/2)])/2};
const v=id=>+$(id).value;
const {targets,solver,lc,thermal,squeeze,fixed,modern}=study.checks;
opt('audit-m',targets.map(r=>r[0]),5);
opt('lc-q',lc.map(r=>r.q),4);
opt('check-grid',fixed.map(r=>r.n),16);
opt('check-shots',modern.map(r=>r.shots),64);
opt('pair-w',squeeze.map(r=>r.w),.02);
opt('pair-steps',squeeze.map(r=>r.steps),8);
const ids=['audit-m','audit-dir','audit-r','op-regime','lc-q','pur-time','check-grid','check-shots','pair-w','pair-q','pair-steps','pair-budget'];
const initial=new URLSearchParams(location.search);
const defaults=Object.fromEntries(ids.map(id=>[id,$(id).value]));
for(const id of ids){
 const raw=initial.get(id);
 if(raw!==null&&($(id).options?Array.from($(id).options).some(o=>o.value===raw):Number.isFinite(+raw)))$(id).value=raw;
}
window.addChecks=url=>{
 for(const id of ids)if($(id).value!==defaults[id])url.searchParams.set(id,$(id).value);
};
const labels={
 fixed:t('Eq. 5 · s','Denklem 5 · s'),once:t('Eq. 12 · 2s','Denklem 12 · 2s'),
 half:t('Only /2 · ∏s','Yalnız /2 · ∏s'),old:t('Old 2022 code · 2∏s','Eski 2022 kodu · 2∏s'),
 slice:t('Spatial slice · ψ⁻⁴','Uzaysal kesit · ψ⁻⁴')
};
function audit(){
 const M=v('audit-m'),r=(1+v('audit-r'))/10,dir=$('audit-dir').value;
 const items=targets.filter(d=>d[0]===M&&Math.abs(d[1]-r)<1e-8&&(d[3]==='local'||d[3]===dir));
 const psi=1+M/(2*r);
 put('audit-rvalue',num(r));
 put('audit-info','M = '+M+' · r = '+num(r)+' · s = '+num(psi**.25/2)+' · '+t('step','adım')+' '+items.find(d=>d[2]==='old')[4]+'/39');
 $('audit-results').replaceChildren(...Object.entries(labels).map(([id,label])=>{
  const d=items.find(a=>a[2]===id);return row([label,...d.slice(5).map(x=>num(x,9))])
 }));
 put('audit-note',M===0?
  t('At zero mass ψ = 1 and s = ½ at every radius. Each loop step halves the historical energy again. Reverse the order to see the dependence on step number.','Kütle sıfırken her yarıçapta ψ = 1 ve s = ½. Eski döngünün her adımı enerjiyi bir kez daha yarıya indiriyor. Sırayı ters çevirip adım sayısının etkisini görebilirsin.'):
  t('Increasing r lowers the exact Eq. 5 and 12 energies. The inverse metric in the last row gives the opposite trend at fixed canonical momentum.','r büyüdükçe 5. ve 12. denklemin kesin enerjileri düşüyor. Son satırdaki ters metrik, kanonik momentum sabitken ters yönde bir değişim veriyor.'));
}
function optStats(){
 const group=solver.filter(a=>a[0]===$('op-regime').value);
 const rows=Array.from(new Set(group.map(a=>a[1])),method=>{
   const g=group.filter(a=>a[1]===method);
   return [method,median(g.map(a=>a[2])),median(g.map(a=>Math.abs(a[3]-Math.PI/16))),g.filter(a=>a[2]<=Math.PI/1600).length];
 }).sort((a,b)=>a[1]-b[1]);
 $('op-rows').replaceChildren(...rows.map(([name,a,b,c])=>row([name,num(a,6),num(b,6),c+'/10'])));
}
function widths(){
 const k=lc.find(r=>r.q===v('lc-q')),g=fixed.find(r=>r.n===v('check-grid')),s=modern.find(r=>r.shots===v('check-shots'));
 put('lc-results','N = '+k.dimension+' · E₀(K) = '+num(k.energy,10)+' · ‖Kψ − Eψ‖ = '+num(k.residual,4));
 put('pur-value','τ = '+num(v('pur-time'))+' · '+t('left pair','soldaki çift')+' = '+num(1-.5*Math.sin(Math.PI*v('pur-time')/8)**2)+' · '+t('all four','dördü birlikte')+' = 1');
 put('grid-values',t('Proper distance','Öz uzaklık')+' · '+num(g.proper,11)+' / '+t('areal radius','alan yarıçapı')+' · '+num(g.areal,11));
 put('sqd-values','SQD · |ΔE| = '+num(s.sqd_err,5)+' / '+t('adaptive','uyarlamalı')+' · '+num(s.active_err,5));
}
function pairs(){
 const w=v('pair-w'),s=squeeze.find(r=>r.w===w&&2*r.bits===v('pair-q')&&r.steps===v('pair-steps'));
 put('pair-results','⟨n⟩ · '+t('circuit','devre')+' '+num(s.n_circuit)+' · '+t('finite generator','sonlu üreteç')+' '+num(s.n_generator)+' · '+t('thermal cutoff','ısıl kesim')+' '+num(s.n_cutoff)+' · Bose '+num(s.n_exact));
 const names={direct:t('Direct','Doğrudan'),rotosolve:'Rotosolve',parallel:t('Parallel Rotosolve','Paralel Rotosolve'),shift_gd:t('Shift gradient','Parametre kaydırma'),spsa:'SPSA'};
 $('pair-rows').replaceChildren(...thermal.filter(a=>a[0]===w&&(!a[2]||a[2]===v('pair-budget'))).map(a=>row([names[a[1]],num(a[3],5),num(a[4],5),a[5]+'/64'])));
}
for(const id of ids)$(id).addEventListener('input',()=>{
 (id.startsWith('audit')?audit:id==='op-regime'?optStats:id.startsWith('pair')?pairs:widths)();
 window.dispatchEvent(new Event('lablink'));
});
for(const [id,m] of [['audit-zero',0],['audit-original',5]])$(id).onclick=()=>{$('audit-m').value=m;$('audit-m').dispatchEvent(new Event('input'))};
audit();optStats();widths();pairs();
})();
