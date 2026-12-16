// SPDX-License-Identifier: AGPL-3.0-only
// VQE Lab 16b. Only the shot planner makes new predictions. No remote backend.
;(()=>{
'use strict';
const D=window.PHYS400Budget, root=document.querySelector('#optimizer-lab');
const $=id=>document.getElementById('vb-'+id), num=id=>Number($(id).value);
const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en, locale=t('en-US','tr-TR');
const g='#85e5d4',b='#93c1ff',a='#ffbb7a',p='#daa5fc',gray='#b3c9d6';
const n=(x,d=5)=>x!==0&&Math.abs(x)<.0001?x.toExponential(2).replace('.',t('.',',')):x.toLocaleString(locale,{maximumSignificantDigits:d});
const integer=x=>x.toLocaleString(locale);
const pct=x=>(tr?'%':'')+n(100*x)+(tr?'':'%');
const text=(x,y,t,anchor='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'">'+t+'</text>';
const line=(x,y,u,v,c='#2f4655',dash='')=>'<path d="M'+x+' '+y+' L'+u+' '+v+'" stroke="'+c+'" stroke-dasharray="'+dash+'"/>';
const dot=(x,y,r,c,title)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'"><title>'+title+'</title></circle>';
const svg=(id,w,h,s,label)=>$(id).innerHTML='<svg role="img" aria-label="'+label+'" viewBox="0 0 '+w+' '+h+'">'+s+'</svg>';
function facts(id,arr){$(id).innerHTML=arr.map(([k,v])=>'<div><span>'+k+'</span><strong>'+v+'</strong></div>').join('')}
function table(id,arr,rows,win=-1){$(id).innerHTML='<table><thead><tr>'+arr.map(t=>'<th>'+t+'</th>').join('')+'</tr></thead><tbody>'+rows.map((r,i)=>'<tr class="'+(win===i?'win':'')+'">'+r.map(t=>'<td>'+t+'</td>').join('')+'</tr>').join('')+'</tbody></table>'}
function legend(id,series){$(id).innerHTML=series.map(([name,color])=>'<span><i style="background:'+color+'"></i>'+name+'</span>').join('')}
function plot(id,labels,series,log=true,cap=0,scatter=false,target=null,at=-1){
 const W=Math.max(226,$(id).clientWidth),H=270,L=W<450?47:70,R=W-21,Y=H-35,top=18,xx=j=>L+j*(R-L)/(labels.length-1);
 const ys=series.flatMap(x=>x[2]);let mn=log?Math.floor(Math.log10(Math.min(...ys))):0,mx=log?Math.ceil(Math.log10(Math.max(...ys))):(cap||Math.max(...ys,target||0)*1.12);
 const yy=v=>Y-(Y-top)*((log?Math.log10(v):v)-mn)/(mx-mn);
 let s='',step=log?Math.max(1,Math.ceil((mx-mn)/6)):mx/4;
 for(let h=mn;h<mx+1e-12;h+=step){const val=log?10**h:h,y=yy(val);s+=line(L,y,R,y)+text(L-7,y+4,log?'1e'+h:n(val,2),'end')}
 labels.forEach((v,j)=>{if(!scatter||j===0||j===23||(j+1)%4===0)s+=text(xx(j),H-11,v)});
 if(target!==null)s+=line(L,yy(target),R,yy(target),a,'5 4');
 if(at>=0)s+=line(xx(at),top,xx(at),Y,gray,'3 4');
 series.forEach(([name,color,ar],i)=>{
  if(!scatter)s+='<polyline stroke="'+color+'" stroke-width="2.2" fill="none" points="'+ar.map((v,j)=>xx(j)+','+yy(v)).join(' ')+'"/>';
  ar.forEach((v,j)=>s+=dot(xx(j)+(scatter?(i-.5)*4:0),yy(v),scatter?3.2:(i===0?5:3.6),color,name+' · '+labels[j]+' → '+n(v,6)));
 });svg(id,W,H,s,series.map(r=>r[0]).join(', '));
}


const method=t('Method','Yöntem');
function poster(){
 const mode=$('pm').value, data=D.poster[mode],lim=Math.PI/16*num('pt');
 const best=data[0], hit=o=>o.all.filter(y=>y<=lim).length;
 facts('pf',[[t('Lowest median gap','En düşük ortanca hata'),best.name],[t('Median ΔE','Ortanca ΔE'),n(best.gap,6)],[t('Within tolerance','Hedefi tutturan koşu'),hit(best)+' / 10']]);
 const W=Math.max(222,$('pg').clientWidth),L=W<540?107:159,R=W-13,H=287,min=mode==='ideal'?-14:-4,max=1,xx=v=>L+(Math.log10(v)-min)*(R-L)/(max-min);
 let s='';
 for(let i=min;i<=max;i+=Math.max(1,Math.ceil((max-min)/(W<530?3:7))))s+=line(xx(10**i),8,xx(10**i),251)+text(xx(10**i),274,'1e'+i);
 s+=line(xx(lim),8,xx(lim),251,a,'4 4');
 data.forEach((v,j)=>{const y=28+40*j;
 s+=text(L-8,y+4,v.name,'end')+line(L,y,R,y,'#2c4151');
 v.all.forEach((val,i)=>s+=dot(xx(val),y+(i%2===0?-8:8),3.1,'#93a7ba',t('Seed ','Tohum ')+v.seeds[i]+' · ΔE '+n(val,6)));
 s+=dot(xx(v.gap),y,6,j?b:g,t('Median ','Ortanca ')+n(v.gap,6))});
 svg('pg',W,H,s,t('Final gaps for six optimizers','Altı yöntem için enerji hataları'));
 table('pT',[method,t('Median ΔE','Ortanca ΔE'),t('Hits','Başarı'),t('Median calls','Ortanca çağrı'),t('Median training shots','Ortanca eğitim ölçümü')],data.map(v=>[v.name,n(v.gap,5),hit(v)+'/10',n(v.calls),integer(v.budget)]),0);
 $('pinfo').textContent=mode==='sampled'?t('The median gap with SPSA was 12.6 times the Rotosolve gap. Sampling noise can obscure the small energy differences used by ordinary SLSQP.','SPSA’nın ortanca hatası Rotosolve’un 12,6 katı. Örnekleme belirsizliği SLSQP’nin sayısal türev için kullandığı küçük enerji farklarını örtebilir.'):t('SLSQP resolved small energy differences. Switching to sampled training changes the ranking.','SLSQP küçük enerji farklarını çözebildi. Sınırlı sayıda ölçümle eğitime geçtiğimde sıralama değişiyor.');
}
function shell(){
 const x=Object.keys(D.shell).sort((a,b)=>a-b)[num('xx')], vals=D.shell[x],q=num('qq'),v=vals[q-3];$('xr').value=x.replace('.',t('.',','));
 const se=[[t('Grid difference','Izgara farkı'),b,'grid'],[t('Two modes','İki mod'),a,'two'],[t('Four modes','Dört mod'),g,'four'],['Aer RMSE',p,'aer']].map(([l,c,k])=>[l,c,vals.map(z=>z[k])]);
 facts('sf',[[t('Grid','Izgara'),2**q+t(' sites',' nokta')],[t('Grid minimum','Izgara minimumu'),n(v.exact,10)],[t('Ideal four-mode error','Dört modlu ideal hata'),n(v.four,4)]]);
 plot('sg',vals.map(o=>o.q),se,true,0,false,null,q-3);legend('sl',se);
 $('sinfo').textContent=t('Two to four modes reduces the ideal error by a factor of ','İki moddan dört moda geçince ideal hatadaki küçülme katsayısı ')+n(v.two/v.four,3)+t('. Grid difference ','. Izgara farkı ')+n(v.grid,4)+', Aer RMSE '+n(v.aer,4)+'. '+(v.aer>v.grid?t('I would try more shots first.','Burada önce ölçüm sayısını artırmayı sınardım.'):t('I would test a finer grid with a classical solver first.','Önce daha ince bir ızgaranın etkisini klasik çözücüyle sınardım.'));
 table('sT',[method,t('Minimum','En az'),t('Median','Ortanca'),t('Maximum','En çok')],[['Rotosolve',...D.calls.roto],['Shift-SLSQP',...D.calls.slsqp],['COBYLA',...D.calls.cobyla]],0)
}
function thermal(){
 const budget=num('tb'),k=$('tm').value,v=D.thermal.filter(r=>r.budget===budget);
 const names={parallel:t('Parallel Rotosolve','Paralel Rotosolve'),rotosolve:t('Sequential Rotosolve','Sıralı Rotosolve'),spsa:'SPSA',shift_gd:t('Shift gradient','Kaydırmalı gradyan')};
 const ws=[...new Set(v.map(o=>o.w))].sort((a,b)=>a-b);
 const rr=Object.keys(names).map((m,i)=>[names[m],[g,b,a,p][i],ws.map(w=>v.find(z=>z.w===w&&z.method===m)[k])]);
 plot('tg',ws.map(w=>n(w)),rr);legend('tl',rr);
 table('tT',[method,t('Settings × shots','Ayar × ölçüm'),...ws.map(x=>'w = '+n(x))],rr.map(([m,c,r])=>{let u=v.find(o=>names[o.method]===m);return [m,u.settings+' × '+integer(u.shots_per_setting),...r.map(z=>n(z,4))]}));
 const count=ws.filter((w,i)=>rr[0][2][i]===Math.min(...rr.map(r=>r[2][i]))).length;
 $('tinfo').textContent=t('Parallel Rotosolve had the lowest median error at ','Paralel Rotosolve, ')+count+t('/5 frequencies. It uses 9 settings instead of 27 and gives each three times the shots. This depends on the independent pairs.','/5 frekansta en düşük ortanca hatayı verdi. 27 yerine 9 ayar kullandığı için aynı bütçede her ayara üç kat fazla ölçüm düşüyor. Bu avantaj bağımsız çiftlerin yapısına bağlı.');
}
function peak(){
 const v=D.peak.find(z=>z.S===num('ps')),S=v.S;
 facts('kf',[[t('Bose mean','Bose ortalaması'),n(v.bose,7)],[t('Total shots · VQE','VQE toplam ölçüm'),integer(10*S)],[t('Total shots · direct','Doğrudan toplam ölçüm'),integer(S)]]);
 const se=[[t('Parallel Rotosolve','Paralel Rotosolve'),b,v.vqe.all],[t('Direct preparation','Doğrudan hazırlama'),g,v.direct.all]];
 plot('kg',v.vqe.all.map((x,j)=>j+1),se,false,0,true,v.bose);legend('kl',se.concat([[t('Bose target','Bose hedefi'),a]]));
 table('kT',[method,t('Mean','Ortalama'),t('Median absolute error','Ortanca mutlak hata'),'RMSE',t('Vacuum only','Yalnız vakum')],['vqe','direct'].map((k,i)=>[se[i][0],n(v[k].mean),n(v[k].mad),n(v[k].rmse),v[k].all.filter(x=>x===0).length+'/24']));
 $('kinfo').textContent=t('Direct preparation has RMSE ','Doğrudan hazırlamanın RMSE değeri ')+n(v.direct.rmse)+t(', against ',', VQE’nin ')+n(v.vqe.rmse)+t(' for VQE. I can prepare the control directly because I already know the thermal law. A problem with an unknown optimum calls for a separate test.','. Isıl dağılımı bildiğim için kontrol durumunu doğrudan hazırlayabiliyorum. Optimumun bilinmediği bir problemde ayrıca sınamak gerekir.');
}
let csv='';
function plan(){
 const w=num('ww'),conf=num('cc'),q=Math.exp(-8*Math.PI*w),log0=Math.log1p(-q)-Math.log1p(-(q**8)),need=Math.ceil(Math.log1p(-conf)/log0),M=num('mass'),S=num('planS'),f=w*299792458**3/(2*Math.PI*1.3271244e20*M);
 const z=D.fixed.filter(v=>v.w===w),theory=z.map(v=>32*Math.exp(log0*v.S));
 const levels=Array.from({length:8},(_,k)=>k), expected=fn=>levels.reduce((sum,k)=>sum+fn(k)*q**k*Math.exp(log0),0);
 const mean=expected(k=>k),variance=expected(k=>(k-mean)**2),eps=num('rel'),prec=Math.ceil(variance/(eps*mean)**2);
 const valid=$('mass').validity.valid&&$('planS').validity.valid;
 $('download').disabled=!valid;
 if(valid){
 $('out').innerHTML='<div id="vb-zf" class="vb-facts"></div><p class="vb-find" id="vb-stats"></p>';
 facts('zf',[[t('At least one excitation','En az bir uyarılma')+' · '+pct(conf),integer(need)],[t('Relative RMSE','Bağıl RMSE')+' · '+pct(eps),integer(prec)],[t('Physical frequency','Fiziksel frekans'),n(f,6)+' Hz']]);
 $('stats').textContent=t('For ','Seçilen ')+integer(S)+t(' shots, excitation probability ',' ölçümde uyarılma olasılığı ')+pct(-Math.expm1(log0*S))+t(', relative RMSE ',', bağıl RMSE ')+pct(Math.sqrt(variance/S)/mean)+t(' and mean occupation ',', ortalama doluluk ')+n(mean,7)+'. '+(S>=need?t('Excitation target met.','Olasılık hedefine ulaştın.'):t('Shots still needed for the excitation target','Olasılık hedefine kalan ölçüm')+' · '+integer(need-S)+'.')+' '+(S>=prec?t('Precision target met.','Hassasiyet hedefine ulaştın.'):t('More shots needed for precision','Hassasiyet hedefine kalan ölçüm')+' · '+integer(prec-S)+'.');
 }else $('out').textContent=t('Enter a mass of 10–10¹² solar masses and an integer shot count between 1 and 10¹².','Kütleyi 10 ile 10¹² arasında gir. Ölçüm sayısı 1 ile 10¹² arasında bir tam sayı olmalı.');
 function apply(s){$('planS').value=String(s);plan();sync()}
 $('use').onclick=()=>apply(need);
 $('precise').onclick=()=>apply(prec);
 const se=[[t('Theory','Kuramsal beklenti'),b,theory],[t('Recorded Aer batches','Aer kaydı'),g,z.map(v=>v.zero)]];
 plot('zg',z.map(v=>integer(v.S)),se,false,32);legend('zl',se);
 table('zT',[t('Shots','Ölçüm'),t('Expected empty','Beklenen boş okuma'),t('Observed empty','Gözlenen boş okuma'),t('Mean occupation','Ortalama doluluk')],z.map((v,i)=>[integer(v.S),n(theory[i],4),v.zero+' / 32',n(v.mean,6)]));
 csv='M_solar,w,frequency_Hz,probability_target,minimum_shots,relative_rmse_target,precision_shots,chosen_shots,p_excited_chosen,relative_rmse_chosen,recorded_shots,batches,expected_all_vacuum,recorded_all_vacuum,mean_aer,vqe_mean,bose_mean\n'+z.map((v,i)=>[M,w,f,conf,need,eps,prec,S,-Math.expm1(log0*S),Math.sqrt(variance/S)/mean,v.S,32,theory[i],v.zero,v.mean,v.vqe,v.bose].join(',')).join('\n')+'\n'
}
$('download').onclick=()=>{const l=document.createElement('a');l.href=URL.createObjectURL(new Blob([csv],{type:'text/csv;charset=utf-8'}));l.download='PHYS400-shot-plan.csv';l.click();setTimeout(()=>URL.revokeObjectURL(l.href),1500)};
const nav=[...root.querySelectorAll('.vb-nav a')], panels=[...root.querySelectorAll('article')], renders=[poster,shell,thermal,peak,plan];
const fields=[...root.querySelectorAll('input,select')],defaults=fields.map(el=>el.value),initial=new URLSearchParams(location.search);
fields.forEach((el,i)=>{
 const v=initial.get(el.id);
 if(!v||v.length>32)return;
 if(el.options){if([...el.options].some(o=>o.value===v))el.value=v}
 else if(/^[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/.test(v)&&Number.isFinite(+v)){
   el.value=v;if(!el.validity.valid||+v!==+el.value)el.value=defaults[i];
 }
});
const previous=window.courseParams;
window.courseParams=u=>{
 if(previous)previous(u);
 fields.forEach((el,i)=>{if(el.value!==defaults[i]&&el.validity.valid&&el.value)u.searchParams.set(el.id,el.value)});
};
function sync(){window.dispatchEvent(new Event('lablink'))}
let index=0;
function selectPanel(scroll=false){
 const next=nav.findIndex(a=>a.hash===location.hash);
 if(next>=0)index=next;
 panels.forEach((el,i)=>{el.hidden=i!==index;nav[i].setAttribute('aria-current',i===index?'true':'false')});
 const after=nav[index+1];$('next').href=after?after.hash:'#synthesis';
 $('next').textContent=(after?after.textContent:t('17 · Discussion','17 · Tartışma'))+' →';
 renders[index]();
 if(scroll&&next>=0)root.scrollIntoView({block:'start'});
}
root.addEventListener('input',()=>{renders[index]();sync()});
function reset(){fields.forEach((el,i)=>el.value=defaults[i]);renders[index]();sync()}
$('reset').onclick=reset;
document.getElementById('reset-all').addEventListener('click',reset);
window.addEventListener('resize',()=>renders[index]());
window.addEventListener('hashchange',()=>selectPanel(true));
selectPanel();
window.addEventListener('DOMContentLoaded',()=>{sync();if(nav.some(a=>a.hash===location.hash))requestAnimationFrame(()=>selectPanel(true))});
})();
