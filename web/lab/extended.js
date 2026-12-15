// SPDX-License-Identifier: AGPL-3.0-only
;(()=>{
'use strict';
const D=window.PhysData, $=id=>document.getElementById(id), tr=document.documentElement.lang==='tr', t=(a,b)=>tr?b:a;
const put=(id,v)=>$(id).textContent=v, val=id=>+$(id).value;
const pi=Math.PI, avg=a=>a.reduce((s,v)=>s+v,0)/a.length;
const num=(v,d=2)=>Number(v).toFixed(d).replace('.',tr?',':'.').replace('-','−');
const sci=v=>v===0?'0':v.toExponential(3).replace('.',tr?',':'.').replaceAll('-','−');
const pct=v=>(v<0?'−':'')+(tr?'%':'')+num(100*Math.abs(v),3)+(tr?'':'%');
const show=v=>v!==0&&(Math.abs(v)<.0001||Math.abs(v)>1e5)?sci(v):num(v,8);
const fmt=(id,lines)=>$(id).innerHTML=lines.map(([k,v])=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>').join('');
const rng=n=>Array.from({length:n},(_,i)=>i);
const aqua='#7fdfd2', sand='#ffbd7d', sky='#89bcff', lilac='#cfa6ff', pink='#ff8da2',gray='#aec2cd';
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const names=['Rotosolve · 2','Rotosolve · 4','SLSQP · 4','COBYLA · 4','Aer Rotosolve · 4'];
function cycle(id,v){$(id).value=v;$(id).dispatchEvent(new Event('input',{bubbles:true}))}
function choose(id,labels,values=rng(labels.length)){labels.forEach((v,i)=>$(id).add(new Option(v,values[i])))}
function csv(name,rows){
 const a=document.createElement('a');a.download=name+'.csv';
 a.href=URL.createObjectURL(new Blob([rows.map(r=>r.join(',')).join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));a.click();setTimeout(()=>URL.revokeObjectURL(a.href),3000)
}
const tick=(y,d)=>Math.abs(y)<1e-14?'0':(Math.abs(y)>99999||Math.abs(y)<1e-4||d<1e-6?sci(y):num(y,Math.min(8,Math.max(1,1-Math.floor(Math.log10(d))))));
function plot(id,labels,series,sel,onclick,unit,log=false){
 const el=$(id), w=Math.max(235,Math.round(el.clientWidth||480)), narrow=w<450,h=narrow?228:285;
 const l=narrow?77:89,r=w-14,top=30,b=h-34,n=labels.length;
 const ok=v=>Number.isFinite(v)&&(!log||v>0);
 let vals=series.flatMap(s=>s[2].concat(s[4]||[],s[5]||[])).filter(ok);
 const conv=v=>log?Math.log10(v):v;
 if(!log&&series.some(s=>s[3]==='bar'))vals.push(0);
 let low=Math.min(...vals.map(conv)), high=Math.max(...vals.map(conv));
 if(high===low){high+=.5;low-=.5}
 const pad=(high-low)*.075;high+=pad;low-=pad;
 if(log){
  let step=Math.max(1,Math.ceil((high-low)/4));
  high=Math.ceil(high);
  low=high-4*step;
  if(low>Math.min(...vals.map(conv))){step+=1;low=high-4*step}
 }
 const X=i=>l+(r-l)*(i+.5)/n,Y=y=>b-(b-top)*(conv(y)-low)/(high-low);
 const txt=(x,y,v,anchor='middle',c=gray)=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" fill="'+c+'">'+v+'</text>';
 const line=(x,y,z,u,c,extra='')=>'<line x1="'+x+'" x2="'+z+'" y1="'+y+'" y2="'+u+'" stroke="'+c+'" '+extra+'/>';
 let s=txt(l,15,unit,'start'),ticks=4;
 for(let j=0;j<=ticks;j++){
   const k=low+(high-low)*j/ticks, y=b-(b-top)*j/ticks;
   s+=line(l,y,r,y,'#2c4151')+txt(l-7,y+4,log?'10'+String(Math.round(k)).split('').map(v=>v==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[+v]).join(''):tick(k,(high-low)/ticks),'end')
 }
 if(!log&&low<0&&high>0)s+=line(l,Y(0),r,Y(0),'#ced8e2','stroke-dasharray="4 4"');
 const len=Math.min(n,narrow?3:6);
 for(let j=0;j<len;j++){const i=Math.round(j*(n-1)/(len-1));s+=txt(X(i),b+21,labels[i],i===n-1?'end':i===0?'start':'middle')}
 s+=line(X(sel),top-4,X(sel),b,'#e1e9ed','stroke-dasharray="2 4"');
 for(const [name,color,ys,style,bot,up] of series){
   if(style!=='dot'&&style!=='bar'){
    let path='',active=false;ys.forEach((y,i)=>{if(!ok(y)){active=false;return}path+=(active?'L':'M')+X(i)+','+Y(y);active=true});
    s+='<path d="'+path+'" stroke="'+color+'" stroke-width="2.1" fill="none" '+(style==='dash'?'stroke-dasharray="6 4"':'')+'/>'
   }
   ys.forEach((y,i)=>{
      if(!ok(y))return;
      if(bot&&up&&ok(bot[i])&&ok(up[i]))s+=line(X(i),Y(bot[i]),X(i),Y(up[i]),color,'stroke-width="2"');
      if(style==='bar'){const width=(r-l)/n*.74;s+='<rect x="'+(X(i)-width/2)+'" y="'+Y(y)+'" width="'+width+'" height="'+Math.max(0,Y(0)-Y(y))+'" fill="'+color+'" opacity=".65"/>'}
      if(style==='dot'||sel===i)s+='<circle cx="'+X(i)+'" cy="'+Y(y)+'" r="'+(sel===i?4.7:2.6)+'" fill="'+color+'" stroke="#0a1823" stroke-width=".8"><title>'+name+' · '+labels[i]+' · '+show(y)+'</title></circle>'
   })
 }
 el.setAttribute('viewBox','0 0 '+w+' '+h);el.setAttribute('aria-label',unit+' · '+series.map(s=>s[0]).join(' · '));
 el.innerHTML='<g font-size="'+(narrow?10.3:12)+'">'+s+'</g>';
 $(id+'-key').innerHTML=series.map(a=>'<span style="--dot:'+a[1]+'">'+a[0]+'</span>').join('');
 el.onclick=e=>{const box=el.getBoundingClientRect();onclick(Math.max(0,Math.min(n-1,Math.floor(((e.clientX-box.left)*w/box.width-l)/(r-l)*n))))};
}
const qList=[3,4,5,6,7,8],repLabel=(i,n)=>(i+1)+' / '+n;
choose('xq',qList.map(q=>q+' · N = '+2**q),qList);$('xq').value='4';
choose('xm',names);$('xm').value=1;choose('xrep',rng(8).map(i=>repLabel(i,8)));
choose('hrep',[t('16-run mean','16 tekrar ort.'),...rng(16).map(i=>repLabel(i,16))],[-1,...rng(16)]);
choose('sband',D.obs.map(o=>o.lo+'–'+o.hi));
let seed=Number(new URLSearchParams(location.search).get('liveFit')||400)>>>0;
const selectIds=['xq','xm','xread','xview','xrep','hq','hs','hview','hell','hrep','hqw','hqft','hpc','hpw','hpl','hnoise','smass','sz','sobs','sscale','sband','szoom','dview','dparticle','bshots','bround'];
const inputs=['hw','sf','xsite'];
const labDefaults=Object.fromEntries(selectIds.concat(inputs).map(id=>[id,$(id).value]));
const query=new URLSearchParams(location.search);
for(const id of selectIds)if([...$(id).options].some(o=>o.value===query.get(id)))$(id).value=query.get(id);
$('xsite').max=2**val('xq')-1;
for(const id of inputs)if(query.has(id)&&Number.isFinite(+query.get(id)))$(id).value=query.get(id);
window.labParams=u=>{
 if(seed!==400)u.searchParams.set('liveFit',seed);
 for(const id of selectIds.concat(inputs))if($(id).value!==labDefaults[id])u.searchParams.set(id,$(id).value);
 if(window.courseParams)window.courseParams(u);
 return u
};
function syncLink(){if(window.courseReady){window.dispatchEvent(new Event('lablink'));return}$('lang').href=window.labParams(new URL($('lang').href)).href}
function decode(s){const bytes=atob(s);return rng(bytes.length/2).map(i=>bytes.charCodeAt(2*i)+256*bytes.charCodeAt(2*i+1))}
function circuit(t){
 const [a,b,c]=t.map(x=>x/2),x=Math.cos(a),y=Math.sin(a),s=Math.sin(b),v=Math.cos(b),p=Math.cos(c),u=Math.sin(c);
 const A=[x*v,-y*s,x*s,y*v];
 return [p*A[0]-u*A[1],u*A[0]+p*A[1],p*A[2]-u*A[3],u*A[2]+p*A[3]]
}
const distance=R=>Math.sqrt(R*(R-10))+10*Math.acosh(Math.sqrt(R/10));
function geometry(x,n){
 const R=rng(n).map(j=>{let a=5*x,b=a+20;const target=distance(a)+20*(j+1)/(n+1);for(let z=0;z<48;z++){const c=(a+b)/2;if(distance(c)<target)a=c;else b=c}return (a+b)/2});
 return {R,V:R.map(r=>2.5/r**3),T:rng(4).map(j=>2*((n+1)/20)**2*Math.sin((j+1)*pi/(2*(n+1)))**2)}
}
function decodeState(p,q,m,b){
 const row=p.fits[m][b], n=2**q, c=circuit(row.slice(4,7)), counts=decode(row[9]);
 const {R,V,T}=geometry(p.x,n);
 const prob=rng(n).map(j=>2/(n+1)*dot(c,rng(4).map(k=>Math.sin(pi*(k+1)*(j+1)/(n+1))))**2);
 const tv=dot(row[10],T)/1024,kv=dot(c.map(v=>v*v),T),pv=dot(counts,V)/1024;
 return {R,V,T,counts,prob,tv,kv,pv,emp:kv+pv,all:tv+pv,trueMean:kv+dot(prob,V)}
}
window.checkShell=decodeState;
const meanAt=(p,m,k)=>avg(p.fits[m].map(r=>r[k]));
const clip=v=>Math.abs(v)<1e-14?0:v;
const errLabel=t('Error','Hata');
function discussion(q,data,i,m,rd){
 const row=data[i], rel=$('dview').value==='relative';
 $('dq').value=q;$('dx').value=i;put('dxvalue',num(row.x,1));
 const delta=d=>d.exact-d.flat, percent=x=>100*x;
 const start=data[0],last=data.at(-1),chg=(x,y)=>percent(x/y-1);
 const drop=(v)=>t(num(100*v,2)+'%','%'+num(100*v,2));
 const rx=names[m]+' '+t('modes','mod')+' · '+(rd===1?t('analytic T','analitik T'):t('sampled T','ölçülen T'));
 put('dhead','q = '+q+' · N = '+2**q+' · '+(rel?t('Exact grid','Izgara minimumu'):rx+' · Aer 8 × '+(rd===2?'2 × ':'')+'1 024'));
 const series=rel?[
   [t('Total','Toplam'),sky,data.map(d=>chg(d.exact,start.exact))],
   [t('Excess over flat box','Düz kutunun üzerindeki fark'),sand,data.map(d=>chg(delta(d),delta(start)))]
 ]:[
   [t('Exact shift','Kesin fark'),aqua,data.map(delta)],
   [t('VQE state','VQE durumu'),lilac,data.map(d=>meanAt(d,m,0)-d.flat),'dash'],
   [t('Aer mean','Aer ortalaması'),sand,data.map(d=>meanAt(d,m,rd)-d.flat),'dot']
 ];
 plot('dplot',data.map(d=>num(d.x,1)),series,i,j=>cycle('xx',j),rel?'% · Rᵢₙ/M':'ΔE · Rᵢₙ/M');
 put('dmode',rel?t('Each curve starts at its own value at 2.2 M. Switch views for the VQE and Aer comparison.','Her eğrinin başlangıç değeri kendi 2,2 M sonucudur. VQE ve Aer için diğer görünümü seç.'):t('I subtract the same flat-box value from each curve.','Her eğriden aynı düz kutu enerjisini çıkarıyorum.'));
 fmt('dvalues',[[t('Exact grid','Kesin ızgara'),num(row.exact,10)],[t('Flat box','Düz kutu'),num(row.flat,10)],['ΔE',num(delta(row),10)],...(rel?[[t('Total change','Toplamdaki değişim'),pct(row.exact/start.exact-1)],[t('Change in ΔE','ΔE değişimi'),pct(delta(row)/delta(start)-1)]]:[['ΔE · VQE',num(meanAt(row,m,0)-row.flat,10)],['ΔE · Aer',num(meanAt(row,m,rd)-row.flat,10)]])]);
 const a=drop(1-last.exact/start.exact),b=drop(1-delta(last)/delta(start));
 put('drange',t('Full scan · On this '+q+'-qubit grid the total falls by '+a+' between 2.2 M and 10 M. The excess over the flat box falls by '+b+'.','Tüm tarama · '+q+' kübitte 2,2 M’den 10 M’ye giderken toplam enerji '+a+', düz kutunun üzerindeki fark '+b+' azalıyor.'));
 const estimates=row.fits[m].map(r=>r[rd]),mean=avg(estimates),sd=Math.sqrt(estimates.reduce((s,x)=>s+(x-mean)**2,0)/7);
 const below=estimates.filter(v=>v<row.exact).length;
 put('dspread',rx+' · Aer · '+t('Of the eight estimates, '+below+' fell below the grid minimum. Sample standard deviation '+sci(sd)+'. The variational bound applies to each exact state expectation.','Sekiz kestirimden '+below+' tanesi ızgara minimumunun altında. Örnek standart sapması '+sci(sd)+'. Varyasyon ilkesi her durumun kesin beklenen enerjisini sınırlar.')+(m===4?t(' Here the training is repeated too.',' Bu yöntemde eğitim de tekrarlanıyor.'):''));
}
choose('dq',qList.map(q=>q+' · N = '+2**q),qList);
$('dq').oninput=()=>cycle('xq',val('dq'));
$('dx').oninput=()=>cycle('xx',val('dx'));
$('dexample').onclick=()=>{cycle('xq',8);cycle('xm',1);cycle('xread',1);cycle('xx',0);cycle('dview','shift')};

function shell(){
 const q=val('xq'),n=2**q,m=val('xm'),b=val('xrep'),rd=val('xread'),i=val('wall');
 const data=D.shell[q],p=data[i],row=p.fits[m][b],grid=$('xview').value==='grid',err=$('xview').value==='error';
 $('xx').value=i;put('xxval',num(p.x,1));
 const points=grid?qList.map(k=>D.shell[k][i]):data;
 const series=(f)=>points.map(d=>err?f(d)-d.exact:f(d));
 const labels=grid?qList:points.map(d=>num(d.x,1));
 const precise=$('xview').value==='precision';
 const readName=rd===1?t('T analytic','T analitik'):t('T sampled','T ölçülmüş');
 const title=names[m]+' '+t('modes','mod')+'  ·  '+(grid?'q = 3–8 · Rᵢₙ/M = '+num(p.x,1):'q = '+q+' · N = '+n)+'  ·  Aer '+(rd===2?'2 × ':'')+'1 024 · '+readName;
 put('xhead',title);
 if(precise){
   put('xhead',t('State minus grid · logarithmic scale','Durum eksi ızgara · logaritmik ölçek')+' · q = '+q+' · '+names[m]);
   plot('xsweep',labels,[
     ['Rotosolve · 2',sky,data.map(d=>meanAt(d,0,0)-d.exact)],
     ['Rotosolve · 4',aqua,data.map(d=>meanAt(d,1,0)-d.exact)],
     [names[m],sand,data.map(d=>meanAt(d,m,0)-d.exact),'dot']
   ],i,j=>cycle('xx',j),'ΔE · Rᵢₙ/M',true);
 }else plot('xsweep',labels,[
 [err?t('Zero','Sıfır'):t('Exact grid','Kesin ızgara'),aqua,series(d=>d.exact)],
 [t('2,048 sites','2.048 nokta'),lilac,series(d=>d.refined),'dash'],
 [t('Fitted state','Durum ort.'),sand,series(d=>meanAt(d,m,0)),'dot'],
 [t('Aer · mean of 8','Aer · 8 tekrar ort.'),sky,series(d=>meanAt(d,m,rd)),'dot']
 ],grid?q-3:i,j=>cycle(grid?'xq':'xx',grid?j+3:j),(err?'ΔE':'E')+' · '+(grid?'q':'Rᵢₙ/M'));
 const measured=meanAt(p,m,rd),fit=meanAt(p,m,0),diff=measured-p.exact,ref=m===0?meanAt(p,0,0):p.projected;
 fmt('xresult',[[t('Exact grid','Kesin ızgara'),num(p.exact,10)],[t('Fitted state','Durum ortalaması'),num(fit,10)],[t('Aer · mean of 8','Aer · 8 tekrar ort.'),num(measured,10)],['Δ Aer',sci(diff)],['E₂₀₄₈',num(p.refined,10)]]);
 put('xinterpret',precise?t('Here only state energies are plotted. Several four-mode fits can lie on the same line.','Bu grafikte yalnız durum enerjileri var. Dört modlu çözümler aynı çizgide görünebilir.'):diff<0?t('The sample fell below the grid minimum. The exact state mean still obeys the variational bound.','Örnek ortalaması ızgara minimumunun altında. Durumun kesin ortalaması varyasyon sınırını koruyor.'):t('The sampled mean exceeds the grid minimum. Try a different register and separate sampling from resolution.','Örnek ortalaması ızgara minimumunun üstünde. Farklı kübit sayısıyla örnekleme ve çözünürlük etkilerini ayır.'));
 $('xmethods').innerHTML=names.map((name,j)=>{
  const e=meanAt(p,j,0),rmse=Math.sqrt(avg(p.fits[j].map(r=>(r[rd]-p.exact)**2)));
  return '<tr class="'+(j===m?'active':'')+'"><td><button class="link" data-opt="'+j+'">'+name.split(' ·')[0]+'</button></td><td>'+(j?4:2)+'</td><td>'+p.fits[j][0][7]+'</td><td>'+num(e,11)+'</td><td>'+sci(clip(e-p.exact))+'</td><td>'+sci(rmse)+'</td></tr>'
 }).join('');
 $('xmethods').querySelectorAll('button').forEach(el=>el.onclick=()=>cycle('xm',el.dataset.opt));
 put('xmethodnote',t('Select a method in the table. Eight final readouts per row. Only the last row repeats training with shot noise. Errors use this grid, not the fine grid.','Yöntemi tablodan seçebilirsin. Satır başına sekiz son okuma var. Yalnız son satırda eğitim ölçümle sekiz kez tekrarlanıyor. Hataların referansı seçili ızgara.')+'  ·  q = '+q+'  ·  Rᵢₙ/M = '+num(p.x,1));
 put('xangle',names[m]+' · '+repLabel(b,8)+' · (α, β, γ) = ('+row.slice(4,7).map(a=>num(a,7)).join(' / ')+') rad');
 fmt('xgaps',[[t('Optimizer','Optimizer'),sci(clip(fit-ref))],[t('Mode restriction','Mod kısıtı'),sci(clip(ref-p.exact))],[t('Grid · absolute','Izgara · mutlak'),sci(Math.abs(p.exact-p.refined))],[t('Sampling · signed','Örnekleme · işaretli'),sci(measured-fit)]]);
 $('xcsv').onclick=()=>csv('shell-q'+q+'-method'+m,[['q','x','method','repeat','exact','refined','state','hybrid','sampled_both','analytic_T','alpha','beta','gamma','calls','success','shots_per_basis'],...data.flatMap(d=>d.fits[m].map((r,z)=>[q,d.x,names[m],z,d.exact,d.refined,...r.slice(0,9),1024]))]);
 const {counts,prob,R,V,T,tv,kv,pv}=decodeState(p,q,m,b);
 $('xsite').max=n-1;const j=val('xsite');
 put('xhhead',names[m]+' · q = '+q+' · Rᵢₙ/M = '+num(p.x,1)+' · Qiskit Aer · 2 × 1 024');
 plot('xhist',rng(n).map(y=>y+1),[[t('Counts','Sayımlar'),sand,counts,'bar'],[t('Expected counts','Beklenen sayım'),aqua,prob.map(z=>1024*z)]],j,z=>cycle('xsite',z),'j · '+t('shots','ölçüm'));
 put('xbin','j = '+(j+1)+' · |'+j.toString(2).padStart(q,'0')+'⟩ · R = '+num(R[j],5)+' · '+counts[j]+' × '+show(V[j])+' / 1 024 = '+sci(counts[j]*V[j]/1024));
 fmt('xcounts',[[t('Mode counts k = 1…4','Mod sayımı k = 1…4'),row[10].join(' · ')],[t('Analytic T','Analitik T'),num(kv,10)],['T̂',num(tv,10)],['V̂',num(pv,10)],['E'+(b+1)+' · '+readName,num(row[rd],10)]]);
 put('xcalculation','T + V̂ = '+num(kv+pv,10)+'　·　T̂ + V̂ = '+num(tv+pv,10)+'　·　⟨H⟩ = '+num(row[0],10));
 put('xreadnote',t('In this repeat, '+row[10][0]+' of 1,024 mode outcomes were k = 1. Rare higher modes make the sampled kinetic energy jump. The hybrid result reuses the known amplitudes.','Bu tekrarda 1.024 mod ölçümünün '+row[10][0]+' tanesi k = 1 verdi. Nadir üst modlar ölçülen kinetik enerjiyi sıçratabiliyor. Karma sonuç bilinen genlikleri kullanıyor.'));
 $('xcountscsv').onclick=()=>csv('shell-bases-q'+q+'-r'+b,[['basis','index','count','energy','contribution','q','x','method','repeat'],...counts.map((c,z)=>['site',z+1,c,V[z],c*V[z]/1024,q,p.x,names[m],b]),...row[10].map((c,z)=>['mode',z+1,c,T[z],c*T[z]/1024,q,p.x,names[m],b])]);
 liveFit(q,p);
 discussion(q,data,i,m,rd);
 const mc=val('dparticle')/1e6;
 put('denergy','R/M = '+num(p.x,1)+' · '+t('held','sabit')+' '+num(mc*Math.sqrt(1-2/p.x),6)+' MeV · '+t('released at rest at infinity','sonsuzda durgun bırakılan')+' '+num(mc,6)+' MeV');
 put('dsummary',t('Here the gap to the fine grid is ','Bu noktada ince ızgaraya fark ')+sci(Math.abs(p.refined-p.exact))+t(', and the state misses the grid minimum by ','. Durum ortalamasının kendi ızgarasındaki minimuma farkı ')+sci(clip(fit-p.exact))+'. '+t('Compare both with the measured shift ','Ölçüm etkisiyle karşılaştır ')+sci(measured-fit)+'.');
}
let runkey='',state;
function liveFit(q,p){
 const n=2**q, S=val('bshots'), rounds=val('bround'), key=[q,p.x,S,rounds,seed].join('/');
 if(runkey!==key){
  const {V,T}=geometry(p.x,n);
  let stream=seed;
  function rand(){stream=(Math.imul(stream,1664525)+1013904223)>>>0;return stream/4294967296}
  const sin=rng(n).map(j=>rng(4).map(k=>Math.sqrt(2/(n+1))*Math.sin(pi*(k+1)*(j+1)/(n+1))));
  function inspect(t,sample){
   const c=circuit(t),kin=dot(c.map(v=>v*v),T),prob=sin.map(a=>dot(c,a)**2);
   if(!sample)return kin+dot(prob,V);
   let total=0,s=0;
   const breaks=prob.map(v=>(s+=v));
   for(let i=0;i<S;i++){
    const u=rand();let a=0,b=n-1;
    while(a<b){const m=(a+b)>>1;if(breaks[m]>u)b=m;else a=m+1}
    total+=V[a]
   }
   return kin+total/S
  }
  const theta=[0,0,0],steps=[{theta:[...theta],e:inspect(theta,false)}];
  for(let round=0;round<rounds;round++)for(const j of [2,1,0]){
   const trio=[0,pi/2,-pi/2].map(d=>{const t=theta.slice();t[j]+=d;return inspect(t,true)});
   const [e,u,v]=trio;theta[j]+=Math.atan2(v-u,u+v-2*e);
   steps.push({theta:[...theta],e:inspect(theta,false),trio,j})
  }
  state={steps,last:inspect(theta,true)};runkey=key;
 }
 const steps=state.steps;
 $('bindex').max=steps.length-1;
 const i=val('bindex'),thisStep=steps[i];
 put('btitle',t('Browser','Tarayıcı')+' · Rotosolve · q = '+q+' · Rᵢₙ/M = '+num(p.x,1)+' · S = '+S+' · seed '+seed);
 plot('bchart',rng(steps.length),[[t('Exact grid','Izgara minimumu'),aqua,steps.map(()=>p.exact)],[t('After update','Güncellenmiş durum'),sand,steps.map(v=>v.e)]],i,k=>cycle('bindex',k),t('E · angle updates','E · açı güncellemesi'));
 put('bdetail',i===0?t('Initial state · first sine mode','İlk durum · birinci sinüs modu'):['α','β','γ'][thisStep.j]+' = '+num(thisStep.theta[thisStep.j],8)+' rad · (0, +π/2, −π/2) → '+thisStep.trio.map(v=>num(v,9)).join(' / '));
 fmt('bsummary',[[t('Selected step','Seçili adım'),i+' · '+num(thisStep.e,10)],[t('Final state mean','Son durum ort.'),num(steps.at(-1).e,10)],[t('Fresh readout','Yeni ölçüm'),num(state.last,10)],['Δ E',sci(state.last-p.exact)],[t('Total shots','Toplam ölçüm'),S*(rounds*9+1)]])
}
$('bindex').oninput=()=>shell();
$('bfresh').onclick=()=>{seed=crypto.getRandomValues(new Uint32Array(1))[0];shell();syncLink()};
$('bfixed').onclick=()=>{seed=400;shell();syncLink()};
let lev=0;
function thermal(){
 const q=val('hq'), shots=val('hs'),rep=val('hrep'),i=val('hw'), rows=D.thermal[q+'-'+shots],ell=$('hell').value;
 const p=rows[i],d=2**(q/2), power=$('hview').value==='power';
 $('hell').disabled=!power;
 const scale=j=>power?rows[j].w/(2*pi)*D.grey.reduce((s,a,l)=>s+(ell==='all'||+ell===l?(2*l+1)*a[j]:0),0):1;
 const bose=w=>1/Math.expm1(8*pi*w);
 const read=v=>rep<0?avg(v.read):v.read[rep];
 const spectrum=rows.map((r,j)=>[r.w,bose(r.w)*scale(j),r.fit*scale(j),read(r)*scale(j)]);
 put('hwval',num(p.w,2));
 put('hhead','Rotosolve · q = '+q+' · D = '+d+' · Aer '+shots+' × '+(rep<0?16:1)+(power?' · ℓ = '+(ell==='all'?'0–2':ell):''));
 plot('hspectrum',rows.map(r=>num(r.w,2)),[
  [t('Bose law','Bose yasası'),aqua,spectrum.map(r=>r[1])],
  [t('VQE · ideal','VQE · ideal'),lilac,spectrum.map(r=>r[2]),'dash'],
  ['Aer',sand,spectrum.map(r=>r[3]),'dot']],i,n=>cycle('hw',n),(power?'P(w)':'n̄')+' · w');
 fmt('hvals',[['n̄∞',show(bose(p.w))],['n̄ · VQE',show(p.fit)],['n̄ · Aer',show(read(p))],
 [t('Cutoff effect','Kesme etkisi'),pct((p.cut-bose(p.w))/bose(p.w))],
 ...(power?[[t('Transmission Γ','Geçiş Γ')+' · '+(ell==='all'?'0, 1, 2':ell),D.grey.filter((_,k)=>ell==='all'||+ell===k).map(v=>num(v[i],5)).join(' / ')],['P · Aer',sci(read(p)*scale(i))]]:[])]);
 const counts=rng(d).map(k=>rep<0?avg(p.counts.map(r=>r[k])):p.counts[rep][k]);
 const a=Math.exp(-8*pi*p.w), p0=(1-a)/(1-a**d);
 const ex=rng(d).map(k=>p0*shots*a**k);
 lev=Math.min(lev,d-1);
 put('hcharthead','Rotosolve · '+t('Outgoing register','Çıkış yazmacı')+' · '+q/2+' / '+q+' · w = '+num(p.w,2)+' · Aer '+shots);
 plot('hlevels',rng(d),[[rep<0?t('Mean counts','Ortalama sayım'):t('Counts','Sayımlar'),sand,counts,'bar'],[t('Theory','Teori'),aqua,ex]],lev,k=>{lev=k;thermal()},'n · '+t('counts','sayım'));
 put('hselected','n = '+lev+' · Aer '+num(counts[lev],rep<0?3:0)+' · '+t('predicted ','beklenen ')+show(ex[lev]));
 const prob16=Math.exp(16*shots*(Math.log1p(-a)-Math.log1p(-(a**d))));
 put('drad','q = '+q+' · w = '+num(p.w,2)+' · S = '+shots+' · '+t('Probability of all 16 runs being empty','16 tekrarda hep vakum olasılığı')+' '+(prob16===0?'< 10⁻³⁰⁰':prob16<1e-4?sci(prob16*100)+'%':pct(prob16))+' · '+t('observed empty runs','vakum çıkan tekrar')+' '+p.read.filter(x=>x===0).length+'/16.');
 const zeros=p.read.filter(x=>x===0).length;
 put('hzero',t('For one readout the probability of seeing only the vacuum is ','Tek okumada yalnızca vakum görme olasılığı ')+pct(p0**shots)+'. '+zeros+'/16 '+t('runs gave zero. The predicted mean can remain positive.','tekrarda sıfır ölçüldü. Beklenen doluluk pozitif kalabiliyor.'));
 put('hangles','θ = ('+p.theta.map(t=>show(t)).join(' / ')+') rad · max |Δθ| = '+sci(Math.max(...p.theta.map((t,j)=>Math.abs(t-2*Math.atan(Math.exp(-4*pi*p.w*2**j))))))+' rad');
 put('hnote',t('Finite-register prediction ','Sonlu yazmaç tahmini ')+show(p.cut)+'. '+(Math.abs(p.fit/bose(p.w)-1)>.01?t('The cutoff matters here. Compare at higher q.','Burada kesme hatası belirgin. Daha fazla kübitle karşılaştır.'):t('The finite register captures the mean to within 1%. Counts can still fluctuate.','Sonlu yazmaç ortalamayı %1 içinde yakalıyor. Ölçüm yine de dalgalanabilir.'))+(power?t(' The scatterer is scalar.',' Buradaki saçılma skaler alana ait.'):''));
 $('hcsv').onclick=()=>csv('thermal-q'+q+'-shots'+shots,[['w','theory','ideal','Aer','q','shots','repeat_or_minus1','variable','ell'],...spectrum.map(a=>[...a,q,shots,rep,power?'power':'occupation',power?ell:'na'])]);
 const f=D.ray.find(r=>r.bits===val('hqft')&&r.w===val('hqw'));
 put('hqftdata',t('Ratio ','Oran ')+show(f.ratio)+' · MT = '+num(f.MT,8)+' · 1/(8π) = '+num(1/(8*pi),8)+' · '+errLabel+' '+pct(Math.abs(8*pi*f.MT-1))+'. '+t('Negative-band counts expected in 8,192 shots','8.192 ölçümde beklenen negatif bant sayımı')+' ≈ '+show(f.expected_minus)+'.');
 const g=D.packet.find(v=>v.case===$('hpc').value&&+v.ell===val('hpl')&&+v.w===val('hpw'));
 put('hpdata',g.qubits+' '+t('qubits','kübit')+' · σ = '+g.sigma+' · Δτ = '+g.dt+' · '+g.steps+' '+t('steps','adım')+' · '+t('transmitted','geçen')+' '+show(+g.transmitted)+' · '+t('weighted reference','ağırlıklı referans')+' '+show(+g.weighted)+' · |Δ| = '+sci(Math.abs(g.transmitted-g.weighted)));
 const f0=D.noise.find(v=>v.w===p.w&&v.shots===shots&&v.error===val('hnoise'));
 put('hndata','w = '+num(p.w,2)+' · '+shots+' '+t('shots','ölçüm')+' · '+t('target','hedef')+' '+show(f0.target)+' · '+t('raw mean','ham ortalama')+' '+show(f0.mean)+' · '+t('corrected','düzeltilmiş')+' '+show(f0.corr_mean)+'. '+t('Training error remains.','Eğitim hatası kalabilir.'));
 skyview()
}
function skyview(){
 const q=val('hq'),shots=val('hs'),i=val('sband'),f=10**val('sf'),k=f/1e-7;
 const rows=D.sky[[q,shots,val('smass'),val('sz')].join('-')],obs=D.obs;
 const all=$('sobs').value==='all',ratio=$('sscale').value==='ratio';
 const obsY=obs.map(o=>all?o.allsky:o.observed),sig=obs.map((o,j)=>Math.hypot(all?o.allsky_stat:o.stat,obsY[j]*o.sys_frac));
 const y=(v,j)=>ratio?100*v/obsY[j]:v, value=key=>rows.map((r,j)=>y(k*r[key],j));
 const test=rows[1].full*obsY[0]/(rows[0].full*obsY[1]);
 put('dsky','M = '+num(val('smass'),1)+' × 10¹² kg · z ≤ '+val('sz')+' · '+(all?t('all sky','tüm gökyüzü'):'10° < |b| < 80°')+' · '+(test>0&&Number.isFinite(test)?'ℛ = '+show(test)+' · '+t('second-band share after rescaling','ölçekleme sonrası ikinci bandın payı')+' '+(test<1e-5?sci(test*100)+'%':pct(test)):t('Outside numerical support','Sayısal aralığın dışında'))+'.');
 const target=obsY.map(y);
 put('sfval',sci(f));
 put('shead','EGRET · '+t('primary photons','birincil fotonlar')+' · M = '+num(val('smass'),1)+' × 10¹² kg · Rotosolve q = '+q+' · Aer 16 × '+shots);
 const zoom=$('szoom').value==='near',start=zoom?Math.max(0,Math.min(7,i-1)):0,cut=a=>a.slice(start,start+(zoom?3:10));
 plot('ssky',cut(obs.map(o=>o.lo)),[
  ['EGRET ± σ',aqua,target,'dot',obsY.map((v,j)=>y(v-sig[j],j)),obsY.map((v,j)=>y(v+sig[j],j))],
  [t('Full model','Tam model'),sand,value('full')],
  [t('Theory · window','Teori · pencere'),gray,value('window'),'dash'],
  ['VQE · '+t('window','pencere'),lilac,value('ideal'),'dot'],
  ['Aer · '+t('window','pencere'),sky,value('sampled'),'dot',value('p10'),value('p90')]
 ].map(s=>s.map(v=>Array.isArray(v)?cut(v):v)),i-start,n=>cycle('sband',n+start),ratio?'% · MeV (log)':'cm⁻² s⁻¹ sr⁻¹ · MeV (log)',true);
 put('slegend',t('Band lower edge in MeV. Equally spaced categories. Vertical log scale. Blue bars span the 10th to 90th percentiles. Same 16 repeats for every choice above.','MeV cinsinden bant alt sınırı. Bantlar eşit aralıklı. Düşey eksen logaritmik. Mavi aralık 10–90. yüzdelikleri gösteriyor. Her seçimde aynı 16 tekrar kullanılıyor.'));
 const p=rows[i],o=obs[i],fraction=k*p.full/obsY[i],match=p.full>0?1e-7*obsY[i]/p.full:Infinity;
 const z=v=>v>0?sci(v):'—';
 fmt('sresult',[[o.lo+'–'+o.hi+' MeV · kT',num(p.kT,4)+' MeV'],['EGRET',sci(obsY[i])+' ± '+sci(sig[i])],[t('Full model','Tam model'),z(p.full*k)],[t('EGRET share','EGRET payı'),fraction>0?(fraction<.00001?sci(fraction*100)+'%':pct(fraction)):'—'],[t('Window · theory','Pencere · teori'),z(p.window*k)],['VQE',z(p.ideal*k)],['Aer',p.window>0?sci(p.sampled*k):'—']]);
 put('sread',p.window>0?t('The circuit window covers ','Devre penceresi tam modelin ')+pct(p.window/p.full)+t(' of this model band. Comparing the window with the full band mixes two different integration domains.', ' kadarını kapsıyor. VQE ve Aer sonuçlarını aynı pencerenin teorisiyle karşılaştır.')+' '+(p.sampled===0?t('All contributing readouts were zero.','Katkı veren okumalarda kuanta sayımı sıfır.'):t('Aer versus the window','Aer ile pencere arasındaki fark')+' '+pct(p.sampled/p.window-1)+'.'):t('Outside the circuit window. No quantum prediction for this band.','Bu bant devre aralığının dışında. Bu bant için kuantum tahmini yok.')+(p.full>0?'':t(' Beyond the numerical cutoff for the thermal tail.',' Isıl kuyruk için sayısal kesmenin ötesinde.')));
 const j=i===9?8:i+1,v=match*rows[j].full/1e-7/obsY[j];
 put('scompare',match>1?t('This model cannot reach the band centre for any physical f ≤ 1 within the numerical range.','Sayısal aralıkta bu model fiziksel f ≤ 1 değerleriyle bandın merkez değerine ulaşamıyor.'):t('Matching this band requires ','Bu banda uydurmak için gereken ')+ 'f ≈ '+sci(match)+'. '+obs[j].lo+'–'+obs[j].hi+' MeV · '+t('share after matching ','uydurmadan sonraki pay ')+(v>0?(v<.00001?sci(100*v)+'%':pct(v)):'—')+'. '+t('This checks the shape, not detection significance.','Bu işlem yalnızca spektrumun şeklini sınar.'));
 $('sfit').title=t('Slider range 10⁻¹⁰–10⁻³','Sürgü aralığı 10⁻¹⁰–10⁻³');
 $('sfit').disabled=!(match>=1e-10&&match<=1e-3);
 $('sfit').onclick=()=>{cycle('sf',Math.log10(match));put('sstatus',t('Closest available slider value.','Sürgüdeki en yakın değer seçildi.'))};
 $('scsv').onclick=()=>csv('EGRET-'+val('smass')+'e12kg',[['lo_MeV','hi_MeV','observed','sigma','full','window','VQE','Aer_mean','p10','p90','mass_kg','zmax','fraction','q','shots','sky'],...rows.map((r,j)=>[obs[j].lo,obs[j].hi,obsY[j],sig[j],...['full','window','ideal','sampled','p10','p90'].map(key=>k*r[key]),val('smass')*1e12,val('sz'),f,q,shots,$('sobs').value])]);
}
function refresh(){shell();thermal();syncLink()}
function change(id){
 if(id==='xx'){cycle('wall',val('xx'));return}
 put('sstatus','');
 if(id==='bround')$('bindex').value=$('bindex').max=3*val('bround');
 if(id==='xq')$('xsite').value=Math.floor((2**val('xq'))/2)-1;
 if(id==='hw'||id==='hq')lev=0;
 if(id.startsWith('h'))thermal();else if(id.startsWith('s'))skyview();else shell();
 syncLink()
}
for(const id of [...inputs,...selectIds,'xx']) $(id).addEventListener('input',()=>change(id));
$('xnear').onclick=()=>cycle('xx',0);$('xfar').onclick=()=>cycle('xx',39);
$('hsoft').onclick=()=>cycle('hw',0);$('hhard').onclick=()=>cycle('hw',29);
$('sreset').onclick=()=>{for(const [id,v] of Object.entries({smass:2,sz:5,sobs:'obs',sband:0,szoom:'all',sf:-7,sscale:'ratio'}))$(id).value=v;change('sf')};
let frame=0;window.addEventListener('resize',()=>{cancelAnimationFrame(frame);frame=requestAnimationFrame(refresh)});
window.addEventListener('shellchange',()=>{shell();syncLink()});
refresh()
})();
