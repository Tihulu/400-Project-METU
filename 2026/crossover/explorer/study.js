'use strict';
const $=id=>document.getElementById(id);
const db=JSON.parse($('data').textContent);
const put=(id,t)=>{$(id).innerHTML=t};
const fmt=n=>n.toLocaleString('en-US');
const pc=(n,d=1)=>(n*100).toFixed(d)+'%';
const exp=n=>n.toExponential(2).replace('e-',' × 10<sup>−')+'</sup>';
const ns=n=>n<1?(1000*n).toPrecision(3)+' ps':n<1000?n.toPrecision(3)+' ns':(n/1000).toPrecision(3)+' μs';
const ms=n=>n<1?(n*1000).toPrecision(4)+' μs':n<1000?n.toPrecision(4)+' ms':(n/1000).toPrecision(4)+' s';
const dl=items=>items.map(([a,b])=>'<div><dt>'+a+'</dt><dd>'+b+'</dd></div>').join('');
const qs=[2,3,4,5,6],modes=[220,221],metrics=['cx','depth'],policies=['fixed','per_probe'];
let mode=220,q=5,metric='cx',policy='fixed';
const get=(table,x=q)=>db[table].find(r=>r.mode===mode&&r.q===x);
const search=(x=q,p=policy)=>db.search.find(r=>r.mode===mode&&r.q===x&&r.policy===p);
const lab=p=>p==='fixed'?'Fixed total':'Fixed per probe';
const colors=['var(--teal)','var(--orange)'];
const text=(x,y,n,anchor='middle',on=false)=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" class="'+(on?'active':'')+'">'+n+'</text>';
const line=(x,y,X,Y,c='var(--rule)',w=1)=>'<line x1="'+x+'" y1="'+y+'" x2="'+X+'" y2="'+Y+'" stroke="'+c+'" stroke-width="'+w+'"/>';
const rect=(x,y,w,h,attrs)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" '+attrs+'/>';
function point(x,y,j,r,title){
  const symbol=j?'<rect x="'+(-r*.82)+'" y="'+(-r*.82)+'" width="'+r*1.64+'" height="'+r*1.64+'" transform="rotate(45)"/>':'<circle r="'+r+'"/>';
  return '<g transform="translate('+x+' '+y+')" fill="'+colors[j]+'" stroke="var(--white)" stroke-width="1.2"><title>'+title+'</title>'+symbol+'</g>';
}
function plot(id,desc,build){
  const w=Math.min(680,Math.max(255,$(id).clientWidth)),h=w<400?239:270;
  const left=w<360?48:54,right=w-24,bottom=h-52,top=15;
  const x=i=>left+(right-left)*(i-2)/4;
  const axes=(ticks,y,label,withQ=true)=>{
    let a=ticks.map(([v,t])=>text(left-10,y(v)+4,t,'end')+line(left,y(v),right,y(v))).join('');
    if(withQ)a+=qs.map(i=>text(x(i),bottom+21,i,'middle',q===i)).join('');
    return a+text((left+right)/2,h-5,label);
  };
  const columns=()=>qs.map(i=>{
    const half=(x(3)-left)/2,lo=Math.max(0,x(i)-half),hi=Math.min(w,x(i)+half);
    return rect(lo,0,hi-lo,bottom+30,'fill="transparent" data-q="'+i+'"');
  }).join('');
  const body=build({left,right,top,bottom,x,axes,columns});
  put(id,'<svg role="img" aria-label="'+desc+'" viewBox="0 0 '+w+' '+h+'">'+body+'</svg>');
}
function circuit(){
  const cx=metric==='cx';
  const values=(i,j)=>get(j?'sparse':'dense',i)[metric];
  const first=qs.find(i=>values(i,1)<values(i,0));
  const label=cx?'CX gates':'depth';
  const pair=i=>fmt(values(i,1))+' vs '+fmt(values(i,0));
  plot('circuitPlot','Encoder '+label+' on a logarithmic scale. Sparse first falls below dense at q = '+first+'.',({x,axes,columns,top,bottom})=>{
    const y=n=>bottom-(bottom-top)*(Math.log10(n)-(cx ? 0.5 : 1))/3;
    const ticks=(cx?[5,20,100,500,2000]:[10,50,200,1000,5000]).map(n=>[n,fmt(n)]);
    let a=rect(x(first-1),top,x(first)-x(first-1),bottom-top,'fill="var(--teal)" opacity=".085"');
    a+=axes(ticks,y,'System qubits q');
    for(let j=0;j<2;j++){
      const path=qs.map(i=>x(i)+','+y(values(i,j))).join(' ');
      a+='<polyline fill="none" stroke="'+colors[j]+'" stroke-width="2.1" stroke-dasharray="6 4" points="'+path+'"/>';
      for(const i of qs){
        const v=values(i,j);
        a+=point(x(i),y(v),j,q===i?6.8:4.7,(j?'Sparse':'Dense')+' q='+i+', '+v);
        if(i===q){
          const above=v>values(i,1-j);
          a+=text(x(i),y(v)+(above?-13:23),fmt(v));
        }
      }
    }
    return a+columns();
  });
  put('crossing','<b>q = '+(first-1)+' → '+first+'</b> &nbsp; The order flips from '+pair(first-1)+' to '+pair(first)+' for '+label+' (sparse vs dense, log scale).');
  put('rows','D = 2<sup>'+q+'</sup> = '+(2**q));
  put('start','Mode '+mode+' · '+(mode===220?'fundamental':'first overtone')+' · z = Mω = 0.50 − '+(mode===220?'0.08':'0.24')+'i at start · χ = 0.68 · M = 68.4 M☉ (detector frame)');
  let table='<table><thead><tr><th>Flags</th><th>k / S</th><th>Observed</th><th>95% Wilson interval</th><th>Ideal p</th></tr></thead><tbody>';
  for(const name of ['dense','sparse']){
    const r=get(name),a=db.anchors.find(v=>v.mode===mode&&v.q===q&&v.encoding===name);
    put(name+'Wires',q+' + '+(r.qubits-q)+' qubits');
    put(name+'Stats',[[r.d,'rows'],[r.cx,'CX gates'],[r.depth,'depth']].map(([n,k])=>'<div><b>'+fmt(n)+'</b>'+k+'</div>').join(''));
    table+='<tr><th>'+(name==='dense'?'Dense · 0':'Sparse · 00')+'</th><td>'+fmt(a.k)+' / '+fmt(a.shots)+'</td><td>'+a.p_hat.toFixed(5)+'</td><td>'+a.low.toFixed(5)+'–'+a.high.toFixed(5)+'</td><td>'+a.p_exact.toFixed(5)+'</td></tr>';
  }
  put('anchors',table+'</tbody></table>');
}
function runs(){
  const r=search();
  plot('successPlot','Mode '+mode+' final success by system size. Both policies use the same q = 2 sample.',({top,bottom,x,axes,columns})=>{
    const y=n=>bottom-(bottom-top)*n;
    let a=rect(x(q)-20,top,40,bottom-top,'fill="var(--teal)" opacity=".075"');
    a+=axes([0,.25,.5,.75,1].map(t=>[t,pc(t,0)]),y,'System qubits q');
    for(const i of qs)for(const [j,p] of policies.entries()){
      if(i===2&&j===1)continue;
      const t=search(i,p),u=x(i)+(i===2?0:j?8:-8),c=colors[j];
      a+=line(u,y(t.lo),u,y(t.hi),c,2);
      for(const v of [t.lo,t.hi])a+=line(u-4,y(v),u+4,y(v),c,1.5);
      a+=point(u,y(t.hits/t.n),j,i===q&&(p===policy||i===2)?6.5:4.5,t.hits+' / '+t.n);
    }
    return a+columns();
  });
  put('successNote','At q = '+q+', '+(q===2?'both designs share '+r.hits+' hits.':'the fixed total produced '+search(q,'fixed').hits+' hits and the fixed per-probe budget produced '+search(q,'per_probe').hits+'.')+' Across both modes, the two strategies account for 864 distinct runs.');
  put('choice','Mode '+mode+' · D = '+r.d+' · '+lab(policy));
  put('hits',r.hits+' / '+r.n+' <small>'+pc(r.hits/r.n)+' final hits &nbsp; · &nbsp; 95% CI '+pc(r.lo)+' – '+pc(r.hi)+'</small>');
  put('runStats',dl([
    ['Shots per probe',fmt(r.per_probe)],['Calls per run',fmt(r.calls)],['Total shots per run',fmt(r.shots)],
    ['Median ε',pc(r.median_rel_error,2)],['Median |Δf|',r.median_f_error.toFixed(3)+' Hz'],
    ['Median |Δτ|',r.median_tau_error.toFixed(4)+' ms'],['Hit earlier, then missed',r.lost],
    ['Nearest to another mode',r.wrong],['Median CPU simulation',ms(r.median_ms)]
  ]));
  const control=get('exact'),first=get('first');
  put('exactNote','<strong>Separate diagnostic.</strong> Substituting exact flag probabilities at mode '+mode+', D = '+r.d+' leaves ε = '+pc(control.rel_error,3)+' after ten steps. Even without sampling noise, mode 221 misses 1% at D = 16, 32 and 64. Search geometry and step limits can also matter. The predicted first real-frequency update has |mean| / SD = '+first.abs_delta_snr_9216.toPrecision(3)+' before clipping at 9,216 shots per probe.');
}
function classical(){
  const u=get('unreduced');
  put('unreduced','<strong>Mode '+mode+', D = '+u.d+', N = '+u.N+'.</strong> The finite root differs from the qnm reference by '+(u.truncation_error>.00001?pc(u.truncation_error,3):exp(u.truncation_error))+' in relative terms. The final estimate met the finite-matrix target in <strong>'+u.finite_hits+'/48</strong> runs and the qnm target in <strong>'+u.hits+'/48</strong>.');
  const all=db.classical.filter(r=>r.mode===mode).sort((a,b)=>a.N-b.N);
  const c=Number($('cut').value),r=all[c];
  plot('rootPlot','Log relative error vs final radial index for mode '+mode+'.',({top,bottom,left,right,axes})=>{
    const x=i=>left+(right-left)*Math.log(all[i].N/3)/Math.log(4095/3);
    const y=e=>top-(bottom-top)*Math.log10(e)/16;
    let a=axes([0,4,8,12,16].map(k=>[10**(-k),k?'1e−'+k:'1']),y,'Last radial index N',false);
    a+=line(x(c),top,x(c),bottom,'var(--teal)');
    a+='<polyline fill="none" stroke="var(--teal)" stroke-width="1.7" stroke-dasharray="5 4" points="'+all.map((r,i)=>x(i)+','+y(r.rel_error)).join(' ')+'"/>';
    all.forEach((v,i)=>{
      if([0,2,4,6,9,11].includes(i))a+=text(x(i),bottom+21,v.N);
      a+=point(x(i),y(v.rel_error),i===c?1:0,i===c?6.3:4.3,'N = '+v.N);
      const lo=i?(x(i-1)+x(i))/2:left-10,hi=i<11?(x(i+1)+x(i))/2:right+10;
      a+=rect(lo,0,hi-lo,bottom+30,'fill="transparent" data-i="'+i+'"');
    });
    return a;
  });
  put('nLabel','N = '+r.N);
  put('rootStats',dl([['Mode / radial rows',mode+' / '+fmt(r.rows)],['Relative error ε',exp(r.rel_error)],['Frequency f',r.f_hz.toFixed(6)+' Hz'],['Damping time τ',r.tau_ms.toFixed(6)+' ms'],['Function evaluations',r.nfev],['Median of '+r.repeats+' solves',r.median_ms.toFixed(4)+' ms'],['Middle 50%',r.q25_ms.toFixed(3)+'–'+r.q75_ms.toFixed(3)+' ms']]));
}
function timing(){
  const r=search(),dur=10**(Number($('duration').value)/100),trial=dur*r.shots/1e6;
  const host=get('host'),ratios=db.host.map(v=>v.ratio_median);
  put('host','<strong>Measured host cost.</strong> In a separate replay of fixed-total searches, the update loop used recorded counts and no device time. It still took '+Math.min(...ratios).toFixed(1)+'–'+Math.max(...ratios).toFixed(1)+' times as long as a classical solve across settings. At mode '+mode+', D = '+r.d+', the median ratio was '+host.ratio_median.toFixed(1)+'× over '+host.repeats+' interleaved pairs. This measures the current implementation.');
  put('durationLabel',ns(dur));
  put('boundName',mode+' · D = '+r.d+' · '+lab(policy)+' · single run');
  put('bound',ns(r.ns_per_shot));
  put('timeStats',dl([['Classical median',r.baseline_ms.toFixed(4)+' ms'],['Simulated shots per run',fmt(r.shots)],['Hypothetical serial time',ms(trial)],['Ratio to classical time',(trial/r.baseline_ms).toPrecision(3)+'×']]));
  put('timeVerdict',trial<r.baseline_ms?'Below the one-run threshold. Completion alone does not guarantee a successful result.':'Even a single run would take at least as long as the classical solve under these assumptions.');
  put('retries',r.repeats99?'For a 99% chance of at least one hit, the observed rate p suggests '+r.repeats99+' independent runs and a threshold of '+ns(r.oracle99_ns_per_shot)+' per shot. R = ⌈ln(0.01) / ln(1 − p)⌉ assumes a perfect verifier and ignores uncertainty in p.':'No hits in '+r.n+' runs. The observed rate gives no finite repeat estimate for a 99% chance of at least one hit. The true success probability could still be positive.');
}
function render(){
  for(const [ids,prefix,active] of [[qs,'q',q],[modes,'m',mode],[policies,'',policy],[metrics,'',metric]])
    for(const i of ids)$(prefix+i).setAttribute('aria-pressed',String(i===active));
  circuit();runs();classical();timing();
}
for(const i of qs)$('q'+i).onclick=()=>{q=i;render()};
for(const i of modes)$('m'+i).onclick=()=>{mode=i;render()};
for(const i of policies)$(i).onclick=()=>{policy=i;render()};
for(const i of metrics)$(i).onclick=()=>{metric=i;render()};
for(const id of ['circuitPlot','successPlot'])$(id).onclick=e=>{if(e.target.dataset.q)$('q'+e.target.dataset.q).click()};
$('rootPlot').onclick=e=>{if(e.target.dataset.i){$('cut').value=e.target.dataset.i;classical()}};
$('cut').oninput=classical;
$('duration').oninput=timing;
window.addEventListener('resize',render);
render();
