'use strict';
const el = id => document.getElementById(id);
const msg = (en, turkish) => tr ? turkish : en;
const localize = s => tr ? String(s).replace('.',',') : String(s);
const fmt = (v,n=2) => localize(Number(v).toFixed(n));
if(tr){
  document.querySelectorAll('[data-tr]').forEach(node => node.textContent = node.dataset.tr);
  document.title = 'SU(2) kafesinde kütle aralığı · Açık plaket zincirleri · Çağıl Benibol';
  el('home').href += 'tr.html';
  el('lang').textContent='EN';
  el('lang').href='?lang=en';
  el('lang').hreflang='en';
}
el('lang').addEventListener('click',()=>{el('lang').hash=location.hash;});
const mint='#84e2c1', gold='#ffd08e';
function line([x,y],[u,v],color,w=1,extra=''){
  return '<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+color+'" stroke-width="'+w+'" '+extra+'/>';
}
function dot([x,y],r,fill){
  return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'"/>';
}
function lattice(){
  let g='';
  for(let i=0;i<17;i++)for(let j=0;j<9;j++)
    g+=dot([16+i*23,16+j*23],1.05,'#2c4c51');
  // A chain of five distinct faces, with one common vertical link per pair.
  const top=72, bottom=144;
  for(let i=0;i<5;i++){
    const x=20+72*i,cx=x+36,color=i%2?'#a7c4ff':mint;
    g+='<rect x="'+x+'" y="'+top+'" width="72" height="72" fill="'+color+'" fill-opacity=".07"/>';
    for(const y of [top,bottom]){
      g+=line([x,y],[x+72,y],color,2.5);
      const sign=y===top?1:-1;
      g+='<path d="M'+(cx-sign*4)+' '+(y-5)+'l'+(sign*8)+' 5 '+(-sign*8)+' 5" fill="none" stroke="'+color+'" stroke-width="2.5"/>';
    }
    g+='<text x="'+cx+'" y="115" text-anchor="middle" font-family="Georgia,serif" font-style="italic" font-size="23" fill="'+color+'">g'+'₁₂₃₄₅'[i]+'</text>';
  }
  for(let i=0;i<=5;i++){
    const x=20+72*i,shared=i>0&&i<5,color=shared?gold:mint;
    g+=line([x,top],[x,bottom],color,shared?4:2.5);
    for(const y of [top,bottom])g+=dot([x,y],7,'#0c171c')+dot([x,y],4.5,color);
  }
  g+='<path d="M20 44v-8h142m76 0h142v8" fill="none" stroke="#719390" stroke-width="1.4"/>';
  g+='<text x="200" y="42" text-anchor="middle" font-size="18" fill="#c4d3d0">N = 5</text>';
  g+='<path d="M20 166v8h72v-8" fill="none" stroke="#719390" stroke-width="1.4"/>';
  g+='<text x="56" y="196" text-anchor="middle" font-family="Georgia,serif" font-style="italic" font-size="20" fill="#c4d3d0">a</text>';
  el('lattice').insertAdjacentHTML('beforeend',g);
}
function lower(x,eta,second){
  if(x<(second?5.75:6)*Math.sqrt(eta))return null;
  const A=32*eta/x**2, B=7*A*A/32, k=23/39, h=47/56, beta=71/78;
  if(!second){
    const d=1-7*A/12;
    return x/2*(3-A-2*B/(d+Math.sqrt(d*d-4*B/3)));
  }
  const C=(k+h)*A*B/3+(1+h)*k*B*B/6, L=(A+k*B+beta*(3*A/4+h*B))/3;
  const r=2*C/(1-L+Math.sqrt((1-L)**2-4*beta*C/3));
  return x/2*(3-A-k*B-beta*r);
}
function plot(){
  const x=+el('coupling').value,eta=+el('eta').value;
  el('value').textContent=fmt(x);
  const X=t=>44+t*34.5, Y=v=>215-194*v;
  const label=(x,y,s,anchor='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'">'+s+'</text>';
  let svg='',marks='';
  for(let i=0;i<=4;i++){
    svg+=line([44,Y(i/4)],[458,Y(i/4)],'#32494f')+label(36,Y(i/4)+5,localize(i/4),'end');
  }
  for(let i=0;i<=12;i+=2)svg+=label(X(i),238,i);
  svg+=label(477,238,'x','end');
  svg+=line([X(x),18],[X(x),215],'#c5d6d3',1.1,'stroke-dasharray="3 4"');
  const min=5.75*Math.sqrt(eta);
  svg+=line([X(min),20],[X(min),215],mint,1,'opacity=".5"')+label(X(min),14,fmt(min,3));
  for(const second of [false,true]){
    const start=(second?5.75:6)*Math.sqrt(eta),color=second?mint:gold;
    let path='';
    for(let i=0;i<=200;i++){
      const v=start+(12-start)*i/200;
      path+=(i?'L':'M')+X(v)+' '+Y(lower(v,eta,second)/(1.5*v));
    }
    svg+='<path d="'+path+'" fill="none" stroke="'+color+'" stroke-width="2.6" '+(second?'':'stroke-dasharray="6 5"')+'/>';
    const result=lower(x,eta,second);
    el(second?'new':'old').textContent=result===null?'—':fmt(result,5);
    if(result!==null)marks+=dot([X(x),Y(result/(1.5*x))],4.5,color);
  }
  el('lines').innerHTML=svg+marks;
  el('status').textContent=x<min?msg('Below the sufficient threshold. No estimate for this x.','Yeterli eşiğin altında. Bu x için tahmin yok.'):
    msg('Rounded lower estimates for aΔ. A dash means no estimate.','aΔ için yuvarlanmış alt sınırlar. Çizgi, tahmin bulunmadığını gösterir.');
}
function interval(){
  const idx=+el('cell').value-1, r=tables.cover[idx];
  el('position').textContent=(idx+1)+' / '+tables.cover.length;
  el('cellrange').textContent=r.inverse_x_left+' ≤ 1/x ≤ '+r.inverse_x_right;
  el('certificate').textContent='aΔ ≥ '+localize(r.whole_interval_lower);
  el('midpoint').textContent=msg('Midpoint','Orta nokta')+'  b = '+r.inverse_x_anchor+'   ·   '+msg('Degree ','Derece ')+r.trial_degree;
}
function cube(){
  const rows=tables.cube.filter(r=>+r.jmax===+el('spin').value && +r.x===+el('cx').value);
  const fit=rows.find(r=>r.trial==='fitted'),lead=rows.find(r=>r.trial==='leading');
  el('fidelity').textContent= +fit.fidelity_J > 0.9999999
    ? msg('>99.99999%','>%99,99999')
    : (tr?'%':'')+fmt(100*fit.fidelity_J,5)+(tr?'':'%');
  el('alpha').textContent='α = '+fmt(fit.alpha,6)+'   ·   '+fit.dimension+msg(' states',' durum');
  let bars='';
  for(const [key,name] of [['residual_J',msg('Projected residual','Kesim içindeki artık')],['leakage',msg('Outgoing component','Dış bileşen')],['residual_full',msg('Full residual','Tam artık')]]){
    bars+='<div class="row"><span>'+name+'</span><b>'+fmt(fit[key],7)+'</b></div><div class="bar"><div style="width:'+100*fit[key]/fit.residual_full+'%"></div></div>';
  }
  el('bars').innerHTML=bars;
  let table='<table><thead><tr><th>η = 1</th><th>'+msg('Leading','İlk terim')+'</th><th>'+msg('Fitted','Ayarlanmış')+'</th></tr></thead><tbody>';
  for(const [key,name] of [['alpha','α'],['fidelity_J',msg('Fidelity','Örtüşme²')],['residual_J','rⱼ'],['leakage',msg('Outgoing','Dış')],['residual_full',msg('Full','Tam')]]){
    const number=r=>key==='fidelity_J'&&+r[key]>0.9999999
      ? '1 − '+localize((1-r[key]).toExponential(2))
      : Math.abs(+r[key])<1e-5?localize((+r[key]).toExponential(3)):fmt(r[key],7);
    table+='<tr><td>'+name+'</td><td>'+number(lead)+'</td><td>'+number(fit)+'</td></tr>';
  }
  el('comparison').innerHTML=table+'</tbody></table>';
}
el('coupling').addEventListener('input',plot);
el('eta').addEventListener('change',plot);
el('cell').addEventListener('input',interval);
el('mincell').addEventListener('click',()=>{
  el('cell').value=1+tables.cover.reduce((best,r,i)=>+r.whole_interval_lower<+tables.cover[best].whole_interval_lower?i:best,0);
  interval();
});
for(const id of ['spin','cx'])el(id).addEventListener('change',cube);
lattice();plot();interval();cube();
if(location.protocol==='file:'){
  document.querySelector('a[href="yang-mills-su2.zip"]').href='https://tihulu.github.io/400-Project-METU/2026/yang-mills-su2/yang-mills-su2.zip';
}

// Rational values are displayed verbatim. Decimal previews never certify a bound.
function rat(s){
  const [a,b=1]=s.split('/');
  return +a/(+b);
}
function witness(){
  const index=Number(el('witness').value)-1;
  const w=tables.pair[index];
  el('windex').textContent=(index+1)+' / '+tables.pair.length;
  el('wlimits').textContent=w.left+' ≤ x ≤ '+w.right;
  el('wresult').textContent='aΔ₂ ≥ '+w.aGap_lo;
  el('wdecimal').textContent=msg('Bound','Alt sınır')+' ≈ '+fmt(rat(w.aGap_lo),9);
  const fields=[['A',msg('Radial ground','Radyal temel düzey'),w.radial0_lo],
    ['B',msg('First radial excitation','İlk radyal uyarılma'),w.radial1_lo],
    ['C',msg('Angular ground, ℓ = 1','Açısal temel düzey, ℓ = 1'),w.angular0_lo],
    ['U',msg('Vacuum trial per rotor','Rotor başına vakum tahmini'),w.trial0_hi]];
  el('wtable').innerHTML=fields.map(([sym,desc,v])=>'<div><b>'+sym+' · '+desc+'</b><div>'+v+'</div></div>').join('');
}
el('witness').addEventListener('input',witness);
el('wmin').addEventListener('click',()=>{
  el('witness').value=1+tables.pair.reduce((best,w,i)=>rat(w.aGap_lo)<rat(tables.pair[best].aGap_lo)?i:best,0);
  witness();
});
const pairXs=[...new Set(tables.scan.map(r=>Number(r.x)))].sort((a,b)=>a-b);
const pairJs=[...new Set(tables.scan.map(r=>Number(r.jmax)))].sort((a,b)=>a-b);
for(const [id,items,selected] of [['pairx',pairXs,1],['pairj',pairJs,16]]){
  for(const value of items)el(id).add(new Option(id==='pairj'&&value===0.5?'1/2':localize(value),value));
  el(id).value=selected;
  el(id).addEventListener('change',pairSpectrum);
}
function pairSpectrum(){
  const x=+el('pairx').value,spin=+el('pairj').value;
  const rows=tables.scan.filter(r=>Number(r.jmax)===spin);
  const row=rows.find(r=>Number(r.x)===x);
  el('pairgap').textContent=fmt(row.aGap,7);
  el('pe0').textContent=fmt(row.aE0_shifted,7);
  el('pe1').textContent=fmt(row.aE1_shifted,7);
  el('pairstates').textContent=row.states+msg(' states',' durum');
  const max=Math.max(...rows.map(r=>Number(r.aGap)));
  const top=Math.ceil((max+0.1)/4)*4;
  const X=v=>38+414*Math.log(16*v)/Math.log(96),Y=v=>216-194*v/top;
  const label=(x0,y0,text,anchor='middle')=>'<text x="'+x0+'" y="'+y0+'" text-anchor="'+anchor+'">'+text+'</text>';
  let g='';
  for(let i=0;i<=4;i++)g+=line([38,Y(i*top/4)],[452,Y(i*top/4)],'#32494f')+label(29,Y(i*top/4)+5,i*top/4,'end');
  for(const v of [.0625,.125,.25,.5,1,2,4,6])g+=label(X(v),239,v<1?'1/'+(1/v):v);
  g+=label(473,239,'x','end')+line([38,Y(27/16)],[452,Y(27/16)],gold,1.8,'stroke-dasharray="6 4"');
  g+=line([X(x),20],[X(x),216],'#c5d6d3',1.2,'stroke-dasharray="3 4"');
  for(const item of rows){
    const px=X(+item.x),py=Y(+item.aGap);
    if(Number(item.x)===x)g+=dot([px,py],9,'#84e2c13d')+dot([px,py],6,'#d9fff0');
    g+='<circle class="sample" data-value="'+item.x+'" cx="'+px+'" cy="'+py+'" r="4.4" fill="'+mint+'" stroke="#0c171c" stroke-width="1"><title>x = '+localize(+item.x)+' · aΔ₂ ≈ '+fmt(item.aGap,6)+'</title></circle>';
  }
  el('plines').innerHTML=g;
}
el('plines').addEventListener('click',e=>{
  if(e.target.matches('.sample')){
    el('pairx').value=Number(e.target.dataset.value);
    pairSpectrum();
  }
});
witness();
pairSpectrum();

// Full-spin estimates. The positive heat bound can underflow even for short
// chains. Keep its logarithm and display it separately from the exact formula.
const weakEdge = n => 1/(1e6*n**4);
const heatLog10 = (n,x) => (Math.log(1.5*x)-64*n/x**2+(6*n+2)*Math.log(0.6))/Math.LN10;
const chainSteps=tables.steps.map(([start,max])=>({start:rat(start),fraction:start,max}));
function chainEstimate(n,x){
  if(x>=10/3){
    const value=x/2*(3-12/x**2-(93/200)*(100/(9*x*x))**2);
    return {kind:'strong',value};
  }
  if(n<=2)return {kind:'short',value:n===1?2:27/16};
  if(x<=weakEdge(n))return {kind:'weak',value:1};
  if(n<=4)return {kind:'short',value:n===3?3/4:1/8};
  const step=chainSteps.find(item=>n<=item.max && x>=item.start);
  if(step)return {kind:'extension',value:1/8,step};
  return {kind:'heat',log10:heatLog10(n,x)};
}
function scientific(x){
  const [mantissa,power]=x.toExponential(4).split('e');
  const exponent=String(Number(power)).split('').map(c=>c==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join('');
  return localize(mantissa).replace('-','−')+' × 10'+exponent;
}
function chosenCoupling(n){
  const choice=el('chainX').value;
  return choice==='weak'?weakEdge(n):choice==='twice'?2*weakEdge(n):rat(choice);
}
function updateChain(){
  const n=+el('chainN').value,x=chosenCoupling(n),w=weakEdge(n);
  const answer=chainEstimate(n,x);
  el('chainCount').textContent='N = '+n;
  el('chainWeak').textContent='≈ '+scientific(w);
  el('chainLimit').textContent='≈ '+fmt(2*Math.sqrt(2-Math.cos(Math.PI/(n+1))),6);
  el('chainFloor').textContent='N = '+n+' · log₁₀ b(w) ≈ '+scientific(heatLog10(n,w));
  let scope,bound,detail;
  if(answer.kind==='strong'){
    scope=msg('Every length · x ≥ 10/3','Her uzunlukta · x ≥ 10/3');
    bound=x===10/3?'aΔ ≥ 97/40':'aΔ ≥ 291x/400';
    detail=msg('At this coupling the full strong-coupling expression gives a lower bound of about ',
               'Bu bağlaşımda güçlü bağlaşım formülünün verdiği alt sınır yaklaşık ')+fmt(answer.value,7)+'.';
  }else if(answer.kind==='weak'){
    scope=msg('Weak coupling · x = w','Zayıf bağlaşım · x = w');
    bound='aΔ ≥ 1';
    detail=msg('Valid from 0 < x ≤ w. The endpoint depends on N. Here x ≈ ',
               '0 < x ≤ w aralığında geçerli. Üst uç N’ye bağlı. Burada x ≈ ')+scientific(x)+'.';
  }else if(answer.kind==='short'){
    scope=msg('Every coupling','Tüm bağlaşımlarda')+' · N = '+n;
    bound='aΔ'+'₁₂₃₄'[n-1]+' ≥ '+['2','27/16','3/4','1/8'][n-1];
    detail=msg('This estimate holds at every positive x for the selected length. It does not extend automatically to longer chains.',
               'Bu sınır seçilen uzunlukta tüm pozitif x değerlerinde geçerli. Daha uzun zincirler için ayrıca hesap gerekiyor.');
  }else if(answer.kind==='extension'){
    scope=msg('Rail comparison','Yatay bağların karşılaştırması');
    bound='aΔ ≥ 1/8';
    detail=msg('This bound covers ','Bu sınır ')+'4 ≤ N ≤ '+answer.step.max+msg(' for x ≥ ',' için x ≥ ')+answer.step.fraction+
      msg('. The comparison uses 215 rational intervals and the strong-coupling estimate.',
          ' olduğunda geçerli. Hesapta 215 rasyonel aralık ve güçlü bağlaşım sınırı kullanılıyor.');
  }else{
    scope=msg('Heat kernel · fixed N','Isı çekirdeği · sabit N');
    bound='aΔ ≥ b(x) > 0';
    const log=answer.log10;
    detail='log₁₀ b(x) ≈ '+(log < -1e5?scientific(log):fmt(log,4))+
      msg('. Only a very small bound here. This tells us little about the size of the gap.',
          '. Burada alt sınır çok küçük. Gerçek aralığın büyüklüğü hakkında çok az bilgi veriyor.');
  }
  el('chainScope').textContent=scope;
  el('chainBound').textContent=bound;
  el('chainDetail').textContent=detail;
  el('chainBound').dataset.method=answer.kind;
  document.querySelectorAll('#chain [data-n]').forEach(button=>{
    const active=+button.dataset.n===n && (!button.dataset.x || button.dataset.x===el('chainX').value);
    button.classList.toggle('isSelected',active);
  });
}
for(const [value,label] of [['weak','w'],['twice','2w'],...[0.0625,0.125,0.25,0.5,0.625,0.75,1,1.125,1.25,1.5,2,2.5,3,3.25,'10/3',4,6,10].map(v=>[v,localize(v)])]){
  el('chainX').add(new Option(label,value));
}
el('chainX').value='1';
for(const step of chainSteps){
  const button=document.createElement('button');
  button.type='button';
  button.dataset.n=step.max;
  button.dataset.x=step.start;
  button.textContent='N ≤ '+step.max+' · x ≥ '+step.fraction;
  el('stepButtons').appendChild(button);
}
el('chainN').addEventListener('input',updateChain);
el('chainX').addEventListener('change',updateChain);
document.querySelectorAll('#chain button').forEach(button=>{
  button.addEventListener('click',()=>{
    if(button.dataset.n)el('chainN').value=button.dataset.n;
    if(button.dataset.x)el('chainX').value=button.dataset.x;
    updateChain();
  });
});
updateChain();

// A separate experiment. Only the 126 archived J=1/2 points enter this plot.
function lengthSpectrum(){
  const n=+el('lengthN').value,x=+el('lengthX').value;
  const rows=tables.length.filter(r=>+r.x===x).sort((a,b)=>+a.plaquettes-Number(b.plaquettes));
  const row=rows[n-1],gaps=rows.map(r=>+r.aGap);
  el('lengthGap').textContent=fmt(row.aGap,7);
  el('lengthStates').textContent='2ᴺ = '+Number(row.states).toLocaleString(tr?'tr-TR':'en-US')+msg(' states',' durum');
  el('lengthFirst').textContent=fmt(gaps[0],7);
  el('lengthLast').textContent=fmt(gaps[gaps.length-1],7);
  const low=Math.min(...gaps),high=Math.max(...gaps);
  const step=[0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.25,0.5,1].find(d=>d*4>=high-low);
  const bottom=Math.floor(low/step)*step;
  const ticks=Math.ceil((high-bottom)/step);
  const X=num=>62+(num-1)*23,Y=gap=>214-(gap-bottom)*188/(step*ticks);
  const label=(u,v,s,anchor='middle')=>'<text x="'+u+'" y="'+v+'" text-anchor="'+anchor+'">'+s+'</text>';
  let g='';
  for(let i=0;i<=ticks;i++){
    const y=Y(bottom+step*i);
    g+=line([62,y],[453,y],'#32494f')+label(51,y+5,fmt(bottom+step*i,step<0.01?3:2),'end');
  }
  for(const i of [1,3,6,9,12,15,18])g+=label(X(i),239,i);
  g+=label(477,239,'N','end')+line([X(n),16],[X(n),214],gold,1.2,'stroke-dasharray="4 4"');
  const points=gaps.map((gap,i)=>X(i+1)+','+Y(gap)).join(' ');
  g+='<polyline fill="none" stroke="'+mint+'" stroke-width="1.6" points="'+points+'"/>';
  for(const item of rows){
    const i=+item.plaquettes,px=X(i),py=Y(+item.aGap);
    if(n===i)g+=dot([px,py],10,'#ffd08e33');
    g+='<circle class="sample" data-value="'+i+'" cx="'+px+'" cy="'+py+'" r="'+(n===i?6:4.5)+'" fill="'+(n===i?gold:mint)+'"><title>N = '+i+' · aΔ ≈ '+fmt(item.aGap,7)+'</title></circle>';
  }
  el('lengthLines').innerHTML=g;
}
for(const [id,key,initial] of [['lengthX','x',1],['lengthN','plaquettes',18]]){
  const choices=[...new Set(tables.length.map(row=>Number(row[key])))].sort((a,b)=>a-b);
  for(const value of choices)el(id).add(new Option(localize(value),value));
  el(id).value=initial;
  el(id).addEventListener('change',lengthSpectrum);
}
el('lengthLines').addEventListener('click',event=>{
  const sample=event.target.closest('circle.sample');
  if(sample){
    el('lengthN').value=sample.dataset.value;
    lengthSpectrum();
  }
});
lengthSpectrum();
