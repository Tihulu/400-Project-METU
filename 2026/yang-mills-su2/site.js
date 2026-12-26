'use strict';
const el = id => document.getElementById(id);
const msg = (en, turkish) => tr ? turkish : en;
const localize = s => tr ? String(s).replace('.',',') : String(s);
const fmt = (v,n=2) => localize(Number(v).toFixed(n));
if(tr){
  document.querySelectorAll('[data-tr]').forEach(node => node.textContent = node.dataset.tr);
  document.title = 'Bir kenarı ortak iki kare · SU(2) · Çağıl Benibol';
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
  for(let i=0;i<=16;i++)for(let j=0;j<=10;j++)
    g+=dot([16+i*23,22+j*23],1.05,'#2c4c51');
  for(const [x,color,name] of [[40,mint,'g₁'],[200,'#a7c4ff','g₂']]){
    g+='<rect x="'+x+'" y="57" width="160" height="160" fill="'+color+'" fill-opacity=".072" stroke="'+color+'" stroke-width="2.5"/>';
    const cx=x+80;
    g+='<text x="'+cx+'" y="145" font-size="30" fill="'+color+'" text-anchor="middle" font-family="Georgia,serif" font-style="italic">'+name+'</text>';
    for(const y of [57,217])g+='<path d="M'+(cx-5)+' '+(y-5)+'l'+((x===40)===(y===57)?'10 5 -10 5':'-10 5 10 5')+'" fill="none" stroke="'+color+'" stroke-width="2.5"/>';
  }
  g+=line([200,57],[200,217],gold,5);
  for(const [x,color] of [[40,mint],[200,gold],[360,'#a7c4ff']]){
    for(const y of [57,217])g+=dot([x,y],7,'#0c171c')+dot([x,y],4.5,color);
  }
  g+='<path d="M193 129l7 10 7-10" fill="none" stroke="'+gold+'" stroke-width="3"/>';
  for(const [name,y] of [['B',39],['A',249]])g+='<text x="200" y="'+y+'" text-anchor="middle" font-size="16" fill="'+gold+'">'+name+'</text>';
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
