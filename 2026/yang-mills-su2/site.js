'use strict';
const el = id => document.getElementById(id);
const msg = (en, turkish) => tr ? turkish : en;
const localize = s => tr ? String(s).replace('.',',') : String(s);
const fmt = (v,n=2) => localize(Number(v).toFixed(n));
if(tr){
  document.querySelectorAll('[data-tr]').forEach(node => node.textContent = node.dataset.tr);
  document.title = 'SU(2) kafesinde kütle aralığı · Çağıl Benibol';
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
  const pos=([i,j,k])=>[200+57*(i-j),167+25*(i+j)-50*k];
  let base='', points='', focus='';
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++){
    const p=[i,j,k],a=pos(p),face=i===3||j===3||k===3;
    for(let axis=0;axis<3;axis++){
      if(p[axis]===3)continue;
      const q=p.slice();q[axis]++;
      base+=line(a,pos(q),face?'#648584':'#365456',face?1.25:0.85);
    }
    points+=dot(a,face?2.35:1.55,face?'#a8c4bd':'#558281');
  }
  // Two perpendicular faces share the front vertical link.
  const a=pos([3,3,1]),b=pos([3,3,2]);
  for(const [i,j,c] of [[2,3,mint],[3,2,'#a2caff']]){
    const vertices=[a,b,pos([i,j,2]),pos([i,j,1])];
    focus+='<polygon points="'+vertices.map(p=>p.join(',')).join(' ')+'" fill="'+c+'" fill-opacity=".26" stroke="'+c+'" stroke-width="2.5"/>';
    focus+=dot(vertices[2],3.8,c)+dot(vertices[3],3.8,c);
  }
  el('lattice').insertAdjacentHTML('beforeend',base+points+focus+line(a,b,gold,4.5)+dot(a,5,gold)+dot(b,5,gold));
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
