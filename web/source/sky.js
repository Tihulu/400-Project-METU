// SPDX-License-Identifier: AGPL-3.0-only
// Forward model in the same units as further/sky.py. No network requests.
;(() => {
  'use strict';
  const $=name=>document.getElementById('sk-'+name);
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const pi=Math.PI, c=299792458, G=6.67430e-11, e=1.602176634e-19;
  const hbar=6.62607015e-34/(2*pi*e*1e6), k=1.380649e-23/(e*1e6); // MeV s, MeV/K
  const H0=67400/3.0856775814913673e22, om=.315, ol=1-om, rho=.265*3*H0**2/(8*pi*G);
  const star=10*1.3271244e20/G, limit=100/(8*pi);
  const data=study.egret, grid=study.photons;
  const ideal=study.flux.map(d=>[d.w,Math.log(d.n_vqe)]);
  const sampled=study.fieldShots.filter(d=>d.shots===4096&&!d.error).map(d=>[d.w,d.mean]);
  const logs=grid.map(([x,y])=>[Math.log(x),Math.log(y)]);
  const knots=grid.map(p=>p[0]).concat(ideal.map(p=>p[0]),Array.from({length:99},(_,i)=>2.02+i*.02));
  const gl=[[-.8611363115940526,.3478548451374539],[-.3399810435848563,.6521451548625461],
            [.3399810435848563,.6521451548625461],[.8611363115940526,.3478548451374539]];
  const age=a=>2/(3*Math.sqrt(ol))*Math.asinh(Math.sqrt(ol/om)/a**1.5)/H0;
  function interp(p,x){
    let l=0,h=p.length-1;
    while(h-l>1){let i=(l+h)>>1;if(p[i][0]<=x)l=i;else h=i;}
    return p[l][1]+(p[h][1]-p[l][1])*(x-p[l][0])/(p[h][0]-p[l][0]);
  }
  // Integrate over emitted frequency first. Redshifts that can contribute to
  // a given bin give a difference of cosmic ages. Split at every table knot.
  function integrate(m,z,lo,hi){
    const b=G*m/(hbar*c**3), min=b*lo, max=Math.min(limit,b*hi*(1+z));
    const a=[0,0,0,0];
    if(min>=max)return a;
    const boundaries=knots.concat(b*hi,min*(1+z)).filter(v=>v>min&&v<max).sort((a,b)=>a-b);
    const norm=1e-4*c*rho/(4*pi*m*b*pi*hbar);
    let left=min;
    for(const right of [...boundaries,max]){
      const half=(right-left)/2;
      if(!half)continue;
      for(const [x,g] of gl){
        const w=left+(x+1)*half;
        const dt=age(Math.max(1,w/(b*hi)))-age(Math.min(1+z,w/min));
        const W=w<=2?Math.exp(interp(logs,Math.log(w))):27*w*w;
        const v=norm*dt*W*half*g, full=v/Math.expm1(8*pi*w);
        a[0]+=full;
        if(w>=.02&&w<=.60){
          a[1]+=full;
          a[2]+=v*Math.exp(interp(ideal,w));
          a[3]+=v*interp(sampled,w);
        }
      }
      left=right;
    }
    return a;
  }
  const format=(x,n=4)=>Number.isFinite(x)?Number(x.toPrecision(n)).toLocaleString(tr?'tr-TR':'en-US',{
    useGrouping:false,maximumSignificantDigits:n,notation:(x!==0&&(Math.abs(x)<.001||Math.abs(x)>=1e5))?'scientific':'standard'
  }).replace('E','e'):'—';
  const pct=x=>tr?'%'+format(x*100):format(x*100)+'%';
  const unit=t('photons cm⁻² s⁻¹ sr⁻¹','foton cm⁻² s⁻¹ sr⁻¹');
  const label=d=>d.lo+'–'+d.hi+' MeV';
  const txt=(key,v)=>$(key).textContent=v;
  let cacheKey='',cache=[],rows=[],active=0,match=0;
  data.forEach((d,i)=>$('bin').add(new Option(label(d),i)));
  function plot(){
    if(!rows.length)return;
    const width=Math.max(266,Math.round($('chart').getBoundingClientRect().width)), small=width<460;
    const l=small?38:55, r=width-12, h=small?219:270, top=13;
    const scale=Math.max(-4,Math.ceil(Math.log10(Math.max(...rows.map(d=>d.model))*1.6)));
    const floor=-12;
    const X=x=>l+(r-l)*Math.log(x/30)/Math.log(1e4/30);
    const Y=y=>top+(h-top)*(scale-Math.log10(y))/(scale-floor);
    const tick=(x,y,s,anchor='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'">'+s+'</text>';
    let svg='';
    for(let i=scale;i>=floor;i-=Math.ceil((scale-floor)/7)){
      const y=Y(10**i);
      svg+='<path d="M'+l+' '+y+'H'+r+'" stroke="#2b3846"/>'+tick(l-7,y+4,'1e'+i,'end');
    }
    for(const x of (small?[30,100,500,2000,10000]:[30,50,100,300,1000,2000,4000,10000]))
      svg+=tick(X(x),h+22,x,x===10000?'end':'middle');
    for(const [i,d] of rows.entries()){
      const x0=X(d.lo),x1=X(d.hi),x=(x0+x1)/2,y=Y(d.obs),up=Y(d.obs+d.err),down=Y(d.obs-d.err);
      const yp=Y(d.model),gold='#ffbf7e',ice='#7bdbeb';
      svg+='<g data-i="'+i+'"><title>'+label(d)+' · EGRET '+format(d.obs)+' · '+t('Model','Model')+' '+(d.support?format(d.model):'—')+'</title>'+
      '<rect x="'+x0+'" width="'+(x1-x0)+'" y="3" height="'+h+'" rx="3" fill="'+(i===active?'#ffbf7e20':'transparent')+'"/>'+
      '<path stroke="'+ice+'" stroke-width="1.7" fill="none" d="M'+(x0+1)+' '+y+'H'+(x1-1)+'M'+x+' '+up+'V'+down+'M'+(x-3)+' '+up+'h6M'+(x-3)+' '+down+'h6"/>'+
      '<circle fill="'+ice+'" cx="'+x+'" cy="'+y+'" r="3.3"/>';
      if(d.support && yp<=h)svg+='<path fill="'+gold+'" stroke="#141820" d="M'+x+' '+(yp-6)+'l6 6 -6 6 -6 -6Z"/>';
      else svg+='<path stroke="'+(d.support?gold:'#728194')+'" stroke-width="2" fill="none" d="M'+(x-4)+' '+(h-5)+(d.support?'l4 4 4 -4m-4 4v-12':'h8')+'"/>';
      svg+='</g>';
    }
    $('chart').setAttribute('viewBox','0 0 '+width+' '+(h+29));
    $('chart').innerHTML=svg;
  }
  function update(){
    const m=+$('mass').value, z=+$('z').value, f=10**(+$('f').value), all=$('fit').value==='all';
    const valid=$('mass').validity.valid&&m>0, live=valid&&m>=1e12&&m<=1e14;
    window.dispatchEvent(new CustomEvent('skymass',{detail:{kg:valid?m:null}}));
    const kt=hbar*c**3/(8*pi*G*m);
    txt('temp',valid?format(kt/k)+' K':'—');
    txt('kt',valid?format(kt)+' MeV':'—');
    txt('scale',valid?format(30/kt):'—');
    $('live').hidden=!live;
    $('out').hidden=live;
    for(const [key,value] of [['star',star],['hot',1e12],['default',2e12]])
      $(key).setAttribute('aria-pressed',String(Math.abs(m/value-1)<1e-10));
    if(!live){
      rows=[];
      txt('out',valid?((kt/k<2.7255?t('This hole is colder than the 2.73 K microwave background. Its thermal peak is far below the gamma-ray band. ','Bu kara delik 2,73 K’lik kozmik mikrodalga arka planından daha soğuk. Isıl tepe gama ışını bandının çok altında. '):'')+
        t('I only compare populations from 10¹² to 10¹⁴ kg. Choose 2 × 10¹² kg above to return to the data.','Topluluk hesabını 10¹² ile 10¹⁴ kg arasında yapıyorum. Verilere dönmek için yukarıdan 2 × 10¹² kg seç.')):
        t('Enter a mass from 1 to 10⁵⁰ kg.','1 ile 10⁵⁰ kg arasında bir kütle gir.'));
      return;
    }
    const key=m+'/'+z;
    if(cacheKey!==key){cacheKey=key;cache=data.map(d=>integrate(m,z,d.lo,d.hi));}
    $('m').value=Math.log10(m);
    txt('m-label',format(m)+' kg');txt('z-label',format(z));txt('f-label',format(f));
    rows=data.map((d,i)=>{
      const [full,shared,vqe,sampled]=cache[i], obs=all?d.allsky:d.observed, stat=all?d.allsky_stat:d.stat;
      return {lo:d.lo,hi:d.hi,obs,stat,sys_frac:d.sys_frac,err:Math.hypot(stat,obs*d.sys_frac),model:f*full,
        ratio:f*full/obs,match:full?obs/full:'',shared:f*shared,vqe:f*vqe,sampled:f*sampled,support:+(full>0)};
    });
    active=+$('bin').value;
    const d=rows[active];
    txt('energy',label(d));txt('observed',format(d.obs)+' ± '+format(d.err,2));
    txt('pred',d.support?format(d.model):'—');txt('ratio',d.support?pct(d.ratio):'—');
    match=d.match;
    txt('match',match?t('Equal at f = ','Eşitlik için f = ')+format(match):t('Above 100 kT','100 kT üzerinde'));
    $('equal').disabled=!(match>=1e-12&&match<=1);
    txt('hint',!d.support?t('This band starts beyond the numerical cutoff. No ratio is reported. Try a lighter black hole.','Bant sayısal kesimin ötesinde başlıyor. Oran vermiyorum. Daha küçük bir kütle dene.'):
      match>1?t('Even assigning all the dark matter to this population would fall short in this band.','Karanlık maddenin tamamını bu topluluğa ayırsam bile bu bandın şiddetine ulaşamam.'):
      t('Matching sets f so that the model alone fills the selected band. Compare the other bands before interpreting the result.','Eşleştirme, seçilen banttaki şiddetin tamamını model üretecek şekilde f değerini ayarlar. Sonucu yorumlamadan önce diğer bantlara bak.'));
    const hardness=rows[1].support?rows[1].model/rows[0].model:NaN;
    for(const [id,value] of [['hard-obs',rows[1].obs/rows[0].obs],['hard',hardness]]){
      txt(id,format(value));
      $(id).nextElementSibling.style.width=(Number.isFinite(value)?Math.min(100,100*value):0)+'%';
    }
    $('window').hidden=!d.shared;
    txt('overlap',d.shared?label(d)+' · '+t('','Hesapladığım birincil foton şiddetinin ')+pct(d.shared/d.model)+t(' of the predicted primary intensity lies inside the simulated window. Units in ',' kadarı devrenin frekans aralığında kalıyor. Birim ')+unit+'.':
      t('This energy band lies outside the circuit grid. I do not extrapolate a quantum result here.','Bu enerji bandı devrenin frekans aralığı dışında. Burada kuantum sonucunu ekstrapole etmiyorum.'));
    for(const [id,value] of [['bose',d.shared],['vqe',d.vqe],['aer',d.sampled]])txt(id,format(value));
    if(d.shared)txt('bias',t('Sampled / Bose = ','Örnekleme / Bose = ')+format(d.sampled/d.shared)+t(' within this window.',' (ortak aralık).'));
    plot();
  }
  $('chart').onclick=ev=>{
    const col=ev.target.closest('[data-i]');
    if(col){$('bin').value=col.dataset.i;update();}
  };
  function setMass(m){$('mass').value=String(m);update();}
  $('star').onclick=()=>setMass(star);
  $('hot').onclick=()=>setMass(1e12);
  $('default').onclick=()=>setMass(2e12);
  $('mass').oninput=update;
  $('m').oninput=()=>setMass(Number((10**(+$('m').value)).toPrecision(9)));
  for(const name of ['z','f','fit','bin'])$(name).oninput=update;
  $('reset').onclick=()=>{
    $('fit').value='region';$('f').value=-7;$('bin').value=0;$('z').value=5;setMass(2e12);
  };
  $('equal').onclick=()=>{if(match>=1e-12&&match<=1){$('f').value=Math.log10(match);update();}};
  $('export').onclick=()=>{
    if(!rows.length)return;
    const out=['mass_kg,fraction,zmax,fit,'+Object.keys(rows[0]).join(',')];
    for(const d of rows)out.push([+$('mass').value,10**(+$('f').value),+$('z').value,$('fit').value,...Object.values(d)].join(','));
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([out.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
    a.download='photon-bands.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  };
  window.addEventListener('particlemass',ev=>{if(ev.detail?.kg>0)setMass(ev.detail.kg);});
  window.addEventListener('resize',plot);
  const box=document.querySelector('#sky-lab .sk-box');
  box.hidden=false;
  try {
    update();
    $('fallback').hidden=true;
  } catch(error) {
    box.hidden=true;
    console.error('Sky comparison',error);
  }
})();
