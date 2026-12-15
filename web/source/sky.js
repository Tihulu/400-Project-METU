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
  // For a single hole the dimensionless number spectrum is independent of mass.
  // Use the same spin-one table as integrate(). A change in kT rescales the energy.
  // This is the emitted shape Q(E)/max Q, never a flux at the telescope.
  const shape=grid.filter(([w])=>w<=.8).map(([w,W])=>[8*pi*w,W/Math.expm1(8*pi*w)]);
  const [peakX,peakY]=shape.reduce((a,b)=>a[1]>b[1]?a:b);
  const energyText=mev=>mev<.001?format(mev*1e6,3)+' eV':format(mev,3)+' MeV';
  function source(kt){
    const end=shape[shape.length-1][0], unit=peakX*kt<.001?'eV':'MeV';
    const max=end*kt*(unit==='eV'?1e6:1);
    const exponent=(max>=.1&&max<1e4)?0:Math.floor(Math.log10(max*peakX/end));
    const factor=exponent?'10'+String(exponent).split('').map(a=>a==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[a]).join('')+' ':'';
    const X=x=>28+232*x/end, Y=y=>96-78*y/peakY;
    const path='M28 96'+shape.map(([x,y])=>'L'+X(x).toFixed(2)+' '+Y(y).toFixed(2)).join('');
    let svg='<path d="M28 18H260M28 57H260M28 96H260" stroke="#30424f"/>'+
      '<text x="20" y="22" text-anchor="end">1</text><text x="20" y="100" text-anchor="end">0</text>'+
      '<path d="'+path+'V96Z" fill="#ffbf7e18"/><path d="'+path+'" stroke="#ffbf7e" fill="none" stroke-width="2"/>'+
      '<path d="M'+X(peakX)+' 18V96" stroke="#ffbf7e" stroke-dasharray="3 4"/>'+
      '<circle cx="'+X(peakX)+'" cy="18" r="3.5" fill="#ffbf7e"/>';
    // Choose rounded tick labels without rounding the energy of the peak.
    const span=max/10**exponent, base=10**Math.floor(Math.log10(span/5));
    const step=base*[1,1.5,2,2.5,3,4,5,7.5,10].find(v=>v*base>=span/5);
    for(let i=0;i*step<=span;i++)svg+='<text x="'+X(end*i*step/span)+'" y="114" text-anchor="middle">'+format(i*step,4)+'</text>';
    $('source-chart').innerHTML=svg+'<text x="144" y="137" text-anchor="middle">'+
      t('Emitted energy','Yayılan foton enerjisi')+' ('+factor+unit+')</text>';
    txt('peak',t('Peak near ','Tepe ≈ ')+energyText(kt*peakX));
  }
  let cacheKey='',cache=[],rows=[],active=0,match=0,live=false;
  data.forEach((d,i)=>$('bin').add(new Option(label(d),i)));
  function plot(){
    if(!rows.length)return;
    const width=Math.max(266,Math.round($('chart').getBoundingClientRect().width)), small=width<460;
    const l=small?38:55, r=width-12, h=small?219:270, top=13;
    const scale=live?Math.max(-4,Math.ceil(Math.log10(Math.max(...rows.map(d=>d.model))*1.6))):-4;
    const floor=live?-12:-8;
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
      const gold='#ffbf7e',ice='#7bdbeb';
      const modelTitle=live?' · Model '+(d.support?format(d.model):'—'):'';
      svg+='<g data-i="'+i+'"><title>'+label(d)+' · EGRET '+format(d.obs)+modelTitle+'</title>'+
      '<rect x="'+x0+'" width="'+(x1-x0)+'" y="3" height="'+h+'" rx="3" fill="'+(i===active?'#ffbf7e20':'transparent')+'"/>'+
      '<path stroke="'+ice+'" stroke-width="1.7" fill="none" d="M'+(x0+1)+' '+y+'H'+(x1-1)+'M'+x+' '+up+'V'+down+'M'+(x-3)+' '+up+'h6M'+(x-3)+' '+down+'h6"/>'+
      '<circle fill="'+ice+'" cx="'+x+'" cy="'+y+'" r="3.3"/>';
      if(live){
        if(d.support && d.model>=10**floor)svg+='<path fill="'+gold+'" stroke="#141820" d="M'+x+' '+(Y(d.model)-6)+'l6 6 -6 6 -6 -6Z"/>';
        else svg+='<path stroke="'+(d.support?gold:'#728194')+'" stroke-width="2" fill="none" d="M'+(x-4)+' '+(h-5)+(d.support?'l4 4 4 -4m-4 4v-12':'h8')+'"/>';
      }
      svg+='</g>';
    }
    $('chart').setAttribute('viewBox','0 0 '+width+' '+(h+29));
    $('chart').innerHTML=svg;
  }
  function update(){
    const m=+$('mass').value, z=+$('z').value, f=10**(+$('f').value), all=$('fit').value==='all';
    const valid=$('mass').validity.valid&&m>0;
    live=valid&&m>=1e12&&m<=1e14;
    window.dispatchEvent(new CustomEvent('skymass',{detail:{kg:valid?m:null}}));
    const kt=hbar*c**3/(8*pi*G*m);
    txt('temp',valid?format(kt/k)+' K':'—');
    txt('kt',valid?format(kt)+' MeV':'—');
    txt('scale',valid?format(30/kt):'—');
    $('live').dataset.view=live?'population':'observations';
    for(const node of $('live').querySelectorAll('[data-sk-model]'))node.hidden=!live;
    $('source').hidden=!valid;
    if(valid)source(kt);
    $('gap').hidden=live||!valid;
    $('out').hidden=live;
    for(const [key,value] of [['star',star],['hot',1e12],['default',2e12]])
      $(key).setAttribute('aria-pressed',String(Math.abs(m/value-1)<1e-10));
    // Both foreground fits are observations. Their values do not depend on
    // the chosen black hole, even while the user is editing the mass field.
    rows=data.map(d=>{
      const obs=all?d.allsky:d.observed, stat=all?d.allsky_stat:d.stat;
      return {lo:d.lo,hi:d.hi,obs,stat,sys_frac:d.sys_frac,err:Math.hypot(stat,obs*d.sys_frac)};
    });
    active=+$('bin').value;
    const d=rows[active];
    txt('energy',label(d));txt('observed',format(d.obs)+' ± '+format(d.err,2));
    if(!live){
      match=0;
      $('equal').disabled=true;
      for(const id of ['ratio','pred','match','hard','vqe','bose','aer','bias','hint','overlap'])txt(id,'');
      const cold=valid&&30/kt>100;
      txt('out',valid?((cold?t('The Hawking spectrum peaks far below the first EGRET band at 30 MeV. ',
        'Hawking spektrumunun tepesi, EGRET’in ilk bandının başladığı 30 MeV’in çok altında. '):'')+
        t('The blue bands show the EGRET background. To compare it with a population of black holes, choose a mass from 10¹² to 10¹⁴ kg.',
          'Mavi çizgiler EGRET arka planını gösteriyor. Kara delik topluluğunun katkısını da görmek için 10¹² ile 10¹⁴ kg arasında bir kütle seç.')):
        t('Enter a mass from 1 to 10⁵⁰ kg to see the Hawking spectrum. The EGRET data remain available.',
          'Hawking spektrumu için 1 ile 10⁵⁰ kg arasında bir kütle gir. EGRET verilerini incelemeye devam edebilirsin.'));
      txt('separation',valid?format(d.lo/(peakX*kt),3):'');
      plot();
      return;
    }
    const key=m+'/'+z;
    if(cacheKey!==key){cacheKey=key;cache=data.map(d=>integrate(m,z,d.lo,d.hi));}
    $('m').value=Math.log10(m);
    txt('m-label',format(m)+' kg');txt('z-label',format(z));txt('f-label',format(f));
    rows.forEach((row,i)=>{
      const [full,shared,vqe,sampled]=cache[i];
      Object.assign(row,{model:f*full,ratio:f*full/row.obs,match:full?row.obs/full:'',
        shared:f*shared,vqe:f*vqe,sampled:f*sampled,support:+(full>0)});
    });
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
  function setMass(m){$('mass').value=m>1e14?m.toExponential(10):String(m);update();}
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
    const out=[(live?'mass_kg,fraction,zmax,':'')+'fit,'+Object.keys(rows[0]).join(',')];
    const prefix=live?[+$('mass').value,10**(+$('f').value),+$('z').value]:[];
    for(const d of rows)out.push([...prefix,$('fit').value,...Object.values(d)].join(','));
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([out.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
    a.download=live?'photon-bands.csv':'egret-bands.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  };
  window.addEventListener('particlemass',ev=>{if(ev.detail?.kg>0)setMass(ev.detail.kg);});
  window.addEventListener('resize',plot);
  const box=document.querySelector('#sky-lab .sk-box');
  box.hidden=false;
  try {
    const preset=new URLSearchParams(location.search).get('skyMass');
    if(preset==='star')setMass(star);
    else if(preset==='hot')setMass(1e12);
    else update();
    $('fallback').hidden=true;
  } catch(error) {
    box.hidden=true;
    console.error('Sky comparison',error);
  }
})();
