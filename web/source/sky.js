// SPDX-License-Identifier: AGPL-3.0-only
// Forward model in the same units as further/sky.py. No network requests.
;(() => {
  'use strict';
  const $=name=>document.getElementById('sk-'+name);
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const pi=Math.PI, c=299792458, G=6.67430e-11, e=1.602176634e-19;
  const hbar=6.62607015e-34/(2*pi*e*1e6), k=1.380649e-23/(e*1e6); // MeV s, MeV/K
  const H0=67400/3.0856775814913673e22, om=.315, ol=1-om, rho=.265*3*H0**2/(8*pi*G);
  const star=10*1.3271244e20/G,ceiling=1e9*star, limit=100/(8*pi);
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
  const h=2*pi*hbar, thermalMass=hbar*c**3/(8*pi*G); // MeV s, MeV kg
  const energyText=mev=>mev<.001?scientific(mev*1e6)+' eV':scientific(mev)+' MeV';
  const power=n=>'10'+String(n).split('').map(a=>a==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[a]).join('');
  const scientific=x=>format(x).replace(/e(-?\d+)$/,(_,n)=>' × '+power(n));
  const wavelength=metres=>{
    const [scale,unit]=[[1e3,'km'],[1,'m'],[1e-3,'mm'],[1e-6,'µm'],[1e-9,'nm'],[1e-12,'pm'],[1e-15,'fm']]
      .find(([s])=>metres>=s)||[1,'m'];
    return format(metres/scale)+' '+unit;
  };
  // Q(E) dE = c³/(πGM) × W(w) dw / expm1(8πw). Integrate only the
  // tabulated interval, once for all masses. Both polarizations are included.
  let numberIntegral=0;
  for(let i=1;i<grid.length;i++){
    const left=grid[i-1][0], half=(grid[i][0]-left)/2;
    for(const [x,g] of gl){
      const w=left+(x+1)*half;
      numberIntegral+=half*g*Math.exp(interp(logs,Math.log(w)))/Math.expm1(8*pi*w);
    }
  }
  let axis='auto';
  function source(kt){
    const peak=peakX*kt, nu=peak/h, frequency=axis==='frequency'||(axis==='auto'&&peak<.001);
    const end=shape[shape.length-1][0], unit=frequency?'Hz':peak<.001?'eV':'MeV';
    const max=end*kt*(frequency?1/h:unit==='eV'?1e6:1);
    const exponent=(max>=.1&&max<1e4)?0:Math.floor(Math.log10(max*peakX/end));
    const factor=exponent?power(exponent)+' ':'';
    $('frequency-mode').setAttribute('aria-pressed',String(frequency));
    $('energy-mode').setAttribute('aria-pressed',String(!frequency));
    const X=x=>28+232*x/end, Y=y=>96-78*y/peakY;
    const path='M28 96'+shape.map(([x,y])=>'L'+X(x).toFixed(2)+' '+Y(y).toFixed(2)).join('');
    let svg='<path d="M28 18H260M28 57H260M28 96H260" stroke="#30424f"/>'+
      '<text x="20" y="22" text-anchor="end">1</text><text x="20" y="100" text-anchor="end">0</text>'+
      '<path d="'+path+'V96Z" fill="#ffbf7e18"/><path d="'+path+'" stroke="#ffbf7e" fill="none" stroke-width="2"/>'+
      '<path d="M'+X(peakX)+' 18V96" stroke="#ffbf7e" stroke-dasharray="3 4"/>'+
      '<circle cx="'+X(peakX)+'" cy="18" r="3.5" fill="#ffbf7e"/>';
    const span=max/10**exponent, base=10**Math.floor(Math.log10(span/5));
    const step=base*[1,1.5,2,2.5,3,4,5,7.5,10].find(v=>v*base>=span/5);
    for(let i=0;i*step<=span;i++)svg+='<text x="'+X(end*i*step/span)+'" y="114" text-anchor="middle">'+format(i*step,4)+'</text>';
    $('source-chart').innerHTML=svg+'<text x="144" y="137" text-anchor="middle">'+
      (frequency?t('Frequency','Frekans'):t('Emitted energy','Yayılan foton enerjisi'))+' ('+factor+unit+')</text>';
    txt('peak',energyText(peak));
    txt('frequency',format(nu)+' Hz');
    txt('wavelength',wavelength(c/nu));
    txt('rate',format(8*kt*numberIntegral/hbar)+t(' photons/s',' foton/s'));
  }
  // Common energy coordinate at z=0. Keep it fixed across the mass sweep.
  // Only extend it if the user enters an extreme mass in the number field.
  function ruler(){
    if($('source').hidden)return;
    const svg=$('ruler'), width=Math.max(210,Math.round(svg.getBoundingClientRect().width));
    const peak=Math.log10(1e6*peakX*thermalMass/+$('mass').value);
    const left=Math.min(-13,Math.floor(peak)-1), right=Math.max(11,Math.ceil(peak)+1);
    const X=v=>14+(width-28)*(v-left)/(right-left);
    const step=3*Math.max(1,Math.ceil(44*(right-left)/(width-28)/3));
    const dot=X(peak), start=X(Math.log10(30e6)), stop=X(10), d=data[active];
    const a=X(Math.log10(d.lo*1e6)), b=X(Math.log10(d.hi*1e6));
    const gold='#ffbf7e', blue='#7bdbeb';
    const textAt=(x,y,s,color='#b4c6d6',anchor='middle')=>'<text x="'+x+'" y="'+y+'" fill="'+color+'" text-anchor="'+anchor+'">'+s+'</text>';
    let drawing='<path d="M14 39H'+(width-14)+'" stroke="#4b6374" stroke-width="2"/>';
    for(let i=left;i<=right;i++){
      const x=X(i), major=i%step===0;
      drawing+='<path d="M'+x+' 45v'+(major?7:3)+'" stroke="#688196"/>';
      if(major&&x>=18&&x<=width-18)drawing+=textAt(x,67,power(i));
    }
    const labelX=Math.max(24,Math.min(width-24,dot));
    const bands=[[250e3*h*1e6,9.18e6*h*1e6,80,'RAE-2'],[.514e6,8e6,100,'SPI'],[.8e6,30e6,80,'COMPTEL']];
    for(const [lo,hi,y,name] of bands){
      const x=X(Math.log10(lo)), end=X(Math.log10(hi));
      const right=name==='RAE-2',offset=(end+x)/2;
      const y1=right&&width<390?119:y;
      drawing+='<path d="M'+offset+' 40V'+y1+'" stroke="#315361" stroke-dasharray="2 3"/>'+
        '<path d="M'+x+' '+y1+'H'+end+'" stroke="'+blue+'" stroke-width="4"/>'+
        textAt(right?end+6:x-6,y1+4,name,blue,right?'start':'end');
    }
    drawing+='<rect x="'+start+'" y="33" width="'+(stop-start)+'" height="12" rx="3" fill="#357684"/>'+
      '<rect x="'+a+'" y="33" width="'+(b-a)+'" height="12" fill="'+blue+'"/>'+
      '<path d="M'+dot+' 22V39" stroke="'+gold+'" stroke-width="2"/>'+
      '<circle cx="'+dot+'" cy="39" r="5.5" fill="'+gold+'" stroke="#0a141c" stroke-width="1.5"/>'+
      textAt(labelX,15,t('Peak','Tepe'),gold)+
      textAt(0,143,t('Energy · eV (log)','Enerji · eV (log)'),'#b4c6d6','start')+
      textAt(width,143,width>310?'▰ EGRET · 30 MeV – 10 GeV':'▰ EGRET',blue,'end');
    svg.setAttribute('viewBox','0 0 '+width+' 150');
    svg.innerHTML=drawing;
  }
  function explain(m,kt,d){
    const ratio=d.lo/(peakX*kt);
    const position=ratio>=1e6 ?
      t('The peak is about '+format(Math.log10(ratio),3)+' orders of magnitude below the start of the '+label(d)+' band.',
        'Tepe, '+label(d)+' bandının alt sınırından yaklaşık '+format(Math.log10(ratio),3)+' mertebe aşağıda.') :
      ratio>1 ?
      t('The lower edge of '+label(d)+' is '+format(ratio)+' times the peak energy.',
        label(d)+' bandının alt sınırı, tepe enerjisinin '+format(ratio)+' katı.') :
      peakX*kt<=d.hi ? t('The peak falls in the '+label(d)+' band.', 'Tepe '+label(d)+' bandında.') :
      t('The peak is above the '+label(d)+' band.', 'Tepe '+label(d)+' bandının üzerinde.');
    const note=m>=star/10 ? t('The EGRET points below are background measurements only. The button changes the source mass to try the gamma-ray calculation.',
      'Aşağıdaki EGRET noktaları bu kütlede yalnızca arka planı gösteriyor. Gama ışını hesabını denemek için düğmeyle kaynak kütlesini değiştirebilirsin.') :
      !live&&30/kt>100 ?
      t('EGRET cannot see this peak. Lower the mass to move it to the right, or try a population of much smaller black holes.',
        'Bu tepe EGRET’in ölçüm aralığının dışında. Kütleyi azaltarak tepeyi sağa kaydırabilir ya da çok daha küçük kara deliklerden oluşan bir topluluğu deneyebilirsin.') :
      !live ? t('The blue lines below show the sky background. I model populations only for 10¹²–10¹⁴ kg.',
      'Aşağıdaki mavi çizgiler gökyüzü arka planını gösteriyor. Topluluk hesabını 10¹²–10¹⁴ kg aralığıyla sınırladım.') :
      d.lo/kt>=100 ? t('This band starts beyond the 100 kT cutoff. A dash means the integral was skipped.',
        'Bant 100 kT sınırının ötesinde başlıyor. Çizgi, bu bantta integralin hesaplanmadığını gösterir.') :
      t('For the population below, redshift moves photons to lower energies.',
        'Aşağıdaki topluluk hesabında kırmızıya kayma, fotonları daha düşük enerjilere taşır.');
    txt('out',position+' '+note);
    const logMass=Math.log10(m);
    if(document.activeElement!==$('sweep')||logMass<+$('sweep').min||logMass>+$('sweep').max+1e-10){
      $('sweep').min=Math.min(12,Math.floor(logMass));
      $('sweep').max=m>ceiling*(1+1e-10)?Math.ceil(logMass):Math.log10(ceiling);
    }
    $('sweep').value=logMass;
    const readout=m>=.001*star?scientific(10*m/star)+' M☉':scientific(m)+' kg';
    txt('sweep-label',readout);
    $('sweep').setAttribute('aria-valuetext',readout);
    $('sweep').nextElementSibling.firstElementChild.textContent=power(+$('sweep').min)+' kg';
    $('sweep').nextElementSibling.lastElementChild.textContent=+$('sweep').max>Math.log10(ceiling)?power(+$('sweep').max)+' kg':'10¹⁰ M☉';
    ruler();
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
    const transfer=document.getElementById('st-transfer');
    $('observatory').href=(transfer?'../':'')+(tr?'observatory/tr.html':'observatory/index.html')+
      (valid?'?'+new URLSearchParams({mass:String(m),fraction:String(f),z:String(z)}):'');
    live=valid&&m>=1e12&&m<=1e14;
    window.dispatchEvent(new CustomEvent('skymass',{detail:{kg:valid?m:null}}));
    const kt=thermalMass/m;
    txt('temp',valid?format(kt/k)+' K':'—');
    txt('kt',valid?format(kt)+' MeV':'—');
    const large=valid&&m>=Stellar.solar*(1-1e-9);
    txt('scale-name',large?'T(CMB) / T(H)':'30 MeV / kT');
    txt('scale',valid?format(large?2.72548*k/kt:30/kt):'—');
    if(document.activeElement!==$('suns'))$('suns').value=valid?Number((m/Stellar.solar).toPrecision(10)):'';
    // The full lab keeps its shell independent until the reader transfers a mass.
    if(transfer){
      transfer.hidden=!large || m>1e19*Stellar.solar;
      document.getElementById('st-ten').hidden=!transfer.hidden;
    }else Stellar.draw(valid?m:0);
    document.querySelectorAll('#sky-lab [data-star]').forEach(b=>{
      b.setAttribute('aria-pressed',String(large&&Math.abs(m/(+b.dataset.star*Stellar.solar)-1)<1e-8));
    });
    $('live').dataset.view=live?'population':'observations';
    for(const node of $('live').querySelectorAll('[data-sk-model]'))node.hidden=!live;
    $('source').hidden=!valid;
    if(valid)source(kt);
    $('gap').hidden=live||!valid;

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
    if(valid)explain(m,kt,d);
    txt('energy',label(d));txt('observed',format(d.obs)+' ± '+format(d.err,2));
    if(!live){
      match=0;
      $('equal').disabled=true;
      for(const id of ['ratio','pred','match','hard','vqe','bose','aer','bias','hint','overlap'])txt(id,'');
      if(!valid)txt('out',t('Enter a mass from 1 to 10⁵⁰ kg to see the Hawking spectrum. The EGRET data remain available.',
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
    txt('hint',!d.support?t('No ratio is available beyond 100 kT. Select 30–50 MeV at 2 × 10¹² kg to compare both curves.','100 kT sınırının ötesinde oran hesaplamıyorum. İki sonucu karşılaştırmak için 2 × 10¹² kg ve 30–50 MeV seç.'):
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
  // Keep the experiment in the link, including the selected band. Changing
  // a range input redraws immediately and commits the URL on change.
  function saveState(){
    if(!$('mass').validity.valid||!+$('mass').value)return;
    const url=new URL(location.href), m=+$('mass').value;
    const fields={skyMass:Math.abs(m/star-1)<1e-10?'star':m===1e12?'hot':String(m),
      skyBin:$('bin').value, skyFit:$('fit').value, skyZ:$('z').value, skyF:$('f').value, skyAxis:axis};
    const defaults={skyMass:'2000000000000',skyBin:'0',skyFit:'region',skyZ:'5',skyF:'-7',skyAxis:'auto'};
    for(const [key,value] of Object.entries(fields)){
      if(value===defaults[key])url.searchParams.delete(key);
      else url.searchParams.set(key,value);
    }
    Stellar.params(url.searchParams);
    if(!url.hash&&box.contains(document.activeElement))url.hash='sky-lab';
    if(location.protocol!=='file:'&&url.href!==location.href)history.replaceState(history.state,'',url);
    window.dispatchEvent(new CustomEvent('skysettings',{detail:url.search}));
  }
  $('chart').onclick=ev=>{
    const col=ev.target.closest('[data-i]');
    if(col){$('bin').value=col.dataset.i;update();saveState();}
  };
  function setMass(m,save=true){
    $('mass').value=m>1e14?m.toExponential(10):String(m);
    update();
    if(save)saveState();
  }
  window.addEventListener('stellarsettings',saveState);
  for(const b of document.querySelectorAll('#sky-lab [data-star]'))b.onclick=()=>setMass(+b.dataset.star*Stellar.solar);
  $('suns').oninput=()=>{
    if(+$('suns').value>0)setMass(+$('suns').value*Stellar.solar);
    else{$('mass').value='';update();}
  };
  $('suns').onchange=saveState;
  $('star').onclick=()=>setMass(star);
  $('hot').onclick=()=>setMass(1e12);
  $('default').onclick=()=>setMass(2e12);
  $('compare').onclick=()=>{
    $('bin').value=0;
    setMass(2e12);
    $('live').scrollIntoView({block:'start'});
  };
  $('sweep').oninput=()=>{
    const logMass=+$('sweep').value;
    const m=Math.abs(logMass-Math.log10(ceiling))<1e-10?ceiling:Number((10**logMass).toPrecision(10));
    setMass(m,false);
  };
  $('m').oninput=()=>setMass(Number((10**(+$('m').value)).toPrecision(9)),false);
  $('mass').oninput=()=>{update();saveState();};
  for(const name of ['z','f','fit','bin'])$(name).oninput=update;
  for(const name of ['mass','m','sweep','z','f','fit','bin'])$(name).onchange=saveState;
  for(const mode of ['frequency','energy'])$(mode+'-mode').onclick=()=>{
    axis=mode;
    source(thermalMass/+$('mass').value);
    saveState();
  };
  $('reset').onclick=()=>{
    if(!document.getElementById('st-transfer'))Stellar.reset();
    axis='auto';$('fit').value='region';$('f').value=-7;$('bin').value=0;$('z').value=5;setMass(2e12);
  };
  $('equal').onclick=()=>{if(match>=1e-12&&match<=1){$('f').value=Math.log10(match);update();saveState();}};
  function csv(filename,out){
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([out.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
    a.download=filename;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  }
  $('source-export').onclick=()=>{
    const m=+$('mass').value;
    if(!$('mass').validity.valid||!m)return;
    const out=['mass_kg,w,E_MeV,frequency_Hz,wavelength_m,Q_per_s_MeV,Q_relative'];
    for(const [w,W] of grid){
      const energy=8*pi*w*thermalMass/m, y=W/Math.expm1(8*pi*w);
      out.push([m,w,energy,energy/h,c*h/energy,y/(pi*hbar),y/peakY].join(','));
    }
    csv('hawking-source.csv',out);
  };
  $('export').onclick=()=>{
    if(!rows.length)return;
    const keys=Object.keys(rows[0]);
    const out=[(live?'mass_kg,fraction,zmax,':'')+'fit,'+keys.join(',')];
    const prefix=live?[+$('mass').value,10**(+$('f').value),+$('z').value]:[];
    for(const d of rows){
      const fields=keys.map(key=>{
        if(!d.support&&['model','ratio','match'].includes(key))return '';
        if(!d.shared&&['shared','vqe','sampled'].includes(key))return '';
        return d[key];
      });
      out.push([...prefix,$('fit').value,...fields].join(','));
    }
    csv(live?'photon-bands.csv':'egret-bands.csv',out);
  };
  window.addEventListener('particlemass',ev=>{if(ev.detail?.kg>0)setMass(ev.detail.kg);});
  window.addEventListener('resize',()=>{plot();ruler();});
  const box=document.querySelector('#sky-lab .sk-box');
  box.hidden=false;
  try {
    const params=new URLSearchParams(location.search);
    const preset=params.get('skyMass'), mode=params.get('skyAxis');
    if(['frequency','energy'].includes(mode))axis=mode;
    for(const [param,name] of [['skyBin','bin'],['skyFit','fit'],['skyF','f'],['skyZ','z']]){
      const raw=params.get(param), el=$(name);
      if(!raw)continue;
      if(el.options?Array.from(el.options).some(o=>o.value===raw):+raw>=+el.min&&+raw<=+el.max)el.value=raw;
    }
    if(preset==='star'||(!preset&&location.hash==='#source-bands'))setMass(star,false);
    else if(preset==='hot')setMass(1e12,false);
    else if(+preset>=1&&+preset<=1e50)setMass(+preset,false);
    else update();
    $('fallback').hidden=true;
  } catch(error) {
    box.hidden=true;
    console.error('Sky comparison',error);
  }
})();
