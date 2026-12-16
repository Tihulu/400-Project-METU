// SPDX-License-Identifier: AGPL-3.0-only
// Shared by the guide, the clean shell study and the multi-wavelength page.
;(()=>{
  'use strict';
  const data=/*DATA*/null, root=document.getElementById('stellar');
  if(!root)return;
  const {PI:pi,sqrt,cos,sin,log10,abs,max,min}=Math;
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const $=k=>document.getElementById('st-'+k);
  const gold='#ffc182', blue='#86e7df', ink='#eff3f8',gray='#a8bacd',line='#3b5261';
  const n=(v,d=4)=>Number(v.toPrecision(d)).toLocaleString(tr?'tr-TR':'en-US',{useGrouping:false,
    maximumSignificantDigits:d,notation:v!==0&&(abs(v)<.001||abs(v)>=1e5)?'scientific':'standard'}).replace('E','e');
  const pct=v=>tr?'%'+n(100*v):n(100*v)+'%';
  const val=(k,v,unit='',d=4)=>{$(k).dataset.value=String(v);$(k).textContent=n(v,d)+unit;};
  const text=(k,s)=>$(k).textContent=s;
  const gm=1.3271244e20,c=299792458,h=6.62607015e-34,G=6.67430e-11,solar=gm/G;
  const hzUnit=sqrt(1e6*1.602176634e-19**2/(9.1093837139e-31*8.8541878188e-12))/(2*pi);
  const voyager=Math.log10(.08), q=Math.exp(-8*pi*data.w);
  const source=(href,label)=>{$('ref').href=href;text('ref',label+' ↗');};
  const label=(x,y,s,color=gray,anchor='middle')=>`<text x="${x}" y="${y}" style="fill:${color}" text-anchor="${anchor}">${s}</text>`;
  const mark=(x,y,r,color)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${color}" stroke="#09131d" stroke-width=".8"/>`;
  const path=(x,y,a,b,color=line,w=1)=>`<path d="M${x} ${y}L${a} ${b}" stroke="${color}" stroke-width="${w}"/>`;
  const width=k=>max(190,Math.round($(k).getBoundingClientRect().width));
  function display(k,w,height,g){
    $(k).setAttribute('viewBox',`0 0 ${w} ${height}`);
    $(k).innerHTML=g;
  }
  function limits(m){
    const x=log10(m), rows=data.ogle;
    if(x < -6-1e-10||x > 4+1e-10)return null;
    const i=max(0,min(99,Math.floor((x+6)*10))), a=rows[i],b=rows[i+1];
    const f=max(0,min(1,(x-a[0])/(b[0]-a[0])));
    return [1,2,3].map(j=>a[j]*(b[j]/a[j])**f);
  }
  // Rounded Gaia BH3 solution from Table 2, checked against Table C.1.
  function velocity(bjd){
    const p=4253.1,e=.7291,omega=77.34*pi/180;
    const K=2*pi*16.17*149597870.7*sin(110.58*pi/180)/(p*86400*sqrt(1-e*e));
    const a=2*pi*(bjd-2458177.39)/p;
    let E=a;
    for(let i=0;i<12;i++)E-=(E-e*sin(E)-a)/(1-e*cos(E));
    const nu=Math.atan2(sqrt(1-e*e)*sin(E),cos(E)-e);
    return -357.31+K*(cos(nu+omega)+e*cos(omega));
  }
  let m,freq,critical,temperature;
  const at=x=>abs(m/x-1)<1e-7;
  function plasma(){
    const ne=10**+$('ne').value,fp=hzUnit*sqrt(ne);
    val('density',ne);val('fp',fp,' Hz');val('freq',freq,' Hz',5);
    $('dilute').disabled=critical<=1e-22;
    const w=width('wave'),lo=Math.floor(log10(min(fp,freq)))-1,hi=Math.ceil(log10(max(fp,freq)))+1;
    const x=f=>14+(w-28)*(log10(f)-lo)/(hi-lo),p=x(fp),s=x(freq);
    let g=path(14,32,w-14,32,line,3)+path(p,32,w-14,32,blue,3);
    const step=max(1,Math.ceil(54*(hi-lo)/(w-28)));
    for(let i=lo;i<=hi;i+=step){
      const a=x(10**i);
      g+=path(a,37,a,42)+label(a,56,'1e'+i,gray,a<27?'start':a>w-27?'end':'middle');
    }
    g+=path(p,13,p,35,blue,1.4)+mark(s,32,5,gold)+label(p,10,'νₚ',blue)+label(s,23,'ν*',gold);
    display('wave',w,63,g);
    text('pass',(freq>fp?t('The peak clears this local cutoff.','Tepe bu yerel eşiğin üzerinde.'):
      t('The peak cannot propagate through this plasma.','Tepe frekansındaki dalga bu plazmada yayılamaz.'))+
      t(' At this mass the critical density is ',' Bu kütlede kritik yoğunluk ')+n(critical)+' cm⁻³.');
    text('cmb',t('At ','')+n(temperature)+' K'+t(', the hole is colder than the microwave background by a factor of ',
      ' sıcaklığındaki kara delik için mikrodalga arka planının sıcaklığı bunun ')+n(2.72548/temperature)+
      t('. In that bath, photon absorption outweighs emission. The spectrum shows only outgoing photons.',
        ' katı. Bu ortamda kara delik yaydığından daha fazla foton enerjisi soğurur. Tayf yalnızca yayımı gösteriyor.'));
  }
  function evidence(){
    const bounds=limits(m),w=width('obschart'),X=(v,l,r)=>14+(w-28)*(v-l)/(r-l);
    const bar=(x,y,a,b)=>path(a,y,b,y,blue,2)+path(a,y-5,a,y+5,blue)+path(b,y-5,b,y+5,blue)+mark(x,y,4.7,blue);
    let g='',height=122;
    const named=data.bands.find(r=>at(r.mass_solar));
    text('title',(named?named.name+' · ':'')+n(m,6)+' M☉');
    text('tag',t('Schwarzschild reference','Schwarzschild modeli'));
    text('context',at(10)?t('10 M☉ is a reference mass. V404 Cyg is a nearby example in mass at 9 M☉. Its measured flux belongs to that binary alone.',
      '10 M☉ bir referans kütle. Ona kütlece yakın olan V404 Cyg için 9 M☉ alıyorum. Ölçülen akı yalnızca bu ikili sisteme ait.'):
      at(9)?t('I adopt the estimated 9 solar masses of V404 Cyg. Its companion contributes to the visible light.',
      'V404 Cyg için 9 Güneş kütlesi kestirimini kullandım. Görünür ışığa eşlikçi yıldız da katkıda bulunuyor.'):
      at(6.5e9)?t('I use the EHT mass of 6.5 billion solar masses and compare it with the compact radio emission from the nucleus.',
      'EHT’nin 6,5 milyar Güneş kütlesi kestirimini ve çekirdeğin kompakt radyo ışınımını karşılaştırıyorum.'):
      at(21.2)?t('Radio astrometry and optical data give 21.2 ± 2.2 M☉. I use that mass and omit spin and accretion.',
      'Radyo astrometrisi ve optik veriler 21,2 ± 2,2 M☉ veriyor. Bu kütleyi kullanıp dönme ve madde yığılmasını ihmal ettim.'):
      at(32.7)?t('Gaia inferred 32.70 ± 0.82 M☉ from the orbit of a visible star. The peak frequency comes from that mass.',
      'Gaia, görünür yıldızın yörüngesinden 32,70 ± 0,82 M☉ kütle çıkardı. Tepe frekansını bu kütleden hesapladım.'):
      at(4297000)?t('I use the stellar-orbit mass of (4.297 ± 0.013) million solar masses for the Galactic centre.',
      'Galaksi merkezi için yıldız yörüngelerinden çıkarılan 4,297 ± 0,013 milyon Güneş kütlesini kullandım.'):
      t('This is a trial mass. Change the plasma density below or choose a measured system to test its orbit or shadow.',
      'Bu bir deneme kütlesi. Aşağıda plazma yoğunluğunu değiştir veya yörüngeyi ya da gölgeyi sınamak için gözlenmiş bir sistem seç.'));
    const note=$('ogle');
    note.hidden=!bounds;
    note.dataset.value=bounds?bounds[0]:'';
    if(bounds)note.innerHTML=`<a href="https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt">OGLE · ${t('strict 95% limit','%95 sıkı üst sınır')} ↗</a> <b>${bounds[0]<1?pct(bounds[0]):'—'}</b>`;
    $('rv').hidden=!at(32.7);
    $('shadow').hidden=!at(4297000);
    if(at(32.7))$('rvrows').innerHTML=data.gaia.map(r=>
      '<tr><td>'+n(r.bjd_utc,11)+'</td><td>'+n(r.rv_kms,6)+' ± '+n(r.error_kms)+'</td><td>'+n(velocity(r.bjd_utc),5)+'</td></tr>').join('');
    if(at(32.7)){
      text('test',t('Does the orbit predict the spectra?','Yörünge tayfları öngörüyor mu?'));
      text('obs',t('I used the published orbit to predict the companion’s radial velocity at four epochs left out of the Gaia fit. The plot shows observed minus predicted velocity.',
        'Yayımlanan yörüngeyle, Gaia uyumuna katılmayan dört tarihte eşlikçi yıldızın radyal hızını hesapladım. Grafik ölçülen hızdan tahmini çıkarıyor.'));
      height=175;
      const x=v=>w*.57+v*w*.40;
      g=path(x(0),4,x(0),141,ink);
      data.gaia.forEach(({instrument,bjd_utc,rv_kms,error_kms},i)=>{
        const v=rv_kms-velocity(bjd_utc),y=18+i*34;
        g+=label(0,y+4,instrument,gray,'start')+bar(x(v),y,x(v-error_kms),x(v+error_kms));
      });
      for(const tick of [-.5,0,.5])g+=label(x(tick),159,n(tick));
      g+=label(w,173,'km/s',gray,'end');
      text('interpret',t('RMS residual 0.44 km/s. Bars show spectral errors only. The systemic velocity alone has an uncertainty of 0.44 km/s. These four spectra check the orbit, not Hawking photons.',
        'Hız farklarının karelerinin ortalamasının karekökü (RMS) 0,44 km/s. Çubuklar yalnızca tayf ölçümünün hatasını gösteriyor. Sistemik hızın tek başına belirsizliği 0,44 km/s. Dört tayf yörüngeyi sınıyor.'));
      source('https://www.eso.org/public/archives/releases/sciencepapers/eso2408/eso2408a-panuzzo-et-al.pdf#page=14','Gaia · '+t('Tables 2 and C.1','Tablo 2 ve C.1'));
    }else if(at(4297000)){
      text('test',t('How wide is the shadow?','Gölgenin çapı ne kadar?'));
      text('obs',t('The orbit fit gives θg = GM/(Dc²) = 5.125 μas. For a nonrotating hole, 6√3 θg predicts a diameter of 53.26 μas. EHT infers 48.7 ± 7.0 μas.',
        'Yörünge uyumundan θg = GM/(Dc²) = 5,125 μas. Dönmeyen bir kara deliğin gölge çapı 6√3 θg = 53,26 μas. EHT’nin çıkardığı çap 48,7 ± 7,0 μas.'));
      const x=v=>X(v,35,65),pred=6*sqrt(3)*5.125;
      g=label(0,14,'EHT · 48.7 ± 7.0 μas',blue,'start')+bar(x(48.7),39,x(41.7),x(55.7))+
        path(x(pred),18,x(pred),62,gold,2)+label(x(pred),78,n(pred),gold)+path(14,90,w-14,90);
      for(const v of [35,45,55,65])g+=label(x(v),108,v);
      text('interpret',t('The prediction falls inside the quoted interval. The bright ring measures 51.8 ± 2.3 μas. Inferring the shadow from it takes a model. This checks light bending, not the cavity energy.',
        'Öngörü yayımlanan aralıkta kalıyor. Parlak halkanın çapı 51,8 ± 2,3 μas. Bundan gölge çapını çıkarmak için bir model gerekiyor. Burada ışığın bükülmesini sınıyoruz.'));
      source('https://doi.org/10.3847/2041-8213/ac6674','EHT · '+t('Table 1','Tablo 1'));
    }else if(at(21.2)){
      text('test',t('How far can the peak move?','Tepe ne kadar kayabilir?'));
      const low=freq*m/23.4,high=freq*m/19;
      text('obs',t('Using the two ends of the mass interval, the predicted vacuum peak spans ','Kütle aralığının iki ucunda, vakumdaki tepe frekansı ')+
        n(low)+'–'+n(high)+t(' Hz. More mass gives a lower frequency.',' Hz aralığına düşüyor. Kütle büyüdükçe frekans azalıyor.'));
      const x=v=>X(v,300,400);
      g=label(0,16,t('Frequency from mass · Hz','Kütleden hesaplanan frekans · Hz'),blue,'start')+
        bar(x(freq),45,x(low),x(high))+path(14,70,w-14,70);
      for(const v of [300,350,400])g+=label(x(v),90,v);
      text('interpret',t('The interval propagates the published mass uncertainty alone. The X-rays in this binary are associated with accretion. No thermal peak was measured here.',
        'Aralık yalnız yayımlanan kütle belirsizliğinden geliyor. İkilideki X ışınları madde yığılmasıyla ilişkili. Burada bir Hawking tepesi ölçülmedi.'));
      source('https://arxiv.org/abs/2102.09091','Miller-Jones et al. (2021)');
    }else if(bounds){
      text('test',t('How much dark matter could they make up?','Karanlık maddenin ne kadarını oluşturabilirler?'));
      text('obs',t('OGLE measured the brightening of stars in the Large Magellanic Cloud. Each row gives a 95% upper limit for compact objects of this mass.',
        'OGLE, Büyük Macellan Bulutu’ndaki yıldızların parlaklık değişimlerini izledi. Her satır bu kütledeki kompakt cisimlerin payına %95 düzeyinde üst sınır veriyor.'));
      height=156;
      bounds.forEach((v,i)=>{
        const y=15+49*i;
        g+=label(0,y,[t('Strict','Sıkı'), 'Cautun','Han & Gould'][i],ink,'start')+label(w,y,pct(v),blue,'end')+
         path(0,y+14,w,y+14,line,6)+path(0,y+14,w*v/max(...bounds),y+14,blue,6);
      });
      text('interpret',t('The three analyses make different assumptions about the origin of the lensing events. These limits apply to an entire population with one mass. They do not measure light from an individual black hole.',
        'Üç analiz merceklenme olaylarının kökeni için farklı varsayımlar kullanıyor. Sınırlar tek kütleli bir topluluğun tamamına ait. Burada tek bir kara delikten gelen ışık ölçülmüyor.'));
      source('https://arxiv.org/abs/2403.02386','Mróz et al. (2024)');
    }else{
      text('test',t('Beyond the OGLE table','OGLE tablosunun ötesinde'));
      text('obs',t('This mass lies outside the published range of 10⁻⁶–10⁴ M☉. I do not extend the curve. An angular test also needs a distance.',
        'Kütle, tablonun 10⁻⁶–10⁴ M☉ aralığının dışında. Eğriyi uzatmıyorum. Açısal bir sınama için uzaklığı da bilmek gerekir.'));
      text('interpret',t('Select Sgr A* for a shadow diameter derived from an image and a prediction from stellar orbits.',
        'Görüntüden çıkarılan gölge çapı ile yıldız yörüngelerinden gelen öngörüyü karşılaştırmak için Sgr A* seç.'));
      source('https://www.astrouw.edu.pl/ogle/ogle4/LMC_OPTICAL_DEPTH/limits.txt','OGLE');
    }
    $('obschart').style.display=g?'block':'none';
    display('obschart',w,height,g);
  }
  function quantum(){
    const S=+$('budget').value, runs=data.peak[S],w=width('trials');
    const mean=i=>runs.reduce((sum,r)=>sum+r[i],0)/runs.length;
    const top=1.1*max(...runs.flatMap(r=>r.slice(0,2)),data.bose);
    const y=v=>116-100*v/top,x=j=>47+j*(w-62)/23;
    let g=path(42,116,w-5,116)+label(38,120,0,gray,'end')+label(38,16,n(top,2),gray,'end');
    for(let i=0;i<24;i++){
      const [v,d]=runs[i];
      g+=path(x(i),y(v),x(i),y(d),'#426371')+mark(x(i)-1.5,y(v),3.7,gold)+mark(x(i)+1.5,y(d),3.7,blue);
      if([0,5,11,17,23].includes(i))g+=label(x(i),137,i+1);
    }
    g+=path(42,y(data.bose),w-5,y(data.bose),ink,1.15);
    display('trials',w,144,g);
    val('bose',data.bose,'',6);val('vqe',mean(0),'',6);val('direct',mean(1),'',6);
    text('diagnosis',t('Ideal eight-level VQE','Sekiz düzeyli ideal VQE')+' ≈ '+n(data.ideal,6)+'. '+
      t('Before the final readout the trained states give ','Son okumadan önce eğitilmiş durumların ortalaması ')+n(mean(2),6)+
      t('. The measured VQE mean is ','. Ölçülen VQE ortalaması Bose değerinin ')+n(mean(0)/data.bose)+
      t(' × Bose. Only vacuum appeared in ',' katı. Yalnızca vakum ölçülen VQE denemeleri ')+runs.filter(r=>!r[0]).length+'/24.');
  }
  // Factorized Ry–CX pairs. Sample the XX and YY parities and Z marginals
  // used by field_shots.pair_costs. Independent shots per basis and readout.
  function browserFit(S,seed){
    let state=seed>>>0;
    function random(){
      state=(state+0x6D2B79F5)>>>0;
      let a=Math.imul(state^(state>>>15),1|state);
      a^=a+Math.imul(a^(a>>>7),61|a);
      return ((a^(a>>>14))>>>0)/4294967296;
    }
    function sample(mu){
      const threshold=(1+mu)/2;
      let count=0;
      for(let j=0;j<S;j++)if(random()<threshold)count++;
      return 2*count/S-1;
    }
    const weights=[1,2,4],initial=weights.map(()=>pi*(random()-.5));
    const fit=weights.map((k,j)=>{
      const t=q**(k/2), z=(1-t*t)/(1+t*t),x=2*t/(1+t*t);
      const cost=a=>.75-(1+2*z*sample(cos(a))+x*(sample(sin(a))-sample(-sin(a))))/4;
      const a=initial[j],c0=cost(a),p=cost(a+pi/2),m=cost(a-pi/2);
      const A=c0-(p+m)/2,B=(p-m)/2;
      return a+(A||B?Math.atan2(-B,-A):0);
    });
    const read=theta=>weights.reduce((sum,k,j)=>sum+k*(1-sample(cos(theta[j])))/2,0);
    return [read(fit),read(weights.map(k=>2*Math.atan(q**(k/2))))];
  }
  function shell(row,backend){
    const rg=gm*m/c**2, scale=25*(h/(2*pi))**2/(9.1093837139e-31*rg**2*1.602176634e-19);
    $('wall').value=Math.round((row.x-2.2)/.2);
    val('x',row.x);
    text('size','L = '+n(4*rg/1000,6)+' km');
    for(const k of ['exact','ideal','median'])val(k,row[k]*scale,' eV',7);
    text('backend',backend+t(' · median',' · ortanca'));
    text('spread','32 × '+row.shots+t(' shots per setting. The central 80% of the energies span ',
      ' ölçüm, her ayar için. Enerjilerin ortadaki %80’i ')+n(row.p10*scale,6)+' – '+n(row.p90*scale,6)+t(' eV.',' eV aralığında.'));
    const sigma=at(21.2)?2.2:at(32.7)?.82:at(4297000)?13000:null;
    $('errors').hidden=!sigma;
    if(sigma){
      const a=(m/(m+sigma))**2-1,b=(m/(m-sigma))**2-1;
      const lo=row.p10/row.exact-1, hi=row.p90/row.exact-1;
      const span=max(abs(a),b,abs(lo),abs(hi))*1.07,w=width('errorplot');
      const X=v=>w/2+(w-10)*.5*v/span;
      const signed=v=>(v<0?'−':'+')+pct(abs(v));
      const interval=(l,r,y,color,name)=>label(0,y,name,gray,'start')+
        label(w,y,signed(l)+' / '+signed(r),color,'end')+
        path(5,y+16,w-5,y+16,line,3)+path(X(l),y+16,X(r),y+16,color,8);
      const chart=interval(a,b,15,gold,t('Mass','Kütle'))+interval(lo,hi,70,blue,t('Circuit','Devre'))+
        path(X(0),25,X(0),99,ink)+label(X(0),112,'0');
      display('errorplot',w,116,chart);
      text('range',t('Changing the mass by ±','Kütleyi ±')+n(sigma)+
        t(' M☉ shifts the prediction. Compare that range with the spread across repeated measurements below.',
          ' M☉ değiştirdiğimde öngörü kayıyor. Bu aralığı tekrarlar arasındaki saçılmayla karşılaştır.'));
    }
  }
  /*SOURCE_BANDS*/
  let last=null;
  function draw(massKg,row=null,backend=''){
    m=massKg/solar;
    root.hidden=!(m>=.999999999&&Number.isFinite(m));
    if(root.hidden)return;
    temperature=h*c**3/(16*pi*pi*gm*m*1.380649e-23);
    freq=data.w*c**3/(2*pi*gm*m);
    critical=(freq/hzUnit)**2;
    if(row)last=[row,backend];
    $('shell').hidden=!row;
    if(row)shell(row,backend);
    plasma();evidence();quantum();sourceBands.draw();
    $('link').href=(row?'../observatory/':document.getElementById('sk-source')?'lab/':'../lab/')+t('index.html','tr.html')+
      '?mass='+encodeURIComponent(String(massKg))+(row?'#stellar':'#observations');
    text('link',row?t('Open this mass in the observatory','Bu kütleyi gözlemevinde aç'):t('Compare with the four-qubit shell','Dört kübitli kabukla karşılaştır'));
    const next=new URL($('link').href);params(next.searchParams);$('link').href=next.href;
    for(const b of document.querySelectorAll(row?'#observations [data-star]':'[data-star]'))b.setAttribute('aria-pressed',String(at(+b.dataset.star)));
  }
  function redraw(){
    if(!root.hidden){sourceBands.plot();plasma();evidence();quantum();if(last)shell(...last);}
  }
  function params(p){
    sourceBands.params(p);
    for(const [key,value,defaultValue] of [['density',$('ne').value,voyager],['peakShots',$('budget').value,4096]]){
      if(abs(+value-defaultValue)<1e-10)p.delete(key);
      else p.set(key,value);
    }
    return p;
  }
  const u=new URLSearchParams(location.search);
  if(u.has('density')&&Number.isFinite(+u.get('density'))&&+u.get('density')>=-22&&+u.get('density')<=1)$('ne').value=u.get('density');
  if(Object.keys(data.peak).includes(u.get('peakShots')))$('budget').value=u.get('peakShots');
  function change(){
    const next=new URL($('link').href);params(next.searchParams);$('link').href=next.href;
    window.dispatchEvent(new Event('stellarsettings'));
  }
  $('ne').oninput=plasma;$('ne').onchange=change;
  $('dilute').onclick=()=>{$('ne').value=log10(critical)-1;plasma();change();};
  $('voyager').onclick=()=>{$('ne').value=voyager;plasma();change();};
  $('budget').onchange=()=>{$('local').hidden=true;quantum();change();};
  $('run').onclick=()=>{
    const seed=crypto.getRandomValues(new Uint32Array(1))[0],S=+$('budget').value;
    const [v,d]=browserFit(S,seed);
    $('local').hidden=false;
    text('local',t('Local Monte Carlo · seed ','Yerel Monte Carlo · tohum ')+seed+' · VQE '+n(v,6)+
      t(' · direct ',' · doğrudan ')+n(d,6)+t('. This trial is separate from the Aer archive.','. Bu deneme Aer arşivinden ayrı.'));
  };
  $('dl').onclick=()=>{
    const S=+$('budget').value;
    const rows=['trial,mass_solar,frequency_Hz,w,shots_per_setting,bose,ideal,vqe,direct,fitted_pre_readout'];
    data.peak[S].forEach((r,i)=>rows.push([i,m,freq,data.w,S,data.bose,data.ideal,...r].join(',')));
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([rows.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
    a.download='thermal-peak-'+S+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1200);
  };
  function reset(){
    sourceBands.reset();
    $('ne').value=voyager;$('budget').value='4096';$('local').hidden=true;
  }
  window.addEventListener('resize',redraw);
  window.Stellar={solar,draw,reset,params,browserFit,bands:data.bands};
})();
