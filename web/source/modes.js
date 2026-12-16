// SPDX-License-Identifier: AGPL-3.0-only
// Counterfactual Schwarzschild scales for measured masses. Never extrapolate the radio sky fit.
;(()=>{
 const $=id=>document.getElementById(id), tr=document.documentElement.lang==='tr', t=(a,b)=>tr?b:a;
 const put=(id,v)=>$(id).textContent=v, val=id=>Number($(id).value);
 const num=(x,n=5)=>Number(x.toPrecision(n)).toString().replace('.',tr?',':'.');
 const pc=3.0856775814913673e16, au=149597870700, c=299792458, h=6.62607015e-34, pi=Math.PI;
 const O=Observatory, solar=O.solar, w0=O.peakW, W=study.photons.find(([x])=>x===w0)[1];
 const presets={v404:[9,2390],sgr:[4297000,8277],demo:[10,1000],cygnus:[21.2,2220],gaia:[32.7,590],hundred:[100,1000],m87:[6.5e9,16.8e6]};
 const trigger=id=>$(id).dispatchEvent(new Event('input',{bubbles:true}));
 const mark=(x,y,label,color='#c8d7e2',anchor='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" fill="'+color+'">'+label+'</text>';
 const line=(x,y,u,v,col,dash='')=>'<path d="M'+x+' '+y+' L'+u+' '+v+'" stroke="'+col+'" fill="none" stroke-dasharray="'+dash+'"/>';
 const gold='#ffc283',aqua='#85e5d4';
 function axis(nu,fp){
  const el=$('mo-axis'),width=Math.max(el.clientWidth,210),left=18,right=width-18;
  const lo=Math.floor(Math.log10(Math.min(nu,fp||nu)))-1,hi=Math.ceil(Math.log10(Math.max(9180000,fp)))+1;
  const X=f=>left+(right-left)*(Math.log10(f)-lo)/(hi-lo);
  const a=X(250000),b=X(9180000);
  let g='<rect x="'+a+'" y="12" width="'+(b-a)+'" height="96" fill="#396481" opacity=".56"/>';
  g+=line(left,108,right,108,'#7791a3');
  for(let i=lo;i<=hi;i+=Math.max(1,Math.ceil(50*(hi-lo)/(right-left)))){
   const x=X(10**i);g+=line(x,108,x,113,'#7791a3')+mark(x,130,'1e'+i);
  }
  g+=mark(right,23,'RAE-2','#c0deff','end');
  for(const [f,title,color,y] of [[nu,'ν*',gold,46],[fp,'νp',aqua,82]]){
    if(f===0)continue;
    const x=X(f),end=x>width*.55;
    g+=line(x,y+3,x,108,color,'3 3')+'<circle cx="'+x+'" cy="'+y+'" r="4" fill="'+color+'"/>';
    g+=mark(x+(end?-8:8),y+4,title+' '+num(f,4)+' Hz',color,end?'end':'start');
  }
  el.setAttribute('viewBox','0 0 '+width+' 141');el.innerHTML=g;
 }
 function trials(nu){
  const w=val('mo-w'),shots=val('mo-s'),data=study.modes.filter(r=>r.w===w&&r.shots===shots);
  const a=data[0],mean=data.reduce((s,r)=>s+r.aer,0)/data.length;
  const freq=nu*w/w0;
  put('mo-mode',num(freq)+' Hz · Bose '+num(a.bose,7)+' · VQE '+num(a.vqe,7)+' · '+t('Aer mean ','Aer ort. ')+num(mean,7));
  const el=$('mo-trials'),width=Math.max(el.clientWidth,210),left=55,right=width-12;
  const upper=1.15*Math.max(a.bose,...data.map(r=>r.aer)),Y=v=>124-106*v/upper;
  let g=mark(4,12,'⟨n⟩')+line(left,124,right,124,'#648094')+mark(left-6,128,0,undefined,'end');
  const y=Y(a.bose);
  g+=line(left,y,right,y,aqua,'4 4')+mark(left-6,y+4,num(a.bose,2),aqua,'end');
  for(const r of data){
    const x=left+r.trial*(right-left)/31;
    const label=(r.trial+1)+' · '+num(r.aer,7);
    g+='<circle cx="'+x+'" cy="'+Y(r.aer)+'" r="'+(width<480?2.45:3.6)+'" fill="'+gold+'"><title>'+label+'</title></circle>';
    if(!r.trial||(r.trial+1)%8===0)g+=mark(x,146,r.trial+1);
  }
  el.setAttribute('viewBox','0 0 '+width+' 154');el.innerHTML=g;
  const zero=data.filter(r=>r.c0===shots).length;
  put('mo-count',t('Vacuum-only batches','Yalnız vakum çıkan denemeler')+' · '+zero+' / 32. '+t('Six qubits, Rotosolve, ','Altı kübit, Rotosolve, ')+shots+t(' shots in each batch.',' ölçüm/deneme.'));
  const q=Math.exp(-8*pi*w),p=Math.exp(shots*(Math.log1p(-q)-Math.log1p(-(q**8))));
  put('mo-pred',t('Expected vacuum-only batches out of 32','32 denemede yalnız vakum beklenen deneme sayısı')+' · '+num(32*p,4)+'. '+t('At fixed w the state is unchanged when you change the mass.','w sabitken kütleyi değiştirsen bile devre aynı durumu hazırlıyor.'));
  return {data,mean,freq};
 }
 const hzUnit=Math.sqrt(1e6*1.602176634e-19**2/(9.1093837139e-31*8.8541878188e-12))/(2*pi);
 function render(){
  const m=val('st-suns'), mass=m*solar, d=val('mo-d'), ne=10**val('st-ne');
  const inRange=m>=1&&m<=1e19;
  if(document.activeElement!==$('mo-m'))$('mo-m').value=inRange?Number(m.toPrecision(10)):'';
  if(document.activeElement!==$('mo-ne'))$('mo-ne').value=Number(ne.toPrecision(10));
  const near=(x,y)=>Math.abs(x/y-1)<1e-8;
  const preset=Object.keys(presets).find(key=>near(m,presets[key][0])&&near(d,presets[key][1]));
  for(const b of document.querySelectorAll('[data-mode-source]'))b.setAttribute('aria-pressed',String(b.dataset.modeSource===preset));
  const gm=m*1.3271244e20;
  const goodDistance=$('mo-d').validity.valid&&d>0&&d*pc>=200*gm/c**2;
  const valid=inRange&&goodDistance&&$('mo-ne').validity.valid;
  $('mo-body').hidden=!valid;
  if(!valid){
    put('mo-status',!inRange?t('Enter 1–10¹⁹ solar masses.','1–10¹⁹ Güneş kütlesi aralığında bir kütle seç.'):
     !goodDistance?t('Choose a distance of at least 100 Schwarzschild radii.','En az 100 Schwarzschild yarıçapı uzaklık seç.'):
     t('Use an electron density of 10⁻²²–10 cm⁻³.','Elektron yoğunluğunu 10⁻²²–10 cm⁻³ aralığında seç.'));
    return;
  }
  const {frequency:nu,temp}=O.peak(mass),fp=hzUnit*Math.sqrt(ne),nc=(nu/hzUnit)**2;
  const flux=2*h*nu*W/Math.expm1(8*pi*w0)/(4*pi*(d*pc)**2);
  put('mo-status',num(m,8)+' M☉ · '+num(d,8)+' pc · Rₛ = '+num(2*gm/c**2/1000)+' km');
  put('mo-temp',num(temp,6)+' K');put('mo-hz',num(nu,6)+' Hz');put('mo-flux',num(flux,5)+' W m⁻² Hz⁻¹');
  axis(nu,fp);
  put('mo-medium',t('The lowest RAE-2 point here is 250 kHz, ','En düşük RAE-2 noktası 250 kHz. Bu, tepe frekansının ')+num(250000/nu,4)+t(' times the peak frequency. ',' katı. ')+
   'nₑ,* = '+num(nc)+' cm⁻³. '+(nu>fp?t('The peak clears this local plasma cutoff. That alone cannot establish detectability.','Tepe yerel plazma kesiminin üstünde kalıyor. Bu tek başına gözlenebilirlik anlamına gelmiyor.'):
   t('The peak cannot propagate as a transverse wave through this model plasma. The displayed vacuum flux is an emission benchmark.','Tepe frekansında enine dalga bu model plazmada yayılamıyor. Gösterdiğim vakum akısı kuramsal bir referans.')));
  put('mo-bg',t('The 2.72548 K microwave background is ','2,72548 K sıcaklığındaki kozmik mikrodalga arka planı bu kara delikten ')+num(2.72548/temp,4)+t(' times hotter. This thermodynamic comparison does not give a measured background at the peak.',' kat sıcak. Bu termodinamik kıyasla tepe frekansındaki gökyüzü şiddetini belirleyemem.'));
  const angular=gm/(c*c*d*pc)*180/pi*3600e6;
  let message=t('For the orbit of a visible star try Gaia BH3. For an angular scale inferred from a radio image try M87*. The mass and distance here describe a hypothetical system.',
    'Görünür bir yıldızın yörüngesi için Gaia BH3’ü, radyo görüntüsünden çıkarılan açısal ölçek için M87*’ı dene. Buradaki kütle ve uzaklık varsayımsal bir sistemi tarif ediyor.');
  let geometry='θg = '+num(angular)+' μas · '+t('Schwarzschild shadow diameter','Schwarzschild gölge çapı')+' ≈ '+num(6*Math.sqrt(3)*angular)+' μas';
  if(preset==='gaia'){
   const star=.76,a=Math.cbrt(1.3271244e20*(m+star)*(4253.1*86400/(2*pi))**2);
   const mas=1000*a/au*m/(m+star)/d;
   geometry='Gaia BH3 · '+t('predicted orbit','hesaplanan yörünge')+' '+num(mas,5)+' mas · Gaia '+num(27.39)+' ± '+num(.49)+' mas';
   message=t('The luminous giant traces the orbit. Gaia measured its motion and the combined solution gives the angular semimajor axis shown here. I use the published mass of 32.70 ± 0.82 M☉ and a rounded distance. This uses some of the same observations as the mass estimate.',
   'Yörüngeyi görünür dev yıldız çiziyor. Gaia’nın birleşik çözümü yukarıdaki açısal yarı büyük ekseni veriyor. Hesapta yayımlanan 32,70 ± 0,82 M☉ kütleyi ve yuvarlatılmış uzaklığı kullandım. Kütle kestirimiyle bu kontrol aynı gözlemlerin bir kısmını paylaşıyor.');
  }else if(preset==='m87'){
   geometry='M87* · θg = '+num(angular,5)+' μas · EHT '+num(3.8)+' ± '+num(.4)+' μas';
   message=t('The 2019 EHT analysis inferred this scale by modelling the lensed emission. Its 42 ± 3 μas bright ring is a different observable. Both the adopted mass and the inferred angular scale draw on this analysis.',
   '2019 EHT analizi bu ölçeği merceklenen ışınımı modelleyerek çıkardı. 42 ± 3 μas çapındaki parlak halka ayrı bir gözlem. Burada kullandığım kütle ve açısal ölçek aynı analize dayanıyor.');
  }else if(preset==='sgr'||preset==='v404'){
   message=t('This vacuum estimate uses the distance to the named system. Its measured emission is at much higher frequencies. See the frequency comparison in 14b.', 'Vakum hesabında seçilen sistemin uzaklığını kullandım. Ölçülen ışınım çok daha yüksek frekanslarda. Frekans karşılaştırmasını 14b’de görebilirsin.');
  }else if(preset==='cygnus'){
   message=t('Radio astrometry and optical data yielded 21.2 ± 2.2 M☉ at 2.22 kpc. The observed binary involves accretion and spin. Here I use its mass in a Schwarzschild calculation.','Radyo astrometrisi ve optik veriler 2,22 kpc uzaklıkta 21,2 ± 2,2 M☉ veriyor. Gerçek çift sistemde madde birikimi ve dönme var. Burada kütleyi Schwarzschild hesabında kullanıyorum.');
  }
  put('mo-geometry',geometry);put('mo-context',message);
  const bounds=O.limits(Math.abs(m/1e4-1)<1e-10?1e4*solar:mass);
  put('mo-lensing',!bounds?t('Outside the OGLE mass table. I do not extrapolate.','Kütle OGLE tablosunun dışında. Sınırı dışarıya uzatmıyorum.'):
   t('OGLE · 95% upper limits on the fraction of dark matter in compact objects of this one mass. ','OGLE · Karanlık maddenin bu tek kütledeki kompakt cisimlerden oluşabilecek payına %95 üst sınırlar. ')+
   bounds.map((b,i)=>[t('Strict','Sıkı'), 'Cautun','Han–Gould'][i]+' '+(b<1?(tr?'%':'')+num(100*b,5)+(tr?'':'%'):t('unconstrained','kısıt yok'))).join(' · '));
  const {data,freq}=trials(nu);
  $('mo-csv').onclick=()=>{
   const keys=Object.keys(data[0]);
   const rows=['M_solar,d_pc,ne_cm3,temp_K,peak_Hz,peak_vacuum_W_m2_Hz,plasma_Hz,mode_Hz,'+keys.join(','),
    ...data.map(r=>[m,d,ne,temp,nu,flux,fp,freq,...keys.map(k=>r[k])].join(','))];
   const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([rows.join('\n')+'\n'],{type:'text/csv'}));
   a.download='mode-readout.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  };
 }
 function setMass(m){$('st-suns').value=m;trigger('st-suns')}
 for(const b of document.querySelectorAll('[data-mode-source]'))b.onclick=()=>{
   const [m,d]=presets[b.dataset.modeSource];$('mo-d').value=d;setMass(m);
 };
 $('mo-m').oninput=e=>setMass(e.target.value);
 $('mo-ne').oninput=e=>{
  if(e.target.validity.valid){
    $('st-ne').value=Math.log10(+e.target.value);
    trigger('st-ne');$('st-ne').dispatchEvent(new Event('change',{bubbles:true}));
  }else render();
 };
 $('mo-ne').onblur=render;
 for(const id of ['mo-d','st-ne','mo-w','mo-s'])$(id).addEventListener('input',render);
 for(const type of ['stellarsettings','labmass','resize'])window.addEventListener(type,render);
 render();
})();
