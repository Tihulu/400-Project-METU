// SPDX-License-Identifier: AGPL-3.0-only
;(() => {
  'use strict';
  const root=document.getElementById('particle-lab');
  const $=key=>document.getElementById('pt-'+key);
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const C=299792458, G=6.67430e-11, solar=1.3271244e20/G;
  // Same CODATA masses and nominal solar GM as further/particle.py.
  const masses={stellar:10*solar,galactic:4e6*solar,primordial:2e12};
  const rest={electron:510998.95069,proton:938272089.43,neutron:939565421.94,
              muon:105658375.5,photon:0};
  const limits=[1e-8,1e10];  // plotted gap g = (R-Rs)/Rs
  const label={ratio:'R/Rₛ',radius:'R (m)',gap:'R − Rₛ (m)',proper:'D (m)'};
  const span=(n,k=6)=>Number(n.toPrecision(k)).toString().replace('.',tr?',':'.');
  const inputValue=n=>String(Number(n.toPrecision(14))).replace('.',tr?',':'.');
  const number=(n,k=6)=>{
    if (!n) return '0';
    if (Math.abs(n)<.001 || Math.abs(n)>=1e8) {
      const [m,e]=n.toExponential(k-1).split('e');
      return span(+m,k)+' × 10'+String(+e).split('').map(v=>v==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[v]).join('');
    }
    return span(n,k);
  };
  const quantity=(n,unit,k=6)=>number(n,k)+' '+unit;
  const h=g=>Math.sqrt(g*(1+g))+Math.asinh(Math.sqrt(g));
  function gapFrom(unit,value,rs) {
    if(unit==='ratio')return value-1;
    if(unit==='radius')return (value-rs)/rs;
    if(unit==='gap')return value/rs;
    const goal=value/rs;
    if(goal<h(limits[0])*(1-1e-10)||goal>h(limits[1])*(1+1e-10))return NaN;
    // D/Rs is monotone. Log bisection also resolves tiny exterior gaps.
    let [lo,hi]=limits;
    for(let i=0;i<60;i++){
      const mid=Math.sqrt(lo*hi);
      if(h(mid)>goal)hi=mid;else lo=mid;
    }
    return (lo+hi)/2;
  }
  function geometry(kg,g) {
    const rs=2*G*kg/(C*C), x=1+g;
    return {kg,rs,x,g,ratio:x,radius:rs*x,gap:rs*g,proper:rs*h(g),alpha:Math.sqrt(g/x)};
  }
  function state(params,g) {
    const {mode,kg,m,p,b,ray}=params;
    const d=geometry(kg,g), {radius,alpha,x}=d;
    let pr=p, pt=b;
    if(mode==='canonical') {
      pr=p*alpha;
      pt=b/radius;
    } else if(mode==='fall') {
      pr=m ? -m/Math.sqrt(g) : -ray/alpha;
      pt=0;
    }
    const momentum=Math.hypot(pr,pt);
    const local=Math.hypot(m,momentum);
    const K=momentum*(momentum/(m+local));
    const H=mode==='fall'?(m||ray):local*alpha;
    return {...d,pr,pt,m,pR:pr/alpha,L:pt*radius,local,H,K,
      delta:mode==='fall'?H-m:alpha*K - m/(x*(1+alpha)),
      effective:alpha*Math.hypot(m,pt),v:pr/local,vt:pt/local,dRdt:C*alpha*alpha*(pr/local)};
  }
  let gap=1, previous=null, current=null, dataset=[], axes;
  const massValue=()=>masses[$('mass').value]??read('kg',1,1e45);
  const restValue=()=>rest[$('particle').value]??read('m0',0,1e32);
  function read(key,min=-1e75,max=1e75) {
    const text=$(key).value.trim().replace(',','.');
    if(Math.abs(+text)<1e-100 && /[1-9]/.test(text.split(/[eE]/)[0])) {
      fail(key,t('Use zero or a magnitude of at least 10⁻¹⁰⁰.',
        'Sıfır ya da mutlak değeri en az 10⁻¹⁰⁰ olan bir sayı gir.'));
    }
    if(!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/.test(text)
        || !Number.isFinite(+text)||+text<min||+text>max) {
      fail(key,t('Enter a number from ','Şu aralıkta bir sayı gir · ')+number(min)+' … '+number(max));
    }
    return +text;
  }
  function fail(key,msg) {
    $(key).setAttribute('aria-invalid','true');
    $(key).setAttribute('aria-describedby','pt-error');
    throw new RangeError(msg);
  }
  function message(msg) {
    $('error').textContent=msg;
    $('error').hidden=!msg;
    $('result').hidden=$('readings').hidden=$('transfer').disabled=$('csv').disabled=!!msg;
    $('invalid').hidden=!msg;
    $('caution').hidden=true;
  }
  function markPreset(active) {
    for(const name of ['rest','drop','orbit'])$(name).setAttribute('aria-pressed',String(name===active));
  }
  function circular(d) {
    return !d.pr && d.pt && (d.m?Math.abs((2*d.x-3)*(d.pt/d.m)**2-1)<1e-9:Math.abs(d.x-1.5)<1e-9);
  }
  // Use one display unit for the entire calculation. The state and CSV stay in eV.
  // A fixed reference scale avoids unit changes as the radius slider moves.
  const scales={eV:1,keV:1e3,MeV:1e6,GeV:1e9};
  function equation(params,d) {
    const ref=d.m || (params.mode==='fall'?params.ray:params.mode==='local'?Math.hypot(params.p,params.b):0) || 1;
    const auto=Object.keys(scales).filter(key=>ref>=scales[key]).pop()||'eV';
    const unit=$('scale').value==='auto'?auto:$('scale').value;
    const f=(energy,k=8)=>number(energy/scales[unit],k).replace(/^-/, '−');
    const energy=v=>f(v)+' '+unit;
    const alpha=number(d.alpha,d.alpha>.9999?12:8);
    const x=span(d.x,d.g<.01?13:11);
    const law=params.mode==='fall'?(d.m?'fall':'ray'):
      params.mode==='local'&&!d.pr&&!d.pt?'rest':params.mode;
    for (const el of root.querySelectorAll('[data-pt-law]')) el.hidden=el.dataset.ptLaw!==law;
    $('species').textContent=$('particle').selectedOptions[0].textContent;
    $('loc').textContent=energy(d.local);
    $('H').textContent=energy(d.H);
    // Round for display only. All three rows use the same unrounded state as the plot.
    function substitute(id,terms,value) {
      const end=document.createElement('span');
      end.textContent='≈ '+value;
      $(id).replaceChildren();
      if(terms) {
        const expr=document.createElement('span');
        expr.textContent='≈ '+terms;
        $(id).append(expr);
      }
      $(id).append(end);
    }
    substitute('shift','√(1 − 1/'+x+')',alpha);
    $('alpha-note').textContent='Rₛ = 2GM/c² ≈ '+quantity(d.rs,'m',8)+'   ·   R = '+x+' Rₛ. '+
      t('A clock held here ticks '+alpha+' seconds per second at infinity.',
        'Sonsuzda bir saniye geçerken burada sabit duran saat '+alpha+' saniye ilerler.');
    $('momentum-map').hidden=law!=='canonical';
    $('rest-map').hidden=law!=='rest';
    let terms='', note='';
    if(law==='rest'){
      note=t('Both momentum components vanish. A stationary observer measures only the rest energy.',
        'İki momentum bileşeni de sıfır. Burada sabit duran gözlemci yalnızca durgunluk enerjisini ölçer.');
    }else if(law==='fall'||law==='ray'){
      terms=energy(d.H)+' / '+alpha;
      note=law==='fall'?t('Released from rest at infinity, the particle keeps H∞ = mc². Its local energy grows as α decreases.',
        'Parçacık sonsuzda durgun hâlden bırakıldı. H∞ = mc² sabit kalırken α küçüldükçe yerel enerji artar.'):
        t('The photon has zero rest mass. Dividing its energy at infinity by α gives the blueshift measured here.',
        'Fotonun durgunluk kütlesi sıfır. Sonsuzdaki enerjisini α’ya bölünce burada ölçülen maviye kaymış enerjiyi buluruz.');
    }else{
      // The three squared terms are energies, all in the selected display unit.
      const square=v=>v===0?'0':(v<0||f(v).includes('×')?'('+f(v)+')':f(v))+'²';
      terms='√('+[d.m,d.pr,d.pt].map(square).join(' + ')+') '+unit;
      note=t('The terms under the root are the squares of the rest energy, radial momentum times c and transverse momentum times c, in that order.',
        'Kökün içinde sırayla durgunluk enerjisinin, c ile çarpılan yerel radyal momentumun ve c ile çarpılan yerel teğetsel momentumun kareleri var.');
    }
    substitute('local-terms',terms,energy(d.local));
    $('local-note').textContent=note;
    substitute('h-terms',alpha+' × '+energy(d.local),energy(d.H));
    $('h-note').textContent=law==='fall'||law==='ray'?
      t('The factors α and 1/α cancel. Move the radius slider and watch the energy at infinity stay constant.',
        'α ve 1/α çarpanları birbirini götürür. Yarıçapı değiştirirken sonsuzdaki enerjinin sabit kaldığını görebilirsin.'):
      t('Multiplying by α converts the local energy to the energy defined by the clock at infinity.',
        'Yerel enerjiyi α ile çarpınca sonsuzdaki saate göre tanımlanan enerjiyi buluruz.');
  }
  function controls(mode,m) {
    $('kg-wrap').hidden=$('mass').value!=='custom';
    $('m0-wrap').hidden=$('particle').value!=='custom';
    $('momenta').hidden=mode==='fall';
    $('ray-wrap').hidden=mode!=='fall'||m!==0;
    $('rest').disabled=m===0;
    $('rname').textContent=label[$('unit').value];
    $('pname').textContent=(mode==='canonical'?t('Canonical','Kanonik')+' p_R':t('Local radial','Yerel radyal'))+' · eV/c';
    $('tname').textContent=mode==='canonical'?t('Angular momentum','Açısal momentum')+' L · eV m/c':
      t('Local transverse','Yerel teğetsel')+' · eV/c';
  }
  function describe(params,d) {
    if(params.mode==='fall') {
      return d.m?t('Drop from rest at infinity. The local energy rises inward while H∞ stays at mc².',
        'Sonsuzda durgun halden düşüş. Ufka yaklaşırken yerel enerji artıyor, H∞ ise mc² değerinde kalıyor.'):
        t('A radial photon falls inward. Local observers measure a blueshift as H∞ stays fixed.',
        'Radyal foton içeri ilerliyor. H∞ sabit kalırken yerel gözlemciler maviye kayma ölçüyor.');
    }
    if(params.mode==='canonical'){
      if(!d.pr && d.pt){
        const orbit=circular(d);
        if(orbit) return t('Circular orbit at the marked radius. ','İşaretli yarıçapta dairesel yörünge. ')+
          (d.x>3?t('Stable minimum of H∞ at fixed L.','Sabit L için H∞ kararlı bir minimumda.'):
            d.x===3?t('Marginally stable orbit.','Kararlılık sınırındaki yörünge.'):
            t('Unstable maximum of H∞ at fixed L.','Sabit L için H∞ kararsız bir maksimumda.'));
        return t('At zero radial momentum, H∞ traces the effective potential for this L.',
          'Radyal momentum sıfırken H∞ eğrisi bu L değerindeki etkin potansiyeli verir.');
      }
      return t('I vary R at fixed canonical momenta. This samples a slice of phase space. A negative p_R points inward.',
        'Kanonik momentumları sabit tutup R’yi değiştiriyorum. Bu, faz uzayının bir kesiti. Negatif p_R içeri yönelir.');
    }
    return t('Each point is a separate preparation with the same local momenta. Negative radial momentum points inward.',
      'Her noktada aynı yerel momentumlarla ayrı bir durum hazırlıyorum. Negatif radyal momentum içeri yönelir.');
  }
  function update(position=false) {
    message('');
    root.querySelectorAll('[aria-invalid]').forEach(el=>{
      el.removeAttribute('aria-invalid');
      el.removeAttribute('aria-describedby');
    });
    $('r').setAttribute('aria-describedby','pt-help');
    const mode=$('mode').value;
    controls(mode,rest[$('particle').value]);
    try {
      const kg=massValue(), m=restValue(), rs=2*G*kg/(C*C);
      controls(mode,m);
      if(position){
        const g=gapFrom($('unit').value,read('r'),rs);
        if(!Number.isFinite(g)||g<limits[0]*(1-1e-7)||g>limits[1]*(1+1e-7)) {
          fail('r',t('Use an exterior position with 10⁻⁸ ≤ (R − Rₛ)/Rₛ ≤ 10¹⁰.',
                     'Ufkun dışında 10⁻⁸ ≤ (R − Rₛ)/Rₛ ≤ 10¹⁰ aralığında bir konum seç.'));
        }
        gap=Math.max(limits[0],Math.min(limits[1],g));
      }else{
        $('r').value=inputValue(geometry(kg,gap)[$('unit').value]);
      }
      const p=mode==='fall'?0:read('p');
      const b=mode==='fall'?0:read('t');
      const ray=mode==='fall'&&!m?read('ray',1e-40,1e32):1;
      if(!m&&!p&&!b&&mode!=='fall')fail('p',
        t('A massless particle needs nonzero momentum. Enter a component or try radial infall.',
          'Kütlesiz parçacığın momentumu sıfır olamaz. Bir bileşen gir ya da radyal düşüşü dene.'));
      const params={mode,kg,m,p,b,ray};
      const d=state(params,gap);
      previous=d;
      current=params;
      markPreset(mode==='fall'?'drop':mode==='local'&&!p&&!b?'rest':
        mode==='canonical'&&circular(d)?'orbit':'');
      for(const b of root.querySelectorAll('[data-pt-x]'))
        b.setAttribute('aria-pressed',String(Math.abs(d.x-Number(b.dataset.ptX))<1e-9));
      equation(params,d);
      $('distance-now').textContent='R = '+(d.radius>1e3?quantity(d.radius/1e3,'km'):quantity(d.radius,'m'));
      $('x').textContent=number(d.x,gap<1e-4?12:7);
      $('slider').value=Math.log10(gap);
      $('slider').setAttribute('aria-valuetext',$('x').textContent);
      $('slider').style.setProperty('--progress',100*(Math.log10(gap)+8)/18+'%');
      $('rule').textContent=describe(params,d);
      const fields=[
        [t('Horizon','Ufuk')+' · Rₛ',quantity(d.rs,'m')],
        [t('Areal radius','Alansal yarıçap')+' · R',quantity(d.radius,'m')],
        ['R − Rₛ',quantity(d.gap,'m')],
        [t('Proper distance','Öz uzaklık')+' · D',quantity(d.proper,'m')],
        [t('Clock rate','Saat hızı')+' · α',number(d.alpha,11)],
        [t('Rest energy','Durgunluk enerjisi'),quantity(m,'eV',8)],
        [t('Local kinetic energy','Yerel kinetik enerji'),quantity(d.K,'eV')],
        ['H∞ − mc²',quantity(d.delta,'eV')],
        [t('Local radial','Yerel radyal'),quantity(d.pr,'eV/c')],
        [t('Local transverse','Yerel teğetsel'),quantity(d.pt,'eV/c')],
        [t('Canonical','Kanonik')+' p_R',quantity(d.pR,'eV/c')],
        [t('Angular momentum','Açısal momentum')+' L',quantity(d.L,'eV m/c')]
      ];
      $('readings').innerHTML=fields.map(([key,value])=>'<div><dt>'+key+'</dt><dd>'+value+'</dd></div>').join('');
      if(d.H*1.602176634e-19 > 1e-6 * kg*C*C) {
        $('caution').hidden=false;
        $('caution').textContent=t('Check the test-particle approximation. Its energy may appreciably affect the geometry.',
          'Deneme parçacığı yaklaşımını kontrol et. Bu enerji geometriyi etkileyebilir.');
      }
      draw();
      window.dispatchEvent(new CustomEvent('particlestate',{detail:{...d}}));
    } catch (e) {
      if (!(e instanceof RangeError)) throw e;
      current=null;
      markPreset('');
      $('rule').textContent='';
      window.dispatchEvent(new CustomEvent('particlestate',{detail:null}));
      message(e.message);
    }
  }

  function draw() {
    if(!current)return;
    const d=previous, plot=$('plot'), axis=$('axis');
    const W=Math.max(254,Math.floor(plot.clientWidth)), small=W<440;
    const amber='#ffc38b', mint='#93e5d4', grey='#9cafc1';
    const text=(x,y,s,anchor='middle',fill=grey,size=12)=>
      '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" fill="'+fill+'" font-size="'+size+'">'+s+'</text>';
    const line=(x,y,u,v,c='#243748',attr='')=>
      '<line x1="'+x+'" x2="'+u+'" y1="'+y+'" y2="'+v+'" stroke="'+c+'" '+attr+'/>';
    const dot=(x,y,r,c,attr='')=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'" '+attr+'/>';
    const a=small?46:65, y=57, end=W-18, start=2*a-10, point=start+d.alpha*(end-start);
    const dash='stroke-dasharray="3 4"';
    axis.setAttribute('viewBox','0 0 '+W+' 112');
    let diagram='<defs><radialGradient id="pt-glow">'+
      '<stop offset=".52" stop-color="#ffab61" stop-opacity=".85"/>'+
      '<stop offset=".61" stop-color="#ff974b" stop-opacity=".22"/>'+
      '<stop offset="1" stop-color="#ff974b" stop-opacity="0"/></radialGradient></defs>';
    diagram+=dot(a,y,1.87*(a-10),'url(#pt-glow)');
    diagram+='<g transform="rotate(-16 '+a+' '+y+')">';
    for(const scale of [1.12,1.35,1.55,1.77])diagram+='<ellipse cx="'+a+'" cy="'+y+
      '" rx="'+(a-10)*scale+'" ry="'+(a-10)*scale*.29+'" stroke="#ffc38b" opacity="'+
      (2-scale)*.7+'" fill="none"/>';
    diagram+='</g>'+dot(a,y,a-10,'#05080d','stroke="#ffca95" stroke-width="1.5"')+
      text(a,y+4,'Rₛ','middle',amber,15);
    diagram+=line(start,y,end,y,'#486172')+line(start,y,point,y,mint);
    for(let i=1;i<20;i++) {
      const px=start+i/20*(end-start);
      diagram+=line(px,y+3,px,y-3,i%5?'#476272':'#9dafc2');
    }
    const particle=$('particle').selectedOptions[0].textContent;
    const txtX=Math.max(start+15,Math.min(W-50,point));
    diagram+=line(point,33,point,y+17,mint,dash)+dot(point,y,12,'#93e5d422')+
      dot(point,y,5,mint,'stroke="#eafffb"')+text(txtX,23,particle,'middle',mint,13)+
      text(Math.min(W-65,point),93,'α = '+span(d.alpha,d.alpha>.9999?11:4),'middle',mint)+text(end,y+24,'∞','middle',grey,17);
    axis.innerHTML=diagram;

    // Sample the exact same radius grid for the plot and CSV export.
    const log=Math.log10(gap), lo=Math.min(-2,Math.floor(log)), hi=Math.max(2,Math.ceil(log));
    dataset=Array.from({length:161},(_,i)=>10**(lo+(hi-lo)*i/160))
      .filter(g=>Math.abs(g/gap-1)>1e-13).map(g=>state(current,g));
    dataset.push(d);
    dataset.sort((u,v)=>u.g-v.g);
    const max=Math.max(...dataset.map(s=>s.local));
    const exponent=Math.floor(Math.log10(max)/3)*3;
    const scale=10**exponent;
    const units={'-9':'neV','-6':'µeV','-3':'meV',0:'eV',3:'keV',6:'MeV',9:'GeV',12:'TeV'};
    const unit=units[exponent]??number(scale)+' eV';
    const top=14, height=small?201:235, base=height-45, left=small?45:55, right=W-14;
    const X=v=>left+(right-left)*(Math.log10(v)-lo)/(hi-lo);
    const Y=v=>base-(base-top)*v/max;
    axes={W,lo,hi,left,right};
    $('caption').textContent=t('Energy','Enerji')+' · '+unit;
    plot.setAttribute('viewBox','0 0 '+W+' '+height);
    plot.setAttribute('aria-valuemin','-8');
    plot.setAttribute('aria-valuemax','10');
    plot.setAttribute('aria-valuenow',String(log));
    plot.setAttribute('aria-valuetext','R/Rₛ = '+$('x').textContent);
    let chart='';
    for(let i=0;i<5;i++){
      const v=i*max/4;
      chart+=line(left,Y(v),right,Y(v))+text(left-8,Y(v)+4,span(v/scale,3),'end',grey,11);
    }
    const step=Math.ceil((hi-lo)/(small?4:8));
    for(let i=lo;i<=hi;i+=step) {
      const x=X(10**i);
      chart+=line(x,top,x,base,'#243748',dash)+text(x,base+17,i,'middle',grey,11);
    }
    chart+=text((left+right)/2,height-4,'log₁₀ [(R − Rₛ) / Rₛ]');
    for(const [key,color] of [['local',mint],['H',amber]]) {
      const curve=dataset.map(s=>X(s.g).toFixed(2)+' '+Y(s[key]).toFixed(2)).join(' L');
      chart+='<path d="M'+curve+'" stroke="'+color+'" stroke-width="2.25" fill="none"/>';
    }
    chart+=line(X(gap),top,X(gap),base,'#c7dae7',dash);
    for(const [key,color] of [['local',mint],['H',amber]]) {
      chart+=dot(X(gap),Y(d[key]),4,color,'stroke="#071018" stroke-width="1.4"');
    }
    plot.innerHTML=chart;
  }
  $('plot').addEventListener('click',e=>{
    if(!current)return;
    const {W,lo,hi,left,right}=axes;
    const rect=$('plot').getBoundingClientRect();
    const x=(e.clientX-rect.left)*W/rect.width;
    gap=10**(lo+(hi-lo)*Math.min(1,Math.max(0,(x-left)/(right-left))));
    update();
  });
  $('plot').addEventListener('keydown',e=>{
    const log=Math.log10(gap), step=e.shiftKey ? .25 : .02;
    const v={ArrowRight:log+step,ArrowUp:log+step,ArrowLeft:log-step,ArrowDown:log-step,Home:-8,End:10}[e.key];
    if(v===undefined)return;
    e.preventDefault();
    gap=10**Math.max(-8,Math.min(10,v));
    update();
  });
  for(const button of root.querySelectorAll('[data-pt-x]'))button.onclick=()=>{
    gap=Number(button.dataset.ptX)-1;
    update();
  };
  $('slider').oninput=()=>{gap=10**+$('slider').value;update();};
  $('scale').onchange=()=>{if(current)equation(current,previous);};
  $('r').oninput=()=>update(true);
  for(const key of ['unit','mass'])$(key).onchange=()=>update();
  for(const key of ['kg','m0','p','t','ray'])$(key).oninput=()=>update($('r').hasAttribute('aria-invalid'));
  $('particle').onchange=()=>{
    if($('particle').value==='photon' && +$('p').value===0 && +$('t').value===0)$('p').value='-1';
    update();
  };
  $('mode').onchange=()=>{
    if(current&&$('mode').value!=='fall'){
      const canonical=$('mode').value==='canonical';
      $('p').value=inputValue(canonical?previous.pR:previous.pr);
      $('t').value=inputValue(canonical?previous.L:previous.pt);
    }
    update();
  };
  $('rest').onclick=()=>{
    $('mode').value='local';
    $('p').value=$('t').value='0';
    update();
  };
  $('drop').onclick=()=>{$('mode').value='fall';update();};
  $('orbit').onclick=()=>{
    let kg,m;
    try{kg=massValue();m=restValue();}catch(e){update();return;}
    // For a massive circular orbit, L/(mcR) = 1/sqrt(2R/Rs - 3).
    // For light fix the local energy to 1 eV at the photon sphere.
    gap=m?3:.5;
    const d=geometry(kg,gap);
    $('mode').value='canonical';
    $('p').value='0';
    $('t').value=inputValue(d.radius*(m?m/Math.sqrt(2*d.x-3):1));
    update();
  };
  $('reset').onclick=()=>{
    const initial={particle:'electron',mass:'stellar',mode:'local',p:'0',t:'0',kg:'2e12',
                   unit:'ratio',m0:'1e6',ray:'1',scale:'auto'};
    for(const [key,value] of Object.entries(initial))$(key).value=value;
    for(const item of $('equation').querySelectorAll('details'))item.open=false;
    gap=1;
    update();
  };
  $('transfer').onclick=()=>{
    if(!current)return;
    window.dispatchEvent(new CustomEvent('particlemass',{detail:{kg:previous.kg}}));
    location.hash='sky-lab';
  };
  $('csv').onclick=()=>{
    if(!current)return;
    const rows=['particle,mode,selected,mass_kg,x,rs_m,radius_m,height_m,proper_m,lapse,rest_eV,p_radial,p_transverse,p_R,L,local_eV,kinetic_eV,H_eV,H_minus_rest_eV,Veff_eV,v_radial_c,v_transverse_c,dRdt_m_s'];
    for(const s of dataset)rows.push([$('particle').value,current.mode,+(s===previous),s.kg,s.x,s.rs,
      s.radius,s.gap,s.proper,s.alpha,s.m,s.pr,s.pt,s.pR,s.L,s.local,s.K,s.H,s.delta,s.effective,s.v,s.vt,s.dRdt].join(','));
    const link=document.createElement('a');
    link.href=URL.createObjectURL(new Blob([rows.join('\r\n')+'\r\n'],{type:'text/csv;charset=utf-8'}));
    link.download='schwarzschild-'+$('particle').value+'-'+current.mode+'.csv';
    link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),1000);
  };
  const panel=root.querySelector('.pt-panel');
  panel.hidden=false;
  try {
    const species=new URLSearchParams(location.search).get('ptParticle');
    if(Object.hasOwn(rest,species)) {
      $('particle').value=species;
      if(!rest[species])$('p').value='-1';
    }
    update();
    $('fallback').hidden=true;
  } catch(error) {
    panel.hidden=true;
    console.error('Particle calculator',error);
  }
  if ('ResizeObserver' in window) new ResizeObserver(()=>draw()).observe(root);
  else window.addEventListener('resize',draw);
})();
