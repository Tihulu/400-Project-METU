// SPDX-License-Identifier: AGPL-3.0-only
;(() => {
  'use strict';
  const $=name=>document.getElementById('qp-'+name);
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const fmt=(v,n=6)=>v.toLocaleString(tr?'tr-TR':'en-US',{useGrouping:false,maximumSignificantDigits:n,
    notation:Math.abs(v)>=1e8||(v!==0&&Math.abs(v)<.001)?'scientific':'standard'}).replace('E','e');
  const pi=Math.PI, hc=6.62607015e-34*299792458/1.602176634e-19;
  const mode=i=>i<8?i:i-16;
  const indices=Array.from({length:16},(_,i)=>i);
  const bits=i=>i.toString(2).padStart(4,'0');
  // Simulate the gates of F-dagger in little-endian qubit order.
  function spectrum(k0){
    const env=indices.map(j=>Math.exp(-((j-7.5)**2)/16));
    const norm=Math.hypot(...env);
    const pos=env.map((a,j)=>[a*Math.cos(2*pi*k0*j/16)/norm,a*Math.sin(2*pi*k0*j/16)/norm]);
    const v=pos.map((_,j)=>pos[parseInt(bits(j).split('').reverse().join(''),2)].slice());
    for(let q=0;q<4;q++){
      const mask=1<<q;
      for(let lower=0;lower<q;lower++){
        const angle=-pi/2**(q-lower), c=Math.cos(angle),s=Math.sin(angle);
        for(const i of indices)if((i&mask)&&(i&(1<<lower))){
          const [a,b]=v[i];
          v[i]=[c*a-s*b,s*a+c*b];
        }
      }
      for(const i of indices)if(!(i&mask)){
        const [a,b]=v[i],[c,d]=v[i+mask];
        v[i]=[(a+c)*Math.SQRT1_2,(b+d)*Math.SQRT1_2];
        v[i+mask]=[(a-c)*Math.SQRT1_2,(b-d)*Math.SQRT1_2];
      }
    }
    const prob=v.map(([a,b])=>a*a+b*b);
    const direct=indices.map(k=>{
      let re=0,im=0;
      pos.forEach(([a,b],j)=>{
        const u=2*pi*j*k/16;
        re+=a*Math.cos(u)+b*Math.sin(u);
        im+=b*Math.cos(u)-a*Math.sin(u);
      });
      return (re*re+im*im)/16;
    });
    if(prob.some((p,i)=>Math.abs(p-direct[i])>1e-12))throw new Error('Inverse QFT reference mismatch');
    return {prob,direct};
  }
  function diagram(){
    let svg='';
    for(let i=0;i<4;i++){
      const y=19+i*35;
      svg+='<text x="0" y="'+(y+4)+'">q'+i+'</text><text x="23" y="'+(y+4)+'">|0⟩</text>'+
       '<path d="M47 '+y+'H321" stroke="#71839a"/><rect x="260" y="'+(y-12)+'" width="36" height="24" rx="4" fill="#273446" stroke="#b3bfce"/>'+
       '<text x="278" y="'+(y+4)+'" text-anchor="middle">Z</text>';
    }
    for(const [x,a,b,color] of [[60,'ψ(x)','16 × 1','#93e5d4'],[157,'QFT†','4 q','#ffbf7e']]){
      svg+='<rect x="'+x+'" y="5" width="80" height="134" rx="8" fill="#101c29" stroke="'+color+'"/>'+
        '<text x="'+(x+40)+'" y="69" fill="'+color+'" text-anchor="middle" font-size="17">'+a+'</text>'+
        '<text x="'+(x+40)+'" y="90" text-anchor="middle">'+b+'</text>';
    }
    $('circuit').innerHTML=svg;
  }
  let state=null, settings=null, imported=null, selected=14, last=null;
  function showMode(){
    const {counts,values,prob}=last, i=selected;
    for(const b of $('counts').children)b.setAttribute('aria-pressed',String(+b.dataset.i===i));
    $('mode').textContent=bits(i)+' → k = '+mode(i)+' · '+counts[i]+' / '+settings.shots+
      ' · P = '+fmt(prob[i],4)+' · '+fmt(values[i],8)+' eV';
  }
  function bars(){
    const {counts,prob}=last;
    const max=Math.max(...counts,...prob.map(p=>p*settings.shots),1);
    for(let k=-8;k<8;k++){
      const i=(k+16)%16, b=$('counts').children[k+8];
      b.firstElementChild.style.height=100*counts[i]/max+'%';
      b.lastElementChild.style.bottom=100*prob[i]*settings.shots/max+'%';
      b.title=bits(i)+' · k = '+k+' · '+counts[i]+' / '+settings.shots;
      b.setAttribute('aria-label',b.title);
    }
    showMode();
  }
  function warn(msg) {
    $('visible').hidden=!!msg;
    $('warning').hidden=!msg;
    $('warning').textContent=msg;
    if(msg)settings=null;
  }
  function render(){
    $('wait').hidden=!!state;
    $('active').hidden=!state;
    if(!state){settings=null;return;}
    const {kg,x,m,pr,pt,alpha,radius,rs,proper}=state;
    const box=+$('box').value,k0=+$('k').value,shots=+$('shots').value,seed=+$('seed').value;
    $('context').textContent=document.getElementById('pt-particle').selectedOptions[0].textContent+
      '   ·   R/Rₛ = '+fmt(x,10)+'   ·   α = '+fmt(alpha)+'   ·   pᵣ = '+fmt(pr)+' eV/c   ·   p⊥ = '+fmt(pt)+' eV/c';
    if(!$('seed').validity.valid||!$('box').validity.valid)
      return warn(t('Use a positive length from 10⁻²⁰ to 10²⁰ pm and an integer seed from 0 to 2147483647.',
        '10⁻²⁰ ile 10²⁰ pm aralığında pozitif bir uzunluk ve 0 ile 2147483647 arasında tam sayı tohum gir.'));
    const B=box*1e-12, eps=B*rs/(2*radius*radius*alpha);
    if(B>=proper||eps>1e-4){
      const size=.5*Math.min(proper,1e-4*2*radius*radius*alpha/rs)*1e12;
      return warn(t('This box is too large to treat α as constant here. Try a larger black hole, move out or reduce the box length to ',
        'Bu konumda α’yı sabit almak için kutu fazla büyük. Daha büyük bir kara delik seç, ufuktan uzaklaş veya kutu boyunu şu değere indir · ')+fmt(size,3)+' pm.');
    }
    warn('');
    settings={kind:'packet',mass_kg:kg,x,rest_eV:m,pr,pt,box_pm:box,k0,shots,seed};
    const values=indices.map(i=>alpha*Math.hypot(m,pr+hc*mode(i)/B,pt));
    const {prob,direct}=spectrum(k0);
    const counts=imported?imported.counts:window.QBridge.sample(prob,shots,seed);
    const exact=direct.reduce((s,p,i)=>s+p*values[i],0);
    const mean=counts.reduce((s,n,i)=>s+n*values[i]/shots,0);
    const se=Math.sqrt(counts.reduce((s,n,i)=>s+n*(values[i]-mean)**2,0)/(shots*(shots-1)));
    $('exact').textContent=fmt(exact,9)+' eV';
    $('mean').textContent=fmt(mean,9)+' eV';
    $('se').textContent='± '+fmt(se,4)+' eV';
    $('source').textContent=(imported?t('Imported counts · ','Yüklenen sayımlar · ')+imported.backend:
      t('Ideal circuit simulation in this browser','Bu tarayıcıda ideal devre benzetimi'))+
      '   ·   ΔE = '+fmt(mean-exact,4)+' eV   ·   ε = '+fmt(eps,3);
    last={counts,prob,values};
    bars();
  }
  function restart(){
    imported=null;
    $('bridge').querySelector('.qb-status').textContent='';
    render();
  }
  diagram();
  for(let k=-8;k<8;k++){
    const i=(k+16)%16, b=document.createElement('button');
    b.type='button';b.dataset.i=i;
    b.innerHTML='<i></i><span>'+k+'</span><em></em>';
    b.onclick=()=>{selected=i;showMode();};
    $('counts').append(b);
  }
  for(const key of ['k','shots','seed','box'])$(key).oninput=()=>{
    if(key==='k')selected=(16+Number($('k').value))%16;
    restart();
  };
  $('next').onclick=()=>{$('seed').value=(+$('seed').value+1)%2147483648;restart();};
  $('reset').onclick=()=>{
    $('seed').value=400;$('k').value=-2;$('shots').value=8192;$('box').value=50;selected=14;
    document.getElementById('pt-reset').click();
  };
  window.QBridge.controls($('bridge'),()=>settings,(counts,backend)=>{imported={counts,backend};render();});
  window.addEventListener('particlestate',event=>{state=event.detail;restart();});
})();
