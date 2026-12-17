// SPDX-License-Identifier: AGPL-3.0-only
(() => {
  'use strict';
  const $ = sel => document.querySelector(sel);
  const all = sel => Array.from(document.querySelectorAll(sel));
  const tr = document.documentElement.lang === 'tr';
  const t = (en, tur) => tr ? tur : en;
  const num = (x,k=4) => x.toFixed(k).replace('.', tr ? ',' : '.');
  const put = (id,text) => { $('#'+id).textContent = text; };
  const mass = $('#mass'), radius = $('#radius'), curve = $('#curve');
  // Lowest eigenvalues of K_q, from notebooks/variable-width.ipynb
  const minima = [Math.PI/16,0.39133770390261857,0.7848340868430179,1.6463250644858995,3.2853415167022373];
  const params = new URLSearchParams(location.search);
  let q = 4;
  const preset = (name,el) => {
    const v=Number(params.get(name));
    if (v>=+el.min && v<=+el.max) el.value=v;
  };
  preset('M',mass);
  preset('r',radius);
  if ([4,5,6,7,8].includes(+params.get('q'))) q=+params.get('q');
  const scale = r => 0.5 * (1 + +mass.value / (2*r))**0.25;
  const energy = r => scale(r)*minima[q-4];
  let skyQuery=params;
  window.addEventListener('skysettings',ev=>{
    skyQuery=new URLSearchParams(ev.detail);
    shareState();
  });
  function shareState() {
    const u = new URL(location.href);
    const hash=u.hash;
    for(const a of all('.lang a')) {
      const href = new URL(a.getAttribute('href'),location.href);
      href.search=new URLSearchParams({M:mass.value,r:radius.value,q});
      for(const key of ['skyMass','skyBin','skyFit','skyZ','skyF','skyAxis']){
        if(skyQuery.has(key))href.searchParams.set(key,skyQuery.get(key));
      }
      href.hash=hash;
      a.href=href.toString();
    }
  }
  const xs = Array.from({length:237},(_,i)=>0.1+i*0.025);
  const segment = (x,y) => xs.map((r,i)=>(i?'L':'M')+x(r).toFixed(2)+' '+y(r).toFixed(2)).join('');
  const dot = (x,y,r) => '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="#ffbe78" stroke="#151b24" stroke-width="2"/>';
  function draw() {
    const m=+mass.value, r=+radius.value, k=energy(r);
    for(const el of [mass,radius]) {
      el.style.setProperty('--progress', (el.value-el.min)/(el.max-el.min)*100+'%');
      el.setAttribute('aria-valuetext',num(+el.value,el===radius?2:1));
    }
    for(const b of all('[data-width]')) b.setAttribute('aria-pressed',String(+b.dataset.width===q));
    put('mv',num(m,1)); put('rv',num(r,2)); put('ev',num(k,6)); put('sv',num(scale(r),5));
    put('model-example','E₀ ≈ ½ × (1 + '+num(m,1)+' / (2 × '+num(r,2)+'))¼ × '+num(minima[q-4],8)+' ≈ '+num(k,8));
    put('areal',num(r*(1+m/(2*r))**2,3)); put('horizon',num(2*m,1));
    const lo=energy(6), hi=energy(.1), gap=hi-lo;
    const u=a=>5+114*(a-.1)/5.9, v=a=>5+42*(hi-energy(a))/gap;
    $('#mini').innerHTML='<path d="'+segment(u,v)+'" fill="none" stroke="#ffbb74" stroke-width="1.8"/>'+dot(u(r),v(r),4.4);
    const x=a=>57+(a-.1)*443/5.9;
    const ymin=lo-gap*.12, ymax=hi+gap*.1;
    const y=a=>210-(a-ymin)*183/(ymax-ymin);
    const xp=x(r), yp=y(k);
    let s='<defs><linearGradient id="wash" x1="0" x2="0" y1="0" y2="1"><stop stop-color="#ffbb70" stop-opacity=".24"/><stop offset="1" stop-color="#ffbb70" stop-opacity="0"/></linearGradient></defs>';
    for(let i=0;i<5;i++){
      const a=ymin+i*(ymax-ymin)/4;
      s+='<path d="M57 '+y(a)+'H500" stroke="#2c3440"/><text x="46" y="'+(y(a)+5)+'" text-anchor="end">'+num(a,hi<1?3:2)+'</text>';
    }
    for(let i of [.1,1,2,3,4,5,6])s+='<text x="'+x(i)+'" y="235" text-anchor="middle">'+num(i,i===.1?1:0)+'</text>';
    const path=segment(x,a=>y(energy(a)));
    curve.innerHTML=s+'<text x="8" y="14">E₀</text><text x="514" y="235">r</text><path d="'+path+'V210H57Z" fill="url(#wash)"/><path d="'+path+'" stroke="#ffbf7e" fill="none" stroke-width="2.6"/><path d="M'+xp+' 210V'+yp+'H57" fill="none" stroke="#ecb374" stroke-dasharray="4 4"/>'+dot(xp,yp,6.6);
    shareState();
  }
  mass.oninput=radius.oninput=draw;
  for(const b of all('[data-width]')) b.onclick=()=>{q=+b.dataset.width;draw();};
  $('#reset').onclick=()=>{mass.value=5;radius.value=1;q=4;draw();};
  const move=e=>{
    const point=new DOMPoint(e.clientX,e.clientY).matrixTransform(curve.getScreenCTM().inverse());
    radius.value=String(.1+5.9*(point.x-57)/443);
    radius.dispatchEvent(new Event('input'));
  };
  curve.onpointerdown=e=>{curve.setPointerCapture(e.pointerId);move(e);};
  curve.onpointermove=e=>{if(curve.hasPointerCapture(e.pointerId)) move(e);};
  $('#csv').onclick=()=>{
    const rows=['qubits,M,r,scale,E0_K,E0_H,areal_R_if_rho_equals_r,horizon_R'];
    const m=+mass.value;
    for(let i=2;i<=120;i++){
      const r=i/20;
      rows.push([q,m,r,scale(r),minima[q-4],energy(r),r*(1+m/(2*r))**2,2*m].join(','));
    }
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([rows.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
    a.download='energy-'+q+'q-M'+m+'.csv';
    a.click();
    setTimeout(()=>URL.revokeObjectURL(a.href),3000);
  };
  draw();
  function changeBasis() {
    const z=[0,0], h=[Math.SQRT1_2,0];
    const x={
      '0':[[1,0],z,z,z], '1':[z,[1,0],z,z],
      even:[h,z,h,z], odd:[h,z,[-Math.SQRT1_2,0],z],
      plane:[[.5,0],[0,-.5],[-.5,0],[0,.5]]
    }[$('#wave').value];
    const p=x.map((_,k)=>x.reduce(([re,im],[a,b],j)=>{
      const phi=Math.PI*j*k/2, c=.5*Math.cos(phi), s=.5*Math.sin(phi);
      return [re+a*c-b*s,im+a*s+b*c];
    },[0,0]));
    for (const [id,state] of [['position',x],['momentum',p]]) {
      $('#'+id).innerHTML=state.map(([re,im],j)=>{
        const percent=Math.round(100*(re*re+im*im));
        return '<div><b>'+j+'</b><i><span style="width:'+percent+'%"></span></i><output>'+percent+'%</output></div>';
      }).join('');
    }
  }
  $('#wave').onchange=changeBasis;
  changeBasis();
  function signs(){
    const [a,b,c,d]=all('[data-sign]').map(el=>+el.dataset.sign);
    const n=9+a+3*b+3*c+2*d+2*(a*b+b*c+c*d);
    const bits=[a,b,c,d].map(z=>z===1?0:1).join('');
    put('bitenergy',bits+'  ·  ⟨K⟩ = '+num(n*Math.PI/32,6));
    put('bitnote',n===2?t('Minimum reached · π/16','En düşük değer · π/16'):t('Energy above the minimum','Minimumun üzerindeki enerji')+'  '+num((n-2)*Math.PI/32,6));
  }
  for(const b of all('[data-sign]')) b.onclick=()=>{
    const v=-Number(b.dataset.sign);
    b.dataset.sign=String(v);
    b.textContent=v===1?'+':'−';
    b.setAttribute('aria-pressed',String(v<0));
    signs();
  };
  signs();
  const goTo=el=>el.scrollIntoView({block:'start'});
  let current=0;
  function showStep(index,scroll) {
    current=Math.max(0,Math.min(index,6));
    for (const b of all('[data-step]')) b.setAttribute('aria-pressed',String(+b.dataset.step===current));
    for (const article of all('[data-lesson]')) article.hidden=+article.dataset.lesson!==current;
    put('pos', (current+1)+' / 7');
    $('#back').disabled=current===0;
    put('forward',current===6?t('Run locally','Yerel kurulum'):t('Next step','Sonraki adım'));
    if(scroll)goTo($('#lesson'));
  }
  function navigate(i){
    if(i>6){location.hash='notebooks';return;}
    const fragment='#step-'+(i+1);
    if(location.hash===fragment) showStep(i,true);
    else location.hash=fragment;
  }
  for(const b of all('[data-step]')) b.onclick=()=>navigate(+b.dataset.step);
  $('#forward').onclick=()=>navigate(current+1);
  $('#back').onclick=()=>navigate(current-1);
  for(const b of all('.copy')) b.onclick=async()=>{
    const code=b.closest('.snippet').querySelector('code');
    const before=b.innerHTML;
    b.disabled=true;
    try{
      await navigator.clipboard.writeText(code.textContent);
      b.textContent=t('Copied','Kopyalandı');
    }catch{
      let selection=getSelection();
      selection.removeAllRanges();
      const range=document.createRange();range.selectNodeContents(code);selection.addRange(range);
      b.textContent=document.execCommand('copy')?t('Copied','Kopyalandı'):t('Press Ctrl/Cmd+C','Ctrl/Cmd+C');
    }
    setTimeout(()=>{b.innerHTML=before;b.disabled=false;},1700);
  };
  const menu=$('#menu'),burger=$('#burger');
  function openMenu(on){menu.classList.toggle('open',on);burger.setAttribute('aria-expanded',String(on));}
  burger.onclick=()=>openMenu(!menu.classList.contains('open'));
  document.addEventListener('click',e=>{if(!burger.contains(e.target))openMenu(false);});
  // A fixed four-qubit comparison. Reset the multiplier for every radius.
  function readEquation(radius) {
    const s = .5 * (1 + 5/(2*radius))**.25;
    put('eq-scale',num(s,8));
    put('eq-five',num(s*Math.PI/16,8));
    put('eq-twelve',num(s*Math.PI/8,8));
    put('eq-matched',num((s*Math.PI/8)/2,8));
    for (const button of all('[data-eqr]'))
      button.setAttribute('aria-pressed',String(+button.dataset.eqr===radius));
  }
  for(const button of all('[data-eqr]'))button.onclick=()=>readEquation(+button.dataset.eqr);
  readEquation(1);
  const dialog=$('#deck'), slides=all('#slides article');
  let i=0;
  function slide(n){
    i=Math.max(0,Math.min(n,slides.length-1));
    slides.forEach((s,j)=>s.hidden=j!==i);
    $('#slides').scrollTop=0;
    $('#deck progress').value=i+1;
    put('number',String(i+1).padStart(2,'0')+' / '+slides.length);
    $('#prev').disabled=i===0;
    put('next',i===slides.length-1?t('Finish','Bitir'):t('Next','Sonraki'));
    dialog.classList.toggle('opening',i===0);
  }
  function openDeck(start=0){
    slide(start);
    if(!dialog.open){dialog.showModal();document.body.classList.add('presenting');}
  }
  $('#present').onclick=()=>openDeck();
  $('#close').onclick=()=>dialog.close();
  dialog.onclose=()=>{
    document.body.classList.remove('presenting');
    if(['#presentation-shell','#presentation-discussion'].includes(location.hash)){
      history.replaceState(null,'',location.pathname+location.search+'#top');
      $('#top').scrollIntoView();
    }else if(location.hash==='#presentation-circuits'){
      history.replaceState(null,'',location.pathname+location.search+'#quantum-bridge');
      $('#quantum-bridge').scrollIntoView();
    }else if(location.hash==='#presentation-targets'||location.hash==='#presentation-flat'){
      history.replaceState(null,'',location.pathname+location.search+'#check');
      $('#check').scrollIntoView();
    }else if(['#presentation-particle','#presentation-sky'].includes(location.hash)){
      const dest=location.hash.replace('presentation-','')+'-lab';
      history.replaceState(null,'',location.pathname+location.search+dest);
      $(dest).scrollIntoView();
    }else if(location.hash==='#presentation-shots'){
      history.replaceState(null,'',location.pathname+location.search+'#measurements');
      $('#measurements').scrollIntoView();
    }else if(location.hash==='#presentation-equations'){
      history.replaceState(null,'',location.pathname+location.search+'#simulation-map');
      $('#simulation-map').scrollIntoView();
    }else if(location.hash==='#presentation-hawking'){
      history.replaceState(null,'',location.pathname+location.search+'#hawking-lab');
      $('#hawking-lab').scrollIntoView();
    }else if(location.hash==='#presentation-normalization'){
      history.replaceState(null,'',location.pathname+location.search+'#normalization');
      $('#normalization').scrollIntoView();
    }else if(location.hash==='#presentation'){
      history.replaceState(null,'',location.pathname+location.search);
    }
    shareState();
  };
  $('#prev').onclick=()=>slide(i-1);
  $('#next').onclick=()=>i===slides.length-1?dialog.close():slide(i+1);
  document.addEventListener('keydown',e=>{
    if(e.key==='Escape')openMenu(false);
    if(!dialog.open || e.target.matches('input,select'))return;
    const next={ArrowRight:i+1,ArrowLeft:i-1,PageDown:i+1,PageUp:i-1,Home:0,End:slides.length-1};
    if(Object.hasOwn(next,e.key)){e.preventDefault();slide(next[e.key]);}
  });
  let origin;
  $('#slides').addEventListener('touchstart',e=>{
    origin=e.target.closest('.katex-display,input,select')?null:e.touches[0];
  },{passive:true});
  $('#slides').addEventListener('touchend',e=>{
    if(!origin)return;
    const p=e.changedTouches[0], dx=p.clientX-origin.clientX;
    if(Math.abs(dx)>65&&Math.abs(dx)>2*Math.abs(p.clientY-origin.clientY)) slide(i-Math.sign(dx));
  },{passive:true});
  function route(){
    const m=location.hash.match(/^#step-([1-7])$/);
    if(m)showStep(+m[1]-1,true);
    if(['#presentation-equations','#presentation-normalization','#presentation-hawking','#presentation-shots','#presentation-targets','#presentation-flat','#presentation-particle','#presentation-sky','#presentation-circuits','#presentation-shell','#presentation-discussion'].includes(location.hash)){
      openDeck(slides.findIndex(s=>s.id===location.hash.slice(1)));
    }else if(location.hash==='#presentation')openDeck();
    else if(dialog.open)dialog.close();
    if(location.hash==='#hardware')$('#hardware').open=true;
    if(location.hash==='#archive-links')$('#archive-links').open=true;
    if(location.hash==='#ar-oscillator')$('#ar-oscillator').open=true;
    shareState();
  }
  window.addEventListener('hashchange',route);
  showStep(0,false);
  route();
})();
