// SPDX-License-Identifier: AGPL-3.0-only
// The existing lab bundle loads this table from further/PHYS400-39-radius.csv.
(() => {
  'use strict';
  const by = id => document.getElementById('ph-'+id);
  const tr = document.documentElement.lang === 'tr';
  const t = (en,turkish) => tr ? turkish : en;
  const fmt = (n,k=8) => (n>0 && n<1e-6 ? n.toExponential(3) : n.toFixed(k)).replace('.',tr?',':'.');
  const rows = study.normalization;
  let product = 1;
  const back = [...rows].reverse().map(d => product *= d.s).reverse();
  const half = by('half'), fresh = by('fresh'), reverse = by('reverse'), slider = by('radius');
  const controls = [half,fresh,reverse,slider];
  const steps = [...by('steps').querySelectorAll('details')];
  const routes = [...document.querySelectorAll('.ph-path')];
  const narrow = matchMedia('(max-width: 800px)');
  const args = new URLSearchParams(location.search);
  if (args.has('visit') && /^[1-9]\d?$/.test(args.get('visit'))) slider.value = Math.min(39,Number(args.get('visit')));
  if (/^[01]{3}$/.test(args.get('fix')||'')) [half,fresh,reverse].forEach((el,i) => el.checked=args.get('fix')[i]==='1');
  if (args.has('lesson')&&/^[0-5]$/.test(args.get('lesson')))
    steps.forEach((s,i)=>s.open=(i+1===Number(args.get('lesson'))));
  const stepIndex=()=>steps.findIndex(d=>d.open);

  function highlightStudy() {
    const found = routes.find(d=>'#'+d.id===location.hash);
    if(found) {
      routes.forEach(d=>d.open=d===found);
      if(!narrow.matches)document.getElementById('studies').scrollIntoView({block:'start'});
    }
  }
  function fitStudy() {
    const current=routes.find(d=>d.open)?.querySelector('.ph-route');
    if(current&&!narrow.matches) current.closest('.ph-paths').style.setProperty('--ph-height',Math.max(500,Math.ceil(current.getBoundingClientRect().height))+'px');
  }
  if('ResizeObserver' in window) {
    const size=new ResizeObserver(fitStudy);
    routes.forEach(d=>size.observe(d.querySelector('.ph-route')));
  } else addEventListener('resize',fitStudy);
  highlightStudy();
  fitStudy();
  addEventListener('hashchange',highlightStudy);
  // Preserve all state managed by the other experiments in lab.js.
  for(const a of document.querySelectorAll('header .lang a')) a.addEventListener('click',()=>{
    const u=new URL(a.href);
    const fix=[half,fresh,reverse].map(b=>+b.checked).join('');
    u.searchParams.set('visit',slider.value);
    u.searchParams.set('fix',fix);
    u.searchParams.set('lesson',String(stepIndex()+1));
    if(location.hash==='#studies'||location.hash.startsWith('#study-')) u.hash=routes.find(d=>d.open)?.id||'studies';
    a.href=u.href;
  });

  function energy(i) {
    const factor = fresh.checked ? rows[i].s : reverse.checked ? back[i] : rows[i].half_only / (Math.PI/16);
    return factor * (Math.PI/16) * (half.checked?1:2);
  }
  function chart(idx,values) {
    const w=Math.max(235,by('chart').clientWidth), h=w<390?215:255;
    const left=35, bottom=h-35, top=13, right=w-12;
    const x=i=>left+(right-left)*i/38, y=v=>bottom-(bottom-top)*v/.46;
    const path=list=>list.map((v,i)=>(i?'L':'M')+x(i).toFixed(2)+' '+y(v).toFixed(2)).join('');
    const line=(list,c,extra)=>`<path fill="none" stroke="${c}" stroke-width="2.5" stroke-linecap="round" stroke-linejoin="round" d="${path(list)}" ${extra}/>`;
    const circle=(i,v,r,fill,stroke)=>`<circle cx="${x(i)}" cy="${y(v)}" r="${r}" fill="${fill}" stroke="${stroke}" stroke-width="1.5"/>`;
    const grid=[0,.1,.2,.3,.4].map(v=>`<path stroke="#354250" d="M${left} ${y(v)}H${right}"/><text x="${left-9}" y="${y(v)+4}" text-anchor="end">${fmt(v,1)}</text>`).join('');
    const ticks=[0,9,19,29,38].map(i=>`<text x="${x(i)}" y="${bottom+20}" text-anchor="middle">${fmt(rows[i].r,1)}</text>`).join('');
    const dots=rows.map((d,i)=>circle(i,d.vqe,2.4,'#10151e','#eff8ff')).join('');
    by('chart').innerHTML=`<svg role="img" aria-label="${t('Exact minima and independent VQE estimates for 39 radii','39 yarıçap için kesin minimumlar ve bağımsız VQE tahminleri')}" viewBox="0 0 ${w} ${h}" width="100%">
      ${grid}${ticks}<path d="M${x(idx)} ${top}V${bottom}" stroke="#c3ceda" stroke-dasharray="3 4"/>
      ${line(rows.map(d=>d.dense),'#8fe6d5','')}${line(values,'#ffbf7e','stroke-dasharray="7 6"')}${dots}
      ${circle(idx,rows[idx].dense,6.8,'#0c1820','#8fe6d5')}${circle(idx,values[idx],4.6,'#ffbf7e','#0f1621')}
    </svg>`;
  }
  function show() {
    const i=+slider.value-1, d=rows[i], values=rows.map((v,j)=>energy(j));
    const pos=reverse.checked?39-i:1+i;
    slider.style.setProperty('--progress',i/38*100+'%');
    slider.setAttribute('aria-valuetext','r = '+fmt(d.r,1));
    by('val').textContent=fmt(d.r,1);
    by('ref').textContent=fmt(d.dense);
    by('picked').textContent=fmt(values[i]);
    by('fit').textContent=fmt(d.vqe);
    chart(i,values);
    const status=half.checked?
      (fresh.checked?t('Both corrections give H = sK. The three series overlap.','İki düzeltmeyle H = sK olur. Üç seri üst üste gelir.'):
        t('The coefficients now match K, but earlier factors still accumulate.','Katsayılar K ile uyuşuyor ama önceki çarpanlar hâlâ birikiyor.')):
      (fresh.checked?t('Each radius starts fresh. The coefficients still double every energy.','Her yarıçapta baştan başlıyoruz. Katsayılar hâlâ her enerjiyi ikiye katlıyor.'):
        t('The old loop starts with 2K and keeps multiplying the previous matrix.','Eski döngü 2K ile başlıyor ve bir önceki matrisi çarpmaya devam ediyor.'));
    by('why').textContent=t('Visit ','Adım ')+pos+'/39 · '+status;
  }
  function setCorrections(a,b) {half.checked=a;fresh.checked=b;show()}
  controls.forEach(c=>c.addEventListener('input',show));
  by('original').onclick=()=>{reverse.checked=false;setCorrections(false,false)};
  by('reset').onclick=()=>{slider.value=10;reverse.checked=false;setCorrections(true,true)};
  const plot=by('chart');
  const pick=e=>{
    const box=plot.getBoundingClientRect();
    slider.value=1+Math.round(38*(e.clientX-box.left-35)/(box.width-47));show();
  };
  plot.onpointerdown=e=>{plot.setPointerCapture(e.pointerId);pick(e)};
  plot.onpointermove=e=>{if(plot.hasPointerCapture(e.pointerId))pick(e)};
  if('ResizeObserver' in window)new ResizeObserver(show).observe(plot);
  else addEventListener('resize',show);
  show();

  function selectStep(i){
    const s=steps[i];
    s.open=true;
    s.querySelector('summary').focus({preventScroll:true});
    s.scrollIntoView({block:'nearest'});
  }
  function updateNext(){
    by('next').textContent=stepIndex()===4?t('Back to step 1 ↺','1. adıma dön ↺'):t('Next step →','Sonraki adım →');
  }
  by('next').onclick=()=>selectStep((stepIndex()+1)%steps.length);
  for(const step of steps) step.addEventListener('toggle',()=>{
    if(step.open)for(const other of steps)if(other!==step)other.open=false;
    updateNext();
  });
  updateNext();
  // Only one study occupies the right-hand panel. Keep it open on desktop.
  for(const d of routes) {
    d.querySelector('summary').addEventListener('click',e=>{
      if(!narrow.matches && d.open)e.preventDefault();
      else if(narrow.matches&&!d.open)requestAnimationFrame(()=>d.scrollIntoView({block:'start'}));
    });
    d.addEventListener('toggle',()=>{
      if(d.open)for(const other of routes)if(other!==d)other.open=false;
      fitStudy();
    });
  }
  narrow.addEventListener('change',()=>{if(!narrow.matches&&!routes.some(r=>r.open))routes[0].open=true});
})();

