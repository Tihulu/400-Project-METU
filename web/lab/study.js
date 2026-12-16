// SPDX-License-Identifier: AGPL-3.0-only
;(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const tr = document.documentElement.lang === 'tr', t = (en, tur) => tr ? tur : en;
  const set = (id, value) => { $(id).textContent = value; };
  const n = (v, d=1) => v.toFixed(d).replace('.', tr?',':'.').replace('-', '−');
  const sci = v => v.toExponential(3).replace('.', tr?',':'.').replaceAll('-', '−');
  const pct = (v,d=2) => tr ? (v<0?'−':'')+'%'+n(Math.abs(v),d) : n(v,d)+'%';
  const dl = (id, fields) => {
    $(id).innerHTML = fields.map(([key,value])=>'<div><dt>'+key+'</dt><dd>'+value+'</dd></div>').join('');
  };
  const {control} = window.tables;
  const source=()=>$('backend').value==='aer'?window.measured:window.tables;
  const sourceName=()=>$('backend').value==='aer'?'Qiskit Aer':'Statevector + NumPy';
  const {simulate,geometry,inspect} = window.ShellLab;
  const chart = window.Charts, url = new URL(location.href), q = url.searchParams;
  function integer(name,max,fallback) {
    if(!q.has(name)) return fallback;
    const value = Number(q.get(name));
    return Number.isInteger(value) && value>=0 && value<=max ? value : fallback;
  }
  let index = integer('i',39,0), controlIndex = integer('c',38,25);
  let mode = ['energy','shift','error'].includes(q.get('view')) ? q.get('view') : 'energy';
  let live = integer('seed',0xffffffff,null);
  let rows, current, single, step=integer('batch',3,3);
  // Links generated before the Aer scan contained i, s, view, run and c.
  const legacy=!q.has('backend') && ['i','s','view','run','c'].every(key=>q.has(key));
  $('backend').value = q.get('backend')==='numpy'||legacy?'numpy':'aer';
  let zoomed=q.get('zoom')!=='full';
  const requested=Number(q.get('theta'));
  let manual=q.has('theta')&&Number.isFinite(requested)&&Math.abs(requested)<=Math.PI?requested:null;
  if(Math.abs(manual)>.04) zoomed=false;
  $('shots').value = ['256','1024','4096'].includes(q.get('s')) ? q.get('s') : '4096';
  for(let i=0;i<32;i++) $('trial').add(new Option((i+1)+' / 32',i));
  $('trial').value = integer('run',31,0);
  const language = new URL($('lang').href);
  const selectedKg=+q.get('mass'), initialSolar=selectedKg/Stellar.solar;
  const startingMass=initialSolar>=1-1e-9&&initialSolar<=1e19?Number(initialSolar.toPrecision(10)):10;
  $('st-suns').value=startingMass;
  function showStars(){
    const m=+$('st-suns').value;
    $('st-invalid').hidden=m>=1&&m<=1e19;
    $('st-send').hidden=!$('st-invalid').hidden;
    $('st-samples').value=$('shots').value;
    if($('st-invalid').hidden){
      if(document.activeElement!==$('st-sweep'))$('st-sweep').max=Math.max(10,Math.ceil(Math.log10(m)));
      $('st-sweep').value=Math.log10(m);
      $('st-max').textContent=+$('st-sweep').max===10?'10¹⁰ M☉':'1e'+$('st-sweep').max+' M☉';
    }
    Stellar.draw($('st-invalid').hidden?m*Stellar.solar:0,current,sourceName());
    window.dispatchEvent(new Event("labmass"));
  }
  for(const b of document.querySelectorAll('#observations [data-star]'))b.onclick=()=>{
    $('st-suns').value=b.dataset.star;showStars();updateLink();
  };
  $('st-send').onclick=()=>{
    window.dispatchEvent(new CustomEvent('particlemass',{detail:{kg:+$('st-suns').value*Stellar.solar}}));
  };
  $('st-transfer').onclick=()=>{
    if($('st-transfer').hidden)return;
    $('st-suns').value=Number((+$('sk-mass').value/Stellar.solar).toPrecision(10));
    showStars();updateLink();
  };
  $('st-suns').oninput=()=>{showStars();updateLink();};
  $('st-sweep').oninput=()=>{$('st-suns').value=Number((10**+$('st-sweep').value).toPrecision(10));showStars();updateLink();};
  $('st-samples').onchange=()=>{$('shots').value=$('st-samples').value;sweep();};
  $('st-wall').oninput=e=>{index=+e.target.value;sweep();};
  window.addEventListener('stellarsettings',updateLink);
  function linkTo(destination,hash) {
    const target = new URL(destination);
    target.search = new URLSearchParams({i:index,s:$('shots').value,view:mode,run:$('trial').value,c:controlIndex});
    target.searchParams.set('backend',$('backend').value);
    target.searchParams.set('batch',step);
    if(live!==null) target.searchParams.set('seed',live);
    if(!zoomed) target.searchParams.set('zoom','full');
    if(manual!==null) target.searchParams.set('theta',manual);
    if($('st-invalid').hidden&&+$('st-suns').value!==10)target.searchParams.set('mass',String(+$('st-suns').value*Stellar.solar));
    Stellar.params(target.searchParams);
    target.hash = hash;
    return (window.labParams?window.labParams(target):target).href;
  }
  function updateLink() {
    $('lang').href = linkTo(language,location.hash);
    const dest=linkTo(url,location.hash);
    // Keep refresh and the address bar in step. Local file URLs can disallow this.
    if(window.courseReady && location.protocol!=='file:' && location.href!==dest) history.replaceState(null,'',dest);
    set('feedback','');
  }
  window.addEventListener('hashchange',updateLink);
  window.addEventListener('lablink',updateLink);
  // A cross section in the areal coordinate. The ruler L uses proper distance.
  function shell(row) {
    const {R,outer} = geometry(row.x);
    const scale=139/outer, horizon=10*scale, inner=row.R_in*scale;
    const circle = (r,stroke,width,fill='none',alpha=1) =>
      `<circle cx="221" cy="162" r="${r}" fill="${fill}" stroke="${stroke}" stroke-width="${width}" opacity="${alpha}"/>`;
    function leader(radius, angle, y, label, colour) {
      const x = 221 + radius*Math.cos(angle), y0 = 162 + radius*Math.sin(angle);
      return `<path d="M${x},${y0} L378,${y} H393" stroke="${colour}" stroke-opacity=".75" fill="none"/>
      <circle cx="${x}" cy="${y0}" r="3" fill="${colour}"/>
      <text x="400" y="${y+5}" font-size="15" fill="${colour}">${label}</text>`;
    }
    const dots = Array.from({length:88},(_,i)=>
      `<circle cx="${(17+i*143)%500}" cy="${(29+i*i*71)%323}" r="${i%7===0?1:.5}" fill="#b9ece2" opacity=".34"/>`).join('');
    $('shell').innerHTML = `<defs>
      <radialGradient id="sun"><stop offset=".58" stop-color="#ffb355" stop-opacity=".85"/><stop offset=".72" stop-color="#f8a556" stop-opacity=".22"/><stop offset="1" stop-color="#ff804c" stop-opacity="0"/></radialGradient>
      </defs>${dots}
      <path d="M43 162H379M221 5V319" stroke="#718591" stroke-opacity=".36" stroke-dasharray="3 6"/>
      ${circle(horizon*1.6,'none',0,'url(#sun)')}
      ${circle(horizon,'#ffb366',1.8,'#020509')}
      ${circle((139+inner)/2,'#5bf5d0',139-inner,'none',.04)}
      ${R.map((r,j)=>circle(r*scale,'#83ecdc',1.2,'none',.13+.55*Math.sin(Math.PI*(j+1)/17)**2)).join('')}
      ${circle(inner,'#b3f6eb',1.55)}${circle(139,'#b3f6eb',1.55)}
      <g fill="#e1fff8">${R.map(r=>`<circle cx="${221-r*scale}" cy="162" r="1.1"/>`).join('')}</g>
      <path d="M${221-inner} 158v8M82 158v8M82 162H${221-inner}" stroke="#c7fff2"/>
      <path d="M${221-(139+inner)/2} 162L64 122H12" fill="none" stroke="#b3f6eb" opacity=".65"/>
      <text x="10" y="112" font-size="17" fill="#b3f6eb">L = 20</text>
      ${leader(139,-.78,44,t('Outer wall','Dış duvar'),'#a3eee3')}
      ${leader(inner,-.18,127,t('Inner wall','İç duvar'),'#a3eee3')}
      ${leader(horizon,.64,241,t('Horizon','Ufuk'),'#ffbd7d')}
      <text x="400" y="266" fill="#ffbd7d" font-size="14">R = 2M</text>`;
    for(const id of ['radius','wall','shell-wall']) {
      $(id).value=index;
      set(id+'-val',n(row.x));
      $(id).setAttribute('aria-valuetext',n(row.x));
    }
    set('hero-shift','+'+pct(100*(row.exact/row.flat-1)));
    set('dimensions',t('At this setting, ','Bu konumda ')+
      'Rᵢₙ = '+n(row.R_in,2)+', Rₒᵤₜ = '+n(outer,2)+', Rₒᵤₜ − Rᵢₙ = '+n(outer-row.R_in,2)+'. '+
      t('The proper width stays at 20.','Öz genişlik 20 olarak kalıyor.'));
  }
  $('z-gates').innerHTML = [25,66,107,148].map(y=>
    `<g transform="translate(435 ${y})"><rect x="-24" y="-16" width="48" height="32" fill="#132836" stroke="#91b4ca" rx="5"/><path d="M-13 6A13 13 0 0 1 13 6M0 6L9 -10" stroke="#c4e7fd" stroke-width="1.8" fill="none"/></g>`).join('');
  function sweep() {
    rows=source().summary.filter(row=>row.shots===+$('shots').value);
    if(current && current!==rows[index]) {manual=null;step=3;}
    current=rows[index];
    const r=current;
    shell(r);
    showStars();
    window.dispatchEvent(new Event('shellchange'));
    const stat=mode==='energy'?n(r.median,10):mode==='shift'?sci(r.median-r.flat):pct(100*(r.median/r.exact-1),6);
    set('selection',sourceName()+' · '+t('32 saved runs. ','32 kayıtlı deneme. ')+
      [t('Median energy','Ortanca enerji'),t('Median shift','Ortanca enerji farkı'),t('Median signed error','Ortanca işaretli hata')][['energy','shift','error'].indexOf(mode)]+' = '+stat+'. '+
      (live===null?'':t('The browser trial appears separately below.','Tarayıcıdaki tek deneme aşağıda ayrı gösteriliyor.')));
    const notes={
      energy:t('The line is the lowest eigenvalue of the 16-site matrix. Select Error to magnify the gap.',
        'Çizgi 16 noktalı matrisin en küçük özdeğeri. Farkı büyütmek için Hata’yı seç.'),
      shift:t('I subtract the same flat-box energy from both series.','Her iki seriden de aynı düz kutu enerjisini çıkarıyorum.')+' λ₁ = '+n(r.flat,9)+'.',
      error:t('Signed error relative to the exact grid energy. Zero marks agreement.',
        'Kesin ızgara enerjisine göre işaretli hata. Sıfır, tam uyumu gösteriyor.')+' 100 × (Ê − E₁₆) / E₁₆.'
    };
    set('plot-note',notes[mode]);
    for(const button of document.querySelectorAll('[data-mode]')) button.setAttribute('aria-pressed',mode===button.dataset.mode);
    $('scan').onclick=e=>{index=pick(e); sweep();};
    const pick=chart.scan(rows,index,mode,tr);
    for(const key of ['exact','ideal','median']) set(key,n(r[key],10));
    set('diff',sci(r.median-r.exact));
    set('spread',t('Middle 80% of 32 estimates','32 tahminin ortadaki %80’i')+' · '+n(r.p10,9)+' – '+n(r.p90,9));
    set('below',t(`At Rᵢₙ/M = ${n(r.x)} and S = ${r.shots}, ${r.below} of 32 estimates fell below the grid minimum.`,
      `Rᵢₙ/M = ${n(r.x)} ve S = ${r.shots} için 32 tahminden ${r.below} tanesi ızgaranın en düşük enerjisinin altında kaldı.`));
    set('errors-at','Rᵢₙ/M = '+n(r.x)+' · S = '+r.shots);
    dl('error-list',[
      [t('Grid difference · |E₁₆ − E₅₁₂|','Izgara farkı · |E₁₆ − E₅₁₂|'),sci(Math.abs(r.exact-r.refined))],
      [t('Two modes · ideal − E₁₆','İki mod · ideal − E₁₆'),sci(r.ideal-r.exact)],
      [t('32 estimates · RMSE vs E₁₆','32 tahmin · E₁₆’ya göre RMS hata'),sci(r.rmse)]]);
    const shift=r.exact-r.flat, refined=r.refined-2*(513/20)**2*Math.sin(Math.PI/1026)**2;
    set('shift-check','ΔE₁₆ = '+n(shift,10)+' · ΔE₅₁₂ = '+n(refined,10)+'. '+
      t('Their difference is ','Aralarındaki fark ')+sci(Math.abs(shift-refined))+'. '+
      t('The finer grid is a convergence check, with some discretization error still present.',
        'Daha ince ızgarayla yakınsamayı sınıyorum. Bu çözüm de bir miktar ayrıklaştırma hatası içeriyor.'));
    set('saving',t(`With ${r.shots} shots, measuring the Pauli terms separately gives a predicted standard error of ${sci(r.pauli_se)}. Sampling position gives ${sci(r.position_se)}.`,
      `${r.shots} ölçümde Pauli terimlerini ayrı ayrı okursam beklenen standart hata ${sci(r.pauli_se)}. Konumu örneklediğimde bu değer ${sci(r.position_se)} oluyor.`));
    discussion();
    run();
  }
  // Reconstruct the training curve from measured data. Only the cyan overlay
  // uses unsampled probabilities. Neither curve supplies the fourth readout.

  function landscape(){
    const {x,shots}=current;
    const theta=manual??single.theta;
    const [e0,ep,em]=single.probes;
    const C=(ep+em)/2,A=e0-C,B=(ep-em)/2;
    const fit=a=>C+A*Math.cos(a)+B*Math.sin(a);
    const {T,V,energy}=inspect(x,theta);
    set('cost-meta',(live===null?sourceName()+' · ':'')+'Rᵢₙ/M = '+n(x)+' · S = '+shots+' · '+(live===null?t('Run ','Deneme ')+(+$('trial').value+1):t('Browser','Tarayıcı')));
    set('rot-val',n(theta,8));
    set('rot-t',n(T,10)); set('rot-v',n(V,10)); set('rot-e',n(energy,10)); set('rot-fit',n(fit(theta),10));
    set('parameters','Ê(0) = '+n(e0,9)+' · Ê(π/2) = '+n(ep,9)+' · Ê(−π/2) = '+n(em,9)+
      '  →  C = '+n(C,9)+' · A = '+n(A,9)+' · B = '+n(B,9)+'  →  θ* = '+n(single.theta,8)+' rad');
    const svg=$('cost'), w=svg.getBoundingClientRect().width || 500, left=66, right=w-14;
    const span=zoomed ? .04:Math.PI;
    const X=a=>left+(right-left)*(1+a/span)/2;
    const angles=Array.from({length:201},(_,i)=>(i-100)*span/100);
    const theory=angles.map(a=>inspect(x,a).energy), predicted=angles.map(fit);
    const low=Math.min(...theory,...predicted), high=Math.max(...theory,...predicted);
    const Y=v=>217-182*(v-low)/(high-low);
    const path=(values,ink,dash)=>'<polyline points="'+angles.map((a,i)=>X(a)+','+Y(values[i])).join(' ')+
      '" stroke="'+ink+'" stroke-dasharray="'+dash+'" stroke-width="2.1" fill="none"/>';
    const teal='#7fdfd2',warm='#ffbd7d';
    const dot=(a,v,ink)=>`<circle cx="${X(a)}" cy="${Y(v)}" r="4.3" stroke="#0c1924" fill="${ink}"/>`;
    let drawing='';
    for(let i=0;i<5;i++){
      const v=low+(high-low)*i/4, y=Y(v), a=span*(i-2)/2;
      drawing+=`<path d="M${left} ${y}H${right}" stroke="#283b49"/>
        <text x="${left-7}" y="${y+4}" text-anchor="end">${n(v,zoomed?6:4)}</text>
        <text x="${X(a)}" y="242" text-anchor="middle">${zoomed?n(a,2):['−π','−π/2','0','π/2','π'][i]}</text>`;
    }
    drawing+=path(theory,teal,'none')+path(predicted,warm,'5 4');
    if(!zoomed) drawing+=dot(0,e0,warm)+dot(Math.PI/2,ep,warm)+dot(-Math.PI/2,em,warm);
    drawing+=`<path d="M${X(theta)} 28V222" stroke="#dbe4ed" stroke-dasharray="3 4"/>`
      +dot(theta,energy,teal)+dot(theta,fit(theta),warm);
    svg.setAttribute('viewBox','0 0 '+w+' 254');
    svg.innerHTML=`<g font-size="${w<410?10.5:12}" fill="#b7cbd8"><text y="15" x="0">${t('Energy','Enerji')}</text>${drawing}</g>`;
    set('zoom',zoomed?t('Show all three angles','Üç açıyı da göster'):t('Zoom to minimum','Minimuma yaklaş'));
    $('zoom').setAttribute('aria-pressed',zoomed);
    set('preview',(manual===null?t('Fitted angle. ','Uyumdan bulunan açı. '):t('Manual preview. The fourth batch stays at θ*. ','Serbest açı önizlemesi. Son ölçüm θ* açısında kalıyor. '))+
      'θ* = '+n(single.theta,8)+' rad · '+t('Independent estimate','Bağımsız ölçüm')+' = '+n(single.energy,10));
    updateLink();
    $('rotation').value=Math.round(theta/span*1000);
    $('rotation').setAttribute('aria-valuetext',n(theta,8)+' rad');
    $('rotation').oninput=e=>{manual=+e.target.value*span/1000;landscape();};
    svg.onclick=e=>{manual=span*Math.max(-1,Math.min(1,2*(e.clientX-svg.getBoundingClientRect().left-left)/(right-left)-1));landscape();};
  }
  $('zoom').onclick=()=>{zoomed=!zoomed;if(zoomed && Math.abs(manual)>.04)manual=null;landscape();};
  $('mode-one').onclick=()=>{manual=0;landscape();};
  $('use-fit').onclick=()=>{manual=null;landscape();};
  $('use-ideal').onclick=()=>{manual=current.theta;landscape();};
  function discussion(){
    const r=current, delta=r.exact-r.flat, gain=inspect(r.x,0).energy-r.ideal;
    const pos=inspect(r.x,r.theta).p.reduce((sum,p,i)=>sum+p*(i+1)*20/17,0);
    const se=r.position_se;
    set('discussion-at','Rᵢₙ/M = '+n(r.x)+' · S = '+r.shots);
    set('curvature',sci(delta));set('mode-gain',sci(gain));set('read-se',sci(se));
    const scale=ratio=>n(ratio,ratio>=10?1:ratio>=.1?2:4);
    set('discussion-findings',t(
      'Here the curvature shift is '+scale(delta/se)+' times the standard error of one readout. The extra gain from mixing two modes is only '+scale(gain/se)+' times that error. One batch can show the shift clearly while leaving the benefit of the second mode unresolved.',
      'Bu konumda eğriliğin etkisi tek okumanın standart hatasının '+scale(delta/se)+' katı. İkinci modu karıştırarak elde ettiğim enerji düşüşü ise aynı hatanın '+scale(gain/se)+' katı. Tek bir ölçüm dizisinde eğriliğin etkisini açıkça görebilsem de ikinci modun sağladığı iyileşmeyi ayırt etmek güç.'));
    set('mode-s',t(
      'At this radius, the first sine has mean proper position ⟨s⟩ = 10. The ideal two-mode fit moves that mean to '+n(pos,6)+', toward the outer wall at s = 20.',
      'Bu konumda ilk sinüs modunda ortalama öz konum ⟨s⟩ = 10. İki modlu ideal çözümde ortalama '+n(pos,6)+' oluyor. Parçacığın bulunma olasılığı s = 20’deki dış duvara doğru kayıyor.'));
    const find=tab=>tab.summary.find(v=>v.x===r.x&&v.shots===r.shots);
    const a=find(window.measured), b=find(window.tables);
    $('comparison').innerHTML=[['Aer',a],['NumPy',b]].map(([name,v])=>
      '<tr'+(v===r?' class="chosen"':'')+'><th scope="row">'+name+'</th><td>'+n(v.mean,10)+'</td><td>'+n(v.median,10)+'</td><td>'+sci(v.rmse)+'</td><td>'+v.below+'/32</td></tr>').join('');
    const distance=Math.abs(a.mean-b.mean), noise=se*Math.sqrt(2/r.repeats);
    set('independence',t(
      'The two 32-run means differ by '+sci(distance)+'. For independent batches at the ideal angle I would expect a standard error of '+sci(noise)+' for their difference. This estimate ignores angle fluctuations. Across the 120 comparisons, the largest difference was 2.35 times that scale.',
      'İki yöntemin 32 denemelik ortalamaları arasındaki fark '+sci(distance)+'. İdeal açıda bağımsız örnekler için bu farkın beklenen standart hatası '+sci(noise)+'. Bu yaklaşık hesap açıdaki dalgalanmayı dışarıda tutuyor. 120 karşılaştırmada en büyük fark bu ölçeğin 2,35 katıydı.'));
  }
  function run(){
    const {x,shots}=current;
    const seed=+$('trial').value;
    if(live===null){
      const record=source().runs.find(row=>row[0]===x && row[1]===shots && row[2]===seed);
      single={theta:record[3],energy:record[4],counts:record.slice(5,21),probes:record.slice(21,24),
        training:record.length===72?[24,40,56].map(offset=>record.slice(offset,offset+16)):null};
    }else single=simulate(x,shots,live);
    if(!single.training) step=3;
    $('restore').disabled=live===null;
    const origin=live===null ? t('Saved','Kayıt')+' · '+sourceName()+' · '+t('Run ','Deneme ')+(seed+1)+'/32' :
      t('New browser simulation · seed ','Yeni tarayıcı benzetimi · tohum ')+live;
    set('origin',origin+' · Rᵢₙ/M = '+n(x)+' · 4 × '+shots+' = '+(4*shots)+t(' shots',' ölçüm'));
    landscape();
    readout();
  }
  function readout(){
    const {x,shots,exact,ideal}=current;
    const final=step===3;
    const angle=final?single.theta:[0,Math.PI/2,-Math.PI/2][step];
    const counts=final?single.counts:single.training[step];
    const energy=final?single.energy:single.probes[step];
    const {R,V}=geometry(x);
    const {T,p,energy:expected}=inspect(x,angle);
    const potential=counts.reduce((sum,c,j)=>sum+c*V[j],0)/shots;
    for(const button of document.querySelectorAll('[data-step]')){
      button.setAttribute('aria-pressed',+button.dataset.step===step);
      button.disabled=!single.training && +button.dataset.step!==3;
    }
    const label=final?t('Independent readout','Bağımsız son ölçüm'):t('Training','Eğitim');
    set('batch-name',(step+1)+' / 4 · '+label);
    set('batch-info',!single.training?
      t('This NumPy archive retains three training energies and only the final histogram. Choose Aer to see all four histograms.',
        'NumPy kaydında üç eğitim enerjisi ve yalnızca son histogram var. Dört histogramı da görmek için Aer’i seç.'):
      final?t('Fourth batch at the fitted angle. These counts give the reported energy.',
        'Bulunan açıda dördüncü ölçüm dizisi. Raporlanan enerji bu sayımlardan geliyor.'):
      t('These counts set one point on the fitted curve. Select 4 to return to the reported energy.',
        'Bu sayımlar uyum eğrisinde bir nokta belirliyor. Raporlanan enerjiye dönmek için 4’ü seç.'));
    set('angle',n(angle,8));
    set('kinetic',n(T,10)); set('potential',n(potential,10)); set('total',n(energy,10));
    set('one-error',final?'Ê − E₁₆ = '+sci(energy-exact)+'  ('+pct(100*(energy/exact-1),5)+')':
      'Ê − ⟨H⟩ = '+sci(energy-expected));
    $('counts-table').innerHTML=counts.map((c,i)=>
      `<tr><td>${i.toString(2).padStart(4,'0')}</td><td>${i+1}</td><td>${n(R[i],4)}</td><td>${n(V[i],9)}</td><td>${c}</td></tr>`).join('');
    chart.hist(counts,p,tr);
    set('prob-info',t('Training batches','Eğitim dizileri')+' · '+['0','+π/2','−π/2'].map((a,i)=>'Ê('+a+') = '+n(single.probes[i],8)).join('  ·  '));
    const gap=sci(expected-exact),opt=sci(Math.max(0,expected-ideal)),err=sci(energy-expected);
    set('run-interpretation',final?t(
      'At θ* the expectation is '+n(expected,11)+', above the grid minimum by '+gap+'. Of this, '+opt+' comes from missing the best two-mode angle. Sampling the final batch changes the estimate by '+err+'. '+(energy<exact?'That fluctuation takes the estimate below the grid minimum.':'The estimate stays above the grid minimum.'),
      'θ* açısında beklenen enerji '+n(expected,11)+'. Izgara minimumundan '+gap+' kadar yüksek. Bunun '+opt+' kadarı en iyi iki modlu açıdan sapmaya bağlı. Son okumanın örnekleme katkısı '+err+'. '+(energy<exact?'Bu dalgalanma tahmini ızgara minimumunun altına indirdi.':'Tahmin ızgara minimumunun üzerinde kaldı.')):
      t('The expectation at this training angle is '+n(expected,10)+'. Sampling shifts the point by '+err+'. The three training energies give θ* = '+n(single.theta,8)+' rad.',
        'Bu eğitim açısındaki beklenen enerji '+n(expected,10)+'. Örneklemenin getirdiği fark '+err+'. Üç eğitim enerjisinden θ* = '+n(single.theta,8)+' rad buluyorum.'));
    updateLink();
  }
  function calibration(){
    const r=control[controlIndex];
    const pick=chart.control(control,controlIndex,tr);
    $('control-plot').onclick=e=>{controlIndex=pick(e); calibration();};
    $('cr').value=controlIndex;
    $('cr').setAttribute('aria-valuetext',n(r.r));
    set('cr-val',n(r.r));
    const product=control.slice(0,controlIndex+1).reduce((a,v)=>a*(1+5/(2*v.r))**.25/2,1);
    dl('ctrl-values',[
      [t('Exact · sπ/16','Kesin · sπ/16'),n(r.exact,8)],
      [t('One VQE fit · Rotosolve','Tek VQE denemesi · Rotosolve'),n(r.sampled,8)],
      [t('Absolute relative error','Mutlak bağıl hata'),pct(r.relative_pct,4)],
      [t('Single fit reused · sign search','Tek çözüm · işaret taraması'),n(r.sign_median,8)],
      [t('Eq. 12 · one radius','Denklem 12 · tek yarıçap'),n(2*r.exact,8)],
      [t('Old 2022 code · cumulative','Eski 2022 kodu · birikimli'),sci(Math.PI*product/8)]]);
    updateLink();
  }
  for(const id of ['radius','wall','shell-wall']) $(id).oninput=e=>{index=+e.target.value;sweep();};
  for(const button of document.querySelectorAll('[data-mode]')) button.onclick=()=>{mode=button.dataset.mode;sweep();};
  $('shots').onchange=sweep;
  $('backend').onchange=()=>{live=null;step=3;manual=null;sweep();};
  function preset(backend,shots,all=false) {
    $('backend').value=backend; $('shots').value=shots; $('trial').value=0;
    step=3; live=null; manual=null; zoomed=true; mode='energy'; index=0;
    if(all) {
      Stellar.reset();$('st-suns').value=10;
      controlIndex=25;calibration();
      for(const details of document.querySelectorAll('details')) details.open=false;
    }
    sweep();
  }
  $('main-case').onclick=()=>preset('aer',4096);
  $('paper-case').onclick=()=>preset('numpy',1024);
  $('reset-all').onclick=()=>preset('aer',4096,true);
  $('inspect-fit').onclick=()=>{manual=null;zoomed=true;landscape();};
  for(const button of document.querySelectorAll('[data-step]')) button.onclick=()=>{step=+button.dataset.step;readout();};
  $('trial').onchange=$('restore').onclick=()=>{live=null;manual=null;step=3;sweep();};
  $('rerun').onclick=()=>{live=crypto.getRandomValues(new Uint32Array(1))[0];manual=null;step=3;sweep();};
  $('cr').oninput=e=>{controlIndex=+e.target.value;calibration();};
  function download(filename,data) {
    const link=document.createElement('a');
    link.download=filename;
    link.href=URL.createObjectURL(new Blob([data.map(row=>row.join(',')).join('\r\n')+'\r\n'],{type:'text/csv;charset=utf-8'}));
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(()=>URL.revokeObjectURL(link.href),3000);
  }
  $('sweep-csv').onclick=()=>download('shell-'+$('backend').value+'-'+current.shots+'.csv',
    [['source',...Object.keys(rows[0])],...rows.map(row=>[$('backend').value,...Object.values(row)])]);
  $('one-csv').onclick=()=>{
    const {x,shots}=current;
    const {theta,counts,energy,training}=single;
    const {R,V}=geometry(x), {p,T}=inspect(x,theta);
    const key=live??+$('trial').value, tag=live===null?$('backend').value:'browser';
    const extra=training?['count_zero','count_plus','count_minus']:[];
    download('shell-'+x+'-'+shots+'-'+tag+'-'+key+'.csv',[
      ['source',live===null?'repeat_index':'browser_seed','Rin_over_M','shots_per_batch','theta_rad','outcome_q3_to_q0','site','R','V','count','expected_count','T','energy','exact','probe_zero','probe_plus','probe_minus',...extra],
      ...counts.map((c,i)=>[tag,key,x,shots,theta,i.toString(2).padStart(4,'0'),i+1,R[i],V[i],c,p[i]*shots,T,energy,current.exact,...single.probes,...(training||[]).map(batch=>batch[i])])]);
  };
  async function copy(value,button) {
    try {
      await navigator.clipboard.writeText(value);
      const original=button.textContent;
      button.disabled=true;
      button.textContent=t('Copied ✓','Kopyalandı ✓');
      setTimeout(()=>{button.textContent=original;button.disabled=false;},1600);
    }catch{window.prompt(t('Copy this text','Bu metni kopyala'),value);}
  }
  $('share').onclick=()=>copy(linkTo(url,manual!==null?'landscape':live===null?'results':'counts'),$('share'));
  $('share-fit').onclick=()=>copy(linkTo(url,'landscape'),$('share-fit'));
  $('share-run').onclick=()=>copy(linkTo(url,'counts'),$('share-run'));
  $('copy').onclick=()=>copy($('commands').textContent,$('copy'));
  let frame;
  window.addEventListener('resize',()=>{
    cancelAnimationFrame(frame);
    frame=requestAnimationFrame(()=>{sweep();calibration();});
  });
  sweep();
  calibration();
})();
