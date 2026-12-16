/* Fresh independent runs. Classification uses saved scores at the last iterate. */
const R=D.replication, Sdata=D.strain;
const arms={
  ancilla:['Ancilla',3,'QR · ideal readout'],
  pauli:['Pauli',2,'QR · ideal readout'],
  identity:['No QR',3,'Identity scaling · ideal readout'],
  flip:['Flips',3,'QR · 1% readout errors'],
  vote:['Vote',5,'QR · 1% per measured bit']
};
const comparisons={
  'ancilla-pauli':'The same classically preconditioned probes use either an ancilla outcome or a weighted sum over nine Pauli bases.',
  'ancilla-identity':'Removing QR changes the probe directions and updates. Both methods keep the original gain and step limits.',
  'ancilla-flip':'A 1% symmetric flip probability makes a measured zero possible even at a perfect root.',
  'vote-flip':'Two extra qubits and two additional CX gates protect the measured bit with a majority vote.',
  'ancilla-vote':'Compare ideal single-bit readout with three noisy bits decoded by majority vote. All gates here are ideal.'
};
const armName=k=>arms[k][0], armQ=k=>arms[k][1]+'q', diffLabel=x=>(x>0?'+':'')+F(100*x,1);
const seriesColors=[teal,rust];
let repMode=220, strainEvent='GW250114', strainSite='H1', stressFlip=.01;
function armPair(){return $('contrast').value.split('-')}
function armSummary(arm,m=repMode){return R.summary.find(r=>r.arm===arm&&r.mode===m)}
function runTrace(arm){
  return R.trace[[repMode,arm,$('rep-seed').value].join('-')];
}
function effects(){
  const pair=armPair(), rows=R.contrasts.filter(r=>r.mode===repMode);
  const selected=rows.find(r=>r.a===pair[0]&&r.b===pair[1]);
  $('rep-meta').textContent=repMode+' · χ = 0.68 · 68.4 M☉ · Qiskit Aer · paired finite differences · 1,566,720 shots per run · seeds 301–348. The first 240 runs stay separate.';
  $('rep-scores').innerHTML=pair.map((k,i)=>{
    const a=armSummary(k),color=seriesColors[i];
    return '<div><div class="line" style="color:'+color+'"><b>'+armName(k)+' · '+armQ(k)+'</b><strong>'+a.wins+' / 48</strong></div>'+
      '<div class="grid"><div style="background:'+color+';width:'+fraction(a.success_rate,6)+'"></div></div>'+
      '<small>'+arms[k][2]+' · '+fraction(a.success_rate,1)+' success<br>95% interval '+fraction(a.ci_low,1)+'–'+fraction(a.ci_high,1)+' · median ε '+fraction(a.median_rel_error)+'</small></div>';
  }).join('');
  $('rep-choice').textContent=comparisons[$('contrast').value];
  const [el,w]=frame('rep-effects',242),x=d=>16+(d+1)*(w-32)/2;
  let html=line(x(0),16,x(0),218,'#4e6465',1,'3 3');
  rows.forEach((s,i)=>{
    const color=s===selected?teal:'#60767b', y=32+43*i;
    html+=txt(2,y-14,armName(s.a)+' − '+armName(s.b),'start')+
      txt(w-2,y-14,diffLabel(s.delta)+' pp','end')+
      line(x(-1),y,x(1),y,guide)+line(x(s.low),y,x(s.high),y,color,s===selected?3.7:2)+
      line(x(s.low),y-4,x(s.low),y+4,color,1.5)+line(x(s.high),y-4,x(s.high),y+4,color,1.5)+
      dot(x(s.delta),y,color,s===selected?5:3.5,s===selected?teal:'#fffef9');
  });
  for(const d of [-1,-.5,0,.5,1])html+=txt(x(d),235,d*100);
  el.innerHTML=html;
  $('rep-effect-text').textContent=armName(selected.a)+' − '+armName(selected.b)+' gives '+diffLabel(selected.delta)+
    ' points. The interval spans '+diffLabel(selected.low)+' to '+diffLabel(selected.high)+' points'+
    (selected.low<=0&&selected.high>=0?', including zero.':'.');
  $('rep-table').innerHTML=tab(['Method','Qubits','Wins','95% interval','ε','|ΔΩ|','|Δf| Hz','|Δτ| ms','Other','Time (s)'],
    Object.keys(arms).map(k=>{
      const s=armSummary(k);
      return [armName(k),arms[k][1],s.wins+'/'+s.n,fraction(s.ci_low,1)+'–'+fraction(s.ci_high,1),
        fraction(s.median_rel_error),E(s.median_abs_error),F(s.median_f_error,3),F(s.median_tau_error,4),s.wrong,F(s.median_seconds,3)];
    }));
}
function repReplay(){
  const pair=armPair(), n=+$('rep-step').value, runs=pair.map(runTrace);
  const [el,w]=frame('rep-path',236), x=k=>49+k*(w-65)/10;
  const [lo,hi]=logBounds(runs.flatMap(rs=>rs.map(r=>100*r[2])));
  const y=v=>189-172*(v-lo)/(hi-lo);
  let html='';
  for(let i=lo;i<=hi;i++)html+=line(x(0),y(i),x(10),y(i),i===0?ink:guide,i===0?1.4:1,i===0?'4 3':'')+
    txt(41,y(i)+4,(10**i)+'%','end');
  for(let i=0;i<=10;i+=2)html+=txt(x(i),208,i);
  html+=txt(w/2+14,231,'Checkpoint')+line(x(n),9,x(n),189,ink,1.3,'2 3');
  runs.forEach((rs,i)=>{
    const coords=rs.map((r,j)=>[x(j),y(Math.log10(100*r[2]))]);
    html+=path(coords,seriesColors[i],2.2,i?'6 4':'');
    coords.forEach(([px,py],j)=>{
      html+='<g><title>'+armName(pair[i])+' · step '+j+' · ε '+fraction(rs[j][2],4)+'</title>'+
        dot(px,py,seriesColors[i],j===n?5:2.6,j===n?'#fffef9':seriesColors[i])+'</g>';
    });
  });
  el.innerHTML=html;
  $('rep-pos').textContent=n+'/10 · '+commas(n*156672)+' shots';
  $('rep-step').setAttribute('aria-valuetext',$('rep-pos').textContent);
  $('rep-path-key').innerHTML=pair.map((a,i)=>'<span class="'+(i?'rust alt':'teal')+'"><i></i>'+armName(a)+' · '+armQ(a)+'</span>').join('');
  $('rep-seed-info').textContent='Relative complex error · '+repMode+' · seed '+$('rep-seed').value+
    ' · paired finite differences · Qiskit Aer · 1,566,720 shots per method. Seed labels index independent runs.';
  const summary=pair.map((a,i)=>{
    const [u,v,error,nearest,monitor]=runs[i][n], p=hz({u,v});
    const k=!n||a==='pauli'?'—':commas(monitor);
    const cost=!n?'—':E(a==='pauli'?monitor:4*monitor/9216);
    return [F(p.f,4),F(p.tau,5),fraction(error,3),nearest,k,cost,
        nearest===repMode&&error<=.01?'Inside':'Outside'];
  });
  $('rep-point').innerHTML=tab(['Quantity',...pair.map(armName)],
    ['f (Hz)','τ (ms)','ε','Nearest','Zeros k','Ĉ','1% target'].map((l,i)=>[l,summary[0][i],summary[1][i]]));
  $('rep-explain').textContent=n?'The monitor reports Ĉ = 4k/9,216 for the ancilla or vote. Pauli uses a weighted sum of measured parities. A zero estimate can occur outside the target.':'The shared starting point has no measurement. The first three recurrence equations supply the initial state angles.';
  voteChart(n);
}
function voteChart(n){
  const [el,w]=frame('vote-plot',248);
  $('vote-info').textContent='Qiskit Aer · five qubits · paired finite differences · '+repMode+
    ' · seed '+$('rep-seed').value+' · checkpoint '+n+' · '+(n?'9,216 shots · 1% flips per bit.':'no shots.');
  if(!n){
    el.innerHTML=txt(w/2,120,'No monitor at initialization');
    $('vote-summary').textContent='Move the checkpoint slider to inspect a measured state.';
    return;
  }
  const row=runTrace('vote')[n],bins=row[5],k=row[4],x=v=>41+(w-98)*v/4;
  let html='';
  for(let i=0;i<=4;i++)html+=line(x(i),7,x(i),213,guide)+txt(x(i),234,commas(10**i));
  bins.forEach((count,i)=>{
    const y=20+26*i,zero=[0,1,2,4].includes(i),color=zero?teal:rust;
    html+=txt(1,y+4,i.toString(2).padStart(3,'0'),'start')+txt(w-2,y+4,commas(count),'end');
    if(count){
      const p=x(Math.log10(count));
      html+=line(x(0),y,p,y,color,3)+dot(p,y,color,3.8,zero?teal:'#fffef9');
    }
  });
  el.innerHTML=html;
  $('vote-summary').innerHTML='<b class="teal">'+commas(k)+' voted zeros</b> and <b class="rust">'+
    commas(9216-k)+' voted ones</b> give Ĉ = '+E(4*k/9216)+'. Bit order is q₄q₃q₂.';
}
function comparisonView(){
  effects();repReplay();stressView();timings();
}
function initReplication(){
  if(!params.has('rep-mode'))params.set('rep-mode','1');
  repMode=220+tog('rep-mode',i=>{repMode=220+i;comparisonView()});
  $('contrast').onchange=comparisonView;
  $('rep-seed').innerHTML=Array.from({length:48},(_,i)=>choice(301+i,301+i)).join('');
  $('rep-seed').value='301';
  $('rep-step').oninput=$('rep-seed').onchange=repReplay;
  $('gate-flip').onchange=()=>{stressFlip=+$('gate-flip').value;stressView()};
  strainEvent=tog('strain-event',i=>{strainEvent=i?'GW150914':'GW250114';strainView()})?'GW150914':'GW250114';
  strainSite=tog('strain-site',i=>{strainSite=i?'L1':'H1';strainView()})?'L1':'H1';
  $('strain-t').oninput=strainView;
  $('fit-det').onchange=$('fit-time').onchange=$('fit-size').onchange=profileView;
  const hitPair=k=>[220,221].map(m=>armSummary(k,m).wins+'/48').join(' and ');
  $('replication-conclusion').innerHTML='<h3>Independent replication</h3><p>At 1,566,720 shots per run, the ideal three-qubit ancilla search succeeded in '+hitPair('ancilla')+
    ' runs for 220 and 221, respectively. Pauli gave '+hitPair('pauli')+
    '. Without QR preconditioning, the ancilla results were '+hitPair('identity')+'. These results depend on the chosen step sizes and local starts.</p><p>With independent 1% readout errors, the single-bit circuit reached '+hitPair('flip')+
    ' successes. The five-qubit vote reached '+hitPair('vote')+
    '. These trials assume ideal gates. The <a href="#rep-extra">fixed-state calculation</a> and <a href="#gate-search">compiled search</a> isolate different consequences of gate noise.</p>';
  comparisonView();strainView();
}
function strainView(){
  profileView();
  const m=strainEvent,d=strainSite,j=d==='H1'?1:2,idx=+$('strain-t').value;
  const raw=Sdata.trace[m],sample=raw[idx],isRow=t=>t.event===m&&t.detector===d;
  const report=Sdata.summary.find(isRow),controls=Sdata.controls.filter(isRow);
  $('strain-caption').textContent=m+' · '+d+' · GPS '+report.gps+' · off-source RMS units · 35–350 Hz';
  $('strain-reading').textContent=F(sample[0],3)+' ms · '+F(sample[j],3)+' RMS';
  $('strain-t').setAttribute('aria-valuetext',$('strain-reading').textContent);
  const [el,w]=frame('strain-trace',255),x=t=>35+(w-56)*(t+125)/250;
  const span=2*Math.ceil(Math.max(...raw.map(t=>Math.abs(t[j])))/2),y=v=>111-v*93/span;
  let html='';
  for(const z of [-span,-span/2,0,span/2,span])html+=line(x(-125),y(z),x(125),y(z),z===0?ink:guide)+txt(28,y(z)+4,z,'end');
  for(const t of [-100,-50,0,50,100])html+=txt(x(t),224,t);
  html+=txt(w/2+6,249,'Time (ms)')+path(raw.map(t=>[x(t[0]),y(t[j])]),teal,1.65)+
    line(x(sample[0]),14,x(sample[0]),208,rust,1.5,'5 3')+dot(x(sample[0]),y(sample[j]),rust,4.2,rust);
  el.innerHTML=html;
  const [p,W]=frame('strain-controls',255),X0=t=>29+(W-48)*(t+4)/8;
  const max=Math.ceil(Math.max(report.ratio,...controls.map(t=>t.ratio))+.1),Y0=v=>204-v*185/max;
  html='';
  for(let z=0;z<=max;z++)html+=line(X0(-4),Y0(z),X0(4),Y0(z),z===1?ink:guide,1,z===1?'4 3':'')+
    txt(21,Y0(z)+4,z,'end');
  for(const t of [-4,-2,0,2,4])html+=txt(X0(t),224,t);
  html+=txt(W/2+6,249,'Window offset (s)');
  for(const z of controls)html+='<g><title>'+z.offset_s+' s · '+F(z.ratio,3)+'</title>'+dot(X0(z.offset_s),Y0(z.ratio),teal,3.2,'#fffef9')+'</g>';
  html+=line(X0(0),Y0(0),X0(0),Y0(report.ratio),rust,1.3)+dot(X0(0),Y0(report.ratio),rust,5,rust)+
    txt(X0(0),Y0(report.ratio)-12,F(report.ratio)+'×');
  p.innerHTML=html;
  $('strain-ratio').textContent='The event window has '+F(report.ratio,3)+' times the median control power. '+
    report.exceedances+' of '+report.controls+' controls reached that value.';
}
function timings(){
  const rows=R.classical.filter(r=>r.mode===repMode);
  $('timing-table').innerHTML=tab(['Mode','Method','Median ms','IQR ms','Evaluations','|ΔΩ|','f (Hz)','τ (ms)'],
    rows.map(r=>[r.mode,r.method==='bfgs'?'BFGS · 2q':'Determinant',F(r.median_ms,3),
      F(r.q25_ms,3)+'–'+F(r.q75_ms,3),r.nfev,E(r.abs_error),F(r.f,6),F(r.tau,6)]));
}
function stressView(){
  const rows=R.stress.filter(r=>r.mode===repMode&&r.flip===stressFlip);
  const [el,w]=frame('gate-plot',220);
  const x=v=>50+(w-75)*v/.005;
  const max=Math.max(...rows.map(r=>r.z_9216))*1.12,min=Math.min(0,...rows.map(r=>r.z_9216));
  const y=v=>172-(v-min)*154/(max-min);
  let html='';
  for(let i=0;i<5;i++){
    const v=min+(max-min)*i/4;
    html+=line(x(0),y(v),x(.005),y(v),guide)+txt(42,y(v)+4,F(v,2),'end');
  }
  for(const z of [0,.001,.005])html+=txt(x(z),191,z);
  for(const [i,key] of ['ancilla','vote'].entries()){
    const s=rows.filter(r=>r.readout===key).sort((a,b)=>a.dep-b.dep),color=seriesColors[i];
    html+=path(s.map(r=>[x(r.dep),y(r.z_9216)]),color,2.1,i?'6 4':'');
    for(const r of s)html+='<g><title>'+key+' · λ = '+r.dep+' · '+F(r.z_9216,4)+' SD</title>'+
      dot(x(r.dep),y(r.z_9216),color,i?4.8:3.3,i?'none':color)+'</g>';
  }
  $('stress-meta').textContent='Mode '+repMode+' · separation in standard deviations · exact populations · no sampled shots · '+fraction(stressFlip,0)+' independent readout flips.';
  $('gate-table').innerHTML=tab(['Circuit','λ','Depth','CX','p fit','p detuned','Gap','SD units'],rows.map(r=>
    [armName(r.readout),r.dep,r.depth,r.cx,F(r.p_fit,6),F(r.p_detuned,6),E(r.gap),F(r.z_9216,3)]));
  el.innerHTML=html+txt(w/2+12,216,'CX depolarization λ');
}
function profileView(){
  const detector=$('fit-det').value, duration=+$('fit-size').value,delay=+$('fit-time').value;
  const rows=Sdata.profile.filter(r=>r.detector===detector);
  const chosen=rows.find(r=>r.delay===delay&&r.samples===duration),sizes=[64,128,256];
  const colors=[teal,rust,'#5055a1'];
  $('fit-key').innerHTML=sizes.map((s,i)=>'<span style="color:'+colors[i]+'"><i></i>'+
    (s*1000/4096)+' ms</span>').join('');
  for(const k of ['f','gamma']){
    const ref=D.observations.find(r=>r.model==='one mode'&&r.quantity===k);
    const [el,w]=frame('fit-'+k,222);
    const low=Math.min(...rows.map(r=>r[k]),ref.low),high=Math.max(...rows.map(r=>r[k]),ref.high);
    const x=t=>42+(t-6)*(w-62)/14,y=v=>174-(v-low)*149/(high-low);
    let html='<rect x="42" y="'+y(ref.high)+'" width="'+(w-62)+'" height="'+
      (y(ref.low)-y(ref.high))+'" fill="#dfeee6"/>';
    for(let i=0;i<=4;i++){
      const v=Math.round(low+(high-low)*i/4);
      html+=line(x(6),y(v),x(20),y(v),guide)+txt(34,y(v)+4,v,'end');
    }
    for(const t of [6,10.5,15,20])html+=txt(x(t),193,t);
    html+=line(x(delay),11,x(delay),178,ink,1,'4 3');
    for(const s of sizes){
      const color=colors[sizes.indexOf(s)];
      for(const row of rows.filter(r=>r.samples===s)){
        html+='<g><title>'+row.duration_ms+' ms · delay '+row.delay+' · '+row[k]+'</title>'+
          dot(x(row.delay),y(row[k]),color,s===duration?4:3,s===duration?color:'#fffef9')+'</g>';
      }
    }
    el.innerHTML=html+dot(x(chosen.delay),y(chosen[k]),ink,7.3,'none')+
      dot(x(chosen.delay),y(chosen[k]),colors[sizes.indexOf(duration)],4,colors[sizes.indexOf(duration)])+
      txt(w/2+10,216,'Delay after peak (tM)');
  }
  $('fit-report').textContent=(detector==='network'?'H1 + L1':detector)+' · '+chosen.duration_ms+' ms window, '+
    F(chosen.delay_ms,4)+' ms after the peak. The best grid point gives '+chosen.f+' Hz and γ = '+
    chosen.gamma+' s⁻¹, or τ = '+F(chosen.tau,3)+' ms.'+(chosen.edge?' This estimate is on the grid boundary.':'');
  $('fit-summary').innerHTML=tab(['Window (ms)','f (Hz)','γ (s⁻¹)','τ (ms)','G','Highest control G','Controls ≥ G'],
    rows.filter(r=>r.delay===delay).map(r=>[r.duration_ms,r.f,r.gamma,F(r.tau,3),F(r.gain,2),F(r.largest_control,2),r.exceedances+'/22']));
}
