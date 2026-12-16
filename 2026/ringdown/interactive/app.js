/* Each tuple is a recorded iterate. Values used for scoring were computed after optimization. */
const X=D.experiment, keys=['pauli','ancilla','adaptive','spsa'];
const desc={
  pauli:{name:'Pauli',short:'Pauli',color:'#006957',q:2,opt:'paired FD',dash:'6 3'},
  ancilla:{name:'Ancilla',short:'Ancilla',color:'#a64124',q:3,opt:'paired FD',dash:''},
  adaptive:{name:'Adaptive',short:'Adaptive',color:'#5055a1',q:3,opt:'paired FD',dash:'2 2'},
  spsa:{name:'SPSA',short:'SPSA',color:'#885505',q:3,opt:'SPSA',dash:'8 3 2 3'}
};
const guide='#d5dfd9';
let target=0,total=1;
function unpack(row){
  return Object.fromEntries(X.fields.map((k,i)=>[k,row[i]]));
}
function endpoint(run){return unpack(run.trace.at(-1))}
function hz(point){
  const tM=68.4*4.9254909476412675e-6;
  return {f:point.u/(2*Math.PI*tM),gamma:point.v/tM,tau:1000*tM/point.v};
}
function fraction(x,n=2){return F(100*x,n)+'%'}
function choice(value,label){return '<option value="'+value+'">'+label+'</option>'}
function marker(k,detail=true){
  const d=desc[k];
  return '<span style="color:'+d.color+'"><i style="border-top-style:'+(d.dash?'dashed':'solid')+'"></i>'+d.name+
    (detail?' · '+d.q+'q'+(k==='spsa'?' ancilla':' '+d.opt):'')+'</span>';
}
function config(){
  const m=220+target, b=total?1566720:97920, e=+$('readout').value;
  const match=r=>r.mode===m&&r.budget===b&&r.noise===e;
  const summaries=keys.map(k=>X.summary.find(r=>match(r)&&r.method===k)).filter(Boolean);
  return {m,b,e,summary:summaries,runs:X.runs.filter(match),ref:X.baseline.find(r=>r.mode===m)};
}
function logBounds(values){
  return [Math.floor(Math.log10(Math.min(.99,...values))),Math.ceil(Math.log10(Math.max(1.01,...values)))];
}
function ticks(low,high,x,y=0){
  let s='';
  const thin=x(high)-x(low)<(high-low)*40;
  for(let i=low;i<=high;i++){
    s+=line(x(i),8,x(i),y,i===0?'#39464e':guide,i===0?1.4:1,i===0?'4 3':'');
    if(thin&&i!==0&&i!==high&&i!==low)continue;
    s+=txt(x(i),y+18,(i< -2?'1e'+i:10**i)+'%');
  }
  return s;
}
function drawDistributions(c){
  const {summary,runs}=c, h=summary.length*43+42;
  const [el,w]=frame('wins',h), [dots,z]=frame('distribution',h);
  const x=p=>67+(w-119)*p;
  const [lo,hi]=logBounds(runs.map(r=>100*endpoint(r).rel_error));
  const x2=v=>67+(z-90)*(v-lo)/(hi-lo), dx=v=>x2(Math.log10(v*100));
  let a='',b=ticks(lo,hi,x2,h-27);
  for(const p of [0,.5,1]){
    a+=line(x(p),8,x(p),h-27,guide)+txt(x(p),h-9,fraction(p,0));
  }
  summary.forEach((s,i)=>{
    const y=30+43*i,k=s.method,d=desc[k], label=txt(0,y+4,d.short,'start');
    a+=label+line(x(s.ci_low),y,x(s.ci_high),y,d.color,2.4)
      +line(x(s.ci_low),y-5,x(s.ci_low),y+5,d.color,1.5)
      +line(x(s.ci_high),y-5,x(s.ci_high),y+5,d.color,1.5)
      +dot(x(s.success_rate),y,d.color,4.7,d.color)+txt(w-2,y+4,s.wins+'/'+s.n,'end');
    b+=label+line(67,y,z-23,y,guide);
    const separate=runs.filter(r=>r.method===k).sort((a,b)=>a.seed-b.seed);
    separate.forEach((r,j)=>{
      const v=endpoint(r).rel_error;
      b+='<g><title>Seed '+r.seed+' · '+fraction(v,4)+'</title>'+
        dot(dx(v),y+(j%5-2)*5,d.color,2.7,'#fffef9')+'</g>';
    });
    const mid=dx(s.median_rel_error);
    b+=line(mid,y-16,mid,y+16,d.color,3);
  });
  el.innerHTML=a;
  dots.innerHTML=b;
}
function performance(c){
  const {summary,runs,ref,m,b,e}=c;
  const start=unpack(runs[0].trace[0]);
  $('setting').textContent='Qiskit Aer · '+m+' · χ = 0.68 · 68.4 M☉ · '+commas(b)+' shots per run · seeds 101–112. '+
    (e?'1% independent symmetric readout flips on every measured bit. No mitigation or gate noise. Only the two uniform paired methods were run.':
     'Ideal gates and readout. The bit-flip test is available at the larger budget.');
  $('methods').innerHTML=summary.map(r=>marker(r.method)).join('')+'<span>FD = preconditioned finite differences</span>';
  const items=summary.map(s=>[desc[s.method].name,s.wins+'/'+s.n,
     fraction(s.ci_low,1)+'–'+fraction(s.ci_high,1),s.wrong,
     F(s.median_f_error,3),F(s.median_tau_error,4),E(s.median_abs_error),
     fraction(s.median_rel_error)+' ['+F(100*s.q25_rel_error)+'–'+F(100*s.q75_rel_error)+']',F(s.median_seconds,3)]);
  items.push(['BFGS · 2q','—','—','—',E(Math.abs(ref.f-ref.f_ref)),E(Math.abs(ref.tau-ref.tau_ref)),
    E(ref.abs_error),E(100*ref.abs_error/Math.hypot(ref.u_ref,ref.v_ref))+'%',F(ref.seconds,3)]);
  $('comparison').innerHTML=tab(['Method','Wins','95% interval','Other','|Δf| Hz','|Δτ| ms','|ΔΩ|','ε [%] · median [IQR]','Time (s)'],items);
  const a=summary.find(s=>s.method==='ancilla'), p=summary.find(s=>s.method==='pauli');
  const alt=X.summary.find(s=>s.mode===m&&s.method==='ancilla'&&s.noise===0&&(e?s.budget===b:s.budget!==b));
  $('outcome').textContent='The initial error for '+m+' is '+fraction(start.rel_error)+'. Median ε finishes at '+
    fraction(a.median_rel_error)+' for uniform ancilla and '+fraction(p.median_rel_error)+' for Pauli. '+
    (e?'With ideal readout at this budget, uniform ancilla had '+alt.wins+' successes out of 12. A symmetric flip rate e changes p₀ to e + (1 − 2e)p₀.':
      'At '+commas(alt.budget)+' shots, uniform ancilla finishes at '+fraction(alt.median_rel_error)+' with '+alt.wins+' successes out of 12.');
  $('diagnostic-table').innerHTML=tab(['Method','Reached','Lost','Final','k = 0','Zero and missed','Shots / success'],summary.map(s=>{
    const row=X.diagnostics.find(t=>t.mode===m&&t.method===s.method&&t.noise===e&&t.budget===b);
    return [desc[row.method].name,row.ever,row.lost,row.success,row.zero??'—',row.zero_failed??'—',
      row.shots_per_observed_success?commas(Math.round(row.shots_per_observed_success)):'—'];
  }));
  drawDistributions(c);
}
function convergence(c,chosen,seed,step){
  const histories=c.summary.map(s=>{
    const run=c.runs.find(r=>r.seed===seed&&r.method===s.method);
    return {method:s.method,trace:run.trace.map(unpack)};
  });
  const selected=histories.find(r=>r.method===chosen);
  const point=selected.trace[step];
  const [el,w]=frame('trajectory',264);
  const [lo,hi]=logBounds(histories.flatMap(t=>t.trace.map(v=>v.rel_error*100)));
  const x=s=>55+(w-85)*s/c.b,y=v=>210-(v-lo)*188/(hi-lo);
  const xy=v=>[x(v.shots),y(Math.log10(v.rel_error*100))];
  let h='';
  for(let j=lo;j<=hi;j++){
    h+=line(55,y(j),w-30,y(j),j===0?'#324950':guide,j===0?1.5:1,j===0?'4 4':'')+
      txt(48,y(j)+4,(j< -2?'1e'+j:10**j)+'%','end');
  }
  for(const frac of (w<410?[0,.5,1]:[0,.25,.5,.75,1])){
    const t=c.b*frac;
    h+=line(x(t),17,x(t),210,guide)+txt(x(t),230,commas(t));
  }
  h+=txt(w/2+12,256,'Cumulative shots')+line(x(point.shots),9,x(point.shots),210,ink,1.4,'1 3');
  histories.sort((a,b)=>Number(a.method===chosen)-Number(b.method===chosen));
  for(const t of histories){
    const focus=t.method===chosen,d=desc[t.method];
    h+='<g opacity="'+(focus?1:.53)+'">'+path(t.trace.map(xy),d.color,focus?2.7:1.75,d.dash);
    t.trace.forEach((v,j)=>{
      h+='<g><title>'+d.name+' · step '+j+' · '+commas(v.shots)+' shots · ε '+fraction(v.rel_error,4)+'</title>'+
        dot(...xy(v),d.color,focus?3.5:2,focus?d.color:'#fffef9')+'</g>';
    });
    h+='</g>';
  }
  h+=dot(...xy(point),ink,6.4,'#fffef9')+dot(...xy(point),desc[chosen].color,3,desc[chosen].color);
  el.innerHTML=h;
  return point;
}
function inspect(c,run,point,step){
  const a=run.method!=='pauli', stats=hz(point), d=desc[run.method];
  $('position').textContent=step+'/10 · '+commas(point.shots)+' shots';
  $('step').setAttribute('aria-valuetext',$('position').textContent);
  $('monitor-kind').textContent=d.name+' · '+(step?'monitor '+step:'initial state');
  const S=point.eval_shots;
  $('monitor-number').textContent=step?(a?commas(point.k)+' / '+commas(S):'Ĉ = '+E(point.cost)):'Before shots';
  $('monitor-equation').textContent=!step?'Ω₀ = '+F(point.u)+' − '+F(point.v)+'i':
    a?'p̂₀ = '+fraction(point.k/S,4)+' · Ĉ = '+E(point.cost):'Ĉ = ∑ cₚ ⟨P⟩sample';
  $('monitor-details').textContent=!step?'Initial angles come from three recurrence rows. No monitor measurement at this step.':
    a?'Measured zeros k out of S shots. Ĉ = 4k/S. '+(c.e?'Readout flips bias this estimate.':
       point.k===0?'For this batch only, a one-sided 95% upper limit on C is 4(1 − 0.05^(1/S)) = '+E(4*(1-.05**(1/S)))+'.':'The monitor estimates the current cost using this batch alone.'):
      'Each of nine settings gets '+commas(S/9)+' shots. The weighted Pauli sum can be negative.';
  const verdict=point.nearest!==c.m?'Nearer '+point.nearest:point.rel_error<=.01?'Within 1%':'Outside 1%';
  $('point-report').innerHTML='<div class="read-line">'+
    [['Frequency',F(stats.f,4)+' Hz'],['Damping time',F(stats.tau,5)+' ms'],
    ['Relative error ε',fraction(point.rel_error,3)],['Score',verdict]]
    .map(([k,v])=>'<div class="line"><span>'+k+'</span><b>'+v+'</b></div>').join('')+'</div>';
  $('parameters').textContent='Ω = '+F(point.u,8)+' − '+F(point.v,8)+'i. Angles in radians · '+
    ['a','b','c','p','q','r'].map(k=>k+' = '+F(point[k],7)).join(' · ');
  $('raw-monitor').innerHTML=!step?'':a?tab(['Outcome','Count','Fraction'],[
      ['0',commas(point.k),fraction(point.k/S,4)],['1',commas(S-point.k),fraction(1-point.k/S,4)]]):
    tab(['Setting','00','01','10','11'],X.bases.map((k,i)=>[k,...point.pauli_counts.slice(i*4,4*i+4).map(commas)]));
}
function replay(){
  const c=config(), k=$('method').value, seed=+$('seed').value, step=+$('step').value;
  const run=c.runs.find(r=>r.seed===seed&&r.method===k), d=desc[k];
  $('replay-info').textContent='Relative error ε · Qiskit Aer · '+c.m+' · '+commas(c.b)+' shots · '+
    (c.e?'1% readout flips':'ideal readout')+' · '+d.name+' uses '+run.queries+' cost queries and '+commas(run.circuits)+' circuits. '+(k==='adaptive'?'The shots respond to monitor counts.':commas(c.b/170)+' shots per query.');
  $('replay-key').innerHTML=c.summary.map(r=>marker(r.method)).join('');
  const point=convergence(c,k,seed,step);
  inspect(c,run,point,step);
  const rs=c.runs.filter(r=>r.method===k).sort((a,b)=>a.seed-b.seed);
  $('endpoints').innerHTML=tab(['Seed','f (Hz)','τ (ms)','ε','Nearest','Success','Time (s)'],rs.map(r=>{
    const pt=endpoint(r),v=hz(pt);
    return [r.seed,F(v.f,4),F(v.tau,5),fraction(pt.rel_error,3),pt.nearest,r.success?'Yes':'No',F(r.seconds,3)];
  }));
  [...$('endpoints').querySelectorAll('tbody tr')].forEach((el,i)=>el.classList.toggle('picked',rs[i].seed===seed));
}
function eventComparison(c,secondary=false){
  const source=secondary?X.second_event:D.observations.filter(r=>r.mode===c.m&&r.model!=='pSEOBNR');
  const box=secondary?'second-bars':'event-models',prefix=secondary?'gw15-':'gw25-';
  const titles={f:'Frequency · Hz',gamma:'Damping rate · s⁻¹',tau:'Lifetime · ms'};
  if(!secondary)$('fixed-info').textContent=c.m+' · '+(c.m===220?'late one-mode fit':'early two-mode fit with shared Kerr parameters')+
    ' · 68.4 M☉ · χ = 0.68 · 2q BFGS, Qiskit Statevector, zero shots · Qiskit Aer, '+commas(c.b)+' shots per run · '+
    (c.e?'1% readout flips':'ideal readout')+'. Pauli uses two qubits. All ancilla variants use three. Uniform and adaptive paired updates use finite differences.';
  $(box).innerHTML=source.map(d=>
    '<div><h3>'+titles[d.quantity]+'</h3><svg class="chart" role="img" aria-label="'+
    (secondary?'GW150914':'GW250114')+' credible interval with theory and simulated estimates of '+titles[d.quantity]+
    '" id="'+prefix+d.quantity+'"></svg><small>Published median '+d.median+' ['+interval(d)+'] '+d.unit.replace('s^-1','s⁻¹')+'</small></div>').join('');
  for(const d of source){
    const q=d.quantity, rows=[
      {label:secondary?'Published':'LVK',v:d.median,lo:d.low,hi:d.high,color:teal},
      {label:'qnm',v:secondary?d.ref:c.ref[q+'_ref'],color:ink},
      {label:'BFGS',v:secondary?d.vqe:c.ref[q],color:'#5a6572'}
    ];
    if(!secondary)for(const r of c.summary){
      const def=desc[r.method];
      rows.push({label:def.name,v:r['median_'+q],lo:r['q25_'+q],hi:r['q75_'+q],color:def.color});
    }
    const a=Math.min(...rows.map(r=>r.lo??r.v)),b=Math.max(...rows.map(r=>r.hi??r.v));
    const height=rows.length*32+46;
    const [el,w]=frame(prefix+q,height),left=69,right=w-60,x=k=>left+6+(right-left-12)*(k-a)/(b-a);
    let html='<rect x="'+x(d.low)+'" y="9" width="'+(x(d.high)-x(d.low))+'" height="'+(height-40)+'" fill="#e1efe6"/>';
    for(const [i,r] of rows.entries()){
      const y=26+32*i, digits=q==='tau'?3:2;
      html+=line(left,y,right,y,'#bfcfc7',.8)+txt(1,y+4,r.label,'start')+txt(w-2,y+4,F(r.v,digits),'end');
      if(r.lo!=null)html+=line(x(r.lo),y,x(r.hi),y,r.color,2.4)+line(x(r.lo),y-4,x(r.lo),y+4,r.color,1.4)+line(x(r.hi),y-4,x(r.hi),y+4,r.color,1.4);
      html+='<g><title>'+r.label+' · '+F(r.v,6)+(r.lo!=null?' ['+F(r.lo,3)+', '+F(r.hi,3)+']':'')+'</title>'+
        dot(x(r.v),y,r.color,4,i===0?'#fffef9':r.color)+'</g>';
    }
    for(const v of (right-left<135?[a,b]:[a,(a+b)/2,b])){
      html+=txt(x(v),height-9,F(v,q==='tau'?2:1));
    }
    el.innerHTML=html;
  }
}
function renderExperiment(){
  const c=config();
  const old=$('method').value;
  const options=c.summary.map(s=>s.method);
  if($('method').dataset.options!==options.join(',')){
    $('method').innerHTML=options.map(k=>choice(k,desc[k].name)).join('');
    $('method').dataset.options=options.join(',');
    $('method').value=options.includes(old)?old:'ancilla';
  }
  performance(c);
  replay();
  eventComparison(c);
  eventComparison(c,true);
  if($('progress').open)medianProgress();
}
function setBudget(i){
  total=i;
  if(!i)$('readout').value='0';
  $('readout').disabled=!i;
}
function initExperiment(){
  if(!params.has('total'))params.set('total','1');
  if(!params.has('target'))params.set('target','1');
  target=tog('target',i=>{target=i;renderExperiment()});
  setBudget(tog('total',i=>{setBudget(i);renderExperiment()}));
  $('readout').onchange=renderExperiment;
  $('progress').ontoggle=()=>{if($('progress').open)medianProgress()};
  $('method').onchange=$('seed').onchange=$('step').oninput=replay;
  const seeds=[...new Set(X.runs.map(r=>r.seed))].sort((a,b)=>a-b);
  $('seed').innerHTML=seeds.map(s=>choice(s,s)).join('');
  $('seed').value=String(seeds[0]);
  $('circuit-table').innerHTML=tab(['Mode','Readout','Setting','Qubits','Depth','CX'],X.resources.map(r=>
    [r.mode,r.readout,r.basis,r.qubits,r.depth,r.cx]));
  renderExperiment();
}
function medianProgress(){
  const c=config();
  const finite=c.summary.map(s=>{
    const seq=X.progress.filter(r=>r.mode===c.m&&r.method===s.method&&r.noise===c.e&&r.budget===c.b);
    return {...desc[s.method],points:seq.sort((a,b)=>a.step-b.step).map(r=>[r.median_shots,100*r.median_rel_error])};
  });
  const exact=X.bfgs.filter(r=>r[0]===c.m).map(r=>[r[1],100*r[2]]);
  $('progress-info').textContent='Qiskit Aer · '+c.m+' · '+commas(c.b)+' shots per run · '+(c.e?'1% readout flips':'ideal readout')+' · 12 seeds.';
  $('progress-key').innerHTML=c.summary.map(r=>marker(r.method)).join('');
  $('bfgs-info').textContent='Two qubits · BFGS · Qiskit Statevector · zero shots · '+c.m+' · '+c.ref.nit+' iterations · '+c.ref.nfev+' cost evaluations.';
  for(const [id,series,span,axis] of [
    ['progress-plot',finite,c.b,'Cumulative shots'],
    ['bfgs-plot',[{points:exact,color:ink,dash:''}],c.ref.nit,'Iterations']
  ]){
    const [el,w]=frame(id,255);
    const [a,b]=logBounds(series.flatMap(t=>t.points.map(p=>p[1])));
    const x=t=>58+(w-90)*t/span, y=v=>207-190*(v-a)/(b-a);
    let html='';
    for(let i=a;i<=b;i++){
      html+=line(58,y(i),w-32,y(i),i===0?ink:guide,1,i===0?'3 3':'');
      html+=txt(52,y(i)+4,(i< -2?'1e'+i:10**i)+'%','end');
    }
    for(const f of (w<410?[0,.5,1]:[0,.25,.5,.75,1])){
      const v=Math.round(span*f);
      html+=line(x(v),14,x(v),207,guide)+txt(x(v),225,commas(v));
    }
    for(const t of series){
      const xy=t.points.map(([i,v])=>[x(i),y(Math.log10(v))]);
      html+=path(xy,t.color,1.9,t.dash);
      xy.forEach(([px,py],j)=>{
        html+='<g><title>'+axis+' '+commas(t.points[j][0])+' · ε '+E(t.points[j][1])+'%</title>'+
          dot(px,py,t.color,series.length===1?1.6:2.6,t.color)+'</g>';
      });
    }
    el.innerHTML=html+txt(w/2+10,249,axis);
  }
}
