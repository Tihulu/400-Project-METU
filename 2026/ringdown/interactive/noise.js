/* The compiled-circuit experiment uses its own seeds, scores and cost counts. */
const G4=D.gate_runs, gArms=['ancilla','vote'], gDep=[0,.001,.005], gFlip=[0,.01];
const gSeeds=Array.from({length:20},(_,i)=>501+i);
let gMode=220,gD=.001,gE=.01;
const gName=a=>a==='vote'?'Vote':'Ancilla';
const gShort=a=>a==='vote'?'Vote · 5q':'Ancilla · 3q';
const gRanges=(s,k)=>s[k+'_min']===s[k+'_max']?s[k+'_min']:s[k+'_min']+'–'+s[k+'_max'];
const gSummary=(a,d=gD,e=gE,m=gMode)=>G4.summary.find(r=>r.readout===a&&r.mode===m&&r.dep===d&&r.flip===e);
const gMatches=(r)=>r.mode===gMode&&r.dep===gD&&r.flip===gE;
const gContext=()=>gMode+' · λ = '+gD+' · '+fraction(gE,0)+' bit flips';
const gPair=()=>gArms.map(a=>gSeeds.map(s=>G4.trace[[gMode,a,gD,gE,s].join('-')]));
const gVerdict=p=>p[2]<=.01&&p[3]===gMode;
function gSymbol(i,x,y,r=3.6,fill=seriesColors[i]){
  const c=seriesColors[i];
  if(i===0)return dot(x,y,c,r,fill);
  const a=r*1.22;
  return '<polygon points="'+[[x,y-a],[x+a,y],[x,y+a],[x-a,y]].map(p=>p.join(',')).join(' ')+
    '" stroke="'+c+'" stroke-width="1.5" fill="'+fill+'"/>';
}
function gateWinPlot(){
  const [el,w]=frame('compiled-win-plot',242),left=47,cell=(w-left-6)/3;
  const x=i=>left+cell*(i+.5),y=v=>188-166*v,which=gDep.indexOf(gD);
  let html='<rect x="'+(x(which)-cell/2+2)+'" y="6" width="'+(cell-4)+'" height="209" rx="5" fill="#e2eee7"/>';
  for(const p of [0,.25,.5,.75,1]){
    html+=line(left,y(p),w-6,y(p),guide)+txt(left-7,y(p)+4,fraction(p,0),'end');
  }
  gDep.forEach((d,j)=>{
    html+=txt(x(j),208,d);
    gArms.forEach((a,i)=>{
      const s=gSummary(a,d),color=seriesColors[i],px=x(j)+(i?1:-1)*Math.min(14,cell*.17);
      html+='<g><title>'+gName(a)+' · λ = '+d+' · '+s.wins+'/20 · 95% Wilson interval '+
        fraction(s.ci_low,1)+'–'+fraction(s.ci_high,1)+'</title>'+
        line(px,y(s.ci_low),px,y(s.ci_high),color,2)+
        line(px-5,y(s.ci_low),px+5,y(s.ci_low),color,1.8)+
        line(px-5,y(s.ci_high),px+5,y(s.ci_high),color,1.8)+
        gSymbol(i,px,y(s.success_rate),j===which?5.1:3.7,j===which?color:'#fffef9')+'</g>';
    });
  });
  el.innerHTML=html+txt(w/2+18,235,'CX mixing weight λ');
  el.setAttribute('aria-label','Observed success rates for '+gMode+' with '+fraction(gE,0)+' readout flips. '+
    gDep.map(d=>'At '+d+', ancilla '+gSummary('ancilla',d).wins+' and vote '+gSummary('vote',d).wins+' out of 20').join('. '));
  $('compiled-setting').textContent=gContext();
  $('compiled-summary').innerHTML=gArms.map((a,i)=>{
    const s=gSummary(a);
    return '<div><span class="'+(i?'rust':'teal')+'">'+gName(a)+'</span><strong>'+s.wins+
      '<span> / 20</span></strong><span>'+fraction(s.success_rate,0)+' success</span>'+
      '<small>95% interval<br>'+fraction(s.ci_low,1)+'–'+fraction(s.ci_high,1)+'</small></div>';
  }).join('');
  const c=G4.contrasts.find(r=>gMatches(r)&&r.readout==='vote'&&r.other_readout==='ancilla');
  $('compiled-contrast').textContent='Vote minus ancilla gives '+diffLabel(c.delta)+
    ' percentage points. The 95% interval runs from '+diffLabel(c.low)+' to '+diffLabel(c.high)+
    (c.low<=0&&c.high>=0?', including zero.':'.');
}
function gateTables(){
  const rows=G4.summary.filter(s=>s.mode===gMode).sort((a,b)=>a.flip-b.flip||a.dep-b.dep||a.readout.localeCompare(b.readout));
  const signature=s=>[gName(s.readout),s.dep,fraction(s.flip,0)];
  $('compiled-all').innerHTML=tab(['Readout','λ','e','Wins','95% Wilson','Median ε','|ΔΩ|','|Δf| Hz','|Δτ| ms','Other'],
    rows.map(s=>[...signature(s),s.wins+'/20',fraction(s.ci_low,1)+'–'+fraction(s.ci_high,1),fraction(s.median_rel_error),
      E(s.median_abs_error),F(s.median_f_error,3),F(s.median_tau_error,4),s.wrong]));
  $('compiled-resources').innerHTML=tab(['Readout','λ','e','Qubits','Depth','CX','Median Ĉ','Wall time (s)','Shots / win'],
    rows.map(s=>[...signature(s),s.readout==='vote'?5:3,gRanges(s,'depth'),gRanges(s,'cx'),E(s.median_final_cost),
      F(s.median_seconds,2),s.shots_per_success?commas(Math.round(s.shots_per_success)):'—']));
  for(const id of ['compiled-all','compiled-resources']){
    [...$(id).querySelectorAll('tbody tr')].forEach((el,i)=>el.classList.toggle('picked',gMatches(rows[i])));
  }
  const effects=G4.contrasts.filter(r=>r.mode===gMode);
  const condition=(name,d,e)=>gName(name)+' · '+d+' · '+fraction(e,0);
  $('compiled-effects').innerHTML=tab(['First · λ · e','Second · λ · e','Δ in points','95% interval in points'],
    effects.map(r=>[condition(r.readout,r.dep,r.flip),condition(r.other_readout,r.other_dep,r.other_flip),
      diffLabel(r.delta),'['+diffLabel(r.low)+', '+diffLabel(r.high)+']']));
}
function gQuantile(values,percentile){
  const copy=values.slice().sort((a,b)=>a-b),k=percentile*(copy.length-1),lo=Math.floor(k),hi=Math.ceil(k);
  return copy[lo]+(copy[hi]-copy[lo])*(k-lo);
}
function gPolygon(points,c){
  return '<polygon points="'+points.map(p=>p.join(',')).join(' ')+'" fill="'+c+'" fill-opacity=".12"/>';
}
function gatePaths(groups,seed,t){
  const [el,w]=frame('compiled-path',242);
  const selected=groups.map(r=>r[seed]);
  const bands=groups.map(traces=>Array.from({length:11},(_,j)=>{
    const values=traces.map(seq=>100*seq[j][2]);
    return [gQuantile(values,.25),gQuantile(values,.75)];
  }));
  const [lo,hi]=logBounds([...selected.flatMap(seq=>seq.map(pt=>100*pt[2])),...bands.flat(2)]);
  const x=i=>50+(w-68)*i/10, y=v=>195-(Math.log10(v)-lo)*172/(hi-lo);
  let h='';
  for(let i=lo;i<=hi;i++){
    const v=10**i;
    h+=line(x(0),y(v),x(10),y(v),i===0?ink:guide,i===0?1.4:1,i===0?'5 3':'')+
      txt(44,y(v)+4,(i< -2?'1e'+i:v)+'%','end');
  }
  for(let j=0;j<=10;j+=2)h+=txt(x(j),214,j);
  h+=line(x(t),12,x(t),195,ink,1.2,'2 3');
  bands.forEach((band,i)=>{
    const a=band.map((v,j)=>[x(j),y(v[0])]),b=band.map((v,j)=>[x(j),y(v[1])]);
    h+=gPolygon([...a,...b.reverse()],seriesColors[i]);
  });
  selected.forEach((seq,i)=>{
    const coords=seq.map((pt,j)=>[x(j),y(100*pt[2])]);
    h+=path(coords,seriesColors[i],2,i?'6 4':'');
    coords.forEach(([px,py],j)=>{
      h+='<g><title>'+gName(gArms[i])+' · step '+j+' · ε = '+fraction(seq[j][2],4)+'</title>'+
        gSymbol(i,px,py,j===t?4.7:2.4,j===t?'#fffef9':seriesColors[i])+'</g>';
    });
  });
  el.innerHTML=h+txt(w/2+14,237,'Update');
}
function gateCloud(groups,seed,t){
  const pts=groups.map(arm=>arm.map(seq=>seq[t]));
  const [el,w]=frame('compiled-scatter',242);
  const [lo,hi]=logBounds(pts.flat().map(pt=>100*pt[2]));
  const top=4*Math.ceil(Math.max(1,...pts.flat().map(pt=>pt[4]))/4);
  const x=v=>42+(w-67)*(v-lo)/(hi-lo),y=k=>192-167*k/top;
  let html=txt(6,12,'Zeros k','start');
  for(let j=0;j<=4;j++){
    const n=j*top/4;
    html+=line(x(lo),y(n),x(hi),y(n),guide)+txt(35,y(n)+4,n,'end');
  }
  html+=ticks(lo,hi,x,192);
  const active=[];
  for(const [i,arm] of pts.entries()){
    arm.forEach((pt,j)=>{
      const px=x(Math.log10(100*pt[2])),py=y(pt[4]),highlight=j===seed;
      const shape='<g opacity="'+(highlight?1:.72)+'"><title>'+gName(gArms[i])+' · seed '+gSeeds[j]+
        ' · ε = '+fraction(pt[2],4)+' · k = '+pt[4]+'</title>'+
        (highlight?dot(px,py,ink,7.3,'#fffef9'):'')+gSymbol(i,px,py,highlight?3.7:2.5)+'</g>';
      if(highlight)active.push(shape);else html+=shape;
    });
  }
  el.innerHTML=html+active.join('')+txt(w/2+9,237,'Relative error ε');
}
function gateReplay(){
  const groups=gPair(),seed=+$('compiled-seed').value-501,t=+$('compiled-step').value;
  const selected=groups.map(seq=>seq[seed][t]);
  $('compiled-caption').textContent=gContext()+' · Qiskit Aer density matrix · preconditioned paired differences · 1,566,720 shots per run. Seed '+gSeeds[seed]+' labels two independent simulations.';
  $('compiled-position').textContent=t+'/10 · '+commas(156672*t)+' shots per run';
  $('compiled-step').setAttribute('aria-valuetext',$('compiled-position').textContent);
  gatePaths(groups,seed,t);gateCloud(groups,seed,t);
  $('compiled-point').innerHTML=tab(['Readout','Zeros k','k / S','Ĉ','f (Hz)','τ (ms)','ε','Nearest','Target'],
    selected.map((pt,i)=>{
      const v=hz({u:pt[0],v:pt[1]});
      return [gShort(gArms[i]),pt[4],fraction(pt[4]/9216,4),E(4*pt[4]/9216),
        F(v.f,4),F(v.tau,5),fraction(pt[2],3),pt[3],gVerdict(pt)?'Inside':'Outside'];
    }));
  const missed=groups.map(g=>g.filter(seq=>!gVerdict(seq[t])).length);
  $('compiled-observation').textContent='At step '+t+', '+missed[0]+' of 20 single-bit runs and '+missed[1]+
    ' of 20 vote runs lie outside the target. Each k counts decoded zeros from a separate monitor. The optimizer uses the probe counts alone to choose updates.';
}
function gateProbes(){
  const a=$('compiled-probe').value,ix=gArms.indexOf(a),color=seriesColors[ix];
  const get=d=>G4.probes.find(s=>s.mode===gMode&&s.readout===a&&s.dep===d&&s.flip===gE);
  const rec=get(gD),clean=get(0),scale=(clean.snr/rec.snr)**2;
  const marks=Array.from({length:8},(_,j)=>{
    const p=rec['p'+(j+1)+'_plus'],q=rec['p'+(j+1)+'_minus'];
    const sd=Math.sqrt((p*(1-p)+q*(1-q))/9216);
    return {d:p-q,s:sd};
  });
  const bound=Math.ceil(1e4*Math.max(...marks.map(m=>Math.abs(m.d)+m.s)))/1e4;
  const [el,w]=frame('compiled-probe-plot',264);
  const x=v=>34+(v+bound)*(w-60)/(2*bound);
  let html=line(x(0),5,x(0),216,ink,1.3,'4 3');
  for(const z of [-bound,0,bound])html+=txt(x(z),234,F(z*1000,1));
  marks.forEach((v,j)=>{
    const y=16+26*j,l=x(v.d-v.s),r=x(v.d+v.s);
    html+=txt(2,y+4,'d'+(j+1),'start')+
      '<g><title>Direction '+(j+1)+' · d = '+E(v.d)+' · σ = '+E(v.s)+'</title>'+
      line(l,y,r,y,color,2)+line(l,y-4,l,y+4,color,1.4)+line(r,y-4,r,y+4,color,1.4)+
      gSymbol(ix,x(v.d),y,3.8)+'</g>';
  });
  el.innerHTML=html+txt(w/2+6,258,'Probability difference × 1,000');
  $('compiled-probe-info').textContent=gContext()+' · Qiskit Aer · exact density matrix · no sampled shots.';
  $('compiled-resolution').textContent='R = '+F(rec.snr,3)+'. The typical contrast is '+E(rec.signal_rms)+
    ' and the corresponding sampling error is '+E(rec.noise_rms)+' in probability units.';
  $('compiled-match').textContent=gD?
    'Matching the zero-mixing value R = '+F(clean.snr,3)+' would require about '+commas(Math.round(9216*scale))+
    ' shots per probe ('+F(scale,2)+'×). This is an analytic estimate. The searches used 9,216 shots per probe.':
    'With λ = 0 the reference and selected condition coincide, so the matching budget is 9,216 shots per probe.';
}
function gateBudget(){
  const score=s=>s.cosine_q25===null?'—':F(s.median_cosine,3)+' ['+F(s.cosine_q25,3)+', '+F(s.cosine_q75,3)+']';
  $('compiled-budget').innerHTML=tab(['Mode','λ','Shots per probe','Predicted RMS','Measured E','Median cosine [IQR]','Undefined'],
    G4.budget.map(s=>[s.mode,s.dep,commas(s.shots),E(s.expected_rms),E(s.empirical_rms),score(s),s.undefined]));
  const results=[220,221].map(m=>{
    const ref=G4.budget.find(r=>r.mode===m&&r.dep===.001&&r.shots===9216);
    const extra=G4.budget.find(r=>r.mode===m&&r.new_shots);
    return 'For '+m+', increasing the shots per probe from 9,216 to '+commas(extra.shots)+
      ' changed the measured RMS contrast error from '+E(ref.empirical_rms)+' to '+E(extra.empirical_rms)+'.';
  });
  $('compiled-budget-result').textContent=results.join(' ');
}
function gateConclusions(){
  const scores=(m,d)=>gSummary('ancilla',d,.01,m).wins+'/20 for a single bit and '+
    gSummary('vote',d,.01,m).wins+'/20 for a vote';
  const contrasts=G4.contrasts.filter(c=>c.dep>0&&c.readout!==c.other_readout);
  const uncertain=contrasts.filter(c=>c.low<=0&&c.high>=0);
  $('gate-conclusion').innerHTML='<h3>Voting under gate noise</h3>'+
    '<p>With 1% readout flips and ideal gates, the 220 success counts were '+scores(220,0)+
    '. The 221 counts were '+scores(221,0)+'. At λ = 0.001 the two readouts tied within each mode, with '+
    gSummary('vote',.001,.01,220).wins+' successes in 20 runs for 220 and '+gSummary('vote',.001,.01,221).wins+
    ' in 20 for 221. Equal counts in these small groups leave room for differences in the underlying rates.</p>'+
    '<p>At nonzero CX mixing, '+uncertain.length+' of '+contrasts.length+
    ' unadjusted 95% intervals for vote minus ancilla included zero. The measurements do not establish a consistent benefit from voting under this noise model. The extra bits can correct one flipped measurement, but a disturbance before readout can change the outcome all three bits carry.</p>'+
    '<p>The <a href="#probe-followup">higher-budget check</a> reduced sampling error at the first update for both modes. Whether those budgets improve the final frequency remains open.</p>';
}
function showGateSearch(){
  gateWinPlot();gateTables();gateReplay();gateProbes();
}
function initGateSearch(){
  if(!params.has('compiled-mode'))params.set('compiled-mode','1');
  if(!params.has('compiled-flip'))params.set('compiled-flip','1');
  if(!params.has('compiled-dep'))params.set('compiled-dep','1');
  gMode=220+tog('compiled-mode',i=>{gMode=220+i;showGateSearch()});
  gE=gFlip[tog('compiled-flip',i=>{gE=gFlip[i];showGateSearch()})];
  gD=gDep[tog('compiled-dep',i=>{gD=gDep[i];showGateSearch()})];
  $('compiled-seed').innerHTML=gSeeds.map(s=>choice(s,s)).join('');
  $('compiled-seed').value='501';
  $('compiled-seed').onchange=$('compiled-step').oninput=gateReplay;
  $('compiled-probe').onchange=gateProbes;
  gateBudget();gateConclusions();showGateSearch();
}
