/* The crossed design is an independent cohort. All plotted trials use archived measurements. */
const A5=D.allocation;
const A5arms=[
  ['dense','uniform','Dense · uniform',teal,''],
  ['dense','adaptive','Dense · adaptive','#5055a1','5 3'],
  ['compact','uniform','Compact · uniform','#85590a',''],
  ['compact','adaptive','Compact · adaptive',rust,'5 3']
];
const A5seeds=Array.from({length:20},(_,i)=>701+i);
let aMode=220,aDep=.001,aPick=3,aEncoder=2;
function aKey(i,seed){
  const [encoding,allocation]=A5arms[i];
  return [aMode,encoding,allocation,aDep,seed].join('-');
}
function aSchedule(i,seed){
  const packed=A5.schedule[aKey(i,seed)];
  return Array.from({length:10},(_,step)=>{
    if(step===0||A5arms[i][1]==='uniform')return Array(8).fill(9216);
    const first=packed[step-1];
    return [...first,73728-first.reduce((x,y)=>x+y,0)];
  });
}
function aCondition(r){return r.mode===aMode&&r.dep===aDep}
function aResults(){
  return A5arms.map(([a,b])=>A5.summary.find(r=>aCondition(r)&&r.encoding===a&&r.allocation===b));
}
function aIndex(r,other=false){
  const key=other?'other_':'';
  return A5arms.findIndex(([a,b])=>r[key+'encoding']===a&&r[key+'allocation']===b);
}
function aComparisons(){
  const rows=A5.contrasts.filter(aCondition);
  return [[1,0,'Schedule · dense'],[3,2,'Schedule · compact'],[2,0,'Circuit · uniform'],
    [3,1,'Circuit · adaptive'],[3,0,'Both changes']].map(([a,b,label])=>
    ({a,b,label,...rows.find(r=>aIndex(r)===a&&aIndex(r,true)===b)}));
}
function designScores(){
  const scores=aResults(),contrasts=aComparisons();
  scores.forEach((s,i)=>{
    const [encoding,allocation,name,color]=A5arms[i];
    const button=$(encoding+'-'+allocation);
    button.setAttribute('aria-label',name+' · '+s.wins+' of '+s.n+' successes · 95% Wilson interval '+
      fraction(s.ci_low,1)+' to '+fraction(s.ci_high,1)+' · median relative error '+fraction(s.median_rel_error));
    button.innerHTML='<span class="score">'+s.wins+'<span> / '+s.n+'</span></span>'+
      '<span class="rate-bar" aria-hidden="true" style="color:'+color+'">'+
      '<span class="ci" style="left:'+fraction(s.ci_low,6)+';width:'+fraction(s.ci_high-s.ci_low,6)+'"></span>'+
      '<span class="estimate" style="left:'+fraction(s.success_rate,6)+'"></span></span>'+
      '<span class="small">ε '+fraction(s.median_rel_error)+'</span>';
  });
  $('dense-count').textContent=scores[0].cx_min+' CX';
  $('compact-count').textContent=scores[2].cx_min+' CX';
  const s=scores[aPick];
  $('design-result').textContent=aMode+' · λ = '+aDep+' · '+A5arms[aPick][2]+'. This setting reached the target in '+
    s.wins+' of 20 runs ('+fraction(s.success_rate,0)+', 95% interval '+fraction(s.ci_low,1)+'–'+
    fraction(s.ci_high,1)+'). Its median relative error was '+fraction(s.median_rel_error)+'. '+
    (s.allocation==='adaptive'?'The median budget share for the two frequency directions was '+fraction(s.median_spectral_share,1)+' of all probe shots, compared with 25% under uniform allocation.':'Uniform allocation gives every probe 9,216 shots.');
  const [el,w]=frame('design-effects',250);
  const x=v=>18+(v+1)*(w-36)/2;
  let h='';
  contrasts.forEach((s,i)=>{
    const color=i===4?rust:teal, y=33+i*43;
    h+=txt(1,y-14,s.label,'start')+txt(w-1,y-14,diffLabel(s.delta)+' pp','end')+
      line(x(-1),y,x(1),y,guide)+line(x(0),y-10,x(0),y+10,ink,1.3,'3 2')+
      line(x(s.low),y,x(s.high),y,color,2.1)+line(x(s.low),y-4,x(s.low),y+4,color,1.5)+
      line(x(s.high),y-4,x(s.high),y+4,color,1.5)+
      '<g><title>'+s.label+' · '+diffLabel(s.delta)+' pp ['+diffLabel(s.low)+', '+diffLabel(s.high)+']</title>'+
      dot(x(s.delta),y,color,i===4?4.7:3.9,i===4?color:'#fffef9')+'</g>';
  });
  for(const z of [-1,-.5,0,.5,1])h+=txt(x(z),234,100*z);
  el.innerHTML=h;
  el.setAttribute('aria-label','Observed changes in percentage points for '+aMode+' at λ = '+aDep+'. '+
    contrasts.map(s=>s.label+' '+diffLabel(s.delta)).join('. '));
  $('design-scores').innerHTML=tab(['Setting','Wins','95% Wilson','ε','|ΔΩ|','|Δf| Hz','|Δτ| ms','Other'],
    scores.map((s,i)=>[A5arms[i][2],s.wins+'/20',fraction(s.ci_low,1)+'–'+fraction(s.ci_high,1),
      fraction(s.median_rel_error),E(s.median_abs_error),F(s.median_f_error,3),F(s.median_tau_error,4),s.wrong]));
  $('design-costs').innerHTML=tab(['Setting','CX','Depth','Shots per side','D7–8 share','Aer jobs','Time (s)','Shots / win'],
    scores.map((s,i)=>[A5arms[i][2],gRanges(s,'cx'),gRanges(s,'depth'),gRanges(s,'probe_shots'),
      fraction(s.median_spectral_share,1),s.median_jobs,F(s.median_seconds,2),
      s.shots_per_success?commas(Math.round(s.shots_per_success)):'—']));
  $('design-intervals').innerHTML=tab(['First','Second','Δ in points','95% interval in points'],
    contrasts.map(s=>[A5arms[s.a][2],A5arms[s.b][2],diffLabel(s.delta),
      '['+diffLabel(s.low)+', '+diffLabel(s.high)+']']));
  for(const id of ['design-scores','design-costs']){
    [...$(id).querySelectorAll('tbody tr')].forEach((el,i)=>el.classList.toggle('picked',i===aPick));
  }
}
function designPath(runs,step){
  $('design-legend').innerHTML=A5arms.map(([a,b,label,color,dash],i)=>
    '<span style="color:'+color+'"><i style="border-top-width:'+(i===aPick?4:2)+'px;border-top-style:'+
    (dash?'dashed':'solid')+'"></i>'+label+'</span>').join('');
  const [el,w]=frame('design-path',270),[lo,hi]=logBounds(runs.flatMap(rs=>rs.map(pt=>100*pt[2])));
  const x=i=>48+(w-64)*i/10,y=v=>221-(v-lo)*201/(hi-lo);
  let html='';
  for(let i=lo;i<=hi;i++)html+=line(x(0),y(i),x(10),y(i),i===0?ink:guide,i===0?1.4:1,i===0?'5 3':'')+
    txt(41,y(i)+4,(i< -2?'1e'+i:10**i)+'%','end');
  for(let k=0;k<=10;k+=2)html+=txt(x(k),241,k);
  html+=line(x(step),8,x(step),221,ink,1.25,'2 3');
  const order=[0,1,2,3].filter(i=>i!==aPick).concat(aPick);
  for(const i of order){
    const focus=i===aPick,[,,label,color,dash]=A5arms[i],rs=runs[i];
    const pts=rs.map((p,j)=>[x(j),y(Math.log10(100*p[2]))]);
    html+='<g opacity="'+(focus?1:.6)+'">'+path(pts,color,focus?3:1.75,dash);
    pts.forEach(([px,py],j)=>{
      html+='<g><title>'+label+' · step '+j+' · ε = '+fraction(rs[j][2],4)+'</title>'+
        dot(px,py,color,focus?3.5:2.1,focus?color:'#fffef9')+'</g>';
    });
    html+='</g>';
    if(focus)html+=dot(...pts[step],ink,6.6,'#fffef9')+dot(...pts[step],color,3.8,color);
  }
  el.innerHTML=html+txt(w/2+12,264,'Update');
}
function aShade(shots){
  const value=Math.log2(shots/9216);
  const f=Math.min(1,Math.abs(value)/2);
  const start=[235,237,226],end=value<0?[25,95,142]:[168,65,28];
  return 'rgb('+end.map((v,i)=>Math.round(start[i]*(1-f)+v*f)).join(',')+')';
}
function schedulePlot(schedule,step){
  const [el,w]=frame('allocation-map',270),interval=(w-88)/10;
  const x=j=>27+interval*j,y=i=>21+25*i;
  const selected=schedule[step-1];
  let h=txt(w-1,12,'Shots','end');
  for(let i=0;i<8;i++){
    h+=txt(1,y(i)+16,'D'+(i+1),'start')+txt(w-1,y(i)+16,commas(selected[i]),'end');
    for(let j=0;j<10;j++){
      const n=schedule[j][i];
      h+='<rect x="'+(x(j)+1)+'" y="'+(y(i)+1)+'" width="'+(interval-2)+'" height="23" rx="2" fill="'+aShade(n)+'">'+
        '<title>Update '+(j+1)+' · D'+(i+1)+' · '+commas(n)+' per sign</title></rect>';
    }
  }
  for(let j=0;j<10;j++)h+=txt(x(j+.5),241,j+1);
  h+='<rect x="'+x(step-1)+'" y="19" width="'+interval+'" height="204" rx="3" stroke="'+ink+'" stroke-width="2.1" fill="none"/>';
  el.innerHTML=h+txt(x(5),264,'Update');
  el.setAttribute('aria-label','Shots per sign at update '+step+', directions 1 through 8. '+selected.join(', ')+'.');
  el.onclick=ev=>{
    const rect=el.getBoundingClientRect();
    const j=Math.floor(((ev.clientX-rect.left)*w/rect.width-27)/interval);
    if(j>=0&&j<=9){$('design-step').value=j+1;designReplay()}
  };
  const lastTwo=selected[6]+selected[7];
  $('design-spend').textContent='At update '+step+', D7 and D8 receive '+commas(2*lastTwo)+' of 147,456 probe shots ('+
    fraction(lastTwo/73728,1)+'). These two QR directions can change u and v as well as the state. The remaining 9,216 shots measure the monitor.';
  $('design-dose').innerHTML=tab(['Step',...selected.map((_,j)=>'D'+(j+1)),'Per sign'],
    schedule.map((row,j)=>[j+1,...row.map(commas),commas(row.reduce((x,y)=>x+y,0))]));
  [...$('design-dose').querySelectorAll('tbody tr')].forEach((el,j)=>el.classList.toggle('picked',step===j+1));
}
function designReplay(){
  const seed=+$('design-seed').value,step=+$('design-step').value;
  const runs=A5arms.map((_,i)=>A5.trace[aKey(i,seed)]);
  $('design-position').textContent=step+'/10 · '+commas(step*156672)+' shots used';
  $('design-step').setAttribute('aria-valuetext',$('design-position').textContent);
  $('design-caption').textContent=aMode+' · λ = '+aDep+' · 1% readout flips · '+A5arms[aPick][2]+' · seed '+seed+
    ' · five qubits · Qiskit Aer density matrix · preconditioned paired differences · 1,566,720 shots.';
  designPath(runs,step);schedulePlot(aSchedule(aPick,seed),step);
  $('design-points').innerHTML=tab(['Setting','Monitor k','Ĉ','f (Hz)','τ (ms)','ε','Nearest','Target'],
    runs.map((seq,i)=>{
      const p=seq[step],v=hz({u:p[0],v:p[1]});
      return [A5arms[i][2],p[4],E(4*p[4]/9216),F(v.f,4),F(v.tau,5),fraction(p[2],3),p[3],
        p[3]===aMode&&p[2]<=.01?'Inside':'Outside'];
    }));
  [...$('design-points').querySelectorAll('tbody tr')].forEach((el,i)=>el.classList.toggle('picked',i===aPick));
}
function encoderDiagram(){
  const enc=['dense','full','flag'],names=['Dense','Full SVD','Compact'];
  const checks=enc.map(encoding=>A5.checks.find(x=>x.mode===aMode&&x.encoding===encoding));
  const rec=checks[aEncoder];
  const el=$('encoder-picture');
  const label=(x,y,text)=>'<text x="'+x+'" y="'+y+'">'+text+'</text>';
  const box=(x,y,w,h,t)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="5"/>'+label(x+w/2,y+h/2,t);
  let html='<path d="M66 31H317M66 83H317M66 149H386"/>'+
    label(30,31,'q₁')+label(30,83,'q₀')+label(32,149,'q₂ |0⟩')+
    label(368,56,'Discard')+box(314,126,108,46,'Vote');
  if(aEncoder===0){
    html+=box(92,9,183,161,'Dense unitary');
  }else{
    html+=box(78,9,55,96,'V†')+box(159,9,46,96,'j')+
      '<path d="M182 105V126"/>'+box(137,126,90,46,'Rᵧ(αⱼ)');
    if(aEncoder===1)html+=box(244,9,55,96,'U');
  }
  const descriptions=[
    'The dense three-qubit unitary has T/2 as its flag-zero block. Both system qubits are discarded after the encoding.',
    'The four-way rotation uses j, the two-qubit basis index. The final U restores the literal block T/2 before the vote.',
    'The compact circuit omits U because we discard q₁ and q₀. The rotation angle still depends on the basis index j. The vote uses q₂ and two fresh qubits.'
  ];
  el.innerHTML=html;el.setAttribute('aria-label',descriptions[aEncoder]);
  $('encoder-text').textContent=descriptions[aEncoder];
  $('encoder-stats').innerHTML=[['Encoder CX',rec.encoder_cx],['Total CX',rec.cx],['Depth',rec.depth]].map(([k,v])=>
    '<div><b>'+v+'</b><small>'+k+'</small></div>').join('');
  $('encoder-total').textContent='Mode '+aMode+' · 6 preparation CX + '+rec.encoder_cx+' encoding CX + 2 vote CX = '+rec.cx+' controlled-X gates.';
  $('encoder-checks').innerHTML=tab(['Mode','Encoder','Block error','Gram error','Probability error'],
    checks.map((r,j)=>[aMode,names[j],E(r.literal_error),E(r.gram_error),E(r.probability_error)]));
  $('encoder-stress').innerHTML=tab(['Mode','CX mixing λ',...names],[0,.001,.005].map(d=>
    [aMode,d,...enc.map(c=>F(A5.check_stress.find(r=>r.dep===d&&r.mode===aMode&&r.encoding===c).z_9216,4))]));
}
function allocationView(){
  designScores();designReplay();encoderDiagram();
}
function allocationConclusion(){
  $('geometry-check').innerHTML=tab(['Mode','Adaptive','Geometry only','Δ in points','95% interval in points'],
    D.geometry.contrasts.map(c=>{
      const primary=A5.summary.find(r=>r.mode===c.mode&&r.dep===.001&&r.encoding==='compact'&&r.allocation==='adaptive');
      const control=D.geometry.summary.find(r=>r.mode===c.mode);
      return [c.mode,primary.wins+'/20',control.wins+'/20',diffLabel(c.delta),
        '['+diffLabel(c.low)+', '+diffLabel(c.high)+']'];
    }));
  const pick=(mode,dep,index)=>A5.summary.find(r=>r.mode===mode&&r.dep===dep&&aIndex(r)===index);
  const hits=(mode,dep,index)=>pick(mode,dep,index).wins+'/20';
  const difference=(mode,dep,a,b)=>{
    const row=A5.contrasts.find(r=>r.mode===mode&&r.dep===dep&&aIndex(r)===a&&aIndex(r,true)===b);
    return diffLabel(row.delta)+' points ['+diffLabel(row.low)+', '+diffLabel(row.high)+']';
  };
  const away=A5.contrasts.filter(s=>s.low>0||s.high<0).length;
  $('allocation-conclusion').innerHTML='<h3>Which changes helped?</h3>'+
    '<p>With ideal CX gates and 1% readout flips, the dense circuit recovered 220 in '+hits(220,0,0)+
    ' uniform runs and '+hits(220,0,1)+' adaptive runs. The difference was '+difference(220,0,1,0)+
    '. For 221, both schedules reached '+hits(221,0,0)+' with the dense circuit.</p>'+
    '<p>At λ = 0.001, switching from dense uniform to compact adaptive changed success for 220 from '+
    hits(220,.001,0)+' to '+hits(220,.001,3)+' ('+difference(220,.001,3,0)+'). For 221 it went from '+
    hits(221,.001,0)+' to '+hits(221,.001,3)+' ('+difference(221,.001,3,0)+'). Only '+away+
    ' of the 20 unadjusted 95% intervals excluded zero. The results leave considerable uncertainty about which change helps across settings.</p>'+
    '<p>The compact encoder saves 11 CX gates in each starting circuit. It relies on classical singular value decomposition. Equal shot counts do not imply equal classical cost.</p>';
}
function initAllocation(){
  for(const [id,index] of [['design-dep',1],['design-grid',3],['encoder-pick',2]]){
    if(!params.has(id))params.set(id,String(index));
  }
  aMode=220+tog('design-mode',i=>{aMode=220+i;allocationView()});
  aDep=.001*tog('design-dep',i=>{aDep=.001*i;allocationView()});
  aEncoder=tog('encoder-pick',i=>{aEncoder=i;encoderDiagram()});
  aPick=tog('design-grid',i=>{
    aPick=i;
    $('design-trial').value=String(i);
    $('encoder-pick').querySelectorAll('button')[i<2?0:2].onclick();
    designScores();designReplay();
  });
  $('design-trial').value=String(aPick);
  $('design-trial').onchange=()=>$('design-grid').querySelectorAll('button')[+$('design-trial').value].onclick();
  $('design-seed').innerHTML=A5seeds.map(s=>choice(s,s)).join('');
  $('design-seed').value='701';
  $('design-seed').onchange=$('design-step').oninput=designReplay;
  allocationConclusion();allocationView();
}
