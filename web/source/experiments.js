// SPDX-License-Identifier: AGPL-3.0-only
;(()=>{
  const $ = id=>document.getElementById(id);
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const number=(x,d=3)=>Number(x).toFixed(d).replace('.',tr?',':'.');
  const scientific=x=>x.toExponential(2).replace('.',tr?',':'.');
  const stats=(el,rows)=>$(el).innerHTML=rows.map(([k,v])=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>').join('');
  const slide=(el)=>{const a=$(el);a.style.setProperty('--progress',100*(a.value-a.min)/(a.max-a.min)+'%');return +a.value;};
  const line=(x1,y1,x2,y2,stroke='#333d49')=>'<line x1="'+x1+'" x2="'+x2+'" y1="'+y1+'" y2="'+y2+'" stroke="'+stroke+'"/>';
  const label=(x,y,s,anchor='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'">'+s+'</text>';
  const dot=(x,y,r=4)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="#ffbf7e"/>';
  function plot(id,data,i,lo,end){
    let out='';
    const x=k=>45+418*k/(data.length-1),y=z=>193-172*(z-lo)/(1-lo);
    for(let j=0;j<=4;j++){
      const v=lo+j*(1-lo)/4;
      out+=line(45,y(v),463,y(v)) + label(37,y(v)+5,number(v,lo===0?2:3),'end');
      out+=label(45+418*j/4,220,number(j*end/4,end===8?0:2));
    }
    out+='<polyline stroke="#ffbf7e" stroke-width="2.8" fill="none" points="'+data.map((d,k)=>x(k)+','+y(d)).join(' ')+'"/>';
    if(lo>0)out+='<path d="M45 21H463" stroke="#90c4fc" stroke-width="2" stroke-dasharray="6 4"/>';
    const px=x(i);
    $(id).innerHTML=out+line(px,193,px,y(data[i]),'#ffd2a6')+dot(px,y(data[i]),5.5);
  }
  function noise(){
    const mode=$('noise').value;
    const groups=new Map();
    const threshold=Math.PI/1600;
    for(const [kind,name,exact,fresh] of study.fits){
      if(kind!==(mode==='ideal'?'ideal':'sampled')) continue;
      if(!groups.has(name))groups.set(name,[]);
      groups.get(name).push(mode==='held'?Math.abs(fresh-Math.PI/16):exact);
    }
    const clean=mode==='ideal';
    const min=clean?-14:-5;
    const x=z=>8+(Math.max(Math.log10(Math.max(z,10**min)),min)-min)*282/(1-min);
    let html='<div class="drow labelrow"><span>'+t('Method','Yöntem')+'</span><span>'+t('Absolute error','Mutlak hata')+'</span><span>≤1%</span></div>';
    for(const [name,vals] of groups){
      const ordered=vals.slice().sort((a,b)=>a-b);
      const med=(ordered[4]+ordered[5])/2;
      html+='<div class="drow"><span>'+name+'<small>'+t('Median ','Ortanca ')+(med<.0001?scientific(med):number(med,5))+'</small></span><svg aria-hidden="true" viewBox="0 0 300 48" preserveAspectRatio="none">'+line(8,24,290,24)+line(x(threshold),0,x(threshold),48,'#87d9cd')+vals.map((z,j)=>dot(x(z),9+j%4*10,3.8)).join('')+'</svg><b>'+vals.filter(z=>z<=threshold).length+'/10</b></div>';
    }
    $('dots').innerHTML=html+'<div class="drow limits"><i></i><div class="flex spread"><span>10'+(clean?'⁻¹⁴':'⁻⁵')+'</span><span>10¹</span></div></div>';
    $('winner').textContent=clean?t('With exact expectations SLSQP had the smallest median error. Here it could resolve tiny angle changes.','Kesin beklenen değerlerle en küçük ortanca hata SLSQP’deydi. Bu koşulda çok küçük açı farklarının etkisini görebiliyordu.'):mode==='held'?t('I measured each fitted state again with 4,096 independent shots. Eight of the ten Rotosolve readouts were within 1%.','Her devreyi 4.096 yeni ölçümle yeniden değerlendirdim. On Rotosolve sonucunun sekizi %1 içinde kaldı.'):t('After training with shots, Rotosolve gave the smallest median error. All ten states were within 1% when scored exactly. This ranking belongs to this circuit and budget.','Ölçümlerle eğitimden sonra en küçük ortanca hatayı Rotosolve verdi. On durumun tamamının kesin enerjisi %1 sınırında kaldı. Bu sıralama kullandığım devre ve hesap bütçesi için geçerli.');
  }
  function width(){
    const q=slide('dim'),[n,e,res,mv]=study.sizes[q-4];
    $('qread').textContent=q;
    const size=b=>b>=2**30?number(b/2**30,2)+' GiB':b>=2**20?number(b/2**20,2)+' MiB':b>=1024?number(b/1024,1)+' KiB':b+' B';
    stats('solverstats',[[t('Dimension','Boyut'),n],['E₀(K)',number(e,9)],['ε',scientific(res)],[t('Matrix–vector products','Matris-vektör çarpımı'),mv],[t('Dense matrix','Yoğun matris'),size(8*n*n)],[t('One vector','Tek vektör'),size(8*n)]]);
  }
  function purity(){
    const time=slide('evolution');
    $('timevalue').textContent=number(time,1);
    const y=Array.from({length:81},(_,k)=>1-.5*Math.sin(Math.PI*k/80)**2);
    const i=Math.round(time*10);
    plot('pcurve',y,i,.5,8);
    stats('pureread',[[t('Left pair','Soldaki çift'),number(y[i],4)],[t('All four','Dört kübitin tamamı'),number(1,4)],[t('Return probability','Geri dönüş olasılığı'),'100%']]);
  }
  function wave(){
    const w=slide('omega'),ell=+$('mode').value;
    $('wv').textContent=number(w,2);
    const data=study.waves.filter(r=>r[1]===ell);
    const i=data.findIndex(r=>Math.abs(r[0]-w)<1e-6);
    const [, ,T,R]=data[i];
    const p=z=>z<.00001?scientific(z*100)+'%':number(z*100,4)+'%';
    plot('wcurve',[0,...data.map(r=>r[2])],i+1,0,.60);
    stats('waveread',[[t('Transmitted','Geçen'),p(T)],[t('Reflected','Yansıyan'),p(R)],['|T + R − 1|',scientific(Math.abs(T+R-1))]]);
  }
  const signs=[1,-1,1,-1];
  function pairs(){
    const pairButtons=Array.from($('pairbits').querySelectorAll('button'));
    for (const [j,btn] of pairButtons.entries()){
      btn.textContent=signs[j]===1?'+':'−';
      btn.setAttribute('aria-label','q'+(3-j)+' '+t('sign','işareti')+' '+btn.textContent);
      btn.setAttribute('aria-pressed',String(signs[j]===-1));
    }
    const units=signs.slice(1).map((right,j)=>(3+signs[j]+2*right+2*signs[j]*right)/2);
    $('paircost').innerHTML=units.map((u,j)=>'<div><small>'+['B₃₂','B₂₁','B₁₀'][j]+'</small><b class="'+(u?'cost':'zero')+'">'+(['0','π/8',null,null,'π/2'][u])+'</b></div>').join('');
    const a=units.reduce((x,y)=>x+y);
    stats('pairread',[[t('Readout','Ölçüm'),signs.map(k=>k===1?'0':'1').join('')],['⟨K⟩', (a===1?'':a)+'π/16 = '+number(a*Math.PI/16,6)], [t('Energy above the minimum','Minimumdan fark'),number((a-1)*Math.PI/16,6)]]);
  }
  $('pairmin').onclick=()=>{signs.splice(0,4,1,-1,1,-1);pairs();};
  for (const btn of $('pairbits').querySelectorAll('button')){
    btn.onclick=()=>{signs[+btn.dataset.pair]*=-1;pairs();};
  }
  function checkScan(){
    const m=$('nomass').checked?0:5, reverse=$('backscan').checked;
    const i=slide('checkr')-1, r=(i+1)/10, step=reverse?39-i:i+1;
    const exact=[], twice=[], history=[];
    let running=Math.PI/8;
    for(let n=0;n<39;n++){
      const index=reverse?38-n:n, u=(index+1)/10;
      const s=.5*(1+m/(2*u))**.25;
      exact[index]=s*Math.PI/16;
      twice[index]=s*Math.PI/8;
      running*=s;
      history[index]=running;
    }
    const names=Array.from($('checkvals').querySelectorAll('dt'),dt=>dt.firstChild.textContent);
    const colors=['#90c4fc','#87d9cd','#d8b2ff','#ffbf7e'], data=[exact,twice,history.map(e=>e/2),history];
    const format=v=>v<1e-5?scientific(v):number(v,8);
    const top=m===0 ? .20 : .50, x=k=>47+408*k/38, y=z=>197-170*z/top;
    let svg='';
    const ticks=m===0 ? 4 : 5;
    for(let n=0;n<=ticks;n++){
      const v=n*top/ticks;
      svg+=line(47,y(v),455,y(v))+label(39,y(v)+5,number(v,2),'end');
    }
    for(const k of [0,9,19,29,38])svg+=label(x(k),219,number((k+1)/10,1));
    svg+=label(16,14,'E')+label(473,219,'r')+line(x(i),19,x(i),197,'#bec9d8');
    data.forEach((values,j)=>{
      const points=values.map((z,k)=>x(k)+','+y(z)).join(' ');
      svg+='<polyline stroke="'+colors[j]+'" stroke-width="2.6" '+(j===1?'stroke-dasharray="6 4" ':j===2?'stroke-dasharray="2 4" ':'')+'fill="none" points="'+points+'"/>';
      svg+='<circle cx="'+x(i)+'" cy="'+y(values[i])+'" r="'+(6-j)+'" fill="'+colors[j]+'" stroke="#121a25" stroke-width="1.3"/>';
    });
    $('checkplot').innerHTML=svg;
    $('checkplot').setAttribute('aria-label',t('Energy against radius. ','Yarıçapa göre enerji. ')+names.map((a,j)=>a+' '+format(data[j][i])).join(', '));
    $('checkrv').textContent=number(r,1);
    $('checkr').setAttribute('aria-valuetext',number(r,1));
    const current=.5*(1+m/(2*r))**.25;
    const product=history[i]/(Math.PI/8);
    $('checkscale').textContent='k₀ = π/16  ·  sᵢ = '+number(current,6)+'  ·  ∏ sⱼ = '+format(product);
    ['five','twelve','half','loop'].forEach((key,j)=>{
      $('energy-'+key).textContent=format(data[j][i]);
    });
    $('checkwhy').textContent=m===0
      ? t('M = 0 makes s = ½ at every radius. Blue and green stay flat. Each extra step halves purple and orange.','M = 0 iken her yarıçapta s = ½. Mavi ve yeşil sabit. Mor ve turuncu her adımda yarıya iner.')
      : t('M = 5. Blue and green depend only on this radius. Purple and orange also depend on the scan order.','M = 5. Mavi ve yeşil yalnızca seçilen yarıçapa bağlı. Mor ve turuncu ayrıca tarama sırasına bağlı.');
    $('checkpath').textContent=t('Step ','Adım ')+step+'/39 · '+number(reverse?3.9:.1,1)+' → '+number(r,1)+' · '+t('Exact minima in model units.','Model birimlerinde kesin minimumlar.');
  }
  $('checkr').oninput=$('nomass').onchange=$('backscan').onchange=checkScan;
  $('checkreset').onclick=()=>{
    $('nomass').checked=$('backscan').checked=false;
    $('checkr').value=10;
    checkScan();
  };
  checkScan();
  // The saved VQE runs use M = 5 and the forward scan, independently of checkScan.
  const normButtons = document.querySelectorAll('[data-norm]');
  function readNormalization(step){
    $('norm-r').value=step;
    const d=study.normalization[slide('norm-r')-1];
    const radius=number(d.r,1), energy=x=>x<1e-5?scientific(x):number(x,8);
    $('norm-rv').textContent=radius;
    $('norm-r').setAttribute('aria-valuetext',radius);
    for(const button of normButtons)button.setAttribute('aria-pressed',String(+button.dataset.norm===step));
    $('norm-step').textContent=t('Step ','Adım ')+step+'/39 · '+number(.1,1)+' → '+radius;
    $('norm-old').textContent=energy(d.old_loop);
    $('norm-half').textContent=energy(d.half_only);
    $('norm-reset').textContent=energy(d.reset_only);
    $('norm-fixed').textContent=energy(d.fixed);
    stats('norm-vqe',[
      [t('Dense matrix','Doğrudan matris'),number(d.dense,10)],
      ['VQE · SLSQP',number(d.vqe,10)],
      [t('Absolute error','Mutlak hata'),scientific(d.abs_error)],
      [t('Energy evaluations','Enerji hesabı sayısı'),d.evaluations]
    ]);
  }
  $('norm-r').oninput=e=>readNormalization(+e.target.value);
  for(const button of normButtons)button.onclick=()=>readNormalization(+button.dataset.norm);
  readNormalization(10);
  function compare(){
    const ratio=slide('ratio'), both=$('both').checked;
    $('ratiov').textContent=number(ratio,1);
    const row=(k,x,z)=>'<tr><th scope="row">'+k+'</th><td>'+x+'</td><td>'+z+'</td></tr>';
    const r=5*ratio, r2=both?2*r:r;
    const energies=(m,u)=>Math.PI/32*(1+m/(2*u))**.25;
    const a=energies(5,r),b=energies(10,r2);
    $('ab').innerHTML='<thead><tr><th></th><th scope="col">A</th><th scope="col">B</th></tr></thead><tbody>'+
    row('M',5,10)+row('r',number(r,1),number(r2,1))+row('M/r',number(5/r),number(10/r2))+
    row('E₅',number(a,6),number(b,6))+row('E₁₂',number(2*a,6),number(2*b,6))+
    row('T<sub>H</sub>', number(1/(40*Math.PI),6), number(1/(80*Math.PI),6))+'</tbody>';
  }
  function thermal(){
    const n=$('fluxkind').value==='number',w=slide('freq');
    $('freqv').textContent=number(w,2);
    const d=study.thermal, i=Math.round(w*50)-1;
    const series=d.map(row=>row[n?2:3]),peak=series.indexOf(Math.max(...series));
    const x=z=>64+392*z/.60, ymax=n ? .005 : .0005, y=v=>192-167*v/ymax;
    let paths='';
    for(let k=0;k<=4;k++){
      const v=ymax*k/4;
      paths+=line(64,y(v),456,y(v))+label(56,y(v)+5,number(v*(n?1000:10000),2),'end');
      paths+=label(x(.15*k),217,number(.15*k,2));
    }
    paths+=label(9,12,n?'×10⁻³':'×10⁻⁴','start');
    paths+='<polyline stroke="'+(n?'#87d9cd':'#ffbf7e')+'" stroke-width="2.8" fill="none" points="'+d.map((r,j)=>x(r[0])+','+y(series[j])).join(' ')+'"/>';
    const px=x(d[peak][0]), py=y(series[peak]);
    paths+='<circle cx="'+px+'" cy="'+py+'" r="7" stroke="#fff" fill="none"/>';
    $('spec').innerHTML=paths+line(x(w),192,x(w),y(series[i]),'#ffd2a6')+dot(x(w),y(series[i]),4.5);
    const area=series.slice(1).reduce((a,v,j)=>a+.01*(v+series[j]),0);
    stats('specout',[[t('Thermal occupation','Isıl doluluk')+' nᵦ',scientific(d[i][1])],[n?'Fₙ':'w Fₙ',scientific(series[i])],[t('Peak on grid','Izgaradaki tepe'),'Mω = '+number(d[peak][0],2)],[t('Band integral','Bant integrali')+(n?' · M Ṅ':' · M² P'),scientific(area)]]);
  }
  $('ratio').oninput=$('both').onchange=compare;
  $('fluxkind').onchange=$('freq').oninput=thermal;
  pairs();compare();thermal();
  // One stored six-qubit run per frequency. Changing D is an analytic preview.
  function showPairs(){
    const row=study.pairs[Math.round(slide('pairfreq')*50)-1];
    const {w,n_vqe,n_exact,n_shots,shot_se,power_vqe}=row;
    const D=+$('cutoff').value, q=Math.exp(-8*Math.PI*w), lost=D/Math.expm1(8*Math.PI*w*D);
    $('pairw').textContent=number(w,2);
    const fmt=v=>Math.abs(v)<.0001 && v!==0 ? scientific(v) : number(v,6);
    stats('paircalc',[[t('Mean · D = ','Ortalama · D = ')+D,fmt(n_exact-lost)],
      [t('Mean · no cutoff','Ortalama · sınırsız'),fmt(n_exact)],
      [t('Relative deficit','Bağıl eksik')+' (%)',scientific(100*lost/n_exact)]]);
    stats('pairrun',[[t('Ideal mean','İdeal ortalama'),fmt(n_vqe)],
      [t('Sample mean','Örnek ortalaması'),fmt(n_shots)],
      [t('Standard error','Standart hata'),fmt(shot_se)],
      ['M Fₑ = w Fₙ',scientific(power_vqe)]]);
    const bars=Math.max(8,D), step=417/bars, y=p=>185-160*p;
    let markup='';
    for(let i=0;i<5;i++){
      const v=i/4;
      markup+=line(40,y(v),465,y(v))+label(35,y(v)+5,number(v,2),'end');
    }
    for(let n=0;n<bars;n++){
      const p=(1-q)*q**n, truncated=n<D?p/(1-q**D):0, x=42+step*(n+.5);
      markup+='<rect fill="#ffbf7e" x="'+(x-.31*step)+'" y="'+y(truncated)+'" width="'+(.62*step)+'" height="'+(160*truncated)+'" rx="2"/>';
      markup+='<circle fill="#8ad9d0" stroke="#101822" cx="'+x+'" cy="'+y(p)+'" r="4"/>';
      if(n%(bars/8)===0) markup+=label(x,207,n);
    }
    $('pairplot').innerHTML=markup+label(464,207,'n')+label(40,15,'p(n)','start');
  }
  $('pairfreq').oninput=$('cutoff').onchange=showPairs;
  showPairs();

  function sampling(){
    const row=study.sampling[slide('sqshots')];
    $('sqcount').textContent=row.shots;
    const bar=(key,caption)=>'<div class="coverage"><span>'+caption+'</span><b>'+row[key]+' / '+row.repeats+'</b><i style="width:'+100*row[key]/row.repeats+'%"></i></div>';
    $('sqbars').innerHTML=bar('sqd_full','SQD')+bar('active_full',t('After expansion','Genişletmeden sonra'));
    const fmt=x=>x<1e-14?'&lt; 10⁻¹⁴':scientific(x);
    $('sqtable').tBodies[0].innerHTML=[
      ['dim',t('Median sites','Ortanca boyut')],
      ['err',t('Median |ΔE|','Ortanca |ΔE|')],
      ['p90',t('90th pct. |ΔE|','%90 dilimi |ΔE|')],
      ['res',t('Median ‖r‖','Ortanca ‖r‖')]
    ].map(([field,name])=>'<tr><th scope="row">'+name+'</th>'+['sqd_','active_'].map(p=>'<td>'+(field==='dim'?row[p+field]:fmt(row[p+field]))+'</td>').join('')+'</tr>').join('');
  }
  $('sqshots').oninput=sampling;
  sampling();
  function geo(){
    const m=+$('mass').value,r=+$('radius').value, pair=m*m/(4*r);
    const side=2*r<m?t('A smaller ρ takes me farther from the throat.','ρ küçüldükçe boğazdan uzaklaşıyorum.'):2*r===m?t('This is the minimum areal radius.','Alan yarıçapı burada en küçük değerinde.'):t('A smaller ρ takes me closer to the throat until ρ = M/2.','ρ azaldıkça M/2 değerine kadar boğaza yaklaşıyorum.');
    $('branch').textContent=side+' '+t('At this mass','Bu kütlede')+' R('+number(r,2)+')'+(2*r===m?'':' = R('+number(pair,3)+')')+' = '+number(r*(1+m/(2*r))**2,3)+'.';
  }
  for(const [id,fn] of Object.entries({noise,dim:width,evolution:purity,mode:wave,omega:wave,mass:geo,radius:geo})) $(id).addEventListener('input',fn);
  $('reset').addEventListener('click',geo);
  $('throat').onclick=()=>{$('radius').value=+$('mass').value/2;$('radius').dispatchEvent(new Event('input'));};
  $('peak').onclick=()=>{$('mass').value=5;$('radius').value=.2;document.querySelector('[data-width="4"]').click();geo();};
  function showHamiltonian(){
    const rho=slide('h-rho'), rows=study.hamiltonian, selected=rows[Math.round(rho*10)-1];
    $('h-value').textContent=number(rho,1);
    const x=r=>62+401*r/10, y=v=>16-27*Math.log10(v);
    let chart='';
    for(let i=0;i<=7;i++){
      const yy=16+27*i;
      chart+=line(62,yy,463,yy)+label(52,yy+5,['1','10⁻¹','10⁻²','10⁻³','10⁻⁴','10⁻⁵','10⁻⁶','10⁻⁷'][i],'end');
    }
    for(const a of [0,2.5,5,7.5,10]) chart+=label(x(a),228,number(a,a%1?1:0));
    chart+='<path d="M'+x(2.5)+' 16V205" stroke="#8d9cb2" stroke-dasharray="4 4"/>';
    chart+=line(x(rho),16,x(rho),205,'#e1e6ee');
    const colors=['#ffbf7e','#c3acff','#87d9cd'];
    colors.forEach((c,i)=>{
      const points=rows.map(row=>x(row[0]).toFixed(2)+','+y(row[i+2]).toFixed(2)).join(' ');
      chart+='<polyline stroke="'+c+'" stroke-width="2.8" fill="none" points="'+points+'"/>';
      chart+='<circle cx="'+x(rho)+'" cy="'+y(selected[i+2])+'" r="5" stroke="#111923" fill="'+c+'"/>';
    });
    $('h-chart').innerHTML=chart+label(15,228,'ρ');
    stats('h-rows',[
      [t('Eq. 5 · poster','Denklem 5 · poster'),number(selected[2],8)],
      [t('Eq. 12 · Pauli','Denklem 12 · Pauli'),number(selected[3],8)],
      [t('Spatial · T₀','Uzaysal · T₀'),number(selected[4],8)],
      [t('Areal radius · R','Alan yarıçapı · R'),number(selected[1],5)],
      [t('Total · E∞','Toplam · E∞'),selected[5]===null?'—':number(selected[5],8)]
    ]);
    colors.forEach((c,i)=>$('h-rows').children[i].style.color=c);
  }
  $('h-rho').oninput=showHamiltonian;
  for(const btn of document.querySelectorAll('#h-presets button')){
    btn.onclick=()=>{$('h-rho').value=btn.dataset.rho;showHamiltonian();};
  }
  study.shell.forEach(([n],i)=>$('shell-n').add(new Option(String(n),String(i))));
  $('shell-n').onchange=()=>{
    const [,a,b]=study.shell[+$('shell-n').value];
    $('shell-compare').textContent='E(s) = '+number(a,10)+' · E(R) = '+number(b,10)+' · |Δ| = '+scientific(Math.abs(a-b));
  };
  $('shell-n').onchange();
  showHamiltonian();
  const switches=Array.from(document.querySelectorAll('[data-lab]'));
  function choose(id){
    for(const button of switches){
      const on=button.dataset.lab===id;
      button.setAttribute('aria-pressed',String(on));
      $(button.dataset.lab).hidden=!on;
    }
  }
  function route(){
    const name=location.hash.slice(1);
    if(name==='further') choose('hamiltonian');
    if(switches.some(b=>b.dataset.lab===name)){
      choose(name);
      $('further').scrollIntoView();
    }
  }
  switches.forEach(btn=>btn.onclick=()=>{choose(btn.dataset.lab);history.replaceState(null,'','#'+btn.dataset.lab);window.dispatchEvent(new Event('hashchange'));});
  window.addEventListener('hashchange',route);
  noise();width();purity();wave();geo();route();
})();
