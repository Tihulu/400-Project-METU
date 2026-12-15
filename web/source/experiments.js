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
  function geo(){
    const m=+$('mass').value,r=+$('radius').value, pair=m*m/(4*r);
    const side=2*r<m?t('A smaller ρ takes me farther from the throat.','ρ küçüldükçe boğazdan uzaklaşıyorum.'):2*r===m?t('This is the minimum areal radius.','Alan yarıçapı burada en küçük değerinde.'):t('A smaller ρ takes me closer to the throat until ρ = M/2.','ρ azaldıkça M/2 değerine kadar boğaza yaklaşıyorum.');
    $('branch').textContent=side+' '+t('At this mass','Bu kütlede')+' R('+number(r,2)+')'+(2*r===m?'':' = R('+number(pair,3)+')')+' = '+number(r*(1+m/(2*r))**2,3)+'.';
  }
  for(const [id,fn] of Object.entries({noise,dim:width,evolution:purity,mode:wave,omega:wave,mass:geo,radius:geo})) $(id).addEventListener('input',fn);
  $('reset').addEventListener('click',geo);
  $('throat').onclick=()=>{$('radius').value=+$('mass').value/2;$('radius').dispatchEvent(new Event('input'));};
  $('peak').onclick=()=>{$('mass').value=5;$('radius').value=.2;document.querySelector('[data-width="4"]').click();geo();};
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
    if(switches.some(b=>b.dataset.lab===name)){
      choose(name);
      $('further').scrollIntoView();
    }
  }
  switches.forEach(btn=>btn.onclick=()=>{choose(btn.dataset.lab);history.replaceState(null,'','#'+btn.dataset.lab);window.dispatchEvent(new Event('hashchange'));});
  window.addEventListener('hashchange',route);
  noise();width();purity();wave();geo();route();
})();
