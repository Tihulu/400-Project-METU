// SPDX-License-Identifier: AGPL-3.0-only
// Compact classical sampler of the same disjoint-pair and product circuits.
// The shaded sweeps always come from the Python simulations.
;(() => {
  'use strict';
  const $ = id => document.getElementById('ms-'+id);
  const tr = document.documentElement.lang === 'tr';
  const t = (en, tur) => tr ? tur : en;
  const tau = Math.PI/2;
  const seq = n => Array.from({length:n}, (_,i)=>i);
  const sum = a => a.reduce((x,y)=>x+y, 0);
  const scores = seq(16).map(k => {
    const [a,b,c,d] = seq(4).map(j=>1-2*((k>>j)&1));
    return 9+d+3*c+3*b+2*a+2*(a*b+b*c+c*d);
  });
  const nfmt = (v,places=5) => {
    const str = v!==0 && Math.abs(v)<10**(-places) ? v.toExponential(2) : v.toFixed(places);
    return tr ? str.replace('.',',') : str;
  };
  const average = (counts, field, target) => sum(counts.map((n,k) =>
    n * (field ? k : target*scores[k]/2))) / sum(counts);
  // Mulberry32 gives a repeatable demonstration, independent of Aer seeds.
  function randomSource(seed) {
    return () => {
      let x = seed = (seed+0x6d2b79f5)|0;
      x = Math.imul(x ^ x>>>15, x | 1);
      x ^= x + Math.imul(x ^ x>>>7, x | 61);
      return ((x ^ x>>>14)>>>0)/4294967296;
    };
  }
  function simulate(row, field, seed) {
    const rand = randomSource(seed), N=row.shots;
    const flip = () => rand() < row.error ? -1 : 1;
    const sign = mean => rand() < (1+mean)/2 ? 1 : -1;
    const best = (center,plus,minus) => {
      const a=center-(plus+minus)/2, b=(plus-minus)/2;
      return Math.hypot(a,b) < 1e-14 ? 0 : Math.atan2(-b,-a);
    };
    if (field) {
      // XX, YY and Z are three independent global settings. In Z the
      // identical latent pair bits get independent detector flips.
      const fit = j => {
        const u=row.q ** (2**j/2), z=(1-u*u)/(1+u*u), x=2*u/(1+u*u);
        const initial=(2*rand()-1)*tau;
        function cost(offset) {
          const s=Math.sin(initial+offset), c=Math.cos(initial+offset);
          let pair=0, singles=0, parity=0;
          for(let k=0;k<N;k++) {
            pair += sign(s)*flip()*flip() - sign(-s)*flip()*flip();
            const latent=sign(c), a=latent*flip(), b=latent*flip();
            parity += a*b;
            singles += a+b;
          }
          return .75-(parity+z*singles+x*pair)/(4*N);
        }
        return initial + best(cost(0),cost(tau),cost(-tau));
      };
      const means=seq(3).map(j=>Math.cos(fit(j)));
      const counts=Array(8).fill(0);
      for(let i=0;i<N;i++) {
        let n=0;
        for(let j=0;j<3;j++) if(sign(means[j])*flip()<0) n|=1<<j;
        counts[n]++;
      }
      return counts;
    }
    const angles=seq(4).map(()=>(rand()-.5)*Math.PI/4);
    function read() {
      const spins=angles.map(Math.sin), counts=Array(16).fill(0);
      for(let i=0;i<N;i++) {
        let k=0;
        for(let j=0;j<4;j++) if(sign(spins[j])<0) k|=1<<j;
        counts[k]++;
      }
      return counts;
    }
    for (const j of [0,2,1,3]) {
      const initial=angles[j];
      const energy=d => {
        angles[j]=initial+d;
        return average(read(), false, row.exact);
      };
      angles[j]=initial+best(energy(0),energy(tau),energy(-tau));
    }
    return read();
  }

  const root = document.getElementById('measurements');
  const input = new URL(location.href).searchParams;
  const clamp = (x,lo,hi) => Math.min(hi,Math.max(lo,x));
  const integer = (key,def,lo,hi) => {
    const v=input.get('ms'+key);
    return v && Number.isInteger(+v) ? clamp(+v,lo,hi) : def;
  };
  let field = input.get('msView')!=='particle';
  const index = {field:integer('W',5,0,29), particle:integer('R',9,0,38)};
  const active = () => field?'field':'particle';
  const setChoice=(id,attr)=>{
    const value=input.get('ms'+attr);
    if([...$(id).options].some(o=>o.value===value)) $(id).value=value;
  };
  for(let i=0;i<24;i++) $('trial').add(new Option((i+1)+' / 24',i));
  for (const [id,key] of Object.entries({shots:'N',axis:'Axis',detector:'P',observable:'Obs',trial:'Run'})) setChoice(id,key);
  $('zoom').checked=input.get('msZoom')==='1';
  $('log').checked=input.get('msLog')!=='0';
  let liveSeed=integer('Seed',0,0,4294967295);
  let liveCounts=null, state=null, xScale=null, trialScale=null;
  const plotPoint=(d,prefix,factor) => {
    const target=field?d.target:d.exact;
    const val=k=>d[prefix+k]*factor;
    return {x:field?d.w:d.r, target:target*factor, median:val('median'), lo:val('p10'),hi:val('p90'), mean:val('mean')};
  };
  function collect() {
    const power=field && $('observable').value==='power';
    const corrected=field && $('detector').value==='fixed';
    const error=(field && $('detector').value!=='ideal') ? .01 : 0;
    const shots=+$('shots').value, i=index[active()];
    const rows=(field ? study.fieldShots : study.particleShots).filter(d =>
      d.shots===shots && (!field||d.error===error));
    const data=rows.map(d=>plotPoint(d,corrected?'corr_':'',power?d.power_scale:1));
    const row=rows[i], point=data[i];
    const trial=field ? +$('trial').value : 0;
    if(liveSeed && !liveCounts) liveCounts=simulate(row,field,liveSeed);
    const counts=liveCounts || (field ? study.fieldCounts[row.offset+trial] : seq(16).map(k=>row['c'+k]));
    const raw=average(counts,field,point.target);
    const value=(corrected?(raw-7*error)/(1-2*error):raw)*(power?row.power_scale:1);
    const name=power?'M dP/dω':field?'n̄':'E';
    return {name,error,shots,i,trial,counts,data,row,raw,value,point,power,corrected};
  }

  const gold='#ffc48b', mint='#89e0d1', lilac='#c3aeff', grid='#374351';
  const line=(x,y,u,v,stroke=grid,attrs='')=>
    '<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="'+stroke+'" '+attrs+'/>';
  const label=(x,y,str,anchor='middle',attrs='')=>
    '<text x="'+x+'" y="'+y+'" text-anchor="'+anchor+'" '+attrs+'>'+str+'</text>';
  function curve(s) {
    const axis=$('axis').value==='delta', zoom=$('zoom').checked;
    const mobile=$('curve').clientWidth < 480;
    const W=mobile?334:690, H=mobile?249:326, left=mobile?50:66, right=W-21, base=H-35, top=19;
    const span=zoom ? 8 : s.data.length-1, low=clamp(s.i-4,0,s.data.length-span-1);
    const visible=s.data.slice(low,low+span+1);
    const plot=(v,d)=>v-(axis?d.target:0);
    const marker=plot(s.value,s.point);
    const all=[marker,...visible.flatMap(d=>[plot(d.lo,d),plot(d.hi,d),plot(d.target,d)])];
    const min=Math.min(...all), max=Math.max(...all);
    const pad=Math.max((max-min)*.09,1e-9);
    const lo=axis&&min>=0?0:min-pad<0&&min>=0?0:min-pad, hi=max+pad;
    const exp=Math.floor(Math.log10(Math.max(Math.abs(lo),Math.abs(hi))));
    const scaled=exp<=-2||exp>2?exp:0;
    const x=i=>left+(right-left)*i/span;
    const y=v=>base-(base-top)*(v-lo)/(hi-lo);
    const dgt=clamp(Math.ceil(-Math.log10((hi-lo)/10**scaled/4))+1,1,6);
    let html='';
    for (let k=0;k<=4;k++) {
      const value=lo+(hi-lo)*k/4, yy=y(value);
      html+=line(left,yy,right,yy)+label(left-7,yy+4,nfmt(value/10**scaled,dgt),'end');
      const xi=Math.round(span*k/4);
      html+=label(x(xi),base+21,nfmt(visible[xi].x,field?2:1));
    }
    const coords=k=>visible.map((d,i)=>x(i)+','+y(plot(d[k],d)));
    html+='<polygon fill="'+gold+'" fill-opacity=".17" points="'+[...coords('hi'),...coords('lo').reverse()].join(' ')+'"/>';
    for (const k of ['median','target']) {
      const style=k==='target'?'stroke="'+mint+'" stroke-dasharray="6 4"':'stroke="'+gold+'"';
      html+='<polyline points="'+coords(k).join(' ')+'" fill="none" stroke-width="2.1" '+style+'/>';
    }
    const xx=x(s.i-low), yy=y(marker);
    html+=line(xx,top,xx,base,lilac,'opacity=".7" stroke-dasharray="3 4"');
    for(let i=0;i<visible.length;i++){
      const d=visible[i];
      html+='<circle cx="'+x(i)+'" cy="'+y(plot(d.median,d))+'" r="'+(zoom?3:2)+'" fill="'+gold+'"/>';
    }
    html+='<circle cx="'+xx+'" cy="'+yy+'" r="5.6" fill="'+lilac+'" stroke="#0a1018" stroke-width="1.8"/>';
    const el=$('curve');
    xScale={W,left,right,low,span};
    el.setAttribute('viewBox','0 0 '+W+' '+H);
    el.innerHTML=html;
    const units=scaled?' (× 10'+String(scaled).split('').map(v=>v==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[+v]).join('')+')':'';
    $('heading').textContent=(axis?'Δ':'')+s.name+units+t(' vs ',' – ')+(field?'Mω':'r');
    el.setAttribute('aria-label',$('heading').textContent+' · '+(field?'Mω':'r')+' = '+nfmt(s.point.x,2)+' · '+nfmt(s.value));
  }
  // Each dot is a different training + held-out measurement, in run order.
  function trace(s) {
    $('traces').hidden=!field;
    if(!field) return;
    const series=seq(s.row.repeats).map(j=>{
      const n=average(study.fieldCounts[s.row.offset+j],true);
      const value=s.corrected?(n-7*s.error)/(1-2*s.error):n;
      return value*(s.power?s.row.power_scale:1);
    });
    const target=s.point.target, el=$('trace'), small=el.clientWidth<480;
    const left=small?65:86, W=small?334:690, end=W-15;
    const low=Math.min(target,...series), high=Math.max(target,...series);
    const unit=Math.max(1e-12,high-low), x=i=>left+i*(end-left)/23;
    const y=v=>high===low?43:75-62*(v-low)/unit;
    const scaled=n=>nfmt(n,small?4:5);
    let html=line(left,y(target),end,y(target),mint,'stroke-dasharray="6 4"');
    for (const n of new Set([low,high])) html+=label(left-8,y(n)+4,scaled(n),'end');
    for(const i of [0,5,11,17,23]) html+=label(x(i),99,i+1);
    const info=[];
    series.forEach((value,i)=>{
      const isPoint=i===s.trial&&!liveSeed;
      const desc=t('Fit ','Deneme ')+(i+1)+' · '+nfmt(value,6);
      info.push(desc);
      html+=line(x(i),y(target),x(i),y(value),isPoint?lilac:'#68778b');
      html+='<circle cx="'+x(i)+'" cy="'+y(value)+'" fill="'+(isPoint?lilac:gold)+'" r="'+(isPoint?5.4:3.1)+'"><title>'+desc+'</title></circle>';
    });
    $('trace-heading').textContent=t('24 saved fits','24 kayıtlı deneme')+' · '+s.name;
    el.setAttribute('viewBox','0 0 '+W+' 106');
    el.setAttribute('aria-label',info.join(', '));
    el.innerHTML=html;
    trialScale={left,end,W};
  }
  $('trace').onclick=event=>{
    const rect=$('trace').getBoundingClientRect();
    const {W,left,end}=trialScale;
    const x=(event.clientX-rect.left)*W/rect.width;
    $('trial').value=Math.round(23*clamp((x-left)/(end-left),0,1));
    resetRun();
  };
  function histogram(s) {
    const log=$('log').checked, small=$('hist').clientWidth<510;
    const el=$('hist'), W=small?335:620,H=small?202:224,base=H-39;
    const n=s.counts.length, step=(W-10)/n, width=Math.min(step*.71,48);
    const height=z=>log?Math.log1p(z):z, peak=height(Math.max(...s.counts));
    let out=line(4,base,W-4,base);
    s.counts.forEach((v,i)=>{
      const x=5+step*(i+.5), size=height(v)/peak*(base-28), yy=base-size;
      const key=field?String(i):i.toString(2).padStart(4,'0');
      out+='<rect x="'+(x-width/2)+'" y="'+yy+'" width="'+width+'" height="'+size+'" fill="'+(v===Math.max(...s.counts)?gold:mint)+'" rx="2"/>';
      out+=label(x,yy-7,v,'middle',!field && small?'style="font-size:10px"':'');
      out+=label(x,base+18,key,'middle',!field?'transform="rotate(-45 '+x+' '+(base+18)+')" style="font-size:'+(small?10:12)+'px"':'');
    });
    el.setAttribute('viewBox','0 0 '+W+' '+H);
    el.setAttribute('aria-label',s.counts.map((v,k)=>(field?k:k.toString(2).padStart(4,'0'))+' = '+v).join(', '));
    el.innerHTML=out;
  }

  function render() {
    $('field').setAttribute('aria-pressed',String(field));
    $('particle').setAttribute('aria-pressed',String(!field));
    for (const id of ['observable-wrap','detector-wrap','trial-wrap','quanta']) $(id).hidden=!field;
    $('signs').hidden=field;
    const s=state=collect(), p=s.point;
    $('power-eq').hidden=!s.power;
    $('x').max=s.data.length-1;
    $('x').value=s.i;
    $('x').style.setProperty('--progress',100*s.i/(s.data.length-1)+'%');
    $('xlabel').textContent=field?t('Frequency · Mω','Frekans · Mω'):t('Radius · r','Yarıçap · r');
    $('xvalue').textContent=nfmt(p.x,field?2:1);
    $('x').setAttribute('aria-valuetext',$('xvalue').textContent);
    $('reference').textContent=field?t('8-level target','8 düzeyli hedef'):t('Exact minimum','Kesin minimum');
    $('caption').textContent=field?
      t('24 independent Aer fits per point. Each uses 9 training circuits in the X, Y and Z bases and one fresh readout. The fitted QFT ratio and barrier are fixed at each frequency.',
        'Her noktada 24 bağımsız Aer denemesi var. Her birinde X, Y ve Z bazlarında 9 eğitim devresi ve bir bağımsız son okuma kullandım. QFT oranı ve engel her frekansta sabit.'):
      t('32 independent Qiskit fits per radius. Each uses 12 training circuits and one fresh X readout. M = 5, with sampling noise only. The saved histogram is from the first fit.',
        'Yarıçap başına 32 bağımsız Qiskit denemesi var. Her birinde 12 eğitim devresi ve bir bağımsız X okuması kullandım. M = 5. Yalnızca örnekleme gürültüsü var. Kayıtlı histogram ilk denemeden.');
    $('origin').textContent=liveSeed?t('Browser simulation · seed ','Tarayıcı benzetimi · tohum ')+liveSeed:
      t('Saved · ','Kayıtlı · ')+(field?'Qiskit Aer':'Qiskit');
    const training=field?9:12;
    $('budget').textContent=t('Training','Eğitim')+' · '+training+' × '+s.shots+'   +   '+
      t('final measurement','son ölçüm')+' · 1 × '+s.shots;
    $('now').textContent=s.name+' = '+nfmt(s.value,6);
    const pairs=[
      [t('Target','Hedef'),nfmt(p.target,6)],
      [t('Median','Ortanca'),nfmt(p.median,6)],
      [t('10–90% range','%10–90 aralığı'),nfmt(p.lo)+' — '+nfmt(p.hi)],
      [t('Shots per fit','Deneme başına ölçüm'),s.shots*(training+1)]
    ];
    if(field) pairs.push([t('Zero-count runs','Sıfır kuantalı deneme'),s.row.zeros+' / '+s.row.repeats]);
    if (s.power) {
      // Integrate all 30 pointwise means, not the median line or zoom window.
      const area=key=>s.data.slice(1).reduce((a,d,i)=>
        a+(d.x-s.data[i].x)*(d[key]+s.data[i][key])/2,0);
      const ref=area('target'), measured=area('mean');
      pairs.push([t('Band · target M²P','Bant · hedef M²P'),nfmt(ref,8)],
        [t('Band · from means','Bant · ortalamalardan'),nfmt(measured,8)],
        [t('Band · relative error','Bant · bağıl hata'),nfmt(100*(measured/ref-1),2)+' %']);
    }
    $('stats').innerHTML=pairs.map(([k,v])=>'<div><dt>'+k+'</dt><dd>'+v+'</dd></div>').join('');
    $('revert').disabled=!liveSeed;
    $('hist-title').textContent=field?t('Raw counts by occupation n','Doluluk başına ham sayımlar · n'):t('Raw X counts · q₃q₂q₁q₀','X bazında ham sayımlar · q₃q₂q₁q₀');
    $('hint').textContent='N = '+sum(s.counts)+(field?'   ·   '+t('Raw mean','Ham ortalama')+' = '+nfmt(s.raw,6):'')+
      ($('log').checked?'   ·   '+t('Heights ∝ log(1 + count)','Yükseklik ∝ log(1 + sayım)'):'');
    $('feedback').textContent='';
    curve(s); trace(s); histogram(s);
  }

  function select(indexValue) {
    if(indexValue===index[active()]) return;
    index[active()]=indexValue;
    resetRun();
  }
  function resetRun() {
    liveCounts=null; liveSeed=0;
    render();
  }
  $('field').onclick=()=>{ field=true; resetRun(); };
  $('particle').onclick=()=>{ field=false; resetRun(); };
  // Keep the particle calculator intact when returning from the separate VQE model.
  const shortcut=document.getElementById('pt-vqe');
  shortcut.href='?msView=particle#measurements';
  shortcut.addEventListener('click',event=>{
    if(event.ctrlKey||event.metaKey||event.shiftKey||event.altKey)return;
    event.preventDefault();
    if(field)$('particle').click();
    location.hash='measurements';
  });
  $('shots').onchange=$('trial').onchange=resetRun;
  $('detector').onchange=()=>{
    // Switching correction on/off compares exactly the same raw shots.
    if((state.error===0)===($('detector').value==='ideal')) render();
    else resetRun();
  };
  for (const key of ['axis','observable','zoom','log']) $(key).onchange=render;
  $('x').oninput=()=>select(+$('x').value);
  $('curve').onclick=e=>{
    const box=$('curve').getBoundingClientRect();
    const scale=(e.clientX-box.left)/box.width*xScale.W;
    const f=clamp((scale-xScale.left)/(xScale.right-xScale.left),0,1);
    select(xScale.low+Math.round(xScale.span*f));
  };
  $('rerun').onclick=()=>{
    liveSeed=liveSeed?(liveSeed%4294967295)+1:Math.floor(Math.random()*4294967295)+1;
    liveCounts=null;
    render();
  };
  $('revert').onclick=resetRun;

  function link(base) {
    const url=new URL(base,location.href);
    const opts={View:active(),W:index.field,R:index.particle,N:$('shots').value,
      Axis:$('axis').value,Obs:$('observable').value,P:$('detector').value,
      Run:$('trial').value,Zoom:+$('zoom').checked,Log:+$('log').checked,Seed:liveSeed};
    for (const k of Object.keys(opts)) url.searchParams.set('ms'+k,opts[k]);
    url.hash='measurements';
    return url.href;
  }
  $('share').onclick=async()=>{
    const url=link(location.href);
    try {
      await navigator.clipboard.writeText(url);
      $('feedback').textContent=t('Link copied','Bağlantı kopyalandı');
    } catch {
      const field=document.createElement('input');
      field.readOnly=true;
      field.setAttribute('aria-label',t('Link to this run','Deneme bağlantısı'));
      field.value=url;
      $('feedback').replaceChildren(field);
      field.focus();field.select();
    }
  };
  for (const lang of document.querySelectorAll('.lang a')) {
    lang.addEventListener('click',()=>{
      if(location.hash==='#measurements') lang.href=link(lang.href);
    });
  }
  $('download').onclick=()=>{
    const s=state;
    const headers=['system','observable','shots_per_setting','flip_probability','corrected',
      'coordinate','target','median','p10','p90','mean','repeats','selected_estimate',
      'selected_source','trial_index_zero_based','browser_seed',...s.counts.map((_,i)=>'c'+i)];
    const rows=s.data.map((d,i)=>[active(),s.power?'M_dP_domega':field?'n':'E',s.shots,s.error,
      +s.corrected,d.x,d.target,d.median,d.lo,d.hi,d.mean,s.row.repeats,
      ...(i===s.i ? [s.value,liveSeed?'browser':field?'Aer':'Qiskit',liveSeed?'':s.trial,liveSeed||'',...s.counts]
                  : Array(s.counts.length+4).fill(''))]);
    const file=new Blob([[headers,...rows].map(r=>r.join(',')).join('\n')+'\n'],{type:'text/csv'});
    const a=document.createElement('a');
    a.href=URL.createObjectURL(file);
    a.download='VQE-'+active()+'-'+s.shots+'-'+s.point.x+'.csv';
    a.click();
    setTimeout(()=>URL.revokeObjectURL(a.href),1000);
  };
  render();
  let width=0;
  new ResizeObserver(entries=>{
    const w=entries[0].contentRect.width;
    if(w!==width) {width=w;curve(state);trace(state);histogram(state);}
  }).observe(root);
})();
