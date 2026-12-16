// SPDX-License-Identifier: AGPL-3.0-only
;(()=>{
  'use strict';
  const O=Observatory, $=id=>document.getElementById(id);
  const tr=document.documentElement.lang==='tr', t=(en,turkish)=>tr?turkish:en;
  const gold='#ffbd7d',ice='#84dfed',violet='#c3aff5',gray='#344451',white='#e1ecf3';
  const {log10,abs,max,min}=Math;
  const pow=n=>'10'+String(n).split('').map(v=>v==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[v]).join('');
  const num=(n,k=4)=>n==null||!Number.isFinite(n)?'—':Number(n.toPrecision(k)).toLocaleString(tr?'tr-TR':'en-US',
    {notation:n!==0&&(abs(n)<.001||abs(n)>=1e5)?'scientific':'standard',useGrouping:false,maximumSignificantDigits:k}).replace('E','e');
  const pct=n=>n==null?'—':(tr?'%':'')+num(100*n)+(tr?'':'%');
  const text=(id,val)=>$(id).textContent=val;
  const val=(id,n,label=num(n))=>{$(id).dataset.value=n??'';text(id,label);};
  const hide=(id,test)=>$(id).hidden=!!test;
  const freq=n=>n<1e-3&&n>=1e-7?num(n*1e6)+' µHz':n<1&&n>=1e-3?num(n*1e3)+' mHz':n>=1e3&&n<1e6?num(n/1e3)+' kHz':n>=1e6&&n<1e9?num(n/1e6)+' MHz':num(n)+' Hz';
  const energy=E=>E<.001?num(E*1e6)+' eV':num(E)+' MeV';
  const skyUnit='W m⁻² Hz⁻¹', diff='cm⁻² s⁻¹ sr⁻¹ MeV⁻¹', band='cm⁻² s⁻¹ sr⁻¹';
  const urls={radio:'https://ntrs.nasa.gov/api/citations/19770024123/downloads/19770024123.pdf#page=27',
    spi:'https://arxiv.org/pdf/2202.04574#page=9',comptel:'https://arxiv.org/pdf/1502.06116#page=22',
    egret:'https://arxiv.org/pdf/astro-ph/0405441#page=4'};
  const titles={
    radio:t('One source against the radio sky','Radyo arka planında tek kaynak'),
    spi:t('Looking towards the Galactic centre','Galaksi merkezine bakış'),
    comptel:t('The diffuse MeV sky','MeV aralığında yaygın ışıma'),
    egret:t('The extragalactic background','Galaksi dışı arka plan')
  };
  const intros={
    radio:t('I put one black hole inside a uniform beam. The blue points give the approximate Galactic centre brightness multiplied by that beam’s solid angle. The dashed curve is an independent way to estimate the sky between channels.',
      'Düzgün duyarlılığa sahip bir hüzmenin içine tek kara delik yerleştirdim. Mavi noktalar Galaksi merkezi yönündeki yaklaşık parlaklığın hüzmenin katı açısıyla çarpımını gösteriyor. Kesikli eğriyle kanallar arasındaki arka planı tahmin ediyorum.'),
    spi:t('These four bands cover a 2.43 sr field around the Galactic centre. I compare the extracted diffuse emission with the expected band average from a hypothetical Galactic population.',
      'Dört bant Galaksi merkezi çevresinde 2,43 sr büyüklüğünde bir alanı kapsıyor. Gözlemden çıkarılan yaygın ışımayı varsayımsal bir Galaktik topluluğun bant ortalamasıyla karşılaştırıyorum.'),
    comptel:t('Each point gives a differential intensity at high Galactic latitude. The dashed line is Kappadath’s power-law fit. Its value at 5 MeV is a separate reference and is close to an observed point at 5.067 MeV.',
      'Noktalar yüksek Galaktik enlemlerdeki diferansiyel şiddeti gösteriyor. Kesikli çizgi Kappadath’ın kuvvet yasası uyumu. 5 MeV’deki uyum değerini ve yakındaki 5,067 MeV gözlemini ayrı ayrı seçebilirsin.'),
    egret:t('The blue points show how much diffuse emission remains in each band after fitting the Milky Way foreground. I integrate the predicted number of photons over those same energy intervals.',
      'Mavi noktalar Samanyolu ön planını modelledikten sonra her bantta kalan yaygın ışımayı gösteriyor. Beklenen foton sayısını aynı enerji aralıklarında integre ediyorum.')
  };
  const legends={
    radio:t('Eight Galactic centre points read from RAE-2 Fig. 1. Bars include calibration and omit the extra uncertainty of reading the figure. The empirical sky fit is evaluated separately.',
      'Sekiz Galaksi merkezi noktası RAE-2’nin 1. şeklinden yaklaşık okundu. Çubuklar kalibrasyonu içeriyor. Grafikten okumanın ek belirsizliği dahil değil. Gökyüzü uyumu ayrıca hesaplandı.'),
    spi:t('Horizontal bars span each band. Vertical bars are statistical. The readout also lists the background systematic. The comparison omits the instrument response and a joint fit of the sky templates.',
      'Yatay çubuklar bant genişliğini, düşey çubuklar istatistiksel hatayı gösteriyor. Arka plan sistematiği ayrıca yazılı. Aygıt yanıtı ve gökyüzü şablonlarının ortak uyumu bu karşılaştırmada yok.'),
    comptel:t('Eight COMPTEL points from the Isatis compilation. The asymmetric energy ranges overlap. The bars on the points come from the tabulation. The 5 MeV fit has its own normalization uncertainty.',
      'Isatis derlemesinden sekiz COMPTEL noktası. Asimetrik enerji aralıkları örtüşüyor. Noktaların hata çubukları tablodan geliyor. 5 MeV’deki uyumun kendi normalizasyon belirsizliği var.'),
    egret:t('Ten integrated bands from Strong et al., Table 2, 10° < |b| < 80°. I combine statistical and instrument errors in quadrature. A dash marks a band outside the numerical range.',
      'Strong ve arkadaşlarının 2. tablosundan on bant, 10° < |b| < 80°. İstatistiksel ve aygıtsal hataları kareleri toplamının kareköküyle birleştirdim. Çizgi sayısal aralığın dışında kalan bandı gösteriyor.')
  };
  let s,id,rows,current,fit,units,chosen,valid=false,requested;
  const params=new URLSearchParams(location.search);
  const controls=['mass','dist','beam','fraction','column','z','instrument','shots','scope','mode','lens-model','lens-f'];
  const logs=new Set(['dist','beam','fraction','lens-f']);
  const defaults=Object.fromEntries(controls.map(k=>[k,$(k).value]));
  function hydrate(){
    for(const k of controls){
      const input=$(k), raw=params.get(k);
      if(!raw)continue;
      if(input.options){
        if([...input.options].some(o=>o.value===raw))input.value=raw;
      }else{
        const v=logs.has(k)?log10(+raw):+raw;
        if(Number.isFinite(v)&&v>=+input.min&&v<=+input.max)input.value=v;
      }
    }
    if(!params.has('mass')&&location.hash==='#source-bands')$('mass').value=O.examples.star;
    requested=params.get('point');
  }
  function address(){
    const u=new URL(location.href);
    u.search='';
    for(const k of controls){
      if(defaults[k]===$(k).value&&k!=='mass')continue;
      u.searchParams.set(k,logs.has(k)?Number((10**+$(k).value).toPrecision(12)):$(k).value);
    }
    u.searchParams.set('point',$('point').value);
    Stellar.params(u.searchParams);
    return u;
  }
  function links(commit=false){
    if(!valid)return;
    const u=address();
    $('language').href=t('tr.html','index.html')+u.search+u.hash;
    const back=t('../index.html','../tr.html')+'?'+new URLSearchParams({skyMass:s.mass,skyF:$('fraction').value,skyZ:s.z});
    $('back').href=back+'#sky-lab';
    $('circuit-link').href=back+'#qsky-panel';
    if(commit&&location.protocol!=='file:'&&u.href!==location.href)history.replaceState(null,'',u);
  }
  const line=(x,y,a,b,color=gray,w=1,dash='')=>`<path d="M${x} ${y}L${a} ${b}" stroke="${color}" stroke-width="${w}" stroke-dasharray="${dash}"/>`;
  const label=(x,y,str,anchor='middle',color='')=>`<text x="${x}" y="${y}" text-anchor="${anchor}" style="fill:${color}">${str}</text>`;
  const dot=(x,y,r,color)=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${color}" stroke="#091017" stroke-width="1"/>`;
  const diamond=(x,y,r,color)=>`<path d="M${x} ${y-r}l${r} ${r} -${r} ${r} -${r} -${r}Z" fill="${color}" stroke="#0a1018"/>`;
  const width=name=>Math.max(210,Math.round($(name).getBoundingClientRect().width));
  function display(name,w,height,svg){
    $(name).setAttribute('viewBox',`0 0 ${w} ${height}`);
    $(name).innerHTML=svg;
  }
  function ruler(){
    const w=width('map'), small=w<520,p=log10(O.peak(s.mass).energy*1e6);
    const lo=min(-13,Math.floor(p)-1),hi=max(11,Math.ceil(p)+1), X=v=>16+(w-32)*(v-lo)/(hi-lo);
    const gap=3*Math.ceil(46*(hi-lo)/(w-32)/3);
    let g=line(16,35,w-16,35,'#698090',1.4);
    for(let i=lo;i<=hi;i++){
      const x=X(i),major=i%gap===0;
      g+=line(x,39,x,major?46:42,'#527080');
      if(major&&x>18&&x<w-18)g+=label(x,60,pow(i));
    }
    const stagger=X(5.90)-X(-7.42)<117?21:0;
    for(const [k,[a,b]] of Object.entries(O.windows)){
      const x=X(log10(a*1e6)),end=X(log10(b*1e6)),color=k===id?ice:'#5792a0';
      const y=(k==='spi'?99:k==='egret'?122:78)+(k==='radio'?0:stagger);
      g+=line(x,y,end,y,color,k===id?7:4)+line((x+end)/2,37,(x+end)/2,y,color,.7,'2 4');
      const left=k==='radio';
      g+=label(left?end+8:x-8,y+4,O.names[k],left?'start':'end',color);
    }
    g+=label(min(w-37,max(37,X(p))),15,t('Peak','Tepe'), 'middle',gold)+line(X(p),20,X(p),35,gold,2)+dot(X(p),35,5.5,gold);
    g+=label(0,125+stagger,small?'eV':t('Energy · eV','Enerji · eV'),'start');
    const start=151+stagger, offset=small||X(-5)<185?20:0;
    g+=line(0,start-12,w,start-12,gray)+label(0,start+5,t('Sources','Kaynaklar'),'start',violet);
    // Discrete points or actual edges only. The empty spaces between instruments
    // are not continuous passbands and do not enter the diffuse-sky integrals.
    const groups=[
      [t('Radio / mm','Radyo / mm'),r=>r.nu_hz<1e12],
      [t('IR – UV','KÖ – UV'),r=>r.nu_hz>=1e12&&r.nu_hz<1e17],
      [t('X-ray','X ışını'),r=>r.nu_hz>=1e17]
    ];
    const toX=nu=>X(log10(O.radioMeV*1e3*nu));
    groups.forEach(([name,test],i)=>{
      const set=Stellar.bands.filter(test), y=start+offset+20*i;
      let active=false, left=w, right=0;
      for(const r of set){
        const x=toX(r.nu_hz),on=abs(s.mass/(r.mass_solar*O.solar)-1)<1e-7;
        active||=on;left=min(left,toX(r.low_hz||r.nu_hz));right=max(right,toX(r.high_hz||r.nu_hz));
        const color=on?ice:violet;
        if(r.low_hz)g+=line(toX(r.low_hz),y,toX(r.high_hz),y,color,4);
        g+=line(x,y-4,x,y+4,color,on?3:1.6);
      }
      const after=left<85&&right<w-90;
      g+=label(after?right+7:left-7,y+4,name,after?'start':'end',active?ice:violet);
    });
    display('map',w,start+offset+52,g);
  }
  function description(d){
    if(d.fit)return t('Fit · ','Uyum · ')+num(d.x,5)+(id==='radio'?' kHz':' MeV');
    if(id==='radio')return d.x+' kHz';
    if(id==='comptel')return num(d.x,6)+' MeV';
    return num(d.l)+'–'+num(d.r)+' MeV';
  }
  function choose(){
    const fp=O.peak(s.mass),place=O.locate(s.mass), prev=id;
    id=s.instrument==='auto'?place.nearest:s.instrument;
    units=id==='radio'?skyUnit:id==='egret'?band:diff;
    const inRange=place.match.includes(id);
    const name=O.names[id];
    let msg=place.match.length? t('The peak falls within ','Tepe şu aralıkta · ')+place.match.map(i=>O.names[i]).join(t(' and ',' ve '))+'.':
      t('No background band covers the peak. The closest is ','Tepe arka plan bantlarının dışında. En yakın aralık ')+O.names[place.nearest]+'.';
    if(!inRange&&s.instrument!=='auto')msg+=t(' Showing your selection.',' Seçtiğin veri gösteriliyor.');
    if(s.mass>=Stellar.solar&&s.instrument==='auto')msg=t('The peak lies below every measured band. Compare the source data below.','Tepe tüm ölçüm bantlarının altında. Aşağıda kaynak verilerini karşılaştırabilirsin.');
    else if(!place.match.length&&O.limits(s.mass))msg+=t(' See the independent OGLE limit below.',' Aşağıda bağımsız OGLE sınırını görebilirsin.');
    text('selection',msg);hide('match',inRange&&(id==='radio'||(s.mass>=1e12&&s.mass<=1e14)));
    text('match',t('Try ','Örnek · ')+name+' →');
    text('obs-title',name+' · '+titles[id]);text('obs-intro',intros[id]);
    $('citation').href=urls[id];text('legend',legends[id]);
    text('unit',id==='radio'?t('Flux density · ','Akı yoğunluğu · ')+units:t('Photons · ','Foton · ')+units);
    hide('single',id!=='radio');hide('population',id==='radio');
    hide('cosmic',id==='spi');hide('galactic',id!=='spi');
    hide('fit-key',!['radio','comptel'].includes(id));
    text('x-label',id==='radio'?'kHz':'MeV');
    rows=O.rows(id,s);
    fit=O.anchor(id,s);
    const target=id==='radio'?fp.frequency/1e3:fp.energy;
    const nearest=rows.map(d=>abs(log10(d.x/target))).reduce((best,v,i,arr)=>v<arr[best]?i:best,0);
    if(requested!==undefined){chosen=requested;requested=undefined;}
    else if(prev!==id)chosen=null;
    if(chosen==='fit'?!fit:(!/^(0|[1-9]\d*)$/.test(chosen)||+chosen>=rows.length))chosen=fit?'fit':String(nearest);
    const choices=rows.map((d,i)=>new Option(description(d),String(i)));
    if(fit)choices.unshift(new Option(description(fit),'fit'));
    $('point').replaceChildren(...choices);
    $('point').value=chosen;
    current=chosen==='fit'?fit:rows[+chosen];
  }
  function axes(box,x,y,span,height,low,high,ticks=4){
    const Y=n=>y+height*(high-log10(n))/(high-low);
    let g='';
    const stride=max(1,Math.ceil((high-low)/ticks));
    for(let k=high;k>=low;k-=stride){
      const yy=Y(10**k);
      g+=line(x,yy,x+span,yy)+label(x-8,yy+4,pow(k),'end');
    }
    box.push(g);
    return Y;
  }
  function drawSky(){
    const w=width('chart'),narrow=w<470,L=narrow?44:56,R=w-13,span=R-L;
    const low=id==='radio'?240:id==='comptel'?.76:rows[0].l;
    const high=id==='radio'?max(1100,fit?fit.x*1.08:0):id==='comptel'?34:rows.at(-1).r;
    const X=x=>L+span*log10(x/low)/log10(high/low);
    const all=fit?[...rows,fit]:rows;
    const domain=all.flatMap(d=>[d.y-(d.minus||0),d.y+(d.plus||0)]);
    const yy0=Math.floor(log10(min(...domain))-.05),yy1=Math.ceil(log10(max(...domain))+.04);
    const shapes=[], Y=axes(shapes,L,14,span,154,yy0,yy1,5);
    const ratios=all.map(d=>d.ratio).filter(x=>x>0);
    const yr0=ratios.length?Math.floor(log10(min(...ratios))-.1):-1;
    const yr1=ratios.length?Math.ceil(log10(max(...ratios))+.1):0;
    const height=ratios.length?342:225,base=height-44;
    const Z=ratios.length?axes(shapes,L,211,span,base-211,yr0,yr1,3):null;
    let g=shapes.join('');
    if(Z)g+=label(L,194,t('Signal / background','Sinyal / arka plan'),'start',gold);
    if(id==='radio'||id==='comptel'){
      const a=id==='radio'?250:.8,b=id==='radio'?min(9180,high):30;
      let path='';
      for(let i=0;i<=100;i++){
        const x=a*(b/a)**(i/100),y=id==='radio'?O.radioFit(x)*s.beam:O.comFit(x);
        path+=(i?'L':'M')+X(x)+' '+Y(y);
      }
      g+=`<path d="${path}" stroke="#b6bfca" stroke-width="1.5" stroke-dasharray="4 4" fill="none"/>`;
    }
    const ticks=id==='radio'?(high>1700?[250,500,1000,2000,5000,9000]:[250,360,600,1000]):
      id==='spi'?[.514,1,2,4,8]:id==='comptel'?[1,2,5,10,30]:narrow?[30,100,500,2000,10000]:[30,50,100,300,1000,3000,10000];
    for(const v of ticks.filter(x=>x<=high))g+=label(X(v),base+21,num(v,4),X(v)>w-25?'end':'middle');
    g+=label((L+R)/2,height-1,id==='radio'?t('Frequency (kHz)','Frekans (kHz)'):t('Observed energy (MeV)','Gözlenen enerji (MeV)'));
    const focus=X(current.x);
    g+=line(focus,5,focus,base+3,gold,1,'3 4');
    rows.forEach((d,i)=>{
      const x=X(d.x), y=Y(d.y), up=Y(d.y+d.plus), dn=Y(d.y-d.minus);
      const left=i?(x+X(rows[i-1].x))/2:L-4, right=i+1<rows.length?(x+X(rows[i+1].x))/2:R+4;
      g+=`<g data-i="${i}"><title>${description(d)} · ${num(d.y)}</title>`;
      if(d.l)g+=line(X(d.l),y,X(d.r),y,ice,1.4);
      g+=line(x,up,x,dn,ice,1.6)+line(x-4,up,x+4,up,ice,1.6)+line(x-4,dn,x+4,dn,ice,1.6)+dot(x,y,d===current?5.8:4.1,ice);
      if(Z)g+=d.ratio?diamond(x,Z(d.ratio),d===current?7:5.5,gold):line(x-3,base,x+3,base,'#808b98',2);
      g+=`<rect class="hit" x="${left}" y="4" width="${right-left}" height="${base}" fill="${d===current?'#ffffff09':'transparent'}"/></g>`;
    });
    if(fit&&fit===current){
      g+=`<circle cx="${focus}" cy="${Y(fit.y)}" r="5" stroke="white" fill="#121c26" stroke-width="1.5" pointer-events="none"/>`;
      if(fit.ratio)g+=diamond(focus,Z(fit.ratio),6,white);
    }
    display('chart',w,height,g);
  }
  function readout(){
    const d=current;
    text('where',description(d));
    val('reference',d.y);val('pred',d.full);val('ratio',d.ratio);
    const err=d.minus==null?t('Empirical sky fit','Gözlemsel gökyüzü uyumu'):
      d.minus===d.plus?'± '+num(d.plus,3)+(id==='spi'?t(' stat. ± ',' ist. ± ')+num(d.sys,3)+t(' syst.',' sist.'):''):
      '−'+num(d.minus,3)+' / +'+num(d.plus,3);
    text('errors',err);text('model-unit',units);text('percent',d.ratio==null?'':pct(d.ratio));
    const out=id!=='radio'&&(s.mass<1e12||s.mass>1e14);
    let note=out?t('This population calculation covers 10¹²–10¹⁴ kg. Pick a gamma-ray example above to compare intensities.',
       'Topluluk hesabının kütle aralığı 10¹²–10¹⁴ kg. Şiddetleri karşılaştırmak için yukarıdaki gama ışını örneklerinden birini seç.'):
      !d.full?t('The energy is beyond the 100 kT integration cutoff. A dash means no estimate. You can still inspect an emitted mode below.',
        'Enerji 100 kT integral sınırının ötesinde. Çizgi hesap yapılmadığını gösteriyor. Aşağıda tek bir yayım modunu yine de inceleyebilirsin.'):
      d.ratio>1?t('The prediction exceeds this background. Check the assumed abundance, geometry and other bands before drawing conclusions.',
        'Tahmin bu arka planı aşıyor. Yorumlamadan önce varsayılan bolluğu, geometriyi ve diğer bantları kontrol et.'):
      d.ratio<1e-4?t('The signal lies about '+num(-log10(d.ratio),3)+' orders of magnitude below this reference.',
        'Sinyal bu referansın yaklaşık '+num(-log10(d.ratio),3)+' mertebe altında kalıyor.'):
      t('The model accounts for '+pct(d.ratio)+' of the reference at this setting.',
        'Bu ayarda model, referansın '+pct(d.ratio)+' kadarını açıklıyor.');
    if(d.full&&d.fit)note+=t(' The white markers use the fit. Select a blue point for a measurement.',
      ' Beyaz işaretler uyumu gösteriyor. Bir ölçümü incelemek için mavi nokta seç.');
    if(d.full&&id==='radio')note+=t(' This estimates contrast only, before absorption.',' Bu, soğurma öncesindeki sinyal karşıtlığının tahmini.');
    text('take',note);
    $('data-rows').innerHTML=rows.concat(fit||[]).map((r,i)=>
      `<tr data-selected="${r===d}"><td><button data-point="${r.fit?'fit':i}">${description(r)}</button></td>${[r.y,r.minus,r.plus,r.full,r.ratio].map(v=>'<td>'+num(v)+'</td>').join('')}</tr>`).join('');
  }
  function drawTrials(d){
    const w=width('trials'),left=14,span=w-28;
    const all=[...d.trials,d.shared,d.vqe], delta=max(...all)-min(...all);
    const pad=max(delta*.1,d.shared*.01),lo=max(0,min(...all)-pad),hi=max(...all)+pad;
    const X=x=>left+span*(x-lo)/(hi-lo);
    let g=line(left,90,w-left,90);
    for(let i=0;i<=(w<480?2:4);i++){
      const p=i/(w<480?2:4),x=left+p*span;
      g+=line(x,90,x,96)+label(x,112,num(lo+p*(hi-lo),4),p===0?'start':p===1?'end':'middle');
    }
    const a=X(d.shared), b=X(d.vqe);
    g+=line(a,12,a,90,ice,2)+line(b,16,b,90,white,1.4,'3 4');
    g+=`<rect x="${X(d.p10)}" y="12" height="78" width="${X(d.p90)-X(d.p10)}" rx="4" fill="${gold}" opacity=".085"/>`;
    d.trials.forEach((v,i)=>{g+=dot(X(v),23+(i%6)*11,4.6,gold);});
    display('trials',w,119,g);
  }
  function quantum(){
    const mode=$('scope').value==='mode';
    const d=mode?O.mode(+$('mode').value-1,s.shots):current;
    hide('mode-label',!mode);
    text('mode-out',num(+ $('mode').value/50));
    hide('quantum',!d.shared);
    val('bose',d.shared);val('vqe',d.vqe);val('aer',d.mean);
    if(!d.shared){
      text('window',t('No simulated frequencies contribute to this selection. Choose “One emitted mode” above to inspect the circuit at this mass.',
        'Bu seçimle simüle edilen frekanslar örtüşmüyor. Devreyi bu kütlede incelemek için yukarıdan “Tek yayım modu” seç.'));
      text('q-interpret','');$('trials').replaceChildren();return;
    }
    text('window',mode?t('Mean occupation · ','Ortalama doluluk · ')+energy(O.peak(s.mass).energy*d.w/O.peakW)+
      t(' at emission. Holding w fixed preserves occupation as mass changes.',' yayım enerjisi. w sabitken kütle değişse de doluluk korunuyor.'):
      description(d)+' · '+units+' · '+t('The common frequency window contains '+pct(d.shared/d.full)+' of the analytic signal.',
      'Ortak frekans aralığı analitik sinyalin '+pct(d.shared/d.full)+' kadarını kapsıyor.'));
    drawTrials(d);
    text('trial-note',t('Each dot is one Aer estimate. The shaded interval spans the 10th to 90th percentiles','Her nokta bir Aer tahmini. Taralı alan 10. ile 90. yüzdelikler arasını gösteriyor')+
      ' ('+num(d.p10)+' – '+num(d.p90)+'). '+t('Cyan marks Bose, dashed white marks ideal VQE. They often overlap.',
      'Turkuaz çizgi Bose, beyaz kesikli çizgi ideal VQE. Çoğu zaman üst üste geliyorlar.'));
    const r=d.mean/d.shared;
    text('q-interpret',t('Aer / Bose','Aer / Bose')+' = '+num(r)+'. '+
      (d.mean===0?t('Every trial gave zero here. Rare events can be missed at this shot count.',
        'Bu noktada bütün denemeler sıfır verdi. Bu ölçüm sayısıyla seyrek olaylar kaçabilir.'):
       abs(r-1)>.25?t('At low occupation, a few extra counts can dominate the estimate. Change the shot budget and check how the spread changes.',
        'Düşük dolulukta birkaç ek sayım sonucu belirleyebilir. Ölçüm sayısını değiştirip dağılımı karşılaştır.'):
       t('The eight-level cutoff and the fitted thermal input affect ideal VQE. Finite sampling adds scatter in Aer.',
        'Sekiz düzey sınırı ve tahmin edilen ısıl oran ideal VQE’yi etkiliyor. Aer’de sonlu ölçüm sayısı da saçılmaya yol açıyor.')));
  }
  function lens(){
    const i=+$('lens-model').value, f=10**+$('lens-f').value;
    const bounds=O.limits(s.mass), limit=bounds?.[i]??null;
    const inside=limit!=null&&limit<1;
    text('lens-f-out',pct(f));
    val('limit',inside?limit:null,inside?pct(limit):'—');
    text('lens-label',t('95% upper limit at ','%95 üst sınır · ')+num(s.mass/O.solar)+' M☉');
    text('lens-note',!bounds?t('Outside the published mass range. I leave the limit undefined.',
       'Kütle yayımlanan aralığın dışında. Bu noktada sınır vermiyorum.'):
       !inside?t('This limit exceeds 100% and gives no physical restriction.',
       'Bu sınır %100’ü geçiyor ve fiziksel bir kısıtlama getirmiyor.'):
       f>limit?t('The trial fraction exceeds this model’s upper limit.','Denenen pay bu modelin üst sınırını aşıyor.'):
        t('The trial fraction is within this upper limit.','Denenen pay bu üst sınırın içinde.'));
    const w=width('lens'),L=48,R=w-13,X=x=>L+(R-L)*(x+6)/10,Y=y=>16-55*log10(y);
    let g='';
    for(let j=0;j>=-4;j--)g+=line(L,Y(10**j),R,Y(10**j))+label(L-6,Y(10**j)+4,pct(10**j),'end');
    for(let j=-6;j<=4;j+=2)g+=label(X(j),257,pow(j));
    g+=label((L+R)/2,282,t('Lens mass (M☉)','Mercek kütlesi (M☉)'));
    for(const k of [0,1,2]){
      const points=ObservatoryData.ogle.map(row=>[X(row[0]),Y(row[k+1])]);
      g+=`<polyline points="${points.map(v=>v.join(',')).join(' ')}" fill="none" stroke="${[ice,gold,violet][k]}" stroke-dasharray="${['','7 4','2 3'][k]}" stroke-width="${k===i?2.5:1.6}" opacity="${k===i?1:.73}"/>`;
    }
    g+=line(L,Y(f),R,Y(f),white,1,'4 4');
    if(bounds){
      const x=X(log10(s.mass/O.solar));
      g+=line(x,12,x,236,white,1,'3 4')+diamond(x,Y(f),5.5,white);
      if(inside)g+=dot(x,Y(limit),5.7,[ice,gold,violet][i]);
    }
    display('lens',w,290,g);
  }
  function paint(){
    if(!valid)return;
    ruler();drawSky();quantum();lens();
  }
  function update(commit=false,sliding=false){
    const m=+$('mass').value;
    valid=m>=1&&m<=1e50&&$('mass').validity.valid;
    hide('validation',valid);hide('results',!valid);hide('active',!valid);
    $('share').disabled=!valid;
    $('mass').setAttribute('aria-invalid',String(!valid));
    if(!valid){for(const k of ['solar','temp','hz','peak'])text(k,'—');return;}
    s={mass:m,dist:10**+$('dist').value,beam:10**+$('beam').value,frac:10**+$('fraction').value,z:+$('z').value,
      column:+$('column').value,shots:+$('shots').value,instrument:$('instrument').value};
    const p=O.peak(m);
    Stellar.draw(m);
    if(m<Stellar.solar)for(const b of document.querySelectorAll('[data-star]'))b.setAttribute('aria-pressed','false');
    if(!sliding){
      $('sweep').min=min(12,Math.floor(log10(m)));
      $('sweep').max=max(41,Math.ceil(log10(m)));
    }
    $('sweep').value=log10(m);
    text('min-m',pow(+$('sweep').min)+' kg');text('max-m',pow(+$('sweep').max)+' kg');
    $('sweep').setAttribute('aria-valuetext',num(m)+' kg');
    text('solar',num(m/O.solar)+' M☉');text('temp',num(p.temp)+' K');text('hz',freq(p.frequency));text('peak',energy(p.energy));
    for(const b of document.querySelectorAll('[data-preset]'))b.setAttribute('aria-pressed',String(abs(m/O.examples[b.dataset.preset]-1)<1e-8));
    text('dist-out',num(s.dist)+' pc');text('beam-out',num(s.beam)+' sr');text('fraction-out',num(s.frac));text('column-out',num(s.column)+' kg/m²');text('z-out',num(s.z));
    choose();readout();paint();links(commit);
  }
  function preset(k){
    $('mass').value=String(O.examples[k]);$('instrument').value='auto';chosen=null;
    update(true);
  }
  function select(index){
    chosen=index;update(true);
  }
  window.addEventListener('stellarsettings',()=>links(true));
  for(const b of document.querySelectorAll('[data-star]'))b.onclick=()=>{
    $('mass').value=String(+b.dataset.star*Stellar.solar);
    $('instrument').value='auto';chosen=null;update(true);
  };
  $('sweep').oninput=()=>{$('mass').value=Number((10**+$('sweep').value).toPrecision(11));chosen=null;update(false,true);};
  $('sweep').onchange=()=>links(true);
  for(const k of controls){
    const field=$(k);
    field.oninput=()=>{
      if(['mass','instrument'].includes(k))chosen=null;
      update(field.type!=='range');
    };
    field.onchange=()=>links(true);
  }
  $('point').oninput=()=>select($('point').value);
  $('chart').onclick=ev=>{const el=ev.target.closest('[data-i]');if(el)select(el.dataset.i);};
  $('data-rows').onclick=ev=>{const el=ev.target.closest('[data-point]');if(el)select(el.dataset.point);};
  $('open-bands').onclick=()=>{
    if($('stellar').hidden)preset('star');
    document.getElementById('source-bands').scrollIntoView();
  };
  $('match').onclick=()=>preset(id);
  $('lens-example').onclick=()=>{preset('radio');$('ogle').scrollIntoView();};
  for(const button of document.querySelectorAll('[data-preset]'))button.onclick=()=>preset(button.dataset.preset);
  $('reset').onclick=()=>{
    Stellar.reset();
    for(const k of controls)$(k).value=defaults[k];
    chosen=null;update(true);
  };
  $('share').onclick=async()=>{
    try{
      await navigator.clipboard.writeText(address().href);
      text('share',t('Copied ✓','Kopyalandı ✓'));
      setTimeout(()=>text('share',t('Copy link ↗','Bağlantıyı kopyala ↗')),1600);
    }catch{window.prompt(t('Copy this link','Bağlantıyı kopyala'),address().href);}
  };
  $('download').onclick=()=>{
    const data=['instrument,kind,x,x_unit,x_lower,x_upper,reference,minus,plus,systematic,model,ratio,shared,vqe,aer_mean,aer_p10,aer_p90,units,mass_kg,distance_pc,beam_sr,fraction,z_max,column_kg_m2,shots,ogle_strict,ogle_cautun,ogle_han_gould'];
    const lensValues=O.limits(s.mass)?.map(n=>n<1?n:null)??[null,null,null];
    for(const r of rows.concat(fit||[])){
      data.push([O.names[id],r.fit?'fit':id==='radio'?'digitized':id==='comptel'?'compiled':'band',r.x,id==='radio'?'kHz':'MeV',
        r.l,r.r,r.y,r.minus,r.plus,r.sys,r.full,r.ratio,r.shared,r.vqe,r.mean,r.p10,r.p90,units,s.mass,
        id==='radio'?s.dist:null,id==='radio'?s.beam:null,id!=='radio'?s.frac:null,
        ['comptel','egret'].includes(id)?s.z:null,id==='spi'?s.column:null,s.shots,...lensValues].join(','));
    }
    const a=document.createElement('a');
    a.href=URL.createObjectURL(new Blob([data.join('\n')+'\n'],{type:'text/csv;charset=utf-8'}));
    a.download='hawking-'+id+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1200);
  };
  window.addEventListener('resize',paint);window.addEventListener('hashchange',()=>links(false));
  hydrate();
  update();
})();
