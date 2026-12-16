  // Included inside stellar.js by stellar.cjs. A comparison target can be
  // inspected independently from the user's mass, including a 10 M☉ trial.
  const sourceBands=(()=>{
    const rows=data.bands, byId=new Map(rows.map(d=>[d.id,d]));
    const targets=['v404_486','cyg_221','gaia_15','sgr_220','m87_230'].map(k=>byId.get(k));
    const colors={v404:'#84dfed',cygnus:'#d6b5ff',gaia:'#9bb1c4',sgr:'#8aebae',m87:'#f7a9c5'};
    const pick=$('object'), sample=$('sample');
    const init=new URLSearchParams(location.search);
    let point=byId.get(init.get('record')), mode=init.get('spectrum')==='sed'?'sed':'gap', previous;
    const hz=v=>v<1e-3&&v>=1e-7?n(v*1e6)+' µHz':v<1&&v>=1e-3?n(v*1e3)+' mHz':n(v)+' Hz';
    const state=d=>d.ref==='EF'?t('flare','parlama'):d.ref==='EQ'?t('quiescent','sakin'):'';
    const kind=d=>d.kind==='band'?t('Band flux','Bant akısı'):d.kind==='sed'?'νFν':'Fν';
    function value(d){
      const scale=d.value_unit.startsWith('Jy')?(d.value<.001?1e6:d.value<.1?1e3:1):1;
      const unit=(scale===1e6?'µ':scale===1e3?'m':'')+d.value_unit;
      const err=d.minus==null?'':d.minus===d.plus?' ± '+n(scale*d.plus):' (+'+n(scale*d.plus)+' / −'+n(scale*d.minus)+')';
      return (d.limit?'< ':'')+n(d.value*scale)+err+' '+unit;
    }
    const note={
      H4:t('Observed light from the binary, including the companion. No extinction correction.','İkili sistemden gelen ışığa eşlikçi yıldız da dahil. Sönüm düzeltmesi yok.'),
      H3:t('Chandra power-law fit in quiescence.','Sakin dönemde Chandra verisine yapılan kuvvet yasası uyumu.'),
      F2:t('Mean JCMT measurements. The table gives measurement errors. The paper also discusses calibration accuracy.','JCMT ortalaması ve tablodaki ölçüm hataları. Makale kalibrasyon doğruluğunu ayrıca ele alıyor.'),
      R2:t('RXTE continuum corrected for absorption, excluding the iron line.','RXTE süreklilik akısında soğurma düzeltildi ve demir çizgisi dışarıda bırakıldı.'),
      A:t('3.5σ limit per beam at the binary position.','İkili sistemin konumunda ışın başına 3,5σ üst sınırı.'),
      C1:t('90% upper limit on the absorbed flux.','Soğurma dahil gözlenen akı için %90 üst sınır.'),
      E2:t('April 2017 campaign. The observing windows differ.','Nisan 2017 kampanyasında gözlem zamanları farklı.'),
      EQ:t('Quiescent X-ray bin. The frequency is the bin centre.','Sakin dönemde X ışını ölçümü. Frekans, ölçüm aralığının merkezini gösteriyor.'),
      EF:t('11 April flare. Keep this point separate from the quiescent spectrum.','11 Nisan parlaması. Bu noktayı sakin dönem tayfından ayrı değerlendir.'),
      M:t('Compact component inferred with VLBI, 95% interval.','VLBI ile kestirilen kompakt bileşen için %95 aralık.')
    };
    for(const d of targets)pick.add(new Option(d.name+' · '+n(d.mass_solar,5)+' M☉',d.source));
    const selected=()=>rows.filter(d=>d.source===point.source);
    const tick=i=>'10'+String(i).split('').map(v=>v==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[v]).join('');
    function glyph(d,x,y,color,r,err=''){
      let g=d.limit?'<path d="M'+x+' '+(y-3)+'v9m-4 -4l4 4 4 -4" stroke="'+color+'" stroke-width="2" fill="none"/>':
        d.ref==='EF'?'<path d="M'+x+' '+(y-6)+'l6 6 -6 6 -6 -6Z" fill="'+color+'"/>':mark(x,y,r,color);
      const title=d.name+' · '+d.instrument+' · '+d.band+' · '+value(d).replace('<','&lt;');
      if(d===point)g+='<circle cx="'+x+'" cy="'+y+'" r="8" fill="none" stroke="'+ink+'" stroke-width="1.3"/>';
      return '<g data-record="'+d.id+'" class="st-band-dot"><title>'+title+'</title>'+err+g+'</g>';
    }
    function plot(){
      if(!point||root.hidden)return;
      const w=width('band-plot'), compact=w<560, sed=mode==='sed';
      const left=sed?46:compact?10:125, right=w-14, lo=sed?9:Math.min(-6,Math.floor(log10(freq))), hi=sed?19:20;
      const X=nu=>left+(right-left)*(log10(nu)-lo)/(hi-lo);
      const step=Math.ceil((hi-lo)*44/(right-left));
      const pitch=compact?43:32, floor=sed?220:22+pitch*6;
      let g='';
      for(let j=lo;j<=hi;j+=step){
        const x=X(10**j);
        g+=path(x,16,x,floor,line,1)+label(x,floor+18,tick(j),gray,x<20?'start':x>w-22?'end':'middle');
      }
      g+=label((left+right)/2,floor+37,t('Frequency · Hz','Frekans · Hz'));
      if(sed){
        const Y=v=>floor-(floor-26)*(log10(v)+21)/9;
        for(let k=-21;k<=-12;k+=3){
          const y=Y(10**k);
          g+=label(left-8,y+4,tick(k),gray,'end')+path(left,y,right,y,line);
        }
        g+=label(left,10,'νFν  ·  W m⁻²',ink,'start');
        for(const d of [...rows].sort((a,b)=>Number(a===point)-Number(b===point))){
          if(d.kind==='band'||d.value_unit==='Jy/beam')continue;
          const factor=d.kind==='sed'?1:1e-26*d.nu_hz;
          const x=X(d.nu_hz),y=Y(factor*d.value),color=colors[d.source];
          const bars=d.minus==null?'':path(x,Y(factor*(d.value-d.minus)),x,Y(factor*(d.value+d.plus)),color,2);
          g+=glyph(d,x,y,color,4.4,bars);
        }
        $('key').innerHTML=targets.filter(d=>d.source!=='gaia').map(d=>'<span style="color:'+colors[d.source]+'">● '+d.name+'</span>').join('　')+
          t('　◆ flare　↓ upper limit. Vertical bars show published uncertainties. Band integrals and per-beam limits stay in the table.',
            '　◆ parlama　↓ üst sınır. Düşey çizgiler yayımlanmış belirsizlikleri gösterir. Bant integralleri ve ışın başına sınırlar tabloda yer alır.');
      }else{
        const list=[{name:t('Your model','Modelin'),peak_hz:freq,source:null},...targets];
        list.forEach((s,i)=>{
          const y=10+(i+1)*pitch-(compact?6:10),p=X(s.peak_hz);
          const shade=s.source===point.source?blue:ink;
          const caption=i?s.name:n(m,5)+' M☉';
          g+=label(0,compact?y-13:y+4,caption,shade,'start')+path(left,y,right,y,line,1.3);
          if(compact)g+=label(right,y-13,hz(s.peak_hz),gold,'end');
          else g+=label(p+10,y+4,hz(s.peak_hz),gold,'start');
          g+=mark(p,y,4.8,gold);
          for(const d of rows.filter(d=>d.source===s.source).sort((a,b)=>Number(a===point)-Number(b===point))){
            const bar=d.low_hz?path(X(d.low_hz),y,X(d.high_hz),y,blue,4):'';
            g+=glyph(d,X(d.nu_hz),y,blue,3.8,bar);
          }
        });
        $('key').innerHTML='<span style="color:'+gold+'">● '+t('Hawking peak','Hawking tepesi')+'</span>　<span style="color:'+blue+'">● '+
          t('observed frequency　━ band　↓ upper limit　◆ flare','gözlenen frekans　━ bant　↓ üst sınır　◆ parlama')+'</span>　'+
          t('Select a point or use the menus. Close frequencies can overlap.','Bir nokta seç veya menüleri kullan. Yakın frekanslar üst üste gelebilir.');
      }
      display('band-plot',w,floor+45,g);
      $('sed').setAttribute('aria-pressed',String(sed));
      $('gap').setAttribute('aria-pressed',String(!sed));
    }
    function draw(){
      if(previous!==m){
        const match=targets.find(d=>at(d.mass_solar))||(at(10)?targets[0]:null);
        if(!point||(previous!==undefined&&match&&match.source!==point.source))point=match||targets[0];
        previous=m;
      }
      const d=point, group=selected();
      pick.value=d.source;
      if(sample.dataset.for!==d.source){
        sample.replaceChildren(...group.map(r=>new Option([r.instrument,r.band,state(r)].filter(Boolean).join(' · '),r.id)));
        sample.dataset.for=d.source;
      }
      sample.value=d.id;
      const same=at(d.mass_solar);
      $('adopt').disabled=same;
      text('adopt',same?t('Mass selected','Kütle seçili'):t('Use ','Seç · ')+n(d.mass_solar,5)+' M☉');
      text('kind',kind(d)+(d.limit?t(' · upper limit',' · üst sınır'):'')+' · '+d.epoch);
      val('value',d.value);text('value',value(d));
      val('srcpeak',d.peak_hz);text('srcpeak',hz(d.peak_hz));
      val('ratio',d.ratio);text('ratio',n(d.ratio)+' ×');
      const detail=d.kind==='band'?t('The frequency ratio uses the geometric band centre. ','Frekans oranında bandın geometrik merkezi kullanıldı. '):
        d.id==='sgr_220'?t('220 GHz represents the 213–229 GHz mean. ','213–229 GHz ortalamasını 220 GHz ile gösterdim. '):'';
      const other=same?'':t('At your trial mass, the frequency ratio would be ','Seçtiğin deneme kütlesinde frekans oranı ')+n(d.nu_hz/freq)+t('. ', ' olurdu. ');
      text('band-info',detail+other+d.name+t(' model',' modeli')+' · '+(d.low_hz?t('at the lower band edge','bandın alt ucunda'):t('at this frequency','bu frekansta'))+
        ' hν/kT = '+n(d.x_low,3)+t('. The thermal occupation is exponentially suppressed. These observations cannot isolate Hawking photons.',
          '. Isıl doluluk üstel olarak bastırılıyor. Bu gözlemlerle Hawking fotonlarını ayırt edemiyoruz.'));
      text('band-note',note[d.ref]+(d.limit?t(' No detection.',' Sinyal saptanmadı.'):''));
      $('paper').href=d.url;text('paper',d.instrument+' · '+d.epoch+' ↗');
      $('mass-paper').href=d.mass_url;
      text('caption',d.name+' · '+group.length+t(' records',' kayıt'));
      $('band-rows').innerHTML=group.map(r=>'<tr aria-current="'+(r===d)+'"><td><a href="'+r.url+'">'+r.instrument+'</a></td><td>'+r.epoch+' '+state(r)+'</td><td>'+r.band+'</td><td>'+kind(r)+'</td><td>'+value(r).replace('<','&lt;')+'</td><td>'+n(r.ratio)+'</td></tr>').join('');
      plot();
    }
    const a=byId.get('sgr_220'), b=byId.get('cyg_221');
    text('mmresult','Sgr A* · '+value(a)+' (2017)　/　Cygnus X-1 · '+value(b)+' (1998)　≈ '+n(a.value/b.value,3)+' ×  ·  '+
      t('This compares flux densities at Earth in nearby bands. Distances, apertures and source states differ.',
        'Dünya’da yakın bantlarda ölçülen akı yoğunluklarının oranı. Uzaklıklar, aygıtların açısal çözünürlükleri ve gözlem dönemleri farklı.'));
    function use(d){
      point=d;draw();change();
    }
    pick.onchange=()=>use(targets.find(d=>d.source===pick.value));
    sample.onchange=()=>use(byId.get(sample.value));
    $('band-plot').onclick=e=>{
      const hit=e.target.closest('[data-record]');
      if(hit)use(byId.get(hit.dataset.record));
    };
    for(const k of ['sed','gap'])$(k).onclick=()=>{mode=k;plot();change();};
    $('adopt').onclick=()=>{
      const scope=document.getElementById('st-suns')?'#observations ':'';
      document.querySelector(scope+'[data-star="'+point.mass_solar+'"]').click();
    };
    $('bands-csv').onclick=()=>{
      const keys=Object.keys(rows[0]), quote=v=>'"'+String(v??'').replaceAll('"','""')+'"';
      const csv=[keys.join(','),...rows.map(r=>keys.map(k=>quote(r[k])).join(','))].join('\n')+'\n';
      const link=document.createElement('a');
      link.href=URL.createObjectURL(new Blob([csv],{type:'text/csv;charset=utf-8'}));
      link.download='PHYS400-source-bands.csv';link.click();setTimeout(()=>URL.revokeObjectURL(link.href),1000);
    };
    return {draw,plot,params:p=>{
      if(!root.hidden&&point)p.set('record',point.id);else p.delete('record');
      if(!root.hidden&&mode==='sed')p.set('spectrum','sed');else p.delete('spectrum');
    },reset:()=>{point=previous=undefined;mode='gap';}};
  })();
