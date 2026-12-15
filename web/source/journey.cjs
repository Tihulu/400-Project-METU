// SPDX-License-Identifier: AGPL-3.0-only
// The lab reuses the site's particle, packet and sky calculators and their data.
const fs=require('node:fs')
module.exports=function build({table,read,out}){
  const steps=[
    ['top','VQE Lab','VQE Lab'],['control','Poster · normalization','Poster · normalizasyon'],
    ['particle-lab','Particle energy','Parçacık enerjisi'],['packet-lab','Wave packet','Dalga paketi'],
    ['geometry','Shell geometry','Kabuk geometrisi'],['circuit','Position and circuit','Konum ve devre'],
    ['fit','Energy from counts','Sayımlardan enerji'],['results','VQE and theory','VQE ve teori'],
    ['counts','A single run','Tek bir deney'],['accuracy','Errors','Hatalar'],
    ['discussion','What can we resolve?','Neyi ayırt edebiliyoruz?'],['resolution','3–8 qubits','3–8 kübit'],
    ['readout','Aer and fresh fits','Aer ve yeni denemeler'],['hawking','Hawking modes','Hawking modları'],
    ['sky-lab','Photon flux and stellar masses','Foton akısı ve yıldız kütleleri'],['observation','Recorded spectra','Kayıtlı spektrumlar'],
    ['quantum-bridge','Qiskit experiments','Qiskit deneyleri'],['synthesis','Discussion','Tartışma'],
    ['conclusion','Conclusion','Sonuç'],['reproduce','Code and data','Kod ve veri']]
  const options=steps.map(([id,en,tr],i)=>'<option value="'+id+'">'+(i?String(i).padStart(2,'0')+' · ':'')+'«'+en+'|'+tr+'»</option>').join('')
  const replace=(s,needle,value)=>{
    if(!s.includes(needle))throw Error('Missing lab template anchor '+needle)
    return s.replace(needle,()=>value)
  }
  const mainLinks=s=>s.replaceAll('href="observatory/','href="../observatory/').replaceAll('ROOT_URL','REPO/blob/main/').replaceAll('ICON(reset)','↺ ')
    .replaceAll('href="#presentation-','href="../«index.html|tr.html»#presentation-')
  const over=(s,i)=>s.replace('class="eyebrow">','class="over">'+i+' &nbsp; / &nbsp; ')
  const particle=over(mainLinks(read('particle.in')),'02')
    .replaceAll('01 · ','02 · ').replace(/<div class="pt-run">.*?<\/div>/s,
      '<a class="pt-run" href="#compare-masses">«Compare all particles here|Bu konumda parçacıkları karşılaştır» ↓</a>')
    .replace('PACKET_PANEL',()=>read('compare.in')+read('packet.in').replaceAll('02 · ','03 · '))
  const sky=over(mainLinks(read('sky.in')),14)
    .replace('STELLAR_PANEL','<div class="sk-multi"><span>«Stellar masses · plasma, orbits and the shadow|Yıldız kütleleri · plazma, yörüngeler ve gölge»</span><a id="st-transfer" href="#observations" hidden>«Compare this mass with VQE and observations|Bu kütlede VQE ile gözlemleri karşılaştır» ↓</a><a id="st-ten" href="#observations">«Open the stellar experiment|Yıldız kütlesi deneyini aç» ↓</a></div>')
    .replace('QSKY_PANEL',()=>mainLinks(read('qsky.in')))
    .replace('<div class="sk-route">',()=>read('distance.in')+read('bands.in')+'<div class="sk-route">')
  const bridge=over(mainLinks(read('bridge.in')),16).replace('href="#measurements"','href="#control"')
  const extended=read('extended.in').replace(/>(08|09|10)　\/　/g,(_,i)=>'>'+(Number(i)+3)+'　/　')
  const more=read('skyextra.in').replaceAll('"discussion"','"synthesis"').replaceAll('#discussion','#synthesis')
    .replace(/>(11|12|13)　\/　/g,(_,i)=>'>'+({11:15,12:17,13:18})[i]+'　/　')
    .replace('value="938272089.43">Proton</option>','value="938272089.43">Proton</option><option value="939565421.94">«Neutron|Nötron»</option>')
    .replace('Would this appear in a gamma-ray telescope?|Bir gama ışını teleskobu ne görürdü?', 'How do the saved Aer counts change the prediction?|Kayıtlı Aer sayımları tahmini ne kadar değiştiriyor?')
    .replace('<p class="wide">',()=>read('align.in')+'<p class="wide">')
  const split=more.indexOf('<section class="wrap exp" id="synthesis"')
  if(split<0)throw Error('Missing discussion')
  let template=read('research.in')
  for(const [key,value] of Object.entries({STEP_OPTIONS:options,PARTICLE_PANEL:particle,
    MODES_PANEL:read('modes.in'),EXTENDED_PANELS:extended,SKY_PANEL:sky,OBSERVATION_PANEL:more.slice(0,split),BRIDGE_PANEL:bridge,SYNTHESIS_PANEL:more.slice(split)}))
    template=replace(template,key,value)
  const [poster,fixedCheck,thermalCheck]=read('checks.in').split('<!-- next -->')
  template=replace(template,'<section class="wrap" id="particle-lab">',poster+'<section class="wrap" id="particle-lab">')
  template=replace(template,'<p id="dimensions"></p>','<p id="dimensions"></p>'+fixedCheck)
  template=replace(template,'<details><summary>«Independent check of temperature',thermalCheck+'<details><summary>«Independent check of temperature')
  // Only select the fields displayed in the lab. These CSV files have no quoted commas.
  function project(file,count,fields){
    const [names,...lines]=read('../../further/'+file+'.csv').trim().split(/\r?\n/)
    const keys=names.split(','),indexes=fields.split(' ').map(k=>keys.indexOf(k))
    if(lines.length!==count||indexes.includes(-1))throw Error(file+' changed layout')
    return lines.map(line=>{
      const row=line.split(',')
      if(row.length!==keys.length)throw Error('Malformed row in '+file)
      return indexes.map(i=>{
        if(['method','target','mode','direction'].includes(keys[i]))return row[i]
        if(row[i]===''||!Number.isFinite(+row[i]))throw Error('Non-numeric field in '+file)
        return +row[i]
      })
    })
  }
  const checks={
    targets:project('radial_targets',3003,'M r target direction step a exact ideal sampled'),
    solver:project('optimizers',121,'mode method exact_gap heldout_energy'),
    lc:project('lanczos',13,'q dimension energy residual').map(([q,dimension,energy,residual])=>({q,dimension,energy,residual})),
    thermal:project('thermal_optimizers',45,'w method budget fit_median readout_median zero_reads'),
    squeeze:table('../further/squeezing.csv',90),modern:table('../further/modern.csv',9),fixed:table('../further/shell.csv',7)
  }
  const blocks=['bridge','packet','particle','qsky','sky','journey','modes']
  fs.writeFileSync(out+'course.css',blocks.map(name=>read(name+'.css')).join('\n'))
  const photons=table('../further/photon_barrier.csv',532).map(row=>[row.w,row.weight])
  const flux=table('../further/horizon_flux.csv',30).map(({w,n_vqe})=>({w,n_vqe}))
  const modes=table('data/modes_counts.csv',384)
  const header='// SPDX-License-Identifier: AGPL-3.0-only\n;(()=>{\nconst study=Object.assign({egret:window.PhysData.obs,fieldShots:window.PhysData.noise},'+JSON.stringify({photons,flux,checks,modes})+');\n'
  const source=replace(read('sky.js'),"txt('rate',format(8*kt*numberIntegral/hbar)",
    "window.dispatchEvent(new CustomEvent('labflux',{detail:{rate:8*kt*numberIntegral/hbar,mass:thermalMass/kt}}));\n    txt('rate',format(8*kt*numberIntegral/hbar)")
  const calc=replace(read('particle.js'),"    update();\n    $('fallback').hidden=true;",
    "    update(window.restoreParticle());\n    $('fallback').hidden=true;")
  fs.writeFileSync(out+'course.js',[header,read('../observatory/data.js'),read('../observatory/physics.js'),read('checks.js'),read('journey.js'),read('bridge.js'),read('packet.js'),calc,read('qsky.js'),read('bands.js'),source,read('modes.js'),'})();\n'].join('\n'))
  return template
}
