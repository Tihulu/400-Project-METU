// SPDX-License-Identifier: AGPL-3.0-only
;(() => {
  'use strict';
  const $ = id => document.getElementById('qsky-'+id);
  const tr = document.documentElement.lang === 'tr', t = (en, turkish) => tr ? turkish : en;
  const fmt = (x, precision=4) => x.toLocaleString(tr?'tr-TR':'en-US', {
    maximumSignificantDigits:precision, useGrouping:false,
    notation: x && (x < .001 || x >= 1e5) ? 'scientific' : 'standard'
  }).replace('E','e');
  const bridge = window.QBridge, pi = Math.PI;
  const hbar = 6.62607015e-34/(2*pi*1.602176634e-19*1e6); // MeV s
  const grid = study.photons.map(([w,W]) => [Math.log(w),Math.log(W)]);
  function transmission(w) {
    const x = Math.log(w), i = grid.findIndex(p => p[0] >= x);
    const [a,u] = grid[i-1], [b,v] = grid[i];
    return Math.exp(u+(v-u)*(x-a)/(b-a));
  }
  let mass = Number(document.getElementById('sk-mass')?.value || 2e12);
  let measured = 0, imported = null;
  function settings() {
    if (!$('seed').value || !$('seed').validity.valid) return null;
    return {kind:'hawking', w:+$('w').value, shots:+$('shots').value, seed:+$('seed').value};
  }
  function spectrum() {
    const w=+$('w').value, W=transmission(w);
    const energy=w*hbar*299792458**3/(6.67430e-11*mass);
    $('energy').textContent = mass>0 && Number.isFinite(energy) ? (energy<.001?fmt(energy*1e6)+' eV':fmt(energy)+' MeV') : '—';
    $('weight').textContent = fmt(W);
    $('rate').textContent = settings() ? fmt(W*measured/(pi*hbar)) : '—';
  }
  function circuit(angles) {
    const y = j => 17+34*j;
    let wires='', gates='';
    for (let j=0; j<6; j++) {
      const row=y(j), name=(j<3?'A':'B')+(j%3);
      wires += `<text x="2" y="${row+4}">${name}</text><text x="24" y="${row+4}">|0⟩</text>
        <path d="M47 ${row}H302" stroke="#7990a4"/>`;
    }
    angles.forEach((angle,j) => {
      const row=y(j), x=162+34*j;
      gates += `<g transform="translate(0 ${row})">
        <rect x="51" y="-13" width="93" height="26" rx="5" fill="#16353e" stroke="#7bdbeb"/>
        <text x="97" y="4" text-anchor="middle">Rᵧ ${fmt(angle,3)}</text>
        <g transform="translate(${x} 0)" stroke="var(--gold)" stroke-width="1.6">
          <path d="M0 0V102"/><circle r="4" fill="var(--gold)"/>
          <circle cy="102" r="9" fill="#101722"/><path d="M0 93v18M-9 102h18"/>
        </g>
        <rect x="256" y="-12" width="35" height="24" rx="4" fill="#213143" stroke="#acbaca"/>
        <text x="273" y="4" text-anchor="middle">Z</text></g>`;
    });
    $('circuit').innerHTML = wires+gates;
    $('angles').textContent = angles.map((x,j)=>'θ'+j+' = '+fmt(x,5)).join(', ');
  }
  function histogram(probs,counts,shots) {
    const table=$('counts').tBodies[0];
    table.replaceChildren();
    probs.forEach((p,n) => {
      const row=table.insertRow(), label=document.createElement('th');
      label.scope='row';
      label.textContent=n.toString(2).padStart(3,'0');
      row.append(label);
      row.insertCell().textContent=n;
      const bars=row.insertCell();
      for (const value of [p*shots,counts[n]]) {
        const bar=document.createElement('i');
        bar.style.width=(100*Math.log1p(value)/Math.log1p(shots))+'%';
        bars.append(bar);
      }
      row.insertCell().textContent=fmt(p*shots,6);
      row.insertCell().textContent=counts[n];
    });
    const tail=shots*(1-probs[0]);
    $('rare').textContent=t('Expected shots with n > 0','n > 0 için beklenen ölçüm sayısı')+
      ' ≈ '+fmt(tail)+t('. Observed ','. Gözlenen ')+(shots-counts[0])+'.';
  }
  function render() {
    const {w,shots,seed}=settings(), q=Math.exp(-8*pi*w);
    const angles=[1,2,4].map(weight=>2*Math.atan(q**(weight/2)));
    // Marginalize B. Each independent pair carries bit 2^j in both registers.
    const probabilities=Array.from({length:8},(_,n)=>angles.reduce((p,angle,j)=>
      p*((n>>j)&1 ? Math.sin(angle/2)**2 : Math.cos(angle/2)**2),1));
    const counts=imported ? imported.counts : bridge.sample(probabilities,shots,seed);
    const mean=xs=>xs.reduce((sum,x,n)=>sum+n*x,0);
    measured=mean(counts)/shots;
    $('value').textContent=w.toFixed(2).replace('.',tr?',':'.');
    $('source').textContent=imported ? t('Imported counts · ','Yüklenen sayımlar · ')+imported.backend
      : t('Ideal circuit simulation in this browser','Bu tarayıcıda ideal devre simülasyonu');
    $('bose').textContent=fmt(q/(1-q));
    $('target').textContent=fmt(mean(probabilities));
    $('mean').textContent=fmt(measured);
    circuit(angles);
    histogram(probabilities,counts,shots);
    spectrum();
  }
  function restart() {
    imported=null;
    const hint=$('bridge').querySelector('.qb-status');
    if(hint) hint.textContent='';
    if (!settings()) {
      $('source').textContent=t('Choose an integer seed from 0 to 4294967295.','0 ile 4294967295 arasında bir tam sayı gir.');
      $('seed').setAttribute('aria-invalid','true');
      for (const id of ['mean','rate','rare']) $(id).textContent='—';
      $('counts').tBodies[0].replaceChildren();
      return;
    }
    $('seed').removeAttribute('aria-invalid');
    render();
  }
  for(const name of ['w','shots','seed']) $(name).addEventListener('input',restart);
  $('next').onclick=()=>{
    $('seed').value=settings() ? (+$('seed').value+1)%4294967296 : 400;
    restart();
  };
  $('reset').onclick=()=>{
    $('seed').value=400;
    $('shots').value=8192;
    $('w').value=.12;
    restart();
  };
  window.addEventListener('skymass',ev=>{mass=ev.detail.kg; spectrum();});
  bridge.controls($('bridge'),settings,(counts,backend)=>{
    imported={counts,backend};
    render();
  });
  render();
})();
