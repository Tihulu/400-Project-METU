// SPDX-License-Identifier: AGPL-3.0-only
;(() => {
  const root = document.querySelector('#hawking-lab');
  const get = key => document.getElementById('hl-' + key);
  const tr = document.documentElement.lang === 'tr';
  const t = (en, turkish) => tr ? turkish : en;
  const val = key => Number(get(key).value);
  const fmt = (n, digits = 6) => {
    if (n === null) return '—';
    const repr = n && Math.abs(n) < 1e-4 ? n.toExponential(3) : n.toFixed(digits);
    return tr ? repr.replace('.', ',') : repr;
  };
  const display = (target, pairs) => {
    get(target).innerHTML = pairs.map(([key, value]) =>
      `<div><dt>${key}</dt><dd>${value}</dd></div>`).join('');
  };
  function bars(target, values) {
    const max = Math.max(...values.map(v => v[1]), Number.EPSILON);
    get(target).innerHTML = values.map(([label, n, primary]) =>
      `<div class="hl-line${primary ? ' hl-focus' : ''}"><span>${label}</span>
       <b>${fmt(n)}</b><div aria-hidden="true"><i style="width:${100*n/max}%"></i></div></div>`).join('');
  }
  // The field spectrum always uses the highest-resolution fit and D = 8.
  function spectrum(w) {
    const grid = study.flux;
    const point = grid.find(d => Math.abs(d.w-w)<1e-10);
    const x = f => 42 + 390*f/.6, y = p => 138 - p*2e5;
    const marks = [0,2,4,6].map(n => {
      const by = y(n/1e4);
      return `<path d="M42 ${by}H432" stroke="#334154"/><text x="32" y="${by+5}" text-anchor="end">${n}</text>`;
    });
    for (const f of [0,.15,.30,.45,.60]) {
      marks.push(`<text x="${x(f)}" y="160" text-anchor="middle">${fmt(f,2)}</text>`);
    }
    const line = grid.map(d => x(d.w)+','+y(d.power)).join(' ');
    const px=x(point.w), py=y(point.power);
    get('spectrum').innerHTML = marks.join('') + `
      <polygon points="${x(grid[0].w)},138 ${line} 432,138" fill="#87d9cd" opacity=".09"/>
      <polyline fill="none" stroke="#87d9cd" stroke-width="2.6" points="${line}"/>
      <path d="M${px} 138 V${py}" stroke="#ffcc94" stroke-dasharray="4 3"/>
      <circle r="5" cx="${px}" cy="${py}" fill="#ffcc94"/>`;
    get('point').textContent = 'Mω = '+fmt(point.w,2)+'  ·  M dP/dω = '+fmt(point.power*1e4,5)+' × 10⁻⁴';
  }
  function ray(w) {
    spectrum(w);
    const d = study.ray.find(row => row.w === w && row.bits === val('bits'));
    display('temperature', [
      [t('Ideal QFT · MT','İdeal QFT · MT'), fmt(d.MT, 8)],
      [t('Reference','Referans') + ' · 1/(8π)', fmt(d.MT_reference, 8)],
      [t('Relative error','Bağıl hata'), fmt(100*d.relative_error, 4) + '%'],
      [t('Fitted ratio','Kestirilen oran') + ' · q', fmt(d.ratio, 8)],
      [t('VQE · quanta per mode','VQE · mod başına kuanta'), fmt(d.n_vqe, 8)]
    ]);
    const r = study.counts.find(row => row.w === w && row.shots === val('shots'));
    display('readout', [
      [t('Finite MT estimates','Sonlu MT kestirimleri'), (r.repeats - r.missing) + ' / ' + r.repeats],
      [t('Expected empty negative bins','Beklenen boş negatif frekans aralığı'), fmt(r.empty_bins,1)+' / 53'],
      [t('Median MT','Ortanca MT'), fmt(r.median)],
      [t('10–90% range','%10–90 aralığı'), r.median === null ? '—' : fmt(r.p10,5)+' – '+fmt(r.p90,5)]
    ]);
    get('readout').classList.toggle('hl-warn',r.missing>0);
  }
  function fit(w) {
    const field = get('metric').value;
    const methods = [
      ['parallel', t('Parallel Rotosolve','Paralel Rotosolve')],
      ['rotosolve', t('Serial Rotosolve','Sıralı Rotosolve')],
      ['shift_gd', t('Parameter-shift GD','Parametre kaydırmalı gradyan inişi')],
      ['spsa', 'SPSA'], ['direct', t('Direct rotations','Doğrudan hazırlama')]
    ];
    const data = study.thermalOpt.filter(d => d.w === w && (!d.budget || d.budget === val('budget')));
    const control = data.find(d => d.method === 'direct');
    bars('results', methods.map(([key,label]) =>
      [label, data.find(d => d.method === key)[field], key === 'parallel']));
    display('target', [
      [t('Target','Hedef')+' · n̄₈',fmt(control.target,8)],
      [t('Direct runs with zero quanta','Doğrudan hazırlamada sıfır sayım'),control.zero_reads+' / '+control.repeats]
    ]);
  }
  function pairs(w) {
    const d = study.squeeze.find(row => row.w === w && row.steps === val('steps') &&
      2**row.bits === val('levels'));
    bars('pairbars', [
      [t('Circuit','Devre'),d.n_circuit,true],
      [t('Finite generator','Sonlu üreteç'),d.n_generator],
      [t('Finite thermal state','Sonlu ısıl durum'),d.n_cutoff],
      [t('All levels','Tüm düzeyler'),d.n_exact]
    ]);
    display('circuit', [
      [t('Entropy (bits)','Entropi (bit)'),fmt(d.entropy_bits)],
      [t('Fidelity to finite evolution','Sonlu evrimle örtüşme'),fmt(d.fidelity_generator,8)],
      [t('Qubits','Kübitler'),d.bits*2],
      [t('CX gates','CX kapıları'),d.cx]
    ]);
  }
  function wave() {
    const d = study.packet.find(row => row.w === val('wp') && row.ell === val('ell')
      && row.case === get('width').value);
    bars('wavebars', [
      [t('Transmitted','Geçen'),d.transmitted,true],
      [t('Reflected','Yansıyan'),d.reflected]
    ]);
    display('transmission', [
      [t('Packet average · ODE','Paket ortalaması · ODE'),fmt(d.weighted,8)],
      [t('Packet error','Paket hatası')+' · |Δ|',fmt(Math.abs(d.transmitted-d.weighted),8)],
      [t('Plane wave · Γ','Düzlem dalga · Γ'),fmt(d.plane,8)],
      [t('Grid points','Izgara noktaları'),2**d.qubits],
      [t('Steps','Adımlar')+' · Δτ = '+fmt(d.dt,2),d.steps]
    ]);
    get('tail').textContent = d.ell === 2 && d.w === 0.12 ?
      t('In this weak channel even the initial tail near the barrier matters. Try the wider packet.',
        'Bu zayıf kanalda paketin başlangıçta engele yakın kuyruğu bile önemli. Daha geniş paketi dene.') :
      t('A wider packet in space samples a narrower range of frequencies.',
        'Konumda daha geniş bir paket daha dar bir frekans aralığını örnekler.');
  }
  const selects = [...root.querySelectorAll('select[data-w]')];
  function frequencies(select, rows) {
    for (const w of new Set(rows.map(r => r.w))) select.add(new Option(fmt(w,2), w));
    select.value = '0.12';
  }
  selects.forEach(s => frequencies(s,study.ray));
  frequencies(get('wp'),study.packet);
  function refresh() {
    const w = +selects[0].value;
    ray(w); fit(w); pairs(w); wave();
  }
  root.addEventListener('change', ({target}) => {
    if (selects.includes(target)) selects.forEach(s => s.value = target.value);
    refresh();
  });
  const tabs = [...root.querySelectorAll('[data-study]')];
  for (const tab of tabs) tab.addEventListener('click', () => {
    for (const other of tabs) {
      other.setAttribute('aria-pressed',String(other === tab));
      get(other.dataset.study).hidden = other !== tab;
    }
  });
  refresh();
})();
