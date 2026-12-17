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
  // Each SVG is a second way to operate a native select. Only recorded points
  // can be picked, even where the universal frequency grid is denser.
  function linkPlot(svg, select, xs, summary) {
    const active = select.selectedIndex;
    svg.setAttribute('aria-valuemin', 1);
    svg.setAttribute('aria-valuemax', xs.length);
    svg.setAttribute('aria-valuenow', active + 1);
    svg.setAttribute('aria-valuetext', select.selectedOptions[0].text + ' · ' + summary);
    function choose(index) {
      if (index === active || index < 0 || index >= xs.length) return;
      select.selectedIndex = index;
      select.dispatchEvent(new Event('change', {bubbles:true}));
    }
    svg.onclick = event => {
      // Map the click to SVG coordinates, including mobile scaling.
      const {x} = new DOMPoint(event.clientX,event.clientY).matrixTransform(svg.getScreenCTM().inverse());
      const closest = xs.reduce((best,p,i) => Math.abs(p-x)<Math.abs(xs[best]-x) ? i : best, 0);
      choose(closest);
    };
    svg.onkeydown = event => {
      const keys = {ArrowLeft:active-1, ArrowDown:active-1, ArrowRight:active+1,
        ArrowUp:active+1, Home:0, End:xs.length-1};
      if (!Object.hasOwn(keys,event.key)) return;
      event.preventDefault();
      choose(keys[event.key]);
    };
  }
  const swatches = ['#ffbf7e','#85dccc','#94bcff','#efa5d7'];
  const power = n => '10' + [...String(n)].map(c => c === '-' ? '⁻' : '⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join('');
  function symbol(index, x, y, r) {
    const shapes = [
      `<circle r="${r}"/>`,
      `<rect x="${-r}" y="${-r}" width="${2*r}" height="${2*r}"/>`,
      `<path d="M0 ${-1.3*r} L${1.25*r} ${r} H${-1.25*r} Z"/>`,
      `<path d="M0 ${-1.4*r} L${1.4*r} 0 L0 ${1.4*r} L${-1.4*r} 0 Z"/>`
    ];
    return `<g transform="translate(${x} ${y})" fill="${swatches[index]}" stroke="#121a25" stroke-width="1.25">${shapes[index]}</g>`;
  }
  function errorPlot(id, select, series, summary, guide = null) {
    const svg = get(id);
    const modes = select === get('ell');
    const ticks = [...select.options];
    const axis = ticks.map(o => modes ? +o.value : Math.log10(+o.value));
    const inset = modes ? 38 : 0;
    const xs = axis.map(n => 54+inset + (336-2*inset)*(n-axis[0])/(axis.at(-1)-axis[0]));
    const active = select.selectedIndex;
    // The four fitted methods have positive errors. The analytic control
    // can be exactly zero and always appears in the linear bars below.
    const values = series.flat().concat(guide || []);
    const low = Math.floor(Math.log10(Math.min(...values)));
    const high = Math.ceil(Math.log10(Math.max(...values)));
    const y = n => 14 + (high-Math.log10(n))*142/(high-low);
    const gap = Math.ceil((high-low)/5);
    let markup = `<path d="M${xs[active]} 10V161" stroke="#ffbf7e" opacity=".12" stroke-width="27"/>`;
    for (let k=high; k>=low; k-=gap) {
      const py = y(10**k);
      markup += `<path d="M49 ${py}H399" stroke="#334154"/><text x="42" y="${py+5}" text-anchor="end">${power(k)}</text>`;
    }
    for (const [i, tick] of ticks.entries()) {
      const color = i === active ? swatches[0] : '#c6d3e2';
      markup += `<path d="M${xs[i]} 159v5" stroke="${color}"/><text x="${xs[i]}" y="185" text-anchor="middle" fill="${color}">${tick.text}</text>`;
    }
    const line = rows => rows.map((n,i) => xs[i]+','+y(n)).join(' ');
    if (guide) {
      markup += `<polyline points="${line(guide)}" stroke="#b3bfce" stroke-width="2" stroke-dasharray="6 5" fill="none"/>`;
    }
    // Distinct integer angular modes are displayed as pairs of points.
    if (!modes) {
      series.forEach((v,i) => {
        markup += `<polyline points="${line(v)}" fill="none" stroke="${swatches[i]}" stroke-width="2.25"/>`;
      });
    } else {
      xs.forEach((x,i) => {
        markup += `<path d="M${x} ${y(series[0][i])}V${y(series[1][i])}" stroke="#67839d" stroke-width="2"/>`;
      });
    }
    series.forEach((v,i) => v.forEach((n,j) => {
      markup += symbol(i,xs[j],y(n),j === active ? 5.7 : 4.1);
    }));
    svg.innerHTML = markup;
    linkPlot(svg, select, xs, summary);
  }
  // The field spectrum always uses the highest-resolution fit and D = 8.
  function spectrum(w) {
    const grid = study.flux;
    const point = grid.find(d => Math.abs(d.w-w)<1e-10);
    const x = f => 42 + 385*f/.6, y = p => 138 - p*2e5;
    const marks = [0,2,4,6].map(n => {
      const by = y(n/1e4);
      return `<path d="M42 ${by}H427" stroke="#334154"/><text x="32" y="${by+5}" text-anchor="end">${n}</text>`;
    });
    for (const f of [0,.15,.30,.45,.60]) {
      marks.push(`<text x="${x(f)}" y="168" text-anchor="middle">${fmt(f,2)}</text>`);
    }
    const line = grid.map(d => x(d.w)+','+y(d.power)).join(' ');
    const px=x(point.w), py=y(point.power);
    const choices = [...selects[0].options].map(option =>
      grid.find(d => Math.abs(d.w-option.value)<1e-10));
    const dots = choices.map(d =>
      `<circle cx="${x(d.w)}" cy="${y(d.power)}" r="4.25" fill="#121a25" stroke="#87d9cd" stroke-width="2"/>`);
    get('spectrum').innerHTML = marks.join('') + `
      <polygon points="${x(grid[0].w)},138 ${line} 427,138" fill="#87d9cd" opacity=".09"/>
      <polyline fill="none" stroke="#87d9cd" stroke-width="2.6" points="${line}"/>
      <path d="M${px} 138 V${py}" stroke="#ffcc94" stroke-dasharray="4 3"/>
      ${dots.join('')}<circle r="6" cx="${px}" cy="${py}" fill="#ffcc94"/>`;
    get('point').textContent = 'Mω = '+fmt(point.w,2)+'  ·  M dP/dω = '+fmt(point.power*1e4,5)+' × 10⁻⁴';
    linkPlot(get('spectrum'), selects[0], choices.map(d => x(d.w)), get('point').textContent);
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
      [t('Expected empty negative bins','Boş kalması beklenen negatif frekans aralıkları'), fmt(r.empty_bins,1)+' / 53'],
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
    const sweep = study.thermalOpt.filter(d => !d.budget || d.budget === val('budget'));
    const data = sweep.filter(d => d.w === w);
    const control = data.find(d => d.method === 'direct');
    const trained = methods.filter(([key]) => key !== 'direct');
    const errors = trained.map(([key]) => [...selects[1].options].map(o =>
      sweep.find(d => d.method === key && d.w === +o.value)[field]));
    const selected = trained.map(([key,label]) =>
      label+' '+fmt(data.find(d => d.method===key)[field])).join(', ');
    errorPlot('errors',selects[1],errors,selected);
    bars('results', methods.map(([key,label]) =>
      [label, data.find(d => d.method === key)[field], key === 'parallel']));
    display('target', [
      [t('Target','Hedef')+' · n̄₈',fmt(control.target,8)],
      [t('Direct runs with zero quanta','Doğrudan hazırlamada hiç kuanta görülmeyen denemeler'),control.zero_reads+' / '+control.repeats]
    ]);
  }
  function pairs(w) {
    const grid = study.squeeze.filter(row => row.w === w && 2**row.bits === val('levels'))
      .sort((a,b) => a.steps-b.steps);
    const d = grid.find(row => row.steps === val('steps'));
    const delta = row => Math.abs(row.n_circuit-row.n_generator);
    const reference = grid.map(row => delta(grid.at(-1))*(grid.at(-1).steps/row.steps)**2);
    const reading = 'N = '+d.steps+'  ·  |Δn̄| = '+fmt(delta(d),8);
    get('step-error').textContent = reading;
    errorPlot('convergence',get('steps'),[grid.map(delta)],reading,reference);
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
    const grid = study.packet.filter(row => row.w === val('wp') && row.case === get('width').value)
      .sort((a,b) => a.ell-b.ell);
    const d = grid.find(row => row.ell === val('ell'));
    const deltas = ['plane','weighted'].map(key => grid.map(row => Math.abs(row.transmitted-row[key])));
    const reading = '|T − Γ| = '+fmt(deltas[0][d.ell],8)+'  ·  |T − ⟨Γ⟩| = '+fmt(deltas[1][d.ell],8);
    get('wave-delta').textContent = reading;
    errorPlot('differences',get('ell'),deltas,reading);
    bars('wavebars', [
      [t('Transmitted · T','Geçen · T'),d.transmitted,true],
      [t('Reflected','Yansıyan'),d.reflected]
    ]);
    display('transmission', [
      [t('Packet average · ODE','Paket ortalaması · ODE')+' · ⟨Γ⟩',fmt(d.weighted,8)],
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
  // Expose the selected demonstration when arriving from the research guide.
  function openStudy() {
    const tab = tabs.find(el => el.getAttribute('aria-controls') === location.hash.slice(1));
    if (tab) {
      tab.click();
      root.scrollIntoView();
    }
  }
  window.addEventListener('hashchange', openStudy);
  window.addEventListener('load', openStudy, {once:true});
  openStudy();
  refresh();
})();
