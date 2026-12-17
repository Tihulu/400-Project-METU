// SPDX-License-Identifier: AGPL-3.0-only
(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const tr = document.documentElement.lang === 'tr';
  const t = (en, tur) => tr ? tur : en;
  const number = (n, digits) => n.toFixed(digits).replace('.', t('.', ','));
  const sci = n => {
    const [base, power] = n.toExponential(2).split('e');
    return number(+base, 2) + ' × 10' + power.replace(/./g, c => c === '-' ? '⁻' : '⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]);
  };
  const names = {corrected: 'study', 'pdf-corrected': 'pdf-energy', explore: 'resources',
    'ph-test': 'study', 'ph-steps': 'study', 'ph-start': 'study', hole: 'top'};
  // Show a single explanation at a time. Existing chapter and figure URLs
  // select the correct explanation before the browser scrolls to the target.
  const chapters = [...document.querySelectorAll('.guide-parts > section')];
  const links = [...document.querySelectorAll('.guide-links a')];
  function selectChapter(current) {
    for (const section of chapters) section.hidden = section !== current;
    for (const link of links) {
      if (link.hash === '#' + current.id) link.setAttribute('aria-current','location');
      else link.removeAttribute('aria-current');
    }
  }
  selectChapter($('study'));
  function route() {
    const id = location.hash.slice(1);
    if (!id) return;
    const target = $(names[id] || id);
    if (target) {
      const chapter = target.closest('.guide-parts > section');
      if (chapter) {
        selectChapter(chapter);
        if (chapter === target) $('physics').scrollIntoView();
        else target.scrollIntoView();
      }
      if (id === 'origins') {
        target.open = true;
        target.scrollIntoView();
      }
    }
    if (Object.hasOwn(names, id)) {
      history.replaceState(null, '', '#' + names[id]);
      if (!target.closest('.guide-parts')) target.scrollIntoView();
    } else if (!$(id)) {
      // The former long-form guide now has its own page. Keep all calculator parameters.
      location.replace(t('reference.html', 'reference.tr.html') + location.search + location.hash);
    }
  }
  route();
  addEventListener('hashchange', route);
  const burger = $('burger');
  function menu(show) {
    burger.setAttribute('aria-expanded', String(show));
    $('menu').classList.toggle('open', show);
  }
  burger.onclick = () => menu(! $('menu').classList.contains('open'));
  document.addEventListener('click', e => { if (!burger.contains(e.target)) menu(false); });
  addEventListener('keydown', e => {if (e.key === 'Escape') menu(false);});

  const fits = JSON.parse($('fit-data').textContent);
  const params = new URLSearchParams(location.search);
  const between = (i, min, max, fallback) => Number.isInteger(i) && i >= min && i <= max ? i : fallback;
  let idx = between(Math.round(+params.get('r') * 10), 1, 39, 10) - 1;
  let step = between(+params.get('step'), 1, 5, 1);
  let term = between(+params.get('term'), 0, 3, 0);
  let residual = params.get('plot') === 'error';
  let signs = /^[01]{4}$/.test(params.get('bits')) ? [...params.get('bits')].map(b => 1 - 2 * +b) : [1,1,1,1];
  function languageLinks() {
    for (const link of document.querySelectorAll('.langs a')) {
      const current = link.lang === document.documentElement.lang;
      if (current) link.setAttribute('aria-current', 'page');
      const p = new URLSearchParams(location.search);
      if (step > 1 || p.has('step')) p.set('step', step);
      if (idx !== 9 || p.has('r')) p.set('r', fits[idx].r);
      if (term || p.has('term')) p.set('term', term);
      if (residual || p.has('plot')) p.set('plot', residual ? 'error' : 'energy');
      if (signs.includes(-1) || p.has('bits')) p.set('bits', signs.map(s => s < 0 ? 1 : 0).join(''));
      link.href = (link.lang === 'tr' ? 'tr.html' : 'index.html') + (p.size ? '?' + p : '') + location.hash;
    }
  }
  addEventListener('hashchange', languageLinks);
  addEventListener('studyfilter', languageLinks);

  // The graph uses the eigenvalues and fit records. The logarithmic view magnifies the residuals.
  function graph(id, field) {
    const chart = $(id);
    const error = field === 'abs_error';
    const scale = field === 's';
    const ticks = scale ? [.5,.7,.9,1.1] : error ? [-15,-14,-13,-12] : [.10,.14,.18,.22];
    const x = i => 61 + i / 38 * 397;
    const y = v => 172 - (v - ticks[0]) / (ticks[3] - ticks[0]) * 140;
    const value = row => error ? Math.log10(row.abs_error) : row[field];
    const cy = row => y(value(row));
    let drawing = '';
    for (const tick of ticks) {
      drawing += `<path stroke="#354254" d="M56 ${y(tick)}H463"/><text x="49" y="${y(tick)+4}" text-anchor="end">${error ? '10⁻¹'+'⁵⁴³²'[tick+15] : number(tick, scale ? 1 : 2)}</text>`;
    }
    for (const i of [0,9,19,29,38]) {
      drawing += `<text x="${x(i)}" y="200" text-anchor="middle">${number(fits[i].r,1)}</text>`;
    }
    drawing += `<path d="M${x(idx)} 12V177" stroke="#ffbf7e" stroke-dasharray="4 4"/>`;
    if (!error) {
      const points = fits.map((row,i) => x(i) + ',' + cy(row)).join(' ');
      drawing += `<polyline fill="none" stroke="${scale ? '#ffbf7e' : '#8fe6d5'}" stroke-width="2.7" points="${points}"/>`;
    }
    if (!scale) fits.forEach((row,i) => {
      drawing += `<circle cx="${x(i)}" cy="${error ? cy(row) : y(row.vqe)}" r="3.1" fill="#ffbf7e"><title>r = ${number(row.r,1)} · ${error ? sci(row.abs_error) : number(row.vqe,10)}</title></circle>`;
    });
    drawing += `<circle cx="${x(idx)}" cy="${cy(fits[idx])}" r="6.8" fill="#10151e" stroke="#fff1d2" stroke-width="3"/>`;
    chart.innerHTML = drawing;
    if (!scale) chart.setAttribute('aria-label', error ?
      t('Absolute error on a log scale, maximum 4.59 times ten to the minus 13.', 'Logaritmik ölçekte mutlak fark. En büyük değer 4,59 çarpı 10 üzeri eksi 13.') :
      t('39 VQE estimates agree with the decreasing ground energy.', '39 VQE sonucu, azalan taban enerjisiyle örtüşüyor.'));
  }

  function pressed(group, k) {
    Array.from($(group).children).forEach((el, i) => el.setAttribute('aria-pressed', String(i === k)));
  }
  function matrix() {
    pressed('weights', term);
    const flips = [0,2,1,3], weights = [3,2,1,2], bits = ['00','01','10','11'];
    // XOR maps each column to the row selected by a Pauli string.
    let cells = '<span></span>' + bits.map(b => '<small>'+b+'</small>').join('');
    for (let row = 0; row < 4; row++) {
      cells += '<small>' + bits[row] + '</small>';
      for (let col = 0; col < 4; col++) {
        const mask = row ^ col;
        cells += `<span class="${mask === flips[term] ? 'lit' : ''}">${weights[mask]}</span>`;
      }
    }
    $('matrix').innerHTML = cells;
    $('matrix-explain').textContent = [
      t('Neither bit changes. Each diagonal entry gets 3.', 'İki bit de aynı kalır. Her köşegen elemanına 3 gelir.'),
      t('Flip the first bit. For example, 00 becomes 10 with weight 1.', 'İlk biti çevir. Örneğin 00, 1 ağırlığıyla 10 olur.'),
      t('Flip the second bit. For example, 00 becomes 01 with weight 2.', 'İkinci biti çevir. Örneğin 00, 2 ağırlığıyla 01 olur.'),
      t('Flip both bits. For example, 00 becomes 11 with weight 2.', 'İki biti de çevir. Örneğin 00, 2 ağırlığıyla 11 olur.')
    ][term];
    languageLinks();
  }
  function costs() {
    Array.from($('signs').children).forEach((el, i) => {
      el.textContent = signs[i] > 0 ? '+' : '−';
      el.setAttribute('aria-label', 'q' + (3-i) + ' = ' + el.textContent + '1 · ' + t('Flip sign','İşareti çevir'));
    });
    let total = 0;
    ['x','y','z'].forEach((axis,i) => {
      const [a,b] = [signs[i],signs[i+1]];
      const cost = (3 + a + 2*b + 2*a*b) / 2;
      total += cost;
      $('f' + axis).textContent = axis + ' = ' + cost;
    });
    $('energy').textContent = 'E = ' + total + ' × πs/16 = ' + number(total * Math.PI * fits[idx].s / 16, 8);
    $('verdict').textContent = total === 1 ?
      t('Minimum reached. Both outer pairs cost zero. Their shared qubits force the middle pair to cost one.', 'Minimumu buldun. Dıştaki çiftlerin katkısı sıfır. Ortak kübitler ortadaki çiftin katkısını bire sabitliyor.') :
      t('Try to make the two outer contributions vanish. Each sign in the middle changes two costs.', 'Dıştaki iki katkıyı sıfırlamayı dene. Ortadaki her işaret iki katkıyı birden değiştirir.');
    languageLinks();
  }
  function render() {
    const row = fits[idx];
    for (const el of document.querySelectorAll('output.r')) el.textContent = 'r = ' + number(row.r, 1);
    for (const el of [$('radius'),$('scan')]) {
      el.value = idx + 1;
      el.setAttribute('aria-valuetext', number(row.r,1));
    }
    $('scale').textContent = 's = ' + number(row.s, 6);
    $('direct').textContent = number(row.dense, 9);
    $('fit').textContent = number(row.vqe, 9);
    $('error').textContent = sci(row.abs_error);
    pressed('views', +residual);
    graph('scales', 's');
    graph('result', residual ? 'abs_error' : 'dense');
    costs();
  }
  for (const el of [$('radius'),$('scan')]) el.oninput = () => {idx = +el.value - 1; render();};
  for (const id of ['scales','result']) $(id).onclick = e => {
    const pt = new DOMPoint(e.clientX, e.clientY).matrixTransform($(id).getScreenCTM().inverse());
    idx = Math.max(0, Math.min(38, Math.round((pt.x - 61) / 397 * 38)));
    render();
  };
  Array.from($('weights').children).forEach((el,i) => el.onclick = () => {term = i; matrix();});
  Array.from($('signs').children).forEach((el,i) => el.onclick = () => {signs[i] *= -1; costs();});
  Array.from($('views').children).forEach((el,i) => el.onclick = () => {residual = !!i; render();});
  $('minimum').onclick = () => {signs = [1,-1,1,-1]; costs();};
  const tabs = Array.from($('steps').children);
  function open(n, focus = true) {
    step = n;
    tabs.forEach((tab,i) => {
      const active = n === i + 1;
      tab.setAttribute('aria-selected', String(active));
      tab.tabIndex = active ? 0 : -1;
      $('p' + (i+1)).hidden = !active;
    });
    $('prev').disabled = n === 1;
    $('count').textContent = n + ' / 5';
    $('next').textContent = (n === 5 ? t('Explore geometry','Geometriyi incele') : tabs[n].lastChild.textContent) + ' →';
    if (focus) {
      const active = tabs[n-1];
      active.focus({preventScroll:true});
      $('steps').scrollLeft = active.offsetLeft - $('steps').offsetLeft - 16;
      if ($('steps').getBoundingClientRect().top < 76) $('steps').scrollIntoView({block:'start'});
    }
    languageLinks();
  }
  tabs.forEach((el,i) => el.onclick = () => open(i+1));
  $('steps').onkeydown = e => {
    const n = {ArrowLeft:(step + 3)%5 + 1, ArrowRight:step%5 + 1, Home:1, End:5}[e.key];
    if (n) {e.preventDefault(); open(n);}
  };
  $('prev').onclick = () => open(step-1);
  $('next').onclick = () => {
    if (step === 5) { location.hash = 'geometry-guide'; }
    else open(step+1);
  };
  render(); matrix(); open(step, false);
})();


// The directory is built into both pages. No network request is needed to search.
(() => {
  const byId = id => document.getElementById(id);
  const tr = document.documentElement.lang === 'tr';
  const directory = byId('all-studies');
  const field = byId('find-study');
  const select = byId('choose-topic');
  const clear = directory.querySelector('.reset-find');
  const fold = directory.querySelector('.fold-list');
  const opener = document.querySelector('.find-link');
  const groups = [...directory.querySelectorAll('[data-topic]')];
  const items = [...directory.querySelectorAll('li')];
  const normalize = value => value.toLowerCase().normalize('NFD')
    .replace(/[\u0300-\u036f]/g, '').replace(/ı/g, 'i').replace(/[^a-z0-9]+/g, ' ').trim();
  const labels = items.map(el => normalize(el.dataset.terms + ' ' + el.closest('[data-topic]').querySelector('h3').textContent));
  const terms = new URLSearchParams(location.search);
  field.value = terms.get('find') || '';
  if ([...select.options].some(opt => opt.value === terms.get('topic'))) select.value = terms.get('topic');
  function filter() {
    const words = normalize(field.value).split(/ +/);
    let total = 0;
    items.forEach((item, i) => {
      const match = !select.value || select.value === item.closest('[data-topic]').dataset.topic;
      item.hidden = !match || !words.every(word => labels[i].includes(word));
      if (!item.hidden) total++;
    });
    groups.forEach(group => group.hidden = !group.querySelector('li:not([hidden])'));
    byId('find-count').textContent = total ? total + ' / ' + items.length :
      (tr ? 'Sonuç bulunamadı. Filtreyi temizlemeyi dene.' : 'No matches. Try clearing the filters.');
    clear.hidden = !field.value && !select.value;
  }
  function updateAddress() {
    const url = new URL(location.href);
    for (const [k,v] of [['find',field.value.trim()],['topic',select.value]]) {
      if (v) url.searchParams.set(k,v);
      else url.searchParams.delete(k);
    }
    if (directory.open) url.hash = 'all-studies';
    else if (url.hash === '#all-studies') url.hash = 'contents';
    history.replaceState(history.state,'',url);
    // Keep the experiment's language links in sync with the search.
    window.dispatchEvent(new Event('studyfilter'));
  }
  function change() {filter(); updateAddress();}
  field.addEventListener('input', change);
  select.addEventListener('change', change);
  clear.onclick = () => {field.value=''; select.value=''; change(); field.focus();};
  const goToList = () => {
    if (location.hash === '#all-studies') directory.open = true;
  };
  function closeList() {
    directory.open=false;
    opener.focus({preventScroll:true});
    byId('contents').scrollIntoView();
  }
  for (const link of document.querySelectorAll('a[href="#all-studies"]')) link.addEventListener('click', () => {
    directory.open = true;
    field.focus({preventScroll:true});
    directory.scrollIntoView();
  });
  directory.addEventListener('toggle', () => {
    if (!directory.open) {
      field.value=''; select.value=''; filter();
    }
    if (!directory.open || (location.hash !== '#all-studies' && directory.matches(':focus-within'))) updateAddress();
  });
  directory.addEventListener('keydown', e => {
    if (e.key === 'Escape' && directory.open && !field.value) closeList();
  });
  fold.onclick=closeList;
  window.addEventListener('hashchange',goToList);
  goToList();
  filter();

  // Audit the old matrix product against independent evaluations of H(r)=s(r)K.
  const fmt = (n,k=4) => n.toFixed(k).replace('.',tr?',':'.');
  const r = byId('middle-r');
  const graph = byId('repeat-graph');
  function repeat() {
    const radii = [1,+r.value/10,1];
    let running = 2 * Math.PI / 16;  // the archived Pauli sum was twice K
    const scale = radii.map(x => 0.5 * (1 + 5/(2*x)) ** 0.25);
    const archived = scale.map(s => running *= s);
    const fixed = scale.map(s => s * Math.PI / 16);
    const X = [61,225,389];
    const y = n => 180 - 470*n;
    const marks = [0,.1,.2,.3].map(n => '<path d="M37 '+y(n)+'H431" stroke="#394857"/><text x="15" y="'+(y(n)+5)+'">'+fmt(n,1)+'</text>');
    for (let i=0;i<3;i++) {
      marks.push('<text x="'+X[i]+'" y="208">r = '+fmt(radii[i],1)+'</text>');
    }
    for (const [values,col,offset] of [[archived,'#ffbf7e',-13],[fixed,'#76e5d7',22]]) {
      marks.push('<polyline fill="none" stroke="'+col+'" stroke-width="2.4" points="'+values.map((n,i)=>X[i]+','+y(n)).join(' ')+'"/>');
      values.forEach((v,i) => {
        marks.push('<circle cx="'+X[i]+'" cy="'+y(v)+'" r="5" fill="'+col+'"/>');
        // If the last two values swap order, put each label outside the interval.
        const side = i===2 && archived[i] < fixed[i] ? -offset+9 : offset;
        marks.push('<text x="'+X[i]+'" fill="'+col+'" y="'+(y(v)+side)+'">'+fmt(v)+'</text>');
      });
    }
    graph.innerHTML = marks.join('');
    const describe = (arr) => arr.map(n=>fmt(n)).join(' → ');
    graph.setAttribute('aria-label',(tr?'İlk döngü ':'Original loop ')+describe(archived)+(tr?'. Düzeltilmiş ':'. Corrected ')+describe(fixed));
    byId('middle-out').textContent = 'r = '+fmt(radii[1],1);
    byId('repeat-text').textContent = tr
      ? 'r = 1 için ilk döngüde enerji '+fmt(archived[0])+' → '+fmt(archived[2])+'. Düzeltmeden sonra her iki değer de '+fmt(fixed[0])+'.'
      : 'At r = 1, the original loop gives '+fmt(archived[0])+' → '+fmt(archived[2])+'. Both corrected visits give '+fmt(fixed[0])+'.';
  }
  r.oninput = repeat;
  repeat();

  // Use the observatory's constants, including the nominal solar mass parameter.
  const kg = byId('mass-scale'), solar = 1.3271244e20/6.67430e-11;
  const presets = [...document.querySelectorAll('.scale-presets button')];
  function sci(n) {
    const [base, power] = n.toExponential(2).split('e');
    return fmt(+base,2)+' × 10'+String(+power).replace(/./g,c => c==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]);
  }
  function thermal(mass, choice) {
    const boltzmann = 1.380649e-23;
    const temp = 6.62607015e-34 * 299792458**3 / (16*Math.PI**2 * 6.67430e-11 * mass * boltzmann);
    byId('mass-out').textContent = sci(mass)+' kg';
    kg.setAttribute('aria-valuetext',byId('mass-out').textContent);
    byId('temp-est').textContent = sci(temp)+' K';
    byId('energy-est').textContent = sci(temp*boltzmann/1.602176634e-13)+' MeV';
    const target = new URL(byId('open-observatory').href);
    target.searchParams.set('mass',String(mass));
    byId('open-observatory').href = target;
    for (const btn of presets) btn.setAttribute('aria-pressed',String(btn===choice));
  }
  kg.oninput = () => thermal(10**+kg.value);
  for (const btn of presets) btn.onclick = () => {
    const mass = +btn.dataset.kg || +btn.dataset.solar*solar;
    kg.value = Math.log10(mass);
    thermal(mass,btn);
  };
  presets[1].click();
})();
