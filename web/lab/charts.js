// SPDX-License-Identifier: AGPL-3.0-only
// Draw the stored measurements directly. Connecting segments are visual guides.
;(() => {
  'use strict';
  const cyan = '#7fdfd2', orange = '#ffbd7d', white = '#eff8ff', blue = '#68c4ec';
  // Keep the number formatters across redraws while the radius slider moves.
  const formats = new Map();
  function fmt(v, tr, digits = 1) {
    const locale = tr ? 'tr-TR' : 'en-US', key = locale + digits;
    if (!formats.has(key)) formats.set(key, new Intl.NumberFormat(locale, {
      maximumFractionDigits: digits, useGrouping: false
    }));
    return formats.get(key).format(v).replace('-', '−');
  }
  const line = (x1, y1, x2, y2, color, width = 1, dash = '') =>
    `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${color}" stroke-width="${width}" stroke-dasharray="${dash || 'none'}"/>`;
  const label = (x, y, value, anchor = 'middle', color = '#b7cbd8') =>
    `<text x="${x}" y="${y}" text-anchor="${anchor}" fill="${color}">${value}</text>`;
  const dot = (x, y, r, color, title) =>
    `<circle cx="${x}" cy="${y}" r="${r}" fill="${color}"><title>${title}</title></circle>`;

  // Use integer tick indices, keeping zero exactly on its gridline for signed errors.
  function ticks(min, max) {
    const target = (max - min || 1) / 5;
    const power = 10 ** Math.floor(Math.log10(target));
    const step = power * [1, 2, 2.5, 5, 10].find(n => n * power >= target);
    const lo = Math.floor(min / step), hi = Math.ceil(max / step);
    return Array.from({length: hi - lo + 1}, (_, i) => (lo + i) * step);
  }

  function frame(id, tr, xs, ys, yTitle, xTitle, selected) {
    const svg = document.getElementById(id);
    const w = Math.round(svg.getBoundingClientRect().width) || 540;
    const small = w < 420, bars = id === 'hist';
    const h = Math.round(Math.max(222, Math.min(id === 'scan' ? 350 : 285, w * .51)));
    const font = small ? 11 : 12;
    const yText = ys.map(v => fmt(v, tr, 6));
    const left = 11 + Math.max(...yText.map(s => s.length)) * font * .62;
    const right = w - 15, top = 33, bottom = h - 46;
    const start = xs[0] - (bars ? .5 : 0), end = xs[xs.length - 1] + (bars ? .5 : 0);
    const X = v => left + (v - start) * (right - left) / (end - start);
    const Y = v => bottom - (v - ys[0]) * (bottom - top) / (ys[ys.length - 1] - ys[0]);
    const markup = [label(1, 14, yTitle, 'start', white), label((left + right) / 2, h - 4, xTitle)];
    ys.forEach((v, i) => {
      const y = Y(v);
      markup.push(line(left, y, right, y, v === 0 ? '#46616f' : '#283b49'),
                  label(left - 7, y + 4, yText[i], 'end'));
    });
    const xticks = bars
      ? (right - left > 350 ? xs : [1, 4, 8, 12, 16])
      : id === 'scan'
        ? (small ? [2.2, 4, 6, 8, 10] : [2.2, 3, 4, 5, 6, 7, 8, 9, 10])
        : [.1, 1, 2, 3, 3.9];
    for (const v of xticks) {
      markup.push(line(X(v), bottom, X(v), bottom + 4, '#607582'),
                  label(X(v), bottom + 19, fmt(v, tr)));
    }
    if (!bars) {
      const x = X(xs[selected]);
      const name = id === 'scan' ? 'Rᵢₙ/M' : 'r';
      markup.push(line(x, top, x, bottom, '#a2bdce', 1, '3 4'),
                  label(w - 1, 14, name + ' = ' + fmt(xs[selected], tr), 'end', orange));
    }
    function finish(content) {
      svg.setAttribute('viewBox', '0 0 ' + w + ' ' + h);
      svg.innerHTML = `<g font-size="${font}" font-family="inherit">${markup.join('')}${content}</g>`;
    }
    function nearest(event) {
      const rect = svg.getBoundingClientRect();
      const px = (event.clientX - rect.left) * w / rect.width;
      const distance = v => Math.abs(X(v) - px);
      return xs.reduce((best, v, i) => distance(v) < distance(xs[best]) ? i : best, 0);
    }
    return {X, Y, finish, nearest, right, small, bottom};
  }

  function points(rows, index, x, y, title, small) {
    const dots = rows.map((row, i) => dot(x(row), y(row), small ? 1.8 : 2.7, orange, title(row)));
    const chosen = rows[index];
    dots.push(`<circle cx="${x(chosen)}" cy="${y(chosen)}" r="6" fill="#0b1823" stroke="${white}" stroke-width="1.25"/>`,
              dot(x(chosen), y(chosen), 3.7, orange, title(chosen)));
    return dots.join('');
  }

  function scan(rows, index, mode, tr) {
    const err = mode === 'error', shift = mode === 'shift';
    const value = (row, key) => err ? 100 * (row[key] - row.exact) / row.exact
      : shift ? (row[key] - row.flat) * 1e6 : row[key];
    const yTitle = err ? (tr ? 'İşaretli hata (%)' : 'Signed error (%)')
      : shift ? 'ΔE (×10⁻⁶)' : (tr ? 'Enerji' : 'Energy');
    const range = rows.flatMap(row => ['p10', 'p90', 'exact'].map(key => value(row, key)));
    const {X, Y, nearest, finish, small} = frame('scan', tr, rows.map(row => row.x),
      ticks(Math.min(...range), Math.max(...range)), yTitle, 'Rᵢₙ / M', index);
    const x = row => X(row.x);
    const series = key => rows.map(row => x(row) + ',' + Y(value(row, key)));
    const band = series('p90').concat(series('p10').reverse()).join(' ');
    const title = row => fmt(row.x, tr) + ' · VQE ' + fmt(value(row, 'median'), tr, shift ? 3 : 8) + (err ? '%' : '');
    finish(`<polygon points="${band}" fill="${orange}" fill-opacity=".26"/>
      <polyline points="${series('exact').join(' ')}" fill="none" stroke="${cyan}" stroke-width="2.2" stroke-linejoin="round"/>`
      + points(rows, index, x, row => Y(value(row, 'median')), title, small));
    return nearest;
  }

  function hist(counts, p, tr) {
    const shots = counts.reduce((a, b) => a + b, 0);
    const expected = p.map(v => shots * v);
    const {X, Y, finish, bottom, right} = frame('hist', tr, counts.map((_, i) => i + 1),
      ticks(0, Math.max(...counts, ...expected)), '', tr ? 'Konum j' : 'Site j');
    const width = (X(2) - X(1)) * .72;
    const measured = tr ? 'Sayım' : 'Counts', ideal = tr ? 'Beklenen' : 'Expected';
    const bars = Array.from(counts, (n, i) => {
      const text = 'j = ' + (i + 1) + ' · ' + measured + ' ' + n + ' · ' + ideal + ' ' + fmt(expected[i], tr, 2);
      return `<rect x="${X(i + 1) - width / 2}" y="${Y(n)}" width="${width}" height="${bottom - Y(n)}" rx="2" fill="${blue}" fill-opacity=".72"><title>${text}</title></rect>`;
    });
    const curve = Array.from(expected, (n, i) => X(i + 1) + ',' + Y(n)).join(' ');
    finish(label(1, 14, '▮ ' + measured, 'start', blue) + label(right, 14, '━ ' + ideal, 'end', white)
      + bars.join('') + `<polyline points="${curve}" fill="none" stroke="${white}" stroke-width="2" stroke-linejoin="round" pointer-events="none"/>`);
  }

  function control(rows, index, tr) {
    const {X, Y, finish, nearest, small} = frame('control-plot', tr, rows.map(row => row.r),
      ticks(0, Math.max(...rows.map(row => row.relative_pct))),
      tr ? 'Mutlak hata (%)' : 'Absolute error (%)', 'r', index);
    const x = row => X(row.r), y = row => Y(row.relative_pct);
    const stems = rows.map(row => line(x(row), Y(0), x(row), y(row), '#a77b54', 1.5));
    const title = row => 'r = ' + fmt(row.r, tr) + ' · ' + fmt(row.relative_pct, tr, 3) + '%';
    finish(stems.join('') + points(rows, index, x, y, title, small));
    return nearest;
  }

  window.Charts = {scan, hist, control};
})();
