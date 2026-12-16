#!/usr/bin/env node
// Run with "node web/2026/cavities/check.js" from the repository root or "node check.js" here.
'use strict';

function check(ok, label) {
  if (!ok) throw new Error(label);
}

function close(actual, expected, label, tolerance = 1e-8) {
  check(Number.isFinite(actual) && Number.isFinite(expected) &&
        Math.abs(actual - expected) <= tolerance, label + ': got ' + actual + ', expected ' + expected);
}

function one(rows, query) {
  const match = rows.filter(r => Object.keys(query).every(key => r[key] === query[key]));
  check(match.length === 1, 'Expected exactly one row for ' + JSON.stringify(query));
  return match[0];
}

function spectrum({solve}, data) {
  const reference = solve();
  close(reference.X, 7.360495510431738, 'Reference optical length');
  close(reference.xo, 4.505023474478831, 'Reference outer radius');
  for (let i = 0; i < 4; i++) {
    close(reference.k[i], data.grid_pauli[0]['ref' + (i+1)], 'Reference frequency ' + (i+1));
    const wave = reference.waves[i];
    check(wave.length === reference.N + 2 && wave[0] === 0 && wave.at(-1) === 0 &&
          wave[1] > 0, 'Mirror conditions and orientation for mode ' + (i+1));
    close(Math.max(...wave.map(Math.abs)), 1, 'Wave amplitude');
    check(wave.filter((x,j) => j > 0 && x*wave[j-1] < 0).length === i, 'Interior node count');
  }
  for (const width of [1,2,4,8,null]) {
    const row = one(data.peaks, width ? {fixed:'w', width} : {fixed:'X'});
    const opts = width ? {w:width} : {X:reference.X};
    const peak = solve({...opts, d:row.d});
    close(peak.w, row.width, 'Peak proper width');
    close(peak.X, row.optical, 'Peak optical length');
    close(peak.k[0], row.k1, 'Peak fundamental');
    close(peak.D*100, row.D_percent, 'Peak deviation (%)', 1e-6);
    for (const factor of [0.98, 1.02]) {
      check(peak.D > solve({...opts, d:row.d*factor}).D, 'Peak must exceed nearby values');
    }
  }
  const positions = ['A','B'].map(name => one(data.positions, {case:name}));
  const midpoints = {AB:(positions[0].q3 + positions[1].q3)/2};
  for (const row of positions) {
    const r = solve({d:row.Rin_M - 2});
    close(r.k[0], row.w1, 'Position ' + row.case + ' fundamental');
    for (const q of ['q2','q3']) close(r[q], row[q], 'Position ' + row.case + ' ' + q);
  }
  close(positions[0].q2, positions[1].q2, 'Matched positions');
  check(positions[1].q3 - positions[0].q3 > 0.009, 'Third ratio must separate A and B');
  for (const pair of [1,2]) {
    const [S,DS] = ['S','DS'].map(model => one(data.matched_modes, {pair, model}));
    for (const row of [S,DS]) {
      const p = row === S ? 1 : 1/1.01, d = row.Rin_M - 2;
      const r = solve({d,p}), dipole = solve({d,p,ell:1});
      close(r.k[0], row.w1, 'Matched fundamental');
      for (const q of ['q2','q3','q4']) close(r[q], row[q], row.model + ' ' + q);
      close(dipole.k[0]/r.k[0], row.chi, 'Dipole ratio');
      close(Math.sqrt((1-2*p/r.xi)/(1-2*p/r.xo)), row.Z, 'Clock ratio');
    }
    for (const q of ['q2','q3']) close(S[q], DS[q], 'Pair ' + pair + ' ' + q, 1e-11);
    check(Math.abs(S.q4 - DS.q4) < 3e-7 && DS.chi - S.chi > 0.001, 'Mode gaps for pair ' + pair);
    for (const q of ['q4','chi']) midpoints['P'+pair+'_'+q] = (S[q]+DS[q])/2;
  }
  return midpoints;
}

function pauliCheck({grid4}) {
  for (const opts of [{}, {d:0.001, w:8}, {p:0, ell:1}, {p:1/1.01, w:1, ell:1}]) {
    const {H, pauli:c, t, V} = grid4(opts);
    // Act on each of the four basis vectors. YY flips both bits and has
    // negative sign on |00> and |11>, cancelling the corner links of XX.
    for (let j = 0; j < 4; j++) {
      const hi = (j & 2) ? -1 : 1, lo = (j & 1) ? -1 : 1;
      const column = Array(4).fill(0);
      column[j] = c.II + hi*c.ZI + lo*c.IZ + hi*lo*c.ZZ;
      column[j^1] = c.IX;
      column[j^3] = c.XX - hi*lo*c.YY;
      for (let i = 0; i < 4; i++) {
        const expected = i === j ? 2*t+V[i] : Math.abs(i-j) === 1 ? -t : 0;
        close(H[i][j], expected, 'Finite-difference entry', 1e-12);
        close(column[i], expected, 'Pauli reconstruction', 1e-12);
      }
    }
  }
}

function measurements(data, midpoints) {
  check(data.frequency_noise.length === 12 && data.shot_trials.length === 60 &&
        data.aer_counts.length === 160, 'Incomplete measurement tables');
  for (const pair of [1,2]) for (const readout of ['q4','chi']) {
    for (const sigma of [0.0001,0.0003,0.001]) {
      const r = one(data.frequency_noise, {pair,readout,sigma});
      check(r.n_per_class === 2000, 'Frequency trial count');
      close(r.balanced, (r.S+r.DS)/2, 'Frequency accuracy', 1e-12);
    }
  }
  for (const test of Object.keys(midpoints)) for (const shots of [256,1024,4096,16384]) {
    for (const [error,correction] of [[0,0],[0.01,0],[0.01,0.01]]) {
      const r = one(data.shot_trials, {test, shots, error, correction});
      close(r.threshold, midpoints[test], test + ' decision threshold', 1e-12);
      check(r.per_class === 2000 && r.invalid === 0 && [r.left,r.right].every(x => x>=0 && x<=1),
            'Shot trial counts and probabilities');
      close(r.balanced, (r.left+r.right)/2, 'Shot accuracy', 1e-12);
    }
  }
  for (const error of [0,0.01]) {
    const states = {A:[1,3], B:[1,3]};
    for (const pair of [1,2]) for (const model of ['S','DS']) {
      const prefix = 'P'+pair+'_'+model;
      states[prefix+'_0'] = [1,4];
      states[prefix+'_1'] = [1];
    }
    for (const [name, modes] of Object.entries(states)) for (const mode of modes) {
      for (const axes of ['ZZ','XX','XZ','ZX','YY']) {
        const r = one(data.aer_counts, {case:name, mode, axes, error});
        const counts = [r.b00,r.b01,r.b10,r.b11];
        check(counts.every(x => Number.isInteger(x) && x >= 0) &&
              counts.reduce((x,y) => x+y) === 4096, 'Aer histogram for '+name+' '+axes);
      }
    }
  }
  // The fitted-position experiment and fixed-circuit quiz have distinct answers.
  close(one(data.frequency_noise,{pair:1, readout:'chi', sigma:0.0003}).balanced, 0.91475, 'Pair 1 fit');
  for (const [error,correction,answer] of [[0,0,0.9225],[0.01,0,0.5135],[0.01,0.01,0.56125]]) {
    close(one(data.shot_trials,{test:'P1_chi',shots:4096,error,correction}).balanced, answer, 'Pair 1 readout');
  }
}

function compareSources(data) {
  const fs = require('node:fs'), path = require('node:path');
  const root = path.resolve(__dirname, '../../../2026/results');
  if (!fs.existsSync(root)) return 'embedded tables only';
  // The notebook emits simple unquoted numeric and categorical fields.
  for (const name of ['positions','peaks','matched_modes','frequency_noise','shot_trials','aer_counts']) {
    const lines = fs.readFileSync(path.join(root, name+'.csv'),'utf8').trim().split(/\r?\n/);
    const columns = lines.shift().split(',');
    check(lines.length === data[name].length, name + ' CSV row count');
    lines.forEach((line,i) => {
      const values = line.split(',');
      check(values.length === columns.length, name + ' CSV columns');
      columns.forEach((key,j) => {
        const entry = data[name][i][key];
        const expected = typeof entry === 'number' ? Number(values[j]) : values[j];
        check(entry === expected, name + '.csv line ' + (i+2) + ' ' + key + ' differs from data.js');
      });
    });
  }
  return 'six source CSVs verified';
}

try {
  require('./physics.js');
  require('./data.js');
  const {Cavity, CAVITY_DATA:data} = globalThis;
  const midpoints = spectrum(Cavity, data);
  pauliCheck(Cavity);
  measurements(data, midpoints);
  console.log('PASS | Spectrum, peaks, matches, Pauli reconstruction and measurement quiz | ' + compareSources(data));
} catch (error) {
  console.error('FAIL | ' + error.message);
  process.exitCode = 1;
}
