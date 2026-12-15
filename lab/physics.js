// SPDX-License-Identifier: AGPL-3.0-only
// Browser counterpart of lab/experiment.py. No reference energies are inputs.
;(() => {
  'use strict';
  const N = 16, M = 5, m = 1, L = 20, h = L / (N + 1);
  const pi = Math.PI;
  const sites = Array.from({length: N}, (_, i) => i + 1);
  const dot = (a, b) => a.reduce((sum, v, i) => sum + v * b[i], 0);

  // x = R_in/M. Uniform steps in proper distance produce nonuniform areal radii.
  const distance = R => Math.sqrt(R * (R - 2 * M)) + 2 * M * Math.acosh(Math.sqrt(R / (2 * M)));
  let lastX, lastGeometry;
  function geometry(x) {
    if (!Number.isFinite(x) || x <= 2) throw new RangeError('Expected R_in/M > 2');
    if (x === lastX) return lastGeometry;
    const inner = x * M, start = distance(inner);
    function radius(s) {
      // dR/ds is positive and less than one everywhere inside the shell.
      let a = inner, b = inner + s;
      for (let k = 0; k < 56; k++) {
        const mid = a + (b - a) / 2;
        if (mid === a || mid === b) break;
        if (distance(mid) - start < s) a = mid;
        else b = mid;
      }
      return a + (b - a) / 2;
    }
    const R = Object.freeze(sites.map(j => radius(j * h)));
    const V = Object.freeze(R.map(r => M / (2 * m * r ** 3)));
    lastX = x;
    lastGeometry = Object.freeze({R, V, outer: radius(L)});
    return lastGeometry;
  }

  // Ry on q0 mixes |0000> and |0001>. Only columns 1 and 2 of DST-I contribute.
  const mode = k => sites.map(j => Math.sqrt(2 / (N + 1)) * Math.sin(pi * j * k / (N + 1)));
  const kinetic = k => 2 * Math.sin(pi * k / (2 * (N + 1))) ** 2 / (m * h * h);
  const u = mode(1), v = mode(2), t1 = kinetic(1), t2 = kinetic(2);
  function state(theta) {
    if (!Number.isFinite(theta)) throw new RangeError('Expected a finite angle in radians');
    const a = Math.cos(theta / 2), b = Math.sin(theta / 2);
    const weights = u.map((value, i) => (a * value + b * v[i]) ** 2);
    const total = weights.reduce((sum, w) => sum + w, 0);
    return {T: t1 * a * a + t2 * b * b, p: weights.map(w => w / total)};
  }
  function inspect(x, theta) {
    const {T, p} = state(theta);
    const V = dot(p, geometry(x).V);
    return {T, V, energy: T + V, p};
  }

  // Each batch gets a separate deterministic sfc32 stream. NumPy uses another
  // generator, so a browser seed replays a browser run, not the Python counts.
  function stream(x, shots, seed, batch) {
    let a = seed >>> 0, b = Math.round(x * 1e6) >>> 0, c = shots >>> 0;
    let d = Math.imul(batch + 1, 0x9e3779b9);
    function next() {
      const t = (a + b + d) | 0;
      d = (d + 1) | 0;
      a = b ^ (b >>> 9);
      b = (c + (c << 3)) | 0;
      c = (((c << 21) | (c >>> 11)) + t) | 0;
      return (t >>> 0) / 4294967296;
    }
    for (let i = 0; i < 20; i++) next();
    return next;
  }

  function simulate(x, shots, seed = 0) {
    if (!Number.isSafeInteger(shots) || shots < 1) throw new RangeError('Expected a positive shot count');
    if (!Number.isInteger(seed) || seed < 0 || seed > 4294967295) throw new RangeError('Expected a 32-bit unsigned seed');
    const {V} = geometry(x);
    function sample(theta, batch) {
      const {T, p} = state(theta);
      const random = stream(x, shots, seed, batch);
      const counts = Array(N).fill(0);
      for (let n = 0; n < shots; n++) {
        let value = random(), i = 0;
        while (i < N - 1 && value >= p[i]) value -= p[i++];
        counts[i]++;
      }
      return {counts, energy: T + dot(counts, V) / shots};
    }
    // Fit C + A cos(theta) + B sin(theta) using three noisy training energies.
    const batches = [0, pi / 2, -pi / 2].map((t, i) => sample(t, i));
    const probes = batches.map(b => b.energy), training = batches.map(b => b.counts);
    const A = probes[0] - (probes[1] + probes[2]) / 2;
    const B = (probes[1] - probes[2]) / 2;
    const theta = A || B ? Math.atan2(-B, -A) : 0;
    // The fourth batch is independent of the training samples.
    const {energy, counts} = sample(theta, 3);
    return {theta, energy, counts, probes, training};
  }
  window.ShellLab = Object.freeze({geometry, simulate, inspect});
})();
