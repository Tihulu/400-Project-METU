/*
 * PHYS 400 | Normal modes between concentric spherical mirrors.
 * Distances are in M, k = M omega, and the eigenvalue is k^2.
 * solve() uses a 20-sine Rayleigh–Ritz projection for the first four modes.
 * With N=128, 353 comparisons to the notebook's 36-sine, 768-point solver
 * gave relative frequency errors < 4.2e-9 and absolute ratio errors < 3.1e-9.
 * Tests covered d from 1e-4 to 3, w in {1,2,4,8}, p in {0,1/1.01,1},
 * ell in {0,1}, the fixed-X scan and the paper's reference matches.
 * These are sampled numerical checks, not bounds on arbitrary inputs.
 * grid4() is a separate four-point finite-difference teaching example.
 * The slider calculations are classical. Neither routine simulates a QPU.
 */
(() => {
  'use strict';
  const K = 20;
  const proper = s => Math.sqrt(s * (s + 2)) + 2 * Math.asinh(Math.sqrt(s / 2));

  // The derivatives of both length functions with respect to x are >= 1.
  function outerOffset(d, length, F) {
    const target = F(d) + length;
    let lo = d, hi = d + length;
    for (let i = 0; i < 80; i++) {
      const mid = (lo + hi) / 2;
      if (mid === hi || mid === lo) break;
      if (F(mid) < target) lo = mid;
      else hi = mid;
    }
    return (lo + hi) / 2;
  }

  function sample({d = 0.2, w = 4, p = 1, ell = 0, N = 128, X = null} = {}) {
    const length = X == null ? w : X;
    if (!Number.isFinite(d) || d <= 0 || !Number.isFinite(length) || length <= 0 ||
        !Number.isFinite(p) || p < 0 || p > 1 || !Number.isInteger(ell) || ell < 0 ||
        !Number.isInteger(N) || N < 4 || N > 65536) {
      throw new RangeError('Choose positive lengths, 0 ≤ p ≤ 1, integer ℓ ≥ 0 and 4 ≤ N ≤ 65536.');
    }

    // Work in the offset s = x - 2 to avoid cancellation near the inner wall.
    // The change of variable gives dξ/dz = 4 + 2s in both branches.
    const a = 2 * (1 - p);
    const zOf = a === 0 ? s => 0.5 * Math.log(s) : s => Math.asinh(Math.sqrt(s / a));
    const sOf = a === 0 ? z => Math.exp(2*z) : z => a * Math.sinh(z)**2;
    const F = a === 0 ? z => 4*z + Math.exp(2*z)
                      : z => (4-a)*z + 0.5*a*Math.sinh(2*z);
    const optical = s => F(zOf(s));
    const b = outerOffset(d, length, X == null ? proper : optical);
    const zi = zOf(d), zo = zOf(b), origin = F(zi);
    if (X == null) X = F(zo) - origin;
    else w = proper(b) - proper(d);
    const V = new Array(N);
    for (let j = 0; j < N; j++) {
      const f = (j+1) / (N+1), target = origin + X*f;
      // Convex F makes the linear interpolation an upper bound for z.
      let z = zi + (zo-zi)*f;
      for (let step = 0; step < 24; step++) {
        const dz = (F(z)-target) / (4+2*sOf(z));
        z -= dz;
        if (Math.abs(dz) < 2e-14) break;
      }
      const s = sOf(z), x = 2 + s;
      V[j] = (a+(1+p)*s)/x**4 + ell*(ell+1)*(s+a)/x**3;
    }
    return {d, w, p, ell, N, X, xi: 2+d, xo: 2+b, V, t: ((N+1)/X)**2};
  }

  // Cache only the most recent basis, so moving a slider reuses the tables.
  let basis;
  function tables(N) {
    if (!basis || basis.N !== N) {
      const row = (m, trig) => Float64Array.from({length: N}, (_, j) =>
        trig(Math.PI * m * (j+1) / (N+1)));
      basis = {
        N,
        cos: Array.from({length: 2*K+1}, (_, m) => row(m, Math.cos)),
        sin: Array.from({length: K}, (_, m) => row(m+1, Math.sin))
      };
    }
    return basis;
  }

  // Cyclic Jacobi rotations for a small real symmetric matrix.
  function eigensystem(H) {
    const U = H.map((_, i) => {
      const row = new Float64Array(K);
      row[i] = 1;
      return row;
    });
    for (let sweep = 0; sweep < 24; sweep++) {
      let changed = false;
      for (let i = 0; i < K; i++) for (let j = i+1; j < K; j++) {
        const v = H[i][j];
        if (Math.abs(v) <= 1e-14 * Math.sqrt(H[i][i] * H[j][j])) continue;
        changed = true;
        const tau = (H[j][j] - H[i][i]) / (2*v);
        const t = (tau < 0 ? -1 : 1) / (Math.abs(tau) + Math.hypot(1, tau));
        const c = 1 / Math.sqrt(1 + t*t), s = c*t;
        H[i][i] -= t*v;
        H[j][j] += t*v;
        H[i][j] = H[j][i] = 0;
        for (let l = 0; l < K; l++) {
          const u = U[l][i], r = U[l][j];
          U[l][i] = c*u - s*r;
          U[l][j] = s*u + c*r;
          if (l === i || l === j) continue;
          const a = H[l][i], b = H[l][j];
          H[l][i] = H[i][l] = c*a - s*b;
          H[l][j] = H[j][l] = s*a + c*b;
        }
      }
      if (!changed) return U;
    }
    throw new Error('Jacobi iteration did not converge.');
  }

  function solve(options = {}) {
    const g = sample(options), {N, X} = g;
    // Keep an adequate quadrature even if the caller requests a coarse plot.
    const V = N >= 128 ? g.V : sample({...options, N: 128}).V;
    const {cos, sin} = tables(V.length);
    // 2 sin(i y) sin(j y) = cos((i-j)y) - cos((i+j)y).
    const moments = cos.map(row => {
      let sum = 0;
      for (let j = 0; j < V.length; j++) sum += V[j] * row[j];
      return sum / (V.length+1);
    });
    const H = Array.from({length: K}, (_, i) => {
      const row = new Float64Array(K);
      for (let j = 0; j < K; j++) row[j] = moments[Math.abs(i-j)] - moments[i+j+2];
      row[i] += (Math.PI * (i+1) / X)**2;
      return row;
    });
    const U = eigensystem(H);
    const order = H.map((_, i) => i).sort((i,j) => H[i][i] - H[j][j]).slice(0,4);
    const k = order.map(i => Math.sqrt(H[i][i]));
    const waves = order.map(i => {
      const values = new Array(N+2).fill(0);
      let peak = 0;
      for (let j = 1; j <= N; j++) {
        let v = 0;
        for (let m = 0; m < K; m++) {
          const y = V.length === N ? sin[m][j-1] : Math.sin(Math.PI * (m+1) * j / (N+1));
          v += U[m][i] * y;
        }
        values[j] = v;
        peak = Math.max(peak, Math.abs(v));
      }
      const scale = (values[1] < 0 ? -1 : 1) / peak;
      for (let j = 1; j <= N; j++) values[j] *= scale;
      return values;
    });
    const q2 = k[1]/(2*k[0]), q3 = k[2]/(3*k[0]), q4 = k[3]/(4*k[0]);
    return {...g, k, q2, q3, q4, D: 1-q2, waves};
  }

  function grid4(options = {}) {
    const g = sample({...options, N: 4}), {t, V} = g;
    const H = V.map((v, i) => V.map((_, j) =>
      i === j ? 2*t+v : Math.abs(j-i) === 1 ? -t : 0));
    // Basis order |00>, |01>, |10>, |11>. The final bit changes fastest.
    const [a,b,c,d] = V;
    const pauli = {
      II: 2*t+(a+b+c+d)/4, IZ: (a-b+c-d)/4,
      ZI: (a+b-c-d)/4, ZZ: (a-b-c+d)/4,
      IX: -t, XX: -t/2, YY: -t/2
    };
    return {...g, H, pauli};
  }

  globalThis.Cavity = Object.freeze({solve, grid4});
})();
