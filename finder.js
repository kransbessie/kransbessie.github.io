// From a drawn window to a cup: up to three notes, and a rim that rises and falls. Runs as a worker; the page also uses `Rim`.
if (typeof importScripts === 'function') importScripts('cup.js');
const Rim = (() => {
  const R0 = 0.0376, OUT = 0.00025, NR = 36, NT = 14, REACH = 0.96, M = NR * NT;
  const spots = n => { const r = new Float64Array(M), t = new Float64Array(M), w = new Float64Array(M); let s = 0; for (let i = 0; i < NR; i++) for (let j = 0; j < NT; j++) { const p = i * NT + j; r[p] = (i + 0.5) / NR * REACH; t[p] = (j + 0.5) / NT * Math.PI / n; s += w[p] = r[p]; } for (let p = 0; p < M; p++) w[p] /= s; return { r, t, w }; };
  const ratio = (a, b, c, d) => { const e = c * c + d * d; return [(a * c + b * d) / e, (b * c - a * d) / e]; };
  const room = (n, hz) => Math.floor(Cup.wave(hz)[0] * R0 / n) + 1;
  function table(n, hz, J, N, far) {                               // J_m(kr) / J_m(k rim), for m = 0, n, 2n ...
    const [kr, ki] = Cup.wave(hz), top = n * (J - 1), rim = Cup.bessel(top, kr * (R0 + OUT), ki * (R0 + OUT)), R = new Float64Array((N + 1) * J), I = new Float64Array((N + 1) * J);
    for (let i = 0; i <= N; i++) { const r = far * i / N, [a, b] = Cup.bessel(top, kr * r, ki * r); for (let j = 0; j < J; j++) { const [u, v] = ratio(a[j * n], b[j * n], rim[0][j * n], rim[1][j * n]); R[i * J + j] = u; I[i * J + j] = v; } }
    return { n, J, N, step: far / N, R, I };
  }
  function slopes(n, hz, J) {                                      // slope outward (x) and round (y) of each rim wave at each spot
    const [kr, ki] = Cup.wave(hz), top = n * (J - 1), rim = Cup.bessel(top + 1, kr * (R0 + OUT), ki * (R0 + OUT)), xr = [], xi = [], yr = [], yi = [];
    for (let j = 0; j < J; j++) for (const a of [xr, xi, yr, yi]) a.push(new Float64Array(M));
    for (let i = 0; i < NR; i++) {
      const r = (i + 0.5) / NR * REACH * R0, [a, b] = Cup.bessel(top + 1, kr * r, ki * r), d = 1 / (r * (kr * kr + ki * ki)), zr = kr * d, zi = -ki * d;    // 1/(k r)
      for (let j = 0; j < J; j++) {
        const m = j * n, pr = m * (zr * a[m] - zi * b[m]) - a[m + 1], pi = m * (zr * b[m] + zi * a[m]) - b[m + 1];           // J_m' = m/z J_m - J_{m+1}
        const [ur, ui] = ratio(kr * pr - ki * pi, kr * pi + ki * pr, rim[0][m], rim[1][m]), [vr, vi] = ratio(-m / r * a[m], -m / r * b[m], rim[0][m], rim[1][m]);
        for (let q = 0; q < NT; q++) { const t = m * (q + 0.5) / NT * Math.PI / n, c = Math.cos(t), s = Math.sin(t), p = i * NT + q; xr[j][p] = ur * c; xi[j][p] = ui * c; yr[j][p] = vr * s; yi[j][p] = vi * s; }
      }
    }
    return { xr, xi, yr, yi };
  }
  const logI0 = z => { if (z < 6) { const q = z * z / 4; let t = 1, s = 1; for (let i = 1; i < 16; i++) { t *= q / (i * i); s += t; } return Math.log(s); } return z - 0.5 * Math.log(2 * Math.PI * z) + 1 / (8 * z) + 1 / (16 * z * z); };
  const lean = z => { if (z < 6) { const q = z * z / 4; let t = 1, s = 1, d = 0; for (let i = 1; i < 16; i++) { t *= q / (i * i); s += t; d += 2 * i * t; } return z < 1e-9 ? z / 2 : d / z / s; } return 1 - 1 / (2 * z) - 1 / (8 * z * z); };   // I1/I0

  // How alike water and drawing are (1 = the same up to brightness), and which way to change rim c and loudness e to improve it.
  function match(L, T, w, c, e, want) {
    const J = c.length, K = L.length, g = [1, ...e.map(Math.exp)], sum = g.reduce((a, b) => a + b); for (let q = 0; q < K; q++) g[q] /= sum;
    const S = new Float64Array(M), keep = [];
    for (let q = 0; q < K; q++) {
      const { xr, xi, yr, yi } = L[q], a = [0, 1, 2, 3].map(() => new Float64Array(M)), E = new Float64Array(M), B = new Float64Array(M); let m = 1e-300;
      [xr, xi, yr, yi].forEach((z, i) => { for (let j = 0; j < J; j++) { const v = z[j], k = c[j], o = a[i]; for (let p = 0; p < M; p++) o[p] += k * v[p]; } });
      for (let p = 0; p < M; p++) { const [x, X, y, Y] = [a[0][p], a[1][p], a[2][p], a[3][p]]; E[p] = (x * x + X * X + y * y + Y * Y) / 2; B[p] = Math.hypot(x * x - X * X + y * y - Y * Y, 2 * (x * X + y * Y)) / 2; m += w[p] * E[p]; }
      for (let p = 0; p < M; p++) { E[p] /= m; B[p] /= m; S[p] += logI0(0.8 * g[q] * B[p]) - 0.8 * g[q] * E[p]; }
      keep.push({ a, E, B, m });
    }
    const V = new Float64Array(M), dV = new Float64Array(M); let mean = 0, mt = 0;
    for (let p = 0; p < M; p++) { const x = Math.exp(S[p]), z = (x - 0.3) / 0.6; if (z > 0 && z < 1) { V[p] = z ** 1.3; dV[p] = 1.3 * z ** 0.3 * x / 0.6; } else V[p] = z >= 1 ? 1 : 0; mean += w[p] * V[p]; mt += w[p] * T[p]; }
    let vv = 1e-30, vt = 0, tt = 1e-30; for (let p = 0; p < M; p++) { const v = V[p] - mean, t = T[p] - mt; vv += w[p] * v * v; vt += w[p] * v * t; tt += w[p] * t * t; }
    const r = vt / Math.sqrt(vv * tt); if (!want) return r;
    const dS = new Float64Array(M); for (let p = 0; p < M; p++) dS[p] = w[p] * ((T[p] - mt) / Math.sqrt(vv * tt) - r * (V[p] - mean) / vv) * dV[p];
    const dc = new Float64Array(J), dg = new Float64Array(K);
    for (let q = 0; q < K; q++) {
      const { a, E, B, m } = keep[q], [x, X, y, Y] = a, dE = new Float64Array(M), dB = new Float64Array(M); let dm = 0;
      for (let p = 0; p < M; p++) { const h = lean(0.8 * g[q] * B[p]); dg[q] += dS[p] * 0.8 * (h * B[p] - E[p]); dE[p] = -dS[p] * 0.8 * g[q] / m; dB[p] = dS[p] * 0.8 * g[q] * h / m; dm -= dE[p] * E[p] + dB[p] * B[p]; }
      const G = [0, 1, 2, 3].map(() => new Float64Array(M));
      for (let p = 0; p < M; p++) { const s = dE[p] + w[p] * dm, qr = x[p] * x[p] - X[p] * X[p] + y[p] * y[p] - Y[p] * Y[p], qi = 2 * (x[p] * X[p] + y[p] * Y[p]), h = Math.hypot(qr, qi) || 1, u = dB[p] * qr / h, v = dB[p] * qi / h; G[0][p] = s * x[p] + u * x[p] + v * X[p]; G[1][p] = s * X[p] - u * X[p] + v * x[p]; G[2][p] = s * y[p] + u * y[p] + v * Y[p]; G[3][p] = s * Y[p] - u * Y[p] + v * y[p]; }
      [L[q].xr, L[q].xi, L[q].yr, L[q].yi].forEach((z, i) => { for (let j = 0; j < J; j++) { let s = 0; const v = z[j], o = G[i]; for (let p = 0; p < M; p++) s += v[p] * o[p]; dc[j] += s; } });
    }
    const all = g.reduce((s, x, q) => s + x * dg[q], 0), de = e.map((_, i) => g[i + 1] * (dg[i + 1] - all));
    return { r, d: [...dc, ...de] };
  }
  function climb(L, T, w, c, e, turns = 45) {                      // uphill by BFGS, in units where every rim wave bends light equally
    const J = c.length, z = c.map((_, j) => Math.sqrt(L.reduce((s, l) => { let q = 0; for (let p = 0; p < M; p++) q += w[p] * (l.xr[j][p] ** 2 + l.xi[j][p] ** 2 + l.yr[j][p] ** 2 + l.yi[j][p] ** 2); return s + q; }, 0) / L.length) || 1);
    const real = p => [p.slice(0, J).map((v, j) => v / z[j]), p.slice(J).map(v => Math.max(-4, Math.min(4, v)))], ask = p => { const [a, b] = real(p), o = match(L, T, w, a, b, true); return { r: o.r, d: o.d.map((v, j) => j < J ? v / z[j] : v) }; };
    let p = [...c.map((v, j) => v * z[j]), ...e]; const norm = Math.hypot(...p.slice(0, J)) || 1; p = p.map((v, j) => j < J ? v / norm : v);
    const n = p.length; let H = p.map((_, i) => p.map((_, j) => i === j ? 1 : 0)), o = ask(p);
    for (let k = 0; k < turns; k++) {
      let s = H.map(h => h.reduce((a, v, j) => a + v * o.d[j], 0)), up = s.reduce((a, v, j) => a + v * o.d[j], 0); if (up <= 0) { H = p.map((_, i) => p.map((_, j) => i === j ? 1 : 0)); s = o.d.slice(); up = s.reduce((a, v) => a + v * v, 0); }
      const len = Math.hypot(...s); let t = Math.min(1, 0.7 / (len || 1)), q, m; for (let i = 0; i < 14; i++) { q = p.map((v, j) => v + t * s[j]); m = ask(q); if (m.r > o.r + 1e-4 * t * up) break; t /= 2.5; m = null; }
      if (!m || m.r - o.r < 1e-5) { if (m) { p = q; o = m; } break; }
      const y = o.d.map((v, j) => v - m.d[j]), dx = s.map(v => v * t), a = dx.reduce((b, v, j) => b + v * y[j], 0);
      if (a > 1e-12) { const Hy = H.map(h => h.reduce((b, v, j) => b + v * y[j], 0)), b = y.reduce((x, v, j) => x + v * Hy[j], 0); for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) H[i][j] += (1 + b / a) * dx[i] * dx[j] / a - (Hy[i] * dx[j] + dx[i] * Hy[j]) / a; }
      p = q; o = m;
    }
    const [a, b] = real(p); return { r: o.r, c: a, e: b };
  }
  let seed = 7; const dice = () => { seed = (seed * 16807) % 2147483647; return seed / 2147483647 - 0.5; };
  function find(n, T, tell) {
    const { w } = spots(n), notes = []; let best = []; for (let h = 18; h <= 88; h++) notes.push(h);
    const one = (h, tries) => { const J = room(n, h), L = [slopes(n, h, J)]; let b = null; for (let i = 0; i < tries; i++) { const q = climb(L, T, w, Array.from({ length: J }, dice), []); if (!b || q.r > b.r) b = q; } return { ...b, notes: [h] }; };
    notes.forEach((h, i) => { best.push(one(h, 4)); tell((i + 1) / notes.length * 0.5, best.reduce((a, b) => b.r > a.r ? b : a)); });
    best.sort((a, b) => b.r - a.r); best = best.slice(0, 4);
    let step = 0; const ends = [];
    for (let s of best) for (let round = 0; round < 2; round++) {
      const J = Math.max(s.c.length, 2), L = s.notes.map(h => slopes(n, h, J)), C = []; const c = [...s.c, ...Array(J - s.c.length).fill(0)];
      for (const h of notes) { const l = slopes(n, h, J); for (const u of [-1.5, 0]) C.push([match([...L, l], T, w, c, [...s.e, u]), h, u, l]); }
      C.sort((a, b) => b[0] - a[0]); let b = null; for (const [, h, u, l] of C.slice(0, 4)) { const q = climb([...L, l], T, w, c, [...s.e, u]); if (!b || q.r > b.r) b = { ...q, notes: [...s.notes, h] }; }
      s = b; ends.push(s); tell(0.5 + ++step / 16, ends.reduce((a, b) => b.r > a.r ? b : a));
    }
    return ends.reduce((a, b) => b.r > a.r ? b : a);
  }
  const shares = e => { const g = [1, ...e.map(Math.exp)], s = g.reduce((a, b) => a + b); return g.map(v => v / s); };
  function loudness(n, notes, c, e) {                              // how hard to shake for each note, the loudest as 1; the fall with pitch is measured in the simulation
    const { w } = spots(n), g = shares(e), a = notes.map((h, q) => { const l = slopes(n, h, c.length); let s = 0; for (let p = 0; p < M; p++) for (const z of [l.xr, l.xi, l.yr, l.yi]) { let v = 0; for (let j = 0; j < c.length; j++) v += c[j] * z[j][p]; s += w[p] * v * v; } return Math.sqrt(g[q] / s) * h ** 1.14; }), m = Math.max(...a); return a.map(v => v / m);
  }
  function draw(canvas, n, notes, c, e, S) {
    const side = 2.13 * R0, d = side / S, inside = (x, y) => Math.hypot(x, y) < R0, ripples = notes.map(h => { const s = table(n, h, c.length, 420, R0 * 1.03); for (let i = 0; i <= s.N; i++) for (let j = 0; j < s.J; j++) { s.R[i * s.J + j] *= c[j]; s.I[i * s.J + j] *= c[j]; } return (x, y, o) => Cup.at(s, Math.hypot(x, y), Math.atan2(y, x) - Math.PI / 2, o); });
    Cup.paint(canvas, Cup.expose(S, side, ripples, shares(e), inside), (i, j) => Math.hypot((i + 0.5) * d - side / 2, (j + 0.5) * d - side / 2) < R0 * 1.05);
  }
  return { spots, find, draw, match, slopes, loudness, climb, REACH, M };
})();
if (typeof importScripts === 'function') onmessage = m => { const { id, n, T } = m.data, last = Rim.find(n, T, (part, b) => postMessage({ id, part, b })); postMessage({ id, part: 1, b: last, done: true }); };
if (typeof module !== 'undefined') module.exports = Rim;
