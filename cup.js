// Draws a softly shaken cup of water from its formula, without simulating it.
// Inside the cup the steady ripple u obeys  u_xx + u_yy + k^2 u = 0,  and u = 1 along the wall.
// So u = sum of a_j J_{jn}(k r) cos(j n angle); the few a_j are fitted so that u = 1 on the wall.
const Cup = (() => {
  const TENSION = 7.2e-5, GRAVITY = 9.81, FRICTION = 1e-6, DEPTH = 0.01524, OFFSET = 0.0003;
  const AREA = 5 * 0.035 ** 2 * Math.tan(Math.PI / 5);           // every cup has the same water surface

  const toWall = n => n ? Math.sqrt(AREA / (n * Math.tan(Math.PI / n))) : Math.sqrt(AREA / Math.PI);

  function wave(hz) {                                             // ripple number k, with friction as a small imaginary part
    const w = 2 * Math.PI * hz, f = k => (GRAVITY * k + TENSION * k ** 3) * Math.tanh(k * DEPTH);
    let lo = 1, hi = 1e5;
    for (let i = 0; i < 80; i++) { const m = (lo + hi) / 2; if (f(m) < w * w) lo = m; else hi = m; }
    const speed = (f(lo * 1.0001) - f(lo * 0.9999)) / (2 * w * lo * 0.0002);
    return [lo, -2 * FRICTION * lo * lo / speed];
  }

  function bessel(top, x, y) {                                    // J_0 .. J_top of the complex number x + iy, by running the recurrence downwards
    const re = new Float64Array(top + 1), im = new Float64Array(top + 1), size = Math.hypot(x, y);
    if (size < 1e-9) { re[0] = 1; return [re, im]; }
    let start = 2 * Math.ceil((Math.max(top, size) + 18 + 4 * Math.cbrt(size)) / 2);
    const d = size * size, ix = x / d, iy = -y / d;               // 1/z
    let ar = 0, ai = 0, br = 1e-250, bi = 0, sr = 0, si = 0;      // a = J_{m+1}, b = J_m
    for (let m = start; m >= 0; m--) {
      if (m <= top) { re[m] = br; im[m] = bi; }
      if (m % 2 === 0) { const c = m ? 2 : 1; sr += c * br; si += c * bi; }
      const tr = 2 * m * ix, ti = 2 * m * iy, nr = tr * br - ti * bi - ar, ni = tr * bi + ti * br - ai;
      ar = br; ai = bi; br = nr; bi = ni;
      if (Math.abs(br) + Math.abs(bi) > 1e200) {
        const q = 1e-200; ar *= q; ai *= q; br *= q; bi *= q; sr *= q; si *= q;
        for (let j = m; j <= top; j++) { re[j] *= q; im[j] *= q; }
      }
    }
    const h = Math.hypot(sr, si), e = h; sr /= h; si /= h;
    for (let m = 0; m <= top; m++) { const a = re[m], b = im[m]; re[m] = (a * sr + b * si) / e; im[m] = (b * sr - a * si) / e; }
    return [re, im];
  }

  function fit(rows, cols, Ar, Ai) {                              // least squares: A a = 1 (columns made perpendicular one by one)
    const n = rows + cols, Q = [], R = [], ridge = 1e-8;
    const b = new Float64Array(n), c = new Float64Array(n); b.fill(1, 0, rows);
    for (let j = 0; j < cols; j++) {
      const qr = new Float64Array(n), qi = new Float64Array(n), r = [];
      for (let i = 0; i < rows; i++) { qr[i] = Ar[j][i]; qi[i] = Ai[j][i]; }
      qr[rows + j] = ridge;
      for (let l = 0; l < j; l++) r.push([0, 0]);
      for (let pass = 0; pass < 2; pass++) for (let l = 0; l < j; l++) {
        const [pr, pi] = Q[l]; let x = 0, y = 0;
        for (let i = 0; i < n; i++) { x += pr[i] * qr[i] + pi[i] * qi[i]; y += pr[i] * qi[i] - pi[i] * qr[i]; }
        for (let i = 0; i < n; i++) { qr[i] -= x * pr[i] - y * pi[i]; qi[i] -= x * pi[i] + y * pr[i]; }
        r[l][0] += x; r[l][1] += y;
      }
      let s = 0; for (let i = 0; i < n; i++) s += qr[i] ** 2 + qi[i] ** 2; s = Math.sqrt(s);
      for (let i = 0; i < n; i++) { qr[i] /= s; qi[i] /= s; }
      r.push([s, 0]); Q.push([qr, qi]); R.push(r);
    }
    const y = Q.map(([pr, pi]) => { let u = 0, v = 0; for (let i = 0; i < rows; i++) { u += pr[i]; v -= pi[i]; } return [u, v]; });
    const a = Array(cols);
    for (let j = cols - 1; j >= 0; j--) {
      let [u, v] = y[j];
      for (let l = j + 1; l < cols; l++) { const [p, q] = R[l][j], [s, t] = a[l]; u -= p * s - q * t; v -= p * t + q * s; }
      a[j] = [u / R[j][j][0], v / R[j][j][0]];
    }
    return a;
  }

  function solve(n, hz, terms) {                                  // the dials a_j, and the ripple of each along a radius
    const [kr, ki] = wave(hz), r0 = toWall(n) + OFFSET, far = n ? r0 / Math.cos(Math.PI / n) : r0;
    const J = n ? (terms || Math.floor(kr * far / n) + 10) : 1, top = n * (J - 1), N = 420, table = [];
    for (let i = 0; i <= N; i++) { const r = far * 1.03 * i / N; table.push(bessel(top, kr * r, ki * r)); }
    const size = Array.from({ length: J }, (_, j) => { let m = 1e-280; for (const [a, b] of table) m = Math.max(m, Math.hypot(a[j * n], b[j * n])); return m; });
    const rows = n ? 4 * J : 1, Ar = size.map(() => new Float64Array(rows)), Ai = size.map(() => new Float64Array(rows));
    for (let i = 0; i < rows; i++) {
      const t = n ? (i + 0.5) / rows * Math.PI / n : 0, r = r0 / Math.cos(t), [a, b] = bessel(top, kr * r, ki * r);
      for (let j = 0; j < J; j++) { const c = Math.cos(j * n * t) / size[j]; Ar[j][i] = a[j * n] * c; Ai[j][i] = b[j * n] * c; }
    }
    const a = fit(rows, J, Ar, Ai); let miss = 0;
    for (let i = 0; i < rows; i++) { let u = -1, v = 0; for (let j = 0; j < J; j++) { u += a[j][0] * Ar[j][i] - a[j][1] * Ai[j][i]; v += a[j][0] * Ai[j][i] + a[j][1] * Ar[j][i]; } miss = Math.max(miss, Math.hypot(u, v)); }
    const R = new Float64Array((N + 1) * J), I = new Float64Array((N + 1) * J);
    for (let i = 0; i <= N; i++) for (let j = 0; j < J; j++) {
      const x = table[i][0][j * n] / size[j], y = table[i][1][j * n] / size[j];
      R[i * J + j] = a[j][0] * x - a[j][1] * y; I[i * J + j] = a[j][0] * y + a[j][1] * x;
    }
    return { n, hz, k: kr, J, R, I, step: far * 1.03 / N, N, dials: a.map(([x, y]) => Math.hypot(x, y)), miss };
  }

  function at(s, r, angle, out) {                                 // u at one spot; angle counted from the middle of a wall
    const x = Math.min(r / s.step, s.N - 1e-6), i = x | 0, f = x - i, J = s.J, p = i * J, c1 = Math.cos(s.n * angle);
    let c = 1, before = c1, u = 0, v = 0;
    for (let j = 0; j < J; j++) {
      u += (s.R[p + j] * (1 - f) + s.R[p + J + j] * f) * c; v += (s.I[p + j] * (1 - f) + s.I[p + J + j] * f) * c;
      const next = 2 * c1 * c - before; before = c; c = next;
    }
    out[0] = u; out[1] = v;
  }

  // The view is a square of `view` metres. shape(x, y) gives how far out a spot lies, 1 being the wall.
  const reach = n => { if (!n) return (x, y) => Math.hypot(x, y); const t = Array.from({ length: n }, (_, i) => [Math.sin(2 * Math.PI * i / n), Math.cos(2 * Math.PI * i / n)]); return (x, y) => { let m = -1; for (const [a, b] of t) m = Math.max(m, x * a + y * b); return m; }; };
  const view = n => 2.13 * toWall(n) / (n ? Math.cos(Math.PI / n) : 1);

  // ripples: functions (x, y, out) -> u, one for each note. Returns light, height and colour ready to paint.
  function expose(S, side, ripples, weights, inside) {
    const M = S * S, S0 = new Float32Array(M), S1 = new Float32Array(M), H = new Float32Array(M), ok = new Uint8Array(M), d = side / S, o = [0, 0];
    for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) if (inside((x + 0.5) * d - side / 2, (y + 0.5) * d - side / 2)) ok[y * S + x] = 1;
    ripples.forEach((ripple, q) => {
      const U = new Float32Array(M), V = new Float32Array(M);
      for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) {
        const i = y * S + x;
        if (ok[i] || ok[i - 1] || ok[i + 1] || ok[i - S] || ok[i + S]) { ripple((x + 0.5) * d - side / 2, (y + 0.5) * d - side / 2, o); U[i] = o[0]; V[i] = o[1]; }
      }
      const a = new Float32Array(M), b = new Float32Array(M), c = new Float32Array(M); let mean = 0, count = 0;
      for (let i = S; i < M - S; i++) if (ok[i]) {
        const p = (U[i + 1] - U[i - 1]) / 2, r = (V[i + 1] - V[i - 1]) / 2, s = (U[i + S] - U[i - S]) / 2, t = (V[i + S] - V[i - S]) / 2;
        a[i] = (p * p + r * r + s * s + t * t) / 2; b[i] = Math.hypot(p * p - r * r + s * s - t * t, 2 * (p * r + s * t)) / 2; c[i] = U[i] * U[i] + V[i] * V[i];
        mean += a[i]; count++;
      }
      const g = weights[q] / (mean / count);
      for (let i = 0; i < M; i++) if (ok[i]) { S0[i] += g * a[i]; S1[i] = Math.hypot(S1[i], g * b[i]); H[i] += g * c[i]; }
    });
    let mean = 0, high = 0, count = 0;
    for (let i = 0; i < M; i++) if (ok[i]) { mean += S0[i]; high += H[i]; count++; }
    mean /= count; high = Math.sqrt(high / count / 2);
    const L = new Float32Array(M), A = new Float32Array(M);
    for (let i = 0; i < M; i++) if (ok[i]) {
      const z = 0.8 * S1[i] / mean, q = z * z / 4, i0 = z < 6 ? 1 + q * (1 + q / 4 * (1 + q / 9 * (1 + q / 16 * (1 + q / 25 * (1 + q / 36 * (1 + q / 49)))))) : Math.exp(z) / Math.sqrt(2 * Math.PI * z) * (1 + 1 / (8 * z));
      const l = Math.exp(-0.8 * S0[i] / mean) * i0;               // the mean of exp(-slope) over one swing, in closed form
      L[i] = Math.min(1, Math.max(0, (l - 0.3) / 0.6)) ** 1.3; A[i] = Math.min(1, 0.6366 * Math.sqrt(H[i]) / high / 2.2);
    }
    return { S, ok, L, A };
  }

  const DEEP = [22, 60, 170], RUBY = [190, 24, 40], GOLD = [255, 205, 90];
  function paint(canvas, e, rim) {                                // tops and hollows glow gold, slopes are lead
    const { S, ok, L, A } = e; canvas.width = canvas.height = S;
    const g = canvas.getContext('2d'), im = g.createImageData(S, S), p = im.data;
    for (let i = 0; i < S * S; i++) {
      if (ok[i]) {
        const a = A[i], f = a < 0.5 ? a * 2 : a * 2 - 1, c = a < 0.5 ? DEEP : RUBY, d = a < 0.5 ? RUBY : GOLD, l = L[i] * 1.15;
        for (let q = 0; q < 3; q++) p[4 * i + q] = (c[q] + (d[q] - c[q]) * f) * l + 6; p[4 * i + 3] = 255;
      } else if (rim && rim(i % S, i / S | 0)) { p[4 * i] = 226; p[4 * i + 1] = 217; p[4 * i + 2] = 200; p[4 * i + 3] = 255; }
    }
    g.putImageData(im, 0, 0);
  }

  // Draw a cup: n walls (0 is round), notes in Hz, how much light each gets, S pixels across.
  function draw(canvas, n, notes, weights, S, terms) {
    const r0 = toWall(n), side = view(n), far = reach(n), d = side / S, runs = notes.map(hz => solve(n, hz, terms));
    const ripples = runs.map(s => (x, y, o) => at(s, Math.hypot(x, y), Math.atan2(y, x) - Math.PI / 2, o));
    paint(canvas, expose(S, side, ripples, weights || notes.map(() => 1), (x, y) => far(x, y) < r0), (i, j) => far((i + 0.5) * d - side / 2, (j + 0.5) * d - side / 2) < r0 * 1.05);
    return runs;
  }
  return { toWall, wave, bessel, solve, at, draw, expose, paint };
})();
if (typeof module !== 'undefined') module.exports = Cup;
