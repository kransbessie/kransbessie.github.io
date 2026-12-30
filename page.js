// Ties sliders and buttons to a cup. Draws small while a slider moves, and sharp when it rests.
const bench = ({ canvas, inputs, draw, say, picks, play }) => {
  const $ = id => document.getElementById(id), c = $(canvas), set = {}; let frame = 0, rest = 0, timer = 0;
  const read = () => { for (const k in inputs) { const e = $(inputs[k]); set[k] = e.type === 'checkbox' ? e.checked : +e.value; } return set; };
  const show = S => { const v = read(), r = draw(c, v, S); if (say) say(v, r, $); if (picks) for (const b of $(picks).querySelectorAll('button[data-set]')) { const q = JSON.parse(b.dataset.set); b.setAttribute('aria-pressed', Object.keys(q).every(k => q[k] === v[k])); } };
  const change = () => { cancelAnimationFrame(frame); clearTimeout(rest); frame = requestAnimationFrame(() => show(240)); if (!timer) rest = setTimeout(() => show(640), 140); };
  const stop = () => { if (!timer) return; clearInterval(timer); timer = 0; $(play).textContent = $(play).dataset.label; change(); };
  for (const k in inputs) $(inputs[k]).addEventListener('input', e => { if (e.isTrusted) stop(); change(); });
  if (picks) $(picks).addEventListener('click', e => { const b = e.target.closest('button[data-set]'); if (!b) return; stop(); const q = JSON.parse(b.dataset.set); for (const k in q) { const e = $(inputs[k]); if (e.type === 'checkbox') e.checked = q[k]; else e.value = q[k]; e.dispatchEvent(new Event('input', { bubbles: true })); } });
  if (play) { const b = $(play); b.dataset.label = b.textContent; b.addEventListener('click', () => {
    if (timer) return stop();
    b.textContent = 'Stop'; let up = 1; const e = $(inputs.hz);
    timer = setInterval(() => { let v = +e.value + up * 0.25; if (v >= +e.max || v <= +e.min) up = -up; e.value = v; e.dispatchEvent(new Event('input', { bubbles: true })); }, 110);
  }); }
  show(640);
};
