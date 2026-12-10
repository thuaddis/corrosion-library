/* Corrosion database section. Reads window.CDB (data/corrosion-db.js, built by tools/build_db.py). */
(() => {
const D = window.CDB; if (!D) return;
const $ = id => document.getElementById(id);
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const MPY = 0.0254;
let U = 'mm';
try { if (localStorage.getItem('corrlib-units') === 'mpy') U = 'mpy'; } catch (e) {}
const ru = () => U === 'mm' ? 'mm/y' : 'mpy';
const cv = v => U === 'mm' ? v : v / MPY;
const sig = v => { if (v == null || !isFinite(v)) return '–'; const a = Math.abs(v); if (a === 0) return '0'; if (a >= 1000) return Math.round(v).toLocaleString('en-US'); if (a >= 100) return v.toFixed(0); if (a >= 1) return (+v.toPrecision(3)).toString(); return (+v.toPrecision(2)).toString(); };
const rate = v => sig(cv(v)) + ' ' + ru();

/* ---------- data access ---------- */
const TB = (sheet, id) => (D.tables[sheet] || []).find(t => t.id === id);
const colOf = (t, re) => t.cols.findIndex(c => re.test(c));
const num = v => { if (typeof v === 'number') return { v, cen: false }; if (typeof v === 'string') { const m = v.replace(/,/g, '').match(/^\s*([<>])\s*(-?[\d.]+)/); if (m) return { v: +m[2], cen: m[1] }; if (/^-?[\d.]+$/.test(v.trim())) return { v: +v, cen: false }; } return null; };
const SRC = Object.fromEntries(D.sources.map(s => [s.id, s]));
const ORG = ['EPRI', 'NASEM', 'NACE', 'NIST', 'NBS', 'DNV', 'GTI', 'MTI', 'KOGAS'];
const sl = id => { const p = String(id || '').split('_'); if (p.length < 3) return id || ''; return (ORG.includes(p[0]) ? p[0] : p.slice(2).join(' ')) + ' ' + p[1]; };
const SURL = { DNV_2009_Krajewski: 'https://primis.phmsa.dot.gov/rd/FileGet/11726/PHMSA_Final_Report_(DTPH56-08-T-000015).pdf' };
const surl = id => SURL[id] || (SRC[id] ? 'https://scholar.google.com/scholar?q=' + encodeURIComponent('"' + SRC[id].title + '"') : '#');
const srcLink = (id, where) => `<a href="${esc(surl(id))}" title="${esc(SRC[id] ? SRC[id].title + ' (' + SRC[id].by + ')' : id)}">${esc(sl(id))}</a>${where ? ' · ' + esc(where) : ''}`;
const flagged = s => /typo|is off|copy error|one of the two figures/i.test(s || '');

/* ---------- criteria parsing ---------- */
function rng(s) {
  s = String(s).replace(/,/g, '').replace(/[−–]/g, m => m === '−' ? '-' : '–').trim();
  if (/^any/i.test(s)) return [-Infinity, Infinity];
  if (/^negative/i.test(s)) return [-Infinity, 0];
  let m = s.match(/^<\s*(-?[\d.]+)/); if (m) return [-Infinity, +m[1]];
  m = s.match(/^>\s*(-?[\d.]+)/); if (m) return [+m[1], Infinity];
  m = s.match(/^(-?[\d.]+)\s*–\s*(-?[\d.]+)/); if (m) return [+m[1], +m[2]];
  return null;
}
function level(t) {
  t = String(t).toLowerCase();
  const p = t.match(/^(\d+(?:\.\d+)?) points?/); if (p) { const n = +p[1]; return n >= 8 ? 4 : n >= 5 ? 3 : n >= 3 ? 2 : n >= 1 ? 1 : 0; }
  if (/extreme|very corrosive|severe|high corrosion load|very high|extensive/.test(t)) return 4;
  if (/non-?corrosive|nonaggressive|negligible|^none|essentially non|little effect|neutral|passive|progressively less/.test(t)) return 0;
  if (/highly|considerable|medium-high|special measures/.test(t)) return 3;
  if (/moderate|medium corrosion load|positive|suitable/.test(t)) return 2;
  if (/mild|slight|medium-low|low|threshold/.test(t)) return 1;
  if (/corrosive|aggressive/.test(t)) return 3;
  return 2;
}
const LEVN = ['Not corrosive', 'Mildly', 'Moderately', 'Corrosive', 'Severely corrosive'];
const CR = D.criteria.rows;
/* variables the criteria rows describe, and which factor names belong to each */
const VARS = {
  rho: { n: 'Resistivity', u: 'ohm-cm', log: true, dom: [100, 100000], f: /^(Soil resistivity|AWWA points: resistivity)$/ },
  ph: { n: 'pH', u: '', dom: [2, 11], f: /^(Soil pH|AWWA points: pH|Soil pH \(bacteria\))$/ },
  eh: { n: 'Redox potential', u: 'mV', dom: [-250, 550], f: /^(Redox potential|AWWA points: redox potential|Redox potential \/ aeration)$/ },
  cl: { n: 'Chloride', u: 'ppm', log: true, dom: [10, 20000], f: /^Chloride$/ },
  so4: { n: 'Sulfate', u: 'ppm', log: true, dom: [10, 30000], f: /^Sulfate$/ },
};
function ladder(key) {
  const V = VARS[key], segs = [];
  for (const r of CR) {
    if (!V.f.test(r.Factor)) continue;
    const parts = String(r['Range / value']).split(/\s+or\s+/i);
    for (const part of parts) {
      const g = rng(part.replace(/^pH\s*/i, '')); if (!g) continue;
      const sch = r.Factor.startsWith('AWWA') ? 'AWWA C105 points' : r['Scheme / standard'];
      const cls = String(r.Classification);
      const nm = cls.match(/^NACE:\s*([^;]+);\s*ASTM:\s*(.+)$/);
      if (nm) { segs.push({ sch: 'NACE', a: g[0], b: g[1], t: nm[1], r }); segs.push({ sch: 'ASTM G187-12a', a: g[0], b: g[1], t: nm[2], r }); }
      else segs.push({ sch, a: g[0], b: g[1], t: cls, r });
    }
  }
  segs.forEach(s => s.lev = level(s.t));
  const by = new Map();
  for (const s of segs) {
    const lanes = by.get(s.sch) || []; by.set(s.sch, lanes);
    let lane = lanes.find(l => l.every(o => s.b <= o.a || s.a >= o.b));
    if (!lane) { lane = []; lanes.push(lane); }
    lane.push(s);
  }
  const rows = [];
  for (const [sch, lanes] of by) lanes.forEach((l, i) => rows.push({ sch: sch + (lanes.length > 1 ? ` (${i + 1})` : ''), segs: l.sort((a, b) => a.a - b.a) }));
  return rows;
}

/* ---------- tooltips ---------- */
const tip = document.createElement('div'); tip.className = 'dtip'; tip.hidden = true; document.body.appendChild(tip);
function showTip(html, x, y) { tip.innerHTML = html; tip.hidden = false; const w = tip.offsetWidth, h = tip.offsetHeight; tip.style.left = Math.max(8, Math.min(innerWidth - w - 8, x + 14)) + 'px'; tip.style.top = (y + h + 20 > innerHeight ? y - h - 12 : y + 16) + 'px'; }
const hideTip = () => { tip.hidden = true; };
document.addEventListener('pointerover', e => { const el = e.target.closest('[data-tip]'); if (el && el.closest('#database, #bayes')) showTip(el.dataset.tip, e.clientX, e.clientY); });
document.addEventListener('pointermove', e => { const el = e.target.closest('[data-tip]'); if (el && el.closest('#database, #bayes')) showTip(el.dataset.tip, e.clientX, e.clientY); else if (!e.target.closest('svg.dsc')) hideTip(); });
document.addEventListener('scroll', hideTip, { passive: true });

/* ---------- scales ---------- */
function scale(dom, log, px0, px1) {
  const [a, b] = log ? dom.map(Math.log10) : dom;
  const f = v => px0 + ((log ? Math.log10(Math.max(v, 1e-12)) : v) - a) / (b - a) * (px1 - px0);
  return f;
}
function ticks(dom, log, n = 6) {
  if (log) { const out = []; for (let e = Math.ceil(Math.log10(dom[0]) - 1e-9); e <= Math.floor(Math.log10(dom[1]) + 1e-9); e++) out.push(10 ** e); return out; }
  const st = 10 ** Math.floor(Math.log10((dom[1] - dom[0]) / n)), r = (dom[1] - dom[0]) / n / st, s = st * (r > 5 ? 10 : r > 2 ? 5 : r > 1 ? 2 : 1), out = [];
  for (let v = Math.ceil(dom[0] / s) * s; v <= dom[1] + 1e-9; v += s) out.push(+v.toFixed(10));
  return out;
}
const tl = v => Math.abs(v) >= 1000 ? (v / 1000).toLocaleString('en-US') + 'k' : sig(v);
function autoDom(vals, log, pad = true) {
  vals = vals.filter(v => isFinite(v) && (!log || v > 0)); if (!vals.length) return log ? [0.001, 1] : [0, 1];
  let lo = Math.min(...vals), hi = Math.max(...vals);
  if (log) return [10 ** Math.floor(Math.log10(lo)), 10 ** Math.ceil(Math.log10(hi) + (Math.log10(hi) % 1 === 0 ? 0.0001 : 0))];
  if (lo === hi) { lo -= 1; hi += 1; }
  const t = ticks([lo, hi], false, 5), s = t.length > 1 ? t[1] - t[0] : 1;
  return [pad ? Math.floor(lo / s) * s : lo, pad ? Math.ceil(hi / s) * s : hi];
}

/* ---------- shapes ---------- */
const shape = (sh, x, y, c, hollow, r = 5) => {
  const st = hollow ? `fill:var(--bg);stroke:var(${c});stroke-width:2` : `fill:var(${c});stroke:var(--bg);stroke-width:1.5`;
  if (sh === 's') return `<rect x="${x - r + .5}" y="${y - r + .5}" width="${2 * r - 1}" height="${2 * r - 1}" rx="1.5" style="${st}"/>`;
  if (sh === 't') return `<path d="M${x},${y - r - 1}L${x + r + 1},${y + r - .5}L${x - r - 1},${y + r - .5}Z" style="${st}"/>`;
  if (sh === 'd') return `<path d="M${x},${y - r - 1}L${x + r + 1},${y}L${x},${y + r + 1}L${x - r - 1},${y}Z" style="${st}"/>`;
  return `<circle cx="${x}" cy="${y}" r="${r}" style="${st}"/>`;
};
const swatch = (s) => `<svg width="16" height="16" aria-hidden="true">${s.line ? `<line x1="0" x2="16" y1="8" y2="8" style="stroke:var(${s.c});stroke-width:2${s.dash ? ';stroke-dasharray:3 2' : ''}"/>` : ''}${shape(s.sh, 8, 8, s.c, s.hollow, 4.5)}</svg>`;
const legend = series => `<div class="dleg">${series.map(s => `<span>${swatch(s)}${esc(s.n)}${s.pts ? ` <i>(${s.pts.length})</i>` : ''}</span>`).join('')}</div>`;

/* ---------- scatter / line chart (SVG) ---------- */
function scatter(box, o) {
  const svg = box.querySelector('svg'); const W = box.clientWidth; if (!W) return;
  const H = o.h || 340, small = W < 520, strip = o.bands ? 24 : 0;
  const m = { l: 52, r: 14, t: 30, b: 44 + strip };
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.style.height = H + 'px';
  const allP = o.series.flatMap(s => s.pts);
  const xd = o.x || autoDom(allP.map(p => p.x), o.xlog), yd = o.y || autoDom(allP.map(p => o.rate ? cv(p.y) : p.y), o.ylog);
  const X = scale(xd, o.xlog, m.l, W - m.r), Y = scale(yd, o.ylog, H - m.b, m.t);
  let g = '';
  for (const v of ticks(yd, o.ylog, 5)) g += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(v)}" y2="${Y(v)}" class="grid"/><text x="${m.l - 6}" y="${Y(v) + 4}" text-anchor="end">${tl(v)}</text>`;
  const xt = ticks(xd, o.xlog, small ? 4 : 7);
  for (const v of xt) g += `<line x1="${X(v)}" x2="${X(v)}" y1="${m.t}" y2="${H - m.b}" class="grid v"/><text x="${X(v)}" y="${H - m.b + strip + 16}" text-anchor="middle">${tl(v)}</text>`;
  if (o.bands) for (const s of o.bands) { const a = Math.max(m.l, X(Math.max(s.a, xd[0]))), b = Math.min(W - m.r, X(Math.min(s.b, xd[1]))); if (b - a < 1) continue; g += `<rect x="${a}" y="${H - m.b + 4}" width="${b - a - 1}" height="14" rx="2" class="lv${s.lev}" data-tip="${esc(`<b>${esc(s.t)}</b><br>${esc(s.sch)}`)}"/>`; }
  g += `<line x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}" class="axis"/>`;
  g += `<text x="${(m.l + W - m.r) / 2}" y="${H - 6}" text-anchor="middle" class="al">${esc(o.xl)}</text><text x="${m.l - 44}" y="14" class="al">${esc(o.yl.replace('{u}', ru()))}</text>`;
  const pts = [];
  o.series.forEach((s, si) => {
    const P = s.pts.filter(p => isFinite(p.x) && isFinite(p.y) && (!o.xlog || p.x > 0) && (!o.ylog || p.y > 0)).map(p => ({ ...p, px: X(p.x), py: Y(o.rate ? cv(p.y) : p.y), s }));
    if (s.line && P.length > 1) g += `<polyline fill="none" style="stroke:var(${s.c});stroke-width:2${s.dash ? ';stroke-dasharray:5 4' : ''}" points="${P.map(p => p.px + ',' + p.py).join(' ')}"/>`;
    for (const p of P) { g += shape(s.sh, p.px, p.py, s.c, s.hollow || p.cen); pts.push(p); }
  });
  svg.innerHTML = g + '<g class="hl"></g>';
  svg.onpointermove = e => {
    const r = svg.getBoundingClientRect(), x = (e.clientX - r.left) * W / r.width, y = (e.clientY - r.top) * H / r.height;
    let best = null, bd = 22 * 22; for (const p of pts) { const d = (p.px - x) ** 2 + (p.py - y) ** 2; if (d < bd) { bd = d; best = p; } }
    const hl = svg.querySelector('.hl');
    if (!best) { hl.innerHTML = ''; if (!e.target.closest('[data-tip]')) hideTip(); return; }
    hl.innerHTML = `<circle cx="${best.px}" cy="${best.py}" r="9" style="fill:none;stroke:var(--ink);stroke-width:1.5"/>`;
    const yv = o.rate ? rate(best.y) : sig(best.y) + (o.yu ? ' ' + o.yu : '');
    showTip(`<b>${esc(best.s.n)}</b><br>${esc(o.xs || o.xl)}: ${best.cen ? best.cen : ''}${sig(best.x)}<br>${esc(o.ys || 'Value')}: ${yv}${best.tip ? '<br>' + best.tip : ''}`, e.clientX, e.clientY);
  };
  svg.onpointerleave = () => { svg.querySelector('.hl').innerHTML = ''; hideTip(); };
}

/* ---------- row chart: ranges, dots, dumbbells (HTML) ---------- */
function rows(box, o) {
  const vals = o.rows.flatMap(r => r.marks.flatMap(k => [k.v, k.lo, k.hi])).filter(v => v != null && isFinite(v)).map(v => o.rate ? cv(v) : v);
  const xd = o.x || autoDom(o.xlog ? vals.filter(v => v > 0) : vals.concat(o.zero === false ? [] : [0]), o.xlog);
  const P = v => { const f = scale(xd, o.xlog, 0, 100)(o.rate ? cv(v) : v); return Math.max(0, Math.min(100, f)); };
  const tk = ticks(xd, o.xlog, 5);
  const grid = tk.map(v => `<i style="left:${scale(xd, o.xlog, 0, 100)(v)}%"></i>`).join('');
  const fmtv = v => o.rate ? rate(v) : sig(v) + (o.u ? ' ' + o.u : '');
  let h = '';
  for (const r of o.rows) {
    let marks = '';
    for (const k of r.marks) {
      const s = o.series[k.s];
      const t = `<b>${esc(r.label)}</b><br>${esc(s.n)}: ${k.v != null ? fmtv(k.v) : ''}${k.lo != null ? ` (range ${fmtv(k.lo)} – ${fmtv(k.hi)})` : ''}${k.tip ? '<br>' + k.tip : ''}`;
      if (k.lo != null && k.hi != null) marks += `<b class="rg${k.v == null ? ' solo' : ''}" style="left:${P(k.lo)}%;width:${Math.max(.6, P(k.hi) - P(k.lo))}%;background:var(${s.c})" data-tip="${esc(t)}"></b>`;
      if (k.v != null && (!o.xlog || k.v > 0)) marks += `<span class="mk" style="left:${P(k.v)}%" data-tip="${esc(t)}">${swatch({ ...s, line: false })}</span>`;
      else if (k.v === 0) marks += `<span class="mk zero" style="left:0" data-tip="${esc(t)}">0</span>`;
    }
    if (o.dumb && r.marks.length === 2 && r.marks.every(k => k.v > 0)) { const a = P(r.marks[0].v), b = P(r.marks[1].v); marks = `<b class="db" style="left:${Math.min(a, b)}%;width:${Math.abs(b - a)}%"></b>` + marks; }
    h += `<div class="rl">${esc(r.label)}${r.sub ? `<small>${r.sub}</small>` : ''}</div><div class="rt">${grid}${marks}</div>`;
  }
  h += `<div></div><div class="rax">${tk.map(v => `<span style="left:${scale(xd, o.xlog, 0, 100)(v)}%">${tl(v)}</span>`).join('')}</div><div></div><div class="ral">${esc((o.xl || '').replace('{u}', ru()))}</div>`;
  box.innerHTML = `<div class="rc">${h}</div>`;
}

/* ---------- ladder chart: corrosivity classes by scheme ---------- */
function ladderHTML(key, mark) {
  const V = VARS[key], L = ladder(key); if (!L.length) return '';
  const f = scale(V.dom, V.log, 0, 100), P = v => Math.max(0, Math.min(100, f(Math.max(V.dom[0], Math.min(V.dom[1], v)))));
  const tk = ticks(V.dom, V.log, 6), grid = tk.map(v => `<i style="left:${f(v)}%"></i>`).join('');
  let h = '';
  for (const row of L) {
    let segs = '';
    for (const s of row.segs) {
      const a = P(s.a), b = P(s.b); if (b - a <= 0) continue;
      const lab = `${isFinite(s.a) ? sig(s.a) : ''}${isFinite(s.a) && isFinite(s.b) ? '–' : isFinite(s.b) ? '< ' : '> '}${isFinite(s.b) ? sig(s.b) : ''} ${V.u}`.trim();
      segs += `<b class="lv${s.lev}" style="left:${a}%;width:${b - a}%" data-tip="${esc(`<b>${esc(s.t)}</b><br>${esc(row.sch)} · ${esc(lab)}<br>${srcLink(s.r.Source, s.r['Where in source'])}`)}"><em>${esc(s.t.replace(/ \(.*\)$/, '').replace(/ corrosion load$/, ''))}</em></b>`;
    }
    h += `<div class="rl">${esc(row.sch)}</div><div class="rt lad">${grid}${segs}${mark != null && isFinite(mark) ? `<u style="left:${P(mark)}%"></u>` : ''}</div>`;
  }
  h += `<div></div><div class="rax">${tk.map(v => `<span style="left:${f(v)}%">${tl(v)}</span>`).join('')}</div><div></div><div class="ral">${esc(V.n)}${V.u ? ', ' + esc(V.u) : ''}</div>`;
  return `<div class="rc">${h}</div>`;
}
const levKey = () => `<div class="dleg lvk">${LEVN.map((n, i) => `<span><b class="lv${i}"></b>${n}</span>`).join('')}</div>`;

/* ---------- dataset extraction ---------- */
const tNBS = TB('Site datasets', 'A'), tDNV = TB('Site datasets', 'B'), tGTI = TB('Site datasets', 'G'), tMAL = TB('Site datasets', 'F'), tNIG = TB('Site datasets', 'H'), tNIGt = TB('Site datasets', 'I');
function pts(t, xre, yre, tipf, filt) {
  if (!t) return [];
  const xi = colOf(t, xre), yi = colOf(t, yre); if (xi < 0 || yi < 0) return [];
  const si = colOf(t, /^Source$/), wi = colOf(t, /^Where in source$/);
  return t.rows.filter(r => !filt || filt(r)).map(r => { const x = num(r[xi]), y = num(r[yi]); if (!x || !y) return null; return { x: x.v, y: y.v, cen: x.cen || (y.cen ? 'y' : false), tip: (tipf ? tipf(r) + '<br>' : '') + srcLink(r[si], r[wi]) }; }).filter(Boolean);
}
const nbsTip = r => `NBS soil ${esc(r[0])}: ${esc(r[1])}, ${esc(r[3])}`;
const dnvTip = r => `${esc(r[0])}, ${esc(r[1])}`;
const gtiTip = r => `Dig ${esc(r[0])}, ${esc(r[6])} probe`;
const S1 = '--c1', S2 = '--c2', S3 = '--c3', S4 = '--c4';
function nbs(xre) { return { n: 'NBS 1934: avg pitting rate, pipe buried ~10 yr', c: S1, sh: 'c', pts: pts(tNBS, xre, /Avg pitting rate \(mm\/yr\)/, nbsTip) }; }
function gti(xre) { return [{ n: 'GTI 2010: LPR on dig-site soil, 3-electrode', c: S2, sh: 's', pts: pts(tGTI, xre, /Average \(mm\/yr\)/, gtiTip, r => /3/.test(r[6])) }, { n: 'GTI 2010: same soils, 2-electrode (reads high)', c: S2, sh: 's', hollow: true, pts: pts(tGTI, xre, /Average \(mm\/yr\)/, gtiTip, r => /2/.test(r[6])) }, { n: 'GTI 2010: probe type not stated', c: S2, sh: 'd', hollow: true, pts: pts(tGTI, xre, /Average \(mm\/yr\)/, gtiTip, r => !/[23]/.test(r[6])) }]; }
function dnv(xre) { return { n: 'DNV 2009: LPR on dig-site soil', c: S3, sh: 't', pts: pts(tDNV, xre, /LPR rate \(mm\/yr\)/, dnvTip) }; }

/* rates rows → row chart */
function rateRows(filter, labelf) {
  const R = D.rates.rows.filter(filter), out = [];
  for (const r of R) {
    const g = [r['General rate min (mm/yr)'], r['General rate avg (mm/yr)'], r['General rate max (mm/yr)']], p = [r['Pitting rate min (mm/yr)'], r['Pitting rate avg (mm/yr)'], r['Pitting rate max (mm/yr)']], ot = r['Other value (mm/yr)'];
    const tipx = `${r.Notes ? esc(r.Notes) + '<br>' : ''}${r['Original data'] ? 'Original data: ' + esc(r['Original data']) + '<br>' : ''}${srcLink(r.Source, r['Where in source'])}`;
    const marks = [];
    const mk = (a, s) => { let [lo, av, hi] = a; if (lo == null && av == null && hi == null) return; if (av != null && (lo != null) !== (hi != null)) { lo = lo ?? av; hi = hi ?? av; } const both = lo != null && hi != null; marks.push({ s, v: av ?? (both ? null : (hi ?? lo)), lo: both ? lo : null, hi: both ? hi : null, tip: tipx }); };
    mk(g, 0); mk(p, 1); if (ot != null) marks.push({ s: 2, v: ot, tip: tipx });
    if (!marks.length) continue;
    out.push({ label: labelf ? labelf(r) : r.Condition, sub: `${esc(sl(r.Source))}${r['Data points (n)'] ? ' · n = ' + r['Data points (n)'] : ''}${flagged(r.Notes) ? ' · <span class="flag">check note</span>' : ''}`, marks });
  }
  return out;
}
const RSER = [{ n: 'General (uniform) rate: avg, with min–max', c: S1, sh: 'c' }, { n: 'Pitting rate: avg, with min–max', c: S2, sh: 's' }, { n: 'Single reported value', c: S3, sh: 't' }];

/* stats */
const tNIST = TB('NIST correlations', 'A'), tDNVr = TB('Statistics & models', 'A'), tML = TB('Statistics & models', 'F');
const nistR = name => { const r = tNIST?.rows.find(r => r[0] === name); return r ? { v: r[2], pen: r[3], n: r[1] } : null; };
const dnvR = re => { const r = tDNVr?.rows.find(r => re.test(r[0])); return r ? { all: r[5], clay: r[1], sand: r[7], pall: r[6] } : null; };
const mlI = name => { const r = tML?.rows.find(r => r[0] === name); return r ? r[1] : null; };
const findings = re => D.findings.rows.filter(r => re.test(r.Factor));
const crit = re => CR.filter(r => re.test(r.Factor));

/* ---------- parameters ---------- */
const P = [
  { k: 'rho', n: 'Soil resistivity', dir: 'down', eff: 'Lower resistivity, higher corrosion. The trend is real but weak: high resistivity does not rule out pitting.',
    nist: 'Conductivity', nistNote: 'conductivity (the inverse of resistivity)', dnv: /^Resistivity/, ml: 'Resistivity', other: [['Dong 2024 random forest', '36.8% importance (top input)']],
    charts: [
      { t: 'Measured corrosion rate vs soil resistivity', sub: 'Each point is one soil. Methods differ (pitting from buried pipe vs LPR on a soil sample), so compare trends, not levels.', kind: 'sc', o: () => ({ xlog: true, ylog: true, rate: true, xl: 'Soil resistivity, ohm-cm', xs: 'Resistivity', ys: 'Rate', yl: 'Corrosion rate, {u}', series: [nbs(/^Resistivity/), ...gti(/^Soil resistivity/), dnv(/^Resistivity/)], bands: ladder('rho').find(r => r.sch === 'NACE')?.segs.map(s => ({ ...s, sch: 'NACE resistivity class' })) }), foot: 'Coloured strip under the axis: NACE resistivity classes.' },
      { t: 'Published average rates by resistivity class', sub: 'NBS field data as summarised by EPRI, and ASME B31.8S default rates.', kind: 'rows', o: () => ({ xlog: true, rate: true, xl: 'Corrosion rate, {u}', series: RSER, rows: rateRows(r => r.Factor === 'Soil resistivity' || /^ASME B31\.8S/.test(r.Condition)) }) },
    ], lad: 'rho', fin: /^Soil resistivity$/, cri: /resistivity/i },
  { k: 'ph', n: 'Soil pH and acidity', dir: 'down', eff: 'Acid soils (pH below about 5.5) corrode steel faster. Between pH 4.5 and 8.5, pH alone has little effect; total acidity tracks corrosion better than pH.',
    nist: 'pH', dnv: /^pH/, ml: 'pH', extra: () => { const a = nistR('Total acidity'); return a ? [['NBS total acidity, r', sig(a.v) + ` (n = ${a.n})`]] : []; },
    charts: [
      { t: 'Measured corrosion rate vs soil pH', sub: 'Same three data sets as resistivity. The strip shows a common pH classification.', kind: 'sc', o: () => ({ ylog: true, rate: true, xl: 'Soil pH', xs: 'pH', ys: 'Rate', yl: 'Corrosion rate, {u}', x: [3, 11], series: [nbs(/^pH$/), ...gti(/^Soil pH/), dnv(/^pH$/)], bands: ladder('ph').find(r => r.sch === 'Soil pH classification')?.segs }) },
      { t: 'Pitting rate vs total soil acidity (NBS sites)', sub: 'Denison & Hobbs (1934): acidity is the stronger driver in acid soils.', kind: 'sc', o: () => ({ rate: true, xl: 'Total acidity, meq/100 g soil', xs: 'Total acidity', ys: 'Pitting rate', yl: 'Avg pitting rate, {u}', series: [{ ...nbs(/^Total acidity/), n: 'NBS 1934: avg pitting rate, ~10 yr' }] }) },
    ], lad: 'ph', fin: /^Soil pH$/, cri: /pH/ },
  { k: 'moist', n: 'Moisture', dir: 'peak', eff: 'Water is the electrolyte: wetter soil is more conductive and more corrosive, up to about 60–85% saturation. Beyond that, oxygen runs short and the rate can fall.',
    nist: 'Moisture equivalent', dnv: /^Moisture/, ml: 'Moisture index',
    charts: [
      { t: 'Corrosion rate vs moisture content', sub: 'Field coupons in Malaysia (12 months) and DNV dig-site soils (LPR).', kind: 'sc', o: () => ({ rate: true, xl: 'Moisture content, %', xs: 'Moisture', ys: 'Rate', yl: 'Corrosion rate, {u}', series: [{ n: 'Yahaya 2011: X70 coupons, 12 months (read from figure)', c: S1, sh: 'c', pts: pts(tMAL, /moisture/i, /corrosion rate/i, r => esc(r[0])) }, dnv(/^Moisture/)] }) },
      { t: 'Moisture lowers soil resistivity', sub: 'EPRI Table 6-3 (from the IEEE Green Book).', kind: 'sc', o: () => { const t = TB('Charts', '4'); const mk = (i, n, c, sh) => ({ n, c, sh, line: true, pts: t.rows.map(r => ({ x: r[0], y: r[i], tip: esc(r[3]) })) }); return { ylog: true, xl: 'Moisture, % by weight', xs: 'Moisture', ys: 'Resistivity', yu: 'ohm-cm', yl: 'Resistivity, ohm-cm', series: [mk(1, 'Top soil', S1, 'c'), mk(2, 'Sandy loam', S2, 's')] }; } },
    ], fin: /^(Moisture \/ saturation|Seasonal change)$/, cri: /moisture/i },
  { k: 'drain', n: 'Drainage and aeration', dir: 'up', eff: 'Poorly drained, poorly aerated soils have the highest pitting rates. Oxygen differences along a pipe (differential aeration) drive the most common corrosion cell.',
    nist: 'Air-pore space', ml: 'Internal drainage',
    charts: [
      { t: 'Corrosion rate by soil drainage', sub: 'NBS field data via EPRI Table 5-3.', kind: 'rows', o: () => ({ xlog: true, rate: true, xl: 'Corrosion rate, {u}', series: RSER, rows: rateRows(r => r.Factor === 'Soil drainage') }) },
      { t: 'Corrosion rate by air-pore space', sub: 'Same source: aeration on its own gives no clear trend.', kind: 'rows', o: () => ({ xlog: true, rate: true, xl: 'Corrosion rate, {u}', series: RSER, rows: rateRows(r => /porosity/.test(r.Factor), r => r.Condition.replace('Air-pore space ', '')) }) },
    ], fin: /^(Drainage \/ soil texture|Oxygen \/ aeration)$/, cri: /drainage|AWWA points: moisture/i },
  { k: 'eh', n: 'Redox potential', dir: 'down', eff: 'Low or negative redox potential means little oxygen and conditions where sulfate-reducing bacteria thrive (MIC). Above about +400 mV soil is generally non-corrosive.',
    charts: [
      { t: 'Corrosion rate in soils with negative redox (Nigeria)', sub: 'All 12 sites were −150 to −185 mV; rate after 40 days burial, by city.', kind: 'sc', o: () => { const byCity = {}; tNIGt?.rows.forEach(r => { if (r[2] === 40) byCity[r[0]] = r[6]; }); const ci = c => byCity[c]; return { rate: true, xl: 'Redox potential, mV', xs: 'Redox', ys: 'Rate at 40 days', yl: 'Corrosion rate, {u}', series: [{ n: 'Agarry 2016: mild steel, 40-day burial', c: S1, sh: 'c', pts: (tNIG?.rows || []).map(r => ({ x: r[7], y: ci(r[0]), tip: `${esc(r[0])} ${esc(r[1])}, ${esc(r[2])}<br>Rate is the city value at 40 days<br>${srcLink(r[11], r[12])}` })).filter(p => p.y != null) }] }; } },
    ], lad: 'eh', fin: /^Redox potential$/, cri: /redox/i },
  { k: 'cl', n: 'Chlorides', dir: 'up', eff: 'Chlorides lower resistivity and break down protective films. Adding 1,000 ppm chloride to a sandy soil can raise the rate about tenfold; chloride was the best single predictor in sand.',
    nist: 'Chloride', dnv: /^Chloride/, ml: 'Chloride',
    charts: [
      { t: 'LPR rate vs chloride (DNV dig sites)', sub: 'Hollow markers are below the detection limit (plotted at the limit).', kind: 'sc', o: () => ({ xlog: true, rate: true, xl: 'Chloride, mg/kg', xs: 'Chloride', ys: 'LPR rate', yl: 'LPR rate, {u}', series: [dnv(/^Cl⁻/)], bands: ladder('cl').find(r => r.sch === 'Chloride classification')?.segs }) },
      { t: 'Reported rates with and without chloride', kind: 'rows', o: () => ({ xlog: true, rate: true, xl: 'Corrosion rate, {u}', series: RSER, rows: rateRows(r => r.Factor === 'Chlorides') }) },
    ], lad: 'cl', fin: /^Chlorides$/, cri: /chloride/i },
  { k: 'so4', n: 'Sulfates and sulfides', dir: 'up', eff: 'Sulfate is less aggressive than chloride on its own, but it feeds sulfate-reducing bacteria that make corrosive sulfide. It was the best single predictor of LPR rate in clay.',
    nist: 'Sulfate', dnv: /^Sulfate/, ml: 'Sulfate',
    charts: [
      { t: 'LPR rate vs sulfate (DNV dig sites)', sub: 'Hollow markers are below the detection limit.', kind: 'sc', o: () => ({ xlog: true, rate: true, xl: 'Sulfate, mg/kg', xs: 'Sulfate', ys: 'LPR rate', yl: 'LPR rate, {u}', series: [dnv(/^SO₄/)], bands: ladder('so4').find(r => r.sch === 'Sulfate classification')?.segs }) },
    ], lad: 'so4', fin: /^Sulfates$/, cri: /sulfate|sulfide/i },
  { k: 'soil', n: 'Soil type and texture', dir: 'up', eff: 'Fine, high-plasticity clays and organic soils corrode steel more than free-draining sands and loams. Steel type matters far less than the soil.',
    nist: 'Clay (%)',
    charts: [
      { t: 'Corrosion rate by soil type (upper bound)', sub: 'Rate at the 80% confidence level of published tests, not an average (EPRI Table 5-2).', kind: 'rows', o: () => ({ rate: true, xl: 'Corrosion rate, {u}', series: RSER, rows: rateRows(r => r.Factor === 'Soil type') }) },
      { t: 'Pit growth constants d = k·tᵅ by soil type', sub: 'Caleyo method refit (DNV 2009, Table 3). Higher α = pits keep growing faster.', kind: 'rows', o: () => { const t = TB('Statistics & models', 'E'); return { x: [0.5, 1], zero: false, xl: 'Time exponent α', series: [{ n: 'Mexico pipelines (Caleyo)', c: S1, sh: 'c' }, { n: 'NBS burial sites (NIST)', c: S2, sh: 's' }], rows: [...new Set(t.rows.map(r => r[1]))].map(s => ({ label: s, marks: t.rows.filter(r => r[1] === s).map(r => ({ s: /Caleyo/.test(r[0]) ? 0 : 1, v: r[3], tip: `k = ${r[2]}, α = ${r[3]}, ${r[4]} sites<br>${srcLink(r[5], r[6])}` })) })) }; } },
    ], fin: /^(Steel type)$/, cri: /texture|MSE/i },
  { k: 'mic', n: 'Bacteria (MIC)', dir: 'up', eff: 'Sulfate-reducing and other bacteria can raise corrosion rates several-fold (up to more than 20× in oxygen-free soil), most of all under disbonded coating where CP cannot reach.',
    charts: [
      { t: 'Corrosion rate without vs with bacteria', sub: 'Paired lab tests from five studies (MIC tab, table B).', kind: 'rows', o: () => { const t = TB('MIC (bacteria)', 'B'); return { xlog: true, rate: true, dumb: true, xl: 'Corrosion rate, {u}', series: [{ n: 'Without bacteria (sterile)', c: S1, sh: 'c' }, { n: 'With bacteria', c: S2, sh: 's' }], rows: t.rows.map(r => ({ label: r[0], sub: `${esc(sl(r[4]))} · ${sig(r[3])}× · ${esc(r[5])}`, marks: [{ s: 0, v: r[1], tip: srcLink(r[4]) }, { s: 1, v: r[2], tip: `Ratio with ÷ without: ${sig(r[3])}<br>${srcLink(r[4])}` }] })) }; } },
      { t: 'Rate over time in soils with active microbes', sub: 'Mild steel in three Nigerian soils (Agarry 2016): rates rise as biofilm grows.', kind: 'sc', o: () => timeSeries() },
      { t: 'Field and burial studies with active microbes', sub: 'No sterile control, so these show rates in microbially active soil, not the effect of the microbes alone.', kind: 'rows', o: () => { const t = TB('MIC (bacteria)', 'C'); return { xlog: true, rate: true, xl: 'Corrosion rate, {u}', series: [{ n: 'Range reported (low–high)', c: S3, sh: 't' }], rows: t.rows.map(r => ({ label: `${r[1]}: ${r[2]}`, sub: `${esc(sl(r[8]))} · ${esc(r[3])}`, marks: [{ s: 0, v: null, lo: r[5], hi: r[6], tip: `${esc(r[10] || '')}<br>${srcLink(r[8], r[9])}` }] })) }; } },
    ], fin: /^MIC$/, cri: /bacteria|SRB|Sulfate$/ },
  { k: 'cp', n: 'Coating and cathodic protection', dir: 'down', eff: 'Coating plus CP cuts rates by an order of magnitude or more: coated, CP-protected lines averaged 0.034 mm/y against a 0.4 mm/y bare-steel default. Each 100 mV of cathodic polarization cuts the rate about tenfold.',
    charts: [
      { t: 'From bare steel to coated and protected', sub: 'Defaults and measurements for bare steel, with CP, and on coated CP-protected pipelines.', kind: 'rows', o: () => ({ xlog: true, rate: true, x: [0.001, 10], xl: 'Corrosion rate, {u}', series: RSER, rows: rateRows(r => /^(Bare steel, no CP|Default rate when no data|Cathodic protection|Coated pipelines with CP)/.test(r.Factor) && !/ASME/.test(r.Condition)) }) },
    ], fin: /^(Coating|Cathodic protection)$/, cri: /cathodic|coating/i },
  { k: 'galv', n: 'Galvanic and stray current', dir: 'up', eff: 'Coupling steel to copper grounding or to steel in concrete makes it the anode. Copper coupling gave 0.8–6.8 mm/y in lab soils, many times the uncoupled rate; stray DC can be worse still.',
    charts: [
      { t: 'Steel coupled to copper: rate vs area ratio', sub: 'Three soils from a coastal failure site (CC Technologies 2004, via EPRI). Dashed lines are the same steel uncoupled.', kind: 'sc', o: () => { const t = TB('Galvanic studies', 'A'); const soils = [...new Set(t.rows.map(r => r[0]))]; const C = [S1, S2, S3], SH = ['c', 's', 't']; const ser = []; soils.forEach((s, i) => { const rr = t.rows.filter(r => r[0] === s).sort((a, b) => a[2] - b[2]); ser.push({ n: `Soil ${s}, ${rr[0][1].toLocaleString('en-US')} ohm-cm: coupled`, c: C[i], sh: SH[i], line: true, pts: rr.map(r => ({ x: r[2], y: r[4], tip: `Galvanic current ${r[3]} A/cm²<br>${srcLink(r[7], r[8])}` })) }); ser.push({ n: `Soil ${s}: uncoupled (LPR)`, c: C[i], sh: SH[i], hollow: true, line: true, dash: true, pts: rr.map(r => ({ x: r[2], y: r[6], tip: srcLink(r[7], r[8]) })) }); }); return { ylog: true, rate: true, x: [0, 11], xl: 'Copper : steel area ratio', xs: 'Area ratio', ys: 'Rate', yl: 'Corrosion rate, {u}', series: ser }; } },
    ], fin: /^(Galvanic coupling|Stray current)$/, cri: /^$/ },
  { k: 'time', n: 'Exposure time', dir: 'down', eff: 'Rates usually fall with time as corrosion products build up: pit depth grows as d = k·tⁿ with n below 1. Dividing loss by time to get a rate ignores this. Exposure time was the strongest input in the NBS machine-learning model.',
    ml: 'Exposure duration', other: [['Dong 2024 random forest', '15.7% importance (exposure time)']],
    charts: [
      { t: 'Corrosion rate over time (weight loss)', sub: 'Mild steel in three Nigerian soils with active microbes.', kind: 'sc', o: () => timeSeries() },
      { t: 'Pit-depth rate after 5 and 10 months (Beijing burial)', sub: 'Deepest pit ÷ exposure time: pits barely deepened between 5 and 10 months, so the apparent rate halves.', kind: 'rows', o: () => ({ rate: true, xl: 'Pit-depth rate, {u}', series: RSER, rows: rateRows(r => r.Source === 'SpringerNature_2021_Huang' && /pit/.test(r.Condition)) }) },
    ], fin: /^Time$/, cri: /^$/ },
  { k: 'other', n: 'Temperature and other factors', dir: 'mixed', eff: 'Higher temperature speeds reactions but lowers dissolved oxygen. Steel grade makes little difference. Two-electrode LPR probes read higher than three-electrode probes.',
    nist: 'Temperature',
    charts: [], fin: /^(Temperature|Measurement method|Multiple factors)$/, cri: /^$/ },
];
function timeSeries() {
  const t = tNIGt; const C = [S1, S2, S3], SH = ['c', 's', 't'];
  return { rate: true, x: [0, 45], xl: 'Exposure, days', xs: 'Days', ys: 'Rate', yl: 'Corrosion rate, {u}', series: [...new Set(t.rows.map(r => r[0]))].map((c, i) => ({ n: c, c: C[i], sh: SH[i], line: true, pts: t.rows.filter(r => r[0] === c).map(r => ({ x: r[2], y: r[6], tip: `Biofilm biomass ${r[4]} g<br>${srcLink(r[7], r[8])}` })) })) };
}
const DIR = { up: ['↑', 'Raises corrosion'], down: ['↓', 'Lowers corrosion'], peak: ['↗↘', 'Rises, then falls'], mixed: ['±', 'Mixed'] };

/* ---------- effect views ---------- */
let cur = 'all';
function statTiles(p) {
  const t = [];
  if (p.nist) { const r = nistR(p.nist); if (r) t.push(['NBS sites: correlation with mass-loss rate', `r = ${sig(r.v)}`, `${p.nistNote || p.nist}, ${r.n} sites (NIST 2007)`]); }
  if (p.dnv) { const r = dnvR(p.dnv); if (r) t.push(['DNV dig sites: correlation with LPR rate', `r = ${sig(r.all)}`, `all soils · sand ${sig(r.sand)} · clay ${sig(r.clay)} (EPRI 2012)`]); }
  if (p.ml) { const v = mlI(p.ml); if (v != null) t.push(['Machine-learning importance (NBS data)', v + '%', `${p.ml}, ExtraTrees model (MTI 2026)`]); }
  (p.other || []).forEach(o => t.push([o[0], o[1].split(' ')[0], o[1].split(' ').slice(1).join(' ')]));
  (p.extra ? p.extra() : []).forEach(o => t.push([o[0], o[1].split(' ')[0], o[1].split(' ').slice(1).join(' ')]));
  return t.length ? `<div class="tiles">${t.map(x => `<div class="tile"><span>${esc(x[0])}</span><b>${esc(x[1])}</b><small>${esc(x[2])}</small></div>`).join('')}</div>` : '';
}
function chartCard(c, i) {
  return `<figure class="dcard" data-i="${i}"><figcaption><b>${esc(c.t)}</b>${c.sub ? `<span>${esc(c.sub)}</span>` : ''}</figcaption><div class="dlegw"></div><div class="dfig">${c.kind === 'sc' ? '<svg class="dsc" role="img" aria-label="' + esc(c.t) + '"></svg>' : ''}</div>${c.foot ? `<p class="dfoot">${esc(c.foot)}</p>` : ''}<button type="button" class="ghost tbtn" aria-expanded="false">Show data as a table</button><div class="dtab" hidden></div></figure>`;
}
function chartTable(c, o) {
  if (c.kind === 'sc') {
    const r = o.series.flatMap(s => s.pts.map(p => `<tr><td>${esc(s.n)}</td><td>${p.cen && p.cen !== 'y' ? p.cen : ''}${sig(p.x)}</td><td>${o.rate ? rate(p.y) : sig(p.y)}</td><td>${p.tip || ''}</td></tr>`)).join('');
    return `<div class="scroll"><table><thead><tr><th>Series</th><th>${esc(o.xs || o.xl)}</th><th>${esc((o.ys || 'Value'))}</th><th>Detail and source</th></tr></thead><tbody>${r}</tbody></table></div>`;
  }
  const r = o.rows.flatMap(row => row.marks.map(k => `<tr><td>${esc(row.label)}</td><td>${esc(o.series[k.s].n)}</td><td>${k.v != null ? (o.rate ? rate(k.v) : sig(k.v)) : ''}${k.lo != null ? ` (${o.rate ? rate(k.lo) : sig(k.lo)} – ${o.rate ? rate(k.hi) : sig(k.hi)})` : ''}</td><td>${k.tip || ''}</td></tr>`)).join('');
  return `<div class="scroll"><table><thead><tr><th>Condition</th><th>Measure</th><th>Value</th><th>Detail and source</th></tr></thead><tbody>${r}</tbody></table></div>`;
}
function drawCharts() {
  const p = P.find(x => x.k === cur); if (!p) { if (cur === 'all') drawOverview(); return; }
  document.querySelectorAll('#dbview .dcard').forEach(card => {
    const c = p.charts[+card.dataset.i], o = c.o();
    card.querySelector('.dlegw').innerHTML = legend(c.kind === 'sc' ? o.series : o.series.filter((s, si) => o.rows.some(r => r.marks.some(k => k.s === si))));
    if (c.kind === 'sc') scatter(card.querySelector('.dfig'), o); else rows(card.querySelector('.dfig'), o);
    const tb = card.querySelector('.dtab'); if (!tb.hidden) tb.innerHTML = chartTable(c, o);
  });
}
function critTable(rs) {
  return rs.length ? `<div class="scroll"><table class="stack"><thead><tr><th>Factor</th><th>Range</th><th>Class</th><th>Scheme</th><th>Source</th></tr></thead><tbody>${rs.map(r => `<tr><td>${esc(r.Factor)}</td><td>${esc(r['Range / value'])}</td><td><span class="lvc lv${level(r.Classification)}"></span>${esc(r.Classification)}</td><td>${esc(r['Scheme / standard'])}</td><td>${srcLink(r.Source, r['Where in source'])}${r.Notes ? `<br><small>${esc(r.Notes)}</small>` : ''}</td></tr>`).join('')}</tbody></table></div>` : '';
}
function findList(rs) {
  return `<ul class="finds">${rs.map(r => `<li>${esc(r.Finding)}${r['Key numbers'] ? ` <b class="kn">${esc(r['Key numbers'])}</b>` : ''} <span class="fs">${srcLink(r.Source, r['Where in source'])}</span></li>`).join('')}</ul>`;
}
function renderView() {
  document.querySelectorAll('#dbpar button').forEach(b => b.setAttribute('aria-pressed', b.dataset.k === cur));
  const v = $('dbview');
  if (cur === 'all') { v.innerHTML = overviewHTML(); drawOverview(); return; }
  const p = P.find(x => x.k === cur), d = DIR[p.dir];
  const F = findings(p.fin), C = p.cri.source === '^$' ? [] : crit(p.cri);
  v.innerHTML = `<div class="pvh"><span class="dir dir-${p.dir}" title="${d[1]}">${d[0]}</span><div><h4>${esc(p.n)}</h4><p>${esc(p.eff)}</p></div></div>
  ${statTiles(p)}
  <div class="dgrid">${p.charts.map(chartCard).join('')}</div>
  ${p.lad ? `<div class="dsec"><h5>How the standards classify ${esc(VARS[p.lad].n.toLowerCase())}</h5>${levKey()}${ladderHTML(p.lad)}</div>` : ''}
  <div class="dtwo">${F.length ? `<div class="dsec"><h5>Findings from the literature (${F.length})</h5>${findList(F)}</div>` : ''}${C.length ? `<div class="dsec"><h5>Corrosivity criteria (${C.length})</h5>${critTable(C)}</div>` : ''}</div>`;
  drawCharts();
}

/* overview: every parameter at once */
const OV_NIST = [...(tNIST?.rows || [])].sort((a, b) => b[2] - a[2]);
function overviewHTML() {
  const rowsH = P.filter(p => p.k !== 'other').map(p => {
    const d = DIR[p.dir], n = p.nist && nistR(p.nist), q = p.dnv && dnvR(p.dnv), ml = p.ml && mlI(p.ml);
    const bar = (v, mx) => v == null ? '<span class="mute">–</span>' : `<span class="ib"><i style="width:${Math.min(100, Math.abs(v) / mx * 100)}%"></i></span>${sig(v)}`;
    return `<tr><td><button type="button" class="plink" data-k="${p.k}">${esc(p.n)}</button></td><td class="dirc"><span class="dir dir-${p.dir}" title="${d[1]}">${d[0]}</span></td><td>${esc(p.eff.split('. ')[0].replace(/\.$/, ''))}.</td><td class="nb">${bar(n?.v, 1)}</td><td class="nb">${bar(q?.all, 1)}</td><td class="nb">${ml != null ? bar(ml, 50) + '%' : '<span class="mute">–</span>'}</td></tr>`;
  }).join('');
  return `<div class="pvh"><span class="dir">∑</span><div><h4>Effect of every parameter at a glance</h4><p>Direction of each factor's effect on external corrosion of buried steel, with the strength of the link in three independent data sets. Pick a parameter for its data, criteria and findings.</p></div></div>
  <div class="scroll"><table class="ovt"><thead><tr><th>Parameter</th><th>Effect</th><th>What the literature says</th><th title="Correlation (r) of site-average mass-loss rate with the soil property, NBS burial sites, NIST 2007">NBS sites, r</th><th title="Pearson r of LPR rate with the soil variable, all soils, DNV dig sites via EPRI 2012">DNV dig sites, r</th><th title="ExtraTrees feature importance, NBS data, MTI 2026">ML importance</th></tr></thead><tbody>${rowsH}</tbody></table></div>
  <p class="dfoot">r values are as printed. NBS r is for conductivity (resistivity row), air-pore space (drainage) and clay % (soil type). DNV r is for all soils; sand and clay differ a lot (see each parameter). Blank = not measured in that data set.</p>
  <div class="dgrid">
   <figure class="dcard"><figcaption><b>Which soil properties track corrosion at the NBS burial sites</b><span>Correlation of site-average corrosion with 21 soil properties (NIST 2007, Table C1). Higher = stronger link.</span></figcaption><div class="dlegw" id="ov1l"></div><div class="dfig" id="ov1"></div></figure>
   <figure class="dcard"><figcaption><b>What predicts corrosion loss in a machine-learning model</b><span>ExtraTrees feature importance on the NBS data (MTI 2026, Fig. 10). Time, drainage and resistivity dominate.</span></figcaption><div class="dlegw" id="ov2l"></div><div class="dfig" id="ov2"></div></figure>
   <figure class="dcard"><figcaption><b>DNV dig sites: correlation of LPR rate with soil chemistry</b><span>Pearson r by soil group (EPRI 2012, Appendix B). Chloride dominates in sand, sulfate in clay.</span></figcaption><div class="dlegw" id="ov3l"></div><div class="dfig" id="ov3"></div></figure>
  </div>`;
}
function drawOverview() {
  if (!$('ov1')) return;
  const s1 = [{ n: 'Mass-loss rate', c: S1, sh: 'c' }, { n: 'Penetration (pitting) rate', c: S2, sh: 's' }];
  $('ov1l').innerHTML = legend(s1);
  rows($('ov1'), { x: [0, 0.8], xl: 'Correlation coefficient r', series: s1, dumb: false, rows: OV_NIST.map(r => ({ label: r[0], marks: [{ s: 0, v: r[2], tip: `${r[1]} sites · ${srcLink(r[8], r[9])}` }, { s: 1, v: r[3], tip: `${r[1]} sites · ${srcLink(r[8], r[9])}` }] })) });
  const s2 = [{ n: 'Importance', c: S1, sh: 'c' }];
  $('ov2l').innerHTML = '';
  rows($('ov2'), { x: [0, 50], u: '%', xl: 'Feature importance, %', series: s2, bars: true, rows: (tML?.rows || []).map(r => ({ label: r[0], marks: [{ s: 0, v: null, lo: 0, hi: r[1], tip: `${r[1]}% · ${srcLink(r[2], r[3])}` }, { s: 0, v: r[1], tip: `${r[1]}% · ${srcLink(r[2], r[3])}` }] })) });
  const s3 = [{ n: 'All soils', c: S1, sh: 'c' }, { n: 'Sand', c: S2, sh: 's' }, { n: 'Clay', c: S3, sh: 't' }];
  $('ov3l').innerHTML = legend(s3);
  rows($('ov3'), { x: [-0.5, 0.7], xl: 'Pearson r with LPR rate (negative = rate falls as the variable rises)', series: s3, rows: (tDNVr?.rows || []).map(r => ({ label: r[0], marks: [[r[5], r[6], 0], [r[7], r[8], 1], [r[1], r[2], 2]].filter(x => x[0] != null).map(([v, pp, s]) => ({ s, v, tip: `p = ${pp}${pp <= 0.05 ? ' (significant)' : ' (not significant)'}<br>${srcLink(r[9], r[10])}` })) })) });
}

/* ---------- checker ---------- */
const tRates = D.rates.rows;
function inRange(g, v) { return g && v >= g[0] && v <= g[1]; }
function check() {
  const val = id => { const s = $(id).value.trim(); return s === '' ? null : +s; };
  const v = { rho: val('ck-rho'), ph: val('ck-ph'), eh: val('ck-eh'), cl: val('ck-cl'), so4: val('ck-so4') }, dr = $('ck-dr').value, sf = $('ck-sf').value;
  try { localStorage.setItem('corrlib-ck', JSON.stringify({ ...v, dr, sf })); } catch (e) {}
  const out = [];
  const chip = (lev, t) => `<span class="lvc lv${lev}"></span><b>${esc(t)}</b>`;
  // single-variable schemes
  for (const k of Object.keys(VARS)) {
    if (v[k] == null || isNaN(v[k])) continue;
    const items = [];
    for (const row of ladder(k)) { const s = row.segs.find(s => v[k] >= s.a && v[k] <= s.b); if (s) items.push({ sch: row.sch, s }); }
    if (items.length) out.push(`<div class="ckg"><h5>${esc(VARS[k].n)}: ${sig(v[k])} ${esc(VARS[k].u)}</h5><ul>${items.map(i => `<li>${chip(i.s.lev, i.s.t)} <span>${esc(i.sch)}</span></li>`).join('')}</ul><details><summary>Show on the scale</summary>${levKey().replace('dleg lvk', 'dleg lvk sm')}${ladderHTML(k, v[k])}</details></div>`);
  }
  // combined schemes
  const comb = [];
  if (v.ph != null && v.rho != null) {
    const r = CR.filter(r => /EN 12501/.test(r.Factor)).find(r => { const [a, b] = String(r['Range / value']).split(';'); return inRange(rng(a.replace(/^\s*pH\s*/i, '')), v.ph) && inRange(rng(b.replace(/^\s*resistivity\s*/i, '')), v.rho); });
    if (r) comb.push(['EN 12501-2 (pH + resistivity)', level(r.Classification), r.Classification, r]);
  }
  if (v.ph != null || v.cl != null || v.rho != null) {
    const ext = (v.ph != null && v.ph < 6) || (v.cl != null && v.cl > 2000) || (v.rho != null && v.rho < 1000);
    const sl2 = v.ph != null && v.cl != null && v.rho != null && v.ph > 7 && v.cl < 500 && v.rho > 5000;
    const all3 = v.ph != null && v.cl != null && v.rho != null;
    if (ext || all3) { const cls = ext ? 'Extremely aggressive' : sl2 ? 'Slightly aggressive' : 'Moderately aggressive'; comb.push(['Florida DOT (pH, chloride, resistivity)', ext ? 4 : sl2 ? 1 : 2, cls, CR.find(r => /FDOT/.test(r.Factor))]); }
  }
  if ([v.rho, v.ph, v.cl, v.so4].some(x => x != null)) {
    const why = []; if (v.rho != null && v.rho < 3000) why.push('resistivity < 3,000'); if (v.ph != null && (v.ph < 5 || v.ph > 10)) why.push('pH < 5 or > 10'); if (v.cl != null && v.cl > 100) why.push('chloride > 100 ppm'); if (v.so4 != null && v.so4 > 200) why.push('sulfate > 200 ppm');
    const complete = [v.rho, v.ph, v.cl, v.so4].every(x => x != null);
    if (why.length || complete) comb.push(['AASHTO (2002)', why.length ? 3 : 0, why.length ? 'Corrosive: ' + why.join(', ') : 'Not corrosive by any of the four limits', CR.find(r => /AASHTO/.test(r['Scheme / standard']) && /Soil resistivity/.test(r.Factor))]);
  }
  // AWWA C105 points
  const pts = []; let tot = 0, have = 0;
  const pp = (k, f) => { if (v[k] == null) return; const row = ladder(k).find(r => r.sch === 'AWWA C105 points'); const s = row?.segs.find(s => v[k] >= s.a && v[k] <= s.b); if (s) { const n = parseFloat(s.t); tot += n; have++; pts.push(`${f} ${n}`); } };
  pp('rho', 'resistivity'); pp('ph', 'pH'); pp('eh', 'redox');
  if (sf) { const n = { pos: 3.5, trace: 2, neg: 0 }[sf]; tot += n; have++; pts.push(`sulfides ${n}`); }
  if (dr) { const n = { vpoor: 2, poor: 2, fair: 1, good: 0 }[dr]; tot += n; have++; pts.push(`moisture ${n}`); }
  if (have) comb.push(['AWWA C105 10-point scale', tot >= 10 ? 4 : tot >= 5 ? 2 : 1, `${tot} points${tot >= 10 ? ': corrosive to ductile iron (10 or more)' : ' (under 10)'}${have < 5 ? ` · ${have} of 5 inputs given` : ''}`, CR.find(r => /AWWA points: resistivity/.test(r.Factor)), pts.join(' + ')]);
  if (comb.length) out.unshift(`<div class="ckg"><h5>Combined schemes</h5><ul>${comb.map(c => `<li>${chip(c[1], c[2])} <span>${esc(c[0])}${c[4] ? ' · ' + esc(c[4]) : ''}${c[3] ? ' · ' + srcLink(c[3].Source, c[3]['Where in source']) : ''}</span></li>`).join('')}</ul></div>`);
  // rates expected
  const ex = [];
  if (v.rho != null) {
    for (const r of tRates.filter(r => r.Factor === 'Soil resistivity' || /^ASME B31\.8S/.test(r.Condition))) {
      const g = rng(r.Condition.replace(/^ASME B31\.8S:\s*/, '')); if (!inRange(g, v.rho)) continue;
      ex.push(`<li><b>${r['General rate avg (mm/yr)'] != null ? `${rate(r['General rate avg (mm/yr)'])} general, ${rate(r['Pitting rate avg (mm/yr)'])} pitting (averages)` : rate(r['Other value (mm/yr)']) + ' default'}</b> <span>${esc(/ASME/.test(r.Condition) ? r.Condition : 'NBS field tests, ' + r.Condition)} · ${srcLink(r.Source, r['Where in source'])}</span></li>`);
    }
  }
  if (dr) { const nm = { vpoor: 'Very poor', poor: 'Poor', fair: 'Fair', good: 'Good' }[dr]; const r = tRates.find(r => r.Factor === 'Soil drainage' && r.Condition === nm); if (r) ex.push(`<li><b>${rate(r['General rate avg (mm/yr)'])} general, ${rate(r['Pitting rate avg (mm/yr)'])} pitting (averages)</b> <span>NBS field tests, ${esc(nm.toLowerCase())} drainage · ${srcLink(r.Source, r['Where in source'])}</span></li>`); }
  // similar soils
  const sim = [];
  if (v.rho != null || v.ph != null) {
    const add = (t, src, ri, pi, yi, lab, kind, f) => t && t.rows.forEach(r => { if (f && !f(r)) return; const rr = num(r[ri])?.v, ph = num(r[pi])?.v, y = num(r[yi])?.v; if (y == null) return; if (v.rho != null && !(rr && rr >= v.rho / 2 && rr <= v.rho * 2)) return; if (v.ph != null && !(ph != null && Math.abs(ph - v.ph) <= 0.75)) return; sim.push({ y, rr, ph, lab: lab(r), kind, src: r[colOf(t, /^Source$/)], w: r[colOf(t, /^Where/)] }); });
    add(tNBS, 0, colOf(tNBS, /^Resistivity/), colOf(tNBS, /^pH$/), colOf(tNBS, /\(mm\/yr\)/), r => `NBS soil ${r[0]}, ${r[1]}`, 'Pitting, ~10 yr');
    add(tGTI, 0, colOf(tGTI, /resistivity/i), colOf(tGTI, /pH/), colOf(tGTI, /Average \(mm/), r => `GTI dig ${r[0]}`, 'LPR, 3-electrode', r => /3/.test(r[6]));
    add(tDNV, 0, colOf(tDNV, /^Resistivity/), colOf(tDNV, /^pH$/), colOf(tDNV, /LPR rate \(mm/), r => `DNV ${r[0]}, ${r[1]}`, 'LPR');
  }
  let simH = '';
  if (v.rho != null || v.ph != null) {
    const crit2 = [v.rho != null ? `resistivity ${sig(v.rho / 2)}–${sig(v.rho * 2)} ohm-cm` : '', v.ph != null ? `pH ${sig(v.ph - .75)}–${sig(v.ph + .75)}` : ''].filter(Boolean).join(' and ');
    if (sim.length) {
      const ys = sim.map(s => s.y).sort((a, b) => a - b), med = ys[Math.floor(ys.length / 2)];
      simH = `<div class="ckg"><h5>Measured rates in similar soils (${sim.length})</h5><p class="dfoot">Soils in the database with ${crit2}. Median ${rate(med)}, range ${rate(ys[0])} – ${rate(ys[ys.length - 1])}. Methods differ, so treat as indicative.</p><div class="scroll"><table><thead><tr><th>Soil</th><th>Resistivity</th><th>pH</th><th>Rate</th><th>Method</th><th>Source</th></tr></thead><tbody>${sim.sort((a, b) => b.y - a.y).map(s => `<tr><td>${esc(s.lab)}</td><td>${sig(s.rr)}</td><td>${sig(s.ph)}</td><td>${rate(s.y)}</td><td>${esc(s.kind)}</td><td>${srcLink(s.src, s.w)}</td></tr>`).join('')}</tbody></table></div></div>`;
    } else simH = `<div class="ckg"><h5>Measured rates in similar soils</h5><p class="dfoot">No soil in the database has ${crit2}.</p></div>`;
  }
  $('ck-out').innerHTML = out.length || ex.length || simH ? out.join('') + (ex.length ? `<div class="ckg"><h5>Published rates for this class</h5><ul>${ex.join('')}</ul></div>` : '') + simH : '<p class="dfoot">Enter at least one value.</p>';
}

/* ---------- explorer ---------- */
const EX = { tab: 'rates', q: '', f: '', s: '' };
const EXT = {
  rates: { rows: D.rates.rows, cols: ['Factor', 'Condition', 'General', 'Pitting', 'Other', 'n', 'Source'], },
  criteria: { rows: D.criteria.rows },
  findings: { rows: D.findings.rows },
};
function exRows() {
  const R = EXT[EX.tab].rows, q = EX.q.toLowerCase();
  return R.filter(r => (!EX.f || r.Factor === EX.f) && (!EX.s || r.Source === EX.s) && (!q || Object.values(r).join(' ').toLowerCase().includes(q)));
}
function exFill() {
  const R = EXT[EX.tab].rows;
  const fs = [...new Set(R.map(r => r.Factor))], ss = [...new Set(R.map(r => r.Source))].sort();
  $('ex-f').innerHTML = `<option value="">All factors (${fs.length})</option>` + fs.map(f => `<option${f === EX.f ? ' selected' : ''}>${esc(f)}</option>`).join('');
  $('ex-s').innerHTML = `<option value="">All sources (${ss.length})</option>` + ss.map(s => `<option value="${esc(s)}"${s === EX.s ? ' selected' : ''}>${esc(sl(s))}</option>`).join('');
}
const rg3 = (a, b, c) => { const f = x => x == null ? '' : sig(cv(x)); if (a == null && b == null && c == null) return '<span class="mute">–</span>'; return `${b != null ? `<b>${f(b)}</b>` : ''}${a != null || c != null ? ` <small>(${a != null ? f(a) : '?'}–${c != null ? f(c) : '?'})</small>` : ''}`; };
function exRun() {
  const R = exRows();
  $('ex-n').textContent = `${R.length} of ${EXT[EX.tab].rows.length} rows`;
  let h;
  const note = r => r.Notes ? `<div class="nt">${flagged(r.Notes) ? '<span class="flag">check</span> ' : ''}${esc(r.Notes)}</div>` : '';
  if (EX.tab === 'rates') h = `<thead><tr><th>Factor</th><th>Condition</th><th>General, ${ru()}<br><small>avg (min–max)</small></th><th>Pitting, ${ru()}<br><small>avg (min–max)</small></th><th>Other, ${ru()}</th><th>n</th><th>Source</th></tr></thead><tbody>${R.map(r => `<tr><td>${esc(r.Factor)}</td><td>${esc(r.Condition)}${note(r)}</td><td class="nb">${rg3(r['General rate min (mm/yr)'], r['General rate avg (mm/yr)'], r['General rate max (mm/yr)'])}</td><td class="nb">${rg3(r['Pitting rate min (mm/yr)'], r['Pitting rate avg (mm/yr)'], r['Pitting rate max (mm/yr)'])}</td><td class="nb">${r['Other value (mm/yr)'] != null ? sig(cv(r['Other value (mm/yr)'])) : '<span class="mute">–</span>'}</td><td class="nb">${r['Data points (n)'] ?? ''}</td><td>${srcLink(r.Source, r['Where in source'])}${r['Original data'] ? `<div class="nt">Original: ${esc(r['Original data'])}</div>` : ''}</td></tr>`).join('')}</tbody>`;
  else if (EX.tab === 'criteria') h = `<thead><tr><th>Factor</th><th>Range / value</th><th>Classification</th><th>Scheme / standard</th><th>Source</th></tr></thead><tbody>${R.map(r => `<tr><td>${esc(r.Factor)}</td><td>${esc(r['Range / value'])}${note(r)}</td><td><span class="lvc lv${level(r.Classification)}"></span>${esc(r.Classification)}</td><td>${esc(r['Scheme / standard'])}</td><td>${srcLink(r.Source, r['Where in source'])}</td></tr>`).join('')}</tbody>`;
  else h = `<thead><tr><th>Factor</th><th>Finding</th><th>Key numbers</th><th>Source</th></tr></thead><tbody>${R.map(r => `<tr><td>${esc(r.Factor)}</td><td>${esc(r.Finding)}</td><td>${esc(r['Key numbers'] || '')}</td><td>${srcLink(r.Source, r['Where in source'])}</td></tr>`).join('')}</tbody>`;
  $('ex-t').innerHTML = R.length ? h : '<tbody><tr><td>No row matches.</td></tr></tbody>';
}
function csv(cols, rows) { const q = v => v == null ? '' : /[",\n]/.test(String(v)) ? '"' + String(v).replace(/"/g, '""') + '"' : String(v); return [cols.map(q).join(','), ...rows.map(r => r.map(q).join(','))].join('\n'); }
function download(name, text) { const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob(['\ufeff' + text], { type: 'text/csv' })); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500); }

/* ---------- datasets ---------- */
const SETS = [];
for (const [sheet, ts] of Object.entries(D.tables)) for (const t of ts) if (t.rows.length && sheet !== 'Charts') SETS.push({ sheet, t, key: sheet + '|' + t.id });
{ const t = TB('Charts', '4'); if (t) SETS.push({ sheet: 'Charts', t, key: 'Charts|4' }); }
function setRun() {
  const s = SETS.find(x => x.key === $('ds-sel').value) || SETS[0]; const t = s.t;
  const si = colOf(t, /^Source$/), wi = colOf(t, /^Where in source$/);
  const show = t.cols.map((c, i) => i).filter(i => i !== si && i !== wi && t.rows.some(r => r[i] != null));
  const srcs = si >= 0 ? [...new Set(t.rows.map(r => r[si]))] : [];
  $('ds-meta').innerHTML = `<b>${esc(t.title)}</b><span>${t.rows.length} rows · ${esc(s.sheet)} tab, table ${esc(t.id)}${srcs.length ? ' · ' + srcs.map(x => srcLink(x, wi >= 0 ? t.rows.find(r => r[si] === x)[wi] : '')).join(', ') : ''}</span>${t.notes.map(n => `<p class="dfoot">${esc(n)}</p>`).join('')}`;
  $('ds-t').innerHTML = `<thead><tr>${show.map(i => `<th>${esc(t.cols[i])}</th>`).join('')}</tr></thead><tbody>${t.rows.map(r => `<tr>${show.map(i => `<td${typeof r[i] === 'number' || (typeof r[i] === 'string' && r[i].length <= 14) ? ' class="nb"' : ''}>${r[i] == null ? '' : typeof r[i] === 'number' ? sig(r[i]) : esc(r[i])}</td>`).join('')}</tr>`).join('')}</tbody>`;
  $('ds-csv').onclick = () => download(`${s.sheet} ${t.id} - ${t.title}.csv`.replace(/[\\/:*?"<>|]/g, ''), csv(t.cols, t.rows));
}

/* ---------- sources ---------- */
function srcRun() {
  const cnt = {}; const bump = id => { if (id) cnt[id] = (cnt[id] || 0) + 1; };
  D.rates.rows.forEach(r => bump(r.Source)); CR.forEach(r => bump(r.Source)); D.findings.rows.forEach(r => bump(r.Source));
  for (const ts of Object.values(D.tables)) for (const t of ts) { const si = colOf(t, /^Source$/); if (si >= 0) t.rows.forEach(r => bump(r[si])); }
  const S = [...D.sources].sort((a, b) => (b.year || 0) - (a.year || 0));
  $('src-list').innerHTML = `<div class="dbt"><table class="stack"><thead><tr><th>Year</th><th>Source</th><th>Authors / publisher</th><th>Type</th><th>What was extracted</th><th>Data rows</th></tr></thead><tbody>${S.map(s => `<tr><td class="nb">${esc(s.year)}</td><td><a href="${esc(surl(s.id))}">${esc(s.title)}</a>${SURL[s.id] ? ' <small class="mute">(public report, PHMSA)</small>' : ''}</td><td>${esc(s.by)}</td><td>${esc(s.type)}</td><td>${esc(s.extracted)}</td><td class="nb"><button type="button" class="srcf" data-s="${esc(s.id)}" title="Show this source's rows in the data explorer">${cnt[s.id] || 0}</button></td></tr>`).join('')}</tbody></table></div>`;
}

/* ---------- wire up ---------- */
function units(u) { U = u; try { localStorage.setItem('corrlib-units', u); } catch (e) {} document.querySelectorAll('#dbunits button').forEach(b => b.setAttribute('aria-pressed', b.dataset.u === U)); drawCharts(); exRun(); if ($('ck-out').innerHTML) check(); }
function init() {
  $('dbpar').innerHTML = `<button class="chip" data-k="all">All parameters</button>` + P.map(p => `<button class="chip" data-k="${p.k}">${esc(p.n)}</button>`).join('');
  $('dbpar').onclick = e => { const b = e.target.closest('button'); if (!b) return; cur = b.dataset.k; renderView(); };
  $('dbview').addEventListener('click', e => {
    const pl = e.target.closest('.plink'); if (pl) { cur = pl.dataset.k; renderView(); $('dbpar').scrollIntoView({ block: 'nearest', behavior: 'smooth' }); return; }
    const tb = e.target.closest('.tbtn'); if (tb) { const card = tb.closest('.dcard'), box = card.querySelector('.dtab'), p = P.find(x => x.k === cur), c = p.charts[+card.dataset.i]; box.hidden = !box.hidden; tb.setAttribute('aria-expanded', !box.hidden); tb.textContent = box.hidden ? 'Show data as a table' : 'Hide table'; if (!box.hidden) box.innerHTML = chartTable(c, c.o()); }
  });
  document.querySelectorAll('#dbunits button').forEach(b => b.onclick = () => units(b.dataset.u));
  units(U);
  renderView();
  // checker
  try { const s = JSON.parse(localStorage.getItem('corrlib-ck') || 'null'); if (s) { for (const k of ['rho', 'ph', 'eh', 'cl', 'so4']) if (s[k] != null) $('ck-' + k).value = s[k]; if (s.dr) $('ck-dr').value = s.dr; if (s.sf) $('ck-sf').value = s.sf; } } catch (e) {}
  $('ck-form').addEventListener('input', check); $('ck-form').addEventListener('change', check); $('ck-form').addEventListener('submit', e => { e.preventDefault(); check(); });
  $('ck-clear').onclick = () => { $('ck-form').reset(); check(); };
  check();
  // explorer
  document.querySelectorAll('#ex-tabs button').forEach(b => b.onclick = () => { EX.tab = b.dataset.t; EX.f = ''; EX.s = ''; document.querySelectorAll('#ex-tabs button').forEach(x => x.setAttribute('aria-pressed', x === b)); exFill(); exRun(); });
  $('ex-q').oninput = () => { EX.q = $('ex-q').value; exRun(); };
  $('ex-f').onchange = () => { EX.f = $('ex-f').value; exRun(); };
  $('ex-s').onchange = () => { EX.s = $('ex-s').value; exRun(); };
  $('ex-csv').onclick = () => { const R = exRows(); const cols = EXT[EX.tab].rows.length ? Object.keys(EXT[EX.tab].rows[0]) : []; download(`corrosion ${EX.tab}.csv`, csv(cols, R.map(r => cols.map(c => r[c])))); };
  exFill(); exRun();
  // datasets
  const groups = {}; SETS.forEach(s => (groups[s.sheet] = groups[s.sheet] || []).push(s));
  $('ds-sel').innerHTML = Object.entries(groups).map(([g, ss]) => `<optgroup label="${esc(g)}">${ss.map(s => `<option value="${esc(s.key)}">${esc(s.t.id)}. ${esc(s.t.title)} (${s.t.rows.length})</option>`).join('')}</optgroup>`).join('');
  $('ds-sel').value = 'Site datasets|G'; $('ds-sel').onchange = setRun; setRun();
  // sources
  srcRun();
  $('src-list').addEventListener('click', e => { const b = e.target.closest('.srcf'); if (!b) return; EX.s = b.dataset.s; EX.f = ''; EX.q = ''; $('ex-q').value = ''; const tab = ['rates', 'criteria', 'findings'].find(t => EXT[t].rows.some(r => r.Source === EX.s)) || 'findings'; EX.tab = tab; document.querySelectorAll('#ex-tabs button').forEach(x => x.setAttribute('aria-pressed', x.dataset.t === tab)); exFill(); $('ex-s').value = EX.s; exRun(); $('db-explore').scrollIntoView({ behavior: 'smooth' }); });
  $('db-meta').textContent = `Data: ${D.file}, ${D.sources.length} sources, ${D.rates.rows.length} corrosion rates, ${CR.length} criteria, ${D.findings.rows.length} findings and ${SETS.reduce((a, s) => a + s.t.rows.length, 0)} data-table rows. Converted ${D.built}.`;
  const nDb = $('nDb'); if (nDb) nDb.textContent = (D.rates.rows.length + CR.length + D.findings.rows.length + SETS.reduce((a, s) => a + s.t.rows.length, 0)) + ' data rows';
  let lw = 0; new ResizeObserver(() => { const w = $('dbview').clientWidth; if (w !== lw) { lw = w; drawCharts(); } }).observe($('dbview'));
}
init();
})();
