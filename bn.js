/* Simple external corrosion Bayesian network: exact inference by enumeration. Reads window.BN (data/bn-model.js, built by tools/build_bn.py). */
(() => {
const M = window.BN; if (!M || !document.getElementById('bn-net')) return;
const $ = id => document.getElementById(id);
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const N = M.nodes, ID = Object.fromEntries(N.map((n, i) => [n.id, i]));
const pct = p => p >= 0.995 ? '100%' : p < 0.005 ? (p > 0 ? '<1%' : '0%') : (p * 100).toFixed(0) + '%';
let ev = {};
try { ev = JSON.parse(localStorage.getItem('corrlib-bn') || '{}'); } catch (e) {}

/* CPT lookup: row index from parent states, row-major in the order of node.parents */
const sizes = N.map(n => n.states.length);
function rowIndex(n, st) { let k = 0; for (const p of n.parents) k = k * sizes[ID[p]] + st[ID[p]]; return k; }

/* exact posterior of every node given evidence, by enumerating the joint (41,472 cells) */
const order = N.map((n, i) => i);
function infer() {
  const post = N.map(n => new Float64Array(n.states.length)); let Z = 0;
  const st = new Array(N.length).fill(0);
  (function rec(d, w) {
    if (d === N.length) { Z += w; for (let i = 0; i < N.length; i++) post[i][st[i]] += w; return; }
    const i = order[d], n = N[i], row = n.cpt[rowIndex(n, st)].v, e = ev[n.id];
    for (let s = 0; s < row.length; s++) { if (e != null && e !== s) continue; const p = row[s]; if (!p) continue; st[i] = s; rec(d + 1, w * p); }
  })(0, 1);
  return { post: post.map(a => Array.from(a, x => Z ? x / Z : 0)), Z };
}

/* ---------- network view ---------- */
const COL = { input: 0, mid: 1, output: 2 };
function nodeHTML(n, p) {
  const e = ev[n.id];
  return `<div class="bnn bn-${n.kind}${e != null ? ' has-ev' : ''}" id="bnn-${n.id}" data-n="${n.id}">
   <div class="bnh"><b>${esc(n.n)}</b>${e != null ? '<button type="button" class="bnx" data-clear="' + n.id + '" aria-label="Clear ' + esc(n.n) + '">Clear</button>' : ''}</div>
   ${n.states.map((s, k) => `<button type="button" class="bns${e === k ? ' on' : ''}" data-n="${n.id}" data-s="${k}" aria-pressed="${e === k}"><span class="bnl">${esc(s)}</span><span class="bnb"><i style="width:${(p[k] * 100).toFixed(1)}%"></i></span><span class="bnp">${pct(p[k])}</span></button>`).join('')}
  </div>`;
}
function draw() {
  try { localStorage.setItem('corrlib-bn', JSON.stringify(ev)); } catch (e) {}
  const { post, Z } = infer();
  const cols = [[], [], []];
  N.forEach((n, i) => cols[COL[n.kind]].push(nodeHTML(n, post[i])));
  $('bn-net').innerHTML = `<svg class="bnarrows" aria-hidden="true"></svg>${cols.map((c, i) => `<div class="bncol c${i}">${c.join('')}</div>`).join('')}`;
  arrows();
  const r = post[ID.rate], rep = M.rep, er = r.reduce((a, p, k) => a + p * rep[k], 0);
  const best = r.indexOf(Math.max(...r));
  const nev = Object.keys(ev).length;
  $('bn-out').innerHTML = !Z ? '<p class="dfoot">These settings are impossible together in the model. Clear one.</p>' :
    `<div class="tile"><span>P(pitting rate ≥ 0.4 mm/y)</span><b>${pct(r[3])}</b><small>0.4 mm/y = NACE SP0502 default pitting rate</small></div>
     <div class="tile"><span>Most likely rate band</span><b>${esc(M.nodes[ID.rate].states[best])}</b><small>${pct(r[best])} probability</small></div>
     <div class="tile"><span>Expected pitting rate</span><b>${er.toFixed(2)} mm/y</b><small>${(er / 0.0254).toFixed(1)} mpy · from band mid-points</small></div>
     <div class="tile"><span>Evidence set</span><b>${nev}</b><small>${nev ? Object.keys(ev).map(k => esc(N[ID[k]].n.split(' (')[0]) + ': ' + esc(N[ID[k]].states[ev[k]])).join(' · ') : 'none: showing the priors'}</small></div>`;
}
function arrows() {
  const box = $('bn-net'), svg = box.querySelector('.bnarrows'), B = box.getBoundingClientRect();
  if (getComputedStyle(box.querySelector('.bncol.c1')).display === 'none') { svg.innerHTML = ''; return; }
  svg.setAttribute('width', B.width); svg.setAttribute('height', B.height);
  let g = '<defs><marker id="bnah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0L10,5L0,10z" style="fill:var(--mute)"/></marker></defs>';
  const stacked = B.width < 760;
  for (const n of N) for (const p of n.parents) {
    const a = $('bnn-' + p).getBoundingClientRect(), b = $('bnn-' + n.id).getBoundingClientRect();
    let x1, y1, x2, y2, d;
    if (stacked) { x1 = a.left + a.width / 2 - B.left; y1 = a.bottom - B.top; x2 = b.left + b.width / 2 - B.left; y2 = b.top - B.top - 2; d = `M${x1},${y1} C${x1},${(y1 + y2) / 2} ${x2},${(y1 + y2) / 2} ${x2},${y2}`; }
    else { x1 = a.right - B.left; y1 = a.top + a.height / 2 - B.top; x2 = b.left - B.left - 2; y2 = b.top + Math.min(b.height / 2, 40 + 14 * n.parents.indexOf(p)) - B.top; const mx = (x1 + x2) / 2; d = `M${x1},${y1} C${mx},${y1} ${mx},${y2} ${x2},${y2}`; }
    g += `<path d="${d}" fill="none" style="stroke:var(--mute);stroke-width:1.5" marker-end="url(#bnah)"/>`;
  }
  svg.innerHTML = g;
}
$('bn-net').addEventListener('click', e => {
  const c = e.target.closest('[data-clear]'); if (c) { delete ev[c.dataset.clear]; draw(); return; }
  const b = e.target.closest('.bns'); if (!b) return;
  const k = b.dataset.n, s = +b.dataset.s;
  if (ev[k] === s) delete ev[k]; else ev[k] = s;
  draw();
});
$('bn-reset').onclick = () => { ev = {}; draw(); };
let lw = 0; new ResizeObserver(() => { const w = $('bn-net').clientWidth; if (w !== lw) { lw = w; arrows(); } }).observe($('bn-net'));

/* ---------- CPT tables ---------- */
function combos(n) { const out = [[]]; for (const p of n.parents) { const k = sizes[ID[p]], nx = []; for (const c of out) for (let s = 0; s < k; s++) nx.push([...c, s]); out.splice(0, out.length, ...nx); } return out; }
function cptHTML(n) {
  const pn = n.parents.map(p => N[ID[p]]);
  const head = `<tr>${pn.map(p => `<th>${esc(p.n)}</th>`).join('')}${n.states.map(s => `<th class="nb">${esc(s)}</th>`).join('')}</tr>`;
  const body = combos(n).map(c => { const v = n.cpt[rowIndex(n, Object.fromEntries(n.parents.map((p, i) => [ID[p], c[i]])))].v; return `<tr>${c.map((s, i) => `<td>${esc(pn[i].states[s])}</td>`).join('')}${v.map(x => `<td class="nb"><span class="cpb" style="--w:${(x * 100).toFixed(1)}%"></span>${x.toFixed(3)}</td>`).join('')}</tr>`; }).join('');
  return `<details class="cpt"${n.kind === 'output' ? '' : ''}><summary><b>${esc(n.n)}</b> <span class="mute">${n.parents.length ? 'P(' + esc(n.n.split(' (')[0]) + ' | ' + pn.map(p => esc(p.n.split(' (')[0])).join(', ') + ') · ' + combos(n).length + ' rows' : 'prior · input node'}</span></summary><p class="dfoot">${esc(n.note)}</p><div class="scroll"><table>${'<thead>' + head + '</thead>'}<tbody>${body}</tbody></table></div></details>`;
}
$('bn-cpts').innerHTML = N.map(cptHTML).join('');
const ck = M.checks;
$('bn-check').textContent = `Check against the data: with no evidence the network's median pitting rate is ${ck.median} mm/y (NBS burial sites: ${ck.target_median} mm/y) and P(≥ 0.4 mm/y) = ${pct(ck.p_ge_04)}. NACE SP0502 sets 0.4 mm/y as the upper 80% confidence level of bare-steel pitting rates, which would mean about 20%.`;
$('bn-csv').onclick = () => {
  const lines = ['node,parent states,' + 'state,probability'];
  for (const n of N) for (const c of combos(n)) { const v = n.cpt[rowIndex(n, Object.fromEntries(n.parents.map((p, i) => [ID[p], c[i]])))].v; const ps = n.parents.map((p, i) => N[ID[p]].n + '=' + N[ID[p]].states[c[i]]).join('; '); n.states.forEach((s, k) => lines.push([n.n, ps || '(prior)', s, v[k]].map(x => /[",]/.test(String(x)) ? '"' + String(x).replace(/"/g, '""') + '"' : x).join(','))); }
  const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob(['﻿' + lines.join('\n')], { type: 'text/csv' })); a.download = 'external-corrosion-bn-cpts.csv'; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
};
draw();
})();

/* ---------- validation against published results (window.BNV, built by tools/validate_bn.py) ---------- */
(() => {
const V = window.BNV; if (!V || !document.getElementById('bnv-tiles')) return;
const $ = id => document.getElementById(id);
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const f = v => v == null ? '–' : v >= 1 ? (+v.toPrecision(3)).toString() : (+v.toPrecision(2)).toString();
const fr = a => a[0] === a[1] ? f(a[0]) : f(a[0]) + '–' + f(a[1]);
const n = V.nbs, ps = V.published_summary;
const SRC = Object.fromEntries((window.CDB?.sources || []).map(s => [s.id, s]));
const sname = id => { const s = SRC[id]; return s ? `${s.by.split(/[;,]/)[0]} ${s.year}` : id; };

$('bnv-tiles').innerHTML = `
 <div class="tile"><span>NBS sites ranked correctly</span><b>ρ = ${n.spearman.toFixed(2)}</b><small>Spearman rank correlation, ${n.n} sites, p = ${n.p.toFixed(3)}</small></div>
 <div class="tile"><span>NBS sites within ×2</span><b>${n.within2} / ${n.n}</b><small>all ${n.in80} inside the 10–90% range</small></div>
 <div class="tile"><span>Rate band called right</span><b>${n.band_acc} / ${n.n}</b><small>vs ${n.band_acc_prior} / ${n.n} with no inputs · skill ${(n.skill * 100).toFixed(0)}%</small></div>
 <div class="tile"><span>Published pitting rates matched</span><b>${ps.pit_match} / ${ps.pit_n}</b><small>within ×1.5 · ${ps.pit_in80} / ${ps.pit_n} inside the 10–90% range</small></div>`;

/* scatter: predicted median vs measured, log-log */
const SOILS = ['Sand / gravel', 'Loam / silt', 'Clay / clay loam', 'High-plasticity clay / organic'], SC = ['--c1', '--c2', '--c3', '--c4'];
$('bnv-leg').innerHTML = SOILS.map((s, i) => `<span><svg width="12" height="12"><circle cx="6" cy="6" r="5" style="fill:var(${SC[i]})"/></svg>${esc(s)}</span>`).join('');
$('bnv-sc-cap').textContent = `${n.n} sites, 10-year burial of wrought pipe (Denison & Hobbs 1934). Log scales.`;
function scat() {
  const box = $('bnv-sc'), svg = box.querySelector('svg'), W = box.clientWidth; if (!W) return;
  const H = 340, m = { l: 52, r: 14, t: 24, b: 44 }, d = [0.03, 1];
  const L = v => Math.log10(v), X = v => m.l + (L(v) - L(d[0])) / (L(d[1]) - L(d[0])) * (W - m.l - m.r), Y = v => H - m.b - (L(v) - L(d[0])) / (L(d[1]) - L(d[0])) * (H - m.t - m.b);
  const T = [0.03, 0.05, 0.1, 0.2, 0.5, 1];
  let g = '';
  for (const v of T) g += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(v)}" y2="${Y(v)}" class="grid"/><text x="${m.l - 6}" y="${Y(v) + 4}" text-anchor="end">${v}</text><line x1="${X(v)}" x2="${X(v)}" y1="${m.t}" y2="${H - m.b}" class="grid v"/><text x="${X(v)}" y="${H - m.b + 16}" text-anchor="middle">${v}</text>`;
  g += `<polygon points="${X(d[0])},${Y(d[0] * 2)} ${X(d[1] / 2)},${Y(d[1])} ${X(d[1])},${Y(d[1])} ${X(d[1])},${Y(d[1] / 2)} ${X(d[0] * 2)},${Y(d[0])} ${X(d[0])},${Y(d[0])}" style="fill:var(--panel);opacity:.8"/>`;
  g += `<line x1="${X(d[0])}" y1="${Y(d[0])}" x2="${X(d[1])}" y2="${Y(d[1])}" style="stroke:var(--mute);stroke-width:1.5;stroke-dasharray:5 4"/>`;
  g += `<line x1="${m.l}" x2="${W - m.r}" y1="${H - m.b}" y2="${H - m.b}" class="axis"/>`;
  g += `<text x="${(m.l + W - m.r) / 2}" y="${H - 6}" text-anchor="middle" class="al">Network median pitting rate (mm/y)</text><text x="${m.l - 44}" y="14" class="al">Measured pitting rate (mm/y)</text>`;
  for (const s of n.sites) {
    const k = SOILS.indexOf(s.soil), y = Y(s.obs);
    g += `<line x1="${X(Math.max(s.p10, d[0]))}" x2="${X(Math.min(s.p90, d[1]))}" y1="${y}" y2="${y}" style="stroke:var(${SC[k]});stroke-width:1.5;opacity:.35"/>`;
  }
  for (const s of n.sites) {
    const k = SOILS.indexOf(s.soil);
    const t = `<b>${esc(s.name)}</b>, ${esc(s.loc)}<br>${esc(s.soil)} · ${s.rho.toLocaleString('en-US')} ohm-cm · pH ${s.ph}<br>Measured: ${f(s.obs)} mm/y<br>Network: ${f(s.med)} mm/y (10–90%: ${f(s.p10)}–${f(s.p90)})`;
    g += `<g class="bnv-pt" data-tip="${esc(t)}"><circle cx="${X(s.med)}" cy="${Y(s.obs)}" r="10" style="fill:transparent"/><circle cx="${X(s.med)}" cy="${Y(s.obs)}" r="5" style="fill:var(${SC[k]});stroke:var(--bg);stroke-width:2"/></g>`;
  }
  svg.setAttribute('viewBox', `0 0 ${W} ${H}`); svg.style.height = H + 'px'; svg.innerHTML = g;
}
let lw = 0; new ResizeObserver(() => { const w = $('bnv-sc').clientWidth; if (w !== lw) { lw = w; scat(); } }).observe($('bnv-sc'));

/* published pitting rates vs network range */
const pit = V.published.filter(p => p.kind === 'pit');
const d2 = [0.02, 1.2], P = v => Math.max(0, Math.min(100, (Math.log10(v) - Math.log10(d2[0])) / (Math.log10(d2[1]) - Math.log10(d2[0])) * 100));
const tk = [0.03, 0.1, 0.3, 1];
const STAT = { median: 'median', mean: 'mean', p80: '80th percentile' };
const VERD = { match: '✓ match', 'model high': '▲ network higher', 'model low': '▼ network lower', 'model higher, as expected': '✓ network higher, as expected', 'overlaps the model': '≈ overlaps' };
let h = '';
for (const p of pit) {
  const t = `<b>${esc(p.label)}</b><br>${esc(p.measure)}: ${fr(p.pub)} mm/y<br>Network ${STAT[p.stat]}: ${f(p.pred)} mm/y (10–90%: ${f(p.p10)}–${f(p.p90)})<br>Inputs set: ${esc(p.ev)}${p.note ? '<br><i>' + esc(p.note) + '</i>' : ''}`;
  const pub = p.pub[0] === p.pub[1] ? `<span class="dm" style="left:${P(p.pub[0])}%"></span>` : `<b class="dmr" style="left:${P(p.pub[0])}%;width:${P(p.pub[1]) - P(p.pub[0])}%"></b><span class="dm" style="left:${P(Math.sqrt(p.pub[0] * p.pub[1]))}%"></span>`;
  h += `<div class="rl">${esc(p.label)}<small>${esc(VERD[p.verdict])} · network ${STAT[p.stat]}</small></div><div class="rt" data-tip="${esc(t)}">${tk.map(v => `<i style="left:${P(v)}%"></i>`).join('')}<b class="rg solo" style="left:${P(p.p10)}%;width:${P(p.p90) - P(p.p10)}%"></b><span class="mk2" style="left:${P(p.pred)}%"></span>${pub}</div>`;
}
h += `<div></div><div class="rax">${tk.map(v => `<span style="left:${P(v)}%">${v}</span>`).join('')}</div><div></div><div class="ral">Pitting rate (mm/y), log scale</div>`;
$('bnv-rows').innerHTML = `<div class="rc vr">${h}</div><div class="dleg" style="margin-top:6px"><span><b style="display:inline-block;width:22px;height:10px;background:var(--c1);opacity:.35;border-radius:2px"></b>Network 10–90%</span><span><b style="display:inline-block;width:2px;height:14px;background:var(--ink)"></b>Network value</span><span><b style="display:inline-block;width:9px;height:9px;transform:rotate(45deg);background:var(--c2)"></b>Published</span></div>`;

/* full table */
$('bnv-tab-sum').textContent = `${V.published.length} results · ${ps.pit_n} pitting, ${ps.gen_n} general`;
$('bnv-table').innerHTML = `<thead><tr><th>Published result</th><th>Source</th><th>Measure</th><th>Inputs set in the network</th><th class="nb">Published (mm/y)</th><th class="nb">Network (mm/y)</th><th class="nb">Network 10–90%</th><th>Result</th></tr></thead><tbody>${
  V.published.map(p => `<tr><td>${esc(p.label)}${p.note ? `<br><small class="mute">${esc(p.note)}</small>` : ''}</td><td>${esc(sname(p.src))}</td><td>${esc(p.measure)}${p.kind === 'gen' ? ' <small class="mute">(general)</small>' : ''}</td><td>${esc(p.ev)}</td><td class="nb">${fr(p.pub)}</td><td class="nb">${f(p.pred)} <small class="mute">${STAT[p.stat]}</small></td><td class="nb">${f(p.p10)}–${f(p.p90)}</td><td class="vd">${esc(VERD[p.verdict])}</td></tr>`).join('')}</tbody>`;

/* conditional checks */
const er = V.epri_rho, es = V.epri_soil, mc = V.mic;
$('bnv-cond').innerHTML = `
 <p class="dfoot"><b>By resistivity</b> (${esc(er.src)}): published average pitting rate vs network median with only resistivity set. Lowest band ÷ highest band: published ×${er.ratio_pub}, network ×${er.ratio_bn}.</p>
 <div class="scroll dtab"><table><thead><tr><th>Resistivity</th><th class="nb">Published avg</th><th class="nb">Published range</th><th class="nb">Network median</th><th class="nb">Network mean</th></tr></thead><tbody>${er.rows.map(r => `<tr><td>${esc(r.cond)}</td><td class="nb">${f(r.pub_avg)}</td><td class="nb">${f(r.pub_min)}–${f(r.pub_max)}</td><td class="nb">${f(r.bn_med)}</td><td class="nb">${f(r.bn_mean)}</td></tr>`).join('')}</tbody></table></div>
 <p class="dfoot"><b>By soil type</b> (${esc(es.src)}): published 80% upper-confidence rate vs network 80th percentile with only soil type set. Rank correlation ρ = ${es.spearman}. The network's soil classes are coarser: silt loam, sandy loam and loam all map to "Loam / silt".</p>
 <div class="scroll dtab"><table><thead><tr><th>Published soil type</th><th>Network state</th><th class="nb">Published 80%</th><th class="nb">Network 80%</th><th class="nb">Network median</th></tr></thead><tbody>${es.rows.map(r => `<tr><td>${esc(r.cond)}</td><td>${esc(r.node)}</td><td class="nb">${f(r.pub_80)}</td><td class="nb">${f(r.bn_80)}</td><td class="nb">${f(r.bn_med)}</td></tr>`).join('')}</tbody></table></div>
 <p class="dfoot"><b>Bacteria</b> (${esc(mc.src)}): ${mc.pub_n} lab tests give rate ratios with ÷ without bacteria of ${mc.pub.join(', ')} (median ×${mc.pub_median}). The network gives ×${mc.bn_ratio_avg} for bacteria present vs absent in an average soil and ×${mc.bn_ratio_worst} in organic soil with high sulfate. The lab tests ran under disbonded coating or in anaerobic cells, a worst case for MIC, so a smaller field ratio is intended.</p>
 <p class="dfoot"><b>LPR dig sites</b> (general rates on clean steel in soil samples, so only the ranking is tested): ${esc(V.dnv.src)}, ${V.dnv.n} samples, ρ = ${V.dnv.spearman} (p = ${V.dnv.p}); ${esc(V.gti.src)}, ${V.gti.n} digs, ρ = ${V.gti.spearman} (p = ${V.gti.p}). Median measured LPR rate ${f(V.dnv.obs_median)} and ${f(V.gti.obs_median)} mm/y vs network pitting median ${f(V.dnv.bn_median)} and ${f(V.gti.bn_median)} mm/y.</p>`;

/* findings */
$('bnv-find').innerHTML = `<div class="dcard" style="margin-top:14px"><b style="font-size:16px">What the validation shows</b><ul style="margin:4px 0 0;padding-left:20px;font-size:14px;line-height:1.55">
 <li><b>Overall level is right.</b> With no inputs the network reproduces the NBS average pitting rate (${f(V.published[0].pred)} vs ${f(V.published[0].pub[0])} mm/y), the 348 bare-steel coupon sets (mean ${f(V.published[1].pred)} vs ${f(V.published[1].pub[0])}) and the NACE SP0502 default (80th percentile ${f(V.published[2].pred)} vs 0.4). The base rate was calibrated on the NBS median, so this is a consistency check, not an independent test.</li>
 <li><b>It ranks soils moderately well.</b> On the 35 NBS sites the rank correlation is ${n.spearman} (p = ${n.p}), better than resistivity alone (${n.single.rho}) or pH alone (${n.single.ph}); ${n.within2} of ${n.n} sites fall within a factor of 2.</li>
 <li><b>Its ranges are too wide.</b> All ${n.in80} of ${n.n} NBS sites fall inside the 10–90% range, where about 28 would be expected, and no NBS site reached 0.4 mm/y (highest ${f(n.obs_max)}) although the network gives each site about ${Math.round(n.p_ge04_mean * 100)}% on average. The spread (σ = 0.6) is conservative for site averages; it suits single deepest pits better.</li>
 <li><b>MIC cases fit.</b> Field and literature MIC pitting rates (Beijing burial, SRB in anoxic ground) fall in the network's range once bacteria are set. Iron bacteria in sand (Kajiyama, 0.32–0.78 mm/y) are under-predicted, because the network treats sand as low-MIC.</li>
 <li><b>Coated pipe with CP sits below it,</b> as it should: the DNV dig-site pits (0.04–0.08 mm/y) are 2–5× under the bare-steel network, and the ASME B31.8S defaults for higher-resistivity soil are lower than the network's 80th percentile.</li>
 <li><b>It cannot rank short lab LPR tests.</b> GTI dig-site LPR rates show no rank agreement (ρ = ${V.gti.spearman}) and DNV only weak (ρ = ${V.dnv.spearman}). LPR on soil samples measures short-term general corrosion, mostly set by moisture, which the network does not include.</li></ul></div>`;
})();
