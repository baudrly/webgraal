import { connect } from './transport.js';
import { MapView } from './mapview.js';
import { Fold3D, hueColor } from './fold3d.js';
import { Chart, compact } from './charts.js';

const $ = (id) => document.getElementById(id);
const num = (id) => Number($(id).value);
const bp = (v) => (v >= 1e6 ? `${(v / 1e6).toFixed(v >= 1e8 ? 0 : 2)} Mb` : v >= 1e3 ? `${(v / 1e3).toFixed(v >= 1e5 ? 0 : 1)} kb` : `${Math.round(v)} bp`);
const plural = (n, word) => `${compact(n)} ${word}${n === 1 ? '' : 's'}`;
const AMBER = '#c4832a', MINT = '#2fa98c';   // chart series steps, validated against the panel surface

const state = { link: null, ds: null, layout: null, cum: null, stats: null, report: null, running: false, pending: false, dirty: true, files: [], loop: true };
const tip = $('tip');
const map = new MapView($('mapHost'), $('mapOver'), { onView: () => { state.dirty = true; pump(); }, onHover: hoverMap });
const fold = new Fold3D($('foldHost'));
const charts = {
  score: new Chart($('cScore'), tip, { xName: 'sweeps' }), scaf: new Chart($('cScaf'), tip, { xName: 'sweeps', logY: true }),
  n50: new Chart($('cN50'), tip, { xName: 'sweeps', fmtY: bp }), acc: new Chart($('cAcc'), tip, { xName: 'sweeps', fmtY: (v) => v.toFixed(3) }),
  law: new Chart($('cLaw'), tip, { logX: true, logY: true, fmtX: bp, xName: '' }),
};

// ───────────────────────── engine link ─────────────────────────

function toast(text, bad = false) {
  const t = $('toast');
  t.textContent = text; t.className = bad ? 'bad' : ''; t.hidden = false;
  clearTimeout(toast.timer); toast.timer = setTimeout(() => { t.hidden = true; }, bad ? 9000 : 3500);
}

function chip(stateName, text) { $('chip').dataset.state = stateName; $('chipText').textContent = text; }

function progress(label, frac) {
  const done = !label || frac >= 1, bar = $('progress');
  bar.hidden = $('progressText').hidden = done;
  $('progressText').textContent = label;
  bar.classList.toggle('spin', frac < 0);
  bar.firstElementChild.style.width = frac < 0 ? '' : `${Math.round(frac * 100)}%`;
}

const HOME = { worker: 'Computing in this browser', page: 'Computing in this tab', remote: 'Computing on the server' };

async function useBackend(kind, url) {
  state.link?.close();
  state.ds = state.layout = null; state.running = false;
  enable();
  chip('busy', 'Connecting');
  try {
    state.link = await connect(kind, onMessage, url);
    chip('ok', HOME[state.link.kind]);
    $('paths').hidden = state.link.kind !== 'remote';
    return true;
  } catch (err) {
    chip('off', 'Not connected'); toast(err.message, true);
    return false;
  }
}

const send = (msg) => state.link?.send(msg);

/** Ask the engine for the layout (if changed) and a raster of the current map window. One request in flight at a time. */
function pump() {
  if (!state.ds || state.pending || !(state.dirty || state.running)) return;
  state.pending = true; state.dirty = false;
  send({ type: 'frame', ...map.view, size: map.pixels, force: !state.layout });
}

function onMessage(m) {
  switch (m.type) {
    case 'progress': progress(m.label, m.frac); break;
    case 'dataset': onDataset(m); break;
    case 'layout': onLayout(m); break;
    case 'map': map.setData(m); state.pending = false; setTimeout(pump, state.running ? 120 : 0); break;
    case 'stats': onStats(m); break;
    case 'model': onModel(m); break;
    case 'file': save(m.name, m.parts); break;
    case 'saved': toast(`Saved ${m.name} on the server`); break;
    case 'polished': toast(m.edits ? `Polish made ${m.edits} single-bin corrections.` : 'Nothing to polish: no single-bin deviations from the original contigs.'); break;
    case 'evidence': onEvidence(m.sources); break;
    case 'report': onReport(m); break;
    case 'reconciled': toast(m.cuts ? `Made ${plural(m.cuts, 'cut')} where a map contradicts a scaffold.` : 'No scaffold is contradicted by a map.'); break;
    case 'done':
      if (!m.chains) $('chainNote').textContent = 'Each chain uses one worker and a copy of the data. The highest score wins.';
      state.chains = m.chains;
      if (m.chains) {
        state.pending = false; state.layout = null;
        $('chainNote').textContent = `Kept seed ${m.seed}. Scores by seed: ` + m.chains.map(c => c.seed + ' → ' + compact(c.score)).join(', ');
      }
      toast(m.edits === null ? 'Scaffolding finished.' : `Scaffolding finished. Polish corrected ${plural(m.edits, 'single bin')}${m.cuts ? ` and made ${plural(m.cuts, 'cut')} where a map contradicts a scaffold` : ''}.`); break;
    case 'closed': chip('off', 'Server disconnected'); state.running = false; enable(); break;
    case 'error': state.running = false; progress('', 1); toast(m.message, true); state.pending = false; enable(); break;
    default:
  }
}

function onDataset(m) {
  state.ds = m; state.layout = state.report = null; state.dirty = true;
  progress('', 1);
  const s = m.summary;
  $('summary').textContent = `${s.format === 'synthetic' ? 'Simulated genome' : 'Loaded data'}: ${bp(s.totalBp)} in ${compact(s.contigs)} contigs, ${compact(s.n)} bins of ${bp(s.meanBin)}, ${compact(s.pixels)} non-empty map pixels`
    + (s.merged ? `, ${s.merged} low-coverage bins merged into neighbours` : '') + (s.weak ? `, ${s.weak} contigs without usable signal left as they are` : '') + '.';
  $('rAccBox').hidden = $('cAccBox').hidden = !s.hasTruth;
  $('ribbonNote').textContent = s.hasTruth ? 'Colour is the true chromosome; shade runs along it, so a reversed piece shows as a reversed gradient.' : 'Colour is the original contig; shade runs along it.';
  map.setSize(s.n); fold.setData(m);
  $('schedule').hidden = !s.canRebin;
  $('refineRow').hidden = $('refineBtnRow').hidden = !s.canRebin;
  if (s.canRebin) $('refineKb').value = +(s.meanBin / 2000).toPrecision(2);
  enable();
  pump();
}

function onLayout(m) {
  state.layout = m;
  const cum = state.cum = new Int32Array(m.counts.length + 1);
  for (let i = 0; i < m.counts.length; i++) cum[i + 1] = cum[i] + m.counts[i];
  map.setLayout(m.counts); fold.setLayout(m);
  drawRibbon();
}

function onStats(s) {
  state.stats = s; state.running = s.running;
  $('rSweep').textContent = `${Math.min(s.sweep + (s.running ? 1 : 0), s.sweeps)} / ${s.sweeps}`;
  $('rScaf').textContent = compact(s.scaffolds); $('rN50').textContent = bp(s.n50); $('rLong').textContent = bp(s.longest);
  $('rScore').textContent = compact(s.score); $('rRate').textContent = s.rate ? compact(Math.round(s.rate)) : '–';
  if (s.truth) $('rAcc').textContent = `${(100 * s.truth.f1).toFixed(1)}%`;
  const tr = s.trace, line = (key, color) => [{ pts: tr.map((t) => [t.sweep, t[key]]), kind: 'line', color }];
  charts.score.set(line('score', AMBER)); charts.scaf.set(line('scaffolds', AMBER)); charts.n50.set(line('n50', AMBER));
  if (s.truth) charts.acc.set(line('f1', MINT));
  const max = Math.max(1, ...s.accepted);
  $('moves').replaceChildren(...s.moveTypes.map((name, i) => {
    const row = document.createElement('div'), label = document.createElement('span'), bar = document.createElement('i'), val = document.createElement('b');
    label.textContent = name; bar.style.width = `${100 * s.accepted[i] / max}%`; val.textContent = compact(s.accepted[i]);
    row.append(label, bar, val);
    return row;
  }));
  if (s.final) { state.dirty = true; pump(); if (!s.running) send({ type: 'report' }); }
  enable();
}

function onModel(m) {
  charts.law.set([{ pts: m.raw, kind: 'dots', color: AMBER, name: 'measured' }, { pts: m.curve, kind: 'line', color: MINT, name: 'model' }],
    [{ y: m.v, label: 'unlinked background' }, { x: m.H, label: 'horizon' }]);
}

function enable() {
  const ready = !!state.ds, run = state.running, s = state.stats;
  $('pCircular').disabled = run;
  $('pChains').disabled = run || state.link?.kind !== 'worker';
  $('pPyramid').disabled = $('pRefine').disabled = run || !!s?.sweep;
  $('run').disabled = !ready;
  $('run').textContent = run ? 'Pause' : s && ready && s.sweep > 0 ? (s.sweep >= s.sweeps ? 'Run more sweeps' : 'Resume scaffolding') : 'Start scaffolding';
  $('reset').disabled = $('polish').disabled = !ready || run;
  for (const b of document.querySelectorAll('[data-export]')) b.disabled = !ready || run || (b.dataset.export === 'fasta' && !state.ds.summary.hasFasta);
  $('simulate').disabled = $('load').disabled = $('example').disabled = $('rebin').disabled = $('reconcile').disabled = run || !state.link;
  if (!state.files.length && !$('paths').value.trim()) $('load').disabled = true;
}

// ───────────────────────── views ─────────────────────────

/** Scaffold index holding display bin p. */
function scaffoldAt(p) {
  const cum = state.cum;
  let lo = 0, hi = cum.length - 2;
  while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (cum[mid] <= p) lo = mid; else hi = mid - 1; }
  return lo;
}

function describe(p) {
  const { ds, layout } = state, b = layout.order[p];
  return `scaffold ${scaffoldAt(p) + 1}, ${ds.names[ds.binCtg[b]]}:${bp(ds.binStart[b])}–${bp(ds.binEnd[b])} ${layout.oris[p] > 0 ? '+' : '−'}`;
}

function hoverMap(x, y, e) {
  const n = state.ds?.summary.n;
  if (!state.layout || x < 0 || y < 0 || x >= n || y >= n) { tip.hidden = true; return; }
  tip.textContent = `${describe(Math.floor(y))}\n${describe(Math.floor(x))}`;
  tip.hidden = false; tip.style.left = `${e.clientX + 14}px`; tip.style.top = `${e.clientY + 14}px`;
}

const ROWS = 14;
let ribbonRows = [];

/** The longest scaffolds as bars; every bin is tinted by its group (true chromosome or original contig) and position in it. */
function drawRibbon() {
  const c = $('ribbon'), { ds, layout, cum } = state;
  if (!layout) return;
  const rows = Math.min(ROWS, layout.counts.length), rowH = 16, labelW = 34, dpr = Math.min(devicePixelRatio, 2), w = c.clientWidth, h = rows * rowH + 22;
  if (c.clientHeight !== h) c.style.height = `${h}px`;
  c.width = w * dpr; c.height = h * dpr;
  const g = c.getContext('2d');
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.font = '11px "Instrument Sans", system-ui, sans-serif'; g.textBaseline = 'middle';
  const len = (s) => { let t = 0; for (let p = cum[s]; p < cum[s + 1]; p++) t += ds.binEnd[layout.order[p]] - ds.binStart[layout.order[p]]; return t; };
  const longest = len(0), scale = (w - labelW - 70) / longest;
  ribbonRows = [];
  for (let s = 0; s < rows; s++) {
    const y = s * rowH + 2, bar = rowH - 4;
    let x = labelW, total = 0;
    g.fillStyle = '#a69fcb'; g.textAlign = 'right'; g.fillText(String(s + 1), labelW - 8, y + bar / 2);
    for (let p = cum[s]; p < cum[s + 1]; p++) {
      const b = layout.order[p], wBin = (ds.binEnd[b] - ds.binStart[b]) * scale;
      g.fillStyle = `#${hueColor(ds.group[b], 0.38 + 0.36 * ds.gpos[b]).getHexString()}`;
      g.fillRect(x, y, Math.max(wBin, 0.5), bar);
      x += wBin; total += ds.binEnd[b] - ds.binStart[b];
    }
    g.fillStyle = '#a69fcb'; g.textAlign = 'left'; g.fillText(bp(total) + (layout.circular?.[s] || (!state.running && state.report?.circular.some((c) => c.scaffold === s + 1)) ? '  circular' : ''), x + 8, y + bar / 2);
    ribbonRows.push({ s, y, bar, scale, labelW });
  }
  if (layout.counts.length > rows) {
    let rest = 0;
    for (let s = rows; s < layout.counts.length; s++) rest += len(s);
    g.fillStyle = '#a69fcb'; g.textAlign = 'left'; g.fillText(`and ${compact(layout.counts.length - rows)} shorter scaffolds totalling ${bp(rest)}`, labelW, h - 8);
  }
}

$('ribbon').addEventListener('pointermove', (e) => {
  const row = ribbonRows.find((r) => e.offsetY >= r.y && e.offsetY <= r.y + r.bar);
  tip.hidden = true;
  if (!row) return;
  const { ds, layout, cum } = state;
  for (let p = cum[row.s], x = row.labelW; p < cum[row.s + 1]; p++) {
    x += (ds.binEnd[layout.order[p]] - ds.binStart[layout.order[p]]) * row.scale;
    if (x >= e.offsetX) { tip.textContent = describe(p); tip.hidden = false; tip.style.left = `${e.clientX + 14}px`; tip.style.top = `${e.clientY + 14}px`; break; }
  }
});
$('ribbon').addEventListener('pointerleave', () => { tip.hidden = true; });
new ResizeObserver(drawRibbon).observe($('ribbon'));

(function animate() {
  requestAnimationFrame(animate);
  if (state.loop && !document.hidden) fold.frame(2);
})();

// ───────────────────────── controls ─────────────────────────

const runParams = () => ({ circular: $('pCircular').checked, nCand: num('pCand'), t0: num('pT0'), t1: num('pT1'), refit: $('pRefit').checked, polish: $('pPolish').checked });
const initParams = () => ({ explode: $('pExplode').checked, horizonBins: num('pHorizon'), seed: num('pSeed'), sweeps: num('pSweeps') });

function simulate() {
  state.stats = null;
  send({ type: 'synth', opts: { chromosomes: num('sChr'), binsPerChromosome: num('sBins'), contigBins: num('sCtg'), depth: num('sDepth'), chimeras: num('sChim') / 100, seed: num('pSeed') + 6,
    geneticMap: $('sMap').checked, opticalMap: $('sOptical').checked, transcripts: $('sRna').checked } });
  send({ type: 'init', params: initParams() });
}

function pick(a, b, first) { a.setAttribute('aria-pressed', first); b.setAttribute('aria-pressed', !first); }

$('srcSim').onclick = () => { pick($('srcSim'), $('srcFiles'), true); $('simPane').hidden = false; $('filePane').hidden = true; };
$('srcFiles').onclick = () => { pick($('srcSim'), $('srcFiles'), false); $('simPane').hidden = true; $('filePane').hidden = false; };
$('simulate').onclick = simulate;

function setFiles(list) {
  state.files = [...list];
  $('fileList').replaceChildren(...state.files.map((f) => Object.assign(document.createElement('li'), { textContent: `${f.name}, ${compact(f.size)}B` })));
  enable();
}
$('files').onchange = (e) => setFiles(e.target.files);
$('paths').oninput = enable;
for (const ev of ['dragover', 'dragleave', 'drop']) {
  $('drop').addEventListener(ev, (e) => { e.preventDefault(); $('drop').classList.toggle('over', ev === 'dragover'); if (ev === 'drop') setFiles(e.dataTransfer.files); });
}
$('load').onclick = () => {
  const paths = $('paths').hidden ? [] : $('paths').value.split('\n').map((p) => p.trim()).filter(Boolean);
  state.stats = null;
  send({
    type: 'load', files: [...state.files.map((f) => ({ name: f.name, ref: f })), ...paths.map((p) => ({ name: p.split(/[\\/]/).pop(), ref: { path: p } }))],
    opts: { binBp: num('binKb') * 1000, fragsPerBin: num('binFrags'), covZ: num('covZ') },
  });
  send({ type: 'init', params: initParams() });
  progress('Reading files', -1);
};

$('run').onclick = () => {
  if (state.running) {
    $('chainNote').textContent = 'Pausing the displayed chain and stopping any other workers.';
    send({ type: 'pause' }); return;
  }
  const s = state.stats, sweeps = s && s.sweep < s.sweeps && s.sweep >= num('pSweeps') ? s.sweeps
    : s && s.sweep >= num('pSweeps') ? s.sweep + num('pSweeps') : num('pSweeps');
  const count = (id) => Math.min(+$(id).max, Math.max(1, Math.floor(num(id)) || 1));
  const chains = state.link.kind === 'worker' ? count('pChains') : 1;
  $('chainNote').textContent = chains > 1 ? `Running ${chains} chains. Showing the first until all finish.` : 'One chain is running.';
  send({ type: 'run', chains, pyramid: count('pPyramid'), refine: count('pRefine'), params: { ...runParams(), sweeps } });
  state.running = true; enable(); pump();
};
$('reset').onclick = () => { state.stats = null; send({ type: 'init', params: initParams() }); };
$('polish').onclick = () => send({ type: 'polish' });
for (const id of ['pCand', 'pT0', 'pT1', 'pRefit', 'pPolish']) $(id).addEventListener('change', () => send({ type: 'params', params: runParams() }));
for (const b of document.querySelectorAll('[data-export]')) b.onclick = () => send({ type: 'export', what: b.dataset.export });
$('session').onchange = async (e) => {
  try { send({ type: 'restore', session: JSON.parse(await e.target.files[0].text()) }); } catch { toast('That file is not a saved session.', true); }
  e.target.value = '';
};

$('mFlat').onclick = () => { pick($('mFlat'), $('mRelief'), true); map.setMode('flat'); $('mapNote').textContent = 'Bins in current scaffold order, longest scaffold first. Scroll to zoom, drag to pan.'; };
$('mRelief').onclick = () => { pick($('mFlat'), $('mRelief'), false); map.setMode('relief'); $('mapNote').textContent = 'The same map as terrain: height is contact frequency. Drag to orbit, scroll to move closer.'; };
$('mReset').onclick = () => { if (map.mode === 'flat') map.reset(); else { map.persp.position.set(0.75, 0.85, 1.05); map.orbit.target.set(0, 0, 0); map.draw(); } };

$('beLocal').onclick = async () => { pick($('beLocal'), $('beRemote'), true); $('remotePane').hidden = true; if (state.link?.kind === 'remote' && await useBackend('worker')) simulate(); };
$('beRemote').onclick = () => { pick($('beLocal'), $('beRemote'), false); $('remotePane').hidden = false; };
$('connect').onclick = async () => { if (await useBackend('remote', $('wsUrl').value.trim())) simulate(); };
if (location.protocol.startsWith('http') && !/claude/.test(location.hostname)) $('wsUrl').value = `${location.protocol === 'https:' ? 'wss' : 'ws'}://${location.host}`;

// ───────────────────────── other evidence, joins, examples ─────────────────────────

const el = (tag, props = {}, ...kids) => { const node = Object.assign(document.createElement(tag), props); node.append(...kids); return node; };

function onEvidence(sources) {
  $('evList').replaceChildren(...sources.map((src) => {
    const st = src.stats, detail = !st ? 'waiting for contact data' : src.builtin ? `${compact(st.records)} links between neighbouring bins` : `${compact(st.used)} of ${compact(st.records)} records used`
      + (st.placed !== undefined ? `, ${compact(st.placed)} bins on ${compact(st.groups)} maps` : '') + (src.satisfied === null ? '' : `, ${(100 * src.satisfied).toFixed(0)}% satisfied`);
    const on = el('input', { type: 'checkbox', checked: src.enabled, title: 'Use this evidence' }), strength = el('input', { type: 'number', min: 0, step: 'any', value: src.strength, title: 'Strength' });
    on.setAttribute('aria-label', `Use ${src.name}`); strength.setAttribute('aria-label', `Strength of ${src.name}`);
    on.onchange = () => send({ type: 'evidence_set', id: src.id, enabled: on.checked });
    strength.onchange = () => send({ type: 'evidence_set', id: src.id, strength: Number(strength.value) });
    const remove = src.builtin ? el('span') : el('button', { textContent: '×', title: 'Remove', onclick: () => send({ type: 'evidence_remove', id: src.id }) });
    return el('li', {}, on, el('div', {}, el('b', { textContent: src.name }), el('small', { textContent: detail })), strength, remove);
  }));
}

const addEvidence = (files) => { if (files.length) send({ type: 'evidence_add', files: [...files].map((f) => ({ name: f.name, ref: f, kind: $('evKind').value || undefined })) }); };
$('evFiles').onchange = (e) => { addEvidence(e.target.files); e.target.value = ''; };
for (const ev of ['dragover', 'dragleave', 'drop']) {
  $('evDrop').addEventListener(ev, (e) => { e.preventDefault(); $('evDrop').classList.toggle('over', ev === 'dragover'); if (ev === 'drop') addEvidence(e.dataTransfer.files); });
}

const SHOWN = 80;

function onReport(r) {
  state.report = r;
  const circ = r.circular.length ? ` ${r.circular.map((c) => `Scaffold ${c.scaffold}`).join(', ')} ${r.circular.length > 1 ? 'close' : 'closes'} into a circle.` : '';
  $('joinsNote').textContent = `${plural(r.joins, 'join')} between input contigs and ${plural(r.breaks, 'break')} inside them. Weakest Hi-C support first`
    + (r.joins > SHOWN ? `, first ${SHOWN} shown; the joins table export has all.` : '.') + (r.conflicts ? ` A map contradicts the scaffolds in ${plural(r.conflicts, 'place')}.` : '') + circ;
  $('reconcile').hidden = !r.conflicts;
  const th = (text, numeric) => el('th', { textContent: text, className: numeric ? 'num' : '' });
  $('joins').tHead.replaceChildren(el('tr', {}, th('Scaffold'), th('Between'), th('and'), th('Hi-C support', true), ...r.sources.map((src) => th(src.name)), th('')));
  $('joins').tBodies[0].replaceChildren(...r.rows.filter((row) => row.type === 'join').slice(0, SHOWN).concat(r.rows.filter((row) => row.type === 'break').slice(0, SHOWN)).map((row) => {
    const join = row.type === 'join', td = (text, cls = '') => el('td', { textContent: text, className: cls });
    const view = el('button', { textContent: 'View', onclick: () => { const w = Math.max(40, Math.min(state.ds.summary.n, 240)); map.setView(row.at - w / 2, row.at + w / 2, row.at - w / 2, row.at + w / 2); $('mapHost').scrollIntoView({ block: 'nearest' }); } });
    const cut = join ? el('button', { textContent: 'Cut', disabled: state.running, onclick: () => send({ type: 'cut', bin: row.bin }) }) : '';
    return el('tr', {}, td(join ? String(row.scaffold) : 'contig break'), td(row.left), td(row.right), td(join ? compact(row.hic) : '', `num ${row.hic < 0 ? 'weak' : ''}`),
      ...r.sources.map((src, i) => td(join ? [row.links[i] ? `${+row.links[i].toFixed(1)} links` : '', row.maps[i]].filter(Boolean).join(', ') : '', row.maps[i] === 'conflict' ? 'weak' : row.maps[i] === 'agree' ? 'ok' : '')), el('td', {}, view, cut));
  }));
  drawRibbon();
}
$('reconcile').onclick = () => send({ type: 'reconcile' });
$('rebin').onclick = () => { progress('Re-binning', -1); send({ type: 'rebin', opts: { binBp: num('refineKb') * 1000, fragsPerBin: 0 } }); };

/** Load a dataset from web addresses: contact files, then evidence files. */
function loadRemote(data, evidence, opts) {
  const ref = (u) => ({ name: decodeURIComponent(new URL(u, location.href).pathname.split('/').pop()), ref: { url: new URL(u, location.href).href } });
  state.stats = null;
  pick($('srcSim'), $('srcFiles'), false); $('simPane').hidden = true; $('filePane').hidden = false;
  state.files = []; $('fileList').replaceChildren(...data.map((u) => el('li', { textContent: ref(u).name })));
  progress('Fetching files', -1);
  send({ type: 'load', files: data.map(ref), opts });
  if (evidence.length) send({ type: 'evidence_add', files: evidence.map((e) => ({ ...ref(e.name ?? e), kind: e.kind })) });
  send({ type: 'init', params: initParams() });
}

// the example folder ships with the hosted site; a page opened straight from disk has none
let example = null;
if (location.protocol.startsWith('http')) fetch('example/manifest.json').then((r) => (r.ok ? r.json() : null)).then((m) => { example = m; $('example').hidden = !m; }).catch(() => {});
$('example').onclick = () => loadRemote(example.data.map((f) => `example/${f}`), example.evidence.map((e) => ({ ...e, name: `example/${e.name}` })), example.opts);

document.addEventListener('keydown', (e) => { if (e.code === 'Space' && !/INPUT|TEXTAREA|SELECT|BUTTON/.test(e.target.tagName) && !$('run').disabled) { e.preventDefault(); $('run').click(); } });

// ───────────────────────── saving ─────────────────────────

const SAVABLE = /\.(txt|json|csv|md)$/;
let downloads = null;
window.claude?.use?.('downloads').then((d) => { downloads = d; });

/** Hand a generated file to the viewer: through the host's download capability inside claude.ai, a plain download elsewhere. */
async function save(name, parts) {
  const blob = new Blob(parts, { type: 'text/plain' });
  progress('', 1);
  if (downloads) {
    try { await downloads.save({ filename: SAVABLE.test(name) ? name : `${name}.txt`, data: blob }); toast(`Saved ${name}`); }
    catch (err) { if (err.code !== 'declined') toast(`Could not save ${name}: ${err.message}`, true); }
    return;
  }
  const a = Object.assign(document.createElement('a'), { href: URL.createObjectURL(blob), download: name });
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 10000);
}

// console handle for scripting and tests
window.instagraal = { state, map, fold, send };

// ?data=url,url&evidence=url,url&binKb=100 opens files by address (they must allow cross-origin reads); otherwise start with a simulation
const query = new URLSearchParams(location.search), list = (key) => (query.get(key) ?? '').split(',').filter(Boolean);
useBackend('worker').then((ok) => {
  if (!ok) return;
  if (list('data').length) loadRemote(list('data'), list('evidence'), { binBp: Number(query.get('binKb') ?? num('binKb')) * 1000, fragsPerBin: Number(query.get('binFrags') ?? 0), covZ: num('covZ') });
  else simulate();
});
