import { loadHic } from './hic.js';
import { expandRepeats } from './repeats.js';
import { loadAlignments, alignmentEvidence } from './alignments.js';
import { Rng } from './rng.js';
import { loadGraal, loadPairs, loadBg2, loadSizes, loadCooler, indexFasta } from './io.js';
import { remapCSR } from './sparse.js';
import { Layout, SEP } from './layout.js';
import { fitModel, fullScore } from './model.js';
import { Sampler, buildCandidates, MOVE_TYPES } from './sampler.js';
import { synthesize, accuracy } from './synth.js';
import { polish } from './polish.js';
import { toAGP, toInfoFrags, writeFasta, namedRuns, layoutFromRuns } from './export.js';
import { guessKind, parseMapTable, parseXmap, parsePaf, parseLinks, dsIndex, bind, contigLinks, combine, kernel, evidenceScore, audit, auditCSV, gapEstimator, STRENGTH } from './evidence.js';

const CAND_PER_BIN = 12, MAX_BEADS = 2400, BEAD_LINKS = 5, REPORT_ROWS = 400;
// weight of a complete map's veto on mixing groups, per unit of its strength. Kept at 1 so that a single
// mis-scored marker cannot eject its bin; raise it for maps you trust more than the contact data.
const VETO = 1;
export const DEFAULTS = { sweeps: 30, nCand: 4, t0: 1, t1: 0.05, refit: true, polish: true, horizonBins: 32, explode: false, circular: false, seed: 1 };

const gz = (name) => /\.gz$/i.test(name);
const role = (name) => {
  const base = name.toLowerCase().replace(/\.gz$/, '');
  if (/\.hic$/.test(base)) return 'hic';
  if (/\.(sam|bam)$/.test(base)) return base.slice(-3);
  if (/(^|[._-])repeats?\.(bed|tsv|txt)$/.test(base)) return 'repeats';
  if (/fragments_list/.test(base)) return 'fragments';
  if (/abs_fragments_contacts/.test(base)) return 'contacts';
  if (/\.pairs$/.test(base)) return 'pairs';
  if (/\.m?cool$/.test(base)) return 'cooler';
  if (/\.(fa|fasta|fna)$/.test(base)) return 'fasta';
  if (/\.(fai|sizes|genome)$/.test(base)) return 'sizes';
  if (/\.(bg2|bedpe|txt|tsv)$/.test(base)) return 'bg2';
  return null;
};

/**
 * The scaffolding engine behind a message interface. The same class runs in a Web Worker, on the page's main
 * thread (time-sliced) and in Node behind a WebSocket; `post(msg, transferables)` delivers its replies and `env`
 * supplies I/O: { stream(ref, gz) → ReadableStream<Uint8Array>, source(ref) → { size, stream(), read(a, b) },
 * h5(ref) → Promise<{ file, close() }>, tick() → Promise, sink?(name) }.
 */
export class Engine {
  constructor(post, env) {
    Object.assign(this, { post, env, ds: null, running: false, params: { ...DEFAULTS }, sweep: 0, layoutDirty: true, files: [], evidence: [], nextId: 1, queue: Promise.resolve(),
      trust: { id: 0, name: 'Input contigs', kind: 'links', builtin: true, strength: 1, enabled: true, bound: null } });
  }

  /**
   * Messages run one at a time in arrival order (a load finishes before the evidence sent after it is bound),
   * except the three that must reach a running sampler at once.
   */
  handle(msg) {
    const go = async () => { try { await this[`on_${msg.type}`](msg); } catch (err) { this.running = this.scheduling = false; this.post({ type: 'error', message: err.message }); } };
    return msg.type === 'pause' || msg.type === 'params' || msg.type === 'frame' ? go() : (this.queue = this.queue.then(go));
  }

  progress(label, frac = -1) { this.post({ type: 'progress', label, frac }); }

  // ───────────────────────── data ─────────────────────────

  async on_synth({ opts }) {
    this.progress('Simulating genome and Hi-C library');
    await this.env.tick();
    this.fine = null; this.files = []; this.loaded = null;
    const ds = synthesize(opts);
    this.evidence = ds.evidence.map((e) => ({ id: this.nextId++, synthetic: true, strength: STRENGTH[e.kind], enabled: true, ...e }));
    this._setData(ds);
  }

  /** files: [{ name, ref }] where ref is whatever the env understands (a File, { url }, or a server { path }). */
  async on_load({ files, opts }) {
    const previous = this.files;
    this.files = files;
    this.fastaIndex = null;
    let ds;
    try { ds = await this._read(opts); }
    catch (err) { this.files = previous; this.fastaIndex = null; throw err; }
    this.fine = null; this.loaded = { files, opts };
    this.evidence = this.evidence.filter((e) => !e.synthetic);
    this._setData(ds);
  }

  async _read(opts) {
    const by = {}, { files } = this;
    for (const f of files) { const r = role(f.name); if (r && !by[r]) by[r] = f; }
    const open = (f) => this.env.stream(f.ref, gz(f.name)), size = (f) => this.env.source(f.ref).size;
    const bytes = (f) => { let last = 0; return (b) => { if (b - last > 1 << 22) { last = b; this.progress(`Reading ${f.name}`, gz(f.name) ? -1 : b / size(f)); } }; };
    let ds;
    if ((by.pairs || by.bam || by.sam) && !(opts.binBp > 0)) throw new Error('Choose a positive bin size in kb for paired reads.');
    if (by.fragments && by.contacts) ds = await loadGraal(open(by.fragments), open(by.contacts), opts, bytes(by.contacts));
    else if (by.hic) ds = await loadHic(this.env.source(by.hic.ref), opts, f => this.progress('Reading ' + by.hic.name, f));
    else if (by.sam || by.bam) ds = await loadAlignments(open(by.sam ?? by.bam), by.sam ? 'sam' : 'bam', opts);
    else if (by.pairs) {
      let sizes = by.sizes ? await loadSizes(open(by.sizes)) : null;
      if (!sizes && by.fasta && !gz(by.fasta.name)) {
        this.progress(`Indexing ${by.fasta.name}`);
        const idx = await this._fastaIndex(by.fasta);
        sizes = { names: [...idx.keys()], len: [...idx.values()].map((r) => r.bases) };
      }
      ds = await loadPairs(open(by.pairs), sizes, opts, bytes(by.pairs));
    } else if (by.cooler) {
      this.progress(`Opening ${by.cooler.name}`);
      const h5 = await this.env.h5(by.cooler.ref);
      try { ds = loadCooler(h5.file, opts, (frac) => this.progress(`Reading ${by.cooler.name}`, frac)); } finally { h5.close(); }
    } else if (by.bg2) ds = await loadBg2(open(by.bg2), opts, bytes(by.bg2));
    else throw new Error('Unrecognised input. Provide fragments_list.txt + abs_fragments_contacts_weighted.txt, a .hic, paired BAM/SAM, a .pairs file, a .cool/.mcool file, or 7-column pixel text (cooler dump --join).');
    if (by.repeats) ds = await expandRepeats(ds, open(by.repeats));
    if (ds.n < 2) throw new Error('The contact map has fewer than two bins. Choose a smaller bin size.');
    return ds;
  }

  async _fastaIndex(f) { return this.fastaIndex ??= await indexFasta(this.env.source(f.ref)); }

  /** Install a dataset. `keep` (portable scaffold runs) carries a layout over from a previous binning. */
  _setData(ds, keep = null) {
    this.ds = ds; this.fastaIndex = null; this.index = dsIndex(ds);
    this.progress('Ranking contact partners');
    this.cand = buildCandidates(ds, CAND_PER_BIN);
    this.active = Int32Array.from({ length: ds.n }, (_, i) => i).filter((i) => !ds.weak[i]);
    let total = 0;
    for (let i = 0; i < ds.n; i++) total += ds.binLen[i];
    // beads: fixed groups of consecutive bins inside a contig, the particles of the 3D view
    const per = Math.ceil(ds.n / MAX_BEADS), beadOfBin = new Int32Array(ds.n);
    let nb = 0;
    for (let i = 0, run = 0; i < ds.n; i++) {
      if (i && (ds.binCtg[i] !== ds.binCtg[i - 1] || run === per)) { nb++; run = 0; }
      beadOfBin[i] = nb; run++;
    }
    nb++;
    const bc = per > 1 ? remapCSR(ds.csr, beadOfBin, nb) : ds.csr, top = buildCandidates({ n: nb, weak: new Uint8Array(nb), csr: bc }, BEAD_LINKS), links = [];
    for (let a = 0; a < nb; a++) for (let k = 0; k < BEAD_LINKS; k++) { const b = top[a * BEAD_LINKS + k]; if (b > a || (b >= 0 && !top.subarray(b * BEAD_LINKS, (b + 1) * BEAD_LINKS).includes(a))) links.push(a, b); }
    for (const e of this.evidence) e.bound = bind(ds, e.raw, this.index);
    this.trust.bound = contigLinks(ds);
    this.post({
      type: 'dataset',
      summary: { n: ds.n, contigs: ds.contigs.names.length, pixels: ds.csr.col.length / 2, totalBp: total, meanBin: total / ds.n, weak: ds.n - this.active.length,
        merged: ds.mergedBins ?? 0, format: ds.meta.format, hasTruth: !!ds.truth, chromosomes: ds.truth?.chromosomes ?? 0, canRebin: !!this.loaded,
        hasFasta: this.files.some((f) => role(f.name) === 'fasta' && !gz(f.name)) },
      names: ds.contigs.names, binCtg: ds.binCtg, binStart: ds.binStart, binEnd: ds.binEnd, nBeads: nb, beadOfBin, links: Int32Array.from(links),
      // colour key for the ribbon: true chromosome and position when simulated, original contig and offset otherwise
      group: ds.truth ? ds.truth.chr : ds.binCtg,
      gpos: Float32Array.from({ length: ds.n }, (_, i) => (ds.truth ? ds.truth.pos[i] / ds.truth.span[ds.truth.chr[i]] : ds.binStart[i] / ds.contigs.len[ds.binCtg[i]])),
    });
    this.on_init({ params: {} }, keep);
  }

  /** Re-read the loaded files at another bin size and carry the current layout across (coarse-to-fine). */
  async on_rebin({ opts }) {
    if (!this.loaded || this.running) return;
    const keep = namedRuns(this.ds, this.lay.snapshot()), sweep = this.sweep;
    const target = { ...this.loaded.opts, ...opts };
    const ds = await this._read(target);
    this.loaded.opts = target;
    this._setData(ds, keep);
    this.sweep = this.trace[0].sweep = sweep;
    this._stats(true);
  }

  // ───────────────────────── other evidence ─────────────────────────

  /** files: [{ name, ref, kind? }]. An XMAP takes its key file from the same batch. */
  async on_evidence_add({ files }) {
    const key = files.find((f) => /key\.txt$/i.test(f.name)), open = (f) => this.env.stream(f.ref, gz(f.name));
    const isContig = (name) => this.index?.byName.has(name) ?? false;
    for (const f of files) {
      if (f === key) continue;
      this.progress(`Reading ${f.name}`);
      const kind = f.kind ?? guessKind(f.name);
      if (['paf', 'bam', 'sam'].includes(kind) && !this.ds) throw new Error('Load the contact data before alignments so contig names can be matched.');
      const raws = kind === 'bam' || kind === 'sam' ? await alignmentEvidence(open(f), kind, isContig) : kind === 'xmap' ? await parseXmap(open(f), key && open(key)) : kind === 'paf' ? await parsePaf(open(f), isContig) : kind === 'links' ? await parseLinks(open(f)) : await parseMapTable(open(f), kind === 'optical');
      if (!raws.some((r) => (r.type === 'links' ? r.a.length : r.ctg.length))) throw new Error(`No usable records in ${f.name}. Check the file type and that its contig names match the assembly.`);
      for (const raw of raws) {
        const e = { id: this.nextId++, name: raws.length > 1 ? `${f.name} (${raw.type})` : f.name, kind: raw.type, raw, strength: Number(f.strength) || STRENGTH[raw.type], enabled: true };
        if (this.ds) e.bound = bind(this.ds, raw, this.index);
        this.evidence.push(e);
      }
    }
    this.progress('', 1);
    this._evidenceChanged();
  }

  on_evidence_set({ id, strength, enabled }) {
    const e = this._sources().find((x) => x.id === id);
    if (!e) return;
    if (strength !== undefined) e.strength = strength;
    if (enabled !== undefined) e.enabled = enabled;
    this._evidenceChanged();
  }

  /** The built-in contig prior followed by the loaded sources. */
  _sources() { return [this.trust, ...this.evidence]; }

  on_evidence_remove({ id }) { this.evidence = this.evidence.filter((e) => e.id !== id); this._evidenceChanged(); }

  /** Hand the sampler the combined links, and the chromosome labels of complete maps (genetic, reference). */
  _installEvidence() {
    this.sampler.setEvidence(combine(this.ds.n, this._sources()));
    this.sampler.setLabels(this._sources().filter((e) => e.enabled && e.strength > 0 && e.bound?.binGrp && !e.bound.partial).map((e) => ({ grp: e.bound.binGrp, w: VETO * e.strength })));
  }

  _evidenceChanged() {
    if (this.sampler) { this._installEvidence(); this._rescore(); this._stats(true); } else this._postEvidence();
  }

  _postEvidence() {
    const K = this.model && kernel(this.model);
    this.post({ type: 'evidence', sources: this._sources().map(({ id, name, kind, strength, enabled, synthetic, builtin, bound }) => ({
      id, name, kind, strength, enabled, synthetic: !!synthetic, builtin: !!builtin, stats: bound?.stats ?? null,
      satisfied: bound && K && bound.csr.col.length ? evidenceScore({ ...bound.csr, gap: bound.gap }, this.lay, K, this.model).satisfied : null,
    })) });
  }

  /** Recompute the score from scratch; called after every change made outside the sampler, so settled-bin skipping is reset too. */
  _rescore() {
    const s = this.sampler;
    s.quiet.fill(0);
    s.score = fullScore(this.ds, this.lay, this.model) + (s.ev ? evidenceScore(s.ev, this.lay, s.K, this.model).score : 0) + s.conflictScore();
  }

  // ───────────────────────── run control ─────────────────────────

  on_init({ params }, keep = null) {
    Object.assign(this.params, params);
    if (!this.ds) return;
    this.running = false;
    this.lay = new Layout(this.ds, this.params.explode && !keep);
    if (keep) this.lay.restore(layoutFromRuns(this.ds, keep, this.index));
    this.sampler = new Sampler(this.ds, this.lay, this.cand, CAND_PER_BIN, new Rng(this.params.seed));
    this._installEvidence();
    this.order = Int32Array.from(this.active); this.cursor = this.order.length; this.sweep = 0; this.t = this.params.t0;
    this.trace = []; this.edits = 0; this.layoutDirty = true;
    this._refit();
    this._trace();
    this._stats(true);
  }

  on_params({ params }) { Object.assign(this.params, params); }

  on_pause() { this.pauseRequested = true; this.running = false; }

  async on_run({ params, pyramid = 1, refine = 6 }) {
    if (!this.ds || this.running) return;
    this.pauseRequested = false;
    this.scheduling = !!this.fine || !!(this.loaded && !this.sweep && pyramid > 1);
    if (this.loaded && !this.sweep && pyramid > 1 && !this.fine) {
      const opts = this.loaded.opts;
      this.progress('Preparing coarse bins');
      await this.on_rebin({ opts: { binBp: opts.binBp * pyramid, fragsPerBin: opts.fragsPerBin * pyramid } });
      this.fine = { opts, refine };
    }
    await this._pass(params);
    if (!this.fine || this.paused) return;
    const { opts, refine: extra } = this.fine;
    this.progress('Refining at the requested bin size');
    await this.on_rebin({ opts });
    this.fine = null; this.scheduling = false;
    await this._pass({ ...params, t0: params.t1, sweeps: this.sweep + extra });
  }

  async _pass(params) {
    if (!this.ds || this.running) return;
    Object.assign(this.params, params);
    this.running = !this.pauseRequested;
    const { sampler, order } = this, t0 = performance.now(), stepsAtStart = sampler.steps;
    let lastStats = 0;
    while (this.running && this.sweep < this.params.sweeps) {
      const p = this.params, sliceEnd = performance.now() + (this.env.slice ?? 30);
      this.t = p.sweeps > 1 ? p.t0 * Math.pow(p.t1 / p.t0, this.sweep / (p.sweeps - 1)) : p.t1;
      do {
        if (this.cursor === order.length) { sampler.rng.shuffle(order); this.cursor = 0; }
        for (let k = 0; k < 32 && this.cursor < order.length; k++) {
          const A = order[this.cursor++], q = sampler.quiet[A];
          if (q && (sampler.rng.u32() & ((1 << q) - 1))) continue;   // settled bins are revisited with probability 2^-q
          if (sampler.step(A, p.nCand, this.t) >= 0) this.layoutDirty = true;
        }
        if (this.cursor === order.length) {
          this.sweep++;
          if (p.circular || this.lay.sampled) { sampler.topology(this.t, p.circular); this.layoutDirty = true; }
          if (p.refit) this._refit();
          this._trace();
          break;
        }
      } while (performance.now() < sliceEnd);
      const now = performance.now();
      if (now - lastStats > 120) { lastStats = now; this.rate = (sampler.steps - stepsAtStart) / (now - t0) * 1000; this._stats(false); }
      await this.env.tick();
    }
    const finished = this.running;
    this.paused = !finished;
    if (!finished) this.scheduling = false;
    this.running = false;
    // tidy-up on completion: single-bin polish, then cut any join a map contradicts (evidence only attracts
    // during sampling, so a map cannot veto a join there)
    const tidy = finished && !this.fine && this.params.polish, cuts = tidy ? (this._polish(), this._reconcile()) : 0;
    if (finished && this.params.circular) {
      sampler.topology(0);
      this.layoutDirty = true;
    }
    this._stats(true);
    if (finished && !this.fine) this.post({ type: 'done', score: sampler.score, seed: this.params.seed, edits: tidy ? this.lastEdits : null, cuts });
  }

  _refit() {
    const model = this.model = fitModel(this.ds, this.lay, this.params.horizonBins);
    this.sampler.setModel(model);
    this._rescore();
    this.post({ type: 'model', m: model.m, v: model.v, H: model.H, alpha: model.alpha, raw: model.raw, curve: model.curve });
  }

  _trace() {
    const snap = this.lay.snapshot();
    this.trace.push({ sweep: this.sweep, score: this.sampler.score, scaffolds: this.lay.nScaf, n50: snap.n50, f1: this.ds.truth ? accuracy(this.ds.truth, snap).f1 : null });
  }

  _stats(final) {
    if (final && this.scheduling) return;
    const snap = this.lay.snapshot(), s = this.sampler;
    this.post({
      type: 'stats', final, running: this.running, sweep: this.sweep, sweeps: this.params.sweeps, progress: this.order.length ? Math.min(this.cursor, this.order.length) / this.order.length : 1,
      steps: s.steps, rate: this.rate ?? 0, score: s.score, t: this.t, scaffolds: this.lay.nScaf, n50: snap.n50, longest: snap.longest,
      accepted: Array.from(s.accepted), moveTypes: MOVE_TYPES, truth: this.ds.truth ? accuracy(this.ds.truth, snap) : null, trace: this.trace, edits: this.edits,
    });
    if (final) this._postEvidence();
  }

  /** Render request: the current layout (if it changed) and the contact map rasterised over a display-bin window. */
  on_frame({ id, x0, x1, y0, y1, size, force }) {
    if (!this.ds) return;
    if (this.layoutDirty || force || !this.snap) {
      this.snap = this.lay.snapshot(); this.layoutDirty = false;
      if (this.dpos?.length !== this.ds.n) this.dpos = new Int32Array(this.ds.n);
      for (let p = 0; p < this.ds.n; p++) this.dpos[this.snap.order[p]] = p;
      const { order, oris, counts } = this.snap;
      this.post({ type: 'layout', order: order.slice(), oris: oris.slice(), counts: counts.slice(), circular: this.snap.circular.slice() });
    }
    // snap the window to whole bins and never use more than one texel per bin, so zoomed-in bins render as solid cells
    x0 = Math.floor(x0); y0 = Math.floor(y0);
    const span = Math.max(1, Math.ceil(Math.max(x1 - x0, y1 - y0)));
    x1 = x0 + span; y1 = y0 + span; size = Math.min(size, span);
    const { rowPtr, col, val } = this.ds.csr, { order } = this.snap, { dpos } = this, img = new Float32Array(size * size), sx = size / span, sy = sx;
    for (let p = Math.max(0, Math.floor(y0)), pe = Math.min(this.ds.n, Math.ceil(y1)); p < pe; p++) {
      const u = order[p], row = Math.min(size - 1, ((p - y0) * sy) | 0) * size;
      for (let k = rowPtr[u], e = rowPtr[u + 1]; k < e; k++) { const q = dpos[col[k]]; if (q >= x0 && q < x1) img[row + (((q - x0) * sx) | 0)] += val[k]; }
    }
    // display scale: 95th percentile of a sample of the non-empty pixels
    const sample = [];
    for (let i = 0, stride = Math.max(1, (size * size / 8192) | 0); i < img.length; i += stride) if (img[i] > 0) sample.push(img[i]);
    sample.sort((a, b) => a - b);
    this.post({ type: 'map', id, size, x0, x1, y0, y1, scale: sample.length ? sample[Math.floor(sample.length * 0.95)] : 1, data: img }, [img.buffer]);
  }

  // ───────────────────────── curation, audit and export ─────────────────────────

  _changed() { this.layoutDirty = true; this._rescore(); this._stats(true); }

  _polish() {
    const { snap, edits } = polish(this.ds, this.lay.snapshot());
    this.lay.restore(snap);
    this.edits += edits; this.lastEdits = edits; this.layoutDirty = true;
    this._rescore();
  }

  on_polish() {
    if (!this.ds || this.running) return;
    this._polish();
    this.post({ type: 'polished', edits: this.lastEdits });
    this._stats(true);
  }

  /** Split a scaffold after `bin`. */
  _cut(bin) {
    const { lay } = this, s = lay.sid[bin], after = lay.next[bin];
    if (after >= 0) lay.apply(Int32Array.of(lay.sHead[s], after), Int32Array.of(bin, lay.sTail[s]), 2, Int8Array.of(0, SEP, 1), 3, s, -1);
  }

  on_cut({ bin }) { if (this.ds && !this.running) { this._cut(bin); this._changed(); } }

  /** Cut wherever a map says a scaffold mixes groups, at the weakest junction between the disagreeing markers. */
  _reconcile() {
    const { conflicts } = this._audit();
    for (const bin of conflicts) this._cut(bin);
    if (conflicts.length) { this.layoutDirty = true; this._rescore(); }
    return conflicts.length;
  }

  on_reconcile() {
    if (!this.ds || this.running) return;
    this.post({ type: 'reconciled', cuts: this._reconcile() });
    this._stats(true);
  }

  _audit() { return audit(this.ds, this.lay, this.model, this.evidence.filter((e) => e.bound)); }

  /** Join-by-join audit for the page: the weakest joins first, capped; the CSV export has every row. */
  on_report() {
    if (!this.ds || this.running) return;
    const { rows, circular, conflicts } = this._audit(), joins = rows.filter((r) => r.type === 'join').sort((a, b) => a.hic - b.hic), breaks = rows.filter((r) => r.type === 'break');
    const order = this.lay.snapshot().order, at = new Int32Array(this.ds.n);
    for (let p = 0; p < this.ds.n; p++) at[order[p]] = p;
    const slim = (r) => ({ ...r, at: at[r.bin] });
    this.post({ type: 'report', joins: joins.length, breaks: breaks.length, conflicts: conflicts.length, circular,
      rows: [...joins.slice(0, REPORT_ROWS), ...breaks.slice(0, REPORT_ROWS)].map(slim), sources: this.evidence.filter((e) => e.bound).map((e) => ({ name: e.name, map: !!e.bound.binGrp })) });
  }

  on_restore({ session }) {
    if (!this.ds) return;
    if (session.scaffolds) {
      const missing = session.scaffolds.some(s => s.runs.some(r => /#\d+-\d+#\d+$/.test(r.ctg) && !this.index.byName.has(r.ctg)));
      if (missing) throw new Error('Load the same repeats table before restoring this session.');
      this.lay.restore(layoutFromRuns(this.ds, session.scaffolds, this.index));
    }
    else if (session.n === this.ds.n) this.lay.restore(session.layout);
    else throw new Error(`This older session has ${session.n} bins but the loaded data has ${this.ds.n}. Load the same data with the same bin size first.`);
    this.layoutDirty = true;
    this._refit();
    this._stats(true);
  }

  async on_export({ what }) {
    if (!this.ds) return;
    const snap = this.lay.snapshot(), text = (name, body) => this.post({ type: 'file', name, parts: [body] }), gapOf = gapEstimator(this.ds, this.evidence.filter((e) => e.bound));
    if (what === 'agp') text('scaffolds.agp', toAGP(this.ds, snap, this._audit().circular, gapOf));
    else if (what === 'info_frags') text('info_frags.txt', toInfoFrags(this.ds, snap));
    else if (what === 'audit') text('joins.csv', auditCSV(this._audit(), this.evidence.filter((e) => e.bound)));
    else if (what === 'session') text('session.json', JSON.stringify({ version: 2, params: this.params, score: this.sampler.score, scaffolds: namedRuns(this.ds, snap) }));
    else if (what === 'fasta') {
      const f = this.files.find((x) => role(x.name) === 'fasta' && !gz(x.name));
      if (!f) throw new Error('Add the uncompressed assembly FASTA to the loaded files to export sequences.');
      this.progress('Indexing FASTA');
      const index = await this._fastaIndex(f), parts = [], sink = this.env.sink?.('scaffolds.fa');
      this.progress('Writing scaffolds.fa');
      await writeFasta(this.ds, snap, index, this.env.source(f.ref), sink ? (c) => sink.write(c) : (c) => { parts.push(c); }, gapOf);
      if (sink) { await sink.close(); this.post({ type: 'saved', name: 'scaffolds.fa' }); } else this.post({ type: 'file', name: 'scaffolds.fa', parts }, parts.map((p) => p.buffer));
      this.progress('', 1);
    }
  }
}
