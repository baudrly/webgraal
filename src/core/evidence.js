import { eachLine, split, num, NameTable, dec } from './io.js';
import { CooBuilder } from './sparse.js';

/**
 * Evidence other than Hi-C. Every source is reduced to one of two raw forms in contig coordinates:
 *
 *   map    points of contigs placed on an external coordinate system: a linkage group and cM (genetic map),
 *          an optical map and bp (Bionano), or a related genome and bp (synteny). Neighbouring points on the
 *          same map become links that expect the physical distance the map implies. `partial` marks maps
 *          that cover only part of a chromosome (optical maps), where sitting on two different maps is no conflict.
 *   links  pairs of contig positions that should be close: a transcript or long read aligned across two
 *          contigs, mate pairs, linked reads.
 *
 * Bound to the current bins, both become a sparse bin × bin weight matrix that the sampler scores with a
 * closeness kernel inside the same horizon as Hi-C, so evidence takes part in every proposal at no extra cost in
 * the search and survives re-binning.
 */
export const KINDS = { map: 'Genetic map or reference placements', optical: 'Optical map placements', xmap: 'Bionano XMAP', paf: 'PAF alignments', links: 'Link table' };
/** Default strength of one unit of evidence, relative to the Hi-C support that holds two adjacent bins together. */
export const STRENGTH = { map: 1, links: 0.5 };
const CHAIN = 3;   // each placed bin is linked to its next CHAIN neighbours along the map

export function guessKind(name) {
  const base = name.toLowerCase().replace(/\.gz$/, '');
  if (/\.(sam|bam)$/.test(base)) return base.slice(-3);
  if (/\.xmap$/.test(base)) return 'xmap';
  if (/\.paf$/.test(base)) return 'paf';
  if (/links?\.(tsv|txt|csv)$/.test(base)) return 'links';
  return 'map';
}

const emptyMap = (partial = false) => ({ type: 'map', partial, names: new NameTable(), groups: new NameTable(), ctg: [], pos: [], grp: [], gpos: [] });
const emptyLinks = () => ({ type: 'links', names: new NameTable(), a: [], pa: [], b: [], pb: [], w: [] });
const text = (buf, s, e) => dec.decode(buf.subarray(s, e));

/**
 * Map tables, with or without a header:
 *   contig  pos  group  position                          one point per row (genetic map: group = LG, position = cM)
 *   contig  start  end  group  gstart  gend  strand       an aligned interval, used as its two end points
 *   contig  start  end  [map-]LG:cM                       ALLMAPS BED
 * Columns of a headed table are found by name (contig/scaffold, pos/bp, lg/group/map, cm/position).
 */
export async function parseMapTable(stream, partial = false) {
  const out = emptyMap(partial), off = new Int32Array(24);
  let cols = null, first = true;
  const add = (buf, c, pos, g0, g1, gpos) => { out.ctg.push(out.names.id(buf, off[2 * c], off[2 * c + 1])); out.pos.push(pos); out.grp.push(out.groups.id(buf, g0, g1, 1)); out.gpos.push(gpos); };
  await eachLine(stream, (buf, s, e) => {
    if (buf[s] === 35) return;
    const n = split(buf, s, e, off, true), f = (k) => num(buf, off[2 * k], off[2 * k + 1]);
    if (n < 4) return;
    if (first) {
      first = false;
      if (Number.isNaN(f(1))) {
        const head = Array.from({ length: n }, (_, k) => text(buf, off[2 * k], off[2 * k + 1]).toLowerCase()), find = (re) => head.findIndex((h) => re.test(h));
        cols = [find(/^(contig|scaffold|seq|ctg|chr)/), find(/^(pos|bp|start|phys)/), find(/^(lg|group|linkage|map)/), find(/^(cm|genetic|position|gpos|mpos)/)];
        if (cols.includes(-1)) throw new Error(`Map table header not understood (${head.join(', ')}). Expected columns named like contig, pos, lg, cm.`);
        return;
      }
    }
    if (cols) { if (n > Math.max(...cols)) add(buf, cols[0], f(cols[1]), off[2 * cols[2]], off[2 * cols[2] + 1], f(cols[3])); return; }
    if (n >= 7) {
      const minus = buf[off[12]] === 45, g = [f(4), f(5)];
      add(buf, 0, f(1), off[6], off[7], g[+minus]); add(buf, 0, f(2), off[6], off[7], g[+!minus]);
    } else if (Number.isNaN(f(3))) {
      // ALLMAPS BED: the 4th field is "LG:cM", optionally prefixed by a map name
      let colon = off[7] - 1;
      while (colon > off[6] && buf[colon] !== 58) colon--;
      if (colon > off[6]) add(buf, 0, (f(1) + f(2)) / 2, off[6], colon, num(buf, colon + 1, off[7]));
    } else add(buf, 0, f(1), off[4], off[5], f(3));
  });
  return [out];
}

/**
 * Bionano XMAP plus its key file (CompntId, CompntName, CompntLength). Whichever side of the alignment carries the
 * key's ids is taken as the sequence contigs; the other side is the optical map. Each alignment gives two points.
 */
export async function parseXmap(stream, keyStream) {
  if (!keyStream) throw new Error('An XMAP needs its key file (…_key.txt) to translate map ids to contig names. Add it alongside.');
  const key = new Map(), off = new Int32Array(24), rows = [];
  await eachLine(keyStream, (buf, s, e) => { if (buf[s] !== 35 && split(buf, s, e, off) >= 2 && !Number.isNaN(num(buf, off[0], off[1]))) key.set(num(buf, off[0], off[1]), text(buf, off[2], off[3])); });
  let qHits = 0, rHits = 0;
  await eachLine(stream, (buf, s, e) => {
    if (buf[s] === 35 || split(buf, s, e, off) < 8) return;
    const r = [1, 2, 3, 4, 5, 6].map((k) => num(buf, off[2 * k], off[2 * k + 1]));   // qry id, ref id, qry start, qry end, ref start, ref end
    rows.push(r); qHits += key.has(r[0]); rHits += key.has(r[1]);
  });
  const out = emptyMap(true), refIsSeq = rHits >= qHits, enc = new TextEncoder();
  const id = (table, str, slot) => { const b = enc.encode(str); return table.id(b, 0, b.length, slot); };
  for (const [q, r, qs, qe, rs, re] of rows) {
    const name = key.get(refIsSeq ? r : q);
    if (name === undefined) continue;
    const c = id(out.names, name, 0), g = id(out.groups, `map${refIsSeq ? q : r}`, 1), seq = refIsSeq ? [rs, re] : [qs, qe], opt = refIsSeq ? [qs, qe] : [rs, re];
    for (const k of [0, 1]) { out.ctg.push(c); out.pos.push(seq[k]); out.grp.push(g); out.gpos.push(opt[k]); }
  }
  return [out];
}

/**
 * PAF. Where the targets are contigs, each query (a transcript, cDNA or long read) that aligns to two contigs
 * links the facing ends of consecutive blocks. Where the queries are contigs, the target is a reference and each
 * block places the contig's two ends on it. Records of one query must be adjacent, as minimap2 writes them.
 */
export async function parsePaf(stream, isContig, minMapq = 1) {
  const links = emptyLinks(), map = emptyMap(), off = new Int32Array(26), queries = new NameTable();
  let cur = -1, blocks = [];
  const flush = () => {
    blocks.sort((p, q) => p.qs - q.qs);
    for (let i = 1; i < blocks.length; i++) {
      const A = blocks[i - 1], B = blocks[i];
      if (A.t === B.t) continue;
      links.a.push(A.t); links.pa.push(A.plus ? A.te : A.ts); links.b.push(B.t); links.pb.push(B.plus ? B.ts : B.te); links.w.push(1);
    }
    blocks = [];
  };
  await eachLine(stream, (buf, s, e) => {
    if (split(buf, s, e, off) < 12 || num(buf, off[22], off[23]) < minMapq) return;
    const f = (k) => num(buf, off[2 * k], off[2 * k + 1]), plus = buf[off[8]] === 43, tName = text(buf, off[10], off[11]);
    if (isContig(tName)) {
      const q = queries.id(buf, off[0], off[1]);
      if (q !== cur) { flush(); cur = q; }
      blocks.push({ qs: f(2), t: links.names.id(buf, off[10], off[11]), ts: f(7), te: f(8), plus });
    } else if (isContig(text(buf, off[0], off[1]))) {
      const c = map.names.id(buf, off[0], off[1]), g = map.groups.id(buf, off[10], off[11], 1), t = [f(7), f(8)];
      map.ctg.push(c, c); map.pos.push(f(2), f(3)); map.grp.push(g, g); map.gpos.push(t[+!plus], t[+plus]);
    }
  });
  flush();
  return [links, map].filter((r) => (r.type === 'links' ? r.a.length : r.ctg.length));
}

/** Link table: contigA  posA  contigB  posB  [weight]. A header row is skipped. */
export async function parseLinks(stream) {
  const out = emptyLinks(), off = new Int32Array(12);
  await eachLine(stream, (buf, s, e) => {
    if (buf[s] === 35) return;
    const n = split(buf, s, e, off, true), pa = num(buf, off[2], off[3]);
    if (n < 4 || Number.isNaN(pa)) return;
    out.a.push(out.names.id(buf, off[0], off[1])); out.pa.push(pa); out.b.push(out.names.id(buf, off[4], off[5], 1)); out.pb.push(num(buf, off[6], off[7]));
    out.w.push(n > 4 ? num(buf, off[8], off[9]) : 1);
  });
  return [out];
}

/** Per-dataset lookup used to bind evidence: contig name → id, and each contig's first bin. */
export function dsIndex(ds) {
  const ctgOff = new Int32Array(ds.contigs.names.length + 1);
  for (let i = 0; i < ds.n; i++) ctgOff[ds.binCtg[i] + 1] = i + 1;
  for (let c = 1; c < ctgOff.length; c++) if (!ctgOff[c]) ctgOff[c] = ctgOff[c - 1];
  const byName = new Map(ds.contigs.names.map((nm, i) => [nm, i]));
  const binOf = (c, pos) => {
    let lo = ctgOff[c], hi = ctgOff[c + 1] - 1;
    while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (ds.binStart[mid] <= pos) lo = mid; else hi = mid - 1; }
    return lo;
  };
  return { byName, binOf, hasBins: (c) => ctgOff[c + 1] > ctgOff[c] };
}

/**
 * Bind raw evidence to the dataset's bins: { csr, binGrp, binGpos, stats }.
 * For maps, each bin keeps the group most of its points fall on (stray points are dropped as noise) and their mean
 * position; bins are then chained to their next neighbours along each group with weights 1, 1/2, 1/3. Each link
 * carries the largest physical distance its map distance plausibly allows; being closer than that earns nothing
 * more, so a coarse genetic map constrains membership and long-range order without squeezing bins together.
 */
export function bind(ds, raw, index) {
  const names = raw.names.names, remap = Int32Array.from(names, (nm) => { const c = index.byName.get(nm); return c !== undefined && index.hasBins(c) ? c : -1; });
  const coo = new CooBuilder(ds.n, 1024);
  let used = 0;
  if (raw.type === 'links') {
    for (let i = 0; i < raw.a.length; i++) {
      const a = remap[raw.a[i]], b = remap[raw.b[i]];
      if (a < 0 || b < 0) continue;
      coo.push(index.binOf(a, raw.pa[i]), index.binOf(b, raw.pb[i]), raw.w[i]); used++;
    }
    return { csr: coo.toCSR(), stats: { records: raw.a.length, used, contigs: remap.filter((c) => c >= 0).length } };
  }
  const m = raw.ctg.length, bin = new Int32Array(m).fill(-1), binGrp = new Int32Array(ds.n).fill(-1), binGpos = new Float64Array(ds.n);
  for (let i = 0; i < m; i++) { const c = remap[raw.ctg[i]]; if (c >= 0) { bin[i] = index.binOf(c, raw.pos[i]); used++; } }
  const order = Int32Array.from({ length: m }, (_, i) => i).filter((i) => bin[i] >= 0).sort((p, q) => bin[p] - bin[q] || raw.grp[p] - raw.grp[q]);
  const placed = [];
  for (let a = 0; a < order.length;) {
    let b = a, best = a, bestLen = 0;
    while (b < order.length && bin[order[b]] === bin[order[a]]) {
      let e = b;
      while (e < order.length && bin[order[e]] === bin[order[a]] && raw.grp[order[e]] === raw.grp[order[b]]) e++;
      if (e - b > bestLen) { bestLen = e - b; best = b; }
      b = e;
    }
    let sum = 0;
    for (let k = best; k < best + bestLen; k++) sum += raw.gpos[order[k]];
    const u = bin[order[a]];
    binGrp[u] = raw.grp[order[best]]; binGpos[u] = sum / bestLen; placed.push(u);
    a = b;
  }
  placed.sort((p, q) => binGrp[p] - binGrp[q] || binGpos[p] - binGpos[q]);
  // rank of every placed bin on its map, and the map's size: joins between the interiors of two partial maps are conflicts
  const binRank = new Int32Array(ds.n), grpSize = new Map(), pairs = [], mid = (u) => (ds.binStart[u] + ds.binEnd[u]) / 2;
  for (let i = 0, r = 0; i < placed.length; i++) {
    r = i && binGrp[placed[i]] === binGrp[placed[i - 1]] ? r + 1 : 0;
    binRank[placed[i]] = r; grpSize.set(binGrp[placed[i]], r + 1);
    if (r && ds.binCtg[placed[i]] === ds.binCtg[placed[i - 1]]) pairs.push([Math.abs(mid(placed[i]) - mid(placed[i - 1])), binGpos[placed[i]] - binGpos[placed[i - 1]]]);
  }
  // How far apart can two points be physically, given their map distance? Calibrated on neighbours that share a
  // contig: `unit` is the 98th percentile of bp per map unit (≈ 1 for bp maps; generous for genetic maps, whose
  // recombination rate varies), `blur` the 98th percentile of what is left over (the map's positional noise).
  const high = (a) => (a.length ? a.sort((p, q) => p - q)[Math.floor(a.length * 0.98)] : 0);
  const unit = high(pairs.filter(([, g]) => g > 0).map(([phys, g]) => phys / g)), blur = high(pairs.map(([phys, g]) => Math.max(0, phys - g * unit))), gaps = new CooBuilder(ds.n, 1024);
  for (let i = 0; i < placed.length; i++) {
    for (let r = 1; r <= CHAIN && i + r < placed.length && binGrp[placed[i + r]] === binGrp[placed[i]]; r++) {
      coo.push(placed[i], placed[i + r], 1 / r); gaps.push(placed[i], placed[i + r], ((binGpos[placed[i + r]] - binGpos[placed[i]]) * unit + blur) / r);
    }
  }
  const csr = coo.toCSR(), gap = gaps.toCSR().val.map((g, k) => g / csr.val[k]);
  return { csr, gap, binGrp, binGpos, binRank, grpSize, partial: !!raw.partial, stats: { records: m, used, contigs: remap.filter((c) => c >= 0).length, placed: placed.length, groups: grpSize.size, unit, blur } };
}

/**
 * The input assembly as evidence: consecutive bins of a contig are linked (weight 1, and 1/2 to the bin after),
 * so breaking a contig needs more than a marginal gain in Hi-C likelihood. This keeps sparse data from being
 * over-fitted bin by bin while real misassemblies, which cost far more, are still cut.
 */
export function contigLinks(ds) {
  const coo = new CooBuilder(ds.n, Math.max(16, 2 * ds.n));
  for (let b = 0; b + 1 < ds.n; b++) {
    if (ds.binCtg[b] !== ds.binCtg[b + 1]) continue;
    coo.push(b, b + 1, 1);
    if (b + 2 < ds.n && ds.binCtg[b + 2] === ds.binCtg[b]) coo.push(b, b + 2, 0.5);
  }
  const csr = coo.toCSR();
  return { csr, stats: { records: csr.col.length / 2, used: csr.col.length / 2 } };
}

/**
 * Sum the enabled sources, each scaled by its strength, into the one matrix the sampler reads (null if none).
 * `gap` holds, per link, the physical distance the evidence expects (0 for plain links); closer than that earns nothing more.
 */
export function combine(n, sources) {
  const on = sources.filter((s) => s.enabled && s.strength > 0 && s.bound.csr.col.length);
  if (!on.length) return null;
  const coo = new CooBuilder(n, 1024), gaps = new CooBuilder(n, 1024);
  for (const { strength, bound: { gap, csr: { rowPtr, col, val } } } of on) {
    for (let u = 0; u < n; u++) for (let k = rowPtr[u]; k < rowPtr[u + 1]; k++) if (col[k] > u) { coo.push(u, col[k], strength * val[k]); gaps.push(u, col[k], strength * val[k] * (gap ? gap[k] : 0) + 1e-30); }
  }
  const csr = coo.toCSR();
  return { ...csr, gap: gaps.toCSR().val.map((g, k) => g / csr.val[k]) };
}

/**
 * Closeness kernel on the model's lookup grid: 1 for touching bins, falling with log distance to 0 at the horizon,
 * scaled so that one unit of evidence weighs as much as the expected Hi-C support between two adjacent bins. At that
 * scale a link can decide where a contig goes but cannot by itself pay for tearing a bin out of its contig.
 */
export function kernel(model) {
  const { W, H, step, m } = model, K = new Float32Array(W.length), unit = (W[Math.round(m / step)] || 1) * Math.max(model.f1, 1), norm = Math.log(2 * H / m);
  for (let k = 0; k < K.length; k++) { const d = (k + 0.5) * step; K[k] = d < H ? unit * Math.min(1, Math.log(H / d) / norm) : 0; }
  return K;
}

/** Evidence term of the score, and the share of link weight that is satisfied (same scaffold, inside the horizon). */
export function evidenceScore(csr, lay, K, model) {
  const { rowPtr, col, val, gap } = csr, { sid, x } = lay, { H, invStep } = model, slack = (k) => (gap ? Math.min(gap[k], H / 2) : 0);
  let score = 0, met = 0, total = 0;
  for (let u = 0; u < csr.n; u++) {
    for (let k = rowPtr[u]; k < rowPtr[u + 1]; k++) {
      const w = col[k];
      if (w < u) continue;
      total += val[k];
      if (sid[w] !== sid[u]) continue;
      const d = lay.distance(u, w);
      if (d < H) { score += val[k] * K[(Math.max(d - slack(k), 0) * invStep) | 0]; met += val[k]; }
    }
  }
  return { score, satisfied: total ? met / total : 1 };
}

/**
 * Audit of the current layout: one row per join the scaffolder made and per break it introduced in an input
 * contig, with the Hi-C support of each join (score lost by cutting there), the evidence links that span it and
 * whether each map agrees, plus `conflicts`: the bins after which to cut so that no scaffold mixes map groups.
 * Also tests every scaffold for circularity: do its two ends contact each other more
 * than the model expects of unlinked sequence?
 */
export function audit(ds, lay, model, sources) {
  const { sid, x, next, prev, ori, sHead, sTail, sLen, sCount } = lay, { W, H, invStep, E, wrap } = model, { binCtg, binStart, binEnd, contigs: { names } } = ds;
  const ones = new Float32Array(W.length).fill(1), rows = [], circular = [];
  const colinear = (u, w) => ori[u] === ori[w] && binCtg[u] === binCtg[w] && w === u + ori[u];
  // weight × table over pixels that straddle the cut after bin u
  const straddle = ({ rowPtr, col, val }, table, u, cut) => {
    let s = 0;
    for (let a = u; a >= 0 && cut - x[a] < H; a = prev[a]) {
      for (let k = rowPtr[a]; k < rowPtr[a + 1]; k++) { const w = col[k]; if (sid[w] === sid[a] && x[w] > cut) { const d = x[w] - x[a]; if (d < H) s += val[k] * table[(d * invStep) | 0]; } }
    }
    return s;
  };
  const closure = new Map();
  /** Hi-C support of the junction after bin u: the score lost by cutting the scaffold there. */
  const support = (u) => { const s = sid[u], cut = x[u] + lay.len[u] / 2; return (closure.get(s) ?? 0) + straddle(ds.csr, W, u, cut) - (E(sLen[s]) - E(cut) - E(sLen[s] - cut)); };
  const end = (b, right) => `${names[binCtg[b]]}:${(ori[b] > 0) === right ? binStart[b] : binEnd[b]}${ori[b] > 0 ? '+' : '-'}`;
  const nearest = (grp, from, link, cut) => { for (let a = from; a >= 0 && Math.abs(x[a] - cut) < H; a = link[a]) if (grp[a] >= 0) return a; return -1; };
  // a map agrees when both sides sit on the same group; it conflicts when they sit on different ones, unless the
  // maps are partial and either side is at the end of its map (two optical maps can simply abut)
  const verdict = ({ binGrp, binRank, grpSize, partial }, u, w, cut) => {
    const l = nearest(binGrp, u, prev, cut), r = nearest(binGrp, w, next, cut), inner = (a) => binRank[a] > 1 && binRank[a] < grpSize.get(binGrp[a]) - 2;
    return l < 0 || r < 0 ? '' : binGrp[l] === binGrp[r] ? 'agree' : !partial || (inner(l) && inner(r)) ? 'conflict' : '';
  };
  lay.scaffolds().forEach((s, k) => {
    // A cut creates two linear scaffolds. Include the score lost at the old seam once.
    const L = sLen[s], { rowPtr, col, val } = ds.csr;
    if (lay.sampled ? lay.circ[s] : L >= 2 * H) {
      let obs = 0;
      for (let a = sTail[s]; a >= 0 && L - x[a] < H; a = prev[a]) {
        for (let q = rowPtr[a]; q < rowPtr[a + 1]; q++) {
          const w = col[q], old = x[a] - x[w], d = L - old;
          if (sid[w] !== s || d >= H || d >= old) continue;
          obs += val[q] * (W[(d * invStep) | 0] - (old < H ? W[(old * invStep) | 0] : 0));
        }
      }
      const gain = obs - (model.ringE(L) - E(L));
      if (lay.circ[s]) closure.set(s, gain);
      if (lay.sampled || obs > 2 * wrap(L)) circular.push({ scaffold: k + 1, gain });
    }
    for (let u = sHead[s], p = 0; next[u] >= 0; u = next[u], p++) {
      const w = next[u];
      if (colinear(u, w)) continue;
      const cut = x[u] + lay.len[u] / 2;
      rows.push({
        type: 'join', scaffold: k + 1, bin: u, left: end(u, false), right: end(w, true),
        hic: support(u),
        links: sources.map((src) => straddle(src.bound.csr, ones, u, cut)),
        maps: sources.map((src) => (src.bound.binGrp ? verdict(src.bound, u, w, cut) : '')),
      });
    }
  });
  for (let b = 0; b + 1 < ds.n; b++) {
    if (binCtg[b] !== binCtg[b + 1] || (next[b] === b + 1 && ori[b] > 0 && ori[b + 1] > 0) || (prev[b] === b + 1 && ori[b] < 0 && ori[b + 1] < 0)) continue;
    rows.push({ type: 'break', scaffold: 0, bin: b, left: `${names[binCtg[b]]}:${binEnd[b]}`, right: `${names[binCtg[b]]}:${binStart[b + 1]}`, hic: 0, links: sources.map(() => 0), maps: sources.map(() => '') });
  }
  // Map conflicts, wherever they are: along a scaffold, a run of at least two placed bins on one group followed
  // by such a run on another (for partial maps, both away from their map's ends). A lone bin on a foreign group is
  // ignored: it is a mis-scored marker or a bin straddling a chimeric junction, not a misjoin. The cut belongs at the
  // weakest junction between the two runs, which may lie inside an input contig when that contig is chimeric.
  const cuts = new Set();
  for (const { bound: { binGrp, binRank, grpSize, partial } } of sources.filter((src) => src.bound.binGrp)) {
    const inner = (a) => binRank[a] > 1 && binRank[a] < grpSize.get(binGrp[a]) - 2;
    for (const s of lay.scaffolds()) {
      const runs = [];   // [group, first bin, last bin, count], lone bins dropped and equal neighbours merged
      for (let u = sHead[s]; u >= 0; u = next[u]) {
        if (binGrp[u] < 0) continue;
        const top = runs.at(-1);
        if (top && top[0] === binGrp[u]) { top[2] = u; top[3]++; continue; }
        if (top && top[3] < 2) runs.pop();
        const prior = runs.at(-1);
        if (prior && prior[0] === binGrp[u]) { prior[2] = u; prior[3]++; } else runs.push([binGrp[u], u, u, 1]);
      }
      if (runs.length && runs.at(-1)[3] < 2) runs.pop();
      for (let k = 1; k < runs.length; k++) {
        const from = runs[k - 1][2], to = runs[k][1];
        if (partial && !(inner(from) && inner(to))) continue;
        let best = from, low = Infinity;
        for (let a = from; a !== to; a = next[a]) { const h = support(a); if (h < low) { low = h; best = a; } }
        cuts.add(best);
      }
    }
  }
  return { rows, circular, conflicts: [...cuts] };
}

/**
 * Gap sizes from maps measured in base pairs (optical maps, a related genome): where the bins on both sides of a
 * join sit on the same map, the distance between them on the map, less the sequence they already account for, is
 * the gap. Returns gapOf(leftBin, rightBin) → bp, or 0 when no map spans the join. Genetic maps (cM) are skipped.
 */
export function gapEstimator(ds, sources, maxGap = 1e7) {
  const maps = sources.filter((s) => s.enabled && s.bound.binGpos && s.bound.stats.unit > 0.8 && s.bound.stats.unit < 1.25).map((s) => s.bound);
  return (u, w) => {
    for (const { binGrp, binGpos } of maps) {
      if (binGrp[u] < 0 || binGrp[u] !== binGrp[w]) continue;
      const est = Math.round(Math.abs(binGpos[w] - binGpos[u]) - (ds.binLen[u] + ds.binLen[w]) / 2);
      if (est >= 1 && est <= maxGap) return est;
    }
    return 0;
  };
}

/** The audit as a CSV table. */
export function auditCSV({ rows, circular }, sources) {
  const head = ['type', 'scaffold', 'left', 'right', 'hic_support', ...sources.flatMap((s) => [`${s.name}_links`, ...(s.bound.binGrp ? [`${s.name}_map`] : [])])];
  const body = rows.map((r) => [r.type, r.scaffold || '', r.left, r.right, r.type === 'join' ? r.hic.toFixed(1) : '', ...sources.flatMap((s, i) => [r.links[i].toFixed(1), ...(s.bound.binGrp ? [r.maps[i]] : [])])]);
  return [...circular.map((c) => `# scaffold_${c.scaffold} is circular (closure gain ${c.gain.toFixed(1)})`), head, ...body].map((r) => (Array.isArray(r) ? r.join(',') : r)).join('\n') + '\n';
}
