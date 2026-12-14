import { Rng } from './rng.js';
import { CooBuilder } from './sparse.js';

/**
 * Simulate a fragmented assembly with a Hi-C library and a known answer.
 * Chromosomes are cut into contigs (geometric lengths), each contig is randomly reversed, a fraction are fused
 * into chimeras, and the contig order is shuffled. Contacts follow count ~ Poisson(depth · k^alpha · b_i · b_j)
 * for bins k apart on a chromosome (b = log-normal coverage bias) plus a uniform inter-chromosomal background.
 */
export function synthesize({ chromosomes = 6, binsPerChromosome = 300, binBp = 50000, contigBins = 12, depth = 40, alpha = -1.08,
  transRate = 0.02, chimeras = 0.05, bias = 0.25, seed = 7, geneticMap = false, opticalMap = false, transcripts = false } = {}) {
  const rng = new Rng(seed), chrLen = Int32Array.from({ length: chromosomes }, () => Math.max(8, Math.round(binsPerChromosome * (0.5 + rng.f()))));
  const chrOff = new Int32Array(chromosomes + 1);
  chrLen.forEach((l, c) => { chrOff[c + 1] = chrOff[c] + l; });
  const n = chrOff[chromosomes];

  // contigs as lists of true indices, in the orientation the "assembler" reported
  let contigs = [];
  for (let c = 0; c < chromosomes; c++) {
    for (let a = chrOff[c]; a < chrOff[c + 1];) {
      const b = Math.min(chrOff[c + 1], a + 1 + Math.floor(-Math.log(1 - rng.f()) * contigBins));
      const piece = Array.from({ length: b - a }, (_, i) => a + i);
      contigs.push(rng.f() < 0.5 ? piece.reverse() : piece);
      a = b;
    }
  }
  for (let i = contigs.length - 1; i > 0; i--) { const j = rng.int(i + 1); [contigs[i], contigs[j]] = [contigs[j], contigs[i]]; }
  const fused = [];
  for (let i = 0; i < contigs.length; i++) {
    if (i + 1 < contigs.length && rng.f() < chimeras) fused.push(contigs[i].concat(contigs[++i])); else fused.push(contigs[i]);
  }
  contigs = fused;

  const toBin = new Int32Array(n), binCtg = new Int32Array(n), binStart = new Float64Array(n), binEnd = new Float64Array(n), binLen = new Float64Array(n).fill(binBp);
  const chr = new Int32Array(n), pos = new Int32Array(n), names = [], len = new Float64Array(contigs.length), b = new Float64Array(n);
  let id = 0;
  contigs.forEach((piece, ci) => {
    names.push(`ctg${String(ci + 1).padStart(5, '0')}`); len[ci] = piece.length * binBp;
    piece.forEach((g, k) => { toBin[g] = id; binCtg[id] = ci; binStart[id] = k * binBp; binEnd[id] = (k + 1) * binBp; id++; });
  });
  for (let c = 0; c < chromosomes; c++) for (let g = chrOff[c]; g < chrOff[c + 1]; g++) { chr[toBin[g]] = c; pos[toBin[g]] = g - chrOff[c]; b[g] = Math.exp(bias * rng.normal()); }

  const coo = new CooBuilder(n, 1 << 20), kDense = Math.max(1, Math.floor(Math.pow(0.05 / depth, 1 / alpha)));
  for (let c = 0; c < chromosomes; c++) {
    const L = chrLen[c], o = chrOff[c], dense = Math.min(L - 1, kDense);
    for (let k = 1; k <= dense; k++) {
      const lam = depth * Math.pow(k, alpha);
      for (let i = 0; i + k < L; i++) { const x = rng.poisson(lam * b[o + i] * b[o + i + k]); if (x) coo.push(toBin[o + i], toBin[o + i + k], x); }
    }
    // beyond kDense the matrix is sparse: draw the number of contacts, then where they fall
    const cum = new Float64Array(Math.max(0, L - 1 - dense));
    let tot = 0;
    for (let k = dense + 1; k < L; k++) cum[k - dense - 1] = tot += (L - k) * depth * Math.pow(k, alpha);
    for (let t = rng.poisson(tot); t > 0; t--) {
      const r = rng.f() * tot;
      let lo = 0, hi = cum.length - 1;
      while (lo < hi) { const mid = (lo + hi) >> 1; if (cum[mid] < r) lo = mid + 1; else hi = mid; }
      const k = lo + dense + 1, i = rng.int(L - k);
      coo.push(toBin[o + i], toBin[o + i + k], 1);
    }
  }
  let sq = 0;
  for (const l of chrLen) sq += l * l;
  for (let t = rng.poisson(transRate * (n * n - sq) / 2); t > 0;) {
    const i = rng.int(n), j = rng.int(n);
    if (chr[toBin[i]] !== chr[toBin[j]]) { coo.push(toBin[i], toBin[j], 1); t--; }
  }
  // optional extra evidence, in the same raw forms the file parsers produce
  const evidence = [], table = { names }, where = (g) => [binCtg[toBin[g]], binStart[toBin[g]] + rng.f() * binBp];
  if (geneticMap) {
    // one marker every ~4 bins; cM grows with a recombination rate that varies along the chromosome, plus scoring noise
    const raw = { type: 'map', names: table, ctg: [], pos: [], grp: [], gpos: [] };
    for (let c = 0; c < chromosomes; c++) {
      for (let g = chrOff[c], cm = 0; g < chrOff[c + 1]; g++) {
        cm += 0.05 + 0.25 * rng.f();
        if (rng.f() < 0.25) { const [ctg, pos] = where(g); raw.ctg.push(ctg); raw.pos.push(pos); raw.grp.push(c); raw.gpos.push(cm + 0.3 * rng.normal()); }
      }
    }
    evidence.push({ name: 'Simulated genetic map', kind: 'map', raw });
  }
  if (opticalMap) {
    // optical maps of ~40 bins covering about 70 % of the genome, each in an arbitrary direction
    const raw = { type: 'map', partial: true, names: table, ctg: [], pos: [], grp: [], gpos: [] };
    let id = 0;
    for (let c = 0; c < chromosomes; c++) {
      for (let g = chrOff[c]; g < chrOff[c + 1];) {
        const span = 20 + rng.int(40), end = Math.min(chrOff[c + 1], g + span), flip = rng.f() < 0.5;
        if (rng.f() < 0.7) for (let q = g; q < end; q++) { const [ctg, pos] = where(q); raw.ctg.push(ctg); raw.pos.push(pos); raw.grp.push(id); raw.gpos.push((flip ? end - q : q - g) * binBp); }
        id++; g = end;
      }
    }
    evidence.push({ name: 'Simulated optical maps', kind: 'map', raw });
  }
  if (transcripts) {
    // a transcript spans the boundary between two neighbouring bins about one time in three; 2 % of links are wrong
    const raw = { type: 'links', names: table, a: [], pa: [], b: [], pb: [], w: [] };
    for (let c = 0; c < chromosomes; c++) {
      for (let g = chrOff[c]; g + 1 < chrOff[c + 1]; g++) {
        if (rng.f() >= 0.33) continue;
        const [a, pa] = where(g), [b, pb] = where(rng.f() < 0.02 ? rng.int(n) : g + 1);
        raw.a.push(a); raw.pa.push(pa); raw.b.push(b); raw.pb.push(pb); raw.w.push(1);
      }
    }
    evidence.push({ name: 'Simulated transcripts', kind: 'links', raw });
  }
  return {
    evidence,
    contigs: { names, len }, n, binCtg, binStart, binEnd, binLen, csr: coo.toCSR(), weak: new Uint8Array(n),
    truth: { chr, pos, chromosomes, span: chrLen }, meta: { format: 'synthetic', records: 0 },
  };
}

/** Bin-adjacency precision / recall of a layout snapshot against the simulated truth. */
export function accuracy(truth, { order, counts }) {
  const { chr, pos, chromosomes } = truth;
  let ok = 0, adj = 0, misjoins = 0;
  for (let s = 0, a = 0; s < counts.length; a += counts[s++]) {
    for (let i = a + 1; i < a + counts[s]; i++) {
      const u = order[i - 1], w = order[i];
      adj++;
      if (chr[u] !== chr[w]) misjoins++; else if (Math.abs(pos[u] - pos[w]) === 1) ok++;
    }
  }
  const precision = adj ? ok / adj : 1, recall = ok / (order.length - chromosomes);
  return { precision, recall, f1: precision + recall ? 2 * precision * recall / (precision + recall) : 0, misjoins };
}
