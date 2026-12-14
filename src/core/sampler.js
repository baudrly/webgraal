import { SEP, FLIP as F } from './layout.js';
import { kernel } from './evidence.js';

export const MOVE_TYPES = ['flip', 'eject', 'split', 'insert', 'join', 'move', 'invert', 'close', 'open'];
const cfg = (type, ...codes) => ({ type, codes: Int8Array.from(codes) });

// Every proposal re-concatenates a handful of pieces cut around the focal bin A and next to a candidate B.
// SOLO   pieces: 0 = left of A, 1 = A, 2 = right of A
const CUR_SOLO = cfg(-1, 0, 1, 2);
const SOLO = [cfg(0, 0, 1 + F, 2), cfg(1, 0, 2, SEP, 1), cfg(2, 0, SEP, 1, 2), cfg(2, 0, 1, SEP, 2)];
// INTER  pieces: 0, 1, 2 as above; 3 / 4 = B's scaffold left / right of the cut beside B
const CUR_INTER = cfg(-1, 0, 1, 2, SEP, 3, 4);
const INTER = [
  cfg(3, 0, 2, SEP, 3, 1, 4), cfg(3, 0, 2, SEP, 3, 1 + F, 4),                 // move A into the cut, either strand
  cfg(4, 0, 4, SEP, 3, 1, 2), cfg(4, 0, 3 + F, SEP, 2 + F, 1 + F, 4),         // exchange arms, breaking left of A
  cfg(4, 0, 1, 4, SEP, 3, 2), cfg(4, 0, 1, 3 + F, SEP, 2 + F, 4),             // exchange arms, breaking right of A
];
// INTRA  B downstream of A: 0 = left of A, 1 = A, 2 = between, 3 = beyond the cut
//        B upstream of A:   0 = before the cut, 1 = between, 2 = A, 3 = right of A
const CUR_INTRA = cfg(-1, 0, 1, 2, 3);
const INTRA_DOWN = [cfg(5, 0, 2, 1, 3), cfg(5, 0, 2, 1 + F, 3), cfg(6, 0, 2 + F, 1 + F, 3), cfg(6, 0, 1, 2 + F, 3)];
const INTRA_UP = [cfg(5, 0, 2, 1, 3), cfg(5, 0, 2 + F, 1, 3), cfg(6, 0, 2 + F, 1 + F, 3), cfg(6, 0, 1 + F, 2, 3)];
// ENDS   pieces: 0 = A's whole scaffold, 1 = B's whole scaffold, joined end to end in the four possible ways
const CUR_ENDS = cfg(-1, 0, SEP, 1);
const ENDS = [cfg(4, 0, 1), cfg(4, 0, 1 + F), cfg(4, 0 + F, 1), cfg(4, 1, 0)];
const SETS = [SOLO, INTER, INTRA_DOWN, INTRA_UP, ENDS];
const MAX_QUIET = 3;

/** For each bin, its `m` strongest partners by coverage-normalised contact count (descending). */
export function buildCandidates(ds, m) {
  const { n, weak, csr: { rowPtr, col, val } } = ds, cov = new Float64Array(n), cand = new Int32Array(n * m).fill(-1), sc = new Float64Array(m);
  for (let u = 0; u < n; u++) { let s = 0; for (let k = rowPtr[u], e = rowPtr[u + 1]; k < e; k++) s += val[k]; cov[u] = Math.sqrt(s) || 1; }
  for (let u = 0; u < n; u++) {
    if (weak[u]) continue;
    const base = u * m;
    let cnt = 0;
    for (let k = rowPtr[u], e = rowPtr[u + 1]; k < e; k++) {
      const w = col[k], s = val[k] / cov[w];
      if (weak[w] || (cnt === m && s <= sc[m - 1])) continue;
      let p = cnt < m ? cnt++ : m - 1;
      for (; p > 0 && sc[p - 1] < s; p--) { sc[p] = sc[p - 1]; cand[base + p] = cand[base + p - 1]; }
      sc[p] = s; cand[base + p] = w;
    }
  }
  return cand;
}

/**
 * Heat-bath sampler over local rearrangements.
 *
 * Upstream instaGRAAL re-evaluated the likelihood of the affected contigs over every pixel on the GPU for each
 * trial structure. Here a proposal only changes distances between bins that lie within the model horizon of a
 * cut point, so its exact score change is a sum over the few hundred pixels joining those windows. That is
 * gathered once per focal bin and reused by all proposals.
 */
export class Sampler {
  constructor(ds, lay, cand, candPerBin, seedRng) {
    const n = ds.n;
    Object.assign(this, { ds, lay, cand, candPerBin, rng: seedRng, score: 0, epoch: 0, nU: 0, nPix: 0, nSub: 0, nMask: 0, ev: null, K: null, ea: null, nEv: 0, nEvSub: 0, labels: [], nConf: 0 });
    this.lbl = new Int32Array(n); this.ca = new Int32Array(256); this.cb = new Int32Array(256); this.cw = new Float32Array(256);
    this.stamp = new Int32Array(n); this.loc = new Int32Array(n); this.quiet = new Uint8Array(n);
    this.uBin = new Int32Array(n); this.uBits = new Int32Array(n); this.uPiece = new Int8Array(n);
    this.uOff = new Float64Array(n); this.uX = new Float64Array(n); this.mIdx = new Int32Array(n);
    this.ivLo = new Int32Array(n); this.ivHi = new Int32Array(n); this.nIv = 0;
    this._growPix(4096);
    this.pHead = new Int32Array(8); this.pTail = new Int32Array(8); this.pS = new Int32Array(8);
    this.pLo = new Float64Array(8); this.pHi = new Float64Array(8); this.cA = new Float64Array(8); this.cB = new Float64Array(8);
    this.cs = new Int32Array(30);
    const maxProps = 4 + 30 * 16;
    this.prD = new Float64Array(maxProps); this.prB = new Int32Array(maxProps); this.prMeta = new Uint8Array(maxProps);
    this.accepted = new Uint32Array(MOVE_TYPES.length);
    this.steps = 0;
  }

  setModel(model) { this.model = model; this.K = (this.ev || this.labels.length) ? kernel(model) : null; }

  /**
   * Install chromosome labels from complete maps: [{ grp: Int32Array (group per bin, -1 = unplaced), w }].
   * Two bins of one scaffold that carry different groups and lie within the horizon cost w × the closeness
   * kernel, so a map can veto a fusion while sampling instead of only being consulted afterwards.
   */
  setLabels(labels) { this.labels = labels; if (this.model) this.setModel(this.model); }

  /** Total conflict penalty of the current layout (≤ 0); the incremental counterpart lives in _select and _eval. */
  conflictScore() {
    const { lay, K } = this, { x, next, sHead } = lay, { H, invStep } = this.model, seen = this.lbl;
    let pen = 0;
    for (const { grp, w } of this.labels) {
      for (const s of lay.scaffolds()) {
        if (lay.circ[s]) {
          lay.pairsWithin(s, H, (u, v, d) => {
            if (grp[u] >= 0 && grp[v] >= 0 && grp[u] !== grp[v]) pen += w * K[(d * invStep) | 0];
          });
          continue;
        }
        // sliding window of the labelled bins within the horizon behind the walker
        for (let u = sHead[s], lo = 0, hi = 0; u >= 0; u = next[u]) {
          if (grp[u] < 0) continue;
          while (lo < hi && x[u] - x[seen[lo]] >= H) lo++;
          for (let k = lo; k < hi; k++) if (grp[seen[k]] !== grp[u]) pen += w * K[((x[u] - x[seen[k]]) * invStep) | 0];
          seen[hi++] = u;
        }
      }
    }
    return -pen;
  }

  /** Install the combined evidence matrix (or null); it is scored with the closeness kernel next to Hi-C. */
  setEvidence(csr) {
    this.ev = csr; this.K = csr && this.model && kernel(this.model);
    if (csr && !this.ea) { const cap = 1024; Object.assign(this, { ea: new Int32Array(cap), eb: new Int32Array(cap), ew: new Float32Array(cap), eg: new Float32Array(cap), fa: new Int32Array(cap), fb: new Int32Array(cap), fw: new Float32Array(cap), fg: new Float32Array(cap) }); }
  }

  _growPix(cap) {
    const pa = new Int32Array(cap), pb = new Int32Array(cap), pv = new Float32Array(cap);
    if (this.nPix) { pa.set(this.pa.subarray(0, this.nPix)); pb.set(this.pb.subarray(0, this.nPix)); pv.set(this.pv.subarray(0, this.nPix)); }
    this.pa = pa; this.pb = pb; this.pv = pv;
    this.sa = new Int32Array(cap); this.sb = new Int32Array(cap); this.sv = new Float32Array(cap);
  }

  /** Tag every bin of `start`'s scaffold whose midpoint lies in (lo, hi) with `bit`. */
  _window(start, lo, hi, bit) {
    const { stamp, loc, uBin, uBits, ivLo, ivHi, epoch } = this, { x, prev, next } = this.lay;
    for (let dir = 0; dir < 2; dir++) {
      const link = dir ? next : prev;
      let iv = -1;   // index of the id interval being extended; windows are mostly runs of original contigs
      for (let u = dir ? next[start] : start; u >= 0 && x[u] > lo && x[u] < hi; u = link[u]) {
        if (stamp[u] === epoch) { uBits[loc[u]] |= bit; iv = -1; continue; }
        stamp[u] = epoch; loc[u] = this.nU; uBin[this.nU] = u; uBits[this.nU++] = bit;
        if (iv >= 0 && u === ivHi[iv] + 1) ivHi[iv] = u;
        else if (iv >= 0 && u === ivLo[iv] - 1) ivLo[iv] = u;
        else { iv = this.nIv++; ivLo[iv] = ivHi[iv] = u; }
      }
    }
  }

  /** Describe the pieces for focal bin A, candidate B and cut side sigma (kind: 0 solo, 1 inter, 2 intra-down, 3 intra-up, 4 whole scaffolds). */
  _pieces(kind, A, B, sigma) {
    const { pHead, pTail, pS, pLo, pHi } = this, { x, len, sid, next, prev, sHead, sTail, sLen } = this.lay;
    const X = sid[A], a0 = x[A] - len[A] / 2, a1 = x[A] + len[A] / 2;
    const set = (p, s, h, t, lo, hi) => { pS[p] = s; pHead[p] = h; pTail[p] = t; pLo[p] = lo; pHi[p] = hi; };
    if (kind === 4) { const Y = sid[B]; set(0, X, sHead[X], sTail[X], 0, sLen[X]); set(1, Y, sHead[Y], sTail[Y], 0, sLen[Y]); return 2; }
    if (kind < 2) {
      set(0, X, sHead[X], prev[A], 0, a0); set(1, X, A, A, a0, a1); set(2, X, next[A], sTail[X], a1, sLen[X]);
      if (kind === 0) return 3;
      const Y = sid[B], q = x[B] + (sigma ? len[B] / 2 : -len[B] / 2);
      set(3, Y, sHead[Y], sigma ? B : prev[B], 0, q); set(4, Y, sigma ? next[B] : B, sTail[Y], q, sLen[Y]);
      return 5;
    }
    const q = x[B] + (sigma ? len[B] / 2 : -len[B] / 2), lastBefore = sigma ? B : prev[B], firstAfter = sigma ? next[B] : B;
    if (kind === 2) {
      set(0, X, sHead[X], prev[A], 0, a0); set(1, X, A, A, a0, a1); set(2, X, next[A], lastBefore, a1, q); set(3, X, firstAfter, sTail[X], q, sLen[X]);
    } else {
      set(0, X, sHead[X], lastBefore, 0, q); set(1, X, firstAfter, prev[A], q, a0); set(2, X, A, A, a0, a1); set(3, X, next[A], sTail[X], a1, sLen[X]);
    }
    return 4;
  }

  /** Restrict the gathered bins and pixels to those tagged with `mask` and locate each bin inside its piece. */
  _select(mask, nPieces, toggle = false) {
    // Opening a ring also changes distances inside the piece spanning the seam.
    this.other = this.pS[nPieces - 1];
    this.wrapped = toggle || this.lay.circ[this.pS[0]] || this.lay.circ[this.pS[nPieces - 1]];
    const { uBin, uBits, uPiece, uOff, mIdx, pS, pLo, pHi, pa, pb, pv, sa, sb, sv } = this, { x, sid } = this.lay;
    let nm = 0, ns = 0;
    for (let a = 0; a < this.nU; a++) {
      if (!(uBits[a] & mask)) continue;
      const u = uBin[a], xu = x[u], su = sid[u];
      let p = 0;
      while (p < nPieces && !(pS[p] === su && xu > pLo[p] && xu < pHi[p])) p++;
      uPiece[a] = p; uOff[a] = xu - pLo[p]; mIdx[nm++] = a;
    }
    // Linear moves preserve within-piece distances. Ring openings can change them.
    for (let i = 0; i < this.nPix; i++) {
      const a = pa[i], b = pb[i];
      if ((uBits[a] & mask) && (uBits[b] & mask) && (this.wrapped || uPiece[a] !== uPiece[b])) { sa[ns] = a; sb[ns] = b; sv[ns++] = pv[i]; }
    }
    let ne = 0;
    for (let i = 0; i < this.nEv; i++) {
      const a = this.ea[i], b = this.eb[i];
      if ((uBits[a] & mask) && (uBits[b] & mask) && (this.wrapped || uPiece[a] !== uPiece[b])) { this.fa[ne] = a; this.fb[ne] = b; this.fg[ne] = this.eg[i]; this.fw[ne++] = this.ew[i]; }
    }
    // Keep label conflicts whose cost a proposal can change.
    let nc = 0;
    for (const { grp, w } of this.labels) {
      const lbl = this.lbl;
      let nl = 0, first = -1, mixed = false;
      for (let i = 0; i < nm; i++) { const g = grp[uBin[mIdx[i]]]; if (g < 0) continue; lbl[nl++] = mIdx[i]; if (first < 0) first = g; else if (g !== first) mixed = true; }
      if (!mixed) continue;
      if (nc + nl * nl / 2 > this.ca.length) {
        const grow = (old) => { const next = new old.constructor(2 * (nc + nl * nl)); next.set(old.subarray(0, nc)); return next; };
        this.ca = grow(this.ca); this.cb = grow(this.cb); this.cw = grow(this.cw);
      }
      for (let i = 0; i < nl; i++) for (let j = i + 1; j < nl; j++) {
        const a = lbl[i], b = lbl[j];
        if (grp[uBin[a]] !== grp[uBin[b]] && (this.wrapped || uPiece[a] !== uPiece[b])) { this.ca[nc] = a; this.cb[nc] = b; this.cw[nc++] = w; }
      }
    }
    this.nMask = nm; this.nSub = ns; this.nEvSub = ne; this.nConf = nc;
  }

  /** Score (observed gain minus expected penalty) of one configuration over the selected window. */
  _eval(codes, current = false, ring = 0) {
    const { cA, cB, pLo, pHi, uPiece, uOff, uX, mIdx, sa, sb, sv } = this, { W, H, invStep, E } = this.model;
    let cursor = 0, group = 0, pen = 0;
    for (let k = 0; k < codes.length; k++) {
      const c = codes[k];
      if (c === SEP) { if (group > 0) pen += E(group); cursor += H + 1; group = 0; continue; }
      const p = c & 7, L = pHi[p] - pLo[p];
      if (c >= F) { cA[p] = cursor + L; cB[p] = -1; } else { cA[p] = cursor; cB[p] = 1; }
      cursor += L; group += L;
    }
    if (group > 0) pen += E(group);
    const { lay, uBin } = this;
    if (current && this.wrapped) {
      const a = this.pS[0], b = this.other;
      for (const s of a === b ? [a] : [a, b]) if (lay.circ[s]) pen += this.model.ringE(lay.sLen[s]) - E(lay.sLen[s]);
    } else if (ring) pen = this.model.ringE(ring);
    const dist = (a, b) => {
      if (current && this.wrapped) {
        const u = uBin[a], v = uBin[b];
        return lay.sid[u] === lay.sid[v] ? lay.distance(u, v) : H;
      }
      const d = Math.abs(uX[a] - uX[b]);
      return ring ? Math.min(d, ring - d) : d;
    };
    for (let i = 0; i < this.nMask; i++) { const a = mIdx[i], p = uPiece[a]; uX[a] = cA[p] + cB[p] * uOff[a]; }
    let s = 0;
    for (let i = 0, ns = this.nSub; i < ns; i++) {
      const d = dist(sa[i], sb[i]);
      if (d < H) s += sv[i] * W[(d * invStep) | 0];
    }
    // evidence links: closeness beyond the distance the evidence itself expects earns nothing more
    for (let i = 0, ne = this.nEvSub, { fa, fb, fw, fg, K } = this; i < ne; i++) {
      const d = dist(fa[i], fb[i]);
      if (d < H) { const e = d - fg[i]; s += fw[i] * K[e > 0 ? (e * invStep) | 0 : 0]; }
    }
    for (let i = 0, nc = this.nConf, { ca, cb, cw, K } = this; i < nc; i++) {
      const d = dist(ca[i], cb[i]);
      if (d < H) s -= cw[i] * K[(d * invStep) | 0];
    }
    return s - pen;
  }

  /** Collect the Hi-C pixels and evidence links that join two gathered bins. */
  _gather() {
    const { stamp, loc, uBin, ev } = this, { rowPtr, col, val } = this.ds.csr;
    // pixels joining two gathered bins: scan short rows, bisect long ones on the id intervals
    let np = 0;
    const { ivLo, ivHi, nIv } = this, bisectAbove = 12 * nIv;
    for (let a = 0, epoch = this.epoch; a < this.nU; a++) {
      const u = uBin[a], s = rowPtr[u], e = rowPtr[u + 1];
      if (np + Math.min(e - s, this.nU) > this.pa.length) { this.nPix = np; this._growPix(2 * (np + this.nU)); }
      const { pa, pb, pv } = this;
      if (e - s <= bisectAbove) {
        for (let k = s; k < e; k++) {
          const w = col[k];
          if (stamp[w] === epoch && loc[w] > a) { pa[np] = a; pb[np] = loc[w]; pv[np++] = val[k]; }
        }
      } else {
        for (let i = 0; i < nIv; i++) {
          let lo = s, hi = e;
          const first = ivLo[i], last = ivHi[i];
          while (lo < hi) { const mid = (lo + hi) >>> 1; if (col[mid] < first) lo = mid + 1; else hi = mid; }
          for (let w; lo < e && (w = col[lo]) <= last; lo++) if (loc[w] > a) { pa[np] = a; pb[np] = loc[w]; pv[np++] = val[lo]; }
        }
      }
    }
    this.nPix = np;
    let ne = 0;
    if (ev) {
      for (let a = 0, epoch = this.epoch, halfH = this.model.H / 2; a < this.nU; a++) {
        const u = uBin[a], s = ev.rowPtr[u], e = ev.rowPtr[u + 1];
        if (ne + e - s > this.ea.length) {
          const grow = (old) => { const next = new old.constructor(2 * (ne + e - s)); next.set(old.subarray(0, ne)); return next; };
          this.ea = grow(this.ea); this.eb = grow(this.eb); this.ew = grow(this.ew); this.eg = grow(this.eg);
          this.fa = new Int32Array(this.ea.length); this.fb = new Int32Array(this.ea.length); this.fw = new Float32Array(this.ea.length); this.fg = new Float32Array(this.ea.length);
        }
        for (let k = s; k < e; k++) { const w = ev.col[k]; if (stamp[w] === epoch && loc[w] > a) { this.ea[ne] = a; this.eb[ne] = loc[w]; this.eg[ne] = Math.min(ev.gap[k], halfH); this.ew[ne++] = ev.val[k]; } }
      }
    }
    this.nEv = ne;
  }

  /** Gibbs update of each scaffold topology using the two end windows. */
  topology(T, enabled = true) {
    const { lay: l, model: { H } } = this;
    l.sampled = enabled;
    for (const s of l.scaffolds()) {
      if (l.sCount[s] < 3 || (!enabled && !l.circ[s])) continue;
      const a = l.sHead[s], L = l.sLen[s];
      this.epoch++; this.nU = this.nIv = 0;
      this._ends(s, H, 1);
      this._gather();
      this._select(1, this._pieces(0, a, -1, 0), true);
      const delta = this._eval(CUR_SOLO.codes, false, L) - this._eval(CUR_SOLO.codes);
      const closed = +(enabled && (T > 0 ? this.rng.f() < 1 / (1 + Math.exp(-delta / T)) : delta > 0));
      if (closed !== l.circ[s]) {
        this.score += closed ? delta : -delta;
        this.accepted[closed ? 7 : 8]++;
        l.circ[s] = closed;
        for (let b = a; b >= 0; b = l.next[b]) this.quiet[b] = 0;
      }
    }
  }

  _ends(s, radius, bit) {
    const { sHead, sTail, sLen } = this.lay;
    this._window(sHead[s], -1, radius, bit);
    this._window(sTail[s], sLen[s] - radius, sLen[s] + 1, bit);
  }

  /** One heat-bath update centred on bin A at temperature T (T = 0 is greedy). Returns the accepted move type or -1. */
  step(A, nCand, T) {
    const { lay, cand, candPerBin, cs, rng, prD, prB, prMeta } = this, { x, len, sid, next, prev, sHead, sTail, sLen } = lay;
    const R = this.model.H + len[A], X = sid[A];
    this.steps++;
    // candidates: the strongest partner always, the rest drawn without replacement from the top list
    let nc = 0;
    while (nc < candPerBin && cand[A * candPerBin + nc] >= 0) { cs[nc] = cand[A * candPerBin + nc]; nc++; }
    if (nc > nCand) { for (let i = 1; i < nCand; i++) { const j = i + rng.int(nc - i), t = cs[i]; cs[i] = cs[j]; cs[j] = t; } nc = nCand; }

    const ev = this.ev, nHic = nc;
    if (ev) {
      // up to two evidence partners join the candidates, so links can propose joins Hi-C alone would not try
      const s0 = ev.rowPtr[A], deg = ev.rowPtr[A + 1] - s0;
      for (let t = 0, start = deg ? rng.int(deg) : 0; t < Math.min(2, deg); t++) {
        const B = ev.col[s0 + (start + t) % deg];
        if (!this.ds.weak[B] && cs.subarray(0, nc).indexOf(B) < 0) cs[nc++] = B;
      }
    }
    this.epoch++; this.nU = 0; this.nIv = 0;
    if (lay.circ[X]) this._ends(X, R, 1);
    this._window(A, x[A] - len[A] / 2 - R, x[A] + len[A] / 2 + R, 1);
    for (let c = 0; c < nc; c++) { const B = cs[c], h = len[B] / 2 + R; if (lay.circ[sid[B]]) this._ends(sid[B], R, 2 << c); this._window(B, x[B] - h, x[B] + h, 2 << c); }
    this._gather();

    let n = 0, best = 0;
    const tryAll = (kind, B, sigma, current) => {
      const base = this._eval(current.codes, true), set = SETS[kind];
      for (let i = 0; i < set.length; i++) {
        const keepRing = lay.circ[X] && (kind === 2 || kind === 3 || set[i].type === 0);
        const d = this._eval(set[i].codes, false, keepRing ? sLen[X] : 0) - base;
        prD[n] = d; prB[n] = B; prMeta[n++] = kind | (sigma << 3) | (i << 4);
        if (d > best) best = d;
      }
    };
    this._select(1, this._pieces(0, A, -1, 0));
    tryAll(0, -1, 0, CUR_SOLO);
    for (let c = 0; c < nc; c++) {
      const B = cs[c], mask = 1 | (2 << c);
      if (sid[B] !== X) {
        for (let sigma = 0; sigma < 2; sigma++) { this._select(mask, this._pieces(1, A, B, sigma)); tryAll(1, B, sigma, CUR_INTER); }
      } else {
        const kind = x[B] > x[A] ? 2 : 3;
        for (let sigma = 0; sigma < 2; sigma++) {
          if (kind === 2 ? !sigma && B === next[A] : sigma && B === prev[A]) continue;   // nothing between A and the cut
          this._select(mask, this._pieces(kind, A, B, sigma)); tryAll(kind, B, sigma, CUR_INTRA);
        }
      }
    }

    // whole-scaffold joins with the strongest Hi-C partner and with the evidence partners: the move that satisfies
    // a link between two contig interiors without tearing a bin out of its contig
    for (let c = 0; c < nc; c = c ? c + 1 : Math.max(1, nHic)) {
      const B = cs[c], Y = sid[B];
      if (Y === X) continue;
      this.epoch++; this.nU = 0; this.nIv = 0;
      for (const s of [X, Y]) { this._window(sHead[s], -1, R, 1); this._window(sTail[s], sLen[s] - R, sLen[s] + 1, 1); }
      this._gather();
      this._select(1, this._pieces(4, A, B, 0));
      tryAll(4, B, 0, CUR_ENDS);
    }

    // heat-bath choice among {stay} ∪ proposals
    let pick = -1;
    if (T > 0) {
      let z = Math.exp(-best / T);
      for (let i = 0; i < n; i++) z += Math.exp((prD[i] - best) / T);
      let r = rng.f() * z - Math.exp(-best / T);
      for (let i = 0; i < n && r >= 0; i++) if ((r -= Math.exp((prD[i] - best) / T)) < 0) pick = i;
    } else if (best > 0) {
      for (let i = 0; i < n; i++) if (prD[i] === best) { pick = i; break; }
    }
    if (pick < 0 || prD[pick] === 0) { if (this.quiet[A] < MAX_QUIET) this.quiet[A]++; return -1; }

    const kind = prMeta[pick] & 7, B = prB[pick], move = SETS[kind][prMeta[pick] >> 4], nPieces = this._pieces(kind, A, B, (prMeta[pick] >> 3) & 1);
    const keepRing = lay.circ[X] && (kind === 2 || kind === 3 || move.type === 0);
    lay.apply(this.pHead, this.pTail, nPieces, move.codes, move.codes.length, X, kind === 1 || kind === 4 ? sid[B] : -1);
    if (keepRing) lay.circ[sid[A]] = 1;
    this.score += prD[pick];
    this.accepted[move.type]++;
    for (const b of B < 0 ? [A] : [A, B]) {
      for (let u = b, k = 0; u >= 0 && k < 3; u = prev[u], k++) this.quiet[u] = 0;
      for (let u = next[b], k = 0; u >= 0 && k < 2; u = next[u], k++) this.quiet[u] = 0;
    }
    return move.type;
  }
}
