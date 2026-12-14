/** Marks a scaffold boundary inside an encoded configuration. */
export const SEP = 127;
/** Added to a piece index to request reverse-complement placement. */
export const FLIP = 8;

/**
 * The assembly state: every bin sits in exactly one scaffold, scaffolds are doubly-linked lists of oriented bins.
 * `x` caches each bin's midpoint coordinate (bp from its scaffold's start) so distances are O(1).
 */
export class Layout {
  constructor(ds, explode = false) {
    const n = this.n = ds.n;
    this.len = ds.binLen;
    this.next = new Int32Array(n); this.prev = new Int32Array(n);
    this.ori = new Int8Array(n).fill(1); this.sid = new Int32Array(n); this.x = new Float64Array(n);
    this.sHead = new Int32Array(n); this.sTail = new Int32Array(n); this.sCount = new Int32Array(n); this.sLen = new Float64Array(n);
    this.circ = new Uint8Array(n); this.sampled = false;
    this.free = new Int32Array(n); this.nFree = 0; this.nScaf = 0;
    this.buf = new Int32Array(n);
    this.pOff = new Int32Array(8); this.pCnt = new Int32Array(8);
    for (let i = n - 1; i >= 0; i--) this.free[this.nFree++] = i;
    for (let a = 0; a < n;) {
      let b = a + 1;
      if (!explode) while (b < n && ds.binCtg[b] === ds.binCtg[a]) b++;
      for (let i = a; i < b; i++) this.buf[i - a] = i;
      this._write(this.buf, 0, b - a, false, this._open());
      this._close();
      a = b;
    }
  }

  _open() {
    const s = this.cur = this.free[--this.nFree];
    this.circ[s] = 0; this.nScaf++; this.last = -1; this.cursor = 0; this.sCount[s] = 0;
    return s;
  }

  /** Append buf[off, off+cnt) (reversed and re-oriented if `flip`) to the scaffold being built. */
  _write(buf, off, cnt, flip, s) {
    const { next, prev, ori, sid, x, len } = this;
    let { last, cursor } = this;
    for (let k = 0; k < cnt; k++) {
      const b = buf[flip ? off + cnt - 1 - k : off + k];
      if (flip) ori[b] = -ori[b];
      prev[b] = last;
      if (last >= 0) next[last] = b; else this.sHead[s] = b;
      x[b] = cursor + len[b] / 2; cursor += len[b]; sid[b] = s; last = b;
    }
    this.last = last; this.cursor = cursor; this.sCount[s] += cnt;
  }

  _close() {
    const s = this.cur;
    this.next[this.last] = -1; this.sTail[s] = this.last; this.sLen[s] = this.cursor;
  }

  /**
   * Re-assemble pieces into new scaffolds. `head`/`tail` delimit each piece in current scaffold direction
   * (negative = empty piece); `cfg[0, cfgLen)` lists piece indices (+FLIP to reverse) with SEP between scaffolds;
   * `s1`, `s2` are the scaffold ids being consumed (s2 < 0 if only one). Cost is linear in the bins touched.
   */
  apply(head, tail, nPieces, cfg, cfgLen, s1, s2) {
    const { buf, next, pOff, pCnt } = this;
    let w = 0;
    for (let p = 0; p < nPieces; p++) {
      pOff[p] = w;
      if (head[p] >= 0 && tail[p] >= 0) for (let b = head[p]; ; b = next[b]) { buf[w++] = b; if (b === tail[p]) break; }
      pCnt[p] = w - pOff[p];
    }
    this.free[this.nFree++] = s1; this.nScaf--;
    if (s2 >= 0) { this.free[this.nFree++] = s2; this.nScaf--; }
    let open = false;
    for (let k = 0; k <= cfgLen; k++) {
      const c = k < cfgLen ? cfg[k] : SEP;
      if (c === SEP) { if (open) this._close(); open = false; continue; }
      const p = c & 7;
      if (!pCnt[p]) continue;
      if (!open) { this._open(); open = true; }
      this._write(buf, pOff[p], pCnt[p], c >= FLIP, this.cur);
    }
  }

  /** Physical separation on one scaffold. The list itself always stays linear. */
  distance(a, b) {
    const d = Math.abs(this.x[a] - this.x[b]), s = this.sid[a];
    return this.circ[s] ? Math.min(d, this.sLen[s] - d) : d;
  }

  /** Visit each pair once, including short arcs across the seam. */
  pairsWithin(s, H, visit) {
    const L = this.sLen[s];
    for (let a = this.sHead[s]; a >= 0; a = this.next[a]) {
      for (let b = this.next[a]; b >= 0; b = this.next[b]) {
        const d = this.x[b] - this.x[a];
        if (d >= H || (this.circ[s] && d > L / 2)) break;
        visit(a, b, d);
      }
      if (this.circ[s] && this.x[a] < H) {
        for (let b = this.sTail[s]; b !== a; b = this.prev[b]) {
          const d = L - this.x[b] + this.x[a];
          if (d >= H || d >= L / 2) break;
          visit(a, b, d);
        }
      }
    }
  }

  /** Scaffold ids, longest first. */
  scaffolds() {
    const { n, sid, sHead, sLen } = this, seen = new Uint8Array(n), ids = [];
    for (let i = 0; i < n; i++) if (!seen[sid[i]]) { seen[sid[i]] = 1; ids.push(sid[i]); }
    return ids.sort((a, b) => sLen[b] - sLen[a] || sHead[a] - sHead[b]);
  }

  /** Flat display order (longest scaffold first) with per-scaffold bin counts, plus summary statistics. */
  snapshot() {
    const { n, next, ori, sHead, sCount, sLen } = this, ids = this.scaffolds();
    const order = new Int32Array(n), oris = new Int8Array(n), counts = new Int32Array(ids.length);
    let w = 0, total = 0, acc = 0, n50 = 0;
    ids.forEach((s, k) => {
      counts[k] = sCount[s]; total += sLen[s];
      for (let b = sHead[s]; b >= 0; b = next[b]) { order[w] = b; oris[w++] = ori[b]; }
    });
    for (const s of ids) if ((acc += sLen[s]) >= total / 2) { n50 = sLen[s]; break; }
    return { order, oris, counts, circular: Uint8Array.from(ids, s => this.circ[s]), sampled: this.sampled, n50, longest: sLen[ids[0]], total };
  }

  /** Serialise to plain arrays (for sessions) and back. */
  toJSON() { const { order, oris, counts, circular, sampled } = this.snapshot(); return { circular: Array.from(circular), sampled, order: Array.from(order), oris: Array.from(oris), counts: Array.from(counts) }; }

  restore({ order, oris, counts, circular, sampled }) {
    this.sampled = !!sampled;
    this.nFree = 0; this.nScaf = 0;
    for (let i = this.n - 1; i >= 0; i--) this.free[this.nFree++] = i;
    for (let k = 0, a = 0; k < counts.length; a += counts[k++]) {
      for (let i = 0; i < counts[k]; i++) { this.buf[i] = order[a + i]; this.ori[order[a + i]] = oris[a + i]; }
      this._write(this.buf, 0, counts[k], false, this._open());
      this._close();
      this.circ[this.cur] = counts[k] >= 3 && circular?.[k] ? 1 : 0;
    }
  }
}
