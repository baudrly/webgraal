/**
 * Streaming builder for a symmetric sparse count matrix.
 * Entries are stored canonically (i < j); duplicates are merged by periodic in-place compaction
 * (two stable counting-sort passes, O(nnz + n)), so peak memory tracks the number of distinct pixels,
 * not the number of input records.
 */
export class CooBuilder {
  constructor(n, capacity = 1 << 16) {
    this.n = n;
    this.size = 0;
    this.sorted = true;
    this._alloc(capacity);
  }

  _alloc(capacity) {
    const i = new Int32Array(capacity), j = new Int32Array(capacity), v = new Float32Array(capacity);
    if (this.size) { i.set(this.i.subarray(0, this.size)); j.set(this.j.subarray(0, this.size)); v.set(this.v.subarray(0, this.size)); }
    this.i = i; this.j = j; this.v = v; this.capacity = capacity;
  }

  /** Add `count` contacts between bins a and b (self-contacts carry no layout information and are dropped). */
  push(a, b, count) {
    if (a === b) return;
    if (this.size === this.capacity) {
      const before = this.size;
      this.compact();
      if (this.size > before >> 1) this._alloc(this.capacity * 2);
    }
    const k = this.size++;
    if (a < b) { this.i[k] = a; this.j[k] = b; } else { this.i[k] = b; this.j[k] = a; }
    this.v[k] = count;
    this.sorted = false;
  }

  /** Sort by (i, j) and merge duplicate pixels. */
  compact() {
    if (this.sorted) return;
    const { n, size } = this;
    const ti = new Int32Array(size), tj = new Int32Array(size), tv = new Float32Array(size);
    const cnt = new Uint32Array(n + 1);
    const pass = (key, si, sj, sv, di, dj, dv) => {
      cnt.fill(0);
      for (let k = 0; k < size; k++) cnt[key[k] + 1]++;
      for (let r = 0; r < n; r++) cnt[r + 1] += cnt[r];
      for (let k = 0; k < size; k++) { const p = cnt[key[k]]++; di[p] = si[k]; dj[p] = sj[k]; dv[p] = sv[k]; }
    };
    pass(this.j, this.i, this.j, this.v, ti, tj, tv);
    pass(ti, ti, tj, tv, this.i, this.j, this.v);
    const { i, j, v } = this;
    let w = -1, li = -1, lj = -1;
    for (let k = 0; k < size; k++) {
      if (i[k] === li && j[k] === lj) v[w] += v[k];
      else { w++; li = i[w] = i[k]; lj = j[w] = j[k]; v[w] = v[k]; }
    }
    this.size = w + 1;
    this.sorted = true;
  }

  /** Symmetric CSR with ascending column indices in every row. Consumes the builder's ordering. */
  toCSR() {
    this.compact();
    const { n, size, i, j, v } = this;
    const rowPtr = new Uint32Array(n + 1);
    for (let k = 0; k < size; k++) { rowPtr[i[k] + 1]++; rowPtr[j[k] + 1]++; }
    for (let r = 0; r < n; r++) rowPtr[r + 1] += rowPtr[r];
    const col = new Int32Array(2 * size), val = new Float32Array(2 * size), cur = rowPtr.slice(0, n);
    for (let k = 0; k < size; k++) { const p = cur[j[k]]++; col[p] = i[k]; val[p] = v[k]; }
    for (let k = 0; k < size; k++) { const p = cur[i[k]]++; col[p] = j[k]; val[p] = v[k]; }
    return { n, rowPtr, col, val };
  }
}

/** Re-index a symmetric CSR through `map` (old bin → new bin, or -1 to drop), merging collapsed pixels. */
export function remapCSR(csr, map, newN) {
  const { n, rowPtr, col, val } = csr, b = new CooBuilder(newN, Math.max(16, col.length >> 1));
  for (let r = 0; r < n; r++) {
    const a = map[r];
    if (a < 0) continue;
    for (let k = rowPtr[r], e = rowPtr[r + 1]; k < e; k++) {
      const c = col[k];
      if (c > r && map[c] >= 0) b.push(a, map[c], val[k]);
    }
  }
  return b.toCSR();
}
