import { CooBuilder, remapCSR } from './sparse.js';

export const dec = new TextDecoder();

/** Call `fn(buf, start, end)` for every line of a byte stream (LF or CRLF), without building strings. */
export async function eachLine(stream, fn, onBytes) {
  const reader = stream.getReader();
  let carry = null, total = 0;
  const emit = (buf, s, e) => { if (e > s && buf[e - 1] === 13) e--; if (e > s) fn(buf, s, e); };
  for (;;) {
    const { done, value: buf } = await reader.read();
    if (done) break;
    let start = 0;
    if (carry) {
      const nl = buf.indexOf(10);
      const head = nl < 0 ? buf : buf.subarray(0, nl), merged = new Uint8Array(carry.length + head.length);
      merged.set(carry); merged.set(head, carry.length);
      if (nl < 0) { carry = merged; continue; }
      emit(merged, 0, merged.length);
      carry = null; start = nl + 1;
    }
    for (let nl; (nl = buf.indexOf(10, start)) >= 0; start = nl + 1) emit(buf, start, nl);
    if (start < buf.length) carry = buf.slice(start);
    onBytes?.(total += buf.length);
  }
  if (carry) emit(carry, 0, carry.length);
}

/** Split a line on tabs/spaces (and commas if `csv`); writes [start, end) offsets into `out` and returns the field count. */
export function split(buf, s, e, out, csv = false) {
  let n = 0, i = s;
  const max = out.length >> 1, sep = (c) => c === 9 || c === 32 || (csv && c === 44);
  while (i < e && n < max) {
    while (i < e && sep(buf[i])) i++;
    if (i >= e) break;
    out[2 * n] = i;
    while (i < e && !sep(buf[i])) i++;
    out[2 * n++ + 1] = i;
  }
  return n;
}

/** Parse a non-negative decimal number from bytes; falls back to Number() for exponents and signs. */
export function num(buf, s, e) {
  let x = 0, i = s;
  for (; i < e; i++) { const c = buf[i] - 48; if (c < 0 || c > 9) break; x = x * 10 + c; }
  if (i === e) return x;
  if (buf[i] === 46) {
    let scale = 0.1, k = i + 1;
    for (; k < e; k++) { const c = buf[k] - 48; if (c < 0 || c > 9) break; x += c * scale; scale *= 0.1; }
    if (k === e) return x;
  }
  return Number(dec.decode(buf.subarray(s, e)));
}

/** Interns byte-range names to dense integer ids; consecutive repeats (the common case in sorted files) skip decoding. */
export class NameTable {
  constructor(names = []) {
    this.names = names.slice();
    this.map = new Map(names.map((nm, i) => [nm, i]));
    this.last = [new Uint8Array(0), new Uint8Array(0)]; this.lastId = [-1, -1];
  }
  id(buf, s, e, slot = 0, create = true) {
    const last = this.last[slot], len = e - s;
    if (last.length === len) {
      let k = 0;
      while (k < len && last[k] === buf[s + k]) k++;
      if (k === len) return this.lastId[slot];
    }
    const name = dec.decode(buf.subarray(s, e));
    let id = this.map.get(name);
    if (id === undefined) {
      if (!create) return -1;
      id = this.names.length; this.names.push(name); this.map.set(name, id);
    }
    this.last[slot] = buf.slice(s, e); this.lastId[slot] = id;
    return id;
  }
}

/**
 * Partition every contig into bins of ≈ `binBp` base pairs (or `fragsPerBin` fragments), snapping to fragment boundaries.
 * Fragments must be grouped by contig and ordered by position. Returns the fragment→bin map and the bin table.
 */
export function binFragments(fragCtg, fragStart, fragEnd, { binBp = 0, fragsPerBin = 0 }) {
  const nf = fragCtg.length, frag2bin = new Int32Array(nf), ctg = [], start = [], end = [];
  for (let a = 0; a < nf;) {
    let b = a;
    while (b < nf && fragCtg[b] === fragCtg[a]) b++;
    const origin = fragStart[a], span = fragEnd[b - 1] - origin;
    const nb = fragsPerBin ? Math.ceil((b - a) / fragsPerBin) : Math.max(1, Math.min(b - a, Math.round(span / binBp)));
    for (let f = a, prev = -1; f < b; f++) {
      // target bin of this fragment; never skip a bin, so every bin owns at least one fragment
      const want = fragsPerBin ? ((f - a) / fragsPerBin) | 0 : Math.min(nb - 1, Math.floor(((fragStart[f] + fragEnd[f]) / 2 - origin) / span * nb));
      if (want > prev) { prev++; ctg.push(fragCtg[a]); start.push(fragStart[f]); end.push(0); }
      frag2bin[f] = ctg.length - 1; end[ctg.length - 1] = fragEnd[f];
    }
    a = b;
  }
  return { frag2bin, ...binTable(ctg, start, end) };
}

export function binTable(ctg, start, end) {
  const n = ctg.length, binLen = new Float64Array(n);
  for (let i = 0; i < n; i++) binLen[i] = end[i] - start[i];
  return { n, binCtg: Int32Array.from(ctg), binStart: Float64Array.from(start), binEnd: Float64Array.from(end), binLen };
}

function contigTable(names, binCtg, binEnd) {
  const len = new Float64Array(names.length);
  for (let i = 0; i < binCtg.length; i++) len[binCtg[i]] = Math.max(len[binCtg[i]], binEnd[i]);
  return { names, len };
}

/**
 * Merge bins whose contact density is an outlier on the low side (robust z-score of log density below -covZ)
 * into their neighbour on the same contig. Such bins cannot be placed from contacts, and upstream instaGRAAL
 * discarded them and had to re-insert them in a separate polishing step. Contigs with no usable signal at all
 * collapse to a single bin flagged in `weak`, which the sampler leaves untouched.
 */
export function mergeLowCoverage(ds, covZ) {
  const { n, binCtg, binStart, binEnd, binLen, csr } = ds, dens = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    let s = 0;
    for (let k = csr.rowPtr[i], e = csr.rowPtr[i + 1]; k < e; k++) s += csr.val[k];
    dens[i] = Math.log((s + 0.5) / binLen[i]);
  }
  const sorted = Float64Array.from(dens).sort(), med = sorted[n >> 1];
  const dev = Float64Array.from(dens, (d) => Math.abs(d - med)).sort();
  const cut = med - covZ * Math.max(1.4826 * dev[n >> 1], 0.05);
  const map = new Int32Array(n), ctg = [], start = [], end = [], weak = [];
  for (let a = 0; a < n;) {
    let b = a, anyGood = false;
    for (; b < n && binCtg[b] === binCtg[a]; b++) if (dens[b] >= cut) anyGood = true;
    // one output bin per well-covered bin; low bins attach to the bin on their left (leading ones to the first good bin)
    for (let i = a, seenGood = false; i < b; i++) {
      const good = dens[i] >= cut;
      if (i === a || (good && seenGood)) { ctg.push(binCtg[a]); start.push(binStart[i]); end.push(0); weak.push(+!anyGood); }
      seenGood ||= good;
      map[i] = ctg.length - 1; end[ctg.length - 1] = binEnd[i];
    }
    a = b;
  }
  const out = { ...ds, weak: Uint8Array.from(weak), mergedBins: n - ctg.length };
  return ctg.length === n ? out : { ...out, ...binTable(ctg, start, end), csr: remapCSR(csr, map, ctg.length) };
}

export function finish(names, bins, csr, opts, meta) {
  const ds = { contigs: contigTable(names, bins.binCtg, bins.binEnd), n: bins.n, binCtg: bins.binCtg, binStart: bins.binStart, binEnd: bins.binEnd, binLen: bins.binLen, csr, meta };
  return opts.covZ > 0 ? mergeLowCoverage(ds, opts.covZ) : { ...ds, weak: new Uint8Array(ds.n) };
}

/**
 * GRAAL / instaGRAAL / hicstuff layout: `fragments_list.txt` (id, chrom, start_pos, end_pos, size, gc_content)
 * and `abs_fragments_contacts_weighted.txt` (id_frag_a, id_frag_b, n_contact; 0-based absolute fragment ids).
 * Contacts are streamed straight into bin space, so memory scales with the binned matrix, not the input file.
 */
export async function loadGraal(fragStream, contactStream, opts, onBytes) {
  const names = new NameTable(), fc = [], fs = [], fe = [], off = new Int32Array(12);
  let header = true;
  await eachLine(fragStream, (buf, s, e) => {
    if (header) { header = false; return; }
    if (split(buf, s, e, off) < 4) return;
    fc.push(names.id(buf, off[2], off[3])); fs.push(num(buf, off[4], off[5])); fe.push(num(buf, off[6], off[7]));
  });
  const bins = binFragments(fc, fs, fe, opts), { frag2bin } = bins, nf = fc.length, coo = new CooBuilder(bins.n);
  let first = true, records = 0;
  await eachLine(contactStream, (buf, s, e) => {
    if (split(buf, s, e, off) < 3) return;
    const a = num(buf, off[0], off[1]), b = num(buf, off[2], off[3]), c = num(buf, off[4], off[5]);
    // first line is either a textual header or hicstuff's "n_frags n_frags n_nonzero" shape line
    if (first) { first = false; if (Number.isNaN(a) || (a === nf && b === nf)) return; }
    if (a < nf && b < nf && c > 0) { coo.push(frag2bin[a], frag2bin[b], c); records++; }
  }, onBytes);
  return finish(names.names, bins, coo.toCSR(), opts, { format: 'graal', fragments: nf, records });
}

/** Parse "name<TAB>length..." tables: .fai, chrom.sizes, .genome. */
export async function loadSizes(stream) {
  const names = [], len = [], off = new Int32Array(8);
  await eachLine(stream, (buf, s, e) => {
    if (buf[s] === 35 || split(buf, s, e, off) < 2) return;
    names.push(dec.decode(buf.subarray(off[0], off[1]))); len.push(num(buf, off[2], off[3]));
  });
  return { names, len };
}

/**
 * 4DN .pairs (readID chr1 pos1 chr2 pos2 ...). Contig sizes come from `sizes` or the file's own #chromsize header.
 * Every contig is cut into round(len / binBp) equal bins.
 */
export async function loadPairs(stream, sizes, opts, onBytes) {
  const names = sizes ? sizes.names.slice() : [], len = sizes ? sizes.len.slice() : [], off = new Int32Array(12);
  let table = null, base = null, width = null, coo = null, bins = null, records = 0;
  const setup = () => {
    if (!names.length) throw new Error('No contig sizes: the .pairs file has no #chromsize header. Add a .fai, chrom.sizes or FASTA file.');
    table = new NameTable(names); base = new Int32Array(names.length + 1); width = new Float64Array(names.length);
    const ctg = [], start = [], end = [];
    names.forEach((_, c) => {
      const nb = Math.max(1, Math.round(len[c] / opts.binBp));
      width[c] = len[c] / nb; base[c + 1] = base[c] + nb;
      for (let k = 0; k < nb; k++) { ctg.push(c); start.push(Math.round(k * width[c])); end.push(Math.round((k + 1) * width[c])); }
    });
    bins = binTable(ctg, start, end); coo = new CooBuilder(bins.n);
  };
  const bin = (c, pos) => base[c] + Math.min(base[c + 1] - base[c] - 1, (pos / width[c]) | 0);
  await eachLine(stream, (buf, s, e) => {
    if (buf[s] === 35) {
      if (!sizes && e - s > 11 && dec.decode(buf.subarray(s, s + 11)) === '#chromsize:' && split(buf, s + 11, e, off) >= 2) {
        names.push(dec.decode(buf.subarray(off[0], off[1]))); len.push(num(buf, off[2], off[3]));
      }
      return;
    }
    if (!table) setup();
    if (split(buf, s, e, off) < 5) return;
    const c1 = table.id(buf, off[2], off[3], 0, false), c2 = table.id(buf, off[6], off[7], 1, false);
    if (c1 < 0 || c2 < 0) return;
    coo.push(bin(c1, num(buf, off[4], off[5])), bin(c2, num(buf, off[8], off[9])), 1); records++;
  }, onBytes);
  if (!table) setup();
  return finish(names, bins, coo.toCSR(), opts, { format: 'pairs', records });
}

/**
 * Seven-column pixel text, as written by `cooler dump --join` (chrom1 start1 end1 chrom2 start2 end2 count).
 * The distinct intervals act as fragments and are regrouped into bins of ≈ binBp.
 */
export async function loadBg2(stream, opts, onBytes) {
  const names = new NameTable(), ids = new Map(), fc = [], fs = [], fe = [], off = new Int32Array(16), coo = new CooBuilder(0);
  let records = 0;
  const frag = (c, s, e) => {
    const key = c * 4294967296 + s;
    let id = ids.get(key);
    if (id === undefined) { ids.set(key, id = fc.length); fc.push(c); fs.push(s); fe.push(e); coo.n = fc.length; }
    return id;
  };
  await eachLine(stream, (buf, s, e) => {
    if (buf[s] === 35 || split(buf, s, e, off) < 7) return;
    const count = num(buf, off[12], off[13]);
    if (!(count > 0)) return;
    coo.push(frag(names.id(buf, off[0], off[1], 0), num(buf, off[2], off[3]), num(buf, off[4], off[5])),
      frag(names.id(buf, off[6], off[7], 1), num(buf, off[8], off[9]), num(buf, off[10], off[11])), count);
    records++;
  }, onBytes);
  // intervals arrive in file order: sort them by (contig, start) before binning
  const nf = fc.length, order = Int32Array.from({ length: nf }, (_, i) => i).sort((a, b) => fc[a] - fc[b] || fs[a] - fs[b]);
  const bins = binFragments(Array.from(order, (i) => fc[i]), Array.from(order, (i) => fs[i]), Array.from(order, (i) => fe[i]), opts), map = new Int32Array(nf);
  for (let r = 0; r < nf; r++) map[order[r]] = bins.frag2bin[r];
  return finish(names.names, bins, remapCSR(coo.toCSR(), map, bins.n), opts, { format: 'bg2', fragments: nf, records });
}

/**
 * Cooler (.cool, or one resolution of an .mcool): `h5` is an open h5wasm File. Its bins act as fragments and
 * are regrouped into bins of ≈ binBp; for .mcool the finest stored resolution not finer than needed is used.
 */
export function loadCooler(h5, opts, onFrac) {
  let root = '';
  if (h5.keys().includes('resolutions')) {
    const res = h5.get('resolutions').keys().map(Number).sort((a, b) => a - b);
    root = `resolutions/${res.findLast((r) => r <= opts.binBp) ?? res[0]}/`;
  }
  const read = (path) => h5.get(root + path), asNumbers = (a) => (a instanceof BigInt64Array || a instanceof BigUint64Array ? Float64Array.from(a, Number) : a);
  const names = Array.from(read('chroms/name').value, (nm) => String(nm).replace(/\0+$/, '')), fragCtg = asNumbers(read('bins/chrom').value);
  const bins = binFragments(fragCtg, asNumbers(read('bins/start').value), asNumbers(read('bins/end').value), opts), { frag2bin } = bins, coo = new CooBuilder(bins.n);
  const b1 = read('pixels/bin1_id'), b2 = read('pixels/bin2_id'), cnt = read('pixels/count'), total = b1.shape[0], CHUNK = 1 << 20;
  for (let a = 0; a < total; a += CHUNK) {
    const range = [[a, Math.min(total, a + CHUNK)]], i = asNumbers(b1.slice(range)), j = asNumbers(b2.slice(range)), c = asNumbers(cnt.slice(range));
    for (let k = 0; k < i.length; k++) if (c[k] > 0) coo.push(frag2bin[i[k]], frag2bin[j[k]], c[k]);
    onFrac?.(range[0][1] / total);
  }
  return finish(names, bins, coo.toCSR(), opts, { format: 'cooler', fragments: fragCtg.length, records: total });
}

/**
 * Index a FASTA through a random-access `source` ({ size, stream(), read(start, end) → Promise<Uint8Array> }):
 * for every record, the byte range of its sequence lines. Works for uncompressed files of any size.
 */
export async function indexFasta(source) {
  const index = new Map();
  let pos = 0, cur = null;
  await eachLineRaw(source.stream(), (buf, s, e, lineLen) => {
    if (buf[s] === 62) {
      let t = s + 1;
      while (t < e && buf[t] !== 32 && buf[t] !== 9 && buf[t] !== 13) t++;
      index.set(dec.decode(buf.subarray(s + 1, t)), cur = { start: pos + lineLen, end: pos + lineLen, bases: 0 });
    } else if (cur) { cur.end = pos + lineLen; cur.bases += e - s - (e > s && buf[e - 1] === 13 ? 1 : 0); }
    pos += lineLen;
  });
  return index;
}

/** Like eachLine but keeps empty lines and reports each line's on-disk byte length (needed for byte offsets). */
async function eachLineRaw(stream, fn) {
  const reader = stream.getReader();
  let carry = null;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    let buf = value, start = 0;
    if (carry) { buf = new Uint8Array(carry.length + value.length); buf.set(carry); buf.set(value, carry.length); carry = null; }
    for (let nl; (nl = buf.indexOf(10, start)) >= 0; start = nl + 1) fn(buf, start, nl, nl + 1 - start);
    if (start < buf.length) carry = buf.slice(start);
  }
  if (carry) fn(carry, 0, carry.length, carry.length);
}

/** Read one indexed FASTA record as upper-case ASCII bases with line breaks removed. */
export async function readSequence(source, rec) {
  const raw = await source.read(rec.start, rec.end), out = new Uint8Array(rec.bases);
  let w = 0;
  for (let i = 0; i < raw.length; i++) { const c = raw[i]; if (c > 32) out[w++] = c >= 97 ? c - 32 : c; }
  return out.subarray(0, w);
}
