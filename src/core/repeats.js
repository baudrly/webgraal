import { eachLine, dec, binTable } from './io.js';
import { CooBuilder } from './sparse.js';
import { dsIndex } from './evidence.js';

/** Expand declared intervals into independently movable copies. Split bins at
 * interval edges before allocating contacts in proportion to overlap and 1/copies. */
export async function expandRepeats(ds, stream) {
  const index = dsIndex(ds), regions = new Map(), names = ds.contigs.names.slice();
  const originals = names.slice(), taken = new Set(names);
  await eachLine(stream, (buf, a, b) => {
    const row = dec.decode(buf.subarray(a, b)).trim();
    if (!row || row.startsWith('#') || /^contig\s+start\s+end\s+copies$/i.test(row)) return;
    const [name, x, y, count] = row.split(/\s+/), c = index.byName.get(name);
    const start = +x, end = +y, copies = +count;
    if (c === undefined || ![start, end, copies].every(Number.isSafeInteger) || start < 0 || end <= start ||
        end > ds.contigs.len[c] || copies < 2 || copies > 64) throw new Error('Invalid repeat interval: ' + row);
    if (!regions.has(c)) regions.set(c, []);
    regions.get(c).push({ start, end, copies });
  });
  if (!regions.size) throw new Error('No repeat intervals found.');
  const ctg = [], start = [], end = [], weak = [], targets = [];
  const add = (b, c, lo, hi, copies) => {
    const i = ctg.length;
    ctg.push(c); start.push(lo); end.push(hi); weak.push(ds.weak[b]);
    targets[b].push([i, (hi - lo) / ds.binLen[b] / copies]);
  };
  for (const [c, spans] of regions) {
    spans.sort((a, b) => a.start - b.start);
    for (let i = 1; i < spans.length; i++) if (spans[i].start < spans[i - 1].end) throw new Error('Overlapping repeats on ' + names[c]);
  }
  for (let b = 0; b < ds.n; b++) {
    targets.push([]);
    const c = ds.binCtg[b], stop = ds.binEnd[b];
    let lo = ds.binStart[b];
    for (const r of regions.get(c) ?? []) {
      if (r.end <= lo) continue;
      if (r.start >= stop) break;
      if (r.start > lo) add(b, c, lo, r.start, 1);
      add(b, c, Math.max(lo, r.start), Math.min(stop, r.end), r.copies);
      lo = Math.min(stop, r.end);
    }
    if (lo < stop) add(b, c, lo, stop, 1);
  }
  for (const [c, spans] of regions) for (const r of spans) {
    for (let k = 2; k <= r.copies; k++) {
      const alias = names[c] + '#' + r.start + '-' + r.end + '#' + k;
      if (taken.has(alias)) throw new Error('Duplicate contig name ' + alias);
      taken.add(alias); originals.push(names[c]);
      const id = names.push(alias) - 1;
      let covered = 0;
      for (let b = index.binOf(c, r.start); b < ds.n && ds.binCtg[b] === c && ds.binStart[b] < r.end; b++) {
        const lo = Math.max(ds.binStart[b], r.start), hi = Math.min(ds.binEnd[b], r.end);
        if (hi > lo) { add(b, id, lo, hi, r.copies); covered += hi - lo; }
      }
      if (covered !== r.end - r.start) throw new Error('Incomplete coverage of repeat ' + alias);
    }
  }
  const bins = binTable(ctg, start, end), matrix = new CooBuilder(bins.n);
  const { rowPtr, col, val } = ds.csr;
  for (let b = 0; b < ds.n; b++) for (let p = rowPtr[b]; p < rowPtr[b + 1]; p++) {
    if (col[p] <= b) continue;
    for (const [i, x] of targets[b]) for (const [j, y] of targets[col[p]]) matrix.push(i, j, val[p] * x * y);
  }
  const len = Float64Array.from(originals, name => ds.contigs.len[index.byName.get(name)]);
  return { ...ds, ...bins, contigs: { names, len, originals }, weak: Uint8Array.from(weak), csr: matrix.toCSR() };
}
