import { binFragments, dec, finish } from './io.js';
import { CooBuilder } from './sparse.js';

class Reader {
  constructor(bytes) {
    this.bytes = bytes;
    this.view = new DataView(bytes.buffer, bytes.byteOffset, bytes.length);
    this.p = 0;
  }
  byte() { return this.view.getUint8(this.p++); }
  short() { return this.view.getInt16((this.p += 2) - 2, true); }
  int() { return this.view.getInt32((this.p += 4) - 4, true); }
  float() { return this.view.getFloat32((this.p += 4) - 4, true); }
  long() {
    const x = Number(this.view.getBigInt64((this.p += 8) - 8, true));
    if (x < 0 || !Number.isSafeInteger(x)) throw new Error('Invalid .hic offset or size.');
    return x;
  }
  str() {
    const end = this.bytes.indexOf(0, this.p);
    if (end < 0) throw new RangeError('Truncated .hic string.');
    const s = dec.decode(this.bytes.subarray(this.p, end));
    this.p = end + 1;
    return s;
  }
}

// Header and matrix directory have no fixed length. Grow reads only as needed.
async function directory(source, offset, parse) {
  for (let n = 65536; ; n *= 2) {
    const bytes = await source.read(offset, source.size ? Math.min(source.size, offset + n) : offset + n);
    try { return parse(new Reader(bytes)); }
    catch (e) {
      if (!(e instanceof RangeError) || bytes.length < n || offset + n === source.size || n >= 268435456)
        throw new Error('Cannot read .hic directory. ' + e.message);
    }
  }
}

function header(r) {
  if (r.str() !== 'HIC') throw new Error('Expected HIC signature.');
  const version = r.int(), footer = r.long();
  if (version < 6 || version > 9) throw new Error('Supported .hic versions are 6–9.');
  r.str();
  if (version >= 9) r.p += 16;
  for (let n = r.int(); n > 0; n--) { r.str(); r.str(); }
  const chrom = [], resolutions = [];
  for (let n = r.int(); n > 0; n--) chrom.push({ name: r.str(), length: version >= 9 ? r.long() : r.int() });
  for (let n = r.int(); n > 0; n--) resolutions.push(r.int());
  return { version, footer, chrom, resolutions };
}

function blocks(r, bp) {
  r.p += 8;
  for (let n = r.int(); n > 0; n--) {
    const unit = r.str();
    r.p += 20;
    const resolution = r.int();
    r.p += 8;
    const count = r.int();
    if (unit !== 'BP' || resolution !== bp) { r.p += 16 * count; continue; }
    const entries = [];
    for (let i = 0; i < count; i++) { r.int(); entries.push([r.long(), r.int()]); }
    return entries;
  }
  return [];
}

function pixels(r, version, emit) {
  const n = r.int();
  if (version < 7) {
    for (let i = 0; i < n; i++) emit(r.int(), r.int(), r.float());
    return;
  }
  const x = r.int(), y = r.int(), shorts = r.byte() === 0;
  const wideX = version >= 9 && r.byte(), wideY = version >= 9 && r.byte();
  const value = () => shorts ? r.short() : r.float();
  const type = r.byte();
  if (type === 1) {
    for (let rows = wideY ? r.int() : r.short(); rows > 0; rows--) {
      const j = y + (wideY ? r.int() : r.short());
      for (let cols = wideX ? r.int() : r.short(); cols > 0; cols--)
        emit(x + (wideX ? r.int() : r.short()), j, value());
    }
  } else if (type === 2) {
    const count = r.int(), width = r.short();
    if (width <= 0) throw new Error('Invalid .hic block width.');
    for (let i = 0; i < count; i++) emit(x + i % width, y + Math.floor(i / width), value());
  } else throw new Error('Unknown .hic block encoding.');
}

/** Read observed counts from indexed BP matrices, including inter-contig blocks. */
export async function loadHic(source, opts, progress) {
  const { version, footer, chrom, resolutions } = await directory(source, 0, header);
  const bp = resolutions.sort((a, b) => a - b).findLast(x => x <= opts.binBp) ?? resolutions[0];
  if (!(bp > 0)) throw new Error('No BP resolution in .hic file.');
  const names = [], ctg = [], start = [], end = [];
  for (const c of chrom) {
    if (/^all$/i.test(c.name)) continue;
    c.base = ctg.length;
    c.count = Math.ceil(c.length / bp);
    const id = names.push(c.name) - 1;
    for (let i = 0; i < c.count; i++) { ctg.push(id); start.push(i * bp); end.push(Math.min(c.length, (i + 1) * bp)); }
  }
  const bins = binFragments(ctg, start, end, { ...opts, binBp: opts.binBp || bp });
  const coo = new CooBuilder(bins.n);
  const matrices = await directory(source, footer, r => {
    r.p += version >= 9 ? 8 : 4;
    const entries = [];
    for (let n = r.int(); n > 0; n--) {
      const [a, b] = r.str().split('_').map(i => chrom[+i]), offset = r.long(), size = r.int();
      if (a?.count && b?.count) entries.push({ a, b, offset, size });
    }
    return entries;
  });
  let records = 0, done = 0;
  for (const { a, b, offset, size } of matrices) {
    const zoom = blocks(new Reader(await source.read(offset, offset + size)), bp);
    for (const [pos, len] of zoom) {
      const bytes = await source.read(pos, pos + len);
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'));
      pixels(new Reader(new Uint8Array(await new Response(stream).arrayBuffer())), version, (i, j, count) => {
        if (!(count > 0) || i < 0 || i >= a.count || j < 0 || j >= b.count) return;
        coo.push(bins.frag2bin[a.base + i], bins.frag2bin[b.base + j], count);
        records++;
      });
    }
    progress?.(++done / matrices.length);
  }
  if (!records) throw new Error('No observed .hic contacts at ' + bp + ' bp.');
  return finish(names, bins, coo.toCSR(), opts, { format: 'hic', bp, records });
}
