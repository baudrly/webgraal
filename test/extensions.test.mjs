import test from 'node:test';
import assert from 'node:assert/strict';
import { deflateSync, gzipSync } from 'node:zlib';
import { Engine } from '../src/core/engine.js';
import { loadHic } from '../src/core/hic.js';
import { loadAlignments, alignmentEvidence } from '../src/core/alignments.js';
import { namedRuns, toAGP, writeFasta } from '../src/core/export.js';
import { indexFasta } from '../src/core/io.js';

const env = { tick: async () => {}, stream: file => file.stream() };
const stream = data => new Blob([data]).stream();
const source = data => ({ size: data.length, read: async (a, b) => data.subarray(a, b), stream: () => stream(data) });
const cat = (...items) => Buffer.concat(items.map(v => typeof v === 'string' ? Buffer.from(v) : v));
const int = n => { const b = Buffer.alloc(4); b.writeInt32LE(n); return b; };
const long = n => cat(int(n), int(0));
const short = n => { const b = Buffer.alloc(2); b.writeInt16LE(n); return b; };

test('sampling rings with evidence preserves the score after every move and survives sessions', async () => {
  const e = new Engine(() => {}, env);
  await e.on_synth({ opts: { chromosomes: 3, binsPerChromosome: 90, contigBins: 25, depth: 5, geneticMap: true, transcripts: true } });
  e.on_init({ params: { horizonBins: 8 } });
  const s = e.sampler;
  let snap;
  for (let i = 0; i < 1500; i++) {
    if (i % 10 === 0) s.topology(200);
    if (!snap && e.lay.circ.some(Boolean) && e.lay.snapshot().circular.some(Boolean)) snap = e.lay.snapshot();
    s.step(s.rng.int(e.ds.n), 4, 15);
    const before = s.score;
    e._rescore();
    assert.ok(Math.abs(before - s.score) < 1e-4, 'drift on move ' + i);
  }
  assert.ok(s.accepted[7] && s.accepted[8]);
  const scaffolds = namedRuns(e.ds, snap);
  assert.ok(snap.circular.some(Boolean));
  e.on_init({ params: {} });
  e.on_restore({ session: { scaffolds } });
  assert.deepEqual(e.lay.snapshot().circular, snap.circular);
});

test('repeat intervals preserve contact mass, source coordinates and copy identity through refinement', async () => {
  const e = new Engine(() => {}, env);
  const files = [['test.pairs', '#chromsize: a 12\n#chromsize: b 12\nx a 2 b 2\ny a 7 b 1\n'], ['repeats.tsv', 'contig start end copies\na 2 8 3\n']]
    .map(([name, content]) => ({ name, ref: new Blob([content]) }));
  await e.on_load({ files, opts: { binBp: 6 } });
  const total = () => e.ds.csr.val.reduce((a, b) => a + b, 0);
  assert.ok(Math.abs(total() - 4) < 1e-6);
  assert.equal(e.lay.snapshot().total, 36);
  const original = namedRuns(e.ds, e.lay.snapshot());
  await e.on_rebin({ opts: { binBp: 3 } });
  assert.deepEqual(namedRuns(e.ds, e.lay.snapshot()), original);
  assert.equal(toAGP(e.ds, e.lay.snapshot()).split('\ta\t3\t8\t').length, 3);
  const fasta = source(Buffer.from('>a\nAACCGGTTAAAA\n>b\nAAAAAAAAAAAA\n'));
  let out = '';
  await writeFasta(e.ds, e.lay.snapshot(), await indexFasta(fasta), fasta, b => { out += Buffer.from(b); });
  assert.equal(out.match(/^CCGGTT$/gm).length, 2);
  await e.on_run({ params: { sweeps: 2 }, pyramid: 2, refine: 1 });
  assert.equal(e.sweep, 3);
  assert.equal(new Set(e.lay.snapshot().order).size, e.ds.n);
});

function bam() {
  const ref = name => cat(int(2), name, '\0', int(200));
  const rec = (flag, id, pos, mate, mp) => {
    const b = cat(int(id), int(pos), Buffer.from([2, 60, 0, 0]), short(1), short(flag), int(10),
      int(mate), int(mp), int(0), 'q\0', int(160), Buffer.alloc(15));
    return cat(int(b.length), b);
  };
  const data = cat('BAM\x01', int(0), int(2), ref('a'), ref('b'), rec(65, 0, 10, 1, 150), rec(129, 1, 150, 0, 10));
  return cat(gzipSync(data.subarray(0, 61)), gzipSync(data.subarray(61)), gzipSync(Buffer.alloc(0)));
}

test('SAM and multi-member BAM count each pair once and produce identical evidence', async () => {
  const sam = '@SQ\tSN:a\tLN:200\n@SQ\tSN:b\tLN:200\nq\t65\ta\t11\t60\t10M\tb\t151\t0\t*\t*\nq\t129\tb\t151\t60\t10M\ta\t11\t0\t*\t*\n';
  for (const [kind, data] of [['sam', sam], ['bam', bam()]]) {
    const ds = await loadAlignments(stream(data), kind, { binBp: 100 });
    assert.deepEqual([...ds.csr.col], [3, 0]);
    assert.deepEqual([...ds.csr.val], [1, 1]);
    const [links] = await alignmentEvidence(stream(data), kind, () => true);
    assert.deepEqual([links.pa, links.pb], [[10], [150]]);
  }
  const split = 'x\t0\ta\t2\t60\t20M30S\t*\t0\t0\t*\t*\nx\t2064\tb\t4\t60\t30M20H\t*\t0\t0\t*\t*\n';
  const [links] = await alignmentEvidence(stream(split), 'sam', () => true);
  assert.deepEqual([links.pa, links.pb], [[21], [33]]);
  await assert.rejects(loadAlignments(stream(Buffer.from('BAM')), 'bam', {}), /Truncated/);
});

function hic(v) {
  const size = v === 9 ? long : int;
  const chrom = name => cat(name, '\0', size(200));
  const header = cat('HIC\0', int(v), long(0), 'test\0', Buffer.alloc(v === 9 ? 16 : 0), int(0),
    int(3), chrom('All'), chrom('a'), chrom('b'), int(1), int(100), int(0));
  const raw = v === 9 ? cat(Buffer.from([0, 1, 1, 1]), int(1), int(1), int(1), int(0), short(7))
    : cat(Buffer.from([0, 2]), int(2), short(1), short(-32768), short(7));
  const block = deflateSync(cat(int(1), int(0), int(0), raw));
  const matrix = cat(int(1), int(2), int(1), 'BP\0', Buffer.alloc(20), int(100), int(2), int(1), int(1), int(0), long(header.length), int(block.length));
  const directory = cat(int(1), '1_2\0', long(header.length + block.length), int(matrix.length));
  header.writeBigInt64LE(BigInt(header.length + block.length + matrix.length), 8);
  return cat(header, block, matrix, size(directory.length), directory);
}

test('.hic v8 dense and v9 wide sparse BP blocks exclude All and retain inter-contig counts', async () => {
  for (const version of [8, 9]) {
    const ds = await loadHic(source(hic(version)), { binBp: 100 });
    assert.deepEqual(ds.contigs.names, ['a', 'b']);
    assert.deepEqual([...ds.csr.col], [3, 0]);
    assert.deepEqual([...ds.csr.val], [7, 7]);
  }
  await assert.rejects(loadHic(source(Buffer.from('wrong\0')), {}), /signature/);
});
