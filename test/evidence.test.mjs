import test from 'node:test';
import assert from 'node:assert/strict';
import { mkdtemp, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import h5wasm from 'h5wasm/node';
import { parseMapTable, parseXmap, parsePaf, parseLinks, dsIndex, bind, gapEstimator } from '../src/core/evidence.js';
import { toAGP } from '../src/core/export.js';
import { Engine } from '../src/core/engine.js';
import { nodeEnv } from '../server/node-env.mjs';
import { writeExample } from '../scripts/example.mjs';
import { drive } from './helpers.mjs';

const stream = (text) => new Blob([text]).stream();
const ds = { n: 6, contigs: { names: ['a', 'b'] }, binCtg: Int32Array.from([0, 0, 0, 1, 1, 1]), binStart: Float64Array.from([0, 100, 200, 0, 100, 200]), binEnd: Float64Array.from([100, 200, 300, 100, 200, 300]) };

test('map tables: headed, bare, interval and ALLMAPS BED rows give the same kind of points', async () => {
  const [headed] = await parseMapTable(stream('cM,LG,contig,pos\n1.5,lg1,a,50\n2.5,lg1,a,250\n'));
  assert.deepEqual([headed.names.names, headed.groups.names, headed.pos, headed.gpos], [['a'], ['lg1'], [50, 250], [1.5, 2.5]]);
  const [bare] = await parseMapTable(stream('# comment\na\t50\tlg1\t1.5\nb\t10\tlg2\t0\n'));
  assert.deepEqual([bare.ctg, bare.grp], [[0, 1], [0, 1]]);
  const [interval] = await parseMapTable(stream('a\t0\t300\tom1\t1000\t1300\t-\n'), true);
  assert.deepEqual([interval.partial, interval.pos, interval.gpos], [true, [0, 300], [1300, 1000]]);
  const [bed] = await parseMapTable(stream('a\t40\t60\tmapA-lg3:12.25\n'));
  assert.deepEqual([bed.groups.names, bed.pos, bed.gpos], [['mapA-lg3'], [50], [12.25]]);
  await assert.rejects(parseMapTable(stream('foo,bar,baz,qux\n1,2,3,4\n')), /header not understood/);
});

test('XMAP uses the key file to find the sequence side', async () => {
  const key = '# header\nCompntId\tCompntName\tCompntLength\n1\ta\t300\n2\tb\t300\n';
  const xmap = '# XMAP\n#h XmapEntryID\tQryContigID\tRefContigID\tQryStartPos\tQryEndPos\tRefStartPos\tRefEndPos\tOrientation\tConfidence\n1\t77\t1\t5000.0\t5250.0\t20.0\t270.0\t+\t12.1\n2\t77\t2\t5600.0\t5400.0\t10.0\t210.0\t-\t9.0\n';
  const [raw] = await parseXmap(stream(xmap), stream(key));
  assert.deepEqual([raw.names.names, raw.groups.names, raw.pos, raw.gpos, raw.partial], [['a', 'b'], ['map77'], [20, 270, 10, 210], [5000, 5250, 5600, 5400], true]);
  await assert.rejects(parseXmap(stream(xmap)), /key file/);
});

test('PAF: spanning queries become links, contigs against a reference become placements', async () => {
  const isContig = (n) => n === 'a' || n === 'b';
  const tx = 'tx1\t600\t300\t600\t-\tb\t300\t100\t250\t140\t150\t60\ntx1\t600\t0\t300\t+\ta\t300\t10\t290\t270\t280\t60\ntx2\t500\t0\t500\t+\ta\t300\t0\t300\t290\t300\t0\n';
  const [links] = await parsePaf(stream(tx), isContig);
  // block on a ends at 290 (+ strand); block on b starts at its target end 250 (− strand)
  assert.deepEqual([links.type, links.names.names, links.pa, links.pb], ['links', ['b', 'a'], [290], [250]]);
  const [map] = await parsePaf(stream('a\t300\t0\t300\t-\tchr1\t9000\t1000\t1300\t290\t300\t60\n'), isContig);
  assert.deepEqual([map.type, map.pos, map.gpos], ['map', [0, 300], [1300, 1000]]);
});

test('binding: majority group per bin, chained neighbours, expected distances, link tables', async () => {
  const index = dsIndex(ds);
  const [raw] = await parseMapTable(stream('a 50 g1 0\na 60 g1 0\na 70 g2 9\na 150 g1 100\na 250 g1 200\nb 50 g1 300\nzz 5 g1 1\n'));
  const b = bind(ds, raw, index);
  assert.deepEqual([...b.binGrp], [0, 0, 0, 0, -1, -1]);
  assert.deepEqual([b.stats.used, b.stats.placed, b.stats.groups, b.stats.unit], [6, 4, 1, 1]);
  assert.deepEqual([...b.csr.col.subarray(b.csr.rowPtr[0], b.csr.rowPtr[1])], [1, 2, 3]);
  assert.deepEqual([...b.csr.val.subarray(0, 3)].map((v) => +v.toFixed(3)), [1, 0.5, 0.333]);
  assert.deepEqual([...b.gap.subarray(0, 3)].map(Math.round), [100, 200, 300]);
  const [links] = await parseLinks(stream('ctgA,posA,ctgB,posB,w\na,290,b,10,3\na,5,a,6,1\n'));
  const lb = bind(ds, links, index);
  assert.deepEqual([[...lb.csr.col], [...lb.csr.val], lb.stats.used], [[3, 2], [3, 3], 2]);
});

test('a bp-scale map sizes the gap between two contigs; a genetic map does not', async () => {
  const full = { ...ds, binLen: Float64Array.from({ length: 6 }, () => 100) }, index = dsIndex(full);
  // optical map: contig a covers map positions 1000-1300, contig b 1800-2100, so 500 bp are missing between them
  const table = ['a 50 om 1050', 'a 150 om 1150', 'a 250 om 1250', 'b 50 om 1850', 'b 150 om 1950', 'b 250 om 2050'].join('\n');
  const [optical] = await parseMapTable(stream(table), true), [genetic] = await parseMapTable(stream(table.replaceAll(/ (\d)(\d+)$/gm, ' $1.$2')));
  const src = (raw) => [{ enabled: true, bound: bind(full, raw, index) }], snap = { order: Int32Array.of(0, 1, 2, 3, 4, 5), oris: new Int8Array(6).fill(1), counts: Int32Array.of(6) };
  assert.equal(gapEstimator(full, src(optical))(2, 3), 500);
  assert.match(toAGP(full, snap, [], gapEstimator(full, src(optical))), /scaffold_1\t301\t800\t2\tN\t500\tscaffold\tyes\tproximity_ligation;map\nscaffold_1\t801\t1100\t3\tW\tb\t1\t300\t\+/);
  assert.equal(gapEstimator(full, src(genetic))(2, 3), 0);
  assert.match(toAGP(full, snap, [], gapEstimator(full, src(genetic))), /\tU\t100\t/);
});

test('.cool files load through h5wasm and match the same pixels given as text', async () => {
  const dir = await mkdtemp(join(tmpdir(), 'igw-')), path = join(dir, 'tiny.cool');
  await h5wasm.ready;
  const f = new h5wasm.File(path, 'w');
  for (const g of ['chroms', 'bins', 'pixels']) f.create_group(g);
  f.get('chroms').create_dataset({ name: 'name', data: ['a', 'b'] });
  f.get('bins').create_dataset({ name: 'chrom', data: Int32Array.from([0, 0, 0, 0, 1, 1]) });
  f.get('bins').create_dataset({ name: 'start', data: Int32Array.from([0, 10, 20, 30, 0, 10]) });
  f.get('bins').create_dataset({ name: 'end', data: Int32Array.from([10, 20, 30, 40, 10, 20]) });
  f.get('pixels').create_dataset({ name: 'bin1_id', data: BigInt64Array.from([0n, 0n, 1n, 2n, 3n]) });
  f.get('pixels').create_dataset({ name: 'bin2_id', data: BigInt64Array.from([0n, 2n, 3n, 4n, 5n]) });
  f.get('pixels').create_dataset({ name: 'count', data: Int32Array.from([9, 4, 2, 7, 1]) });
  f.close();
  const { last } = await drive(Engine, nodeEnv({ dataRoot: dir, outDir: dir }), [{ type: 'load', files: [{ name: 'tiny.cool', ref: { path: 'tiny.cool' } }], opts: { binBp: 20, covZ: 0 } }]);
  assert.equal(last('error'), undefined);
  const d = last('dataset');
  assert.deepEqual([d.summary.format, d.names, [...d.binCtg], d.summary.pixels], ['cooler', ['a', 'b'], [0, 0, 1], 2]);   // a[0:20]×a[20:40] = 4 + 2, a[20:40]×b = 7 + 1
});

test('the shipped example: evidence loads from files, a layout survives re-binning, sessions are portable', async () => {
  const dir = await mkdtemp(join(tmpdir(), 'igw-')), truth = await writeExample(dir);
  const ref = (name) => ({ name, ref: { path: name } });
  const { engine, out, last } = await drive(Engine, nodeEnv({ dataRoot: dir, outDir: dir }), [
    { type: 'load', files: ['fragments_list.txt', 'abs_fragments_contacts_weighted.txt'].map(ref), opts: { binBp: 0, fragsPerBin: 2, covZ: 0 } },
    { type: 'evidence_add', files: [ref('genetic_map.tsv'), { ...ref('optical.placements.tsv'), kind: 'optical' }, ref('transcripts.paf')] },
    { type: 'run', params: { sweeps: 10 } }, { type: 'report' }, { type: 'export', what: 'audit' },
  ]);
  assert.equal(last('error'), undefined);
  const sources = last('evidence').sources;
  assert.deepEqual(sources.map((s) => [s.kind, s.builtin]), [['links', true], ['map', false], ['map', false], ['links', false]]);
  assert.ok(sources.every((s) => s.stats.used === s.stats.records && s.satisfied > 0.7), JSON.stringify(sources.map((s) => s.satisfied)));
  assert.ok(last('stats').scaffolds <= truth.truth.chromosomes + 2, `${last('stats').scaffolds} scaffolds`);
  // any join a map contradicts is cut by reconcile
  assert.ok(last('report').conflicts <= 1);
  await engine.handle({ type: 'reconcile' });
  await engine.handle({ type: 'report' });
  assert.equal(last('report').conflicts, 0);
  assert.match(out.find((m) => m.name === 'joins.csv').parts[0], /^type,scaffold,left,right,hic_support,genetic_map.tsv_links,genetic_map.tsv_map,/);
  // re-bin at fragment resolution: same scaffolds, twice the bins
  await engine.handle({ type: 'export', what: 'session' });
  const before = last('stats').scaffolds, n = engine.ds.n, session = JSON.parse(out.find((m) => m.name === 'session.json').parts[0]);
  await engine.handle({ type: 'rebin', opts: { binBp: 1000, fragsPerBin: 0 } });
  assert.ok(engine.ds.n > 1.9 * n);
  assert.equal(last('stats').scaffolds, before);
  // a session written at 2 kb restores onto the 1 kb binning
  await engine.handle({ type: 'init', params: {} });
  assert.ok(last('stats').scaffolds > before);
  await engine.handle({ type: 'restore', session });
  assert.equal(last('stats').scaffolds, before);
  // curation: cutting a join adds a scaffold
  await engine.handle({ type: 'report' });
  await engine.handle({ type: 'cut', bin: last('report').rows.find((r) => r.type === 'join').bin });
  assert.equal(last('stats').scaffolds, before + 1);
});

test('with evidence in play the incremental score still equals a full recomputation', async () => {
  const { engine, last } = await drive(Engine, nodeEnv({ dataRoot: '/', outDir: tmpdir() }), [
    { type: 'synth', opts: { chromosomes: 3, binsPerChromosome: 120, contigBins: 5, depth: 6, seed: 5, geneticMap: true, opticalMap: true, transcripts: true } },
    { type: 'run', params: { sweeps: 5, t0: 8, t1: 1, refit: false, polish: false } },
  ]);
  const running = engine.sampler.score;
  engine._rescore();
  assert.ok(last('stats').accepted.reduce((a, b) => a + b) > 300);
  assert.ok(Math.abs(running - engine.sampler.score) < 1e-6 * Math.abs(running), `drift ${running - engine.sampler.score}`);
});

test('a genetic map cuts a chromosome fusion at the right place and ignores a lone foreign marker', async () => {
  const { engine, last } = await drive(Engine, nodeEnv({ dataRoot: '/', outDir: tmpdir() }), [{ type: 'synth', opts: { chromosomes: 2, binsPerChromosome: 120, contigBins: 8, depth: 20, chimeras: 0, seed: 4, geneticMap: true } }]);
  const { chr, pos, span } = engine.ds.truth, order = Int32Array.from({ length: engine.ds.n }, (_, i) => i).sort((a, b) => chr[a] - chr[b] || pos[a] - pos[b]);
  const oris = Int8Array.from(order, (b) => (b + 1 < engine.ds.n && chr[b + 1] === chr[b] && pos[b + 1] === pos[b] - 1 ? -1 : 1));
  // both true chromosomes fused into one scaffold, and one marker bin deep in chromosome 0 mislabelled
  engine.lay.restore({ order, oris, counts: Int32Array.of(engine.ds.n) });
  const grp = engine.evidence[0].bound.binGrp, lone = order.find((b, i) => i > 20 && i < 60 && grp[b] === 0);
  grp[lone] = 1;
  const { conflicts } = engine._audit();
  assert.deepEqual(conflicts.map((b) => [chr[b], chr[engine.lay.next[b]]]), [[0, 1]]);
  await engine.handle({ type: 'reconcile' });
  assert.equal(last('reconciled').cuts, 1);
  assert.deepEqual([...engine.lay.snapshot().counts].sort(), [...span].sort());
});

test('a ring is reported as circular, a rod is not', async () => {
  // contacts fall off with distance around a 400-bin circle, or along a line
  for (const ring of [true, false]) {
    const n = 400, lines = [];
    for (let i = 0; i < n; i++) for (let k = 1; k <= 40; k++) { const j = ring ? (i + k) % n : i + k; if (j < n) lines.push(`c\t${i * 10}\t${i * 10 + 10}\tc\t${j * 10}\t${j * 10 + 10}\t${Math.round(60 / k)}`); }
    for (let i = 0; i < n; i += 7) lines.push(`c\t${i * 10}\t${i * 10 + 10}\td\t0\t10\t1`, `c\t${i * 10}\t${i * 10 + 10}\td\t10\t20\t1`);
    const dir = await mkdtemp(join(tmpdir(), 'igw-'));
    await writeFile(join(dir, 'm.bg2'), lines.join('\n') + '\n');
    const { engine, last, out } = await drive(Engine, nodeEnv({ dataRoot: dir, outDir: dir }), [{ type: 'load', files: [{ name: 'm.bg2', ref: { path: 'm.bg2' } }], opts: { binBp: 10, covZ: 0 } }, { type: 'report' }, { type: 'export', what: 'agp' }]);
    assert.equal(last('report').circular.length, +ring, `ring=${ring}`);
    engine.sampler.topology(0);
    assert.equal(engine.lay.circ[engine.lay.sid[0]], +ring);
    const score = engine.sampler.score;
    engine._rescore();
    assert.ok(Math.abs(score - engine.sampler.score) < 1e-5);
    engine.on_report();
    assert.equal(last('report').circular.length, +ring);
    assert.equal(/topology=circular/.test(out.find((m) => m.name === 'scaffolds.agp').parts[0]), ring);
  }
});
