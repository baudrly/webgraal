import test from 'node:test';
import assert from 'node:assert/strict';
import { mkdtemp, writeFile, readFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { Rng } from '../src/core/rng.js';
import { CooBuilder } from '../src/core/sparse.js';
import { synthesize, accuracy } from '../src/core/synth.js';
import { Layout } from '../src/core/layout.js';
import { fitModel, fullScore } from '../src/core/model.js';
import { Sampler, buildCandidates } from '../src/core/sampler.js';
import { polish } from '../src/core/polish.js';
import { toAGP, scaffoldRuns } from '../src/core/export.js';
import { encode, decode } from '../src/core/wire.js';
import { Engine } from '../src/core/engine.js';
import { nodeEnv } from '../server/node-env.mjs';
import { writeGraal, drive } from './helpers.mjs';

test('CooBuilder merges duplicates and builds a sorted symmetric CSR', () => {
  const b = new CooBuilder(5, 2);
  for (const [i, j, v] of [[3, 1, 2], [1, 3, 5], [0, 4, 1], [2, 2, 9], [4, 0, 1], [1, 2, 4]]) b.push(i, j, v);
  const { rowPtr, col, val } = b.toCSR();
  assert.deepEqual([...rowPtr], [0, 1, 3, 4, 5, 6]);
  assert.deepEqual([...col], [4, 2, 3, 1, 1, 0]);
  assert.deepEqual([...val], [2, 4, 7, 4, 7, 2]);
});

test('incremental score stays equal to a full recomputation through thousands of moves', () => {
  const ds = synthesize({ chromosomes: 3, binsPerChromosome: 120, contigBins: 5, depth: 20, seed: 11 });
  const lay = new Layout(ds), s = new Sampler(ds, lay, buildCandidates(ds, 12), 12, new Rng(5)), model = fitModel(ds, lay, 24);
  s.setModel(model); s.score = fullScore(ds, lay, model);
  let moves = 0;
  for (let sweep = 0; sweep < 6; sweep++) for (let a = 0; a < ds.n; a++) if (s.step(a, 5, sweep < 3 ? 25 : 1) >= 0) moves++;   // hot sweeps accept near-random moves
  const full = fullScore(ds, lay, model);
  assert.ok(moves > 200, `only ${moves} moves accepted`);
  assert.ok(Math.abs(s.score - full) < 1e-6 * Math.abs(full), `drift ${s.score - full}`);
  // structural invariants: every bin in exactly one scaffold, links and coordinates consistent
  const snap = lay.snapshot();
  assert.equal(new Set(snap.order).size, ds.n);
  assert.equal(snap.counts.reduce((a, b) => a + b, 0), ds.n);
  for (let p = 1, c = 0, left = snap.counts[0]; p < ds.n; p++) {
    if (--left === 0) { left = snap.counts[++c]; continue; }
    assert.equal(lay.prev[snap.order[p]], snap.order[p - 1]);
    assert.ok(lay.x[snap.order[p]] > lay.x[snap.order[p - 1]]);
  }
});

test('engine recovers simulated chromosomes, including from exploded bins and chimeric contigs', async () => {
  for (const explode of [false, true]) {
    const { last } = await drive(Engine, nodeEnv({ dataRoot: '/', outDir: tmpdir() }), [
      { type: 'synth', opts: { chromosomes: 4, binsPerChromosome: 150, contigBins: 8, depth: 30, chimeras: 0.1, seed: 3 } },
      { type: 'init', params: { explode, seed: 2 } }, { type: 'run', params: { sweeps: 12 } }, { type: 'polish' },
    ]);
    const s = last('stats');
    assert.ok(s.truth.f1 > 0.97, `explode=${explode}: F1 ${s.truth.f1}`);
    assert.equal(s.truth.misjoins, 0);
    assert.ok(s.scaffolds <= 6, `${s.scaffolds} scaffolds for 4 chromosomes`);
  }
});

test('GRAAL files load, bin, scaffold and export end to end', async () => {
  const dir = await mkdtemp(join(tmpdir(), 'igw-')), ds = synthesize({ chromosomes: 3, binsPerChromosome: 80, contigBins: 6, binBp: 3000, depth: 30, seed: 9 });
  await writeGraal(ds, dir, 3);
  const files = ['fragments_list.txt', 'abs_fragments_contacts_weighted.txt', 'assembly.fa'].map((name) => ({ name, ref: { path: join(dir, name) } }));
  const { out, last } = await drive(Engine, nodeEnv({ dataRoot: dir, outDir: dir }), [
    { type: 'load', files, opts: { binBp: 0, fragsPerBin: 3, covZ: 0 } }, { type: 'run', params: { sweeps: 10 } },
    { type: 'export', what: 'agp' }, { type: 'export', what: 'fasta' }, { type: 'export', what: 'info_frags' },
  ]);
  assert.equal(last('error'), undefined);
  assert.equal(last('dataset').summary.n, ds.n);
  assert.equal(last('dataset').summary.pixels, ds.csr.col.length / 2);
  assert.ok(last('stats').scaffolds <= 5);
  const agp = out.find((m) => m.name === 'scaffolds.agp').parts[0], fa = await readFile(join(dir, 'scaffolds.fa'), 'utf8'), src = await readFile(join(dir, 'assembly.fa'), 'utf8');
  // every scaffold sequence must have the length the AGP promises, and all input bases must be placed exactly once
  const agpLen = new Map(), seqLen = new Map();
  for (const l of agp.split('\n')) if (l && l[0] !== '#') { const f = l.split('\t'); agpLen.set(f[0], Number(f[2])); }
  for (const rec of fa.split('>').slice(1)) { const [name, ...lines] = rec.split('\n'); seqLen.set(name, lines.join('').length); assert.ok(lines.every((x) => x.length <= 80)); }
  assert.deepEqual([...seqLen], [...agpLen]);
  const count = (text) => (text.replace(/>.*\n/g, '').match(/[ACGT]/g) ?? []).length;
  assert.equal(count(fa), count(src));
  assert.match(out.find((m) => m.name === 'info_frags.txt').parts[0], /^>3C-assembly\|contig_0\ninit_contig\tid_frag\torientation\tstart\tend\n/);
});

test('reverse-strand runs are written as reverse complements', async () => {
  const dir = await mkdtemp(join(tmpdir(), 'igw-'));
  await writeFile(join(dir, 'a.fa'), '>c1\nAACC\nGGTT\nAC\n>c2\nTTTTGGGG\n');
  await writeFile(join(dir, 'x.pairs'), '#chromsize: c1 10\n#chromsize: c2 8\nr\tc1\t1\tc1\t7\nr\tc1\t2\tc2\t3\n');
  const files = ['a.fa', 'x.pairs'].map((name) => ({ name, ref: { path: join(dir, name) } }));
  const { engine, last } = await drive(Engine, nodeEnv({ dataRoot: dir, outDir: dir }), [{ type: 'load', files, opts: { binBp: 5, covZ: 0 } }]);
  assert.equal(last('dataset').summary.n, 4);
  engine.lay.restore({ order: [3, 2, 1, 0], oris: [-1, -1, 1, -1], counts: [3, 1] });
  await engine.handle({ type: 'export', what: 'fasta' });
  // scaffold 1 = revcomp(c2) + gap + c1[5:10]; scaffold 2 = revcomp(c1[0:5])
  assert.equal(await readFile(join(dir, 'scaffolds.fa'), 'utf8'), `>scaffold_1\nCCCCAAAA${'N'.repeat(72)}\n${'N'.repeat(28)}GTTAC\n>scaffold_2\nCGGTT\n`);
  const runs = scaffoldRuns(engine.ds, engine.lay.snapshot());
  assert.deepEqual(runs[0].runs, [{ ctg: 1, start: 0, end: 8, ori: -1, gap: 0, sized: false }, { ctg: 0, start: 5, end: 10, ori: 1, gap: 100, sized: false }]);
  assert.match(toAGP(engine.ds, engine.lay.snapshot()), /scaffold_1\t1\t8\t1\tW\tc2\t1\t8\t-\nscaffold_1\t9\t108\t2\tU\t100/);
});

test('pixel text from cooler dump --join is regrouped into bins', async () => {
  const dir = await mkdtemp(join(tmpdir(), 'igw-'));
  await writeFile(join(dir, 'm.bg2'), 'b\t0\t10\tb\t10\t20\t4\na\t0\t10\ta\t10\t20\t7\na\t10\t20\tb\t0\t10\t2\na\t20\t30\ta\t30\t40\t5\n');
  const { last } = await drive(Engine, nodeEnv({ dataRoot: dir, outDir: dir }), [{ type: 'load', files: [{ name: 'm.bg2', ref: { path: join(dir, 'm.bg2') } }], opts: { binBp: 20, covZ: 0 } }]);
  const d = last('dataset');
  assert.deepEqual(d.names, ['b', 'a']);
  assert.deepEqual([...d.binCtg], [0, 1, 1]);   // b → one 20 bp bin, a → two
  assert.equal(d.summary.pixels, 1);            // only a[0:20] × b survives: the other pixels fall inside one bin
});

test('polish undoes single-bin flips, insertions and ejections', () => {
  const ds = { n: 8, binCtg: Int32Array.from([0, 0, 0, 0, 1, 1, 1, 1]) };
  const { snap, edits } = polish(ds, { order: Int32Array.from([0, 1, 5, 2, 3, 7, 6, 4]), oris: Int8Array.from([1, -1, 1, 1, 1, -1, -1, -1]), counts: Int32Array.from([5, 3]) });
  assert.ok(edits >= 3);
  assert.deepEqual([...snap.order], [0, 1, 2, 3, 7, 6, 5, 4]);
  assert.deepEqual([...snap.oris], [1, 1, 1, 1, -1, -1, -1, -1]);
});

test('wire format round-trips typed arrays', () => {
  const msg = { type: 'layout', order: Int32Array.from([3, 1, 2]), oris: Int8Array.from([1, -1, 1]), nested: { v: Float32Array.from([0.5]), d: new Float64Array([1e300]) }, s: 'x' };
  assert.deepEqual(decode(encode(msg)), msg);
});

test('accuracy is perfect for the true layout', () => {
  const ds = synthesize({ chromosomes: 2, binsPerChromosome: 30, seed: 1 }), order = Int32Array.from({ length: ds.n }, (_, i) => i).sort((a, b) => ds.truth.chr[a] - ds.truth.chr[b] || ds.truth.pos[a] - ds.truth.pos[b]);
  const counts = Int32Array.from(ds.truth.span);
  assert.deepEqual(accuracy(ds.truth, { order, counts }), { precision: 1, recall: 1, f1: 1, misjoins: 0 });
});
