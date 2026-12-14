#!/usr/bin/env node
import { parseArgs } from 'node:util';
import { mkdir, writeFile, readFile, cp } from 'node:fs/promises';
import { execFile } from 'node:child_process';
import { promisify } from 'node:util';
import { fileURLToPath } from 'node:url';
import { basename, join, resolve } from 'node:path';
import { Engine, DEFAULTS } from '../src/core/engine.js';
import { nodeEnv } from './node-env.mjs';

const USAGE = `instaGRAAL web

  instagraal-web serve [--port 8787] [--host 127.0.0.1] [--data DIR] [--out DIR]
      Serve the app and compute on this machine; open the printed address in a browser.

  instagraal-web scaffold FILE... [options]
      Scaffold without a browser. FILEs: fragments_list.txt + abs_fragments_contacts_weighted.txt,
      a .hic, paired BAM/SAM, a .pairs[.gz] file (optionally with .fai / chrom.sizes), a .cool / .mcool, or 7-column
      pixel text; add the assembly FASTA to also write scaffolds.fa.

      --circular           sample circular and linear topology per scaffold
      repeats.tsv          optional input with contig, start, end and total copy count
      --evidence FILE      extra evidence, repeatable: genetic map or placement table, Bionano .xmap
                           (list its _key.txt too), .paf (transcripts, long reads, or contigs against
                           a reference), or a link table. Append :kind to force map, optical, xmap,
                           paf, bam, sam or links, and @X to set its strength (e.g. markers.tsv:map@2)
      --pyramid F          coarse to fine: scaffold first with bins F times larger, then re-bin to the
                           requested size keeping the layout and run --refine-sweeps more
      --refine-kb N        afterwards re-bin at N kb keeping the layout, and run --refine-sweeps more
      --refine-sweeps N    (default 6)

      --out DIR            output folder (default: instagraal_out)
      --bin-kb N           bin size in kb (default 100)
      --frags-per-bin N    bin by restriction fragments instead (upstream level L = 3^L fragments)
      --cov-z X            merge bins whose coverage is X robust σ below the median (default 3, 0 = off)
      --sweeps N           passes over all bins (default ${DEFAULTS.sweeps})
      --candidates N       partners tried per bin (default ${DEFAULTS.nCand})
      --horizon N          contact horizon in bins (default ${DEFAULTS.horizonBins})
      --t0 X --t1 X        start / end temperature (default ${DEFAULTS.t0} / ${DEFAULTS.t1})
      --chains N           run N independent chains (seeds seed … seed+N-1) as parallel processes and
                           keep the one with the highest score; each holds its own copy of the data
      --seed N             random seed (default ${DEFAULTS.seed})
      --contig-trust X     weight of the input contigs as evidence (default 1, 0 = none)
      --explode            start from single bins, ignoring the input contigs
      --no-refit           keep the initial contact law instead of re-estimating it every sweep
      --no-polish          skip the contig-integrity polish
`;

const { values: o, positionals: [command, ...files] } = parseArgs({
  allowPositionals: true,
  options: {
    port: { type: 'string', default: '8787' }, host: { type: 'string', default: '127.0.0.1' }, data: { type: 'string', default: '.' }, out: { type: 'string' },
    'bin-kb': { type: 'string', default: '100' }, 'frags-per-bin': { type: 'string', default: '0' }, 'cov-z': { type: 'string', default: '3' },
    sweeps: { type: 'string', default: String(DEFAULTS.sweeps) }, candidates: { type: 'string', default: String(DEFAULTS.nCand) }, horizon: { type: 'string', default: String(DEFAULTS.horizonBins) },
    t0: { type: 'string', default: String(DEFAULTS.t0) }, t1: { type: 'string', default: String(DEFAULTS.t1) }, seed: { type: 'string', default: String(DEFAULTS.seed) },
    evidence: { type: 'string', multiple: true, default: [] }, 'refine-kb': { type: 'string' }, pyramid: { type: 'string', default: '1' }, chains: { type: 'string', default: '1' }, 'refine-sweeps': { type: 'string', default: '6' },
    'contig-trust': { type: 'string', default: '1' }, circular: { type: 'boolean', default: false }, explode: { type: 'boolean', default: false }, 'no-refit': { type: 'boolean', default: false }, 'no-polish': { type: 'boolean', default: false },
  },
});

if (command === 'serve') {
  const { serve } = await import('./server.mjs');
  serve({ port: Number(o.port), host: o.host, dataRoot: resolve(o.data), outDir: resolve(o.out ?? '.') });
} else if (command === 'scaffold' && files.length && Number(o.chains) > 1) {
  // independent chains as child processes of this same command; the best final score wins
  const outDir = resolve(o.out ?? 'instagraal_out'), self = fileURLToPath(import.meta.url), drop = new Set(['--chains', '--seed', '--out']);
  const args = process.argv.slice(2).filter((a, i, all) => !drop.has(a.split('=')[0]) && !(drop.has(all[i - 1]) && !a.startsWith('--')));
  const runs = await Promise.all(Array.from({ length: Number(o.chains) }, async (_, k) => {
    const dir = join(outDir, `chain_${k + 1}`), seed = Number(o.seed) + k;
    const { stdout } = await promisify(execFile)(process.execPath, [self, ...args, '--seed', String(seed), '--out', dir], { maxBuffer: 1 << 26 });
    return { dir, seed, score: JSON.parse(await readFile(join(dir, 'session.json'), 'utf8')).score, tail: stdout.trim().split('\n').filter((l) => !l.startsWith('wrote') && !l.startsWith('sweep')).slice(-2).join(' | ') };
  }));
  runs.sort((a, b) => b.score - a.score);
  for (const r of runs) console.log(`seed ${r.seed}  score ${r.score.toFixed(0)}  ${r.tail}`);
  await cp(runs[0].dir, outDir, { recursive: true });
  console.log(`kept seed ${runs[0].seed}: results in ${outDir} (all chains under chain_*/)`);
} else if (command === 'scaffold' && files.length) {
  const outDir = resolve(o.out ?? 'instagraal_out'), writes = [];
  await mkdir(outDir, { recursive: true });
  let failed = false, lastSweep = -1;
  const engine = new Engine((m) => {
    if (m.type === 'error') { failed = true; console.error(`error: ${m.message}`); }
    else if (m.type === 'dataset') console.log(`${m.summary.n} bins of ~${Math.round(m.summary.meanBin / 1000)} kb in ${m.summary.contigs} contigs, ${m.summary.pixels} map pixels`);
    else if (m.type === 'stats' && m.sweep !== lastSweep) { lastSweep = m.sweep; console.log(`sweep ${m.sweep}/${m.sweeps}  scaffolds ${m.scaffolds}  N50 ${(m.n50 / 1e6).toFixed(2)} Mb  gain ${m.score.toFixed(0)}`); }
    else if (m.type === 'done' && m.edits !== null) console.log(`polish: ${m.edits} single-bin corrections, ${m.cuts} cuts where a map contradicts the scaffold`);
    else if (m.type === 'evidence' && m.sources.length > 1) console.log(m.sources.filter((e) => !e.builtin).map((e) => `${e.name}: ${e.stats?.used ?? 0}/${e.stats?.records ?? 0} records used${e.satisfied === null ? '' : `, ${(100 * e.satisfied).toFixed(0)}% satisfied`}`).join('\n'));
    else if (m.type === 'report') console.log(`${m.joins} joins, ${m.breaks} contig breaks, ${m.conflicts} places where a map contradicts a scaffold, ${m.circular.length} circular scaffolds`);
    else if (m.type === 'file') writes.push(writeFile(join(outDir, m.name), m.parts.join('')).then(() => console.log(`wrote ${join(outDir, m.name)}`)));
    else if (m.type === 'saved') console.log(`wrote ${join(outDir, m.name)}`);
  }, nodeEnv({ dataRoot: '/', outDir }));
  const ref = (f) => ({ name: basename(f), ref: { path: resolve(f) } }), sweeps = Number(o.sweeps);
  const evidence = o.evidence.map((spec) => { const [, f, kind, strength] = spec.match(/^(.*?)(?::(map|optical|xmap|paf|bam|sam|links))?(?:@([\d.]+))?$/); return { ...ref(f), kind, strength }; });
  // resolution schedule: an optional coarse first pass, the requested bins, then an optional finer pass
  const target = { binBp: Number(o['bin-kb']) * 1000, fragsPerBin: Number(o['frags-per-bin']) }, coarse = Math.max(1, Number(o.pyramid));
  const finer = [...(coarse > 1 ? [target] : []), ...(o['refine-kb'] ? [{ binBp: Number(o['refine-kb']) * 1000, fragsPerBin: 0 }] : [])];
  const steps = [
    { type: 'load', files: files.map(ref), opts: { binBp: target.binBp * coarse, fragsPerBin: target.fragsPerBin * coarse, covZ: Number(o['cov-z']) } },
    ...(evidence.length ? [{ type: 'evidence_add', files: evidence }] : []),
    { type: 'evidence_set', id: 0, strength: Number(o['contig-trust']) },
    { type: 'init', params: { explode: o.explode, circular: o.circular, horizonBins: Number(o.horizon), seed: Number(o.seed) } },
    { type: 'run', params: { sweeps, nCand: Number(o.candidates), t0: Number(o.t0), t1: Number(o.t1), refit: !o['no-refit'], polish: !o['no-polish'] } },
    ...finer.map((opts, k) => [{ type: 'rebin', opts }, { type: 'run', params: { sweeps: sweeps + (k + 1) * Number(o['refine-sweeps']), t0: Number(o.t1) } }]).flat(),
    { type: 'report' },
    ...['agp', 'info_frags', 'audit', 'session'].map((what) => ({ type: 'export', what })),
    ...(files.some((f) => /\.(fa|fasta|fna)$/i.test(f)) ? [{ type: 'export', what: 'fasta' }] : []),
  ];
  for (const step of steps) { if (!failed) await engine.handle(step); }
  await Promise.all(writes);
  process.exitCode = failed ? 1 : 0;
} else {
  console.log(USAGE);
  process.exitCode = command ? 1 : 0;
}
