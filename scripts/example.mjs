// Writes the small example dataset that ships with the site: a simulated fragmented assembly with its Hi-C
// contacts in GRAAL format, the FASTA, and three kinds of extra evidence in the file formats the app reads.
import { writeFile, mkdir } from 'node:fs/promises';
import { join } from 'node:path';
import { synthesize } from '../src/core/synth.js';
import { writeGraal } from '../test/helpers.mjs';

export async function writeExample(dir) {
  await mkdir(dir, { recursive: true });
  // simulated at fragment resolution (1 kb), so re-binning finer than the default 2 kb reveals real structure
  const ds = synthesize({ chromosomes: 4, binsPerChromosome: 280, binBp: 1000, contigBins: 12, depth: 5, chimeras: 0.06, seed: 21, geneticMap: true, opticalMap: true, transcripts: true });
  await writeGraal(ds, dir, 1);
  const [genetic, optical, rna] = ds.evidence.map((e) => e.raw), name = (c) => ds.contigs.names[c], bp = (x) => Math.round(x);
  await writeFile(join(dir, 'genetic_map.tsv'), ['contig\tpos\tlg\tcM', ...genetic.ctg.map((c, i) => `${name(c)}\t${bp(genetic.pos[i])}\tLG${genetic.grp[i] + 1}\t${genetic.gpos[i].toFixed(2)}`)].join('\n') + '\n');
  await writeFile(join(dir, 'optical.placements.tsv'), ['contig\tpos\tmap\tmpos', ...optical.ctg.map((c, i) => `${name(c)}\t${bp(optical.pos[i])}\tom${optical.grp[i]}\t${bp(optical.gpos[i])}`)].join('\n') + '\n');
  // each transcript aligns in two 300 bp blocks, one on either side of the junction it supports
  const paf = rna.a.flatMap((a, i) => {
    const b = rna.b[i], block = (q0, c, t0) => [`tx${i}`, 600, q0, q0 + 300, '+', name(c), ds.contigs.len[c], Math.max(0, t0), Math.max(0, t0) + 300, 290, 300, 60].join('\t');
    return [block(0, a, bp(rna.pa[i]) - 300), block(300, b, bp(rna.pb[i]))];
  });
  await writeFile(join(dir, 'transcripts.paf'), paf.join('\n') + '\n');
  const manifest = {
    note: 'Simulated example: 4 chromosomes, 1.1 Mb, cut into contigs with 6 % chimeras.',
    data: ['fragments_list.txt', 'abs_fragments_contacts_weighted.txt', 'assembly.fa'], opts: { binBp: 0, fragsPerBin: 2, covZ: 0 },
    evidence: [{ name: 'genetic_map.tsv', kind: 'map' }, { name: 'optical.placements.tsv', kind: 'optical' }, { name: 'transcripts.paf', kind: 'paf' }],
  };
  await writeFile(join(dir, 'manifest.json'), JSON.stringify(manifest, null, 1));
  return ds;
}
