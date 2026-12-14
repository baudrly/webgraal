import { writeFile } from 'node:fs/promises';
import { join } from 'node:path';

/** Write a dataset as a GRAAL folder, splitting every bin into `split` equal fragments, plus a matching random FASTA. */
export async function writeGraal(ds, dir, split = 1) {
  const frags = ['id\tchrom\tstart_pos\tend_pos\tsize\tgc_content'], fragOf = [];
  for (let b = 0, id = 1; b < ds.n; b++) {
    if (b && ds.binCtg[b] !== ds.binCtg[b - 1]) id = 1;
    fragOf.push(frags.length - 1);
    for (let k = 0; k < split; k++) {
      const s = ds.binStart[b] + Math.round(ds.binLen[b] * k / split), e = ds.binStart[b] + Math.round(ds.binLen[b] * (k + 1) / split);
      frags.push(`${id++}\t${ds.contigs.names[ds.binCtg[b]]}\t${s}\t${e}\t${e - s}\t0.5`);
    }
  }
  const { rowPtr, col, val } = ds.csr, lines = ['id_frag_a\tid_frag_b\tn_contact'];
  for (let u = 0; u < ds.n; u++) for (let k = rowPtr[u]; k < rowPtr[u + 1]; k++) if (col[k] > u) lines.push(`${fragOf[u] + (k % split)}\t${fragOf[col[k]] + ((k >> 1) % split)}\t${val[k]}`);
  const fasta = ds.contigs.names.map((name, c) => {
    let seq = '';
    for (let i = 0, x = c + 1; i < ds.contigs.len[c]; i++) { x = (x * 1103515245 + 12345) >>> 0; seq += 'ACGT'[x >>> 30]; }
    return `>${name} test\n${seq.match(/.{1,70}/g).join('\n')}\n`;
  });
  await writeFile(join(dir, 'fragments_list.txt'), frags.join('\n') + '\n');
  await writeFile(join(dir, 'abs_fragments_contacts_weighted.txt'), lines.join('\n') + '\n');
  await writeFile(join(dir, 'assembly.fa'), fasta.join(''));
}

/** Run an Engine to completion on a list of messages, collecting everything it posts. */
export async function drive(Engine, env, messages) {
  const out = [], engine = new Engine((m) => out.push(m), env);
  for (const m of messages) await engine.handle(m);
  return { out, engine, last: (type) => out.findLast((m) => m.type === type) };
}
