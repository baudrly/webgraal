/**
 * Contig-integrity polishing, the counterpart of upstream's parse_info_frags.py.
 * A single bin carries little signal, so the sampler occasionally leaves one flipped, stranded or wedged inside
 * another contig. Where the original assembly disagrees with such a single-bin deviation, the assembly wins:
 *   1. flip a bin back if a neighbour is its original neighbour in the opposite strand;
 *   2. pull out a foreign bin wedged between two bins that were adjacent in the original contig;
 *   3. re-insert an isolated bin between (or next to) its original neighbours.
 * Operates on a snapshot ({ order, oris, counts }) and returns the edited snapshot plus the number of edits.
 */
export function polish(ds, snap) {
  const { binCtg } = ds, n = ds.n;
  let scaffolds = [], edits = 0;
  for (let s = 0, a = 0; s < snap.counts.length; a += snap.counts[s++]) scaffolds.push(Array.from({ length: snap.counts[s] }, (_, i) => [snap.order[a + i], snap.oris[a + i]]));
  const rings = new Set(scaffolds.filter((_, i) => snap.circular?.[i]));
  const sameCtg = (a, b) => b >= 0 && b < n && binCtg[a] === binCtg[b];
  // does entry `r` directly continue entry `l` along the original contig?
  const continues = (l, r) => +(l !== undefined && r !== undefined && l[1] === r[1] && r[0] === l[0] + l[1] && sameCtg(l[0], r[0]));

  for (let round = 0, changed = true; changed && round < 8; round++) {
    changed = false;
    // 1. single-bin inversions
    for (const sc of scaffolds) {
      for (let i = 0; i < sc.length; i++) {
        const e = sc[i], flipped = [e[0], -e[1]];
        const now = continues(sc[i - 1], e) + continues(e, sc[i + 1]), alt = continues(sc[i - 1], flipped) + continues(flipped, sc[i + 1]);
        if (alt > now) { e[1] = -e[1]; edits++; changed = true; }
      }
    }
    // 2. foreign single-bin insertions
    const out = [];
    for (const sc of scaffolds) {
      for (let i = sc.length - 2; i > 0; i--) {
        const l = sc[i - 1], r = sc[i + 1];
        if (continues(l, r)) { out.push([[sc[i][0], 1]]); sc.splice(i, 1); edits++; changed = true; }
      }
    }
    scaffolds.push(...out);
    // 3. re-insert isolated bins beside their original neighbours
    const where = new Map();
    scaffolds.forEach((sc, si) => sc.forEach((e, i) => where.set(e[0], [si, i])));
    for (let si = 0; si < scaffolds.length; si++) {
      if (scaffolds[si].length !== 1) continue;
      const b = scaffolds[si][0][0];
      for (const d of [-1, 1]) {
        if (!sameCtg(b, b + d)) continue;
        const [ti, k] = where.get(b + d), tgt = scaffolds[ti];
        if (ti === si || tgt.length < 2) continue;
        // the neighbour b+d sits at tgt[k] with strand o; b belongs on the side that points back towards it
        const o = tgt[k][1], at = d * o > 0 ? k : k + 1, across = tgt[d * o > 0 ? k - 1 : k + 1];
        if (across && !(sameCtg(b, b - d) && across[0] === b - d && across[1] === o)) continue;   // slot is taken by something else
        tgt.splice(at, 0, [b, o]); scaffolds[si] = []; edits++; changed = true;
        tgt.forEach((e, i) => where.set(e[0], [ti, i]));
        break;
      }
    }
    scaffolds = scaffolds.filter((sc) => sc.length);
  }
  const order = new Int32Array(n), oris = new Int8Array(n), counts = Int32Array.from(scaffolds, (sc) => sc.length);
  let w = 0;
  for (const sc of scaffolds) for (const [b, o] of sc) { order[w] = b; oris[w++] = o; }
  return { snap: { order, oris, counts, sampled: snap.sampled, circular: scaffolds.map(sc => rings.has(sc)) }, edits };
}
