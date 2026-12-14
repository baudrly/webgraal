const NB = 64;          // log-spaced distance classes used to measure the contact law
const SUB = 8;          // lookup-table cells per mean bin length
const MIN_PAIRS = 12;   // bin pairs needed before a distance class is trusted

/**
 * Estimate the contact model from the data under the current layout.
 *
 *   expected(i, j) = f(d_ij) · len_i · len_j / m²   if i and j share a scaffold and d_ij < H
 *                  = v       · len_i · len_j / m²   otherwise
 *
 * f is measured non-parametrically from same-scaffold pixels (pooled-adjacent-violators makes it monotone
 * decreasing; a fitted power law extends it past the longest observed distance), v from between-scaffold
 * pixels, and the horizon H is where f meets v (capped at `horizonBins` mean bin lengths).
 * The Poisson log-likelihood relative to "everything is unlinked" then reduces to
 *
 *   S = Σ_pixels count · W(d)  −  Σ_scaffolds E(length),   W = ln(f / v),   E(L) = ∫ (L − s)(f(s) − v) ds / m²
 *
 * so bin sizes cancel in W and the zero-count term depends on scaffold lengths only.
 */
export function fitModel(ds, lay, horizonBins) {
  const { n, binLen: len, csr: { rowPtr, col, val } } = ds, { sid } = lay;
  let total = 0;
  for (let i = 0; i < n; i++) total += len[i];
  const m = total / n, h0 = horizonBins * m, dMin = m / 4, logMin = Math.log(dMin), kLog = NB / (Math.log(h0) - logMin);
  const cls = (d) => (d <= dMin ? 0 : Math.min(NB - 1, ((Math.log(d) - logMin) * kLog) | 0));
  const cnt = new Float64Array(NB), pairs = new Float64Array(NB), dist = new Float64Array(NB);
  let interSum = 0, interNnz = 0, integer = true, best = new Float32Array(n);
  for (let u = 0; u < n; u++) {
    const su = sid[u];
    let top = 0;
    for (let k = rowPtr[u], e = rowPtr[u + 1]; k < e; k++) {
      const c = val[k], w = col[k];
      if (c > top) top = c;
      if (w < u) continue;
      if (sid[w] !== su) { interSum += c; interNnz++; if (integer && c !== Math.floor(c)) integer = false; continue; }
      const d = lay.distance(u, w);
      if (d < h0) cnt[cls(d)] += c;
    }
    best[u] = top;
  }
  let sq = 0;
  for (const s of lay.scaffolds()) {
    sq += lay.sLen[s] * lay.sLen[s];
    lay.pairsWithin(s, h0, (u, w, d) => {
      const a = len[u] * len[w] / (m * m), b = cls(d);
      pairs[b] += a; dist[b] += a * d;
    });
  }
  // inter-scaffold rate; for sparse integer counts use the zero fraction, which is robust to the minority of
  // "inter" pixels that are really unscaffolded neighbours
  const interPairs = (total * total - sq) / (2 * m * m), frac = interNnz / interPairs;
  let v = interPairs > 0 && interNnz > 0 ? (integer && frac < 0.5 ? -Math.log(1 - frac) : interSum / interPairs) : 0;

  // measured points → monotone non-increasing step function (PAVA, weights = pair counts)
  const ps = [], pf = [], pw = [], raw = [];
  for (let b = 0; b < NB; b++) {
    if (pairs[b] < MIN_PAIRS) continue;
    const s = dist[b] / pairs[b], f = cnt[b] / pairs[b];
    raw.push([s, f]);
    ps.push(s); pf.push(f); pw.push(pairs[b]);
    let k = pf.length - 1;
    while (k > 0 && pf[k - 1] < pf[k]) {
      const wsum = pw[k - 1] + pw[k];
      pf[k - 1] = (pf[k - 1] * pw[k - 1] + pf[k] * pw[k]) / wsum; ps[k - 1] = (ps[k - 1] * pw[k - 1] + ps[k] * pw[k]) / wsum; pw[k - 1] = wsum;
      ps.pop(); pf.pop(); pw.pop(); k--;
    }
  }
  let np = ps.length;
  while (np && pf[np - 1] <= 0) np--;
  let alpha = -1;
  if (np >= 3) {
    // weighted least squares on the log-log points for the tail exponent
    let sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (let k = 0; k < np; k++) { const X = Math.log(ps[k]), Y = Math.log(pf[k]), w = pw[k]; sw += w; sx += w * X; sy += w * Y; sxx += w * X * X; sxy += w * X * Y; }
    const den = sw * sxx - sx * sx;
    if (den > 0) alpha = Math.max(-3, Math.min(-0.3, (sw * sxy - sx * sy) / den));
  }
  ps.length = pf.length = pw.length = np;
  if (!np) {
    // no bin pair shares a scaffold yet (e.g. after "explode"): bootstrap from each bin's strongest partner,
    // which in a fragmented assembly is typically its true neighbour one bin away
    best = best.sort();
    ps.push(m); pf.push(Math.max(best[n >> 1], 1)); np = 1;
  }
  if (!(v > 0)) v = pf[np - 1] * Math.pow(h0 / ps[np - 1], alpha) / 2;
  const f = (s) => {
    if (s <= ps[0]) return pf[0];
    if (s >= ps[np - 1]) return pf[np - 1] * Math.pow(s / ps[np - 1], alpha);
    let k = 1;
    while (ps[k] < s) k++;
    const t = Math.log(s / ps[k - 1]) / Math.log(ps[k] / ps[k - 1]);
    return pf[k - 1] * Math.pow(pf[k] / pf[k - 1], t);
  };

  // lookup tables on a linear grid of step m / SUB
  const step = m / SUB, nT = Math.ceil(h0 / step) + 2, W = new Float32Array(nT), G0 = new Float64Array(nT), G1 = new Float64Array(nT);
  let kH = nT - 1;
  for (let k = SUB >> 1; k < nT - 1; k++) if (f((k + 0.5) * step) <= v) { kH = k; break; }
  const H = Math.min(kH * step, h0);
  for (let k = 0; k < nT - 1; k++) {
    const s = (k + 0.5) * step, g = k < kH ? Math.max(f(s) - v, 0) : 0;
    W[k] = k < kH ? Math.max(Math.log(f(s) / v), 0) : 0;
    const inside = k >= SUB >> 1 ? g * step : 0;   // pairs closer than half a bin do not exist
    G0[k + 1] = G0[k] + inside; G1[k + 1] = G1[k] + inside * s;
  }
  const invM2 = 1 / (m * m), invStep = 1 / step, top = nT - 1;
  /** Expected-contact penalty of a scaffold of length L (bp). */
  const E = (L) => {
    const t = Math.min(L * invStep, top), k = Math.min(t | 0, top - 1), r = t - k;
    return (L * (G0[k] + r * (G0[k + 1] - G0[k])) - (G1[k] + r * (G1[k + 1] - G1[k]))) * invM2;
  };
  /** Expected-contact penalty for closing a scaffold of length L into a circle (pairs that only meet around the join). */
  const wrap = (L) => {
    const t = Math.min(L / 2 * invStep, top), k = Math.min(t | 0, top - 1);
    return (G1[k] + (t - k) * (G1[k + 1] - G1[k])) * invM2;
  };
  // On a ring each separation below L/2 has L possible origins.
  const ringE = (L) => {
    const t = Math.min(L / 2 * invStep, top), k = Math.min(t | 0, top - 1);
    return L * (G0[k] + (t - k) * (G0[k + 1] - G0[k])) * invM2;
  };
  const curve = Array.from({ length: 48 }, (_, i) => { const s = dMin * Math.pow(h0 / dMin, i / 47); return [s, f(s)]; });
  return { m, v, H, step, invStep, W, E, ringE, wrap, alpha, raw, curve, f1: f(m) };
}

/** Full score of a layout under a model; O(nnz). The sampler tracks this incrementally. */
export function fullScore(ds, lay, model) {
  const { n, csr: { rowPtr, col, val } } = ds, { sid } = lay, { W, H, invStep, E } = model;
  let s = 0;
  for (let u = 0; u < n; u++) {
    const su = sid[u];
    for (let k = rowPtr[u], e = rowPtr[u + 1]; k < e; k++) {
      const w = col[k];
      if (w > u && sid[w] === su) { const d = lay.distance(u, w); if (d < H) s += val[k] * W[(d * invStep) | 0]; }
    }
  }
  for (const id of lay.scaffolds()) s -= (lay.circ[id] ? model.ringE : E)(lay.sLen[id]);
  return s;
}
