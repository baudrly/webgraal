/** Seedable xoshiro128** generator with the few distributions the engine needs. */
export class Rng {
  constructor(seed = 1) {
    // splitmix32 expansion of the seed into the 128-bit state
    let s = seed >>> 0;
    const next = () => {
      s = (s + 0x9e3779b9) | 0;
      let z = s;
      z = Math.imul(z ^ (z >>> 16), 0x85ebca6b);
      z = Math.imul(z ^ (z >>> 13), 0xc2b2ae35);
      return (z ^ (z >>> 16)) >>> 0;
    };
    this.a = next(); this.b = next(); this.c = next(); this.d = next();
  }

  /** Uniform 32-bit unsigned integer. */
  u32() {
    const r = Math.imul(this.b, 5);
    const out = Math.imul((r << 7) | (r >>> 25), 9) >>> 0;
    const t = this.b << 9;
    this.c ^= this.a; this.d ^= this.b; this.b ^= this.c; this.a ^= this.d;
    this.c ^= t;
    this.d = (this.d << 11) | (this.d >>> 21);
    return out;
  }

  /** Uniform float in [0, 1). */
  f() { return this.u32() * 2.3283064365386963e-10; }

  /** Uniform integer in [0, n). */
  int(n) { return (this.f() * n) | 0; }

  /** Standard normal (Box-Muller, one variate per call). */
  normal() {
    return Math.sqrt(-2 * Math.log(1 - this.f())) * Math.cos(6.283185307179586 * this.f());
  }

  /** Poisson variate: inversion for small means, PTRS (Hörmann 1993) otherwise. */
  poisson(lam) {
    if (lam < 10) {
      const limit = Math.exp(-lam);
      let k = 0, p = this.f();
      while (p > limit) { k++; p *= this.f(); }
      return k;
    }
    const sl = Math.sqrt(lam), b = 0.931 + 2.53 * sl, a = -0.059 + 0.02483 * b;
    const invAlpha = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2), logLam = Math.log(lam);
    for (;;) {
      const u = this.f() - 0.5, v = this.f(), us = 0.5 - Math.abs(u);
      const k = Math.floor((2 * a / us + b) * u + lam + 0.43);
      if (us >= 0.07 && v <= vr) return k;
      if (k < 0 || (us < 0.013 && v > us)) continue;
      if (Math.log(v) + Math.log(invAlpha) - Math.log(a / (us * us) + b) <= -lam + k * logLam - lgamma(k + 1)) return k;
    }
  }

  /** In-place Fisher-Yates shuffle of the first n entries of a typed array. */
  shuffle(arr, n = arr.length) {
    for (let i = n - 1; i > 0; i--) {
      const j = this.int(i + 1), t = arr[i];
      arr[i] = arr[j]; arr[j] = t;
    }
    return arr;
  }
}

/** log Γ(x) by the Lanczos approximation (g = 7, n = 9), |error| < 1e-13 for x > 0. */
export function lgamma(x) {
  const g = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
    -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  x -= 1;
  let a = g[0];
  const t = x + 7.5;
  for (let i = 1; i < 9; i++) a += g[i] / (x + i);
  return 0.9189385332046727 + (x + 0.5) * Math.log(t) - t + Math.log(a);
}
