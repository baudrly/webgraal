const INK = '#ede9ff', MUTED = '#a69fcb', GRID = 'rgba(166,159,203,0.18)';

/** Compact number: 1234567 → 1.23M. */
export function compact(v) {
  const a = Math.abs(v);
  if (!Number.isFinite(v)) return '–';
  if (a >= 1e9) return `${(v / 1e9).toFixed(2)}G`;
  if (a >= 1e6) return `${(v / 1e6).toFixed(2)}M`;
  if (a >= 1e4) return `${(v / 1e3).toFixed(1)}k`;
  if (a >= 100 || Number.isInteger(v)) return v.toFixed(0);
  return a >= 0.01 ? v.toPrecision(3) : v.toExponential(1);
}

/**
 * Small single-axis chart on a canvas: line and dot series, optional log axes and reference lines,
 * with a crosshair and tooltip on hover. One measure per chart.
 */
export class Chart {
  constructor(canvas, tip, { logX = false, logY = false, xName = '', fmtX = compact, fmtY = compact } = {}) {
    Object.assign(this, { canvas, tip, logX, logY, xName, fmtX, fmtY, series: [], refs: [], hover: null });
    new ResizeObserver(() => this.draw()).observe(canvas);
    canvas.addEventListener('pointermove', (e) => { this.hover = e.offsetX; this.draw(e); });
    canvas.addEventListener('pointerleave', () => { this.hover = null; tip.hidden = true; this.draw(); });
  }

  /** series: [{ pts: [[x, y]], kind: 'line' | 'dots', color, name }], refs: [{ x | y, label }]. */
  set(series, refs = []) { this.series = series; this.refs = refs; this.draw(); }

  draw(event) {
    const { canvas, series, refs } = this, dpr = Math.min(devicePixelRatio, 2), w = canvas.clientWidth, h = canvas.clientHeight;
    if (canvas.width !== w * dpr || canvas.height !== h * dpr) { canvas.width = w * dpr; canvas.height = h * dpr; }
    const g = canvas.getContext('2d');
    g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
    const tx = this.logX ? Math.log10 : (v) => v, ty = this.logY ? Math.log10 : (v) => v;
    const pts = series.flatMap((s) => s.pts).filter((p) => (!this.logX || p[0] > 0) && (!this.logY || p[1] > 0));
    g.font = '11px "Instrument Sans", system-ui, sans-serif'; g.fillStyle = MUTED;
    if (!pts.length) { g.fillText('No data yet', 8, h / 2); return; }
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const [x, y] of pts) { x0 = Math.min(x0, tx(x)); x1 = Math.max(x1, tx(x)); y0 = Math.min(y0, ty(y)); y1 = Math.max(y1, ty(y)); }
    for (const r of refs) if (r.y > 0 || !this.logY) { if (r.y !== undefined) { y0 = Math.min(y0, ty(r.y)); y1 = Math.max(y1, ty(r.y)); } }
    if (x1 === x0) x1 = x0 + 1;
    if (y1 === y0) { y1 += Math.abs(y1) * 0.05 + 1e-9; y0 -= Math.abs(y0) * 0.05 + 1e-9; }
    const L = 60, R = 10, T = 8, B = 18, X = (v) => L + (tx(v) - x0) / (x1 - x0) * (w - L - R), Y = (v) => h - B - (ty(v) - y0) / (y1 - y0) * (h - T - B);
    const inv = (v, log) => (log ? 10 ** v : v);
    g.strokeStyle = GRID; g.lineWidth = 1; g.textBaseline = 'middle'; g.textAlign = 'right';
    for (let k = 0; k <= 2; k++) {
      const v = y0 + (y1 - y0) * k / 2, y = h - B - (h - T - B) * k / 2;
      g.beginPath(); g.moveTo(L, y); g.lineTo(w - R, y); g.stroke();
      g.fillText(this.fmtY(inv(v, this.logY)), L - 6, y);
    }
    g.textBaseline = 'alphabetic'; g.textAlign = 'left'; g.fillText(this.fmtX(inv(x0, this.logX)), L, h - 4);
    g.textAlign = 'right'; g.fillText(`${this.fmtX(inv(x1, this.logX))} ${this.xName}`, w - R, h - 4);
    for (const r of refs) {
      g.strokeStyle = MUTED; g.setLineDash([4, 4]); g.beginPath();
      if (r.y !== undefined) { g.moveTo(L, Y(r.y)); g.lineTo(w - R, Y(r.y)); g.textAlign = 'right'; g.fillText(r.label, w - R, Y(r.y) - 4); }
      else if (tx(r.x) >= x0 && tx(r.x) <= x1) { g.moveTo(X(r.x), T); g.lineTo(X(r.x), h - B); g.textAlign = 'right'; g.fillText(r.label, X(r.x) - 4, T + 10); }
      g.stroke(); g.setLineDash([]);
    }
    for (const s of series) {
      const ok = s.pts.filter((p) => (!this.logX || p[0] > 0) && (!this.logY || p[1] > 0));
      g.strokeStyle = g.fillStyle = s.color; g.lineWidth = 2; g.lineJoin = 'round';
      if (s.kind === 'dots') for (const [x, y] of ok) { g.beginPath(); g.arc(X(x), Y(y), 2.5, 0, 6.2832); g.fill(); }
      else { g.beginPath(); ok.forEach(([x, y], i) => (i ? g.lineTo(X(x), Y(y)) : g.moveTo(X(x), Y(y)))); g.stroke(); if (ok.length === 1) { g.beginPath(); g.arc(X(ok[0][0]), Y(ok[0][1]), 3, 0, 6.2832); g.fill(); } }
    }
    if (this.hover === null || !event) return;
    // crosshair on the nearest point of the first series
    const main = series[0].pts.filter((p) => (!this.logX || p[0] > 0) && (!this.logY || p[1] > 0));
    let best = main[0];
    for (const p of main) if (Math.abs(X(p[0]) - this.hover) < Math.abs(X(best[0]) - this.hover)) best = p;
    if (!best) return;
    g.strokeStyle = INK; g.lineWidth = 1; g.beginPath(); g.moveTo(X(best[0]), T); g.lineTo(X(best[0]), h - B); g.stroke();
    g.fillStyle = INK; g.beginPath(); g.arc(X(best[0]), Y(best[1]), 4, 0, 6.2832); g.fill();
    this.tip.textContent = `${this.fmtX(best[0])} ${this.xName}: ${this.fmtY(best[1])}`;
    this.tip.hidden = false; this.tip.style.left = `${event.clientX + 12}px`; this.tip.style.top = `${event.clientY + 12}px`;
  }
}
