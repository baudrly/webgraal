// Browser smoke test: opens the built page over HTTP, lets the worker scaffold the default simulated genome and
// checks the result and the three views. Run after `npm run build`. PW_CHANNEL=chrome uses an installed Chrome.
import assert from 'node:assert/strict';
import { serve } from '../../server/server.mjs';
import { once } from 'node:events';
import { chromium } from 'playwright';

const browser = await chromium.launch({ executablePath: process.env.PW_EXECUTABLE, channel: process.env.PW_CHANNEL || undefined, args: ['--use-gl=angle', '--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'] });
const server = serve({ port: 0 });
try {
  await once(server, 'listening');
  const page = await browser.newPage({ viewport: { width: 1400, height: 1000 } }), errors = [];
  page.on('console', m => { if (/THREE.WebGLProgram: Shader Error|GL_INVALID_OPERATION/.test(m.text())) errors.push(m.text()); });
  page.on('pageerror', (e) => errors.push(String(e)));
  await page.goto(process.env.PW_SITE || 'http://127.0.0.1:' + server.address().port);
  await page.waitForFunction(() => window.instagraal?.state.layout && window.instagraal.state.stats, null, { timeout: 60000 });
  assert.equal(await page.evaluate(() => window.instagraal.state.link.kind), 'worker');
  const before = await page.evaluate(() => window.instagraal.state.stats.scaffolds);
  await page.fill('#pSweeps', '8');
  await page.click('#run');
  await page.waitForFunction(() => { const s = window.instagraal.state; return !s.running && s.stats.sweep >= 8 && s.report?.joins > 0; }, null, { timeout: 180000 });
  const after = await page.evaluate(() => { const { stats, report } = window.instagraal.state; return { scaffolds: stats.scaffolds, f1: stats.truth.f1, joins: report.joins, rows: document.querySelectorAll('#joins tbody tr').length, canvases: document.querySelectorAll('#mapHost canvas, #foldHost canvas').length, sources: document.querySelectorAll('#evList li').length }; });
  assert.ok(after.scaffolds < before / 4, `scaffolds ${before} → ${after.scaffolds}`);
  assert.ok(after.f1 > 0.95, `F1 ${after.f1}`);
  assert.ok(after.joins > 0 && after.rows > 0, 'joins table is empty');
  assert.deepEqual([after.canvases, after.sources], [3, 1]);
  // (the report requested when the run stops replaces the empty one from start-up, hence the wait on joins above)
  // relief mode and a zoom must not throw
  await page.click('#mRelief');
  await page.click('#mFlat');
  await page.evaluate(() => window.instagraal.map.setView(10, 200, 10, 200));
  await page.waitForTimeout(500);
  // Picking a colour isolates the matching strand. Fit and spin should work independently.
  await page.click('#foldKey button[value="1"]');
  assert.equal(await page.inputValue('#foldSelect'), '1');
  assert.equal(await page.evaluate(() => instagraal.fold.strands.paths.length), 1);
  await page.click('#foldSpin');
  assert.equal(await page.getAttribute('#foldSpin', 'aria-pressed'), 'false');
  await page.click('#foldFit');
  await page.click('#foldKey button[value="1"]');
  assert.equal(await page.inputValue('#foldSelect'), '-1');
  assert.equal(await page.evaluate(() => instagraal.fold.strands.paths.length), after.scaffolds);
  if (await page.isVisible('#foldExpand')) {
    await page.click('#foldExpand');
    await page.waitForFunction(() => document.fullscreenElement?.id === 'foldHost');
    await page.click('#foldExpand');
    await page.waitForFunction(() => !document.fullscreenElement);
  }
  await page.click('#srcFiles');
  await page.click('#example');
  await page.waitForFunction(() => instagraal.state.ds.summary.canRebin && document.querySelectorAll('#evList li').length === 4);
  const bins = await page.evaluate(() => instagraal.state.ds.summary.n);
  await page.fill('#pSweeps', '2');
  await page.fill('#pChains', '2');
  await page.fill('#pPyramid', '2');
  await page.fill('#pRefine', '1');
  await page.check('#pCircular');
  await page.click('#run');
  await page.waitForFunction(() => {
    const s = instagraal.state;
    if (document.querySelector('#toast.bad:not([hidden])')) throw Error(document.querySelector('#toast').textContent);
    return !s.running && s.chains && s.layout && s.stats.sweep === 3;
  }, null, { timeout: 90000 });
  const result = await page.evaluate(() => {
    const { stats, chains, ds, layout } = instagraal.state;
    return { chains, score: stats.score, bins: ds.summary.n, ringFlags: layout.circular.length, count: stats.scaffolds };
  });
  assert.equal(result.bins, bins);
  assert.equal(result.ringFlags, result.count);
  assert.deepEqual(result.chains.map(c => c.seed), [1, 2]);
  assert.equal(result.score, Math.max(...result.chains.map(c => c.score)));
  // A circular scaffold closes the tube without adding end caps. A singleton is still visible.
  const shape = await page.evaluate(() => {
    const { fold, state } = instagraal;
    state.loop = false;
    fold.setData({ nBeads: 5, beadOfBin: [0, 1, 2, 3, 4], links: [] });
    fold.setLayout({ order: [0, 1, 2, 3, 4], counts: [4, 1], circular: [1, 0] });
    fold.frame();
    const caps = fold.strands.tips.count;
    fold.isolate(0);
    fold.frame();
    return [caps, fold.strands.tips.count, fold.nBonds, fold.strands.tubes.geometry.attributes.position.array.every(Number.isFinite)];
  });
  assert.deepEqual(shape, [1, 0, 4, true]);
  assert.deepEqual(errors, []);
  console.log(`ui smoke test passed: ${before} → ${after.scaffolds} scaffolds, F1 ${after.f1.toFixed(3)}`);
} finally {
  server.close();
  await browser.close();
}
