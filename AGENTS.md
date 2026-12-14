# instaGRAAL web — project context

Browser-native Hi-C genome scaffolder (rewrite of github.com/baudrly/instagraal). One engine, three hosts:
Web Worker, page main thread, Node (WebSocket server and CLI). Read HANDOFF.md before starting work: it has the
current state, what is verified, and the backlog.

## Commands (all verified on Node 22)

```
npm install
npm run build        # node build.mjs → dist/index.html, dist/vendor/h5wasm.js, dist/example/*
npm test             # node --test test/*.test.mjs  (19 tests, source-level: no build needed)
npm run test:ui      # node test/ui/smoke.mjs: Playwright against dist/index.html; build first.
                     # needs `npx playwright install chromium`, or PW_CHANNEL=chrome to use an installed Chrome
node server/cli.mjs serve --port 8787 --data DIR      # static site + WebSocket engine
node server/cli.mjs scaffold FILES... --out DIR       # headless; see `node server/cli.mjs` for flags
```

There is no linter or formatter config. There is no bundler config besides build.mjs (esbuild).

## Layout

- `src/core/` engine, no DOM, no Node APIs: `engine.js` (message handler), `sampler.js` (proposals, exact
  incremental score), `model.js` (contact law, tables), `layout.js` (linked-list scaffolds), `evidence.js`
  (maps/links parsing, binding, audit), `io.js` (streaming parsers, cooler), `export.js`, `polish.js`,
  `synth.js` (simulator with truth), `sparse.js`, `wire.js`, `rng.js`.
- `src/ui/` page: `index.html` (markup + CSS), `main.js`, `mapview.js` and `fold3d.js` (three.js), `charts.js`,
  `transport.js` (worker / page / remote), `env.js` (browser I/O).
- `server/` Node: `cli.mjs`, `server.mjs`, `node-env.mjs`.
- `scripts/example.mjs` writes `dist/example/`. `test/helpers.mjs` has `writeGraal` and `drive`.

## Rules that hold everywhere

- `src/core` must stay runnable in a worker and in Node: no `window`, `document`, `fs`. All I/O goes through the
  `env` object passed to `Engine` (see the class comment in `engine.js`).
- Engine messages are `{ type, ... }`; handlers are `on_<type>`. Everything except `pause`, `params`, `frame`
  runs through one promise queue in arrival order. Replies go through `post`. Client→server messages must be
  JSON-serialisable; typed arrays travel only server→client (`wire.js`).
- The sampler's invariant: `sampler.score` equals `engine._rescore()` after any sequence of moves. Any new score
  term must (1) vanish for pairs farther apart than `model.H`, (2) be added to `_select`/`_eval` and to the full
  recomputation, (3) keep the drift tests green (`core.test.mjs` test 2, `evidence.test.mjs` "incremental score").
- A proposal is a re-concatenation of pieces (`cfg(...)` tables at the top of `sampler.js`). Pixels inside one
  piece cancel and are filtered out in `_select`; do not "optimise" that away.
- Layouts leave the engine as snapshots `{ order, oris, counts }` and are persisted as named runs
  (`namedRuns` / `layoutFromRuns`) so they survive re-binning. Do not persist bin indices.
- Hot loops use typed arrays and no allocation; keep them monomorphic. Style: dense ES modules, JSDoc on
  exported functions, comments say why. No placeholders or TODO stubs.
- UI text: sentence case, plain verbs, set with `textContent` (never innerHTML with data).
- `dist/index.html` and `dist/example/` are generated but committed (so the page works from a checkout);
  `dist/vendor/` is ignored. Edit `src/`, rebuild, commit both. The worker bundle is embedded in `index.html` as a string
  (`__WORKER_SRC__`), so a UI-only edit still needs `npm run build`.

## Testing a UI change

`test/ui/smoke.mjs` is the pattern: system or bundled Chromium with
`--use-gl=angle --use-angle=swiftshader --enable-unsafe-swiftshader`; `window.instagraal = { state, map, fold, send }`
is exposed for scripting. For screenshots set `instagraal.state.loop = false` and step the 3D view with
`instagraal.fold._relax()`. A report is requested whenever a run stops, including at start-up, so wait on its content.

## Pitfalls already hit

- `a ||= f(i++)` short-circuits and stops incrementing: caused an infinite loop in `mergeLowCoverage`.
- `res.writeHead(200).end(await readFile(...))` throws after headers are sent on a missing file.
- Test fixtures that split bins into fragments must assign contacts by position; arbitrary assignment makes
  fine-resolution runs fit noise (`writeGraal(ds, dir, split)` with `split > 1` is only valid for load tests).
- Evidence that pulls bins "as close as possible" scrambles local order; links carry an allowed distance (`gap`).
