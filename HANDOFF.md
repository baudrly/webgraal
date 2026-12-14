# Handoff — instaGRAAL web, 2026-12-14

State of the project at handoff, for the agent taking over. `AGENTS.md` has the standing rules and commands;
`README.md` is the user-facing description. This file is the part that goes stale: update or delete it as you go.

## What exists and works

| Area | Status | Evidence |
|---|---|---|
| Hi-C scaffolding engine (exact incremental likelihood, heat-bath moves, whole-scaffold joins, annealing, contact-law refit) | working | `npm test`; simulated genomes recover to adjacency F1 ≥ 0.99 at ordinary depth |
| Input contigs as evidence (contig prior) | working | hard simulated case went 0.81 → 0.975 F1 |
| Extra evidence: genetic map, optical map (XMAP + key, placement table), PAF (transcripts / long reads / reference), link table | working on simulated and hand-written inputs | `test/evidence.test.mjs` |
| Map veto in sampling + cut at weakest junction when a scaffold mixes map groups | working | fusion test in `evidence.test.mjs`; drift test covers the score term |
| Loaders: GRAAL folder, `.pairs(.gz)`, `cooler dump` text, `.cool`/`.mcool` | working | tests; `.cool` also checked in Chrome over http |
| Exports: AGP 2.1, info_frags.txt, FASTA, joins.csv audit, session JSON (bin-size independent) | working | tests check AGP/FASTA lengths and reverse complements |
| Re-binning with layout carried over, circular detection, polish | working | tests |
| UI: map (flat + 3D relief), 3D fold, ribbon, joins table with View/Cut, evidence list, charts | working in headless Chrome | manual Playwright runs, not checked in |
| Node server (static site + WebSocket engine, uploads, data-folder paths) and CLI | working | exercised by hand; CLI on 18,853 bins: 26 s |
| GitHub Pages workflow | pushed to `main`; its run was not observed from the authoring session | `.github/workflows/pages.yml`. Needs Settings → Pages → Source: GitHub Actions, and a paid plan while the repository is private |
| Gap sizes from bp-scale maps in AGP/FASTA | working | test in `evidence.test.mjs` |
| CLI `--chains N` (parallel seeds, best score kept) and `--pyramid F` (coarse first) | working on the example | run by hand |
| Browser smoke test | working locally with system Chrome | `npm run test:ui`; in CI it uses Playwright's Chromium, not yet seen green there |

## Not verified — treat as unknown

- **No real data has been through it.** Every number comes from `src/core/synth.js`. First job on real libraries:
  check the contact-law fit (`model.js`), the low-coverage merge, and memory on a full-size matrix.
- Whether the Pages workflow goes green, `?data=` URL loading from a third-party host, and `.cool` on a claude.ai-hosted page.
- XMAP parsing against a real Bionano file (side detection uses only the key file's ids).
- Remote mode with evidence uploads was not re-tested after the engine queue change.
- Default strengths (`STRENGTH` in `evidence.js`), `VETO` in `engine.js`, the 98th-percentile distance bound for
  map links, and the circular threshold (2× `wrap`) are tuned by eye on a few simulations.
- Whether a genetic map helps or slightly hurts adjacency: differences seen (0.994 vs 0.982–0.988 F1) are within
  seed noise of single runs. Needs replicates.

## Backlog, in the order I would take it

1. **Real-data validation.** Take a public Hi-C set with a known reference (yeast or a bacterium is enough),
   scaffold a shredded assembly, compare to truth. Add the result to README "Measured here". Expect to tune
   `fitModel` (few same-scaffold pairs at start when contigs are short) and `covZ`.
2. **More browser tests.** `test/ui/smoke.mjs` covers the default simulated run. Still by hand: loading the
   example over http, `.cool` in the worker, re-binning, Cut, remote mode.
3. **Chimeric junction inside a bin.** In the shipped example two bins straddle chromosomes and stay as
   cross-chromosome adjacencies. Option: when the audit finds a map conflict or a strongly negative join next to
   a multi-fragment bin, re-bin only that contig finer (`binFragments` per contig) and resume.
4. **Circular scaffolds in sampling.** Today detection only (`audit` in `evidence.js`). Needs a `circ` flag per
   scaffold in `Layout`, distance `min(d, L − d)` in `fullScore` and `_eval`, and windows that wrap in `_window`.
   Upstream's `--circular` treated every contig as circular; a per-scaffold flag is the better design.
5. **Repeats / duplicated fragments** (upstream `rep`, `id_d`). Not started. Would need bins that can appear
   more than once in a layout; the linked-list `Layout` assumes exactly once.
6. **Parallel chains in the page.** The CLI has `--chains` (child processes). The page still runs one worker;
   N workers with different seeds, each holding the matrix, would mirror it. True parallel
   proposals would need SharedArrayBuffer, which GitHub Pages cannot serve without COOP/COEP headers.
7. **Coarse-to-fine in the page.** The CLI has `--pyramid F`; the page only has the re-bin button.
8. **`.hic` and BAM/SAM input.** `.hic` needs a straw-style reader; SAM text for evidence is a small parser
   next to `parsePaf`.
9. **Gap sizes: validate on real optical maps.** Implemented (`gapEstimator`), tested only on a hand-made case;
   simulated contigs tile the chromosomes, so every simulated gap is zero.
10. **UI.** Lasso/drag curation on the map (only Cut exists), undo, per-scaffold flip, a legend for the fold
    colours, mobile layout pass, saving parameters in the session.

## Known rough edges

- `stats` messages carry the whole convergence trace every 120 ms; fine up to a few hundred sweeps.
- `Engine.on_frame` rasterises on the engine thread; on very large maps it competes with sampling.
- `parsePaf` needs records of one query to be adjacent (minimap2 order) and ignores mapq 0.
- Evidence added before contact data is bound when data arrives, except PAF, which needs contig names first.
- On a claude.ai-hosted page downloads only allow some extensions, so AGP/FASTA are saved with `.txt` appended.
- Upstream has no licence file; `package.json` says MIT for this rewrite. Confirm with the owner.

## How the pieces talk (30-second version)

`main.js` → `transport.js` → `Engine.handle({type})` → `on_<type>` → `post({type})` → `onMessage` in `main.js`.
Data in: `on_load` / `on_synth` → `_setData` (candidates, beads, bind evidence) → `on_init` (Layout, Sampler,
`_refit`). Running: `on_run` loops `sampler.step` in time slices, refits per sweep, then polish + reconcile.
The page pulls frames (`frame` → `layout` + `map`) one at a time, and asks for `report` when a run stops.

## Files in this bundle

Source tree as in `AGENTS.md`, plus `dist/index.html` and `dist/example/` prebuilt (run `npm install && npm run
build` to regenerate, which also recreates `dist/vendor/h5wasm.js`, left out for size). `node_modules/` is not
included. The upstream repository was only read, never modified; nothing from it is copied here.
