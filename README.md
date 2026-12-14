# instaGRAAL web

A browser-native rewrite of [instaGRAAL](https://github.com/baudrly/instagraal), the Hi-C scaffolder.
It orders and orients contigs into chromosome-scale scaffolds from a contact map, optionally guided by genetic
maps, optical maps and transcript or long-read alignments. No CUDA, no OpenGL, no install: the whole app is a
static site.

```
npm install && npm run build       # → dist/  (static site: index.html, vendor/, example/)
npm test                           # engine, I/O, evidence, export, polish
npm run test:ui                    # browser smoke test of the built page (Playwright)
npx instagraal-web serve           # dist/ + compute on this machine, http://127.0.0.1:8787
npx instagraal-web scaffold fragments_list.txt abs_fragments_contacts_weighted.txt assembly.fa \
    --evidence markers.tsv --evidence bionano.xmap --evidence bionano_key.txt --evidence rna.paf --out out/
```

## GitHub Pages

`dist/` is the site. Push to `main` and `.github/workflows/pages.yml` tests, builds, runs the browser smoke test
and deploys it. Enable it once under Settings → Pages → Source: GitHub Actions; on a private repository Pages
needs a paid GitHub plan, otherwise make the repository public. Everything runs in the visitor's browser;
nothing is uploaded. `dist/index.html` also works opened straight from disk, minus the example button and
`.cool` reading, which need http.

Links can open data directly, if the files allow cross-origin reads:

```
https://<user>.github.io/<repo>/?data=https://host/fragments_list.txt,https://host/abs_fragments_contacts_weighted.txt&evidence=https://host/markers.tsv&binKb=100
```

## What was wrong upstream (commit a1adb2c, 2018)

| Problem | Where |
|---|---|
| Does not run on Python 3: `gpu_vect_frags.__next__` (a 2to3 artefact for the `.next` array) in 4 places; `string.maketrans` in the FASTA writer | `cuda_lib_gl_single.py`, `main_single_proc.py`, `pyramid_sparse.py` |
| Needs an NVIDIA GPU, CUDA, pycuda built with OpenGL, and an X display: the sampler loop itself pumps GLUT events | `main_single_proc.py` |
| `deploy.sh` clones over `git://` (disabled by GitHub) and pins Ubuntu 17 packages | `deploy.sh` |
| The "MCMC" is a greedy arg-max with temperature fixed at 1 | `step_sampler`, `temperature` |
| Every trial structure re-evaluates the likelihood over all pixels of the contigs involved | `kernel_sparse_adapt.cu` (240 kB of CUDA) |
| Low-coverage bins are discarded, then re-inserted by a separate script | `parse_info_frags.py` |
| No tests, no reference data, 600 kB of code of which much is commented out | everywhere |

## What this version does instead

**Exact incremental likelihood.** A move only changes distances between bins that lie within the model
horizon of a cut point. The score change of a proposal is therefore a sum over the few hundred pixels that join
those windows, gathered once per focal bin and reused by every proposal (`src/core/sampler.js`). This is the
change that removes the GPU. A test checks the running score against a full recomputation after thousands of
moves.

**A size-aware model with an O(1) zero term.** Expected contacts are `f(d)·len_i·len_j/m²` within a
scaffold and `v·len_i·len_j/m²` otherwise. The Poisson log-likelihood relative to "nothing is linked" becomes
`Σ count·ln(f(d)/v) − Σ_scaffolds E(length)`, so bin sizes cancel in the first term and the second depends on
scaffold lengths only. `f` is measured from the data (monotone regression plus a fitted power-law tail) rather
than forced through the Rippe polymer formula, and is re-estimated after every sweep as scaffolds grow
(`src/core/model.js`).

**Heat-bath sampling with annealing.** For each bin and each of its strongest contact or evidence partners, 4 solo
moves (flip, eject, split left/right), 12 inter-scaffold moves (insert either strand, four arm exchanges, on
either side of the partner) or 8 intra-scaffold moves (relocate, invert) are scored; one is drawn with
probability ∝ exp(Δ/T). Chimeric input contigs get split because split and exchange moves cut anywhere.
Settled bins are revisited with decreasing probability.

**Whole-scaffold joins.** Besides moves around single bins, each step tries joining the focal bin's scaffold
end to end with its partner's in the four orientations.

**The input contigs are evidence too.** Neighbouring bins of a contig are linked with a tunable weight, so
sparse data cannot be over-fitted bin by bin while real misassemblies, which cost far more, are still cut. On a
hard simulated case (4 contacts between neighbours, contigs of ~4 bins) this alone moved adjacency F1 from 0.81
to 0.975.

**Other evidence in the same score** (`src/core/evidence.js`). Every source becomes links between bins,
scored with a closeness kernel inside the Hi-C horizon, so it takes part in every proposal and its score change
is exact too:

| Source | Read from | Becomes |
|---|---|---|
| Genetic map | table `contig pos lg cM` (any column order with a header), ALLMAPS BED | neighbours on a linkage group linked; each link allows the largest physical distance its cM distance plausibly implies, calibrated on markers that share a contig |
| Optical map | Bionano `.xmap` + `_key.txt`, or a placement table | same, with bp distances; maps are partial, so two abutting maps are not a conflict |
| Related genome | PAF of contigs against a reference | placements on the reference |
| Transcripts, cDNA, long reads | PAF against the contigs (`minimap2 -x splice` or `map-ont`) | a query aligned to two contigs links the facing ends |
| Anything else | table `contigA posA contigB posB [weight]` | links |

Strength 1 means one link weighs as much as the expected Hi-C support between two adjacent bins: enough to decide
where a contig goes, not enough to tear a bin out of its contig. Complete maps (genetic, reference) also veto:
two bins of one scaffold on different linkage groups within the horizon carry a penalty during sampling. When a
run finishes, any scaffold that still mixes groups is cut at the weakest Hi-C junction between the disagreeing
runs of markers, which can fall inside a chimeric input contig. A lone marker on a foreign group is ignored.

**Audit.** Every join between input contigs and every break inside one is listed with its Hi-C support (score
lost by cutting there), the links spanning it and each map's verdict; weakest first, with View and Cut. Exported
as `joins.csv`.

**Circular scaffolds.** Enable **Sample circular scaffolds** or pass `--circular`. Each sweep samples
open or closed topology independently for each scaffold with at least three bins. Closed scaffolds use
the shorter arc for contacts, evidence and map conflicts. The expected penalty integrates over separations
up to half the circumference. Inversions and relocations preserve a ring. Splitting or joining opens it.
A final zero-temperature update follows polishing. Sessions, AGP and FASTA retain sampled topology.
With sampling off, the original end-contact check still flags likely rings in the audit and AGP.

**Repeated fragments.** Load a file named `repeats.tsv` alongside the contact files. Each row gives
a contig name, zero-based start, exclusive end and total copy count (2–64), separated by spaces or tabs.

```text
contig  start  end    copies
ctg12   2000   6000   3
```

Intervals on the same contig must be disjoint. The original stays in place at initialization and each
extra copy starts as a separate scaffold. All copies can move independently. Contacts are divided
by overlap length and shared equally among copies so the input contact mass is conserved. This is an
approximation for ambiguous reads. Use a bin size fine enough to resolve repeat boundaries.
Evidence can address a copy by its alias (e.g. `ctg12#2000-6000#2`). Unqualified names refer to the
original. Reload the same table when opening a session. AGP and FASTA use the original sequence.

**Coarse to fine.** Layouts are stored as runs of contig sequence, not bin lists, so a layout survives a
change of bin size: scaffold coarse, re-bin finer keeping the layout, run a few more sweeps (`--refine-kb`).
Sessions written at one bin size reopen at another.

**Gap sizes.** Where an optical map or a related genome (any map in base pairs) spans a join, the AGP and
FASTA carry the measured gap (`N`, evidence `proximity_ligation;map`) instead of 100 bp of unknown size.

**Parallel chains and coarse-first runs.** In browser worker mode, set **Parallel chains** (1–8)
to run consecutive seeds. Each worker holds its own copy of the data. The page shows the first chain
during the run, then keeps the worker with the highest final score for export and further edits.
Pause retains the displayed chain. For loaded files, set **Coarse bin multiplier** above 1 before
the first sweep. The page runs the chosen sweeps at the larger bin size, then automatically restores
the requested resolution and runs **Refinement sweeps**. The CLI equivalents are `--chains N`,
`--pyramid F` and `--refine-sweeps N`.

**Low-coverage bins merge into their neighbour** at load time instead of being dropped and re-inserted.

**Polish** (`src/core/polish.js`) keeps the idea of upstream's polishing: where a single bin deviates from the
original contig (flipped, wedged in, or stranded), the contig wins. It runs when scaffolding finishes.

**Three homes for one engine** (`src/core/engine.js`): a Web Worker, the page's main thread in time slices if
workers are unavailable, or a Node process over WebSocket (`server/server.mjs`), where files are either
uploaded through the socket or read from a data folder on the server.

**Chromosome fold.** Each shaded strand follows the sequence order of a scaffold. Sampled rings form
closed loops. The numbered colours isolate the six longest scaffolds, and the menu lists all scaffolds.
Select the same colour again to return to the full view. Drag to rotate and scroll to zoom. Use the
controls to toggle automatic rotation, fit the view or enter full screen. The fold visualizes the contact
graph and does not estimate physical coordinates.

## Inputs and outputs

| Input | Notes |
|---|---|
| `fragments_list.txt` + `abs_fragments_contacts_weighted.txt` | GRAAL / instaGRAAL / hicstuff. Bin by kb or by fragments (upstream level L = 3^L fragments) |
| `.pairs` / `.pairs.gz` | sizes from `#chromsize` header, a `.fai` / `chrom.sizes`, or the FASTA |
| `.cool` / `.mcool` | read with h5wasm (fetched on demand; needs the site served over http). For `.mcool` the finest resolution not finer than the bin size is used |
| `.hic` | Juicer versions 6–9, raw observed BP counts. Uses the largest stored BP resolution at or below the requested bin size, or the finest available. URL inputs work best with HTTP range support. |
| `.bam`, `.sam`, `.sam.gz` | As contacts, requires a reference dictionary and uses the first mapped primary mate once per pair. As evidence, accepts paired links, query-grouped split alignments or contig-to-reference placements. Skips unmapped, secondary, QC-failed, duplicate and zero-MAPQ records. |
| `repeats.tsv` | Optional copy counts for repeated intervals, loaded with the contact data. |
| 7-column pixel text | `cooler dump --join file.cool` |
| FASTA (uncompressed) | optional, enables sequence export |

Outputs: AGP 2.1 (circular scaffolds noted), `info_frags.txt` (upstream format, one line per bin), scaffolded
FASTA (100 N between runs, matching the AGP), the joins audit as CSV, and a JSON session that can be reopened
at any bin size.

Contact files are streamed straight into bin space with periodic duplicate merging, so memory follows the
binned matrix (about 12 bytes per pixel while loading, 16 once indexed), not the file size.

## Measured here

Two CPU cores, no GPU, Node 22; simulated data with known truth (power-law contacts, coverage bias, 5–10 %
chimeric contigs, noisy genetic map, partial optical maps, 2 % wrong transcript links). Not yet validated on real
libraries.

| Case | Result |
|---|---|
| 1,623 bins, 135 contigs, 6 chromosomes, in headless Chrome | 6 scaffolds, adjacency F1 1.000, ≈2,400 bins/s |
| 18,853 bins, 942 contigs, 4.7 M pixels, CLI, 8 sweeps | 17 scaffolds for 16 chromosomes; 26 s including gzip parsing and writing a 57 Mb FASTA |
| Hard case: 2,020 bins, 4 contacts between neighbours, contigs of ~4 bins | Hi-C 0.975 · + optical maps 0.994 · + transcripts 0.989 · + genetic map 0.959 · all three 0.995 (F1) |
| Shipped example (4 chromosomes, 1 Mb, 6 % chimeric contigs, three evidence files) | Hi-C alone 5 scaffolds with 4 cross-chromosome adjacencies; with evidence 4 scaffolds with 2, both at bins that straddle a chimeric junction |

The genetic map alone did not improve adjacency in the hard case (0.959 against 0.975): a sparse, noisy map says
which chromosome and roughly where, not which bin is next. Its value is in catching fusions.

## Limits

- The map veto is weak by design (`VETO` in `engine.js`); its weight and the default evidence strengths are tuned on simulations only.
- A chimeric junction inside a bin cannot be resolved at that bin size; re-bin finer around it.
- XMAP side detection relies on the key file.
- Each engine is single-threaded (the browser and CLI can run several chains), and WebGPU is not used: after the incremental rewrite the hot loop
  is short irregular gathers, which is a poor fit for it.
- A page hosted on claude.ai cannot open WebSockets, so the server mode needs the page served by
  `instagraal-web serve`. By default the server binds to 127.0.0.1 and reads only inside `--data`; put TLS and
  authentication in front of it before exposing it.
- The 3D fold is a drawing of the contact graph, not a structure prediction.

## Layout

```
src/core/   rng, sparse, io, model, layout, sampler, evidence, polish, export, synth, wire, engine
src/ui/     index.html, main, mapview, fold3d, strands, charts, transport, env                       (three.js)
src/worker.js
server/     server.mjs, cli.mjs, node-env.mjs                                               (ws, h5wasm)
scripts/    example.mjs                      writes the example dataset shipped in dist/example/
test/       core.test.mjs, evidence.test.mjs, helpers.mjs, ui/smoke.mjs
.github/workflows/pages.yml
```

The code is new; nothing is copied from upstream, which carries no licence file. `package.json` says MIT:
change it if you want this to live under another licence.
