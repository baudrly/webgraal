// Builds the static site in dist/: index.html (self-contained app with the engine worker embedded),
// vendor/h5wasm.js (HDF5 reader, fetched only when a .cool file is opened) and example/ (demo files).
// dist/ can be opened from disk, served by server/server.mjs, or published as-is on GitHub Pages.
import { build } from 'esbuild';
import { readFile, writeFile, mkdir } from 'node:fs/promises';
import { writeExample } from './scripts/example.mjs';

const common = { bundle: true, minify: true, format: 'esm', target: 'es2022', write: false, legalComments: 'none' };
const worker = (await build({ ...common, entryPoints: ['src/worker.js'], format: 'iife' })).outputFiles[0].text;
const app = (await build({ ...common, entryPoints: ['src/ui/main.js'], define: { __WORKER_SRC__: JSON.stringify(worker) } })).outputFiles[0].text;
const html = (await readFile('src/ui/index.html', 'utf8')).replace('<!--APP-->', () => `<script type="module">${app.replaceAll('</script', '<\\/script')}</script>`);
await mkdir('dist/vendor', { recursive: true });
await writeFile('dist/index.html', html);
await writeFile('dist/.nojekyll', '');
await build({ ...common, entryPoints: ['node_modules/h5wasm/dist/esm/hdf5_hl.js'], outfile: 'dist/vendor/h5wasm.js', write: true, external: ['module', 'fs', 'path', 'crypto', 'worker_threads'] });
await writeExample('dist/example');
console.log(`dist/index.html ${(html.length / 1024).toFixed(0)} kB (engine worker ${(worker.length / 1024).toFixed(0)} kB)`);
