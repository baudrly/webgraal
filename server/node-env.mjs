import { createReadStream, createWriteStream, statSync } from 'node:fs';
import { open } from 'node:fs/promises';
import { Readable } from 'node:stream';
import { resolve, sep, join } from 'node:path';

/**
 * Engine I/O for Node. File refs are { path } (must lie inside `dataRoot`) or { upload: id } (resolved through
 * `uploads`, a Map of id → temp file path). Exported sequences are written into `outDir`.
 */
export function nodeEnv({ dataRoot, outDir, uploads = new Map() }) {
  const root = resolve(dataRoot), prefix = root.endsWith(sep) ? root : root + sep;
  const locate = (ref) => {
    if (ref.upload !== undefined) {
      const p = uploads.get(ref.upload);
      if (!p) throw new Error('The uploaded file is no longer on the server. Load it again.');
      return p;
    }
    if (typeof ref.path !== 'string') throw new Error('The server reads files by upload or by a path in its data folder; web addresses are fetched by the browser engine only.');
    const p = resolve(root, ref.path);
    if (p !== root && !p.startsWith(prefix)) throw new Error(`${ref.path} is outside the server's data folder (${root}).`);
    return p;
  };
  const web = (p, opts) => Readable.toWeb(createReadStream(p, { highWaterMark: 1 << 20, ...opts }));
  return {
    slice: 50,
    tick: () => new Promise((r) => setImmediate(r)),
    stream: (ref, gz) => (gz ? web(locate(ref)).pipeThrough(new DecompressionStream('gzip')) : web(locate(ref))),
    source: (ref) => {
      const p = locate(ref);
      return {
        size: statSync(p).size,
        stream: () => web(p),
        read: async (a, b) => { const fh = await open(p); try { const buf = new Uint8Array(b - a); await fh.read(buf, 0, b - a, a); return buf; } finally { await fh.close(); } },
      };
    },
    h5: async (ref) => {
      const { default: h5wasm } = await import('h5wasm/node');
      await h5wasm.ready;
      const file = new h5wasm.File(locate(ref), 'r');
      return { file, close: () => file.close() };
    },
    sink: (name) => {
      const out = createWriteStream(join(outDir, name));
      return { write: (chunk) => new Promise((r) => (out.write(chunk) ? r() : out.once('drain', r))), close: () => new Promise((r) => out.end(r)) };
    },
  };
}
