import { Engine } from '../core/engine.js';
import { decode } from '../core/wire.js';
import { browserEnv } from './env.js';

/* global __WORKER_SRC__ */

/**
 * Three interchangeable homes for the engine, all speaking the same messages:
 *   worker — a Web Worker built from the embedded engine bundle (default);
 *   page   — the engine on the main thread in short slices (fallback when workers are unavailable);
 *   remote — a Node process over WebSocket (see server/server.mjs), for data that should not live in a tab.
 * Returns { kind, send(msg), close() } and calls onMessage(msg) for every engine reply.
 */
export function connect(kind, onMessage, url) {
  if (kind === 'remote') return remote(url, onMessage);
  try {
    const src = URL.createObjectURL(new Blob([`self.__BASE__=${JSON.stringify(location.href)};`, __WORKER_SRC__], { type: 'text/javascript' })), worker = new Worker(src);
    worker.onmessage = (e) => onMessage(e.data);
    worker.onerror = (e) => onMessage({ type: 'error', message: e.message || 'The compute worker stopped.' });
    return Promise.resolve({ kind: 'worker', send: (msg) => worker.postMessage(msg), close: () => { worker.terminate(); URL.revokeObjectURL(src); } });
  } catch {
    const engine = new Engine((msg) => onMessage(msg), browserEnv(10, location.href));
    return Promise.resolve({ kind: 'page', send: (msg) => { engine.handle(msg); }, close: () => engine.handle({ type: 'pause' }) });
  }
}

const CHUNK = 1 << 22;

function remote(url, onMessage) {
  return new Promise((resolve, reject) => {
    const ws = new WebSocket(url);
    ws.binaryType = 'arraybuffer';
    ws.onerror = () => reject(new Error(`No scaffolding server answered at ${url}. Start one with "npx instagraal-web serve" and check the address.`));
    ws.onclose = () => onMessage({ type: 'closed' });
    ws.onmessage = (e) => onMessage(decode(e.data));
    const drained = async () => { while (ws.bufferedAmount > 4 * CHUNK) await new Promise((r) => setTimeout(r, 20)); };
    /** Control messages travel as JSON text; binary frames are file chunks. Browser files are streamed to the server
     *  first, while { path } refs name files already on the server. */
    const send = async (msg) => {
      if (msg.type === 'load' || msg.type === 'evidence_add') {
        const files = [];
        for (let f of msg.files) {
          // web addresses are fetched here, since the server only reads uploads and its own data folder
          if (f.ref.url) f = { ...f, ref: await (await fetch(f.ref.url)).blob() };
          if (!(f.ref instanceof Blob)) { files.push(f); continue; }
          const id = crypto.randomUUID();
          ws.send(JSON.stringify({ type: 'upload', id, name: f.name }));
          for (let o = 0; o < f.ref.size; o += CHUNK) {
            ws.send(new Uint8Array(await f.ref.slice(o, o + CHUNK).arrayBuffer()));
            onMessage({ type: 'progress', label: `Uploading ${f.name}`, frac: o / f.ref.size });
            await drained();
          }
          ws.send(JSON.stringify({ type: 'uploadEnd', id }));
          files.push({ ...f, ref: { upload: id } });
        }
        msg = { ...msg, files };
      }
      ws.send(JSON.stringify(msg));
    };
    ws.onopen = () => resolve({ kind: 'remote', send, close: () => ws.close() });
  });
}
