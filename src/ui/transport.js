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
    const src = URL.createObjectURL(new Blob([`self.__BASE__=${JSON.stringify(location.href)};`, __WORKER_SRC__], { type: 'text/javascript' }));
    return Promise.resolve(pool(src, onMessage));
  } catch {
    const engine = new Engine((msg) => onMessage(msg), browserEnv(10, location.href));
    return Promise.resolve({ kind: 'page', send: (msg) => { engine.handle(msg); }, close: () => engine.handle({ type: 'pause' }) });
  }
}

/** Keep the winning worker itself, so exports, edits and further sweeps share its exact state. */
function pool(src, receive) {
  const workers = new Set();
  let batch = null;
  function spawn() {
    const worker = new Worker(src);
    workers.add(worker);
    worker.onmessage = e => handle(worker, e.data);
    worker.onerror = e => handle(worker, { type: 'error', message: e.message || 'The compute worker stopped.' });
    return worker;
  }
  let primary = spawn();
  function discardOthers() {
    for (const w of workers) if (w !== primary) { w.terminate(); workers.delete(w); }
    batch = null;
  }
  function handle(w, m) {
    if (!workers.has(w)) return;
    if (!batch) { if (w === primary) receive(m); return; }
    if (m.type === 'error') {
      primary.postMessage({ type: 'pause' });
      discardOthers();
      receive(m);
    } else if (m.type === 'fork') {
      const { request } = batch;
      try {
        for (let i = 1; i < request.chains; i++) {
          const child = spawn();
          child.postMessage({ type: 'clone', data: m.data, seed: m.data.params.seed + i });
          child.postMessage(request);
        }
        primary.postMessage(request);
      } catch (e) { handle(primary, { type: 'error', message: e.message }); }
    } else if (m.type === 'done') {
      batch.results.set(w, m);
      if (batch.results.size !== workers.size) return;
      const results = [...workers].map(worker => batch.results.get(worker));
      const best = results.reduce((a, b) => b.score > a.score ? b : a);
      primary = [...workers][results.indexOf(best)];
      discardOthers();
      primary.postMessage({ type: 'refresh' });
      receive({ ...best, chains: results.map(({ seed, score }) => ({ seed, score })) });
    } else if (w === primary && !(m.type === 'stats' && m.final)) receive(m);
  }
  return {
    kind: 'worker',
    send(msg) {
      if (msg.type === 'run' && msg.chains > 1 && !batch) {
        batch = { request: msg, results: new Map() };
        primary.postMessage({ type: 'fork' });
      } else if (batch && msg.type === 'pause') {
        const finished = batch.results.has(primary);
        discardOthers();
        primary.postMessage({ type: 'pause' });
        primary.postMessage({ type: 'refresh' });
        if (finished) receive({ type: 'progress', label: '', frac: 1 });
      } else if (batch && msg.type !== 'frame' && msg.type !== 'report') {
        for (const w of workers) w.postMessage(msg);
      } else primary.postMessage(msg);
    },
    close() { for (const w of workers) w.terminate(); workers.clear(); URL.revokeObjectURL(src); },
  };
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
