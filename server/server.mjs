import { createServer } from 'node:http';
import { readFile, mkdtemp, rm } from 'node:fs/promises';
import { extname, resolve, sep } from 'node:path';
import { createWriteStream } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';
import { WebSocketServer } from 'ws';
import { Engine } from '../src/core/engine.js';
import { encode } from '../src/core/wire.js';
import { nodeEnv } from './node-env.mjs';

const SITE = resolve(dirname(fileURLToPath(import.meta.url)), '..', 'dist');
const MIME = { '.html': 'text/html; charset=utf-8', '.js': 'text/javascript', '.json': 'application/json', '.txt': 'text/plain', '.tsv': 'text/plain', '.fa': 'text/plain', '.paf': 'text/plain' };

/**
 * Serve the app and run one scaffolding engine per WebSocket connection, so the browser is only a display.
 * Control messages arrive as JSON text frames; binary frames are chunks of a file being uploaded.
 */
export function serve({ port = 8787, host = '127.0.0.1', dataRoot = process.cwd(), outDir = process.cwd() } = {}) {
  const http = createServer(async (req, res) => {
    // the built site (page, HDF5 module, example data) is served as static files
    const file = resolve(SITE, `.${decodeURIComponent(new URL(req.url, 'http://x').pathname).replace(/\/$/, '/index.html')}`);
    if (!file.startsWith(SITE + sep)) { res.writeHead(403).end(); return; }
    const body = await readFile(file).catch(() => null);
    if (body) res.writeHead(200, { 'content-type': MIME[extname(file)] ?? 'application/octet-stream' }).end(body);
    else res.writeHead(404).end(file.endsWith('index.html') ? 'dist/ is missing: run "npm run build" first.' : '');
  });
  new WebSocketServer({ server: http, maxPayload: 1 << 26 }).on('connection', async (ws) => {
    const dir = await mkdtemp(join(tmpdir(), 'instagraal-')), uploads = new Map();
    const engine = new Engine((msg) => { if (ws.readyState === ws.OPEN) ws.send(encode(msg)); }, nodeEnv({ dataRoot, outDir, uploads }));
    let incoming = null, queue = Promise.resolve();
    ws.on('message', (data, isBinary) => {
      // frames are processed strictly in order so upload chunks land before the load that uses them
      queue = queue.then(async () => {
        if (isBinary) { if (incoming && !incoming.write(data)) await new Promise((r) => incoming.once('drain', r)); return; }
        const msg = JSON.parse(data.toString());
        if (msg.type === 'upload') { const p = join(dir, `${uploads.size}`); uploads.set(msg.id, p); incoming = createWriteStream(p); }
        else if (msg.type === 'uploadEnd') { await new Promise((r) => incoming.end(r)); incoming = null; }
        else engine.handle(msg);   // the engine orders its own work; waiting here would hold back pause and frame requests
      });
    });
    ws.on('close', () => { engine.handle({ type: 'pause' }); rm(dir, { recursive: true, force: true }); });
  });
  http.listen(port, host, () => console.log(`instaGRAAL web: http://${host}:${port}  (data folder ${dataRoot})`));
  return http;
}
