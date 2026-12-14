/** A fetch body as a stream that can be handed out synchronously; failures surface when it is read. */
function fromUrl(url, init) {
  const pipe = new TransformStream();
  fetch(url, init).then((r) => { if (!r.ok) throw new Error(`Could not fetch ${url} (HTTP ${r.status}).`); return r.body.pipeTo(pipe.writable); }).catch((err) => pipe.writable.abort(err).catch(() => {}));
  return pipe.readable;
}

/**
 * Engine I/O for browser contexts (worker or page). File refs are File objects or { url } (fetched; random access
 * uses HTTP range requests). `base` is the page address, against which the optional HDF5 reader is resolved.
 */
export function browserEnv(slice, base) {
  const ch = new MessageChannel();
  let wake = null, h5wasm = null, mounted = 0;
  ch.port1.onmessage = () => wake();
  const raw = (ref) => (ref.url ? fromUrl(ref.url) : ref.stream());
  return {
    slice,
    // a macrotask boundary without setTimeout's 4 ms clamp, so pause/parameter messages get in between slices
    tick: () => new Promise((resolve) => { wake = resolve; ch.port2.postMessage(0); }),
    stream: (ref, gz) => (gz ? raw(ref).pipeThrough(new DecompressionStream('gzip')) : raw(ref)),
    source: (ref) => (ref.url
      ? { size: 0, stream: () => fromUrl(ref.url), read: async (a, b) => {
          const r = await fetch(ref.url, { headers: { Range: `bytes=${a}-${b - 1}` } });
          if (!r.ok) throw new Error('Range request failed (HTTP ' + r.status + ').');
          const data = new Uint8Array(await r.arrayBuffer());
          return r.status === 206 ? data : data.subarray(a, b);
        } }
      : { size: ref.size, stream: () => ref.stream(), read: async (a, b) => new Uint8Array(await ref.slice(a, b).arrayBuffer()) }),
    /** Open an HDF5 file (.cool) with h5wasm, loaded on first use from the site's vendor folder. */
    h5: async (ref) => {
      try { h5wasm ??= (await import(/* @vite-ignore */ new URL('vendor/h5wasm.js', base).href)).default; }
      catch { throw new Error('Reading .cool files needs the HDF5 module, which loads only when the app is served over http(s) with its vendor folder (GitHub Pages or "instagraal-web serve"). Otherwise convert with: cooler dump --join file.cool'); }
      const { FS } = await h5wasm.ready, dir = `/h5_${mounted++}`;
      FS.mkdir(dir);
      let name = 'data.cool';
      if (ref.url) FS.writeFile(`${dir}/${name}`, new Uint8Array(await (await fetch(ref.url)).arrayBuffer()));
      else if (FS.filesystems.WORKERFS && typeof WorkerGlobalScope !== 'undefined') { name = ref.name; FS.mount(FS.filesystems.WORKERFS, { files: [ref] }, dir); }
      else FS.writeFile(`${dir}/${name}`, new Uint8Array(await ref.arrayBuffer()));
      const file = new h5wasm.File(`${dir}/${name}`, 'r');
      return { file, close: () => file.close() };
    },
  };
}
