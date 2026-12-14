/**
 * Binary framing for engine messages crossing a WebSocket: a JSON header in which every typed array is replaced
 * by { $ta: constructor name, o: byte offset, n: element count }, followed by the raw array bytes (8-byte aligned).
 */
const TYPES = { Int8Array, Uint8Array, Int32Array, Uint32Array, Float32Array, Float64Array };
const enc = new TextEncoder(), dec = new TextDecoder();

export function encode(msg) {
  const arrays = [];
  let size = 0;
  const json = enc.encode(JSON.stringify(msg, (_, v) => {
    if (!ArrayBuffer.isView(v)) return v;
    const ref = { $ta: v.constructor.name, o: size, n: v.length };
    arrays.push(v); size += (v.byteLength + 7) & ~7;
    return ref;
  }));
  const base = (4 + json.length + 7) & ~7, out = new Uint8Array(base + size);
  new DataView(out.buffer).setUint32(0, json.length, true);
  out.set(json, 4);
  let o = base;
  for (const a of arrays) { out.set(new Uint8Array(a.buffer, a.byteOffset, a.byteLength), o); o += (a.byteLength + 7) & ~7; }
  return out;
}

export function decode(data) {
  const bytes = data instanceof Uint8Array ? data : new Uint8Array(data), view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const len = view.getUint32(0, true), base = (4 + len + 7) & ~7;
  return JSON.parse(dec.decode(bytes.subarray(4, 4 + len)), (_, v) => {
    if (!v || !v.$ta) return v;
    const T = TYPES[v.$ta], start = bytes.byteOffset + base + v.o;
    // copy so the result is aligned and independent of the socket buffer
    return new T(bytes.buffer.slice(start, start + v.n * T.BYTES_PER_ELEMENT));
  });
}
