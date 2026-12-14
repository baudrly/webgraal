import { Gunzip } from 'fflate';
import { dec, eachLine, loadPairs } from './io.js';
import { parsePaf } from './evidence.js';

// BAM uses concatenated gzip members (BGZF). Headers and records may straddle blocks.
async function bam(stream, reference, record) {
  const refs = [];
  let carry = new Uint8Array(), remaining = -1;
  const consume = chunk => {
    if (!chunk.length) return;
    const bytes = new Uint8Array(carry.length + chunk.length);
    bytes.set(carry); bytes.set(chunk, carry.length);
    const view = new DataView(bytes.buffer), int = p => view.getInt32(p, true);
    let p = 0;
    if (remaining < 0 && bytes.length >= 8) {
      if (int(0) !== 0x014d4142 || int(4) < 0) throw new Error('Invalid BAM header.');
      if (bytes.length >= 12 + int(4)) {
        p = 8 + int(4); remaining = int(p); p += 4;
        if (remaining < 0) throw new Error('Invalid BAM reference count.');
      }
    }
    while (remaining > 0 && bytes.length >= p + 4) {
      const n = int(p);
      if (n < 2) throw new Error('Invalid BAM reference.');
      if (bytes.length < p + n + 8) break;
      const name = dec.decode(bytes.subarray(p + 4, p + 3 + n));
      refs.push(name); reference(name, int(p + 4 + n)); remaining--; p += 8 + n;
    }
    while (remaining === 0 && p + 4 <= bytes.length) {
      const size = int(p);
      if (size < 32) throw new Error('Invalid BAM record.');
      if (p + 4 + size > bytes.length) break;
      p += 4;
      const nameLen = bytes[p + 8], ops = view.getUint16(p + 12, true), flag = view.getUint16(p + 14, true);
      if (32 + nameLen + 4 * ops > size) throw new Error('Invalid BAM CIGAR.');
      if (!(flag & 0x704)) {
        let cigar = '';
        for (let i = 0; i < ops; i++) {
          const op = int(p + 32 + nameLen + 4 * i);
          cigar += (op >>> 4) + 'MIDNSHP=X'[op & 15];
        }
        record(dec.decode(bytes.subarray(p + 32, p + 31 + nameLen)), flag, refs[int(p)], int(p + 4),
          bytes[p + 9], cigar, refs[int(p + 20)], int(p + 24));
      }
      p += size;
    }
    carry = bytes.slice(p);
  };
  const unzip = new Gunzip(consume), reader = stream.getReader();
  let compressed;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    if (value.length) compressed ??= value[0] === 31;
    if (compressed) unzip.push(value); else consume(value);
  }
  if (compressed) unzip.push(new Uint8Array(), true);
  if (carry.length || remaining !== 0) throw new Error('Truncated BAM file.');
}

async function sam(stream, reference, record) {
  await eachLine(stream, (buf, start, end) => {
    const f = dec.decode(buf.subarray(start, end)).split('\t');
    if (f[0] === '@SQ') reference(f.find(s => s.startsWith('SN:'))?.slice(3), Number(f.find(s => s.startsWith('LN:'))?.slice(3)));
    if (f[0].startsWith('@') || f.length < 11) return;
    record(f[0], +f[1], f[2], f[3] - 1, +f[4], f[5], f[6] === '=' ? f[2] : f[6], f[7] - 1);
  });
}

// Reuse the pairs and PAF binders. Emit one contact per template from the first primary mate,
// so coordinate-sorted libraries do not need a table of pending read names.
function convert(stream, kind, evidence) {
  return new ReadableStream({
    async start(controller) {
      const encoder = new TextEncoder();
      let buffer = '', used = 0;
      const flush = () => { if (buffer) controller.enqueue(encoder.encode(buffer)); buffer = ''; };
      const line = (...fields) => { buffer += fields.join('\t') + '\n'; if (buffer.length >= 65536) flush(); };
      const reference = (name, length) => {
        if (!name || !(length > 0)) throw new Error('Invalid alignment reference.');
        if (!evidence) line('#chromsize:', name, length);
      };
      await (kind === 'bam' ? bam : sam)(stream, reference, (q, flag, t, pos, mq, cigar, mate, mp) => {
        if (flag & 0x704 || !mq || !t || t === '*' || pos < 0) return;
        if (flag & 1 && !(flag & 0x808) && flag & 64 && mate && mate !== '*' && mp >= 0) {
          if (!evidence) { line(q, t, pos, mate, mp); used++; }
          else {
            line(q, 2, 0, 1, '+', t, 0, pos, pos, 1, 1, mq);
            line(q, 2, 1, 2, '+', mate, 0, mp, mp, 1, 1, mq);
          }
        }
        if (!evidence || (flag & 1)) return;
        let length = 0, aligned = 0, span = 0, left = 0;
        for (const [, size, op] of cigar.matchAll(/(\d+)([MIDNSHP=X])/g)) {
          if ('SH'.includes(op) && !aligned) left += +size;
          if ('MISH=X'.includes(op)) length += +size;
          if ('MI=X'.includes(op)) aligned += +size;
          if ('MDN=X'.includes(op)) span += +size;
        }
        if (!span || !aligned) return;
        const start = flag & 16 ? length - left - aligned : left;
        line(q, length, start, start + aligned, flag & 16 ? '-' : '+', t, 0, pos, pos + span, aligned, aligned, mq);
      });
      if (!evidence && !used) throw new Error('No mapped first mates in ' + kind.toUpperCase() + '. For split alignments use Add evidence.');
      flush(); controller.close();
    },
  });
}

/** Paired SAM/BAM with reference lengths from @SQ or the binary dictionary. */
export async function loadAlignments(stream, kind, opts) {
  const ds = await loadPairs(convert(stream, kind, false), null, opts);
  ds.meta.format = kind;
  return ds;
}

/** Query-grouped split alignments, paired links or contig-to-reference alignments. */
export function alignmentEvidence(stream, kind, isContig) {
  return parsePaf(convert(stream, kind, true), isContig);
}
