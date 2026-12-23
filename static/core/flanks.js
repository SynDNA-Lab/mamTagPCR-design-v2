// The bundled stop-codon flank tables, read on demand with HTTP range requests (the static-site
// replacement for app/localdb.py). Nothing is downloaded up front except a ~7 KB index; a lookup
// then costs two range requests: one 8 KB block of sorted keys, one 121-byte record.
//
// Files in flanks/ (see pipeline/flanks_format.py, which writes them):
//   index.json                     {format, species: [{slug, label, assembly, release, prefix, digits,
//                                   count, block, keys, rec, sparse: [every `block`-th key]}]}
//   <slug>.<release>.keys          count x 8-byte big-endian transcript numbers, ascending
//   <slug>.<release>.rec           count x 121 bytes: 101-byte 2-bit window + 20-byte NUL-padded gene name
//
// Serve the keys/rec files WITHOUT gzip, or nginx cannot honour byte ranges (see deploy/nginx-static.conf).
import { TranscriptNotFound, normalizeId } from './ensembl.js';
import { unpack2bit } from './sequence.js';

export const WINDOW = 403;
export const WINDOW_BYTES = 101; // ceil(403 / 4)
export const NAME_BYTES = 20;
export const RECORD = WINDOW_BYTES + NAME_BYTES;
export const KEY_BYTES = 8;

/** Default range reader: GET with a Range header. A server that ignores Range answers 200 with the
 *  whole file; that still works (we slice) but defeats the point, so it is reported once. */
export function httpRange(fetchFn = (...a) => fetch(...a)) {
  let warned = false;
  return async (url, start, end) => {
    const r = await fetchFn(url, { headers: { Range: `bytes=${start}-${end}` } });
    if (r.status === 206) return new Uint8Array(await r.arrayBuffer());
    if (r.status === 200) {
      if (!warned) { warned = true; console.warn('flanks: the server ignored the Range header and sent whole files; see deploy/nginx-static.conf'); }
      return new Uint8Array(await r.arrayBuffer()).slice(start, end + 1);
    }
    throw new Error(`flanks: HTTP ${r.status} for ${url}`);
  };
}

/** Split an id into its species prefix and numeric part: ENST00000284320 -> ['ENST', 284320]. */
function splitId(id) {
  const m = /^(ENS[A-Z]*T|FBtr)(\d+)$/.exec(id);
  return [m[1], Number(m[2])];
}

export class Flanks {
  /** @param baseUrl where flanks/ lives (e.g. 'flanks/'); @param readRange(url, start, end) -> Uint8Array;
   *  @param readJson(url) -> parsed JSON or throws (a missing index means "Ensembl-only mode"). */
  constructor(baseUrl, { readRange = httpRange(), readJson } = {}) {
    this.baseUrl = baseUrl.endsWith('/') ? baseUrl : baseUrl + '/';
    this.readRange = readRange;
    this.readJson = readJson || (async (url) => { const r = await fetch(url); if (!r.ok) throw new Error(`HTTP ${r.status}`); return r.json(); });
    this.available = false;
    this.species = [];
    this._byPrefix = new Map();
  }

  /** Fetch the index. Never throws: with no index the page runs against Ensembl only. */
  async init() {
    try {
      const idx = await this.readJson(this.baseUrl + 'index.json');
      this.species = idx.species || [];
      this._byPrefix = new Map(this.species.map((s) => [s.prefix, s]));
      this.available = this.species.length > 0;
    } catch (_) { this.available = false; }
    return this.available;
  }

  /** The species table that holds this id's prefix (the id may or may not be in it), or null. */
  tableFor(rawId) {
    if (!this.available) return null;
    try { return this._byPrefix.get(splitId(normalizeId(rawId))[0]) ?? null; } catch (_) { return null; }
  }

  async _keyBlock(sp, block) {
    const first = block * sp.block, last = Math.min(first + sp.block, sp.count) - 1;
    const bytes = await this.readRange(this.baseUrl + sp.keys, first * KEY_BYTES, last * KEY_BYTES + KEY_BYTES - 1);
    const dv = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    return Array.from({ length: bytes.byteLength / KEY_BYTES }, (_, i) => Number(dv.getBigUint64(i * KEY_BYTES)));
  }

  /** Record number of a transcript in its species table, or -1. Two range requests at most. */
  async _find(sp, num) {
    const sparse = sp.sparse;
    if (!sparse.length || num < sparse[0]) return -1;
    let lo = 0, hi = sparse.length - 1; // last block whose first key is <= num
    while (lo < hi) { const mid = (lo + hi + 1) >> 1; if (sparse[mid] <= num) lo = mid; else hi = mid - 1; }
    const keys = await this._keyBlock(sp, lo);
    let a = 0, b = keys.length - 1;
    while (a <= b) { const mid = (a + b) >> 1; if (keys[mid] === num) return lo * sp.block + mid; if (keys[mid] < num) a = mid + 1; else b = mid - 1; }
    return -1;
  }

  /** The bundled record for an id, or null when it is not in the table (two range requests at most). */
  async lookup(rawId) {
    const tid = normalizeId(rawId), sp = this.tableFor(tid);
    if (!sp) return null;
    const idx = await this._find(sp, splitId(tid)[1]);
    if (idx < 0) return null;
    const rec = await this.readRange(this.baseUrl + sp.rec, idx * RECORD, idx * RECORD + RECORD - 1);
    const end = rec.indexOf(0, WINDOW_BYTES);
    const name = new TextDecoder().decode(rec.slice(WINDOW_BYTES, end < 0 ? RECORD : end));
    return { sequence: unpack2bit(rec.slice(0, WINDOW_BYTES), WINDOW), transcript_id: tid, gene_name: name, species: sp.slug, source: 'bundled', release: sp.release };
  }

  /** Like lookup, but a miss is an error (forced `bundled` source). */
  async target(rawId) {
    const t = await this.lookup(rawId);
    if (!t) throw new TranscriptNotFound('Provided transcript ID is not in the bundled offline table (human, mouse, rat, zebrafish, fruit fly).');
    return t;
  }

}
