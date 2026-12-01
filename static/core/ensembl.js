// Target retrieval straight from the Ensembl REST API, called by the page itself (port of
// app/ensembl.py). Ensembl answers with `access-control-allow-origin: *`, so no proxy is needed.
//
// Given a transcript id this returns the 403-nt window the design core works on: 200 nt upstream of
// the STOP codon, the 3-nt STOP, 200 nt downstream, in transcript orientation. Failures are typed so
// the caller can tell *user error* (bad id, non-coding) from *service trouble* (fall back).
//
// All requests are plain GETs (the content type goes in the query string, as Ensembl allows), which
// keeps them CORS "simple": no preflight round trip. Retry-After on a 429 is not readable from a
// browser (Ensembl exposes no headers), so back-off is a fixed schedule.

export const SERVER = 'https://rest.ensembl.org';
export const FLANK = 200;
export const STOPS = new Set(['TAA', 'TAG', 'TGA']);
export const RELEASE_TTL_MS = 24 * 3600 * 1000; // Ensembl releases ~3x a year
export const RELEASE_RETRY_MS = 60 * 1000; // after a failed probe, do not ask again for this long
export const RELEASE_TIMEOUT_MS = 2000;

// ENS + optional species code + T + 11 digits, or FlyBase FBtr + 7 digits; optional .version.
const ID = /^(ENS[A-Z]{0,6}T\d{11}|FBTR\d{7})(?:\.\d+)?$/i;
// TOMM70-201 (vertebrates), CG10089-RE / sm-RAA (FlyBase). Without the second form the gene name
// costs an extra lookup for every fruit-fly transcript.
const TX_NAME = /^(.+)-(?:\d{3}|R[A-Z]{1,2})$/;

export class EnsemblError extends Error { constructor(m) { super(m); this.name = new.target.name; } }
export class InvalidTranscriptId extends EnsemblError {} // not an Ensembl transcript ID (user error)
export class TranscriptNotFound extends EnsemblError {} // Ensembl does not know this ID (user error)
export class NonCoding extends EnsemblError {} // the transcript has no ORF (user error)
export class UnsuitableStop extends EnsemblError {} // no clean STOP codon (incomplete CDS, split stop)
export class EnsemblUnavailable extends EnsemblError {} // network failure, timeout or 5xx: fall back

/** Strip whitespace, upper-case and drop a version suffix (ENST...5 -> ENST...). */
export function normalizeId(raw) {
  const m = ID.exec(String(raw).replace(/\s/g, '').toUpperCase());
  if (!m) throw new InvalidTranscriptId('Please provide a valid Ensembl transcript ID (e.g. ENST00000284320).');
  const tid = m[1].toUpperCase();
  return tid.startsWith('FBTR') ? 'FBtr' + tid.slice(4) : tid;
}

const sleep = (ms) => new Promise((r) => setTimeout(r, ms));

export class EnsemblClient {
  /** @param fetchFn fetch-compatible; @param sleepFn injectable so tests do not wait. */
  constructor({ fetchFn = (...a) => fetch(...a), retries = 3, timeoutMs = 15000, sleepFn = sleep, now = () => Date.now() } = {}) {
    Object.assign(this, { fetchFn, retries, timeoutMs, sleepFn, now });
    this._release = null;
    this._releaseAt = 0; // time of the last probe, successful or not
  }

  async _fetch(url, timeoutMs) {
    const ctl = new AbortController();
    const timer = setTimeout(() => ctl.abort(), timeoutMs);
    try { return await this.fetchFn(url, { signal: ctl.signal }); } finally { clearTimeout(timer); }
  }

  async _get(path, params = {}) {
    const url = `${SERVER}${path}?${new URLSearchParams(params)}`;
    let last = null;
    for (let attempt = 0; attempt < this.retries; attempt++) {
      try {
        const r = await this._fetch(url, this.timeoutMs);
        if (r.status === 429) { await this.sleepFn(1000 * (attempt + 1)); last = 'rate limited'; continue; }
        if (r.status >= 500) last = `Ensembl returned HTTP ${r.status}`;
        else return r;
      } catch (e) { last = e.message || 'Ensembl unreachable'; } // network, CORS, timeout, DNS
      await this.sleepFn(400 * (attempt + 1));
    }
    throw new EnsemblUnavailable(last || 'Ensembl unreachable');
  }

  async _json(path, params = {}) {
    const r = await this._get(path, { 'content-type': 'application/json', ...params });
    if (r.status === 400 || r.status === 404) { // Ensembl answers 400 for unknown IDs
      let msg = 'not found';
      try { msg = (await r.json()).error || msg; } catch (_) { /* not JSON */ }
      throw new TranscriptNotFound(msg);
    }
    if (r.status !== 200) throw new EnsemblUnavailable(`Ensembl returned HTTP ${r.status}`);
    return r.json();
  }

  /** The last known live release, never touching the network. */
  releaseCached() { return this._release; }

  /** Current Ensembl release, re-checked after the TTL: one quick probe (2 s, no retries). A failed
   *  probe is remembered briefly and the last known value kept, so an outage is not hammered. */
  async release() {
    const age = this.now() - this._releaseAt;
    const fresh = this._release !== null && age < RELEASE_TTL_MS;
    const recentlyFailed = this._release === null && this._releaseAt && age < RELEASE_RETRY_MS;
    if (fresh || recentlyFailed) return this._release;
    this._releaseAt = this.now();
    try {
      const url = `${SERVER}/info/data?${new URLSearchParams({ 'content-type': 'application/json' })}`;
      const r = await this._fetch(url, RELEASE_TIMEOUT_MS);
      if (r.status === 200) this._release = String((await r.json()).releases[0]);
    } catch (_) { /* keep whatever we knew */ }
    return this._release;
  }

  async target(rawId, geneHint = null) {
    const tid = normalizeId(rawId);
    const tx = await this._json(`/lookup/id/${tid}`, { expand: 1 });
    if (tx.object_type !== 'Transcript') throw new InvalidTranscriptId('That ID is not an Ensembl transcript.');
    const tr = tx.Translation;
    if (!tr) throw new NonCoding('This transcript does not contain an ORF.');

    const chrom = tx.seq_region_name, strand = tx.strand;
    const [lo, hi] = [tr.start, tr.end]; // genomic, ascending; includes the STOP codon
    const [a, b] = strand > 0 ? [hi - 2 - FLANK, hi + FLANK] : [lo - FLANK, lo + 2 + FLANK];
    const species = tx.species;
    const r = await this._get(`/sequence/region/${species}/${chrom}:${a}..${b}:${strand}`, { 'content-type': 'text/plain' });
    if (r.status !== 200) throw new EnsemblUnavailable(`sequence/region returned HTTP ${r.status}`);
    const seq = (await r.text()).trim().toUpperCase();
    if (seq.length !== 2 * FLANK + 3 || !STOPS.has(seq.slice(FLANK, FLANK + 3))) {
      // Incomplete CDS, a STOP split across exons (legacy TODO, retrieve_by_ENS.R:47), or a
      // selenoprotein: refuse rather than return a plausible-looking wrong target.
      throw new UnsuitableStop('Could not locate a complete STOP codon for this transcript; please use the direct sequence input.');
    }
    const gene = geneHint || (await this._geneName(tx, tid));
    return { sequence: seq, transcript_id: tid, gene_name: gene, species, source: 'ensembl', release: this.releaseCached() || (await this.release()) };
  }

  /** Gene symbol without a second lookup when avoidable (the gene lookup was measured at ~19 s). */
  async _geneName(tx, tid) {
    const m = TX_NAME.exec(tx.display_name || '');
    if (m) return m[1];
    if (tx.Parent) {
      try { return (await this._json(`/lookup/id/${tx.Parent}`)).display_name || tid; } catch (_) { /* last resort failed */ }
    }
    return tid;
  }
}
