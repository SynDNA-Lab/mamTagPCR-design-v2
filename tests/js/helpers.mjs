// Shared fixtures for the JS unit tests: a mock fetch that records requests, and the Ensembl fixtures.
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
export const FIX = join(here, '..', 'fixtures', 'ensembl');
export const readJson = (f) => JSON.parse(readFileSync(join(FIX, f), 'utf8'));
export const TOMM70_SEQ = readFileSync(join(FIX, 'ENST00000284320.seq.txt'), 'utf8').trim();
export const TOMM70_LOOKUP = () => readJson('ENST00000284320.lookup.json');

export const json = (body, status = 200) => new Response(JSON.stringify(body), { status, headers: { 'content-type': 'application/json' } });
export const text = (body, status = 200) => new Response(body, { status });

/** A fetch that answers from `handler(url: URL, init)` and records every call. */
export function mockFetch(handler) {
  const calls = [];
  const fn = async (url, init) => {
    const u = new URL(url);
    calls.push({ path: u.pathname, search: u.search, url: String(url), init });
    return handler(u, init);
  };
  fn.calls = calls;
  fn.paths = () => calls.map((c) => c.path);
  return fn;
}

/** The happy-path Ensembl: TOMM70 and a renamed twin, plus a configurable live release. */
export function okEnsembl({ release = 115 } = {}) {
  return (u) => {
    const p = u.pathname;
    if (p === '/lookup/id/ENST00000284320') return json(TOMM70_LOOKUP());
    if (p === '/lookup/id/ENST00000000002') return json({ ...TOMM70_LOOKUP(), id: 'ENST00000000002', display_name: 'OTHER-201' });
    if (p.startsWith('/sequence/region/')) return text(TOMM70_SEQ);
    if (p === '/info/data') return json({ releases: [release] });
    return json({ error: 'not found' }, 404);
  };
}

export const noSleep = async () => {};

// ---- golden targets (the same ones the oracle fixtures use) ----------------------------------
export const TARGETS = JSON.parse(readFileSync(join(here, '..', 'fixtures', 'golden', 'targets.json'), 'utf8'));

// ---- a flanks/ table built in memory, following the layout documented in static/core/flanks.js ----
import { pack2bit } from '../../static/core/sequence.js';
import { Flanks, NAME_BYTES, RECORD } from '../../static/core/flanks.js';

const idParts = (id) => { const m = /^(ENS[A-Z]*T|FBtr)(\d+)$/.exec(id); return [m[1], Number(m[2])]; };

/** records: {id: [gene, window]}; returns {entry, files: {name: Uint8Array}}. */
export function buildTable({ slug = 'homo_sapiens', release = '116', block = 4, records }) {
  const parsed = Object.keys(records).map((id) => [idParts(id)[1], id]).sort((a, b) => a[0] - b[0]);
  const keys = new Uint8Array(parsed.length * 8), rec = new Uint8Array(parsed.length * RECORD);
  parsed.forEach(([n, id], i) => {
    new DataView(keys.buffer).setBigUint64(i * 8, BigInt(n));
    const [gene, window] = records[id];
    rec.set(pack2bit(window), i * RECORD);
    const name = new TextEncoder().encode(gene);
    if (name.length > NAME_BYTES) throw new Error('name too long');
    rec.set(name, i * RECORD + 101);
  });
  const stem = `${slug}.${release}`;
  const entry = { slug, label: slug, assembly: 'X', release, prefix: idParts(parsed[0][1])[0], count: parsed.length, block,
    keys: `${stem}.keys`, rec: `${stem}.rec`, sparse: parsed.map(([n]) => n).filter((_, i) => i % block === 0) };
  return { entry, files: { [entry.keys]: keys, [entry.rec]: rec } };
}

/** A Flanks over in-memory tables; `reads` records every range request. */
export function memoryFlanks(tables, { index = true } = {}) {
  const files = Object.assign({}, ...tables.map((t) => t.files));
  const reads = [];
  const flanks = new Flanks('flanks/', {
    readJson: async () => { if (!index) throw new Error('HTTP 404'); return { format: 1, species: tables.map((t) => t.entry) }; },
    readRange: async (url, a, b) => { const name = url.split('/').pop(); reads.push({ name, start: a, end: b }); return files[name].slice(a, b + 1); },
  });
  flanks.reads = reads;
  return flanks;
}

/** 25 human-looking ids with windows that encode the id, so a wrong record is caught. */
export function sampleRecords(n = 25, prefix = 'ENST', width = 11, start = 100) {
  const out = {};
  for (let i = 0; i < n; i++) {
    const id = prefix + String(start + i * 7).padStart(width, '0');
    const w = ('ACGT'.repeat(110) + 'TAA').slice(i % 4).padEnd(403, 'A').slice(0, 200) + 'TAA' + 'ACGT'.repeat(60).slice(i % 4, (i % 4) + 200);
    out[id] = [`GENE${i}`, w.padEnd(403, 'C').slice(0, 403)];
  }
  return out;
}
