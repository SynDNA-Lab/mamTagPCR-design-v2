import test from 'node:test';
import assert from 'node:assert/strict';

import {
  EnsemblClient, EnsemblUnavailable, InvalidTranscriptId, NonCoding, RELEASE_RETRY_MS, RELEASE_TTL_MS,
  TranscriptNotFound, UnsuitableStop, normalizeId,
} from '../../static/core/ensembl.js';
import { TOMM70_LOOKUP, TOMM70_SEQ, json, mockFetch, noSleep, okEnsembl, text } from './helpers.mjs';

const client = (handler, opts = {}) => {
  const fetchFn = mockFetch(handler);
  return Object.assign(new EnsemblClient({ fetchFn, sleepFn: noSleep, retries: 1, ...opts }), { _fetch: fetchFn });
};

for (const [raw, want] of [
  ['ENST00000284320', 'ENST00000284320'], ['  enst00000284320.5 ', 'ENST00000284320'],
  ['ENSMUST00000000001', 'ENSMUST00000000001'], ['ENST0000028432\t0', 'ENST00000284320'],
  ['fbtr0070000.2', 'FBtr0070000'], ['FBTR0070000', 'FBtr0070000'],
]) test(`normalizeId(${JSON.stringify(raw)})`, () => assert.equal(normalizeId(raw), want));

for (const raw of ['', 'TOMM70', 'ENSG00000154174', 'ENST123', 'ENST00000284320X']) {
  test(`normalizeId rejects ${JSON.stringify(raw)}`, () => assert.throws(() => normalizeId(raw), InvalidTranscriptId));
}

test('minus-strand target: window, gene, release and the exact region requested', async () => {
  const c = client(okEnsembl({ release: 115 }));
  const t = await c.target('ENST00000284320.5');
  assert.equal(t.sequence, TOMM70_SEQ);
  assert.equal(t.sequence.length, 403);
  assert.equal(t.sequence.slice(200, 203), 'TAA');
  assert.deepEqual([t.gene_name, t.species, t.source, t.release], ['TOMM70', 'homo_sapiens', 'ensembl', '115']);
  // minus strand: STOP = Translation.start .. +2, window start-200 .. start+202
  assert.ok(c.fetchFn.paths().includes('/sequence/region/homo_sapiens/3:100365364..100365766:-1'));
});

test('plus-strand window', async () => {
  const lookup = { id: 'ENST00000000001', object_type: 'Transcript', species: 'homo_sapiens', seq_region_name: '1', strand: 1, Translation: { start: 500, end: 1000 } };
  const c = client((u) => (u.pathname.startsWith('/lookup/id/') ? json(lookup)
    : u.pathname.startsWith('/sequence/region/') ? text('A'.repeat(200) + 'TGA' + 'C'.repeat(200)) : json({}, 404)));
  await c.target('ENST00000000001');
  assert.ok(c.fetchFn.paths().includes('/sequence/region/homo_sapiens/1:798..1200:1')); // STOP = 998..1000
});

test('every request is a CORS "simple" GET: no custom headers, content type in the query string', async () => {
  const c = client(okEnsembl());
  await c.target('ENST00000284320');
  for (const call of c.fetchFn.calls) {
    assert.equal(call.init.headers, undefined, call.url);
    assert.match(call.search, /content-type=/);
  }
});

test('unknown id -> TranscriptNotFound (Ensembl answers 400)', async () => {
  await assert.rejects(client(() => json({ error: "ID 'ENST00000111111' not found" }, 400)).target('ENST00000111111'), TranscriptNotFound);
});

test('no translation -> NonCoding', async () => {
  const c = client(() => json({ id: 'x', object_type: 'Transcript', species: 'homo_sapiens', strand: 1, seq_region_name: '1' }));
  await assert.rejects(c.target('ENST00000000002'), NonCoding);
});

test('a gene id is not a transcript', async () => {
  await assert.rejects(client(() => json({ id: 'ENSG00000154174', object_type: 'Gene' })).target('ENST00000154174'), InvalidTranscriptId);
});

test('5xx, a thrown fetch (network, CORS, DNS) and a timeout all mean EnsemblUnavailable', async () => {
  await assert.rejects(client(() => text('', 503), { retries: 2 }).target('ENST00000284320'), EnsemblUnavailable);
  await assert.rejects(client(() => { throw new TypeError('Failed to fetch'); }, { retries: 2 }).target('ENST00000284320'), EnsemblUnavailable);
});

test('a request that never answers is aborted and reported as unavailable', async () => {
  const hang = (u, init) => new Promise((_, rej) => init.signal.addEventListener('abort', () => rej(new Error('aborted'))));
  await assert.rejects(client(hang, { timeoutMs: 20 }).target('ENST00000284320'), EnsemblUnavailable);
});

test('429: fixed back-off (Retry-After is not readable from a browser), then success', async () => {
  let n = 0;
  const waits = [];
  const ok = okEnsembl();
  const c = client((u) => (++n === 1 ? text('', 429) : ok(u)), { retries: 3, sleepFn: async (ms) => { waits.push(ms); } });
  assert.equal((await c.target('ENST00000284320')).sequence, TOMM70_SEQ);
  assert.deepEqual(waits, [1000]);
});

test('a window without a STOP codon, or of the wrong length, is refused', async () => {
  const ok = okEnsembl();
  const withSeq = (seq) => (u) => (u.pathname.startsWith('/sequence/region/') ? text(seq) : ok(u));
  await assert.rejects(client(withSeq('A'.repeat(200) + 'ATG' + 'C'.repeat(200))).target('ENST00000284320'), UnsuitableStop);
  await assert.rejects(client(withSeq('TAA')).target('ENST00000284320'), UnsuitableStop);
});

for (const [display, gene] of [['TOMM70-201', 'TOMM70'], ['CG10089-RE', 'CG10089'], ['sm-RAA', 'sm'], ['Son-RA', 'Son'], ['si:ch211-107o10.3-201', 'si:ch211-107o10.3']]) {
  test(`gene name from display_name ${display} needs no second lookup`, async () => {
    const ok = okEnsembl();
    const c = client((u) => (u.pathname === '/lookup/id/ENST00000284320' ? json({ ...TOMM70_LOOKUP(), display_name: display }) : ok(u)));
    assert.equal((await c.target('ENST00000284320')).gene_name, gene);
    assert.ok(!c.fetchFn.paths().some((p) => p.startsWith('/lookup/id/ENSG')));
  });
}

test('a transcript without a usable display_name falls back to the gene lookup, then to the id', async () => {
  const ok = okEnsembl();
  const noName = { ...TOMM70_LOOKUP(), display_name: null, Parent: 'ENSG00000154174' };
  const c = client((u) => (u.pathname === '/lookup/id/ENST00000284320' ? json(noName)
    : u.pathname === '/lookup/id/ENSG00000154174' ? json({ display_name: 'FROM_GENE' }) : ok(u)));
  assert.equal((await c.target('ENST00000284320')).gene_name, 'FROM_GENE');
  const c2 = client((u) => (u.pathname === '/lookup/id/ENST00000284320' ? json(noName) : u.pathname.startsWith('/lookup/id/ENSG') ? text('', 500) : ok(u)));
  assert.equal((await c2.target('ENST00000284320')).gene_name, 'ENST00000284320');
});

test('a gene hint skips the name derivation entirely', async () => {
  assert.equal((await client(okEnsembl()).target('ENST00000284320', 'HINTED')).gene_name, 'HINTED');
});

test('release probe: one quick call, cached, re-checked after the TTL', async () => {
  let now = 1_000_000;
  const c = client(okEnsembl({ release: 116 }), { now: () => now });
  assert.equal(c.releaseCached(), null);
  assert.equal(await c.release(), '116');
  assert.equal(await c.release(), '116');
  assert.equal(c.fetchFn.calls.filter((x) => x.path === '/info/data').length, 1);
  now += RELEASE_TTL_MS + 1;
  await c.release();
  assert.equal(c.fetchFn.calls.filter((x) => x.path === '/info/data').length, 2);
});

test('a failed release probe is remembered briefly, and the last known release survives an outage', async () => {
  let now = 1_000_000, up = false;
  const ok = okEnsembl({ release: 116 });
  const c = client((u) => (up ? ok(u) : text('', 503)), { now: () => now });
  assert.equal(await c.release(), null);
  assert.equal(await c.release(), null);
  assert.equal(c.fetchFn.calls.length, 1); // not hammered during an outage
  now += RELEASE_RETRY_MS + 1; up = true;
  assert.equal(await c.release(), '116');
  now += RELEASE_TTL_MS + 1; up = false;
  assert.equal(await c.release(), '116'); // keeps what it knew
});

test('LIVE: Ensembl REST reproduces the TOMM70 target the legacy app ships as its example', { skip: !process.env.PCRTAG_NETWORK }, async () => {
  const t = await new EnsemblClient().target('ENST00000284320.5');
  assert.equal(t.sequence, TOMM70_SEQ);
});
