import test from 'node:test';
import assert from 'node:assert/strict';

import { EnsemblClient } from '../../static/core/ensembl.js';
import { TargetError, lookupTarget } from '../../static/core/target.js';
import { TOMM70_LOOKUP, TOMM70_SEQ, buildTable, json, memoryFlanks, mockFetch, noSleep, okEnsembl, text } from './helpers.mjs';

const bundledTable = (release = '116') => buildTable({ release, records: { ENST00000284320: ['TOMM70', TOMM70_SEQ] } });
async function world({ release = 116, down = false, flanks = true, tableRelease = '116', handler } = {}) {
  const ok = okEnsembl({ release });
  const fetchFn = mockFetch(handler || ((u) => (down ? text('', 503) : ok(u))));
  const ensembl = new EnsemblClient({ fetchFn, sleepFn: noSleep, retries: 1 });
  const f = flanks ? memoryFlanks([bundledTable(tableRelease)]) : null;
  if (f) await f.init();
  return { ensembl, flanks: f, fetchFn };
}
const restLookups = (w) => w.fetchFn.paths().filter((p) => p.startsWith('/lookup') || p.startsWith('/sequence'));

test('a current bundled table answers with no REST lookup (one cached release probe only)', async () => {
  const w = await world({ release: 116 });
  const t = await lookupTarget('ENST00000284320.5', w);
  assert.deepEqual([t.source, t.release, t.note, t.gene_name, t.sequence], ['bundled', '116', null, 'TOMM70', TOMM70_SEQ]);
  assert.deepEqual(restLookups(w), []);
  await lookupTarget('ENST00000284320', w);
  assert.equal(w.fetchFn.paths().filter((p) => p === '/info/data').length, 1);
});

test('a newer live release wins over the bundled table', async () => {
  const w = await world({ release: 117 });
  const t = await lookupTarget('ENST00000284320', w);
  assert.equal(t.source, 'ensembl');
  assert.ok(restLookups(w).some((p) => p.startsWith('/lookup/id/ENST00000284320')));
});

test('an unreachable Ensembl serves a bundled id from the table, without waiting for REST', async () => {
  const w = await world({ down: true });
  const t = await lookupTarget('ENST00000284320', w);
  assert.equal(t.source, 'bundled');
  assert.match(t.note, /unreachable/);
  assert.match(t.note, /release 116/);
  assert.deepEqual(restLookups(w), []);
});

test('ids that are not bundled still go to REST, and an unknown one is a 404-style error', async () => {
  const w = await world();
  await assert.rejects(lookupTarget('ENST00000000999', w), (e) => e instanceof TargetError && e.kind === 'not_found');
  assert.ok(restLookups(w).some((p) => p.startsWith('/lookup/id/ENST00000000999')));
});

test('during an outage an id that is not bundled is an "unavailable" error that says why', async () => {
  const w = await world({ down: true });
  await assert.rejects(lookupTarget('ENST00000000999', w), (e) => e.kind === 'unavailable' && /not in the bundled/.test(e.message));
});

test('forced sources ignore the release logic', async () => {
  const w = await world({ release: 116 });
  assert.equal((await lookupTarget('ENST00000284320', { ...w, source: 'ensembl' })).source, 'ensembl');
  assert.equal((await lookupTarget('ENST00000284320', { ...w, source: 'bundled' })).source, 'bundled');
  const down = await world({ down: true });
  await assert.rejects(lookupTarget('ENST00000284320', { ...down, source: 'ensembl' }), (e) => e.kind === 'unavailable');
  await assert.rejects(lookupTarget('ENST00000000999', { ...w, source: 'bundled' }), (e) => e.kind === 'not_found');
});

test('without bundled tables the page is Ensembl-only', async () => {
  const w = await world({ flanks: false });
  const t = await lookupTarget('ENST00000284320', w);
  assert.equal(t.source, 'ensembl');
  await assert.rejects(lookupTarget('ENST00000284320', { ...w, source: 'bundled' }), (e) => e.kind === 'not_found');
  const down = await world({ flanks: false, down: true });
  await assert.rejects(lookupTarget('ENST00000284320', down), (e) => e.kind === 'unavailable');
});

test('user errors keep their kind: invalid id, non-coding, unsuitable stop', async () => {
  const w = await world();
  await assert.rejects(lookupTarget('TOMM70', w), (e) => e.kind === 'invalid');
  const nc = await world({ handler: () => json({ id: 'x', object_type: 'Transcript', species: 'homo_sapiens', strand: 1, seq_region_name: '1' }), flanks: false });
  await assert.rejects(lookupTarget('ENST00000000002', nc), (e) => e.kind === 'non_coding');
  const ok = okEnsembl();
  const bad = await world({ flanks: false, handler: (u) => (u.pathname.startsWith('/sequence/') ? text('A'.repeat(403)) : ok(u)) });
  await assert.rejects(lookupTarget('ENST00000284320', bad), (e) => e.kind === 'unsuitable_stop');
});

test('the suggested name is always safe for oligo and file names', async () => {
  const ok = okEnsembl();
  const w = await world({ flanks: false, handler: (u) => (u.pathname === '/lookup/id/ENST00000284320' ? json({ ...TOMM70_LOOKUP(), display_name: 'su(w[a])-RA' }) : ok(u)) });
  const t = await lookupTarget('ENST00000284320', w);
  assert.equal(t.gene_name, 'su(w[a])');
  assert.equal(t.suggested_name, 'su_w_a');
});

// ---- 'ensembl-first': Ensembl is the authority, the bundled table only covers an outage ----------

test('ensembl-first asks REST even when the bundled table is current, and reads no flank ranges', async () => {
  const w = await world({ release: 116 });
  w.flanks.reads.length = 0;
  const t = await lookupTarget('ENST00000284320', { ...w, source: 'ensembl-first' });
  assert.deepEqual([t.source, t.release, t.note, t.gene_name], ['ensembl', '116', null, 'TOMM70']);
  assert.ok(restLookups(w).some((p) => p.startsWith('/lookup/id/ENST00000284320')));
  assert.deepEqual(w.flanks.reads, []);
});

test('ensembl-first falls back to the table on an outage, with the note and without a second REST attempt', async () => {
  const w = await world({ down: true });
  const t = await lookupTarget('ENST00000284320', { ...w, source: 'ensembl-first' });
  assert.deepEqual([t.source, t.release, t.gene_name], ['bundled', '116', 'TOMM70']);
  assert.match(t.note, /unreachable/);
  assert.equal(w.fetchFn.paths().filter((p) => p.startsWith('/lookup')).length, 1); // one attempt (retries: 1), then the table
});

test('ensembl-first: an id that is not bundled during an outage is unavailable, and says why', async () => {
  const w = await world({ down: true });
  await assert.rejects(lookupTarget('ENST00000000999', { ...w, source: 'ensembl-first' }), (e) => e.kind === 'unavailable' && /not in the bundled/.test(e.message));
});

test('ensembl-first never overrides an answer Ensembl gave: not found, invalid and non-coding stay errors', async () => {
  const w = await world();
  // a transcript that IS bundled but that Ensembl no longer knows: Ensembl wins, the stale table is not used
  const gone = await world({ handler: () => json({ error: 'not found' }, 400) });
  await assert.rejects(lookupTarget('ENST00000284320', { ...gone, source: 'ensembl-first' }), (e) => e.kind === 'not_found');
  await assert.rejects(lookupTarget('TOMM70', { ...w, source: 'ensembl-first' }), (e) => e.kind === 'invalid');
  const nc = await world({ handler: () => json({ id: 'x', object_type: 'Transcript', species: 'homo_sapiens', strand: 1, seq_region_name: '1' }) });
  await assert.rejects(lookupTarget('ENST00000284320', { ...nc, source: 'ensembl-first' }), (e) => e.kind === 'non_coding');
});

test('ensembl-first without bundled tables is plain Ensembl-only', async () => {
  const w = await world({ flanks: false });
  assert.equal((await lookupTarget('ENST00000284320', { ...w, source: 'ensembl-first' })).source, 'ensembl');
  const down = await world({ flanks: false, down: true });
  await assert.rejects(lookupTarget('ENST00000284320', { ...down, source: 'ensembl-first' }), (e) => e.kind === 'unavailable');
});

test('the default stays bundled-first', async () => {
  const w = await world({ release: 116 });
  assert.equal((await lookupTarget('ENST00000284320', w)).source, 'bundled');
});
