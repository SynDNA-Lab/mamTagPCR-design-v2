import test from 'node:test';
import assert from 'node:assert/strict';

import { Flanks, KEY_BYTES, RECORD, httpRange } from '../../static/core/flanks.js';
import { TranscriptNotFound } from '../../static/core/ensembl.js';
import { buildTable, memoryFlanks, sampleRecords } from './helpers.mjs';

const records = sampleRecords(25);
const ids = Object.keys(records);
const setup = async (opts) => { const f = memoryFlanks([buildTable({ records, block: 4 })], opts); await f.init(); return f; };

test('every id is found across block boundaries, with its own window and name', async () => {
  const f = await setup();
  for (const id of ids) {
    const t = await f.lookup(id);
    assert.equal(t.sequence, records[id][1], id);
    assert.deepEqual([t.gene_name, t.transcript_id, t.species, t.source, t.release], [records[id][0], id, 'homo_sapiens', 'bundled', '116']);
  }
});

test('a lookup is exactly two range reads: one key block and one 121-byte record', async () => {
  const f = await setup();
  f.reads.length = 0;
  await f.lookup(ids[10]);
  assert.equal(f.reads.length, 2);
  assert.equal(f.reads[0].name, 'homo_sapiens.116.keys');
  assert.equal(f.reads[0].end - f.reads[0].start + 1, 4 * KEY_BYTES); // block = 4 keys
  assert.equal(f.reads[0].start % (4 * KEY_BYTES), 0);
  assert.equal(f.reads[1].name, 'homo_sapiens.116.rec');
  assert.equal(f.reads[1].end - f.reads[1].start + 1, RECORD);
  assert.equal(f.reads[1].start, 10 * RECORD);
});

test('the last, partial block is read with the right length', async () => {
  const f = await setup();
  f.reads.length = 0;
  await f.lookup(ids[24]); // 25 records, block 4 -> the last block holds a single key
  assert.equal(f.reads[0].end - f.reads[0].start + 1, 1 * KEY_BYTES);
});

test('ids that are not in the table are misses, not errors, and cost at most one key block', async () => {
  const f = await setup();
  for (const miss of ['ENST00000000050', 'ENST99999999999', 'ENST00000000001']) {
    f.reads.length = 0;
    assert.equal(await f.lookup(miss), null, miss);
    assert.ok(f.reads.length <= 1);
  }
  assert.equal(await f.lookup('ENSMUST00000000100'), null); // another species' prefix: no table at all
  await assert.rejects(f.target('ENST00000000050'), TranscriptNotFound);
});

test('version suffixes and case are normalised', async () => {
  const f = await setup();
  assert.equal((await f.lookup(ids[3].toLowerCase() + '.7')).transcript_id, ids[3]);
});

test('tableFor picks the species by id prefix; malformed ids have none', async () => {
  const fly = buildTable({ slug: 'drosophila_melanogaster', release: '116', records: sampleRecords(6, 'FBtr', 7, 70000) });
  const f = memoryFlanks([buildTable({ records }), fly]);
  await f.init();
  assert.equal(f.tableFor('ENST00000000100').slug, 'homo_sapiens');
  assert.equal(f.tableFor('FBtr0070007').slug, 'drosophila_melanogaster');
  assert.equal(f.tableFor('TOMM70'), null);
  assert.equal((await f.lookup(Object.keys(fly.files).length && 'FBtr0070007')).gene_name, 'GENE1');
});

test('no index (404) means Ensembl-only mode: init never throws', async () => {
  const f = await setup({ index: false });
  assert.equal(f.available, false);
  assert.equal(f.tableFor(ids[0]), null);
});

test('gene names are stored as UTF-8 padded with NULs and read back trimmed', async () => {
  const win = 'A'.repeat(200) + 'TAA' + 'C'.repeat(200);
  const f = memoryFlanks([buildTable({ records: { ENST00000000001: ['si:ch211-107o10.3', win], ENST00000000002: ['X', win] } })]);
  await f.init();
  assert.equal((await f.lookup('ENST00000000001')).gene_name, 'si:ch211-107o10.3');
  assert.equal((await f.lookup('ENST00000000002')).gene_name, 'X');
});

test('httpRange: 206 is used as-is; a server that ignores Range (200) still works, with one warning', async () => {
  const body = Uint8Array.from({ length: 300 }, (_, i) => i % 256);
  const partial = httpRange(async (u, init) => { const m = /bytes=(\d+)-(\d+)/.exec(init.headers.Range); return new Response(body.slice(+m[1], +m[2] + 1), { status: 206 }); });
  assert.deepEqual([...(await partial('u', 10, 14))], [10, 11, 12, 13, 14]);
  const warnings = [];
  const orig = console.warn; console.warn = (m) => warnings.push(m);
  try {
    const whole = httpRange(async () => new Response(body, { status: 200 }));
    assert.deepEqual([...(await whole('u', 10, 14))], [10, 11, 12, 13, 14]);
    await whole('u', 0, 1);
  } finally { console.warn = orig; }
  assert.equal(warnings.length, 1);
  await assert.rejects(httpRange(async () => new Response('', { status: 404 }))('u', 0, 1), /HTTP 404/);
});

test('Flanks.init reads index.json from the base URL', async () => {
  const seen = [];
  const f = new Flanks('some/where', { readJson: async (u) => { seen.push(u); return { species: [] }; } });
  assert.equal(await f.init(), false);
  assert.deepEqual(seen, ['some/where/index.json']);
});
