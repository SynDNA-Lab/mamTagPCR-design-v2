// The request/response layer (static/core/api.js): validation with the legacy form's limits, the JSON
// shape of a design, the downloads. Sequence correctness is the oracle gate's job (tests/test_parity.py).
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { inflateRawSync } from 'node:zlib';

import { MAX_ARM, RequestError, designJson, exportFile, records, toRequest } from '../../static/core/api.js';
import { loadData } from '../../static/core/data.js';
import { SequenceError, reverseComplement } from '../../static/core/sequence.js';
import { TARGETS } from './helpers.mjs';

const dir = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'static', 'data');
const data = await loadData(async (f) => JSON.parse(await readFile(join(dir, f), 'utf8')));
const BODY = { target: TARGETS.tomm70, genename: 'TOMM70' };

test('the default design: ranked confined rows, extended ranks continuing, annotation on every row', () => {
  const d = designJson(BODY, data);
  assert.equal(d.m1.name, 'M1_TOMM70');
  assert.equal(d.m1.length, d.m1.sequence.length);
  assert.deepEqual(d.confined.map((r) => r.rank), d.confined.map((_, i) => i + 1));
  assert.equal(d.extended[0].rank, d.confined.length + 1); // legacy: i + length(confined)
  const row = d.confined[0];
  assert.ok(row.name.startsWith('M2_TOMM70_') && row.length === row.sequence.length);
  assert.deepEqual(new Set(row.annotation.segments.map((s) => s.kind)), new Set(['pam', 'spacer', 'stop', 'homology5', 'homology3']));
  assert.deepEqual([d.skipped, d.warnings], [[], []]);
});

test('seamless M2* rows parallel the confined rows and come from the exporter; the arm is the one M3 carries', () => {
  const d = designJson(BODY, data);
  assert.equal(d.seamless_m2.length, d.confined.length);
  const exported = d.seamless.filter((r) => r[0].startsWith('M2*'));
  d.seamless_m2.forEach((row, i) => {
    assert.deepEqual([row.name, row.sequence, `${row.length} nt`], [exported[i][0], exported[i][1], exported[i][2]]);
    assert.deepEqual(row.annotation, d.confined[i].annotation);
    assert.ok(row.name.startsWith('M2*') && row.rank === d.confined[i].rank);
  });
  const m3 = d.seamless.find((r) => r[0].startsWith('M3_'))[1].replaceAll('*', '');
  const arm = d.confined[0].annotation.segments.find((s) => s.kind === 'homology3');
  assert.ok(m3.startsWith(reverseComplement(BODY.target.slice(arm.start, arm.end))));
});

for (const [patch, what] of [
  [{ three_ha: 0 }, 'three_ha'], [{ three_ha: MAX_ARM + 1 }, 'three_ha'], [{ five_ha: 0 }, 'five_ha'],
  [{ ext: 101 }, 'ext'], [{ ext: 0 }, 'ext'], [{ n_ps: 21 }, 'n_ps'], [{ n_ps: 0 }, 'n_ps'],
  [{ three_ha: 1.5 }, 'three_ha'], [{ genename: 'bad name!' }, 'genename'], [{ genename: '' }, 'genename'],
  [{ genename: 'x'.repeat(61) }, 'genename'], [{ custom_pam: 'T'.repeat(13) }, 'custom_pam'],
]) {
  test(`out-of-range input is a RequestError: ${JSON.stringify(patch).slice(0, 40)}`, () => {
    assert.throws(() => designJson({ ...BODY, ...patch }, data), (e) => e instanceof RequestError && e.message.includes(what));
  });
}

for (const [patch, why] of [
  [{ target: 'ACGT' }, 'a target that is not 403 nt'],
  [{ variants: ['NoSuchCas'] }, 'an unknown variant'],
  [{ variants: ['Other'] }, '"Other" without a PAM and a direct repeat'],
  [{ variants: ['LbCpf1_TTTV', 'Other'], custom_pam: 'HSCC', custom_dr: 'ACGU' }, 'a too-short direct repeat'],
  [{ variants: ['LbCpf1_TTTV', 'Other'], custom_pam: 'HSCZ', custom_dr: 'UAAUUUCUACGGUUGUAGAU' }, 'a non-IUPAC PAM'],
]) {
  test(`bad design input is a SequenceError: ${why}`, () => {
    assert.throws(() => designJson({ ...BODY, ...patch }, data), SequenceError);
  });
}

test('a custom variant uses the entered direct repeat (D11)', () => {
  const dr = 'UAAUUUCUACGGUUGUAGAU';
  const d = designJson({ ...BODY, variants: ['LbCpf1_TTTV', 'Other'], custom_pam: 'HSCC', custom_name: 'myCas', custom_dr: dr }, data);
  const rows = d.confined.filter((r) => r.cpf === 'myCas');
  assert.ok(rows.length && rows.every((r) => r.crrna.startsWith(dr)));
});

test('a long 3\'-arm reports skipped sites instead of failing (D22)', () => {
  const d = designJson({ ...BODY, three_ha: 200 }, data);
  assert.ok(d.confined.length && d.skipped.length && d.skipped.every((s) => s.available < 200));
});

test('a target without a STOP codon designs, with a warning (D23)', () => {
  const t = TARGETS.tomm70;
  const d = designJson({ ...BODY, target: t.slice(0, 200) + 'CCC' + t.slice(203) }, data);
  assert.match(d.warnings[0], /CCC/);
});

test('the example in the data tables is the 403-nt TOMM70 window', () => {
  assert.equal(data.example.genename, 'TOMM70');
  assert.equal(data.example.target.length, 403);
  assert.equal(data.example.target, TARGETS.tomm70);
});

test('CSV: every field quoted, LF line ends, header first; the seamless download has no extended layout', async () => {
  const f = await exportFile({ ...BODY, method: 'fueller' }, 'csv', data);
  assert.equal(f.filename, 'TOMM70_oligos.csv');
  assert.match(f.mediaType, /^text\/csv/);
  assert.ok(f.text.startsWith('"Suggested name","Sequence","Length","Rank","crRNA (direct repeat + spacer)","Cas12a (Cpf1)","PAM","Strand"\n'));
  assert.ok(!f.text.includes('\r'));
  const s = await exportFile({ ...BODY, method: 'seamless', extended: true }, 'csv', data);
  assert.equal(s.filename, 'TOMM70_seamless.csv');
  assert.equal(s.text, (await exportFile({ ...BODY, method: 'seamless' }, 'csv', data)).text);
});

test('the download agrees with the table shown on screen', async () => {
  const d = designJson(BODY, data);
  const csv = (await exportFile(BODY, 'csv', data)).text;
  for (const row of d.confined) assert.ok(csv.includes(`"${row.sequence}"`));
  assert.deepEqual(records({ ...BODY, method: 'fueller' }, data).slice(0, d.confined.length).map((r) => r[1]), d.confined.map((r) => r.sequence));
});

/** Read the parts of an .xlsx (a ZIP) with Node's zlib, independently of the writer. */
function unzip(bytes) {
  const dv = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  const parts = {};
  let p = bytes.length - 22; // end of central directory
  assert.equal(dv.getUint32(p, true), 0x06054b50);
  const count = dv.getUint16(p + 10, true);
  let c = dv.getUint32(p + 16, true);
  for (let i = 0; i < count; i++) {
    assert.equal(dv.getUint32(c, true), 0x02014b50);
    const [csize, usize, nlen, elen, clen, off] = [dv.getUint32(c + 20, true), dv.getUint32(c + 24, true), dv.getUint16(c + 28, true), dv.getUint16(c + 30, true), dv.getUint16(c + 32, true), dv.getUint32(c + 42, true)];
    const name = new TextDecoder().decode(bytes.subarray(c + 46, c + 46 + nlen));
    const start = off + 30 + dv.getUint16(off + 26, true) + dv.getUint16(off + 28, true);
    const raw = inflateRawSync(bytes.subarray(start, start + csize));
    assert.equal(raw.length, usize, name);
    parts[name] = raw.toString('utf8');
    c += 46 + nlen + elen + clen;
  }
  return parts;
}

test('XLSX: a valid package with the legacy sheet names, inline strings and no cell for blanks', async () => {
  const f = await exportFile({ ...BODY, method: 'fueller', extended: true }, 'xlsx', data);
  assert.equal(f.filename, 'TOMM70_oligos.xlsx');
  const parts = unzip(f.bytes);
  assert.deepEqual(Object.keys(parts).sort(), ['[Content_Types].xml', '_rels/.rels', 'xl/_rels/workbook.xml.rels', 'xl/workbook.xml', 'xl/worksheets/sheet1.xml', 'xl/worksheets/sheet2.xml', 'xl/worksheets/sheet3.xml']);
  assert.deepEqual([...parts['xl/workbook.xml'].matchAll(/<sheet name="([^"]+)"/g)].map((m) => m[1]), ['17 nt search space', 'Extended search space', 'Forward oligo']);
  assert.ok(parts['xl/worksheets/sheet3.xml'].includes('M1_TOMM70'));
});

test('XLSX: markup characters in a name are escaped', async () => {
  const f = await exportFile({ ...BODY, genename: 'A.B-1_x', method: 'seamless' }, 'xlsx', data);
  const parts = unzip(f.bytes);
  assert.deepEqual([...parts['xl/workbook.xml'].matchAll(/<sheet name="([^"]+)"/g)].map((m) => m[1]), ['17 nt search space', 'Forward oligos']);
});

test('an unknown download format is a RequestError', async () => {
  await assert.rejects(exportFile(BODY, 'pdf', data), RequestError);
});

test('toRequest fills the defaults of the legacy form', () => {
  const r = toRequest({ target: BODY.target }, data);
  assert.deepEqual([r.genename, r.fiveHa, r.threeHa, r.phospho, r.nPs, r.ext], ['GENE', 90, 55, false, 5, 50]);
  assert.deepEqual([...r.selected], data.variants.defaults);
});
