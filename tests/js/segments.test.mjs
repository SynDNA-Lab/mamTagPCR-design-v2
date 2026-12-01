// Oligo segments (static/core/segments.js): they must tile every oligo string exactly, and their texts
// must be the known parts, with and without phosphorothioates.
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

import { designJson } from '../../static/core/api.js';
import { loadData } from '../../static/core/data.js';
import { CASSETTE_SIDE, M1_PRIMER, M2PLUS_SIDE, M3_SIDE, M4_SIDE, insertPs, stripPs } from '../../static/core/oligos.js';
import { m2starSegments, starIndex } from '../../static/core/segments.js';
import { reverseComplement } from '../../static/core/sequence.js';
import { TARGETS } from './helpers.mjs';

const dir = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'static', 'data');
const data = await loadData(async (f) => JSON.parse(await readFile(join(dir, f), 'utf8')));
const SETS = { all: data.variants.defaults, lbtttv_enas: ['LbCpf1_TTTV', 'enAsCas12a'] };

const parts = (seq, segs) => Object.fromEntries(segs.map((s) => [s.kind, seq.slice(s.start, s.end)]));
function assertTiles(seq, segs, label) {
  let at = 0;
  for (const s of segs) {
    assert.equal(s.start, at, `${label}: gap or overlap before ${s.kind}`);
    assert.ok(s.end > s.start, `${label}: empty ${s.kind}`);
    at = s.end;
  }
  assert.equal(at, seq.length, `${label}: segments stop short of the end`);
}

for (const phospho of [false, true]) {
  for (const [name, target] of Object.entries(TARGETS)) {
    for (const [setName, variants] of Object.entries(SETS)) {
      test(`every oligo is tiled exactly and its parts are right: ${name} / ${setName} / phosphorothioates ${phospho}`, () => {
        const nPs = 5, ps = phospho ? nPs : 0;
        const d = designJson({ target, genename: 'G', variants, phospho, n_ps: nPs, ext: 50 }, data);
        // M1
        assertTiles(d.m1.sequence, d.m1.segments, 'M1');
        const m1 = parts(d.m1.sequence, d.m1.segments);
        assert.equal(m1.primer, M1_PRIMER);
        assert.equal(m1.arm5, insertPs(target.slice(200 - 90, 200), ps));
        // M2 rows (confined and extended)
        for (const row of [...d.confined, ...d.extended]) {
          assertTiles(row.sequence, row.segments, row.name);
          const p = parts(row.sequence, row.segments);
          assert.deepEqual([p.polIII, p.spacer, p.dr, p.side], ['AAAAAA', row.spacer, row.direct_repeat, CASSETTE_SIDE]);
          const arm = row.annotation.segments.find((s) => s.kind === 'homology3');
          assert.equal(stripPs(p.arm3), reverseComplement(target.slice(arm.start, arm.end)), `${row.name}: arm3`);
          assert.equal(stripPs(p.arm3).length, 55);
        }
        // seamless: M2*, M1, M3, M4
        d.seamless_m2.forEach((row) => {
          assertTiles(row.sequence, row.segments, row.name);
          const p = row.segments.filter((s) => ['plain', 'polya', 'polya-stop'].includes(s.kind));
          assert.equal(stripPs(row.sequence.slice(0, p.at(-1).end)), M2PLUS_SIDE, `${row.name}: the 42-nt fixed part`);
          assert.deepEqual(row.segments.filter((s) => s.kind === 'polya-stop').map((s) => stripPs(row.sequence.slice(s.start, s.end))), ['TCA', 'TTA', 'TTA']);
          const q = parts(row.sequence, row.segments.filter((s) => ['polIII', 'spacer', 'dr', 'side'].includes(s.kind)));
          assert.deepEqual([q.polIII, q.spacer, q.dr, q.side], ['AAAAAA', row.spacer, row.direct_repeat, CASSETTE_SIDE]);
        });
        const fixed = Object.fromEntries(d.seamless_fixed.map((f) => [f.name.split('_')[0], f]));
        for (const f of d.seamless_fixed) assertTiles(f.sequence, f.segments, f.name);
        assert.deepEqual(Object.keys(fixed), ['M1', 'M3', 'M4']);
        assert.equal(parts(fixed.M3.sequence, fixed.M3.segments).m3side, M3_SIDE);
        assert.equal(stripPs(parts(fixed.M4.sequence, fixed.M4.segments).m4), M4_SIDE);
        // M3 carries the very arm M2 carries
        if (d.confined.length) {
          assert.equal(parts(fixed.M3.sequence, fixed.M3.segments).arm3, parts(d.confined[0].sequence, d.confined[0].segments).arm3);
        }
      });
    }
  }
}

test('the M2* head is split exactly as the legacy app splits it: 10 | 8 | 3 | 4 | 3 | 10 | 3 | 1', () => {
  for (const n of [0, 1, 5, 20]) {
    const head = insertPs(M2PLUS_SIDE, n), seq = head + 'AAAAAA' + 'C'.repeat(20) + 'ATCTACAAGAGTAGAAATTA' + CASSETTE_SIDE;
    const segs = m2starSegments(seq, 20, 20, n).filter((s) => ['plain', 'polya', 'polya-stop'].includes(s.kind));
    assert.deepEqual(segs.map((s) => stripPs(seq.slice(s.start, s.end)).length), [10, 8, 3, 4, 3, 10, 3, 1], `n=${n}`);
    assert.equal(segs.at(-1).end, head.length);
  }
});

test('starIndex maps a base boundary to the string index of a phosphorothioate-modified 5\' end', () => {
  assert.deepEqual([0, 1, 5, 6, 40].map((b) => starIndex(b, 5)), [0, 2, 10, 11, 45]);
  assert.equal(insertPs('ACGTACGTAC', 3).slice(0, starIndex(3, 3)), 'A*C*G*');
});
