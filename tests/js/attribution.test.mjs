// Exhaustive checks of the attribution rule table (static/data/attribution_rules.json), run
// in-process: ~10,000 reachable inputs x 35 rule removals is too many for a pipe round trip each.
import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

import { attribute } from '../../static/core/attribution.js';
import { IUPAC } from '../../static/core/sequence.js';
import { slotMotif } from '../../static/core/variants.js';

const dir = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'static', 'data');
const variants = JSON.parse(await readFile(join(dir, 'cas12a_variants.json'), 'utf8'));
const rules = JSON.parse(await readFile(join(dir, 'attribution_rules.json'), 'utf8'));

const IDS = variants.variants.map((v) => v.id);
const CUSTOM_PAM = 'TTTV', CUSTOM_DR = 'UAAUUUCUACUCUUGUAGAU';

const concrete = (motif) => [...motif].reduce((acc, c) => acc.flatMap((p) => [...IUPAC[c]].map((b) => p + b)), ['']);

/** Every (pam, slot label, selection) the search can actually produce. */
function reachable() {
  const out = [];
  for (let mask = 0; mask < 1 << IDS.length; mask++) {
    const sel = new Set(IDS.filter((_, i) => mask & (1 << i)));
    for (const s of variants.slots) {
      const motif = slotMotif(s, sel, CUSTOM_PAM);
      if (motif) for (const pam of concrete(motif)) out.push([pam, s.label, sel]);
    }
  }
  return out;
}
const run = (cases, r) => cases.map(([pam, slot, sel]) => attribute(pam, slot, sel,
  { genename: 'X', customPam: CUSTOM_PAM, customName: 'n', customDr: CUSTOM_DR }, r));
const cases = reachable();

test('the reachable input space is the one the Python gate measured (9,776)', () => {
  assert.equal(cases.length, 9776);
});

test('every rule can change an output and none is dead (D9)', () => {
  const base = JSON.stringify(run(cases, rules));
  const dead = [];
  rules.rules.forEach((rule, i) => {
    const without = { ...rules, rules: rules.rules.filter((_, j) => j !== i) };
    if (JSON.stringify(run(cases, without)) === base) dead.push(rule.line);
  });
  assert.deepEqual(dead, [], `rules that never change any reachable output: ${dead}`);
});

test("no reachable hit keeps a placeholder name or repeat", () => {
  for (const [i, a] of run(cases, rules).entries()) {
    assert.ok(a.cpfname !== 'cpfname' && a.dr !== 'dr', JSON.stringify(cases[i]));
  }
});

test('Lb slots never get the As direct repeat, As slots never the Lb one (D7, D8)', () => {
  const LB = rules.direct_repeats.Lb.dna;
  run(cases, rules).forEach((a, i) => {
    const slot = cases[i][1];
    if (slot.startsWith('Lb')) assert.equal(a.dr, LB, JSON.stringify(cases[i]));
    else if (slot.startsWith('As')) assert.notEqual(a.dr, LB, JSON.stringify(cases[i]));
  });
});
