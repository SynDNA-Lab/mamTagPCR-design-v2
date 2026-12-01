// One design request, end to end: target -> ranked M2 table + M1 (port of app/design.py).
// No DOM and no I/O; the page, the Node CLI and the tests all call this.
import { attribute } from './attribution.js';
import { rank as penaltyRank, spacer } from './crrna.js';
import * as oligos from './oligos.js';
import { DC, DE, DEFAULT_EXT, RC, search } from './pam.js';
import {
  SequenceError, reverseComplement, toRna, validateDirectRepeat, validateTarget,
} from './sequence.js';

export const CSV_COLUMNS = [
  'Suggested name', 'Sequence', 'Length', 'Rank', 'crRNA (direct repeat + spacer)', 'Cas12a (Cpf1)', 'PAM', 'Strand',
];
export const STOPS = ['TAA', 'TAG', 'TGA'];

/** Fill in the defaults of a request. `selected` is any iterable of variant ids. */
export function makeRequest(r, variants) {
  return {
    target: r.target,
    genename: r.genename ?? 'GENE',
    selected: new Set(r.selected ?? variants.defaults),
    fiveHa: r.fiveHa ?? 90,
    threeHa: r.threeHa ?? 55,
    phospho: r.phospho ?? false,
    nPs: r.nPs ?? 5, // only used when phospho is on
    ext: r.ext ?? DEFAULT_EXT,
    customPam: r.customPam ?? null,
    customName: r.customName ?? '',
    customDr: r.customDr ?? null, // direct repeat of "Other": RNA 5'->3' as in the table (D11)
  };
}
export const ps = (req) => (req.phospho ? req.nPs : 0);

export const isConfined = (row) => row.hit.window === DC || row.hit.window === RC;
export const csvStrand = (row) => (row.hit.window === DC || row.hit.window === DE ? 'direct' : 'reverse');
export const crrnaColumn = (row) => row.attribution.crrnaDr + toRna(reverseComplement(row.spacer));

function buildRow(req, h, data) {
  const sp = spacer(req.target, h, req.ext);
  const attr = attribute(h.pam, h.slot, req.selected,
    { genename: req.genename, customPam: req.customPam, customName: req.customName, customDr: req.customDr }, data.rules);
  const sequence = oligos.m2(req.target, h, req.ext, req.threeHa, sp, attr.dr, ps(req));
  return {
    hit: h, spacer: sp, attribution: attr, penalty: penaltyRank(h, sp, attr.dr, req.ext),
    sequence, length: oligos.m2Length(req.threeHa, sp, attr.dr),
  };
}

/** order(distance) then order(oligorank) -- both stable (app.R:4066-4075). */
const order = (rows) => [...rows].sort((a, b) => a.hit.distance - b.hit.distance).sort((a, b) => a.penalty - b.penalty);

function warnings(target) {
  const codon = target.slice(200, 203);
  if (STOPS.includes(codon)) return [];
  return [`Positions 201-203 of the target read ${codon}, not a STOP codon (TAA, TAG or TGA); the oligos are designed around those three bases.`];
}

export function design(input, data) {
  let req = makeRequest(input, data.variants);
  const target = validateTarget(req.target);
  const customDr = req.customDr ? validateDirectRepeat(req.customDr) : null;
  if (req.selected.has('Other') && !(req.customPam && customDr)) {
    throw new SequenceError('The "Other" variant needs a PAM and a direct repeat.');
  }
  req = { ...req, target, customDr };
  const hits = search(target, req.selected, { ext: req.ext, customPam: req.customPam }, data.variants);
  const rows = [], skipped = [];
  for (const h of hits) {
    const armStart = oligos.threeArmStart(h, req.ext, spacer(target, h, req.ext).length);
    const available = target.length - (armStart - 1);
    if (available < req.threeHa) skipped.push({ hit: h, available }); // D22
    else rows.push(buildRow(req, h, data));
  }
  return {
    request: req,
    m1: oligos.m1(target, req.fiveHa, ps(req)),
    confined: order(rows.filter(isConfined)),
    extended: order(rows.filter((r) => !isConfined(r))),
    skipped,
    warnings: warnings(target),
  };
}
