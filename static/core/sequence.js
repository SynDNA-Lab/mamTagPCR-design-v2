// DNA sequence primitives (port of app/sequence.py). Pure functions over plain strings.
// Sequences are upper-case ACGT; PAM patterns may use the full IUPAC ambiguity alphabet.

export class SequenceError extends Error {
  constructor(message) { super(message); this.name = 'SequenceError'; }
}

/** IUPAC ambiguity code -> the unambiguous bases it stands for. */
export const IUPAC = {
  A: 'A', C: 'C', G: 'G', T: 'T',
  R: 'AG', Y: 'CT', S: 'CG', W: 'AT', K: 'GT', M: 'AC',
  B: 'CGT', D: 'AGT', H: 'ACT', V: 'ACG', N: 'ACGT',
};

const COMP_FROM = 'ACGTRYSWKMBDHVNacgtryswkmbdhvn';
const COMP_TO = 'TGCAYRSWMKVHDBNtgcayrswmkvhdbn';
const COMP = Object.fromEntries([...COMP_FROM].map((c, i) => [c, COMP_TO[i]]));

export const TARGET_LEN = 403; // 200 nt upstream + STOP codon + 200 nt downstream
export const MIN_DR_LEN = 11; // the legacy UI required nchar(direct repeat) > 10

const sorted = (set) => [...set].sort();

/** Upper-case and strip all whitespace (app.R:647). */
export function cleanSequence(seq) {
  return seq.replace(/\s/g, '').toUpperCase();
}

/** Clean; require unambiguous DNA of exactly 403 nt (app.R:725-731). */
export function validateTarget(seq) {
  seq = cleanSequence(seq);
  const bad = new Set([...seq].filter((c) => !'ACGT'.includes(c)));
  if (bad.size) throw new SequenceError('Target sequence contains non-ACGT character(s): ' + sorted(bad).join(', '));
  if (seq.length !== TARGET_LEN) {
    throw new SequenceError(`Please provide a sequence of ${TARGET_LEN} nt (got ${seq.length}) or retrieve your target by providing the Ensembl transcript ID.`);
  }
  return seq;
}

/** Clean a PAM pattern and reject anything outside the IUPAC alphabet. */
export function validatePattern(pattern) {
  pattern = cleanSequence(pattern);
  if (!pattern) throw new SequenceError('Empty PAM pattern.');
  const bad = new Set([...pattern].filter((c) => !(c in IUPAC)));
  if (bad.size) throw new SequenceError('PAM pattern contains non-IUPAC character(s): ' + sorted(bad).join(', '));
  return pattern;
}

/** A name usable in oligo and file names: [A-Za-z0-9_.-] only (D4 gene names such as si:ch211-107o10.3). */
export function safeName(name, fallback = 'GENE', limit = 60) {
  for (const candidate of [name, fallback]) {
    const cleaned = String(candidate || '').trim().replace(/[^A-Za-z0-9_.-]+/g, '_').replace(/^_+|_+$/g, '').slice(0, limit);
    if (cleaned) return cleaned;
  }
  return 'GENE';
}

/** Clean a user-entered crRNA direct repeat; return it as RNA (ACGU), 5'->3'. */
export function validateDirectRepeat(dr) {
  dr = cleanSequence(dr).replaceAll('T', 'U');
  if (!dr) throw new SequenceError('Empty direct repeat.');
  const bad = new Set([...dr].filter((c) => !'ACGU'.includes(c)));
  if (bad.size) throw new SequenceError('Direct repeat may contain only A, C, G, U (or T): ' + sorted(bad).join(', '));
  if (dr.length < MIN_DR_LEN) throw new SequenceError(`Direct repeat must be at least ${MIN_DR_LEN} nt long.`);
  return dr;
}

/** Reverse complement, IUPAC-aware (characters outside the table pass through, as str.translate does). */
export function reverseComplement(seq) {
  let out = '';
  for (let i = seq.length - 1; i >= 0; i--) out += COMP[seq[i]] ?? seq[i];
  return out;
}

/** Complement without reversing (the legacy app draws the bottom strand this way). */
export function complement(seq) {
  let out = '';
  for (const c of seq) out += COMP[c] ?? c;
  return out;
}

/** T -> U, for displaying crRNA sequences. */
export function toRna(seq) {
  return seq.replaceAll('T', 'U').replaceAll('t', 'u');
}

/** Every start offset (0-based) where the IUPAC pattern matches, overlapping (Biostrings::matchPattern). */
export function findAll(pattern, target) {
  pattern = validatePattern(pattern);
  const sets = [...pattern].map((c) => IUPAC[c]);
  const out = [];
  for (let i = 0; i + sets.length <= target.length; i++) {
    let ok = true;
    for (let j = 0; j < sets.length; j++) if (!sets[j].includes(target[i + j])) { ok = false; break; }
    if (ok) out.push(i);
  }
  return out;
}

export const countMatches = (pattern, target) => findAll(pattern, target).length;

/** Does the found hit fit the motif? Ambiguity codes match on both sides; lengths must be equal (D10). */
export function iupacFits(hit, motif) {
  if (!hit || hit.length !== motif.length) return false;
  for (let i = 0; i < hit.length; i++) {
    const a = IUPAC[hit[i]], b = IUPAC[motif[i]];
    if (![...a].some((x) => b.includes(x))) return false;
  }
  return true;
}

// ---- 2-bit codec for the bundled flank tables -------------------------------------------
const PACK = { A: 0, C: 1, G: 2, T: 3 };
const UNPACK = 'ACGT';

export function pack2bit(seq) {
  const out = new Uint8Array(Math.ceil(seq.length / 4));
  for (let i = 0; i < seq.length; i++) {
    const bits = PACK[seq[i]];
    if (bits === undefined) throw new SequenceError(`Cannot 2-bit pack non-ACGT base '${seq[i]}'`);
    out[i >> 2] |= bits << (6 - 2 * (i % 4));
  }
  return out;
}

export function unpack2bit(blob, length) {
  if (length > blob.length * 4) throw new SequenceError('Blob too short for requested length.');
  let out = '';
  for (let i = 0; i < length; i++) out += UNPACK[(blob[i >> 2] >> (6 - 2 * (i % 4))) & 3];
  return out;
}
