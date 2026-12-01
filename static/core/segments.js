// Typed segments over an oligo string: which part of the oligo is the homology arm, the Pol III
// terminator, the spacer, ... The page colours them (the legacy app did the same with HTML spans
// built next to the sequence; here the segments are data and carry no markup).
//
// Coordinates are string indices, half-open, in the string as ordered -- INCLUDING the '*' of
// phosphorothioate bonds. Boundaries are derived from the END of the string, where the part lengths
// are fixed (cassette side, direct repeat, spacer, terminator), so they stay right however many
// phosphorothioates the arm carries.
import {
  CASSETTE_SIDE, M1_PRIMER, M2PLUS_SIDE, M3_SIDE, POLIII_TERMINATOR_TAIL,
} from './oligos.js';

// The M2* 5' part (M2PLUS_SIDE, 42 nt) is split by function exactly as mod_outtable_seamless does
// (app.R:3925-3960): 10 nt | poly(A) site 8 | STOP 3 | 4 | STOP 3 | 10 | STOP 3 | 1.
const M2STAR_SPLITS = [
  ['plain', 10], ['polya', 8], ['polya-stop', 3], ['polya', 4], ['polya-stop', 3], ['polya', 10], ['polya-stop', 3], ['polya', 1],
];

const seg = (kind, start, end) => ({ kind, start, end });

/** Base index b of the first n bases carrying a '*' -> its index in the string. */
export const starIndex = (b, n) => b + Math.min(b, n);

/** Segments from a list of [kind, length] taken from the END of the string, plus a leading rest. */
function fromEnd(total, restKind, parts) {
  const out = [];
  let end = total;
  for (const [kind, len] of parts) { out.push(seg(kind, end - len, end)); end -= len; }
  if (end > 0 && restKind) out.push(seg(restKind, 0, end)); // restKind null: the caller adds the head itself
  return out.reverse();
}

/** M1: 5'-homology arm (green), then the primer-binding part (blue). */
export const m1Segments = (seq) => fromEnd(seq.length, 'arm5', [['primer', M1_PRIMER.length]]);

/** M2: 3'-homology arm (reverse orientation), Pol III terminator, spacer, direct repeat, cassette side. */
export const m2Segments = (seq, spacerLen, drLen) => fromEnd(seq.length, 'arm3', [
  ['side', CASSETTE_SIDE.length], ['dr', drLen], ['spacer', spacerLen], ['polIII', POLIII_TERMINATOR_TAIL.length],
]);

/** M2*: the fixed 5' part (10 nt, poly(A) site with its three STOP triplets), then as M2 without an arm. */
export function m2starSegments(seq, spacerLen, drLen, nPs) {
  const tail = fromEnd(seq.length, null, [
    ['side', CASSETTE_SIDE.length], ['dr', drLen], ['spacer', spacerLen], ['polIII', POLIII_TERMINATOR_TAIL.length],
  ]);
  const head = [];
  let b = 0;
  for (const [kind, len] of M2STAR_SPLITS) { head.push(seg(kind, starIndex(b, nPs), starIndex(b + len, nPs))); b += len; }
  if (b !== M2PLUS_SIDE.length) throw new Error('M2* split does not cover M2PLUS_SIDE');
  return [...head, ...tail];
}

/** M3: the same 3'-homology arm as M2, then the fixed M3 side. */
export const m3Segments = (seq) => fromEnd(seq.length, 'arm3', [['m3side', M3_SIDE.length]]);

/** M4 is generic: a single part. */
export const m4Segments = (seq) => [seg('m4', 0, seq.length)];
