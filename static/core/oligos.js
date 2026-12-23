// Oligo assembly: M1, M2 and the seamless M2*/M3/M4 (port of app/oligos.py). Pure string
// functions, no markup: one construction, coloured by the page from annotate.js segments.
import { DC, DE, RC } from './pam.js';
import { reverseComplement } from './sequence.js';

export const POLIII_TERMINATOR_TAIL = 'AAAAAA';
export const CASSETTE_SIDE = 'GCTAGCTGCATCGGTACC'; // 3' end of the M2 oligo
export const M1_PRIMER = 'TCAGGTGGAGGAGGTAGTG'; // forward primer-binding part of M1

// Seamless method (Lou et al.): app.R:24-26
export const M2PLUS_SIDE = 'ATGTGGCGGACCGCCCACTCAGACTTTATTTCAGCTAATTAA';
export const M3_SIDE = 'TCAGAAGAACTCGTCAAGAAGG';
export const M4_SIDE = 'TAAGATACATTGATGAGTTTGGACAAACC';

/** Phosphorothioate bonds at the 5' end: a '*' after each of the first n bases. */
export function insertPs(seq, n) {
  if (n <= 0) return seq;
  return [...seq.slice(0, n)].map((b) => b + '*').join('') + seq.slice(n);
}

export const stripPs = (seq) => seq.replaceAll('*', '');

/** Forward oligo: the 5'-homology arm up to the last base before the STOP codon + the tag primer. */
export function m1(target, fiveHa, nPs = 0) {
  return insertPs(target.slice(200 - fiveHa, 200), nPs) + M1_PRIMER;
}

/** First base (1-based) of the 3'-homology arm.
 *
 *  Window coordinates: the target is 403 nt — 1-200 upstream, 201-203 STOP, 204-403 downstream.
 *  m1() ends the 5' arm at 200 and the 3' arm starts at 204 at the earliest, so the STOP codon is
 *  in neither arm: the cassette replaces it.
 *
 *  - confined (DC, RC): 204, anchored on the STOP codon, wherever the PAM sits.
 *  - direct* (DE): the hit is reported in the window that starts at 201 (`lookforpam` `de` searches
 *    target[201:(203+ext)], appfunctions.R:38), so its absolute position is start + 200, and the arm
 *    begins immediately after the protospacer — it abuts the cut site.
 *  - reverse*: anchored on the PAM (app.R:2214).
 *
 *  D1: the legacy app used +200 at app.R:2187 (HTML) and 3689 (CSV with phosphorothioates) but +203
 *  at 3705 (CSV without), which shifted that one output 3 nt downstream and left a gap between the
 *  protospacer and the arm. +200 everywhere (lab decision, 2026-12-23): 203 is the end-of-STOP
 *  anchor the reverse* branch needs, not the window offset, and nothing is skipped here — the arm is
 *  already past the STOP codon. */
export function threeArmStart(h, ext, spacerLen) {
  if (h.window === DC || h.window === RC) return 200 + 4;
  if (h.window === DE) return h.start + h.width + 200 + spacerLen;
  return 203 + ext - h.start - h.width + 2; // reverse*
}

/** Reverse oligo: rc(3'-homology arm) + AAAAAA + crRNA + direct repeat + 3' side. */
export function m2(target, h, ext, threeHa, crrna, dr, nPs = 0) {
  const a = threeArmStart(h, ext, crrna.length);
  const arm = target.slice(a - 1, a - 1 + threeHa);
  return insertPs(reverseComplement(arm), nPs) + POLIII_TERMINATOR_TAIL + crrna + dr + CASSETTE_SIDE;
}

/** Plaintext length shown in the table: the arm + fixed parts (stars excluded). */
export const m2Length = (threeHa, crrna, dr) =>
  threeHa + POLIII_TERMINATOR_TAIL.length + crrna.length + dr.length + CASSETTE_SIDE.length;

// ---- Seamless method: derived from the M2 rows (mod_outtable_seamless, app.R:4811) ------------
export function seamlessM2star(m2Seq, threeHa, nPs) {
  const haLen = threeHa + nPs; // stars are part of the string
  return insertPs(M2PLUS_SIDE, nPs) + m2Seq.slice(haLen);
}

export function seamlessM3(m2Seq, threeHa, nPs) {
  const haLen = threeHa + nPs;
  return m2Seq.slice(0, haLen) + M3_SIDE;
}

export const seamlessM4 = (nPs) => insertPs(M4_SIDE, nPs);
