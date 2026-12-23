// Spacer extraction and the ranking heuristic (port of app/crrna.py; app.R:1421-1468).
import { CONFINED, DC, DE, RC, RE } from './pam.js';
import { iupacFits, reverseComplement } from './sequence.js';

export const SPACER_LEN = 20;
export const UNCONVENTIONAL = ['MCCC', 'RATR']; // +3 rank (app.R:1455-1463)

/** crRNAstart (1-based) per strand, app.R:1422-1441. */
function start(h, ext) {
  const L = h.width;
  if (h.window === DC) return h.start + L + 200 - CONFINED;
  if (h.window === RC) return h.start - L + 2 * (CONFINED + 3 - h.start) + 200 - CONFINED - 2;
  if (h.window === DE) return h.start + L + 200;
  return ext - h.start - L + 1 + 203; // reverse*
}

/** What the legacy code stores in crRNAs[i]: revcomp of the 20 nt after the PAM for the direct
 *  strands, the raw slice for the reverse strands -- the form that goes into M2 as-is. */
export function spacer(target, h, ext) {
  const cs = start(h, ext);
  if (h.window === DC || h.window === DE) return reverseComplement(target.slice(cs - 1, cs + 19));
  return target.slice(cs - 20, cs);
}

/** Nucleotides between the crRNA's far end and the STOP codon for a reverse* hit. */
export const stopGap = (h, spacerLen, ext) => (ext - h.start) - (h.width + spacerLen);

/** Lower is better; > 5 means "not suggested" (starred). crrna and dr are in oligo orientation. */
export function rank(h, crrna, dr, ext) {
  let r = 0;
  if ((crrna + dr).includes('AAAA')) r = 6; // potential Pol III terminator (D17): an assignment
  if (UNCONVENTIONAL.some((m) => iupacFits(h.pam, m))) r += 3;
  if (h.strand === 'reverse') r += 1; // cleavage site is always before the STOP codon
  if (h.window === RE && stopGap(h, crrna.length, ext) <= 1) r += 1; // rule from the legacy display code (D19)
  return r;
}
