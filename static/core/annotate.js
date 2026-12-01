// Typed duplex annotation of one design row, in target coordinates (port of app/annotate.py):
// 0-based, half-open, on the 403-nt window whose STOP codon is [200, 203). No HTML here.
import { SPACER_LEN } from './crrna.js';
import * as oligos from './oligos.js';
import { DC, DE, RC } from './pam.js';

export const STOP = [200, 203];
// The legacy search-space window (aroundstop, appfunctions.R:20): 10 nt flank + 17 + STOP + 17 + 10 nt.
export const LEGACY_VIEW = [200 - 27, 203 + 27];
export const VIEW_MARGIN = 10;
// Cas12a makes a staggered cut distal to the PAM: after nt 18 on the PAM-containing strand and
// after nt 23 on the complementary strand.
export const CUT_PAM_STRAND = 18;
export const CUT_OTHER_STRAND = 23;

function pamAndSpacer(row, ext) {
  const h = row.hit;
  let a;
  if (h.window === DC) a = 183 + h.start - 1;
  else if (h.window === DE) a = 200 + h.start - 1;
  else if (h.window === RC) a = 221 - h.start - h.width;
  else a = 204 + ext - h.start - h.width; // RE
  const forward = h.window === DC || h.window === DE;
  const pam = { kind: 'pam', start: a, end: a + h.width, strand: forward ? '+' : '-' };
  const sp = forward
    ? { kind: 'spacer', start: pam.end, end: pam.end + SPACER_LEN, strand: '+' }
    : { kind: 'spacer', start: pam.start - SPACER_LEN, end: pam.start, strand: '-' };
  return [pam, sp];
}

export function annotate(d, row) {
  const req = d.request;
  const [pam, sp] = pamAndSpacer(row, req.ext);
  const forward = row.hit.window === DC || row.hit.window === DE;
  const [cutA, cutB] = forward
    ? [sp.start + CUT_PAM_STRAND, sp.start + CUT_OTHER_STRAND]
    : [sp.end - CUT_PAM_STRAND, sp.end - CUT_OTHER_STRAND];
  const a3 = oligos.threeArmStart(row.hit, req.ext, row.spacer.length) - 1;
  const segments = [
    { kind: 'homology5', start: 200 - req.fiveHa, end: 200, strand: '+' },
    { kind: 'stop', start: STOP[0], end: STOP[1], strand: '+' },
    { kind: 'homology3', start: a3, end: a3 + req.threeHa, strand: '+' },
    pam, sp,
  ];
  // The window to draw: the legacy 57 nt (extended rows: up to the end of the extension), widened to
  // hold BOTH homology arms, the PAM and the target, plus a margin. The 5' arm used to be left out, so
  // the 90-nt arm was never in view.
  const confined = row.hit.window === DC || row.hit.window === RC;
  const reach = confined ? LEGACY_VIEW[1] : Math.max(LEGACY_VIEW[1], 203 + req.ext);
  const lo = Math.max(0, Math.min(LEGACY_VIEW[0], ...segments.map((s) => s.start)) - VIEW_MARGIN);
  const hi = Math.min(403, Math.max(reach, ...segments.map((s) => s.end)) + VIEW_MARGIN);
  return { segments, cut_pam_strand: cutA, cut_other_strand: cutB, view: [lo, hi] };
}
