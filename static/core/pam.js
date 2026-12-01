// PAM search over the four windows around the STOP codon (port of app/pam.py).
// Coordinates in comments are the legacy R ones: 1-based inclusive on the 403-nt target whose
// STOP codon is at 201-203.

import { TARGET_LEN, findAll, reverseComplement, validatePattern } from './sequence.js';
import { slotMotif } from './variants.js';

export const STOP_START = 201; // 1-based
export const CONFINED = 17; // 17 nt either side of the STOP codon (JCB 2020 Fig. 7a)
export const DEFAULT_EXT = 50; // legacy default for the extended size (app.R:1108)

// Window indices, in the order the legacy code merges them.
export const DC = 0, RC = 1, DE = 2, RE = 3;
export const STRAND = { [DC]: 'direct', [RC]: 'reverse', [DE]: 'direct*', [RE]: 'reverse*' };

/** The four search windows (lookforpam, appfunctions.R:33-45). */
export function windows(target, ext) {
  const t = target;
  return [
    t.slice(183, 203), // dc: target[184:203]
    reverseComplement(t.slice(200, 220)), // rc: revcomp(target[201:220])
    t.slice(200, 203 + ext), // de: target[201:(203+ext)]
    ext > CONFINED ? reverseComplement(t.slice(217, 203 + ext)) : null, // re
  ];
}

/** distance and sort columns exactly as app.R:1344-1402. */
function distanceSort(window, start, ext) {
  if (window === DC) return [200 - 17 + start + 22 - 203 - 1, start];
  if (window === RC) return [Math.abs(203 + 17 - start + 1 - 22 - 200), start];
  if (window === DE) return [start + 22 - 1, ext - start];
  return [Math.abs(ext - start + 1 - 22), start];
}

/**
 * All PAM hits in the legacy row order: window-major, then slot-major in the cascade order of
 * data/cas12a_variants.json, then ascending start.
 * A hit is { window, strand, slot, start (1-based in the window), width, pam, distance, sort }.
 */
export function search(target, selected, { ext = DEFAULT_EXT, customPam = null } = {}, variants) {
  if (target.length !== TARGET_LEN) throw new Error(`target must be ${TARGET_LEN} nt`);
  selected = new Set(selected);
  if (customPam != null) customPam = validatePattern(customPam);
  const hits = [];
  windows(target, ext).forEach((win, w) => {
    if (win === null) return;
    for (const slot of variants.slots) {
      const motif = slotMotif(slot, selected, customPam);
      if (motif === null) continue;
      for (const off of findAll(motif, win)) {
        const start = off + 1;
        const [distance, sort] = distanceSort(w, start, ext);
        hits.push({
          window: w, strand: STRAND[w], slot: slot.label, start, width: motif.length,
          pam: win.slice(off, off + motif.length), distance, sort,
        });
      }
    }
  });
  return hits;
}
