// Cas12a variant / search-slot definitions (port of app/variants.py). The table itself is
// data (data/cas12a_variants.json) and is passed in; nothing here reads files.

export const CUSTOM = '@custom';

/** The motif a slot searches, or null when no candidate variant is ticked (first ticked candidate wins). */
export function slotMotif(slot, selected, customPam) {
  for (const [variant, motif] of slot.candidates) {
    if (selected.has(variant)) return motif === CUSTOM ? customPam : motif;
  }
  return null;
}
