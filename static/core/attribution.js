// Variant / direct-repeat attribution for each PAM hit (port of app/attribution.py; app.R:1483-2051).
// 35 ordered rules, replayed in source order: every matching rule fires and later ones overwrite
// earlier ones; "append" rules extend the current name. State starts as the legacy placeholder
// strings, so a hit that no rule claims keeps them literally -- exactly what the old table showed.

import { CUSTOM } from './variants.js';
import { iupacFits, reverseComplement, toRna } from './sequence.js';

export function attribute(pam, slot, selected, { genename, customPam = null, customName = '', customDr = null }, rules) {
  const drs = rules.direct_repeats;
  let cpfname = 'cpfname', sugname = 'sugname', dr = 'dr', crrnaDr = 'crRNAdr';
  selected = new Set(selected);

  for (const rule of rules.rules) {
    if (!rule.selected.every((v) => selected.has(v))) continue;
    if (rule.not_selected.some((v) => selected.has(v))) continue;
    const rs = rule.slot;
    if (rs === 'Lb*') {
      if (!slot.includes('Lb')) continue; // grepl("Lb", cpf)
    } else if (rs !== null && slot !== rs) continue;
    const motifs = rule.motifs.map((m) => (m === CUSTOM ? customPam : m));
    if (motifs.some((m) => m === null || m === undefined || m === '')) continue;
    if (rule.dr === CUSTOM && !customDr) throw new Error('the "Other" variant needs a direct repeat (custom_dr)');
    if (!motifs.some((m) => iupacFits(pam, m))) continue;

    const mode = rule.name.mode;
    if (mode === 'set') cpfname = rule.name.value;
    else if (mode === 'append') cpfname = cpfname + '/' + rule.name.value;
    else cpfname = customName;
    sugname = `M2_${genename}_${cpfname}`;
    if (rule.dr === CUSTOM) {
      dr = reverseComplement(customDr.replaceAll('U', 'T'));
      crrnaDr = customDr;
    } else {
      dr = drs[rule.dr].dna;
      crrnaDr = toRna(reverseComplement(dr));
    }
  }
  return { cpfname, sugname, dr, crrnaDr };
}
