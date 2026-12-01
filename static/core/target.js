// Where does a transcript's 403-nt window come from? (port of the /api/target logic in app/api.py)
//
//   auto     the bundled table when it holds the id and is the same Ensembl release as the live
//            service (no REST lookup; windows verified identical to REST); otherwise Ensembl, falling
//            back to the bundled table only when Ensembl is unreachable. A newer live release wins,
//            so freshness is automatic.
//   ensembl-first  Ensembl is the authority: ask REST first and use the bundled table only when Ensembl
//            cannot be reached (an answer from Ensembl, including "not found", is never overridden).
//   ensembl / bundled   force one side (no fallback).
//
// Every answer names its source and release, so a design is never silently based on a different
// annotation than the one the user expects.
import {
  EnsemblUnavailable, InvalidTranscriptId, NonCoding, TranscriptNotFound, UnsuitableStop,
} from './ensembl.js';
import { safeName } from './sequence.js';

/** A lookup failure the page can show: kind is invalid | not_found | non_coding | unsuitable_stop | unavailable. */
export class TargetError extends Error {
  constructor(kind, message) { super(message); this.name = 'TargetError'; this.kind = kind; }
}

const UNBUNDLED = 'Ensembl REST is unreachable and this ID is not in the bundled offline table (human, mouse, rat, zebrafish, fruit fly).';
const outage = (release) => `Ensembl REST is unreachable right now; this sequence comes from the bundled table (Ensembl release ${release}).`;

export const SOURCES = ['auto', 'ensembl-first', 'ensembl', 'bundled'];

export async function lookupTarget(rawId, { ensembl, flanks = null, source = 'auto' } = {}) {
  const haveFlanks = !!(flanks && flanks.available);
  let t, note = null;

  const viaEnsembl = async () => {
    try { return await ensembl.target(rawId); } catch (e) {
      if (!(e instanceof EnsemblUnavailable) || source === 'ensembl' || !haveFlanks) throw e;
      const hit = await flanks.lookup(rawId);
      if (!hit) throw new TargetError('unavailable', UNBUNDLED);
      note = outage(hit.release);
      return hit;
    }
  };

  try {
    if (source === 'bundled') {
      if (!haveFlanks) throw new TranscriptNotFound('No bundled tables are installed.');
      t = await flanks.target(rawId);
    } else if (source === 'auto' && haveFlanks) { // 'ensembl-first' skips this branch: REST first
      const hit = await flanks.lookup(rawId); // null when the id is not in the table
      if (!hit) t = await viaEnsembl();
      else {
        const live = await ensembl.release(); // one quick, cached probe
        if (live === hit.release) t = hit; // current: no REST lookup needed
        else if (live === null) { t = hit; note = outage(hit.release); } // Ensembl unreachable
        else t = await ensembl.target(rawId, hit.gene_name); // the live service is newer: freshness wins
      }
    } else {
      t = await viaEnsembl();
    }
  } catch (e) {
    if (e instanceof TargetError) throw e;
    if (e instanceof InvalidTranscriptId) throw new TargetError('invalid', e.message);
    if (e instanceof TranscriptNotFound) throw new TargetError('not_found', source === 'bundled' ? e.message : 'Provided transcript ID was not found.');
    if (e instanceof NonCoding) throw new TargetError('non_coding', e.message);
    if (e instanceof UnsuitableStop) throw new TargetError('unsuitable_stop', e.message);
    if (e instanceof EnsemblUnavailable) throw new TargetError('unavailable', 'Ensembl is not reachable right now.');
    throw e;
  }
  return { ...t, note, suggested_name: safeName(t.gene_name, t.transcript_id) };
}
