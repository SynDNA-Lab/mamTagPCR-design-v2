// The request/response layer the page and the CLI share (port of app/api.py): validation with the
// legacy form's limits, the JSON shape of a design, and the CSV/XLSX downloads. A download re-runs
// the same pure design, so it can never disagree with what is on screen.
import { annotate } from './annotate.js';
import { m1Segments, m2Segments, m2starSegments, m3Segments, m4Segments } from './segments.js';
import { DEFAULT_EXT } from './pam.js';
import { design, crrnaColumn, csvStrand } from './design.js';
import * as exporter from './export.js';
import { SequenceError } from './sequence.js';
import { toXlsx } from './xlsx.js';

// Input limits of the legacy form (appUI.R:474-573).
export const MAX_ARM = 200, MAX_EXT = 100, MAX_PS = 20;

/** A client error: bad input (the HTTP API answered 400/422 for these). */
export class RequestError extends Error {
  constructor(message) { super(message); this.name = 'RequestError'; }
}

const isInt = (v) => Number.isInteger(v);
function bounded(name, v, lo, hi) {
  if (!isInt(v) || v < lo || v > hi) throw new RequestError(`${name}: must be an integer between ${lo} and ${hi}`);
  return v;
}

/** Validate a request body (snake_case, as the HTTP API took it) and turn it into a design request. */
export function toRequest(body, data) {
  const v = data.variants;
  const genename = body.genename ?? 'GENE';
  if (typeof genename !== 'string' || genename.length < 1 || genename.length > 60 || !/^[\w.-]+$/.test(genename)) {
    throw new RequestError('genename: letters, digits, ".", "_" and "-" only (1-60 characters)');
  }
  const known = new Set(v.variants.map((x) => x.id));
  const chosen = body.variants ?? v.defaults;
  const unknown = chosen.filter((x) => !known.has(x)).sort();
  if (unknown.length) throw new SequenceError('Unknown Cas12a variant(s): ' + unknown.join(', '));
  if ((body.custom_pam ?? '').length > 12) throw new RequestError('custom_pam: at most 12 characters');
  if ((body.custom_name ?? '').length > 60) throw new RequestError('custom_name: at most 60 characters');
  if ((body.custom_dr ?? '').length > 120) throw new RequestError('custom_dr: at most 120 characters');
  return {
    target: body.target, genename, selected: chosen,
    fiveHa: bounded('five_ha', body.five_ha ?? 90, 1, MAX_ARM),
    threeHa: bounded('three_ha', body.three_ha ?? 55, 1, MAX_ARM),
    phospho: !!body.phospho,
    nPs: bounded('n_ps', body.n_ps ?? 5, 1, MAX_PS),
    ext: bounded('ext', body.ext ?? DEFAULT_EXT, 1, MAX_EXT),
    customPam: body.custom_pam || null,
    customName: body.custom_name || 'Other',
    customDr: body.custom_dr || null,
  };
}

function rowJson(d, r, rank) {
  const a = annotate(d, r);
  const segments = m2Segments(r.sequence, r.spacer.length, r.attribution.dr.length);
  return {
    rank, starred: r.penalty > 5, penalty: r.penalty, name: r.attribution.sugname,
    sequence: r.sequence, length: r.length, crrna: crrnaColumn(r), cpf: r.attribution.cpfname,
    pam: r.hit.pam, strand: csvStrand(r), window: r.hit.strand, slot: r.hit.slot,
    direct_repeat: r.attribution.dr, spacer: r.spacer, segments,
    annotation: { segments: a.segments, cut_pam_strand: a.cut_pam_strand, cut_other_strand: a.cut_other_strand, view: a.view },
  };
}

/** The JSON of a design (what POST /api/design returned). */
export function serialise(d) {
  const req = d.request, n = d.confined.length;
  const confined = d.confined.map((r, i) => rowJson(d, r, i + 1));
  // Seamless M2* rows come from the exporter (the single source of those sequences) and are zipped
  // back onto the confined rows by position so each carries its annotation. The 3'-arm is identical:
  // it is M2's arm in the standard method and M3's arm in the seamless method.
  const records = exporter.seamlessRecords(d);
  const m2star = records.filter((r) => r[0].startsWith('M2*'));
  if (m2star.length !== confined.length) throw new Error('seamless M2* rows must parallel the confined rows');
  const ps = req.phospho ? req.nPs : 0;
  const seamlessM2 = confined.map((row, i) => ({
    ...row, name: m2star[i][0], sequence: m2star[i][1], length: parseInt(m2star[i][2], 10),
    segments: m2starSegments(m2star[i][1], row.spacer.length, row.direct_repeat.length, ps),
  }));
  // M1, M3 and M4 of the seamless set, each with its coloured parts
  const fixedSegments = (name, seq) => (name.startsWith('M1_') ? m1Segments(seq) : name.startsWith('M3_') ? m3Segments(seq) : m4Segments(seq));
  const seamlessFixed = records.filter((r) => r[0] && !r[0].startsWith('M2*'))
    .map((r) => ({ name: r[0], sequence: r[1], length: parseInt(r[2], 10), segments: fixedSegments(r[0], r[1]) }));
  return {
    genename: req.genename,
    m1: { name: `M1_${req.genename}`, sequence: d.m1, length: d.m1.length - ps, segments: m1Segments(d.m1) },
    confined,
    extended: d.extended.map((r, i) => rowJson(d, r, i + 1 + n)),
    skipped: d.skipped.map((s) => ({ strand: s.hit.strand, pam: s.hit.pam, slot: s.hit.slot, available: s.available })),
    seamless: records, seamless_m2: seamlessM2, seamless_fixed: seamlessFixed, warnings: d.warnings, target: req.target,
  };
}

export function runDesign(body, data) {
  return design(toRequest(body, data), data);
}

export const designJson = (body, data) => serialise(runDesign(body, data));

const MEDIA = {
  csv: 'text/csv; charset=utf-8',
  xlsx: 'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet',
};

/** A download: { bytes|text, filename, mediaType }. body.method is "fueller"|"seamless". */
export async function exportFile(body, fmt, data) {
  if (fmt !== 'csv' && fmt !== 'xlsx') throw new RequestError('format must be csv or xlsx');
  const d = runDesign(body, data);
  const seamless = body.method === 'seamless';
  const extended = !!body.extended;
  const filename = `${body.genename ?? 'GENE'}_${seamless ? 'seamless' : 'oligos'}.${fmt}`;
  if (fmt === 'csv') {
    const recs = seamless ? exporter.seamlessRecords(d) : exporter.standardRecords(d, { extended });
    return { text: exporter.toCsv(recs), filename, mediaType: MEDIA.csv };
  }
  const sheets = seamless ? exporter.seamlessSheets(d) : exporter.standardSheets(d, { extended });
  return { bytes: await toXlsx(sheets), filename, mediaType: MEDIA.xlsx };
}

/** Table records (header-less) for a method, for tests and scripting. */
export function records(body, data) {
  const d = runDesign(body, data);
  return body.method === 'seamless' ? exporter.seamlessRecords(d) : exporter.standardRecords(d, { extended: !!body.extended });
}
