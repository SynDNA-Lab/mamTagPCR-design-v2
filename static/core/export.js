// CSV / XLSX records (port of app/export.py). The legacy column set and ordering are preserved
// exactly; to_csv is byte-compatible with R's write.csv(row.names = FALSE): every field quoted.
import { CSV_COLUMNS, crrnaColumn, csvStrand, ps } from './design.js';
import * as oligos from './oligos.js';

const rankLabel = (i, row) => (row.penalty > 5 ? `${i}*` : String(i));

/** Table rows; `offset` continues the Rank numbering (extended rows follow the confined ones). */
function m2Records(rows, offset = 0) {
  return rows.map((r, k) => [
    r.attribution.sugname, r.sequence, `${r.length} nt`, rankLabel(k + 1 + offset, r),
    crrnaColumn(r), r.attribution.cpfname, r.hit.pam, csvStrand(r),
  ]);
}

function m1Record(d) {
  // '*' phosphorothioates are not nucleotides (D16)
  return [`M1_${d.request.genename}`, d.m1, `${d.m1.length - ps(d.request)} nt`, 'Forward oligo', '', '', '', ''];
}

/** Header-less rows of the standard (Fueller) export: confined rows, then the extended rows when
 *  applied, then a blank row and M1. */
export function standardRecords(d, { extended = false } = {}) {
  let recs = m2Records(d.confined);
  if (extended && d.extended.length) recs = recs.concat(m2Records(d.extended, d.confined.length));
  return [...recs, Array(8).fill(''), m1Record(d)];
}

/** mod_outtable_seamless (app.R:4811): M2*, M1, M3, M4. */
export function seamlessRecords(d) {
  const { genename, threeHa } = d.request, n = ps(d.request);
  const m2rows = m2Records(d.confined);
  const out = m2rows.map((rec) => {
    const seq = oligos.seamlessM2star(rec[1], threeHa, n);
    return [rec[0].replace('M2', 'M2*'), seq, `${oligos.stripPs(seq).length} nt`, rec[3], rec[4], rec[5], rec[6], rec[7]];
  });
  out.push(m1Record(d));
  if (m2rows.length) {
    const m3 = oligos.seamlessM3(m2rows[0][1], threeHa, n);
    out.push([`M3_${genename}`, m3, `${oligos.stripPs(m3).length} nt`, 'Reverse oligo', '', '', '', '']);
  }
  out.push(['M4', oligos.seamlessM4(n), '29 nt', 'Forward oligo', '', '', '', '']);
  return out;
}

const quote = (v) => '"' + String(v).replaceAll('"', '""') + '"';
export function toCsv(records) {
  return [CSV_COLUMNS, ...records].map((r) => r.map(quote).join(',')).join('\n') + '\n';
}

export const FORWARD_SHEET_COLUMNS = ['Forward oligo - Suggested name', 'Sequence', 'Length'];
/** writexl writes NA as an empty cell; an empty string would be a text cell. */
const blank = (rec) => rec.map((v) => (v === '' ? null : v));

export function standardSheets(d, { extended = false } = {}) {
  const n = ps(d.request), sheets = [];
  if (d.confined.length || !(extended && d.extended.length)) { // no empty 17-nt sheet when only extended hits exist
    sheets.push({ title: '17 nt search space', header: CSV_COLUMNS, rows: m2Records(d.confined).map(blank) });
  }
  if (extended && d.extended.length) {
    sheets.push({ title: 'Extended search space', header: CSV_COLUMNS, rows: m2Records(d.extended, d.confined.length).map(blank) });
  }
  sheets.push({
    title: 'Forward oligo', header: FORWARD_SHEET_COLUMNS,
    rows: [[`M1_${d.request.genename}`, d.m1, `${d.m1.length - n} nt`]],
  });
  return sheets;
}

/** Seamless workbook: M2* + M3 on the first sheet, M1 + M4 on the second (split by oligo type, D20). */
export function seamlessSheets(d) {
  const recs = seamlessRecords(d);
  const reverse = recs.filter((r) => r[0].startsWith('M2*_') || r[0].startsWith('M3_'));
  const forward = recs.filter((r) => r[0].startsWith('M1_') || r[0] === 'M4');
  return [
    { title: '17 nt search space', header: CSV_COLUMNS, rows: reverse.map(blank) },
    { title: 'Forward oligos', header: CSV_COLUMNS, rows: forward.map(blank) },
  ];
}
