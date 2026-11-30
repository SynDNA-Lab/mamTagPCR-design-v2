"""CSV / XLSX writers. The legacy column set and ordering are preserved exactly."""

from __future__ import annotations

import csv
import io

from . import oligos
from .design import CSV_COLUMNS, Design, Row


def _rank_label(i: int, row: Row) -> str:
    return f"{i}*" if row.penalty > 5 else str(i)


def _m2_records(rows: tuple[Row, ...]) -> list[list[str]]:
    return [
        [r.attribution.sugname, r.sequence, f"{r.length} nt", _rank_label(i, r),
         r.crrna_column, r.attribution.cpfname, r.hit.pam, r.csv_strand]
        for i, r in enumerate(rows, 1)
    ]


def _m1_record(d: Design) -> list[str]:
    n = d.request.ps
    return [f"M1_{d.request.genename}", d.m1, f"{len(d.m1) - n} nt", "Forward oligo", "", "", "", ""]


def standard_records(d: Design) -> list[list[str]]:
    """Header-less rows of the standard (Fueller) export: M2 rows, blank, M1."""
    return _m2_records(d.confined) + [[""] * 8, _m1_record(d)]


def seamless_records(d: Design) -> list[list[str]]:
    """``mod_outtable_seamless`` (app.R:4811): M2*, M1, M3, M4."""
    req = d.request
    n, three = req.ps, req.three_ha
    m2rows = [r for r in _m2_records(d.confined)]
    out: list[list[str]] = []
    for rec in m2rows:
        seq = oligos.seamless_m2star(rec[1], three, n)
        name = rec[0].replace("M2", "M2*", 1)
        out.append([name, seq, f"{len(oligos.strip_ps(seq))} nt", rec[3], rec[4], rec[5], rec[6], rec[7]])
    out.append(_m1_record(d))
    if m2rows:
        m3 = oligos.seamless_m3(m2rows[0][1], three, n)
        out.append([f"M3_{req.genename}", m3, f"{len(oligos.strip_ps(m3))} nt", "Reverse oligo", "", "", "", ""])
    out.append(["M4", oligos.seamless_m4(n), "29 nt", "Forward oligo", "", "", "", ""])
    return out


def to_csv(records: list[list[str]]) -> str:
    """Byte-compatible with R's ``write.csv(row.names = FALSE)``: every field quoted."""
    buf = io.StringIO()
    w = csv.writer(buf, quoting=csv.QUOTE_ALL, lineterminator="\n")
    w.writerow(CSV_COLUMNS)
    w.writerows(records)
    return buf.getvalue()
