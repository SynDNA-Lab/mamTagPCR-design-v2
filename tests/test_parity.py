"""Output parity against the legacy Shiny app (the oracle).

Fixtures in tests/fixtures/golden/ are captured by ``make capture`` from the running
legacy app, one fresh R process per case. The CSVs are the gate: the oligo sequences
are the product, and a wrong base costs a real order.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from app import export
from app.design import Request, design
from app.variants import load

GOLDEN = Path(__file__).parent / "fixtures" / "golden"
TARGETS = json.loads((GOLDEN / "targets.json").read_text()) if (GOLDEN / "targets.json").exists() else {}
VARIANT_SETS = {
    "all": list(load().defaults),
    "lbtttv": ["LbCpf1_TTTV"],
    "enas": ["enAsCas12a"],
    "lbtttv_enas": ["LbCpf1_TTTV", "enAsCas12a"],
}


def _cases():
    for d in sorted(GOLDEN.glob("*/case.json")):
        meta = json.loads(d.read_text())
        if meta.get("no_table") or meta["case"]["extended"]:
            continue  # extended + legacy-failure cases have their own tests below
        yield pytest.param(d.parent, meta["case"], id=d.parent.name)


def _request(c: dict) -> Request:
    return Request(
        target=TARGETS[c["target"]], genename=c["target"].upper(),
        selected=frozenset(VARIANT_SETS[c["variants"]]),
        five_ha=c["fiveha"], three_ha=c["threeha"], phospho=c["phospho"],
        legacy_quirks=True,
    )


@pytest.mark.parametrize("path,case", list(_cases()))
@pytest.mark.parametrize("method", ["fueller", "seamless"])
def test_csv_matches_legacy(path, case, method):
    golden = (path / f"{method}.csv").read_text()
    d = design(_request(case))
    recs = export.standard_records(d) if method == "fueller" else export.seamless_records(d)
    assert export.to_csv(recs) == golden


def _ext_cases():
    for d in sorted(GOLDEN.glob("*/case.json")):
        meta = json.loads(d.read_text())
        if meta["case"]["extended"] and not meta.get("no_table"):
            yield pytest.param(d.parent, meta["case"], id=d.parent.name)


@pytest.mark.parametrize("path,case", list(_ext_cases()))
def test_extended_csv_matches_legacy(path, case):
    golden = (path / "fueller.csv").read_text()
    req = _request(case)
    req = Request(**{**req.__dict__, "ext": case["extended"]})
    d = design(req)
    assert export.to_csv(export.standard_records(d, extended=True)) == golden


def test_no_fixture_is_an_html_error_page():
    """Guard against a capture race that saved the app's home page as a download."""
    bad = [str(p) for p in GOLDEN.glob("*/*.csv")
           if p.read_bytes()[:15].lower().startswith((b"<!doctype html", b"<html"))]
    assert not bad, bad


def test_matrix_is_complete():
    """Every case in the capture matrix has a fixture (catches a half-finished capture)."""
    from reference.capture import build_matrix
    missing = [c.id for c in build_matrix() if not (GOLDEN / c.id / "case.json").exists()]
    assert not missing, missing


def _xlsx_cells(source) -> dict[str, list[tuple]]:
    """{sheet title: [row tuples]} with '' normalised to None."""
    from openpyxl import load_workbook
    wb = load_workbook(source)
    return {ws.title: [tuple(None if v == "" else v for v in r) for r in ws.iter_rows(values_only=True)]
            for ws in wb.worksheets}


@pytest.mark.parametrize("path,case", list(_cases()))
@pytest.mark.parametrize("method", ["fueller", "seamless"])
def test_xlsx_matches_legacy(path, case, method):
    import io
    d = design(_request(case))
    sheets = export.standard_sheets(d) if method == "fueller" else export.seamless_sheets(d)
    assert _xlsx_cells(io.BytesIO(export.to_xlsx(sheets))) == _xlsx_cells(path / f"{method}.xlsx")


@pytest.mark.parametrize("path,case", list(_ext_cases()))
def test_extended_xlsx_matches_legacy(path, case):
    import io
    req = _request(case)
    d = design(Request(**{**req.__dict__, "ext": case["extended"]}))
    sheets = export.standard_sheets(d, extended=True)
    assert _xlsx_cells(io.BytesIO(export.to_xlsx(sheets))) == _xlsx_cells(path / "fueller.xlsx")
