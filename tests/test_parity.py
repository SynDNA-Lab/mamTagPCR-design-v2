"""Output comparison against the legacy Shiny app (the oracle).

Fixtures in tests/fixtures/golden/ are captured by ``make capture`` from the running
legacy app, one fresh R process per case, and are never regenerated to match the new
code: they are the record of what the published tool produced. Legacy defects are fixed,
not reproduced, so the gate is ``tests/divergences.py``: every difference from the
oracle must be explained by a registered divergence (BUGFIX-LOG.md), and nothing else
may differ. The oligo sequences are the product -- a wrong base costs a real order.
"""

from __future__ import annotations

import csv
import io
import json
from collections import Counter
from pathlib import Path

import pytest

from app import export
from app.design import Request, design
from app.variants import load
from tests.divergences import Ctx, compare, compare_in_order

GOLDEN = Path(__file__).parent / "fixtures" / "golden"
TARGETS = json.loads((GOLDEN / "targets.json").read_text()) if (GOLDEN / "targets.json").exists() else {}
VARIANT_SETS = {
    "all": list(load().defaults),
    "lbtttv": ["LbCpf1_TTTV"],
    "enas": ["enAsCas12a"],
    "lbtttv_enas": ["LbCpf1_TTTV", "enAsCas12a"],
}
ORDER_NEUTRAL = {"D1", "D16"}  # divergences that cannot change row order


def _all_cases():
    for d in sorted(GOLDEN.glob("*/case.json")):
        meta = json.loads(d.read_text())
        if not meta.get("no_table"):  # the oracle produced nothing (legacy failure)
            yield pytest.param(d.parent, meta["case"], id=d.parent.name)


def _request(c: dict) -> Request:
    return Request(
        target=TARGETS[c["target"]], genename=c["target"].upper(),
        selected=frozenset(VARIANT_SETS[c["variants"]] + (["Other"] if c.get("custom_pam") else [])),
        five_ha=c["fiveha"], three_ha=c["threeha"], phospho=c["phospho"],
        ext=c["extended"] or 50,
        custom_pam=c.get("custom_pam"), custom_name=c.get("custom_name") or "",
        custom_dr=c.get("custom_dr"),
    )


def _ctx(c: dict) -> Ctx:
    return Ctx(three_ha=c["threeha"], n_ps=5 if c["phospho"] else 0, custom_dr=c.get("custom_dr"))


def _csv_rows(text: str) -> list[list[str]]:
    return list(csv.reader(io.StringIO(text)))[1:]


def _xlsx_cells(source) -> dict[str, list[tuple]]:
    from openpyxl import load_workbook
    wb = load_workbook(source)
    return {ws.title: [tuple(r) for r in ws.iter_rows(values_only=True)][1:] for ws in wb.worksheets}


def _records(d, method: str, extended: bool):
    if method == "fueller":
        return export.standard_records(d, extended=extended)
    return export.seamless_records(d)


def check_csv(path: Path, case: dict, method: str) -> Counter:
    ext = bool(case["extended"])
    old = _csv_rows((path / f"{method}.csv").read_text())
    new = _records(design(_request(case)), method, ext)
    label = f"{path.name} {method}.csv"
    claims = compare(old, new, _ctx(case), label=label)
    if set(claims) <= ORDER_NEUTRAL:
        compare_in_order(old, new, _ctx(case), label=label)
    return claims


@pytest.mark.parametrize("path,case", list(_all_cases()))
@pytest.mark.parametrize("method", ["fueller", "seamless"])
def test_csv_differs_only_by_registered_divergences(path, case, method):
    if method == "seamless" and case["extended"]:
        pytest.skip("the seamless export has no extended layout")
    check_csv(path, case, method)


@pytest.mark.parametrize("path,case", list(_all_cases()))
@pytest.mark.parametrize("method", ["fueller", "seamless"])
def test_xlsx_differs_only_by_registered_divergences(path, case, method):
    if method == "seamless" and case["extended"]:
        pytest.skip("the seamless export has no extended layout")
    d = design(_request(case))
    ext = bool(case["extended"])
    sheets = export.standard_sheets(d, extended=ext) if method == "fueller" else export.seamless_sheets(d)
    new = _xlsx_cells(io.BytesIO(export.to_xlsx(sheets)))
    old = _xlsx_cells(path / f"{method}.xlsx")
    assert list(new) == list(old), "sheet names/order must match the oracle"
    for sheet in old:
        compare(old[sheet], new[sheet], _ctx(case), label=f"{path.name} {method}.xlsx [{sheet}]")


# Rows each divergence explains over the whole golden matrix, in the standard CSV.
# A change here means a fix changed behaviour -- update BUGFIX-LOG.md with it.
# D8 is absent: no golden case ticks impLbCas12a + enAsCas12a (unit-tested instead).
EXPECTED_TOTALS = {"D1": 57, "D7": 22, "D11": 4, "D16": 2, "D17": 25}


def totals() -> Counter:
    t: Counter = Counter()
    for p in _all_cases():
        path, case = p.values
        t += check_csv(path, case, "fueller")
    return t


def test_divergence_totals_are_pinned():
    assert dict(totals()) == EXPECTED_TOTALS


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
