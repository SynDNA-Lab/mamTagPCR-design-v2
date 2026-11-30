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
