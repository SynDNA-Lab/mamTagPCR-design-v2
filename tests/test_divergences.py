"""Deliberate, documented differences from the legacy app (CHANGELOG-divergences.md).

Each test states the legacy behaviour (pinned elsewhere by ``legacy_quirks=True``) and
verifies the corrected behaviour differs in exactly the intended way and nowhere else.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from app import export
from app.design import Request, design
from app.pam import DE
from tests.test_parity import GOLDEN, TARGETS, VARIANT_SETS


def _req(target: str, *, phospho: bool, quirks: bool, ext: int = 50, variants="all") -> Request:
    return Request(
        target=TARGETS[target], genename=target.upper(),
        selected=frozenset(VARIANT_SETS[variants]), phospho=phospho,
        ext=ext, legacy_quirks=quirks,
    )


def _golden_rows(case_id: str) -> list[list[str]]:
    return [r for r in csv.reader(open(GOLDEN / case_id / "fueller.csv"))][1:]


@pytest.mark.parametrize("target", ["tomm70", "extonly"])
def test_direct_star_arm_offset_is_consistent(target):
    """Defect 1: legacy ``direct*`` M2 used +203 without phosphorothioates but +200 with.

    Corrected: +200 always. Verified two ways against the oracle's own output:
    (a) corrected no-PS == legacy PS with the stars removed (PS only inserts stars);
    (b) the corrected output differs from legacy no-PS only in ``direct*`` M2 sequences.
    """
    nops = f"{target}__all__3ha55_5ha90__nops__ext50"
    ps = f"{target}__all__3ha55_5ha90__ps__ext50"
    if not (GOLDEN / nops / "case.json").exists() or not (GOLDEN / ps / "case.json").exists():
        pytest.skip("fixtures not captured")

    fixed = design(_req(target, phospho=False, quirks=False))
    recs = export.standard_records(fixed, extended=True)
    legacy_nops, legacy_ps = _golden_rows(nops), _golden_rows(ps)
    assert len(recs) == len(legacy_nops) == len(legacy_ps)

    rows = list(fixed.confined) + list(fixed.extended)
    differing = 0
    for i, row in enumerate(rows):
        new_seq, old_nops, old_ps = recs[i][1], legacy_nops[i][1], legacy_ps[i][1]
        assert new_seq == old_ps.replace("*", ""), f"row {i}: not consistent with the PS output"
        if new_seq != old_nops:
            differing += 1
            assert row.hit.window == DE, "only direct* M2 sequences may change"
    assert differing > 0, "fixture does not exercise a direct* row"


def test_extended_m1_length_excludes_phosphorothioate_stars():
    """Defect 16: legacy extended CSV and XLSX counted the 5 '*' in M1 (114 nt for 109 nt)."""
    d = design(_req("tomm70", phospho=True, quirks=False))
    assert export.standard_records(d, extended=True)[-1][2] == f"{len(d.m1) - 5} nt" == "109 nt"
    xlsx_len = export.standard_sheets(d, extended=True)[-1][2][0][2]
    assert xlsx_len == "109 nt"

    legacy = design(_req("tomm70", phospho=True, quirks=True))
    assert export.standard_records(legacy, extended=True)[-1][2] == "114 nt"
    assert export.standard_sheets(legacy, extended=True)[-1][2][0][2] == "114 nt"


def test_enas_only_no_longer_fails():
    """Defect 14: ``enAsCas12a`` alone crashed the legacy app ('object tycv not found')."""
    meta = json.loads((GOLDEN / "tomm70__enas__3ha55_5ha90__nops" / "case.json").read_text())
    assert meta.get("no_table") is True  # the oracle produced nothing
    d = design(_req("tomm70", phospho=False, quirks=False, variants="enas"))
    assert len(d.confined) > 0
    assert all("enAsCas12a" in r.attribution.cpfname for r in d.confined)
