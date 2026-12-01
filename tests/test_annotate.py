"""The duplex annotation must agree with the oligos it describes (target coordinates)."""

from __future__ import annotations

import pytest

from tests.jscore import core
from tests.test_divergences import _body
from tests.test_parity import TARGETS

CASES = [(t, v) for t in TARGETS for v in ("all", "lbtttv_enas")]
COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(COMP)[::-1]


def _rows(d):
    return d["confined"] + d["extended"]


@pytest.mark.parametrize("target,variants", CASES)
def test_segments_reproduce_pam_spacer_and_arms(target, variants):
    body = _body(target, variants=variants)
    d = core().design(body)
    t = d["target"]
    windows = set()
    for row in _rows(d):
        seg = {s["kind"]: s for s in row["annotation"]["segments"]}
        pam, sp = seg["pam"], seg["spacer"]
        top = lambda s: t[s["start"]:s["end"]]
        assert 0 <= sp["start"] and sp["end"] <= 403 and sp["end"] - sp["start"] == 20
        if row["window"] in ("direct", "direct*"):
            assert top(pam) == row["pam"]
            assert rc(top(sp)) == row["spacer"]
        else:
            assert rc(top(pam)) == row["pam"]
            assert top(sp) == row["spacer"]
        assert top(seg["stop"]) == t[200:203]
        assert row["sequence"].replace("*", "")[:55] == rc(top(seg["homology3"]))
        assert top(seg["homology5"]) == d["m1"]["sequence"].replace("*", "")[:90]
        windows.add(row["window"])
    assert windows  # the case exercised something


def test_every_search_window_is_covered_by_the_matrix():
    seen = set()
    for t, v in CASES:
        seen |= {r["window"] for r in _rows(core().design(_body(t, variants=v)))}
    assert seen == {"direct", "reverse", "direct*", "reverse*"}


def test_cleavage_is_measured_from_the_pam_proximal_edge():
    """Cuts fall 18 nt (PAM strand) and 23 nt (other strand) past the PAM, moving away from it."""
    for row in _rows(core().design(_body("tomm70"))):
        a = row["annotation"]
        pam = next(s for s in a["segments"] if s["kind"] == "pam")
        if row["window"] in ("direct", "direct*"):  # protospacer runs rightwards from the PAM
            assert (a["cut_pam_strand"], a["cut_other_strand"]) == (pam["end"] + 18, pam["end"] + 23)
        else:  # protospacer runs leftwards from the PAM
            assert (a["cut_pam_strand"], a["cut_other_strand"]) == (pam["start"] - 18, pam["start"] - 23)


def test_view_covers_both_homology_arms_and_the_legacy_window():
    """The 5' arm used to be excluded, so the 90-nt arm was never in view."""
    d = core().design(_body("tomm70", ext=50))
    for row in _rows(d):
        a = row["annotation"]
        lo, hi = a["view"]
        assert lo <= 173 and hi >= 230  # the legacy 57-nt window: 27 nt either side of the stop codon
        for s in a["segments"]:  # every segment, homology5 included
            assert lo <= s["start"] and s["end"] <= hi, (row["name"], s)
        assert lo <= 200 - 90 - 0  # the full 5' arm
    for row in d["extended"]:
        assert row["annotation"]["view"][1] >= 203 + 50  # reaches the end of the extension (clamped to 403)
