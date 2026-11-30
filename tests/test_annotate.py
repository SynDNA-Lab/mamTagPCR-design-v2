"""The duplex annotation must agree with the oligos it describes (target coordinates)."""

from __future__ import annotations

import pytest

from app import oligos
from app.annotate import annotate
from app.pam import DC, DE, RC, RE
from app.sequence import reverse_complement
from tests.test_divergences import _design, _rows
from tests.test_parity import TARGETS, VARIANT_SETS

CASES = [(t, v) for t in TARGETS for v in ("all", "lbtttv_enas")]


@pytest.mark.parametrize("target,variants", CASES)
def test_segments_reproduce_pam_spacer_and_arms(target, variants):
    d = _design(target, variants=variants)
    t = d.request.target
    seen = set()
    for row in _rows(d):
        ann = annotate(d, row)
        pam, sp = ann.of("pam"), ann.of("spacer")
        top = lambda s: t[s.start : s.end]
        assert 0 <= sp.start and sp.end <= 403 and sp.length == 20
        if row.hit.window in (DC, DE):
            assert top(pam) == row.hit.pam
            assert reverse_complement(top(sp)) == row.spacer
        else:
            assert reverse_complement(top(pam)) == row.hit.pam
            assert top(sp) == row.spacer
        assert top(ann.of("stop")) == t[200:203]
        h3 = ann.of("homology3")
        assert oligos.strip_ps(row.sequence)[: d.request.three_ha] == reverse_complement(top(h3))
        assert top(ann.of("homology5")) == d.m1.replace("*", "")[: d.request.five_ha]
        seen.add(row.hit.window)
    assert seen  # the case exercised something


def test_every_search_window_is_covered_by_the_matrix():
    seen = set()
    for t, v in CASES:
        d = _design(t, variants=v)
        seen |= {r.hit.window for r in _rows(d)}
    assert seen == {DC, RC, DE, RE}


def test_cleavage_is_measured_from_the_pam_proximal_edge():
    """Cuts fall 18 nt (PAM strand) and 23 nt (other strand) past the PAM, moving away from it."""
    d = _design("tomm70")
    for row in _rows(d):
        ann = annotate(d, row)
        pam = ann.of("pam")
        if row.hit.window in (DC, DE):  # protospacer runs rightwards from the PAM
            assert (ann.cut_pam_strand, ann.cut_other_strand) == (pam.end + 18, pam.end + 23)
        else:  # protospacer runs leftwards from the PAM
            assert (ann.cut_pam_strand, ann.cut_other_strand) == (pam.start - 18, pam.start - 23)


def test_view_covers_stop_and_all_drawn_segments():
    d = _design("tomm70")
    for row in _rows(d):
        a = annotate(d, row)
        lo, hi = a.view
        assert lo <= 200 and hi >= 203
        for s in a.segments:
            if s.kind != "homology5":
                assert lo <= s.start and s.end <= hi
