"""Typed duplex annotation of one design row: where everything sits on the target.

The legacy app drew this figure by assembling ~1,350 lines of ``<span style=...>`` strings
with 25 hand-written boundary cases, and re-derived the oligo a second time for the CSV
(the two copies drifted). Here the geometry is plain data in **target coordinates**
(0-based, half-open, on the 403-nt window whose STOP codon is ``[200, 203)``); the frontend
colours the segments. No HTML in this module.

Geometry, per search window (derived from ``crrna._start``/``crrna.spacer``, and checked
against the oligo sequences by ``tests/test_annotate.py``):

* ``direct`` / ``direct*``: the PAM reads left to right on the top strand and the
  protospacer follows it.
* ``reverse`` / ``reverse*``: the PAM sits on the bottom strand, so on the top strand the
  protospacer comes first and the (reverse-complemented) PAM after it.
"""

from __future__ import annotations

from dataclasses import dataclass

from . import oligos
from .crrna import SPACER_LEN
from .design import Design, Row
from .pam import DC, DE, RC, RE

STOP = (200, 203)
#: Cas12a makes a staggered cut distal to the PAM: after nt 18 on the PAM-containing
#: (non-target) strand and after nt 23 on the complementary (target) strand.
CUT_PAM_STRAND = 18
CUT_OTHER_STRAND = 23


@dataclass(frozen=True)
class Segment:
    kind: str  # pam | spacer | stop | homology5 | homology3
    start: int  # 0-based, inclusive, target coordinates
    end: int  # exclusive
    strand: str = "+"  # strand the feature is read on: "+" top, "-" bottom (pam/spacer only)

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True)
class Annotation:
    segments: tuple[Segment, ...]
    cut_pam_strand: int  # boundary index between the two nt flanking the cut
    cut_other_strand: int
    view: tuple[int, int]  # target range worth drawing (covers every segment, 10 nt margin)

    def of(self, kind: str) -> Segment:
        return next(s for s in self.segments if s.kind == kind)


def _pam_and_spacer(row: Row, ext: int) -> tuple[Segment, Segment]:
    h = row.hit
    s, width = h.start, h.width
    if h.window == DC:
        a = 183 + s - 1
    elif h.window == DE:
        a = 200 + s - 1
    elif h.window == RC:
        a = 221 - s - width
    else:  # RE
        a = 204 + ext - s - width
    pam = Segment("pam", a, a + width, "+" if h.window in (DC, DE) else "-")
    if h.window in (DC, DE):
        sp = Segment("spacer", pam.end, pam.end + SPACER_LEN, "+")
    else:
        sp = Segment("spacer", pam.start - SPACER_LEN, pam.start, "-")
    return pam, sp


def annotate(d: Design, row: Row) -> Annotation:
    req = d.request
    pam, sp = _pam_and_spacer(row, req.ext)
    if row.hit.window in (DC, DE):
        cut_a, cut_b = sp.start + CUT_PAM_STRAND, sp.start + CUT_OTHER_STRAND
    else:
        cut_a, cut_b = sp.end - CUT_PAM_STRAND, sp.end - CUT_OTHER_STRAND
    a3 = oligos.three_arm_start(row.hit, req.ext, len(row.spacer)) - 1
    segs = (
        Segment("homology5", 200 - req.five_ha, 200),
        Segment("stop", *STOP),
        Segment("homology3", a3, a3 + req.three_ha),
        pam,
        sp,
    )
    lo = max(0, min(s.start for s in segs if s.kind != "homology5") - 10)
    hi = min(403, max(s.end for s in segs if s.kind != "homology5") + 10)
    return Annotation(segs, cut_a, cut_b, (min(lo, 200 - 10), max(hi, 203 + 10)))
