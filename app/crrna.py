"""Spacer extraction and the ranking heuristic (app.R:1421-1468).

``spacer`` returns what the legacy code stores in ``crRNAs[i]``: for the direct
strands the **reverse complement** of the 20 nt following the PAM, for the reverse
strands the raw slice. That is the form that goes into the reverse oligo M2 as-is.
"""

from __future__ import annotations

from .pam import CONFINED, DC, DE, RC, Hit
from .sequence import iupac_fits, reverse_complement

SPACER_LEN = 20
UNCONVENTIONAL = ("MCCC", "RATR")  # unconventional PAMs, +3 rank (app.R:1455-1463)


def _start(h: Hit, ext: int) -> int:
    """``crRNAstart`` (1-based) per strand, app.R:1422-1441."""
    L = h.width
    if h.window == DC:
        return h.start + L + 200 - CONFINED
    if h.window == RC:
        return h.start - L + 2 * (CONFINED + 3 - h.start) + 200 - CONFINED - 2
    if h.window == DE:
        return h.start + L + 200
    return ext - h.start - L + 1 + 203  # reverse*


def spacer(target: str, h: Hit, ext: int) -> str:
    cs = _start(h, ext)
    if h.window in (DC, DE):  # direct, direct*: revcomp of target[cs : cs+19]
        return reverse_complement(target[cs - 1 : cs + 19])
    return target[cs - 20 : cs]  # reverse, reverse*: target[cs-19 : cs]


def rank(h: Hit, crrna: str) -> int:
    """Lower is better; > 5 means "not suggested" (starred in the table).

    QUIRK reproduced from the legacy code (app.R:1452): ``dr[i]`` is still the
    placeholder string "dr" when the AAAA check runs, so only the spacer is ever
    inspected, never the spacer/direct-repeat junction.
    """
    r = 0
    if "AAAA" in crrna + "dr":
        r = 6  # potential PolIII terminator (assignment, not increment)
    if any(iupac_fits(h.pam, m) for m in UNCONVENTIONAL):
        r += 3
    if h.strand == "reverse":
        r += 1  # cleavage site is always before the STOP codon in this case
    return r
