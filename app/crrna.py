"""Spacer extraction and the ranking heuristic (app.R:1421-1468).

``spacer`` returns what the legacy code stores in ``crRNAs[i]``: for the direct
strands the **reverse complement** of the 20 nt following the PAM, for the reverse
strands the raw slice. That is the form that goes into the reverse oligo M2 as-is.
"""

from __future__ import annotations

from .pam import CONFINED, DC, DE, RC, RE, Hit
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


def stop_gap(h: Hit, spacer_len: int, ext: int) -> int:
    """Nucleotides between the crRNA's far end and the STOP codon for a ``reverse*`` hit.

    ``(ext - start) - (len(PAM) + len(spacer))``; the legacy sub-cases at app.R:3058-3557
    are exactly this value taking 2, 1, 0, -1 ... -7 and below.
    """
    return (ext - h.start) - (h.width + spacer_len)


def rank(h: Hit, crrna: str, dr: str, ext: int) -> int:
    """Lower is better; > 5 means "not suggested" (starred in the table).

    Three rules are visible in the ranking section (app.R:1452-1466); a fourth lives in
    the legacy *HTML-rendering* code (app.R:3111-3557, ten near-identical branches that
    each do ``oligorank[i] <- oligorank[i] + 1``) and is made explicit here:
    a ``reverse*`` hit whose crRNA ends within 1 nt of the STOP codon, or overlaps it,
    is penalised by 1 (the cleavage site is then too close to the insertion site).

    ``crrna`` and ``dr`` are in oligo orientation (``AAAAAA + crrna + dr + ...``). An
    ``AAAA`` anywhere in ``crrna + dr`` -- including across the spacer/direct-repeat
    junction -- is a premature Pol III terminator (D17). The leading ``AAAAAA`` is the
    intended terminator and is not part of the checked string.
    """
    r = 0
    if "AAAA" in crrna + dr:
        r = 6  # potential PolIII terminator (assignment, not increment)
    if any(iupac_fits(h.pam, m) for m in UNCONVENTIONAL):
        r += 3
    if h.strand == "reverse":
        r += 1  # cleavage site is always before the STOP codon in this case
    if h.window == RE and stop_gap(h, len(crrna), ext) <= 1:
        r += 1  # crRNA end at / overlapping the STOP codon (rule found in legacy display code)
    return r
