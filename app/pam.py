"""PAM search over the four windows around the STOP codon.

Port of ``lookforpam`` (appfunctions.R:26), ``mergepamlists`` (appfunctions.R:63) and
the hit-table loops (app.R:1322-1402). Coordinates in comments are the legacy R ones:
**1-based, inclusive**, on the 403-nt target whose STOP codon is at 201-203.
"""

from __future__ import annotations

from dataclasses import dataclass

from . import variants as V
from .sequence import find_all, reverse_complement, validate_pattern

TARGET_LEN = 403
STOP_START = 201  # 1-based
#: Confined search space: 17 nt either side of the STOP codon (JCB 2020 Fig. 7a).
CONFINED = 17
#: Legacy default for the extended size (app.R:1108); the extended windows are always
#: computed with it and only shown once the user applies an extension.
DEFAULT_EXT = 50

# Window indices, in the order the legacy code merges them.
DC, RC, DE, RE = 0, 1, 2, 3
STRAND = {DC: "direct", RC: "reverse", DE: "direct*", RE: "reverse*"}


@dataclass(frozen=True)
class Hit:
    window: int  # DC / RC / DE / RE
    strand: str  # direct | reverse | direct* | reverse*
    slot: str  # plasmid label, e.g. "As_TTTV" (legacy `cpf`)
    start: int  # 1-based offset inside the window
    width: int
    pam: str  # as it reads on the strand searched
    distance: int
    sort: int


def windows(target: str, ext: int) -> list[str | None]:
    """The four search windows (``lookforpam``, appfunctions.R:33-45)."""
    t = target
    dc = t[183:203]  # target[184:203]
    rc = reverse_complement(t[200:220])  # revcomp(target[201:220])
    de = t[200 : 203 + ext]  # target[201:(203+ext)]
    # revcomp(target[(200+17+1):(203+ext)]) -- only when the extension exceeds 17 nt
    re_ = reverse_complement(t[217 : 203 + ext]) if ext > CONFINED else None
    return [dc, rc, de, re_]


def _distance_sort(window: int, start: int, ext: int) -> tuple[int, int]:
    """``distance`` and ``sort`` columns exactly as app.R:1344-1402."""
    if window == DC:
        return 200 - 17 + start + 22 - 203 - 1, start
    if window == RC:
        return abs(203 + 17 - start + 1 - 22 - 200), start
    if window == DE:
        return start + 22 - 1, ext - start
    return abs(ext - start + 1 - 22), start


def search(
    target: str,
    selected: set[str] | frozenset[str],
    *,
    ext: int = DEFAULT_EXT,
    custom_pam: str | None = None,
) -> list[Hit]:
    """All PAM hits, in the legacy row order.

    Order: window-major (direct, reverse, direct*, reverse*), then slot-major in the
    cascade order of ``data/cas12a_variants.json``, then ascending ``start``.
    """
    if len(target) != TARGET_LEN or target[STOP_START - 1 : STOP_START + 2] != target[200:203]:
        raise ValueError(f"target must be {TARGET_LEN} nt")
    selected = set(selected)
    if custom_pam is not None:
        custom_pam = validate_pattern(custom_pam)
    table = V.load()
    wins = windows(target, ext)

    hits: list[Hit] = []
    for w, win in enumerate(wins):
        if win is None:
            continue
        for slot in table.slots:
            motif = V.slot_motif(slot, selected, custom_pam)
            if motif is None:
                continue
            for off in find_all(motif, win):
                start = off + 1
                dist, srt = _distance_sort(w, start, ext)
                hits.append(
                    Hit(w, STRAND[w], slot.label, start, len(motif),
                        win[off : off + len(motif)], dist, srt)
                )
    return hits


def n_confined(hits: list[Hit]) -> int:
    """Rows belonging to the 17-nt search space (first ``len(dc)+len(rc)`` rows)."""
    return sum(1 for h in hits if h.window in (DC, RC))
