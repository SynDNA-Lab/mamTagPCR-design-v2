"""Oligo assembly: M1, M2 and the seamless M2*/M3/M4.

Pure string functions, no markup. The legacy app built each oligo twice -- once with
HTML spans for the page and once as plaintext for the CSV -- and the two copies drifted
(SPEC-legacy.md, defect 1). Here there is one construction; the page colours it by
segments from ``annotate.py``.

Coordinates in comments are legacy R: 1-based inclusive on the 403-nt target.
"""

from __future__ import annotations

from .pam import DC, DE, RC, Hit
from .sequence import reverse_complement

POLIII_TERMINATOR_TAIL = "AAAAAA"
CASSETTE_SIDE = "GCTAGCTGCATCGGTACC"  # 3' end of the M2 oligo
M1_PRIMER = "TCAGGTGGAGGAGGTAGTG"  # forward primer-binding part of M1

# Seamless method (Lou et al.): app.R:24-26
M2PLUS_SIDE = "ATGTGGCGGACCGCCCACTCAGACTTTATTTCAGCTAATTAA"
M3_SIDE = "TCAGAAGAACTCGTCAAGAAGG"
M4_SIDE = "TAAGATACATTGATGAGTTTGGACAAACC"


def insert_ps(seq: str, n: int) -> str:
    """Phosphorothioate bonds at the 5' end: a ``*`` after each of the first *n* bases.

    ``A*T*G*C*G`` for n=4 -> ``A*T*G*C*GGG...`` (``insert_PS_5pr``, appfunctions.R:98;
    and the inline loops used 9+ times in app.R).
    """
    if n <= 0:
        return seq
    head, tail = seq[:n], seq[n:]
    return "".join(b + "*" for b in head) + tail


def strip_ps(seq: str) -> str:
    return seq.replace("*", "")


def m1(target: str, five_ha: int, n_ps: int = 0) -> str:
    """Forward oligo: the 5'-homology arm up to the last base before the STOP codon,
    then the tag-binding primer (app.R:880-905). ``target[(200-five+1):200]`` (R)."""
    arm = target[200 - five_ha : 200]
    return insert_ps(arm, n_ps) + M1_PRIMER


def three_arm_start(h: Hit, ext: int, spacer_len: int) -> int:
    """First base (1-based) of the 3'-homology arm for the *CSV/plaintext* path.

    Confined hits (direct / reverse): the base right after the STOP codon (204).
    Extended hits: the arm starts right after the protospacer, which deletes the
    crRNA binding site (JCB 2020, extended search space).

    ``direct*`` returns the *corrected* offset (+200, i.e. immediately after the
    protospacer), which agrees with the legacy HTML path, the legacy phosphorothioate
    CSV path and the ``reverse*`` geometry. The legacy non-phosphorothioate CSV path
    used +203 (SPEC-legacy.md, defect 1); ``design.py`` reproduces that on request via
    ``legacy_quirks`` by passing an explicit ``arm_start``.
    """
    if h.window in (DC, RC):
        return 200 + 4
    if h.window == DE:
        return h.start + h.width + 200 + spacer_len  # corrected: +200 (see defect 1)
    return 203 + ext - h.start - h.width + 2  # reverse*


def m2(
    target: str,
    h: Hit,
    ext: int,
    three_ha: int,
    crrna: str,
    dr: str,
    n_ps: int = 0,
    *,
    arm_start: int | None = None,
) -> str:
    """Reverse oligo: rc(3'-homology arm) + AAAAAA + crRNA + direct repeat + 3' side."""
    a = arm_start if arm_start is not None else three_arm_start(h, ext, len(crrna))
    arm = target[a - 1 : a - 1 + three_ha]
    return (
        insert_ps(reverse_complement(arm), n_ps)
        + POLIII_TERMINATOR_TAIL + crrna + dr + CASSETTE_SIDE
    )


def m2_length(three_ha: int, crrna: str, dr: str) -> int:
    """Plaintext length shown in the table: the arm + fixed parts (stars excluded)."""
    return three_ha + len(POLIII_TERMINATOR_TAIL) + len(crrna) + len(dr) + len(CASSETTE_SIDE)


# ---------------------------------------------------------------------------
# Seamless method: derived from the M2 rows (mod_outtable_seamless, app.R:4811)
# ---------------------------------------------------------------------------


def seamless_m2star(m2_seq: str, three_ha: int, n_ps: int) -> str:
    """M2*: the M2 homology arm is replaced by the fixed ``M2PLUS_SIDE``."""
    ha_len = three_ha + n_ps  # stars are part of the string
    return insert_ps(M2PLUS_SIDE, n_ps) + m2_seq[ha_len:]


def seamless_m3(m2_seq: str, three_ha: int, n_ps: int) -> str:
    """M3: the M2 homology arm + a fixed side. Identical for every crRNA, so the legacy
    code derives it from the first M2 row."""
    ha_len = three_ha + n_ps
    return m2_seq[:ha_len] + M3_SIDE


def seamless_m4(n_ps: int) -> str:
    return insert_ps(M4_SIDE, n_ps)
