"""DNA sequence primitives.

Replaces the only part of Biostrings the legacy app genuinely needed: IUPAC-aware
pattern matching, reverse complement, and (for the bundled flank tables) a 2-bit
codec. Everything here is pure, side-effect free and works on plain ``str``.

Sequences are upper-case ACGT strings. Patterns may use the full IUPAC ambiguity
alphabet; the *target* may not, which matches ``Biostrings::matchPattern(...,
fixed = FALSE)`` as the legacy app called it (ambiguity codes are interpreted in
the pattern only).
"""

from __future__ import annotations

import re
from typing import Iterator

#: IUPAC ambiguity code -> the set of unambiguous bases it stands for.
IUPAC: dict[str, str] = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}

_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)


class SequenceError(ValueError):
    """Raised for malformed sequence or pattern input."""


def clean_sequence(seq: str) -> str:
    """Upper-case and strip all whitespace.

    Mirrors ``toupper(gsub("\\\\s", "", input$inp_target))`` at app.R:647, which is
    how every target sequence entered the legacy pipeline.
    """
    return re.sub(r"\s", "", seq).upper()


def validate_target(seq: str) -> str:
    """Clean *seq* and reject anything that is not unambiguous DNA."""
    seq = clean_sequence(seq)
    bad = set(seq) - set("ACGT")
    if bad:
        raise SequenceError(
            "Target sequence contains non-ACGT character(s): "
            + ", ".join(sorted(bad))
        )
    return seq


def validate_pattern(pattern: str) -> str:
    """Clean *pattern* and reject anything outside the IUPAC alphabet."""
    pattern = clean_sequence(pattern)
    if not pattern:
        raise SequenceError("Empty PAM pattern.")
    bad = set(pattern) - set(IUPAC)
    if bad:
        raise SequenceError(
            "PAM pattern contains non-IUPAC character(s): " + ", ".join(sorted(bad))
        )
    return pattern


def reverse_complement(seq: str) -> str:
    """Reverse complement, IUPAC-aware."""
    return seq.translate(_COMPLEMENT)[::-1]


def complement(seq: str) -> str:
    """Complement without reversing (the legacy app draws the bottom strand this way)."""
    return seq.translate(_COMPLEMENT)


def to_rna(seq: str) -> str:
    """T -> U, for displaying crRNA sequences."""
    return seq.replace("T", "U").replace("t", "u")


def pattern_to_regex(pattern: str) -> re.Pattern[str]:
    """Compile an IUPAC *pattern* into a regex over unambiguous ACGT targets."""
    parts = []
    for ch in validate_pattern(pattern):
        bases = IUPAC[ch]
        parts.append(bases if len(bases) == 1 else f"[{bases}]")
    return re.compile("".join(parts))


def find_all(pattern: str, target: str) -> list[int]:
    """Every start offset (0-based) where *pattern* matches *target*.

    Overlapping matches are reported, as ``Biostrings::matchPattern`` does.
    """
    rx = pattern_to_regex(pattern)
    return [m.start() for m in _overlapping(rx, target)]


def count_matches(pattern: str, target: str) -> int:
    """Number of (overlapping) matches -- the ``countPattern`` equivalent."""
    return len(find_all(pattern, target))


def _overlapping(rx: re.Pattern[str], target: str) -> Iterator[re.Match[str]]:
    pos = 0
    while pos <= len(target):
        m = rx.search(target, pos)
        if m is None:
            return
        yield m
        pos = m.start() + 1


def iupac_fits(hit: str, motif: str) -> bool:
    """Legacy ``countPattern(DNAString(hit), DNAString(motif), fixed = FALSE) > 0``.

    Note the argument order: the *found hit* is the pattern and the *motif* is the
    subject. With ``fixed = FALSE`` ambiguity codes match on **both** sides, so this is
    a symmetric overlap test, and the hit must fit inside the motif at some offset.
    A hit longer than the motif never matches (the legacy R call errors instead).
    Used for variant attribution and the unconventional-PAM rank (SPEC-legacy.md).
    """
    if not hit or len(hit) > len(motif):
        return False
    for off in range(len(motif) - len(hit) + 1):
        if all(set(IUPAC[h]) & set(IUPAC[m]) for h, m in zip(hit, motif[off:])):
            return True
    return False


# --------------------------------------------------------------------------
# 2-bit codec, used by the bundled stop-codon flank tables
# --------------------------------------------------------------------------

_PACK = {"A": 0, "C": 1, "G": 2, "T": 3}
_UNPACK = "ACGT"


def pack_2bit(seq: str) -> bytes:
    """Pack an unambiguous ACGT string into 2 bits per base.

    The length is not stored; the reader knows it (every flank window is the same
    size). A trailing partial byte is zero-padded, so decoding needs the length.
    """
    out = bytearray((len(seq) + 3) // 4)
    for i, base in enumerate(seq):
        try:
            bits = _PACK[base]
        except KeyError:
            raise SequenceError(f"Cannot 2-bit pack non-ACGT base {base!r}") from None
        out[i // 4] |= bits << (6 - 2 * (i % 4))
    return bytes(out)


def unpack_2bit(blob: bytes, length: int) -> str:
    """Inverse of :func:`pack_2bit`, given the known *length*."""
    if length > len(blob) * 4:
        raise SequenceError("Blob too short for requested length.")
    return "".join(
        _UNPACK[(blob[i // 4] >> (6 - 2 * (i % 4))) & 0b11] for i in range(length)
    )
