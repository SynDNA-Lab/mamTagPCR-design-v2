"""The two sequence helpers the build pipeline needs (pure Python, no app imports)."""

from __future__ import annotations

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
_PACK = {"A": 0, "C": 1, "G": 2, "T": 3}


def reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def pack_2bit(seq: str) -> bytes:
    """2 bits per base, big-endian within each byte, zero-padded; the reader knows the length."""
    out = bytearray((len(seq) + 3) // 4)
    for i, base in enumerate(seq):
        out[i // 4] |= _PACK[base] << (6 - 2 * (i % 4))  # KeyError on non-ACGT: callers filter N first
    return bytes(out)
