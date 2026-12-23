"""Sequence primitives (static/core/sequence.js), driven through the JS bridge."""

from __future__ import annotations

import pytest

from tests.jscore import SequenceError, core


def seq(fn, *args):
    return core().seq(fn, *args)


def test_clean_strips_whitespace_and_uppercases():
    assert seq("cleanSequence", " ac gt\n\tac ") == "ACGTAC"


def test_validate_target_rejects_ambiguity():
    with pytest.raises(SequenceError):
        seq("validateTarget", "ACGN")


def test_validate_target_requires_403_nt():
    with pytest.raises(SequenceError, match="403 nt"):
        seq("validateTarget", "ACGT")
    assert seq("validateTarget", "ACGT" * 100 + "ACG") == "ACGT" * 100 + "ACG"


def test_validate_pattern_rejects_non_iupac():
    with pytest.raises(SequenceError):
        seq("validatePattern", "TTTZ")
    with pytest.raises(SequenceError):
        seq("validatePattern", "  ")


def test_find_all_iupac():
    # TTTV = TTT + {A,C,G}: matches TTTG@3, TTTC@7; TTTA@11
    assert seq("findAll", "TTTV", "AAATTTGTTTCTTTAAA") == [3, 7, 11]


def test_find_all_excludes_t_for_v():
    assert seq("findAll", "TTTV", "TTTT") == []


def test_overlapping_matches():
    assert seq("findAll", "TTTN", "TTTTT") == [0, 1]
    assert seq("countMatches", "TTTN", "TTTTT") == 2


def test_pattern_longer_than_target():
    assert seq("findAll", "TTTV", "TT") == []


def test_reverse_complement_iupac():
    assert seq("reverseComplement", "TTTV") == "BAAA"
    assert seq("reverseComplement", seq("reverseComplement", "ACGTRYKM")) == "ACGTRYKM"


def test_complement_no_reverse():
    assert seq("complement", "AACG") == "TTGC"


def test_to_rna():
    assert seq("toRna", "TAAGT") == "UAAGU"


@pytest.mark.parametrize("n", [0, 1, 3, 4, 5, 403])
def test_2bit_roundtrip(n):
    s = ("ACGT" * 200)[:n]
    assert seq("unpack2bit", seq("pack2bit", s), n) == s


def test_2bit_size():
    assert len(seq("pack2bit", "A" * 403)) == 101


def test_2bit_rejects_ambiguous():
    with pytest.raises(SequenceError):
        seq("pack2bit", "ACN")


def test_unpack_too_short():
    with pytest.raises(SequenceError):
        seq("unpack2bit", [0], 9)


@pytest.mark.parametrize("name,fallback,want", [
    ("TOMM70", "ENST1", "TOMM70"),
    ("si:ch211-107o10.3", "ENSDART1", "si_ch211-107o10.3"),
    ("su(w[a])", "FBtr1", "su_w_a"),
    ("l(1)sc", "FBtr2", "l_1_sc"),
    ("  spaced name  ", "X", "spaced_name"),
    (None, "ENSRNOT00000039993", "ENSRNOT00000039993"),
    ("", "FBtr0070000", "FBtr0070000"),
    ("(((", "ENST9", "ENST9"),
    ("A" * 100, "X", "A" * 60),
])
def test_safe_name(name, fallback, want):
    assert seq("safeName", name, fallback) == want
