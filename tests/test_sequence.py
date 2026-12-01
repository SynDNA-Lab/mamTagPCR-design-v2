import pytest

from app.sequence import (
    SequenceError, clean_sequence, complement, count_matches, find_all,
    pack_2bit, reverse_complement, to_rna, unpack_2bit, validate_pattern,
    validate_target,
)


def test_clean_strips_whitespace_and_uppercases():
    assert clean_sequence(" ac gt\n\tac ") == "ACGTAC"


def test_validate_target_rejects_ambiguity():
    with pytest.raises(SequenceError):
        validate_target("ACGN")


def test_validate_pattern_rejects_non_iupac():
    with pytest.raises(SequenceError):
        validate_pattern("TTTZ")
    with pytest.raises(SequenceError):
        validate_pattern("  ")


def test_find_all_iupac():
    # TTTV = TTT + {A,C,G}: matches TTTG@3, TTTC@7; TTTA@11
    assert find_all("TTTV", "AAATTTGTTTCTTTAAA") == [3, 7, 11]


def test_find_all_excludes_t_for_v():
    assert find_all("TTTV", "TTTT") == []


def test_overlapping_matches():
    assert find_all("TTTN", "TTTTT") == [0, 1]
    assert count_matches("TTTN", "TTTTT") == 2


def test_pattern_longer_than_target():
    assert find_all("TTTV", "TT") == []


def test_reverse_complement_iupac():
    assert reverse_complement("TTTV") == "BAAA"
    assert reverse_complement(reverse_complement("ACGTRYKM")) == "ACGTRYKM"


def test_complement_no_reverse():
    assert complement("AACG") == "TTGC"


def test_to_rna():
    assert to_rna("TAAGT") == "UAAGU"


@pytest.mark.parametrize("n", [0, 1, 3, 4, 5, 403])
def test_2bit_roundtrip(n):
    seq = ("ACGT" * 200)[:n]
    assert unpack_2bit(pack_2bit(seq), n) == seq


def test_2bit_size():
    assert len(pack_2bit("A" * 403)) == 101


def test_2bit_rejects_ambiguous():
    with pytest.raises(SequenceError):
        pack_2bit("ACN")


def test_unpack_too_short():
    with pytest.raises(SequenceError):
        unpack_2bit(b"\x00", 9)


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
    from app.sequence import safe_name
    assert safe_name(name, fallback) == want


def test_every_bundled_gene_name_becomes_a_valid_design_name():
    """The real tables: 5,209 zebrafish and 463 fly names used to fail the name pattern."""
    import re
    from app.localdb import LocalDB
    from app.sequence import safe_name
    db = LocalDB.load()
    if not len(db):
        pytest.skip("no bundled tables (make flanks)")
    pat = re.compile(r"^[\w.\-]+$")
    for t in db.tables:
        for tid, g in zip(t.ids, t.genes):
            assert pat.match(safe_name(g, fallback=tid)), (t.slug, tid, g)
