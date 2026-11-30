"""build_flanks on tiny synthetic Ensembl-style input, plus the localdb round trip."""

from __future__ import annotations

import random

import pytest

from app import localdb
from app.ensembl import TranscriptNotFound
from app.sequence import reverse_complement
from pipeline import build_flanks as B


def _genome(n=1000, seed=7):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _gtf(*rows):
    return [f"{c}\ttest\tstop_codon\t{s}\t{e}\t.\t{st}\t0\t{a}\n" for c, s, e, st, a in rows]


def _attrs(tid, gene="GENE1", biotype="protein_coding"):
    return f'gene_id "G{tid}"; transcript_id "{tid}"; gene_name "{gene}"; transcript_biotype "{biotype}";'


def _plant(seq: str, pos1: int, codon: str) -> str:
    return seq[: pos1 - 1] + codon + seq[pos1 - 1 + 3:]


def test_plus_strand_window_is_200_stop_200():
    g = _plant(_genome(), 400, "TAA")
    stops, _ = B.parse_gtf(_gtf(("1", 400, 402, "+", _attrs("ENST00000000001"))))
    w = B.cut_window(g, stops["ENST00000000001"])
    assert w == g[199:602 - 0][:403] and w[200:203] == "TAA"


def test_minus_strand_window_is_reverse_complemented():
    g = _plant(_genome(), 400, "TTA")  # TTA on top = TAA on the bottom strand
    stops, _ = B.parse_gtf(_gtf(("1", 400, 402, "-", _attrs("ENST00000000002"))))
    w = B.cut_window(g, stops["ENST00000000002"])
    assert w == reverse_complement(g[199:602]) and w[200:203] == "TAA"


def test_skips_split_stop_codons_non_coding_and_bad_windows():
    g = _plant(_plant(_genome(), 400, "TAA"), 20, "TAA")
    rows = _gtf(
        ("1", 400, 401, "+", _attrs("ENST00000000003")),   # stop split over two exons...
        ("1", 402, 402, "+", _attrs("ENST00000000003")),   # ...second part
        ("1", 400, 402, "+", _attrs("ENST00000000004", biotype="lncRNA")),
        ("1", 20, 22, "+", _attrs("ENST00000000005")),      # window runs off the chromosome start
        ("1", 400, 402, "+", _attrs("ENST00000000006")),    # fine
    )
    stops, skipped = B.parse_gtf(rows)
    assert set(stops) == {"ENST00000000005", "ENST00000000006"}
    assert skipped["stop codon split over exons"] == 1
    fa = [">1 dna:chromosome\n", g[:500] + "\n", g[500:] + "\n"]
    out, sk = B.cut_windows(fa, stops)
    assert set(out) == {"ENST00000000006"} and sk
    assert out["ENST00000000006"][0] == "GENE1"


def test_window_with_n_or_wrong_codon_is_rejected():
    g = _plant(_genome(), 400, "CCC")
    s = B.Stop("1", "+", 400, 402, "G")
    assert B.cut_window(g, s) is None
    g = _plant(_plant(_genome(), 400, "TAA"), 300, "N")
    assert B.cut_window(g, s) is None


def test_fasta_headers_use_first_token_and_records_stream_lazily():
    recs = {n: "".join(b) for n, b in B.iter_fasta([">1 dna:chromosome x\n", "AC\n", "GT\n", ">X desc\n", "TT\n"])}
    assert recs == {"1": "ACGT", "X": "TT"}


def test_table_round_trip_and_lookup(tmp_path):
    g = _plant(_genome(), 400, "TAG")
    stops, _ = B.parse_gtf(_gtf(("1", 400, 402, "+", _attrs("ENST00000000007", gene="TOMM70"))))
    recs, _ = B.cut_windows([">1\n", g + "\n"], stops)
    localdb.write_table(tmp_path, slug="homo_sapiens", label="Human", assembly="GRCh38",
                        release="116", records=recs)
    db = localdb.LocalDB.load(tmp_path)
    t = db.target(" enst00000000007.3 ")
    assert (t.sequence, t.gene_name, t.species, t.source, t.release) == (
        recs["ENST00000000007"][1], "TOMM70", "homo_sapiens", "bundled", "116")
    with pytest.raises(TranscriptNotFound):
        db.target("ENST00000000999")
    assert db.species()[0]["transcripts"] == 1


def test_missing_directory_gives_an_empty_db(tmp_path):
    assert len(localdb.LocalDB.load(tmp_path / "nope")) == 0


@pytest.mark.parametrize("names,chroms,want", [
    (["X.dna.chromosome.1.fa.gz", "X.dna.chromosome.2.fa.gz", "X.dna.primary_assembly.fa.gz"], None,
     ["X.dna.chromosome.1.fa.gz", "X.dna.chromosome.2.fa.gz"]),
    (["X.dna.chromosome.1.fa.gz", "X.dna.chromosome.2.fa.gz"], {"2"}, ["X.dna.chromosome.2.fa.gz"]),
    (["X.dna.primary_assembly.2L.fa.gz", "X.dna.primary_assembly.2R.fa.gz", "X.dna.toplevel.fa.gz"], {"2R"},
     ["X.dna.primary_assembly.2R.fa.gz"]),
    (["X.dna.toplevel.fa.gz", "X.dna.primary_assembly.fa.gz", "X.dna_rm.primary_assembly.fa.gz"], None,
     ["X.dna.primary_assembly.fa.gz"]),
])
def test_pick_fasta(names, chroms, want):
    assert B.pick_fasta(names, chroms) == want
