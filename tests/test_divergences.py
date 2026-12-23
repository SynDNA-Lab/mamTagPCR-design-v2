"""Targeted tests for each deliberate divergence from the legacy app (BUGFIX-LOG.md).

The oracle gate in test_parity.py proves nothing *else* differs; these prove each fix
does what the log says, on its own terms. They drive the JS design core through the bridge.
"""

from __future__ import annotations

import io
import json
from collections import defaultdict

import pytest

from tests.divergences import AS_DR_DNA, AS_DR_RNA, LB_DR_DNA, LB_DR_RNA
from tests.jscore import SequenceError, core, ns
from tests.test_parity import GOLDEN, TARGETS, VARIANT_SETS

DE = 2  # window index of the extended direct strand (direct*)


def _body(target="tomm70", *, variants="all", phospho=False, ext=50, **kw):
    sel = VARIANT_SETS[variants] if isinstance(variants, str) else variants
    return {"target": TARGETS[target], "genename": target.upper(), "variants": list(sel),
            "phospho": phospho, "ext": ext, **kw}


def _design(target="tomm70", **kw):
    return ns(core().raw(_body(target, **kw)))


def _rows(d):
    return list(d.confined) + list(d.extended)


def _records(body, **extra):
    return core().records({**body, **extra})


# --- D1: direct* arm start ------------------------------------------------------------


@pytest.mark.parametrize("target", ["tomm70", "extonly"])
def test_d1_direct_star_arm_start_is_consistent(target):
    """Legacy direct* used +203 without phosphorothioates but +200 with them.

    One behaviour (+200) is used everywhere (lab decision, 2026-12-23): the corrected
    no-PS oligo equals the oracle's own phosphorothioate oligo with the stars removed, and
    differs from the legacy no-PS oligo only in direct* sequences (BUGFIX-LOG D1).
    """
    import csv
    nops = f"{target}__all__3ha55_5ha90__nops__ext50"
    ps = f"{target}__all__3ha55_5ha90__ps__ext50"
    rd = lambda c: [r for r in csv.reader(open(GOLDEN / c / "fueller.csv"))][1:]
    legacy_nops, legacy_ps = rd(nops), rd(ps)
    recs = _records(_body(target), method="fueller", extended=True)
    group = lambda r: (r[4], r[5], r[6], r[7])  # crRNA, Cas12a, PAM, strand
    mine, ps_old, nops_old = (defaultdict(list) for _ in range(3))
    for r in recs[:-2]:
        mine[group(r)].append(r[1])
    for r in legacy_ps[:-2]:
        ps_old[group(r)].append(r[1].replace("*", ""))
    for r in legacy_nops[:-2]:
        nops_old[group(r)].append(r[1])
    assert {k: sorted(v) for k, v in mine.items()} == {k: sorted(v) for k, v in ps_old.items()}
    differing = {k for k in mine if sorted(mine[k]) != sorted(nops_old[k])}
    assert differing and all(k[3] == "direct" for k in differing)


# --- D16: M1 length -----------------------------------------------------------------


def test_d16_m1_length_excludes_stars_everywhere():
    from openpyxl import load_workbook
    body = _body(phospho=True)
    assert _records(body, method="fueller", extended=True)[-1][2] == "109 nt"
    assert _records(body, method="fueller", extended=False)[-1][2] == "109 nt"
    wb = load_workbook(io.BytesIO(core().xlsx({**body, "method": "fueller", "extended": True})))
    assert [r for r in wb["Forward oligo"].iter_rows(values_only=True)][1][2] == "109 nt"


# --- D14: enAsCas12a alone ------------------------------------------------------------


def test_d14_enas_only_works():
    meta = json.loads((GOLDEN / "tomm70__enas__3ha55_5ha90__nops" / "case.json").read_text())
    assert meta.get("no_table") is True  # the oracle crashed
    d = _design(variants="enas")
    assert d.confined and all("enAsCas12a" in r.attribution.cpfname for r in d.confined)


# --- D7 / D8: slot guards -------------------------------------------------------------


def _attr(pam, slot, selected):
    return ns(core().attribute(pam, slot, selected))


def test_d7_lb_slot_hit_keeps_lb_enzyme_and_repeat():
    a = _attr("TTTC", "Lb_TYCV", {"LbCpf1_TTTV", "enAsCas12a"})
    assert a.cpfname == "LbCas12a_TTTV" and a.dr == LB_DR_DNA and a.crrna_dr == LB_DR_RNA


def test_d8_lb_slot_hit_keeps_lb_enzyme_and_repeat():
    a = _attr("TATA", "Lb_TAYV", {"impLbCas12a", "enAsCas12a"})
    assert a.cpfname == "impLbCas12a" and a.dr == LB_DR_DNA


@pytest.mark.parametrize("pam,slot,sel", [
    ("TTTC", "As_TTTV", {"LbCpf1_TTTV", "enAsCas12a"}),
    ("TATA", "As_TATV", {"impLbCas12a", "enAsCas12a"}),
    ("TTTC", "As_TTTV", {"enAsCas12a"}),
    ("TATA", "As_TATV", {"enAsCas12a"}),
])
def test_d7_d8_as_slot_hits_still_attributed_to_enas(pam, slot, sel):
    a = _attr(pam, slot, sel)
    assert a.cpfname == "enAsCas12a" and a.dr == AS_DR_DNA


def test_d7_removes_duplicate_enas_rows_and_restores_lb_rows():
    rows = _rows(_design(variants=["LbCpf1_TTTV", "enAsCas12a"]))
    keys = [(r.hit.strand, r.hit.start, r.hit.pam, r.attribution.cpfname, r.sequence) for r in rows]
    assert len(keys) == len(set(keys)), "identical duplicate rows"
    lb = [r for r in rows if r.attribution.cpfname == "LbCas12a_TTTV"]
    assert lb and all(LB_DR_DNA in r.sequence and AS_DR_DNA not in r.sequence for r in lb)


# --- D11: user-entered direct repeat ----------------------------------------------------


CUSTOM = dict(custom_pam="TTTV", custom_name="myCas")


def test_d11_custom_dr_is_used():
    dr = "UAAUUUCUACUGUUGUAGAU"
    rows = _rows(_design(variants=["Other"], custom_dr=dr, **CUSTOM))
    assert rows
    dna_dr = "ATCTACAACAGTAGAAATTA"  # rc of the custom DR
    for r in rows:
        assert r.attribution.dr == dna_dr and dna_dr in r.sequence
        assert r.attribution.crrna_dr == dr and r.attribution.cpfname == "myCas"


def test_d11_custom_dr_equal_to_as_dr_matches_the_hardcoded_legacy_repeat():
    a = ns(core().attribute("TTTA", "other", {"Other"}, custom_pam="TTTV", custom_name="n", custom_dr=AS_DR_RNA))
    assert a.dr == AS_DR_DNA and a.crrna_dr == AS_DR_RNA


def test_d11_dna_spelling_is_accepted():
    assert core().seq("validateDirectRepeat", "taatttctactcttgtagat") == AS_DR_RNA


@pytest.mark.parametrize("bad", ["", "UAAUUUCUACN", "UAAUUUCUAC", "UAAUUU-CUACUC", "UAAUUUCUACX"])
def test_d11_invalid_direct_repeats_are_rejected(bad):
    with pytest.raises(SequenceError):
        core().seq("validateDirectRepeat", bad)


def test_d11_other_without_pam_or_dr_is_rejected():
    with pytest.raises(SequenceError):
        _design(variants=["Other"], custom_pam="TTTV")
    with pytest.raises(SequenceError):
        _design(variants=["Other"], custom_dr=AS_DR_RNA)


# --- D17: AAAA across the spacer / direct repeat junction -----------------------------------


def _hit(strand="direct", window=0, pam="TTTA", start=1):
    return dict(window=window, strand=strand, pam=pam, start=start, width=len(pam), slot="As_TTTV", distance=0, sort=0)


def _rank(hit, crrna, dr, ext=50):
    return core().rank(hit, crrna, dr, ext)


def test_d17_spacer_ending_in_aaa_is_penalised_with_a_dr_starting_in_a():
    spacer = "GGGGGGGGGGGGGGGGGAAA"
    assert _rank(_hit(), spacer, AS_DR_DNA) == 6
    assert _rank(_hit(), spacer, LB_DR_DNA) == 6
    assert _rank(_hit(), spacer, "CTCTACAAGAGTAGAAATTA") == 0  # no junction AAAA


def test_d17_aaaa_inside_a_custom_direct_repeat_is_penalised():
    assert _rank(_hit(), "GGGGGGGGGGGGGGGGGGGG", "ATCTAAAAGAGTAGAAATTA") == 6


def test_d17_leading_polyA_cassette_is_not_part_of_the_check():
    # AAAAAA + spacer: a spacer starting with A merely extends the *intended* terminator.
    assert _rank(_hit(), "AGGGGGGGGGGGGGGGGGGG", AS_DR_DNA) == 0


def test_d17_existing_spacer_aaaa_still_penalised():
    assert _rank(_hit(), "GGGGAAAAGGGGGGGGGGGG", AS_DR_DNA) == 6


def _hit_dict(r):
    h = r.hit
    return dict(window=h.window, strand=h.strand, pam=h.pam, start=h.start, width=h.width, slot=h.slot,
                distance=h.distance, sort=h.sort)


def test_d17_recommended_oligo_never_changes_only_lower_rows_reorder():
    """Measured on the golden matrix: ranking without the junction check (the legacy
    behaviour, ``dr=""``) puts the same oligo first as the corrected ranking."""
    reordered = 0
    ident = lambda r: (r.hit.window, r.hit.slot, r.hit.start, r.spacer)
    for target in TARGETS:
        for variants in VARIANT_SETS:
            d = _design(target, variants=variants)
            for table in (d.confined, d.extended):
                if not table:
                    continue
                pen = {id(r): _rank(_hit_dict(r), r.spacer, "", 50) for r in table}
                old = sorted(sorted(table, key=lambda r: r.hit.distance), key=lambda r: pen[id(r)])
                assert ident(table[0]) == ident(old[0]), f"{target}/{variants}: top oligo changed"
                reordered += [ident(r) for r in table] != [ident(r) for r in old]
    assert reordered > 0, "fixture matrix does not exercise D17"


def test_ranking_order_follows_the_documented_rule():
    """Rows are sorted by (penalty, distance), both ascending and stable."""
    for target in TARGETS:
        for variants in VARIANT_SETS:
            d = _design(target, variants=variants)
            for table in (d.confined, d.extended):
                keys = [(r.penalty, r.hit.distance) for r in table]
                assert keys == sorted(keys)


# --- D10: PAM compared whole ---------------------------------------------------------------


def _fits(a, b):
    return core().seq("iupacFits", a, b)


def test_d10_three_nt_pam_no_longer_fits_inside_a_four_nt_motif():
    assert not _fits("TTT", "TTTV")
    assert not _fits("CCC", "MCCC")
    assert _fits("TTTA", "TTTV") and _fits("ACCC", "MCCC")
    assert not _fits("TTTAA", "TTTV")


def test_d10_three_nt_custom_pam_gets_no_unconventional_penalty():
    clean = "GGGGGGGGGGGGGGGGGGGG"
    assert _rank(_hit(pam="CCC"), clean, AS_DR_DNA) == 0
    assert _rank(_hit(pam="TAT"), clean, AS_DR_DNA) == 0
    assert _rank(_hit(pam="ACCC"), clean, AS_DR_DNA) == 3  # MCCC: unchanged
    assert _rank(_hit(pam="GATA"), clean, AS_DR_DNA) == 3  # RATR: unchanged


# --- D22: 3'-arm running past the 403-nt window ----------------------------------------------


def test_d22_long_arm_no_longer_fails_the_whole_result():
    """Legacy: 'subscript contains out-of-bounds indices', no table, no message."""
    meta = json.loads((GOLDEN / "tomm70__all__3ha200_5ha90__nops" / "case.json").read_text())
    assert meta.get("no_table") is True  # the oracle produced nothing
    d = _design(three_ha=200)
    assert d.confined, "confined sites always fit (arm 204..403)"
    assert d.skipped, "the extended-space sites that do not fit are reported"
    for r in _rows(d):
        assert len(r.sequence.replace("*", "")) == r.length  # the stated length is the real one
    for s in d.skipped:
        assert 0 <= s.available < 200


def test_d22_every_site_is_either_a_row_or_reported_as_skipped():
    for target in TARGETS:
        for ha in (55, 150, 200):
            d = _design(target, three_ha=ha, ext=100)
            hits = core().search(d.request.target, d.request.selected, ext=100)
            assert len(hits) == len(_rows(d)) + len(d.skipped)


def test_d22_default_arm_never_skips_anything():
    for target in TARGETS:
        assert not _design(target).skipped
