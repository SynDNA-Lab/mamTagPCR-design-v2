"""Exhaustive checks of the attribution rule table (data/attribution_rules.json)."""

from __future__ import annotations

import copy
import itertools

from app import attribution as A
from app import variants as V
from app.sequence import IUPAC

IDS = [v["id"] for v in V.load().variants]
CUSTOM_PAM, CUSTOM_DR = "TTTV", "UAAUUUCUACUCUUGUAGAU"


def _concrete(motif: str) -> list[str]:
    return ["".join(p) for p in itertools.product(*[IUPAC[c] for c in motif])]


def _reachable():
    """Every (pam, slot label, selection) the search can actually produce."""
    for r in range(len(IDS) + 1):
        for sel in itertools.combinations(IDS, r):
            sel = frozenset(sel)
            for s in V.load().slots:
                motif = V.slot_motif(s, set(sel), CUSTOM_PAM)
                if motif:
                    for pam in _concrete(motif):
                        yield pam, s.label, sel


def _run(cases):
    return [A.attribute(p, sl, sel, genename="X", custom_pam=CUSTOM_PAM,
                        custom_name="n", custom_dr=CUSTOM_DR) for p, sl, sel in cases]


def test_every_rule_can_change_an_output_and_none_is_dead():
    """D9: the legacy rule at app.R:1498 was unreachable and is gone; keep it that way."""
    cases = list(_reachable())
    cfg = A._rules()
    rules = copy.deepcopy(cfg["rules"])
    base = _run(cases)
    try:
        dead = []
        for i, rule in enumerate(rules):
            cfg["rules"] = rules[:i] + rules[i + 1:]
            if _run(cases) == base:
                dead.append(rule["line"])
    finally:
        cfg["rules"] = rules
    assert not dead, f"rules that never change any reachable output: {dead}"


def test_no_reachable_hit_keeps_a_placeholder_name_or_repeat():
    """A row must never reach the table still reading 'cpfname' / 'dr'."""
    for (pam, slot, sel), a in zip(list(_reachable()), _run(list(_reachable()))):
        assert a.cpfname != "cpfname" and a.dr != "dr", (pam, slot, sorted(sel))


def test_lb_slots_never_get_the_as_direct_repeat_or_vice_versa():
    """The invariant behind D7/D8: the repeat follows the enzyme family of the slot,
    (D7, D8; MCCC -> As is awaiting a lab check, D12)."""
    lb_dr, as_dr = A._rules()["direct_repeats"]["Lb"]["dna"], A._rules()["direct_repeats"]["As"]["dna"]
    for (pam, slot, sel), a in zip(list(_reachable()), _run(list(_reachable()))):
        if slot.startswith("Lb"):
            assert a.dr == lb_dr, (pam, slot, sorted(sel), a)
        elif slot.startswith("As"):
            assert a.dr != lb_dr, (pam, slot, sorted(sel), a)
