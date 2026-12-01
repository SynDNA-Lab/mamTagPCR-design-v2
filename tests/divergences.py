"""The divergence registry: the gate between the new code and the legacy oracle.

The golden fixtures record what the published Shiny app produced. The rewrite fixes
legacy defects instead of reproducing them, so output is no longer byte-identical; what
must hold instead is that **every** difference is explained by a registered, documented
divergence (BUGFIX-LOG.md) and nothing else differs.

``compare`` takes the oracle's rows and the new rows of one table, matches them as
multisets (row order is judged separately), and requires each row that disappeared to
pair with a row that appeared such that one registered id explains the change.
Columns: Suggested name, Sequence, Length, Rank, crRNA, Cas12a, PAM, Strand.
"""

from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass


NAME, SEQ, LEN, RANK, CRRNA, CPF, PAM, STRAND = range(8)

_IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
          "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def iupac_fits(hit: str, motif: str) -> bool:
    """Equal-length IUPAC overlap (the Python twin of core/sequence.js iupacFits, for the registry)."""
    return len(hit) == len(motif) and all(set(_IUPAC[h]) & set(_IUPAC[m]) for h, m in zip(hit, motif))


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]

LB_DR_DNA, AS_DR_DNA = "ATCTACACTTAGTAGAAATTA", "ATCTACAAGAGTAGAAATTA"
LB_DR_RNA, AS_DR_RNA = "UAAUUUCUACUAAGUGUAGAU", "UAAUUUCUACUCUUGUAGAU"


@dataclass(frozen=True)
class Ctx:
    three_ha: int
    n_ps: int  # phosphorothioate bonds (0 when off)
    custom_dr: str | None = None  # the "Other" variant's direct repeat, RNA


def _rank_key(label: str) -> str:
    """Position labels are not compared (order is judged separately); the star is."""
    if re.fullmatch(r"\d+\*?", label):
        return "*" if label.endswith("*") else "#"
    return label


def normalise(rows) -> list[tuple[str, ...]]:
    out = []
    for r in rows:
        r = tuple("" if v is None else str(v) for v in r)
        if len(r) == 8:
            r = r[:RANK] + (_rank_key(r[RANK]),) + r[RANK + 1:]
        out.append(r)
    return out


def _same_except(a, b, *cols) -> bool:
    return len(a) == len(b) and all(x == y for i, (x, y) in enumerate(zip(a, b)) if i not in cols)


def _nt(s: str) -> int:
    return int(s.split()[0])


# --- predicates: does this id explain the change old -> new? ------------------------


def d1(old, new, ctx: Ctx) -> bool:
    """direct* 3'-arm starts 3 nt later in the legacy no-phosphorothioate CSV path."""
    if not (len(old) == 8 and _same_except(old, new, SEQ) and old[STRAND] == "direct"):
        return False
    L = ctx.three_ha
    return old[SEQ][3:L] == new[SEQ][:L - 3] and old[SEQ][L:] == new[SEQ][L:] and old[SEQ] != new[SEQ]


def _slot_guard(old, new, motif: str) -> bool:
    if len(old) != 8 or old[CPF] != "enAsCas12a" or "Lb" not in new[CPF]:
        return False
    if not (old[PAM] == new[PAM] and old[STRAND] == new[STRAND] and old[RANK] == new[RANK]):
        return False
    if not iupac_fits(old[PAM], motif):
        return False
    seq_new = old[SEQ].replace(AS_DR_DNA, LB_DR_DNA, 1)
    if new[SEQ] != seq_new:
        return False
    swapped = old[SEQ] != seq_new
    return (
        _nt(new[LEN]) == _nt(old[LEN]) + swapped
        and old[NAME].endswith(old[CPF]) and new[NAME] == old[NAME][: -len(old[CPF])] + new[CPF]
        and new[CRRNA] == old[CRRNA].replace(AS_DR_RNA, LB_DR_RNA, 1)
    )


def d7(old, new, ctx: Ctx) -> bool:
    """Lb-slot row with a TTTV-fitting PAM relabelled enAsCas12a (rule at app.R:1853)."""
    return _slot_guard(old, new, "TTTV")


def d8(old, new, ctx: Ctx) -> bool:
    """Lb-slot row with a TATV-fitting PAM relabelled enAsCas12a (rule at app.R:1976)."""
    return _slot_guard(old, new, "TATV")


def d11(old, new, ctx: Ctx) -> bool:
    """The user's own direct repeat is used; legacy always wrote the AsCas12a one."""
    if len(old) != 8 or not ctx.custom_dr or old[CPF] == "enAsCas12a":
        return False
    dna = reverse_complement(ctx.custom_dr.replace("U", "T"))
    swapped = old[SEQ].replace(AS_DR_DNA, dna, 1)
    return (
        new[CRRNA] == old[CRRNA].replace(AS_DR_RNA, ctx.custom_dr, 1) and new[CRRNA] != old[CRRNA]
        and new[SEQ] == swapped
        and _nt(new[LEN]) == _nt(old[LEN]) + (len(dna) - len(AS_DR_DNA)) * (swapped != old[SEQ])
        and _same_except(old, new, SEQ, LEN, CRRNA)
    )


def d16(old, new, ctx: Ctx) -> bool:
    """M1 length counted the phosphorothioate stars (extended CSV, XLSX Forward sheet)."""
    is_m1 = old[0].startswith("M1_") if old else False
    return (
        is_m1 and _same_except(old, new, LEN) and ctx.n_ps > 0
        and _nt(old[LEN]) == _nt(new[LEN]) + ctx.n_ps
    )


def d17(old, new, ctx: Ctx) -> bool:
    """AAAA at the spacer/direct-repeat junction was not penalised (app.R:1452)."""
    return (
        len(old) == 8 and _same_except(old, new, RANK)
        and old[RANK] == "#" and new[RANK] == "*" and "UUUU" in new[CRRNA]
    )


REGISTRY = {"D1": d1, "D7": d7, "D8": d8, "D11": d11, "D16": d16, "D17": d17}


def explain(old, new, ctx: Ctx) -> tuple[str, ...]:
    """Ids that together explain old -> new; () if the change is unexplained.

    D17 only touches the rank star, so it can stack on top of another divergence
    (a relabelled row whose spacer also ends in AAA).
    """
    for did, pred in REGISTRY.items():
        if pred(old, new, ctx):
            return (did,)
    if len(old) == 8 and old[RANK] == "#" and new[RANK] == "*" and "UUUU" in new[CRRNA]:
        starred = old[:RANK] + ("*",) + old[RANK + 1:]
        for did, pred in REGISTRY.items():
            if did != "D17" and pred(starred, new, ctx):
                return (did, "D17")
    return ()


def compare(old_rows, new_rows, ctx: Ctx, *, label: str = "", examples: dict | None = None) -> Counter:
    """Return {id: rows explained}; raise AssertionError for any unexplained difference."""
    old, new = normalise(old_rows), normalise(new_rows)
    gone = list((Counter(old) - Counter(new)).elements())
    added = list((Counter(new) - Counter(old)).elements())
    claims: Counter = Counter()
    problems = []
    for g in gone:
        for i, a in enumerate(added):
            did = explain(g, a, ctx)
            if did:
                claims.update(did)
                if examples is not None:
                    for one in did:
                        examples.setdefault(one, (label, g, a))
                del added[i]
                break
        else:
            problems.append(f"legacy row not explained: {g}")
    problems += [f"new row not in legacy output: {a}" for a in added]
    assert not problems, f"{label}\n" + "\n".join(problems[:6])
    return claims


def compare_in_order(old_rows, new_rows, ctx: Ctx, *, label: str = "") -> Counter:
    """Row-for-row comparison, for cases whose divergences cannot change row order."""
    old, new = normalise(old_rows), normalise(new_rows)
    assert len(old) == len(new), f"{label}: {len(old)} legacy rows vs {len(new)}"
    claims: Counter = Counter()
    for i, (o, n) in enumerate(zip(old, new)):
        if o == n:
            continue
        did = explain(o, n, ctx)
        assert did, f"{label}: row {i} differs without an explanation:\n  {o}\n  {n}"
        claims.update(did)
    return claims
