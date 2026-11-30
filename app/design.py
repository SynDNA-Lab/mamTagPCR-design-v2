"""One design request, end to end: target -> ranked M2 table + M1 (+ seamless set).

No HTML here and no framework imports; ``api.py`` and the tests call this directly.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from . import oligos
from .attribution import Attribution, attribute
from .crrna import rank as penalty_rank
from .crrna import spacer
from .pam import DC, DE, DEFAULT_EXT, RC, RE, Hit, search
from .sequence import SequenceError, reverse_complement, to_rna, validate_direct_repeat, validate_target
from .variants import load as load_variants

CSV_COLUMNS = (
    "Suggested name", "Sequence", "Length", "Rank",
    "crRNA (direct repeat + spacer)", "Cas12a (Cpf1)", "PAM", "Strand",
)


@dataclass(frozen=True)
class Request:
    target: str
    genename: str = "GENE"
    selected: frozenset[str] = frozenset(load_variants().defaults)
    five_ha: int = 90
    three_ha: int = 55
    phospho: bool = False
    n_ps: int = 5  # only used when phospho is on
    ext: int = DEFAULT_EXT  # extended search size (legacy default 50)
    custom_pam: str | None = None
    custom_name: str = ""
    #: Direct repeat for the "Other" variant, RNA 5'->3' as in the table (D11).
    custom_dr: str | None = None

    @property
    def ps(self) -> int:
        return self.n_ps if self.phospho else 0


@dataclass(frozen=True)
class Row:
    hit: Hit
    spacer: str  # legacy crRNAs[i]
    attribution: Attribution
    penalty: int  # legacy oligorank; > 5 => starred
    sequence: str  # M2, with '*' phosphorothioates
    length: int  # plaintext length, '*' excluded

    @property
    def confined(self) -> bool:
        return self.hit.window in (DC, RC)

    @property
    def csv_strand(self) -> str:
        return "direct" if self.hit.window in (DC, DE) else "reverse"

    @property
    def crrna_column(self) -> str:
        return self.attribution.crrna_dr + to_rna(reverse_complement(self.spacer))


@dataclass(frozen=True)
class Skipped:
    """A PAM site that cannot carry the requested 3'-homology arm (D22)."""

    hit: Hit
    available: int  # nt of target left for the arm, fewer than requested


@dataclass(frozen=True)
class Design:
    request: Request
    m1: str
    confined: tuple[Row, ...]  # sorted, rank-ordered
    extended: tuple[Row, ...]
    #: Extended-space sites whose 3'-arm would run past the 403-nt window. The legacy app
    #: failed with an out-of-bounds error and showed nothing at all.
    skipped: tuple[Skipped, ...] = ()
    #: Non-blocking notes for the user (e.g. no STOP codon at positions 201-203).
    warnings: tuple[str, ...] = ()


def _build_row(req: Request, h: Hit) -> Row:
    sp = spacer(req.target, h, req.ext)
    attr = attribute(
        h.pam, h.slot, req.selected, genename=req.genename,
        custom_pam=req.custom_pam, custom_name=req.custom_name, custom_dr=req.custom_dr,
    )
    seq = oligos.m2(req.target, h, req.ext, req.three_ha, sp, attr.dr, req.ps)
    return Row(h, sp, attr, penalty_rank(h, sp, attr.dr, req.ext), seq, oligos.m2_length(req.three_ha, sp, attr.dr))


def _order(rows: list[Row]) -> list[Row]:
    """``order(distance)`` then ``order(oligorank)`` -- both stable (app.R:4066-4075)."""
    return sorted(sorted(rows, key=lambda r: r.hit.distance), key=lambda r: r.penalty)


STOPS = ("TAA", "TAG", "TGA")


def _warnings(target: str) -> tuple[str, ...]:
    """The legacy app never checked what sits at 201-203; every oligo is built around it."""
    codon = target[200:203]
    if codon in STOPS:
        return ()
    return (f"Positions 201-203 of the target read {codon}, not a STOP codon "
            "(TAA, TAG or TGA); the oligos are designed around those three bases.",)


def design(req: Request) -> Design:
    target = validate_target(req.target)
    custom_dr = validate_direct_repeat(req.custom_dr) if req.custom_dr else None
    if "Other" in req.selected and not (req.custom_pam and custom_dr):
        raise SequenceError('The "Other" variant needs a PAM and a direct repeat.')
    req = Request(**{**req.__dict__, "target": target, "custom_dr": custom_dr})
    hits = search(target, req.selected, ext=req.ext, custom_pam=req.custom_pam)
    rows, skipped = [], []
    for h in hits:
        arm_start = oligos.three_arm_start(h, req.ext, len(spacer(target, h, req.ext)))
        available = len(target) - (arm_start - 1)
        if available < req.three_ha:
            skipped.append(Skipped(h, available))
        else:
            rows.append(_build_row(req, h))
    conf = _order([r for r in rows if r.confined])
    ext = _order([r for r in rows if not r.confined])
    return Design(req, oligos.m1(target, req.five_ha, req.ps), tuple(conf), tuple(ext), tuple(skipped), _warnings(target))
