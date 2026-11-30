"""Cas12a variant / search-slot definitions, loaded once from data/cas12a_variants.json."""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"

#: Marker in the slot table for "the user's custom PAM".
CUSTOM = "@custom"


@dataclass(frozen=True)
class Slot:
    slot: str
    label: str  # plasmid label carried on every hit (legacy `cpfs`, e.g. "As_TTTV")
    candidates: tuple[tuple[str, str], ...]  # (variant id, motif) in priority order


@dataclass(frozen=True)
class VariantTable:
    variants: tuple[dict, ...]
    defaults: tuple[str, ...]
    slots: tuple[Slot, ...]

    @property
    def variant_ids(self) -> tuple[str, ...]:
        return tuple(v["id"] for v in self.variants)


@lru_cache(maxsize=1)
def load() -> VariantTable:
    raw = json.loads((DATA / "cas12a_variants.json").read_text())
    return VariantTable(
        variants=tuple(raw["variants"]),
        defaults=tuple(raw["defaults"]),
        slots=tuple(
            Slot(s["slot"], s["label"], tuple((v, m) for v, m in s["candidates"]))
            for s in raw["slots"]
        ),
    )


def slot_motif(slot: Slot, selected: set[str], custom_pam: str | None) -> str | None:
    """The motif this slot searches, or None when no candidate variant is ticked.

    First ticked candidate wins (legacy if / else-if cascade, app.R:1124-1260).
    ``None`` replaces the legacy behaviour for the unguarded ``tycv`` slot, which
    either crashed (fresh process) or reused stale hits (SPEC-legacy.md, defect 14).
    """
    for variant, motif in slot.candidates:
        if variant in selected:
            return custom_pam if motif == CUSTOM else motif
    return None
