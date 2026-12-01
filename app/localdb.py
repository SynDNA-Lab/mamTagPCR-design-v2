"""Bundled stop-codon flank tables: the offline fallback for Ensembl REST.

``pipeline/build_flanks.py`` precomputes, per species, the 403-nt window (200 nt, STOP,
200 nt, in transcript orientation) around the stop codon of every protein-coding
transcript. The tables are versioned to an Ensembl release that every result names, so a
design never silently mixes sources (the legacy "Local" mode pinned a ~Ensembl 94 EnsDb
while the REST path was live, and nothing on screen said so).

Files per species in ``data/flanks``::

    <slug>.<release>.bin          N records of 101 bytes: the 2-bit packed window
    <slug>.<release>.idx.json.gz  {"species", "label", "assembly", "release",
                                   "ids": [...sorted transcript ids...], "genes": [...]}
"""

from __future__ import annotations

import gzip
import json
from dataclasses import dataclass
from pathlib import Path

from .ensembl import Target, TranscriptNotFound, normalize_id
from .sequence import pack_2bit, unpack_2bit

WINDOW = 403
RECORD = (WINDOW + 3) // 4  # 101 bytes

DATA = Path(__file__).resolve().parent.parent / "data" / "flanks"


@dataclass(frozen=True)
class SpeciesTable:
    slug: str
    label: str
    assembly: str
    release: str
    ids: tuple[str, ...]
    genes: tuple[str, ...]
    blob: bytes

    def __len__(self) -> int:
        return len(self.ids)


def write_table(out_dir: Path, *, slug: str, label: str, assembly: str, release: str,
                records: dict[str, tuple[str, str]]) -> tuple[Path, Path]:
    """Write one species table. ``records`` maps transcript id -> (gene name, 403-nt window)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    ids = sorted(records)
    blob = b"".join(pack_2bit(records[i][1]) for i in ids)
    stem = f"{slug}.{release}"
    idx = {"species": slug, "label": label, "assembly": assembly, "release": str(release),
           "ids": ids, "genes": [records[i][0] for i in ids]}
    bin_path, idx_path = out_dir / f"{stem}.bin", out_dir / f"{stem}.idx.json.gz"
    bin_path.write_bytes(blob)
    with gzip.open(idx_path, "wt", encoding="utf-8", compresslevel=9) as f:
        json.dump(idx, f, separators=(",", ":"))
    return bin_path, idx_path


def load_table(idx_path: Path) -> SpeciesTable:
    with gzip.open(idx_path, "rt", encoding="utf-8") as f:
        idx = json.load(f)
    blob = idx_path.with_name(idx_path.name.replace(".idx.json.gz", ".bin")).read_bytes()
    if len(blob) != RECORD * len(idx["ids"]):
        raise ValueError(f"{idx_path.name}: {len(blob)} bytes for {len(idx['ids'])} records")
    return SpeciesTable(idx["species"], idx["label"], idx["assembly"], idx["release"],
                        tuple(idx["ids"]), tuple(idx["genes"]), blob)


class LocalDB:
    """All bundled tables, loaded once at startup (a transcript id determines its species)."""

    def __init__(self, tables: list[SpeciesTable] | None = None) -> None:
        self.tables = tables or []
        self._where: dict[str, tuple[SpeciesTable, int]] = {}
        for t in self.tables:
            for i, tid in enumerate(t.ids):
                self._where[tid] = (t, i)

    @classmethod
    def load(cls, directory: Path = DATA) -> LocalDB:
        paths = sorted(directory.glob("*.idx.json.gz")) if directory.is_dir() else []
        return cls([load_table(p) for p in paths])

    def __len__(self) -> int:
        return len(self._where)

    def table_for(self, raw_id: str) -> SpeciesTable | None:
        """The bundled table that holds this transcript, or None (also for malformed ids)."""
        try:
            hit = self._where.get(normalize_id(raw_id))
        except ValueError:
            return None
        return hit[0] if hit else None

    def gene_name(self, raw_id: str) -> str | None:
        try:
            hit = self._where.get(normalize_id(raw_id))
        except ValueError:
            return None
        return hit[0].genes[hit[1]] if hit else None

    def species(self) -> list[dict]:
        return [{"slug": t.slug, "label": t.label, "assembly": t.assembly,
                 "release": t.release, "transcripts": len(t)} for t in self.tables]

    def target(self, raw_id: str) -> Target:
        tid = normalize_id(raw_id)
        hit = self._where.get(tid)
        if hit is None:
            raise TranscriptNotFound(
                "Provided transcript ID is not in the bundled offline table "
                "(human, mouse, rat, zebrafish, fruit fly)."
            )
        t, i = hit
        seq = unpack_2bit(t.blob[i * RECORD:(i + 1) * RECORD], WINDOW)
        return Target(seq, tid, t.genes[i], t.slug, "bundled", t.release)
