"""Writer for the static flank tables read by static/core/flanks.js (range requests).

Per species, in the output directory (``static/flanks`` by default)::

    <slug>.<release>.keys   count x 8-byte big-endian transcript numbers, ascending
    <slug>.<release>.rec    count x 121 bytes: 101-byte 2-bit window + 20-byte NUL-padded gene name
    index.json              {"format": 1, "species": [{slug, label, assembly, release, prefix, count,
                             block, keys, rec, sparse}]}   sparse = every ``block``-th key

A lookup binary-searches ``sparse`` in memory, range-reads one block of ``block`` keys (8 KB) and
then one 121-byte record. The keys/rec files must be served without gzip so byte ranges work.
"""

from __future__ import annotations

import json
import re
import struct
from pathlib import Path

from .seqtools import pack_2bit

WINDOW = 403
WINDOW_BYTES = 101
NAME_BYTES = 20
RECORD = WINDOW_BYTES + NAME_BYTES
BLOCK = 1024
FORMAT = 1

_ID = re.compile(r"^(ENS[A-Z]*T|FBtr)(\d+)$")


def split_id(tid: str) -> tuple[str, int]:
    m = _ID.match(tid)
    if not m:
        raise ValueError(f"unsupported transcript id {tid!r}")
    return m.group(1), int(m.group(2))


def write_species(out_dir: Path, *, slug: str, label: str, assembly: str, release: str,
                  records: dict[str, tuple[str, str]]) -> dict:
    """Write one species. ``records`` maps transcript id -> (gene name, 403-nt window)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    parsed = sorted((split_id(t)[1], t) for t in records)
    prefixes = {split_id(t)[0] for _, t in parsed}
    if len(prefixes) != 1:
        raise ValueError(f"{slug}: expected one id prefix, found {sorted(prefixes)}")
    nums = [n for n, _ in parsed]
    if len(set(nums)) != len(nums):
        raise ValueError(f"{slug}: transcript numbers are not unique")

    keys, rec = bytearray(), bytearray()
    for n, tid in parsed:
        gene, window = records[tid]
        name = gene.encode("utf-8")
        if len(name) > NAME_BYTES:
            raise ValueError(f"{slug}: gene name {gene!r} is {len(name)} bytes, more than {NAME_BYTES}")
        if len(window) != WINDOW:
            raise ValueError(f"{tid}: window is {len(window)} nt, expected {WINDOW}")
        keys += struct.pack(">Q", n)
        rec += pack_2bit(window) + name.ljust(NAME_BYTES, b"\0")

    stem = f"{slug}.{release}"
    (out_dir / f"{stem}.keys").write_bytes(keys)
    (out_dir / f"{stem}.rec").write_bytes(rec)
    return {
        "slug": slug, "label": label, "assembly": assembly, "release": str(release),
        "prefix": prefixes.pop(), "count": len(nums), "block": BLOCK,
        "keys": f"{stem}.keys", "rec": f"{stem}.rec", "sparse": nums[::BLOCK],
    }


def write_index(out_dir: Path, entries: list[dict]) -> Path:
    """Write index.json, keeping entries of species that were not rebuilt this time."""
    path = out_dir / "index.json"
    existing = []
    if path.exists():
        existing = [e for e in json.loads(path.read_text()).get("species", [])
                    if e["slug"] not in {x["slug"] for x in entries}]
    species = sorted(existing + entries, key=lambda e: e["slug"])
    path.write_text(json.dumps({"format": FORMAT, "species": species}, separators=(",", ":")))
    return path
