"""The on-disk flank tables: written by pipeline/flanks_format.py, read by static/core/flanks.js.

Python writes, JavaScript reads, so a drift between the two layouts shows up here rather than in
production. The reader is run through tools/lookup.mjs, which counts the bytes it reads from disk.
"""

from __future__ import annotations

import json
import random
import struct
import subprocess
from pathlib import Path

import pytest

from pipeline.flanks_format import BLOCK, NAME_BYTES, RECORD, WINDOW_BYTES, split_id, write_index, write_species

ROOT = Path(__file__).resolve().parent.parent
FIX = Path(__file__).parent / "fixtures" / "ensembl"
TOMM70 = (FIX / "ENST00000284320.seq.txt").read_text().strip()


def _window(rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(200)) + rng.choice(["TAA", "TAG", "TGA"]) + "".join(rng.choice("ACGT") for _ in range(200))


def _lookup(directory: Path, ids: list[str]) -> list[dict]:
    p = subprocess.run(["node", str(ROOT / "tools" / "lookup.mjs"), str(directory)], input="\n".join(ids) + "\n",
                       capture_output=True, text=True, cwd=ROOT, check=True)
    return [json.loads(line) for line in p.stdout.splitlines()]


@pytest.fixture(scope="module")
def tables(tmp_path_factory):
    d = tmp_path_factory.mktemp("flanks")
    rng = random.Random(3)
    # enough records for several 1024-key blocks, so the sparse index is really exercised
    human = {f"ENST{n:011d}": (f"GENE{n % 997}", _window(rng)) for n in rng.sample(range(10_000, 90_000), 3500)}
    human["ENST00000284320"] = ("TOMM70", TOMM70)
    fly = {f"FBtr{n:07d}": (f"CG{n}", _window(rng)) for n in rng.sample(range(70_000, 99_999), 1500)}
    fly["FBtr0070000"] = ("su(w[a])", _window(rng))
    entries = [write_species(d, slug="homo_sapiens", label="Human", assembly="GRCh38", release="116", records=human),
               write_species(d, slug="drosophila_melanogaster", label="Fruit fly", assembly="BDGP6.54", release="116", records=fly)]
    write_index(d, entries)
    return d, human, fly


def test_the_files_have_the_documented_layout(tables):
    d, human, _ = tables
    keys = (d / "homo_sapiens.116.keys").read_bytes()
    n = len(human)
    assert len(keys) == 8 * n and len((d / "homo_sapiens.116.rec").read_bytes()) == RECORD * n == 121 * n
    nums = [struct.unpack(">Q", keys[i * 8:i * 8 + 8])[0] for i in range(n)]
    assert nums == sorted(nums) == sorted(split_id(t)[1] for t in human)
    idx = json.loads((d / "index.json").read_text())
    sp = {s["slug"]: s for s in idx["species"]}["homo_sapiens"]
    assert (sp["prefix"], sp["count"], sp["block"], sp["release"]) == ("ENST", n, BLOCK, "116")
    assert sp["sparse"] == nums[::BLOCK] and len(sp["sparse"]) == -(-n // BLOCK)


def test_javascript_reads_back_what_python_wrote(tables):
    d, human, fly = tables
    rng = random.Random(1)
    ids = rng.sample(sorted(human), 60) + rng.sample(sorted(fly), 40) + ["ENST00000284320", "FBtr0070000"]
    for tid, out in zip(ids, _lookup(d, ids)):
        gene, window = (human | fly)[tid]
        r = out["ok"]
        assert (r["sequence"], r["gene_name"], r["transcript_id"], r["source"], r["release"]) == (window, gene, tid, "bundled", "116"), tid


def test_a_lookup_reads_two_ranges_and_about_8_kb(tables):
    d, human, _ = tables
    out = _lookup(d, ["ENST00000284320", sorted(human)[-1], sorted(human)[0]])
    for o in out:
        assert o["reads"]["calls"] == 2
        assert o["reads"]["bytes"] <= BLOCK * 8 + RECORD  # one key block + one record, never a whole file


def test_ids_that_are_absent_are_misses_not_errors(tables):
    d, _, _ = tables
    out = _lookup(d, ["ENST00000000001", "ENST99999999999", "ENSMUST00000000002", "FBtr0000001"])
    assert [o["ok"] for o in out] == [None] * 4 and all("error" not in o for o in out)


def test_writer_refuses_data_the_reader_could_not_decode(tmp_path):
    win = "A" * 200 + "TAA" + "C" * 200
    with pytest.raises(ValueError, match="more than"):
        write_species(tmp_path, slug="x", label="x", assembly="x", release="1", records={"ENST00000000001": ("G" * (NAME_BYTES + 1), win)})
    with pytest.raises(ValueError, match="one id prefix"):
        write_species(tmp_path, slug="x", label="x", assembly="x", release="1",
                      records={"ENST00000000001": ("G", win), "ENSMUST00000000002": ("H", win)})
    with pytest.raises(ValueError, match="403"):
        write_species(tmp_path, slug="x", label="x", assembly="x", release="1", records={"ENST00000000001": ("G", "ACGT")})


def test_index_merges_species_that_were_not_rebuilt(tmp_path):
    win = "A" * 200 + "TAA" + "C" * 200
    a = write_species(tmp_path, slug="a", label="A", assembly="x", release="1", records={"ENST00000000001": ("G", win)})
    b = write_species(tmp_path, slug="b", label="B", assembly="x", release="1", records={"ENSMUST00000000002": ("H", win)})
    write_index(tmp_path, [a, b])
    a2 = write_species(tmp_path, slug="a", label="A", assembly="x", release="2", records={"ENST00000000001": ("G", win)})
    write_index(tmp_path, [a2])
    idx = {s["slug"]: s for s in json.loads((tmp_path / "index.json").read_text())["species"]}
    assert (idx["a"]["release"], idx["b"]["release"]) == ("2", "1")


def test_window_size_constants_agree_with_the_reader():
    js = (ROOT / "static" / "core" / "flanks.js").read_text()
    for name, val in (("WINDOW_BYTES", WINDOW_BYTES), ("NAME_BYTES", NAME_BYTES), ("KEY_BYTES", 8)):
        assert f"export const {name} = {val};" in js, name
