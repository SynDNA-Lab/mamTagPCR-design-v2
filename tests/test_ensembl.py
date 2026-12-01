import json
from pathlib import Path

import httpx
import pytest

from app import ensembl as E

FIX = Path(__file__).parent / "fixtures" / "ensembl"
TOMM70_SEQ = (FIX / "ENST00000284320.seq.txt").read_text().strip()


def _client(handler, retries=1):
    http = httpx.Client(transport=httpx.MockTransport(handler), base_url=E.SERVER)
    return E.Client(http, retries=retries)


def _ok(request: httpx.Request) -> httpx.Response:
    p = request.url.path
    if p == "/lookup/id/ENST00000284320":
        return httpx.Response(200, json=json.loads((FIX / "ENST00000284320.lookup.json").read_text()))
    if p == "/lookup/id/ENSG00000154174":
        return httpx.Response(200, json=json.loads((FIX / "ENSG00000154174.lookup.json").read_text()))
    if p.startswith("/sequence/region/"):
        return httpx.Response(200, text=TOMM70_SEQ)
    if p == "/info/data":
        return httpx.Response(200, json={"releases": [115]})
    return httpx.Response(404)


@pytest.fixture(autouse=True)
def _nosleep(monkeypatch):
    monkeypatch.setattr(E.time, "sleep", lambda s: None)


@pytest.mark.parametrize("raw,want", [
    ("ENST00000284320", "ENST00000284320"),
    ("  enst00000284320.5 ", "ENST00000284320"),
    ("ENSMUST00000000001", "ENSMUST00000000001"),
    ("ENST0000028432\t0", "ENST00000284320"),
])
def test_normalize_ok(raw, want):
    assert E.normalize_id(raw) == want


@pytest.mark.parametrize("raw", ["", "TOMM70", "ENSG00000154174", "ENST123", "ENST00000284320X"])
def test_normalize_rejects(raw):
    with pytest.raises(E.InvalidTranscriptId):
        E.normalize_id(raw)


def test_target_success_minus_strand():
    seen = {}

    def h(req):
        if req.url.path.startswith("/sequence/region/"):
            seen["path"] = req.url.path
        return _ok(req)

    t = _client(h).target("ENST00000284320.5")
    assert t.sequence == TOMM70_SEQ and len(t.sequence) == 403
    assert t.sequence[200:203] == "TAA"
    assert t.gene_name == "TOMM70" and t.species == "homo_sapiens"
    assert t.source == "ensembl" and t.release == "115"
    # minus strand: STOP = Translation.start .. +2, window start-200 .. start+202
    assert seen["path"] == "/sequence/region/homo_sapiens/3:100365364..100365766:-1"


def test_plus_strand_window():
    lookup = {"id": "ENST00000000001", "object_type": "Transcript", "species": "homo_sapiens",
              "seq_region_name": "1", "strand": 1, "Translation": {"start": 500, "end": 1000}}
    seen = {}

    def h(req):
        p = req.url.path
        if p.startswith("/lookup/id/"):
            return httpx.Response(200, json=lookup)
        if p.startswith("/sequence/region/"):
            seen["path"] = p
            return httpx.Response(200, text="A" * 200 + "TGA" + "C" * 200)
        return httpx.Response(404)

    _client(h).target("ENST00000000001")
    assert seen["path"] == "/sequence/region/homo_sapiens/1:798..1200:1"  # STOP = 998..1000


def test_not_found():
    def h(req):
        return httpx.Response(400, json={"error": "ID 'ENST00000111111' not found"})
    with pytest.raises(E.TranscriptNotFound):
        _client(h).target("ENST00000111111")


def test_non_coding():
    def h(req):
        return httpx.Response(200, json={"id": "ENST00000000002", "object_type": "Transcript",
                                         "species": "homo_sapiens", "strand": 1, "seq_region_name": "1"})
    with pytest.raises(E.NonCoding):
        _client(h).target("ENST00000000002")


def test_gene_id_is_not_a_transcript():
    def h(req):
        return httpx.Response(200, json={"id": "ENSG00000154174", "object_type": "Gene"})
    with pytest.raises(E.InvalidTranscriptId):
        _client(h).target("ENST00000154174")


def test_server_error_is_unavailable():
    with pytest.raises(E.EnsemblUnavailable):
        _client(lambda r: httpx.Response(503), retries=2).target("ENST00000284320")


def test_timeout_is_unavailable():
    def h(req):
        raise httpx.ConnectTimeout("boom")
    with pytest.raises(E.EnsemblUnavailable):
        _client(h, retries=2).target("ENST00000284320")


def test_rate_limit_then_success():
    calls = {"n": 0}

    def h(req):
        calls["n"] += 1
        if calls["n"] == 1:
            return httpx.Response(429, headers={"Retry-After": "1"})
        return _ok(req)

    assert _client(h, retries=3).target("ENST00000284320").sequence == TOMM70_SEQ


def test_rejects_non_stop_codon():
    def h(req):
        if req.url.path.startswith("/sequence/region/"):
            return httpx.Response(200, text="A" * 200 + "ATG" + "C" * 200)
        return _ok(req)
    with pytest.raises(E.UnsuitableStop):
        _client(h).target("ENST00000284320")


def test_rejects_wrong_length():
    def h(req):
        if req.url.path.startswith("/sequence/region/"):
            return httpx.Response(200, text="TAA")
        return _ok(req)
    with pytest.raises(E.UnsuitableStop):
        _client(h).target("ENST00000284320")


@pytest.mark.network
def test_live_tomm70_matches_legacy_example():
    """Live check: Ensembl REST reproduces the target the legacy app ships as its example."""
    t = E.Client().target("ENST00000284320.5")
    assert t.sequence == TOMM70_SEQ


@pytest.mark.parametrize("display,gene", [
    ("TOMM70-201", "TOMM70"), ("CG10089-RE", "CG10089"), ("sm-RAA", "sm"), ("Son-RA", "Son"),
    ("si:ch211-107o10.3-201", "si:ch211-107o10.3"),
])
def test_gene_name_is_derived_without_a_second_lookup(display, gene):
    calls = []

    def h(req):
        calls.append(req.url.path)
        if req.url.path.startswith("/lookup/id/ENST"):
            d = json.loads((FIX / "ENST00000284320.lookup.json").read_text())
            d["display_name"] = display
            return httpx.Response(200, json=d)
        return _ok(req)

    t = _client(h).target("ENST00000284320")
    assert t.gene_name == gene
    assert not any(p.startswith("/lookup/id/ENSG") for p in calls), calls


def test_gene_hint_skips_the_name_derivation_entirely():
    calls = []

    def h(req):
        calls.append(req.url.path)
        return _ok(req)

    assert _client(h).target("ENST00000284320", gene_hint="HINTED").gene_name == "HINTED"


def test_release_probe_is_one_quick_call_with_a_ttl(monkeypatch):
    n = {"calls": 0}

    def h(req):
        if req.url.path == "/info/data":
            n["calls"] += 1
            return httpx.Response(200, json={"releases": [116]})
        return httpx.Response(404)

    c = _client(h)
    assert c.release_cached() is None
    assert c.release() == "116" and c.release() == "116" and n["calls"] == 1
    clock = {"t": 0.0}
    monkeypatch.setattr(E.time, "monotonic", lambda: clock["t"])
    c._release_at = 0.0
    clock["t"] = E.RELEASE_TTL + 1
    c.release()
    assert n["calls"] == 2  # re-checked after the TTL


def test_failed_release_probe_is_remembered_briefly():
    n = {"calls": 0}

    def h(req):
        n["calls"] += 1
        return httpx.Response(503)

    c = _client(h)
    assert c.release() is None and c.release() is None
    assert n["calls"] == 1  # not hammered during an outage
