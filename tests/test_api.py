"""API tests: no network (Ensembl is mocked) and no browser."""

from __future__ import annotations

import io
import json

import httpx
import pytest
from fastapi.testclient import TestClient

from app import ensembl as E
from app.localdb import LocalDB
from app.main import Settings, create_app
from tests.test_ensembl import _ok
from tests.test_parity import TARGETS


def _ensembl(handler=_ok) -> E.Client:
    return E.Client(httpx.Client(transport=httpx.MockTransport(handler), base_url=E.SERVER), retries=1)


@pytest.fixture(autouse=True)
def _nosleep(monkeypatch):
    monkeypatch.setattr(E.time, "sleep", lambda s: None)


@pytest.fixture
def client():
    with TestClient(create_app(Settings(), _ensembl(), LocalDB())) as c:
        yield c


BODY = {"target": TARGETS["tomm70"], "genename": "TOMM70"}


def test_healthz(client):
    assert client.get("/healthz").json() == {"ok": True}


def test_config_lists_variants_and_legacy_limits(client):
    c = client.get("/api/config").json()
    assert [v["id"] for v in c["variants"]][-1] == "Other"
    assert "LbCpf1_TTTV" in c["defaults"] and "Other" not in c["defaults"]
    assert c["limits"] == {"arm": 200, "ext": 100, "ps": 20, "default_ext": 50}
    assert c["ga_measurement_id"] is None


def test_design_returns_ranked_rows_with_annotation(client):
    r = client.post("/api/design", json=BODY)
    assert r.status_code == 200
    d = r.json()
    assert d["m1"]["name"] == "M1_TOMM70" and d["m1"]["length"] == len(d["m1"]["sequence"])
    assert [x["rank"] for x in d["confined"]] == list(range(1, len(d["confined"]) + 1))
    # extended ranks continue the numbering (legacy: i + length(confined))
    assert d["extended"][0]["rank"] == len(d["confined"]) + 1
    row = d["confined"][0]
    assert row["name"].startswith("M2_TOMM70_") and row["length"] == len(row["sequence"])
    kinds = {s["kind"] for s in row["annotation"]["segments"]}
    assert kinds == {"pam", "spacer", "stop", "homology5", "homology3"}
    assert d["skipped"] == [] and d["seamless"]


def test_design_agrees_with_the_csv_download(client):
    d = client.post("/api/design", json=BODY).json()
    csv_text = client.post("/api/export/csv", json={**BODY, "method": "fueller"}).text
    for row in d["confined"]:
        assert f'"{row["sequence"]}"' in csv_text


@pytest.mark.parametrize("fmt,magic", [("csv", b'"Suggested name"'), ("xlsx", b"PK")])
@pytest.mark.parametrize("method", ["fueller", "seamless"])
def test_downloads(client, fmt, magic, method):
    r = client.post(f"/api/export/{fmt}", json={**BODY, "method": method})
    assert r.status_code == 200
    assert r.content.startswith(magic)
    assert "attachment" in r.headers["content-disposition"] and "TOMM70" in r.headers["content-disposition"]


def test_xlsx_opens_and_has_the_legacy_sheets(client):
    from openpyxl import load_workbook
    r = client.post("/api/export/xlsx", json={**BODY, "method": "fueller", "extended": True})
    names = load_workbook(io.BytesIO(r.content)).sheetnames
    assert names == ["17 nt search space", "Extended search space", "Forward oligo"]


@pytest.mark.parametrize("patch,status", [
    ({"target": "ACGT"}, 400),
    ({"three_ha": 0}, 422),
    ({"three_ha": 201}, 422),
    ({"ext": 101}, 422),
    ({"n_ps": 21}, 422),
    ({"genename": "bad name!"}, 422),
    ({"variants": ["NoSuchCas"]}, 400),
    ({"variants": ["Other"]}, 400),  # "Other" needs a PAM and a direct repeat
    ({"variants": ["LbCpf1_TTTV", "Other"], "custom_pam": "HSCC", "custom_dr": "ACGU"}, 400),
])
def test_invalid_input_is_a_client_error(client, patch, status):
    assert client.post("/api/design", json={**BODY, **patch}).status_code == status


def test_custom_variant_uses_the_entered_direct_repeat(client):
    dr = "UAAUUUCUACGGUUGUAGAU"
    r = client.post("/api/design", json={**BODY, "variants": ["LbCpf1_TTTV", "Other"],
                                         "custom_pam": "HSCC", "custom_name": "myCas", "custom_dr": dr})
    rows = [x for x in r.json()["confined"] if x["cpf"] == "myCas"]
    assert rows and all(x["crrna"].startswith(dr) for x in rows)


def test_long_arm_reports_skipped_sites_instead_of_failing(client):
    d = client.post("/api/design", json={**BODY, "three_ha": 200}).json()
    assert d["confined"] and d["skipped"] and all(s["available"] < 200 for s in d["skipped"])


# --- target retrieval ------------------------------------------------------------------------


def test_target_lookup(client):
    t = client.get("/api/target/ENST00000284320.5").json()
    assert t["gene_name"] == "TOMM70" and len(t["sequence"]) == 403 and t["source"] == "ensembl"


@pytest.mark.parametrize("path,status", [("TOMM70", 400), ("ENST00000000000", 404)])
def test_target_errors(client, path, status):
    assert client.get(f"/api/target/{path}").status_code == status


def test_target_unavailable_is_503():
    c = TestClient(create_app(Settings(), _ensembl(lambda r: httpx.Response(503)), LocalDB()))
    with c:
        assert c.get("/api/target/ENST00000284320").status_code == 503


# --- google analytics: off unless configured -------------------------------------------------


def test_default_page_contains_no_analytics(client):
    html = client.get("/").text
    for needle in ("gtag", "googletagmanager", "google-analytics"):
        assert needle not in html.lower()


def test_analytics_only_when_configured():
    with TestClient(create_app(Settings(ga_measurement_id="G-TEST123"), _ensembl(), LocalDB())) as c:
        assert "G-TEST123" in c.get("/").text
        assert c.get("/api/config").json()["ga_measurement_id"] == "G-TEST123"


def test_target_without_a_stop_codon_warns_but_still_designs(client):
    t = TARGETS["tomm70"]
    bad = t[:200] + "CCC" + t[203:]
    d = client.post("/api/design", json={**BODY, "target": bad}).json()
    assert d["warnings"] and "CCC" in d["warnings"][0]
    assert client.post("/api/design", json=BODY).json()["warnings"] == []


# --- offline fallback ------------------------------------------------------------------------


@pytest.fixture
def bundled(tmp_path):
    from app import localdb
    from tests.test_ensembl import TOMM70_SEQ
    localdb.write_table(tmp_path, slug="homo_sapiens", label="Human", assembly="GRCh38",
                        release="116", records={"ENST00000284320": ("TOMM70", TOMM70_SEQ)})
    return localdb.LocalDB.load(tmp_path)


def _down(_request):
    return httpx.Response(503)


def test_failover_serves_the_bundled_table_and_says_so(bundled):
    with TestClient(create_app(Settings(), _ensembl(_down), bundled)) as c:
        t = c.get("/api/target/ENST00000284320.5").json()
    assert t["source"] == "bundled" and t["release"] == "116" and t["gene_name"] == "TOMM70"
    assert "unreachable" in t["note"] and "116" in t["note"]


def test_bundled_and_live_windows_are_interchangeable(bundled):
    with TestClient(create_app(Settings(), _ensembl(), bundled)) as c:
        live = c.get("/api/target/ENST00000284320").json()
        off = c.get("/api/target/ENST00000284320?source=bundled").json()
    assert live["source"] == "ensembl" and live["note"] is None
    assert off["source"] == "bundled" and off["sequence"] == live["sequence"]


def test_failover_for_an_id_that_is_not_bundled_is_a_clear_error(bundled):
    with TestClient(create_app(Settings(), _ensembl(_down), bundled)) as c:
        r = c.get("/api/target/ENST00000000999")
    assert r.status_code == 503 and "not in the bundled" in r.json()["detail"]


def test_forcing_ensembl_never_falls_back(bundled):
    with TestClient(create_app(Settings(), _ensembl(_down), bundled)) as c:
        assert c.get("/api/target/ENST00000284320?source=ensembl").status_code == 503


def test_unknown_id_on_a_healthy_ensembl_is_404_not_a_fallback(bundled):
    with TestClient(create_app(Settings(), _ensembl(), bundled)) as c:
        assert c.get("/api/target/ENST00000000999").status_code == 404


def test_config_lists_the_bundled_species(bundled):
    with TestClient(create_app(Settings(), _ensembl(), bundled)) as c:
        sp = c.get("/api/config").json()["offline_species"]
    assert sp == [{"slug": "homo_sapiens", "label": "Human", "assembly": "GRCh38",
                   "release": "116", "transcripts": 1}]


# --- static content the page depends on ------------------------------------------------------


def test_config_carries_the_example_and_direct_repeats(client):
    c = client.get("/api/config").json()
    assert c["example"]["genename"] == "TOMM70" and len(c["example"]["target"]) == 403
    assert c["direct_repeats"]["As"] == "UAAUUUCUACUCUUGUAGAU"
    assert all("plasmid" in v for v in c["variants"] if v["id"] != "Other")


def test_templates_and_downloads(client):
    t = client.get("/api/templates").json()["templates"]
    assert len(t) == 34 and t[0]["tag"] == "moxBFP" and t[0]["addgene"]["zeocin"]["id"] == "120044"
    assert client.get("/download/template_list.pdf").content.startswith(b"%PDF")
    assert client.get("/download/pMaCTag-sequences.zip").content.startswith(b"PK")
    assert client.get("/download/app.R").status_code == 404
    assert client.get("/download/..%2Fpyproject.toml").status_code == 404


def test_page_and_assets_are_served(client):
    html = client.get("/").text
    assert "Mammalian PCR tagging" in html and "/static/app.js" in html
    for path in ("/static/app.js", "/static/style.css", "/static/assets/oligos.svg"):
        assert client.get(path).status_code == 200, path
    # every asset the page references exists
    import re
    for src in re.findall(r'(?:src|href)="(/static/[^"]+)"', html):
        assert client.get(src).status_code == 200, src


# --- lookup speed: bundled first when the release matches -------------------------------------


class _Counting:
    """Mock Ensembl that counts every request, and reports a chosen live release."""

    def __init__(self, release=116, down=False):
        self.release, self.down, self.paths = release, down, []

    def __call__(self, request):
        self.paths.append(request.url.path)
        if self.down:
            return httpx.Response(503)
        if request.url.path == "/info/data":
            return httpx.Response(200, json={"releases": [self.release]})
        return _ok(request)


def test_current_bundled_table_answers_with_no_rest_lookup(bundled):
    ens = _Counting(release=116)
    with TestClient(create_app(Settings(), _ensembl(ens), bundled)) as c:
        ens.paths.clear()
        t = c.get("/api/target/ENST00000284320.5").json()
    assert t["source"] == "bundled" and t["release"] == "116" and t["note"] is None
    assert not [p for p in ens.paths if p.startswith(("/lookup", "/sequence"))], ens.paths


def test_newer_live_release_wins_over_the_bundled_table(bundled):
    ens = _Counting(release=117)
    with TestClient(create_app(Settings(), _ensembl(ens), bundled)) as c:
        t = c.get("/api/target/ENST00000284320").json()
    assert t["source"] == "ensembl"
    assert any(p.startswith("/lookup/id/ENST00000284320") for p in ens.paths)


def test_unreachable_ensembl_serves_a_bundled_id_without_waiting_for_rest(bundled):
    ens = _Counting(down=True)
    with TestClient(create_app(Settings(), _ensembl(ens), bundled)) as c:
        ens.paths.clear()
        t = c.get("/api/target/ENST00000284320").json()
    assert t["source"] == "bundled" and "unreachable" in t["note"]
    assert not [p for p in ens.paths if p.startswith(("/lookup", "/sequence"))]


def test_ids_that_are_not_bundled_still_use_rest_even_when_a_table_exists(bundled):
    ens = _Counting(release=116)
    with TestClient(create_app(Settings(), _ensembl(ens), bundled)) as c:
        assert c.get("/api/target/ENST00000000999").status_code == 404
    assert any(p.startswith("/lookup/id/ENST00000000999") for p in ens.paths)


def test_forced_sources_ignore_the_release_logic(bundled):
    ens = _Counting(release=116)
    with TestClient(create_app(Settings(), _ensembl(ens), bundled)) as c:
        ens.paths.clear()
        assert c.get("/api/target/ENST00000284320?source=ensembl").json()["source"] == "ensembl"
        assert c.get("/api/target/ENST00000284320?source=bundled").json()["source"] == "bundled"


def test_release_probe_is_cached_and_not_repeated_per_request(bundled):
    ens = _Counting(release=116)
    with TestClient(create_app(Settings(), _ensembl(ens), bundled)) as c:
        for _ in range(5):
            c.get("/api/target/ENST00000284320")
    assert ens.paths.count("/info/data") <= 1


def test_config_reports_the_live_release(bundled):
    with TestClient(create_app(Settings(), _ensembl(_Counting(release=116)), bundled)) as c:
        c.get("/api/target/ENST00000284320")  # makes sure the probe has run
        assert c.get("/api/config").json()["ensembl_release"] == "116"


def test_target_suggests_a_safe_name(client):
    t = client.get("/api/target/ENST00000284320").json()
    assert t["suggested_name"] == "TOMM70"


def test_seamless_m2_rows_parallel_the_confined_rows_and_come_from_the_exporter(client):
    from app import export
    from app.design import Request, design
    d = client.post("/api/design", json=BODY).json()
    assert len(d["seamless_m2"]) == len(d["confined"])
    exported = [r for r in d["seamless"] if r[0].startswith("M2*")]
    for row, plain, rec in zip(d["seamless_m2"], d["confined"], exported):
        assert row["name"] == rec[0] and row["sequence"] == rec[1] and f'{row["length"]} nt' == rec[2]
        assert row["annotation"] == plain["annotation"] and row["pam"] == plain["pam"]
        assert row["name"].startswith("M2*") and row["rank"] == plain["rank"]
    # and the arm they point at is the one M3 carries
    t = TARGETS["tomm70"]
    m3 = next(r for r in d["seamless"] if r[0].startswith("M3_"))[1].replace("*", "")
    arm = next(s for s in d["confined"][0]["annotation"]["segments"] if s["kind"] == "homology3")
    from app.sequence import reverse_complement
    assert m3.startswith(reverse_complement(t[arm["start"]:arm["end"]]))
