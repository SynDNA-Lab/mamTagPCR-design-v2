"""End-to-end checks of the page in headless Chromium. Skipped when no browser is installed."""

from __future__ import annotations

import os
import shutil
import socket
import threading
import time

import httpx
import pytest

pytest.importorskip("playwright.sync_api")
from playwright.sync_api import sync_playwright  # noqa: E402

import uvicorn  # noqa: E402

from app import ensembl as E  # noqa: E402
from app.localdb import LocalDB  # noqa: E402
from app.main import Settings, create_app  # noqa: E402
from tests.test_ensembl import FIX, _ok  # noqa: E402
import json  # noqa: E402


def _two_genes(request):
    """TOMM70 plus a second transcript that reads as another gene (to test the name follow-up)."""
    if request.url.path == "/lookup/id/ENST00000000002":
        d = json.loads((FIX / "ENST00000284320.lookup.json").read_text())
        d["id"], d["display_name"] = "ENST00000000002", "OTHER-201"
        return httpx.Response(200, json=d)
    return _ok(request)

CHROMIUM = os.environ.get("PCRTAG_CHROMIUM") or shutil.which("chromium") or shutil.which("chromium-browser")
pytestmark = [pytest.mark.ui, pytest.mark.skipif(not CHROMIUM, reason="no Chromium available")]


@pytest.fixture(scope="module")
def server():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    ens = E.Client(httpx.Client(transport=httpx.MockTransport(_two_genes), base_url=E.SERVER), retries=1)
    srv = uvicorn.Server(uvicorn.Config(create_app(Settings(), ens, LocalDB()), port=port, log_level="warning"))
    t = threading.Thread(target=srv.run, daemon=True)
    t.start()
    for _ in range(100):
        if srv.started:
            break
        time.sleep(0.05)
    yield f"http://127.0.0.1:{port}/"
    srv.should_exit = True
    t.join(5)


@pytest.fixture
def page(server):
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=CHROMIUM, args=["--no-sandbox"])
        pg = b.new_page(viewport={"width": 1280, "height": 900}, accept_downloads=True)
        pg.problems = []
        pg.on("console", lambda m: pg.problems.append(m.text) if m.type == "error" else None)
        pg.on("pageerror", lambda e: pg.problems.append(str(e)))
        pg.on("request", lambda r: pg.problems.append("third-party request: " + r.url)
              if not r.url.startswith(server) and not r.url.startswith("data:") else None)
        pg.goto(server + "#tool")
        pg.wait_for_selector("#variants input", state="attached")
        yield pg
        b.close()


def test_example_designs_oligos_and_draws_the_duplex(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    assert page.locator("#m2-table tbody tr").count() == 19
    assert page.locator("#duplex .t-pam").count() == 4 and page.locator("#duplex .t-spacer").count() == 20
    assert page.locator("#duplex .cut-top").count() == 1 and page.locator("#duplex .cut-bot").count() == 1
    page.click("#m2-table tbody tr:nth-child(3)")
    assert page.get_attribute("#m2-table tbody tr:nth-child(3)", "aria-selected") == "true"
    assert not page.problems


def test_results_react_to_the_form_without_a_button(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.uncheck("#v-LbCpf1_TTTV")
    page.uncheck("#v-LbCpf1_TYCV")
    page.uncheck("#v-impLbCas12a")
    page.wait_for_function("document.querySelectorAll('#m2-table tbody tr').length < 19")
    names = page.locator("#m2-table tbody tr td:nth-child(6)").all_inner_texts()
    assert names and not any(n.startswith(("Lb", "impLb")) for n in names)


def test_extended_search_space_seamless_and_downloads(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("#use-ext")
    page.wait_for_selector("#ext-table tbody tr")
    assert page.locator("#ext-table tbody tr").count() == 22
    with page.expect_download() as d:
        page.click("#dl-csv")
    assert d.value.suggested_filename == "GENE_oligos.csv" or d.value.suggested_filename.endswith("_oligos.csv")
    with page.expect_download() as d:
        page.click("#dl-xlsx")
    assert d.value.suggested_filename.endswith(".xlsx")
    page.check("input[name=method][value=seamless]")
    assert page.is_visible("#out-seamless") and not page.is_visible("#out-fueller")
    assert page.locator("#seamless-m2 tbody tr").count() > 0


def test_invalid_input_is_explained_and_hides_results(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.fill("#inp-target", "ACGT")
    assert "403 nt" in page.inner_text("#target-feedback")
    page.wait_for_selector("#results", state="hidden")
    page.fill("#inp-target", "ACGTX" * 10)
    assert "non-ACGT" in page.inner_text("#target-feedback")


def test_custom_variant_requires_pam_and_direct_repeat(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("#v-Other")
    assert page.is_visible("#other-fields")
    page.wait_for_function("document.querySelector('#other-feedback').innerText.length > 0")
    page.fill("#inp-pam", "HSCC")
    page.fill("#inp-dr", "UAAUUUCUACGGUUGUAGAU")
    page.wait_for_function("document.querySelector('#other-feedback').innerText === ''")
    page.wait_for_function("[...document.querySelectorAll('#m2-table td:nth-child(6)')].some(td => td.innerText === 'Other')")


def test_ensembl_lookup_fills_the_target(page):
    page.check("input[name=inputmethod][value=ensembl]")
    page.fill("#inp-ensembl", "ENST00000284320.5")
    page.click("#btn-ens")
    page.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('TOMM70')")
    assert "Ensembl" in page.inner_text("#ens-feedback")
    page.wait_for_selector("#m2-table tbody tr")
    assert page.input_value("#genename") == "TOMM70"


def test_every_tab_renders_and_templates_load(page):
    for tab in ("what", "templates", "pcr", "about", "impressum", "tool"):
        page.click(f"#tabs a[data-tab={tab}]")
        page.wait_for_function(f"!document.querySelector('#tab-{tab}').hidden")
        assert [t for t in ("what", "tool", "templates", "pcr", "about", "impressum")
                if page.is_visible(f"#tab-{t}")] == [tab]
    page.click("#tabs a[data-tab=templates]")
    page.wait_for_selector("#template-table tbody tr")
    assert page.locator("#template-table tbody tr").count() == 34
    assert not page.problems


def test_phone_width_has_no_horizontal_page_scroll(server):
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=CHROMIUM, args=["--no-sandbox"])
        pg = b.new_page(viewport={"width": 390, "height": 800})
        pg.goto(server + "#tool")
        pg.wait_for_selector("#variants input", state="attached")
        pg.click("#btn-example")
        pg.wait_for_selector("#m2-table tbody tr")
        assert not pg.evaluate("document.documentElement.scrollWidth > window.innerWidth")
        b.close()


def test_no_analytics_requests_by_default(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    assert not [p for p in page.problems if "third-party" in p], page.problems


# --- theme ---------------------------------------------------------------------------------------


def _scheme(pg):
    return pg.evaluate("document.documentElement.dataset.scheme")


def test_opens_light_even_when_the_system_prefers_dark(server):
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=CHROMIUM, args=["--no-sandbox"])
        pg = b.new_context(color_scheme="dark").new_page()
        pg.goto(server)
        pg.wait_for_selector("#variants input", state="attached")
        assert _scheme(pg) == "light"
        assert pg.evaluate("getComputedStyle(document.body).backgroundColor") == "rgb(255, 255, 255)"
        b.close()


def test_theme_toggle_persists_and_auto_follows_the_system(server):
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=CHROMIUM, args=["--no-sandbox"])
        ctx = b.new_context(color_scheme="dark")
        pg = ctx.new_page()
        pg.goto(server)
        pg.click("[data-theme-set=auto]")
        assert _scheme(pg) == "dark" and pg.get_attribute("[data-theme-set=auto]", "aria-pressed") == "true"
        pg.reload()
        assert _scheme(pg) == "dark"  # remembered across a reload, applied before first paint
        pg.click("[data-theme-set=light]")
        pg.reload()
        assert _scheme(pg) == "light"
        pg.click("[data-theme-set=dark]")
        assert pg.evaluate("getComputedStyle(document.body).backgroundColor") == "rgb(18, 22, 27)"
        b.close()


def test_figures_get_a_white_backdrop_in_the_dark_scheme(server):
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=CHROMIUM, args=["--no-sandbox"])
        pg = b.new_page()
        pg.goto(server + "#what")
        pg.click("[data-theme-set=dark]")
        assert pg.evaluate("getComputedStyle(document.querySelector('#tab-what figure img')).backgroundColor") == "rgb(255, 255, 255)"
        b.close()


# --- STEP 5: scheme, duplex and names ----------------------------------------------------------------


def test_schematic_shows_only_the_selected_method(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    sch = "#schematic"
    pos = lambda: page.evaluate(f"getComputedStyle(document.querySelector('{sch}')).backgroundPosition")
    ratio = lambda: round(page.evaluate(f"document.querySelector('{sch}').offsetWidth / document.querySelector('{sch}').offsetHeight"), 2)
    assert page.get_attribute(sch, "data-method") == "fueller" and pos().endswith("100%") and abs(ratio() - 2069 / 430) < 0.05
    page.check("input[name=method][value=seamless]")
    assert page.get_attribute(sch, "data-method") == "seamless" and pos().endswith("0%") and abs(ratio() - 2069 / 459) < 0.05
    assert page.get_attribute(sch, "role") == "img" and page.get_attribute(sch, "aria-label")


def test_duplex_stays_visible_in_seamless_and_m2star_rows_select_it(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("input[name=method][value=seamless]")
    page.wait_for_selector("#seamless-m2 tbody tr.pick")
    assert page.is_visible("#duplex-panel") and page.locator("#duplex .t-pam").count() == 4
    assert "M3" in page.inner_text("#k-arm") and not page.is_visible("#ext-controls")
    assert page.locator("#duplex .t-h3").count() > 0  # the 3'-arm is coloured
    page.click("#seamless-m2 tbody tr:nth-child(3)")
    assert page.get_attribute("#seamless-m2 tbody tr:nth-child(3)", "aria-selected") == "true"
    assert page.inner_text("#duplex-caption").startswith("M2*_")
    page.check("input[name=method][value=fueller]")
    assert "M2" in page.inner_text("#k-arm") and "M3" not in page.inner_text("#k-arm")


def test_name_follows_each_transcript_until_the_user_types_one(page):
    page.check("input[name=inputmethod][value=ensembl]")
    page.fill("#inp-ensembl", "ENST00000284320")
    page.click("#btn-ens")
    page.wait_for_function("document.querySelector('#genename').value === 'TOMM70'")
    page.fill("#inp-ensembl", "ENST00000000002")
    page.click("#btn-ens")
    page.wait_for_function("document.querySelector('#genename').value === 'OTHER'")  # followed the 2nd transcript
    page.fill("#genename", "my_gene")
    page.fill("#inp-ensembl", "ENST00000284320")
    page.click("#btn-ens")
    page.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('TOMM70')")
    assert page.input_value("#genename") == "my_gene"  # a typed name wins
    page.fill("#genename", "")
    page.click("#btn-ens")
    page.wait_for_function("document.querySelector('#genename').value === 'TOMM70'")


def test_retrieved_transcript_links_to_ensembl_and_the_dead_help_link_is_gone(page):
    assert "Help/View?id=151" not in page.content()
    page.fill("#inp-ensembl", "ENST00000284320")
    page.click("#btn-ens")
    page.wait_for_selector("#ens-feedback a")
    assert page.get_attribute("#ens-feedback a", "href") == "https://www.ensembl.org/id/ENST00000284320"
