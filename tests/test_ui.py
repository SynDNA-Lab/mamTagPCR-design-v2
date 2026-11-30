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
from tests.test_ensembl import _ok  # noqa: E402

CHROMIUM = os.environ.get("PCRTAG_CHROMIUM") or shutil.which("chromium") or shutil.which("chromium-browser")
pytestmark = [pytest.mark.ui, pytest.mark.skipif(not CHROMIUM, reason="no Chromium available")]


@pytest.fixture(scope="module")
def server():
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    ens = E.Client(httpx.Client(transport=httpx.MockTransport(_ok), base_url=E.SERVER), retries=1)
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
