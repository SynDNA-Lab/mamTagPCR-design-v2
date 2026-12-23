"""End-to-end checks of the static page in headless Chromium. Skipped when no browser is installed.

The page is served by tools/serve.py (static files with Range support, like nginx) from a temporary
copy of static/ with a small, test-only flanks/ directory. Ensembl is never contacted: its REST calls
are intercepted in the browser and answered from fixtures, which also lets the tests count them.
"""

from __future__ import annotations

import json
import os
import shutil
import threading
from pathlib import Path
from urllib.parse import urlparse

import pytest

pytest.importorskip("playwright.sync_api")
from playwright.sync_api import sync_playwright  # noqa: E402

from pipeline.flanks_format import write_index, write_species  # noqa: E402
from tools.serve import RangeHandler, make_server  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FIX = Path(__file__).parent / "fixtures" / "ensembl"
TOMM70_SEQ = (FIX / "ENST00000284320.seq.txt").read_text().strip()
CHROMIUM = os.environ.get("PCRTAG_CHROMIUM") or shutil.which("chromium") or shutil.which("chromium-browser")
pytestmark = [pytest.mark.ui, pytest.mark.skipif(not CHROMIUM, reason="no Chromium available")]

BUNDLED_RELEASE = "116"


def _site(tmp: Path, *, with_flanks: bool) -> Path:
    """A copy of static/ (without the real, 68 MB flanks/) plus, optionally, a tiny test table."""
    site = tmp / ("site-flanks" if with_flanks else "site-plain")
    shutil.copytree(ROOT / "static", site, ignore=shutil.ignore_patterns("flanks"))
    if with_flanks:
        entry = write_species(site / "flanks", slug="homo_sapiens", label="Human", assembly="GRCh38",
                              release=BUNDLED_RELEASE, records={"ENST00000284320": ("TOMM70", TOMM70_SEQ)})
        write_index(site / "flanks", [entry])
    return site


def _serve(directory: Path):
    srv = make_server(directory, 0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}/"


@pytest.fixture(scope="module")
def sites(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("sites")
    out, servers = {}, []
    for name, flag in (("flanks", True), ("plain", False)):
        srv, url = _serve(_site(tmp, with_flanks=flag))
        out[name] = url
        servers.append(srv)
    yield out
    for s in servers:
        s.shutdown()


@pytest.fixture(scope="module")
def server(sites):
    return sites["flanks"]


def _ensembl_handler(page, release):
    def handle(route, request):
        path = urlparse(request.url).path
        page.ensembl.append(path)
        cors = {"access-control-allow-origin": "*"}
        if path == "/info/data":
            return route.fulfill(status=200, json={"releases": [int(release)]}, headers=cors)
        if path in ("/lookup/id/ENST00000284320", "/lookup/id/ENST00000000002"):
            d = json.loads((FIX / "ENST00000284320.lookup.json").read_text())
            if path.endswith("2"):
                d["id"], d["display_name"] = "ENST00000000002", "OTHER-201"
            return route.fulfill(status=200, json=d, headers=cors)
        if path.startswith("/sequence/region/"):
            return route.fulfill(status=200, body=TOMM70_SEQ, content_type="text/plain", headers=cors)
        return route.fulfill(status=404, json={"error": "not found"}, headers=cors)
    return handle


def _new_page(browser, base, *, release=BUNDLED_RELEASE, **ctx):
    pg = browser.new_context(viewport={"width": 1280, "height": 900}, accept_downloads=True, **ctx).new_page()
    pg.problems, pg.ensembl = [], []
    pg.route("https://rest.ensembl.org/**", _ensembl_handler(pg, release))
    pg.on("console", lambda m: pg.problems.append(m.text) if m.type == "error" else None)
    pg.on("pageerror", lambda e: pg.problems.append(str(e)))
    pg.on("request", lambda r: pg.problems.append("third-party request: " + r.url)
          if not r.url.startswith((base, "data:", "blob:", "https://rest.ensembl.org/")) else None)
    return pg


@pytest.fixture(scope="module")
def browser():
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=CHROMIUM, args=["--no-sandbox"])
        yield b
        b.close()


@pytest.fixture
def page(browser, server):
    pg = _new_page(browser, server)
    pg.goto(server + "#tool")
    pg.wait_for_selector("#variants input", state="attached")
    return pg


def test_example_designs_oligos_and_draws_the_diagram(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    assert page.locator("#m2-table tbody tr").count() == 19
    assert page.locator("#duplex .o-pam").count() == 4 and page.locator("#duplex .o-target").count() >= 18
    assert page.locator("#duplex .darr").count() == 2  # one cut arrow per strand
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


def test_extended_search_space_seamless_and_downloads(page, tmp_path):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("#use-ext")
    page.wait_for_selector("#ext-table tbody tr")
    assert page.locator("#ext-table tbody tr").count() == 22
    with page.expect_download() as d:
        page.click("#dl-csv")
    assert d.value.suggested_filename.endswith("_oligos.csv")
    csv_text = Path(d.value.path()).read_text()
    assert csv_text.startswith('"Suggested name","Sequence","Length","Rank"') and "M1_" in csv_text
    with page.expect_download() as d:
        page.click("#dl-xlsx")
    assert d.value.suggested_filename.endswith(".xlsx")
    d.value.save_as(tmp_path / d.value.suggested_filename)  # openpyxl wants the extension
    from openpyxl import load_workbook
    assert load_workbook(tmp_path / d.value.suggested_filename).sheetnames == ["17 nt search space", "Extended search space", "Forward oligo"]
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


def test_phone_width_has_no_horizontal_page_scroll(browser, server):
    pg = browser.new_context(viewport={"width": 390, "height": 800}).new_page()
    pg.goto(server + "#tool")
    pg.wait_for_selector("#variants input", state="attached")
    pg.click("#btn-example")
    pg.wait_for_selector("#m2-table tbody tr")
    assert not pg.evaluate("document.documentElement.scrollWidth > window.innerWidth")


def test_no_analytics_requests_by_default(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    assert not [p for p in page.problems if "third-party" in p], page.problems
    assert "googletagmanager" not in page.content()


def test_analytics_only_when_configured(browser, tmp_path):
    site = _site(tmp_path, with_flanks=False)
    (site / "config.json").write_text(json.dumps({"ga_measurement_id": "G-TEST123"}))
    srv, base = _serve(site)
    try:
        pg = _new_page(browser, base)
        seen = []
        pg.route("https://www.googletagmanager.com/**",
                 lambda route, req: (seen.append(req.url), route.fulfill(status=200, body="", content_type="text/javascript")))
        pg.goto(base + "#tool")
        pg.wait_for_selector("#variants input", state="attached")
        pg.wait_for_function("typeof window.gtag === 'function'")
        assert seen and "G-TEST123" in seen[0]
        pg.click("#btn-example")
        pg.wait_for_selector("#m2-table tbody tr")
        events = pg.evaluate("window.dataLayer.map(a => Array.from(a)).filter(a => a[0] === 'event').map(a => a[1])")
        assert "example" in events and "compute" in events
    finally:
        srv.shutdown()


# --- theme ---------------------------------------------------------------------------------------


def _scheme(pg):
    return pg.evaluate("document.documentElement.dataset.scheme")


def test_opens_light_even_when_the_system_prefers_dark(browser, server):
    pg = _new_page(browser, server, color_scheme="dark")
    pg.goto(server)
    pg.wait_for_selector("#variants input", state="attached")
    assert _scheme(pg) == "light"
    assert pg.evaluate("getComputedStyle(document.body).backgroundColor") == "rgb(255, 255, 255)"


def test_theme_toggle_persists_and_auto_follows_the_system(browser, server):
    pg = _new_page(browser, server, color_scheme="dark")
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


def test_figures_get_a_white_backdrop_in_the_dark_scheme(browser, server):
    pg = _new_page(browser, server)
    pg.goto(server + "#what")
    pg.click("[data-theme-set=dark]")
    assert pg.evaluate("getComputedStyle(document.querySelector('#tab-what figure img')).backgroundColor") == "rgb(255, 255, 255)"


# --- STEP 5: scheme, duplex and names ----------------------------------------------------------------


def test_schematic_shows_only_the_selected_method(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    sch = "#schematic"
    pos = lambda: page.evaluate(f"getComputedStyle(document.querySelector('{sch}')).backgroundPosition")
    ratio = lambda: page.evaluate(f"document.querySelector('{sch}').offsetWidth / document.querySelector('{sch}').offsetHeight")
    assert page.get_attribute(sch, "data-method") == "fueller" and pos().endswith("100%") and abs(ratio() - 2069 / 430) < 0.05
    page.check("input[name=method][value=seamless]")
    assert page.get_attribute(sch, "data-method") == "seamless" and pos().endswith("0%") and abs(ratio() - 2069 / 459) < 0.05
    assert page.get_attribute(sch, "role") == "img" and page.get_attribute(sch, "aria-label")


def test_duplex_stays_visible_in_seamless_and_m2star_rows_select_it(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("input[name=method][value=seamless]")
    page.wait_for_selector("#seamless-m2 tbody tr.pick")
    assert page.is_visible("#duplex-panel") and page.locator("#duplex .o-pam").count() == 4
    assert "M3" in page.inner_text("#k-arm") and not page.is_visible("#ext-controls")
    labels = page.locator("#duplex .drlab").all_inner_texts()
    assert "3'HA 55 nt (M3)" in labels  # the 3'-arm bar is labelled with the oligo that carries it
    page.click("#seamless-m2 tbody tr:nth-child(3)")
    assert page.get_attribute("#seamless-m2 tbody tr:nth-child(3)", "aria-selected") == "true"
    assert page.inner_text("#so-name").startswith("M2*_")
    page.check("input[name=method][value=fueller]")
    assert "M2" in page.inner_text("#k-arm") and "M3" not in page.inner_text("#k-arm")


# --- STEP 1 / extended search space (legacy layout) --------------------------------------------------


def _letters(page, selector):
    return "".join(page.locator(selector).all_inner_texts()).replace("\n", "")


def test_search_space_is_57_nt_with_17_plus_17_in_teal_on_both_strands(page):
    page.click("#btn-example")
    page.wait_for_selector("#searchspace-seq .ssline")
    lines = page.locator("#searchspace-seq .ssline")
    assert lines.count() == 2
    for i, (left, right) in enumerate((("5'", "- direct strand"), ("3'", "- reverse strand"))):
        line = lines.nth(i)
        assert line.locator(".sslab-l").inner_text() == left  # the 5'/3' mark at the left, like the selected-oligo diagram
        assert line.locator(".sslab-r").inner_text() == right  # the strand label at the right
        strand = line.locator(".ssseq").inner_text()
        assert len(strand) == 57  # 10 + 17 + 3 + 17 + 10
        teal = "".join(line.locator(".ss-teal").all_inner_texts())
        assert len(teal) == 34  # 17 upstream + 17 downstream
        assert line.locator(".ss-stop").inner_text() in ("TAA", "TAG", "TGA", "ATT", "ATC", "ACT")  # complement on the reverse strand
        assert strand[10:27] + strand[30:47] == teal
    assert "The +/- 17 nt search space for PAM sites" in page.inner_text("#searchspace")


def test_extended_search_space_is_shown_in_violet_red_with_the_chosen_size(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("#use-ext")
    page.wait_for_selector("#ext-space .ssline")
    ext = page.locator("#ext-space .ssline")
    assert len("".join(ext.nth(0).locator(".ss-ext").all_inner_texts())) == 50
    assert len("".join(ext.nth(1).locator(".ss-ext").all_inner_texts())) == 50
    # the same labelling as the other two displays: 5'/3' at the left, direct/reverse strand at the right
    assert [ext.nth(i).locator(".sslab-l").inner_text() for i in range(2)] == ["5'", "3'"]
    assert [ext.nth(i).locator(".sslab-r").inner_text() for i in range(2)] == ["- direct strand", "- reverse strand"]
    page.fill("#ext-n", "30")
    page.wait_for_function("document.querySelector('#ext-space .ssline .ss-ext').innerText.length === 30")
    assert page.is_visible("#ext-out img[src$='searchspace_e.png']")


# --- coloured oligos, as the legacy app (static/core/segments.js) -----------------------------------------


def _parts(cell):
    return [(c.split()[0], t) for c, t in cell.evaluate("el => [...el.querySelectorAll('span[class^=o-]')].map(s => [s.className, s.textContent])")]


def test_oligo_sequences_are_coloured_part_by_part_with_a_key_line_above_each_table(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    m1 = _parts(page.locator("#m1-table td.seq"))
    assert [k for k, _ in m1] == ["o-arm5", "o-primer"] and m1[1][1] == "TCAGGTGGAGGAGGTAGTG" and len(m1[0][1]) == 90
    row = page.locator("#m2-table tbody tr").first
    kinds = [k for k, _ in _parts(row.locator("td.seq"))]
    assert kinds == ["o-arm3", "o-polIII", "o-spacer", "o-dr", "o-side"]
    p = dict(_parts(row.locator("td.seq")))
    assert (p["o-polIII"], len(p["o-spacer"]), p["o-side"]) == ("AAAAAA", 20, "GCTAGCTGCATCGGTACC") and len(p["o-arm3"]) == 55
    assert [k for k, _ in _parts(row.locator("td.crrna"))] == ["o-dr", "o-spacer"]
    key = page.inner_text("#m2-table .key")
    assert key.startswith("Sequence: 3'-homology: 55 bases after the insertion site, reverse orientation + Pol III terminator + crRNA spacer")
    assert page.inner_text("#m1-table .key").startswith("Sequence: 5'-homology: 90 bases before the insertion site, direct orientation + primer binding forward oligo")
    assert "o-dr" in page.locator("#m2-table th.crrna-head span").nth(1).get_attribute("class")


def test_phosphorothioate_stars_stay_inside_their_coloured_part(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("#phospho")
    page.wait_for_function("document.querySelector('#m1-table td.seq').innerText.includes('*')")
    p = dict(_parts(page.locator("#m2-table tbody tr").first.locator("td.seq")))
    assert p["o-arm3"].count("*") == 5 and p["o-arm3"].replace("*", "").__len__() == 55
    assert "*" not in p["o-polIII"] + p["o-spacer"] + p["o-dr"] + p["o-side"]
    m1 = dict(_parts(page.locator("#m1-table td.seq")))
    assert m1["o-arm5"].count("*") == 5 and "*" not in m1["o-primer"]


def test_seamless_oligos_are_coloured_as_in_the_legacy_app(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("input[name=method][value=seamless]")
    page.wait_for_selector("#seamless-m2 tbody tr")
    star = [k for k, _ in _parts(page.locator("#seamless-m2 tbody tr").first.locator("td.seq"))]
    assert star == ["o-plain", "o-polya", "o-polya-stop", "o-polya", "o-polya-stop", "o-polya", "o-polya-stop", "o-polya",
                    "o-polIII", "o-spacer", "o-dr", "o-side"]
    fixed = page.locator("#seamless-fixed tbody tr")
    assert [k for k, _ in _parts(fixed.nth(0).locator("td.seq"))] == ["o-arm5", "o-primer"]
    assert [k for k, _ in _parts(fixed.nth(1).locator("td.seq"))] == ["o-arm3", "o-m3side"]
    assert [k for k, _ in _parts(fixed.nth(2).locator("td.seq"))] == ["o-m4"]
    assert "Poly(A)-site + 3xSTOP + Pol III terminator" in page.inner_text("#seamless-m2 .key")


# --- the selected-oligo diagram -----------------------------------------------------------------------------


def _pick(page, table, window):
    rows = page.locator(f"{table} tbody tr")
    for i in range(rows.count()):
        if rows.nth(i).locator("td").nth(7).inner_text() == window:
            rows.nth(i).click()
            return rows.nth(i).locator("td").nth(6).inner_text()  # the PAM
    raise AssertionError(f"no {window} row in {table}")


def _check_diagram(page, pam, window, *, extended):
    rows = page.locator("#duplex .drow")
    top, bottom = rows.nth(3), rows.nth(4)  # rows: 5'HA bar, 3'HA bar, top arrow, top strand, bottom strand, bottom arrow
    forward = window in ("direct", "direct*")
    pam_row, other = (top, bottom) if forward else (bottom, top)
    pam_cls = ".o-pam.ext" if extended else ".o-pam.conf"
    assert "".join(pam_row.locator(pam_cls).all_inner_texts()) != "" and pam_row.locator(".o-pam").count() == len(pam), (window, pam)
    assert other.locator(".o-pam").count() == 0  # colours sit on the PAM strand only
    assert pam_row.locator(".o-target").count() >= 18 and other.locator(".o-target").count() == 0
    assert top.locator(".o-stop").count() == 3 and bottom.locator(".o-stop").count() == 3
    # the stop codon is bold AND red on both strands (bold alone is hard to tell apart), even where it overlaps PAM/target
    red = page.evaluate("getComputedStyle(document.documentElement).getPropertyValue('--stop').trim()")
    styles = page.evaluate("[...document.querySelectorAll('#duplex .o-stop')].map(e => [getComputedStyle(e).color, +getComputedStyle(e).fontWeight])")
    probe = page.evaluate("(() => { const s = document.createElement('i'); s.style.color = getComputedStyle(document.documentElement).getPropertyValue('--stop'); document.body.append(s); const c = getComputedStyle(s).color; s.remove(); return c; })()")
    assert styles and all(c == probe and w >= 700 for c, w in styles), (red, styles[:2])
    assert top.locator(".o-overhang").count() == 5 and bottom.locator(".o-overhang").count() == 5
    arrows = page.locator("#duplex .darr")
    assert [arrows.nth(i).inner_text() for i in range(2)] == ["\u25BC", "\u25B2"]
    # labels: 5'/3' at the left and "direct / reverse strand" at the right of the sequence, as in the search-space panels
    assert [rows.nth(i).locator(".dlab").inner_text() for i in (3, 4)] == ["5'", "3'"]
    assert [rows.nth(i).locator(".drlab").inner_text() for i in (3, 4)] == ["- direct strand", "- reverse strand"]
    # each strand has its one-character gap exactly at ITS OWN cut, with that strand's arrow in the gap
    cols = page.evaluate("""() => {
      const col = (el) => +/grid-column:\\s*(\\d+)/.exec(el.getAttribute('style'))[1];
      const strand = (row) => { const g = row.querySelector('.dgrid'); const W = g.style.gridTemplateColumns.match(/repeat\\((\\d+)/)[1] | 0;
        const used = new Set([...g.querySelectorAll('.dc')].map(col)); const gaps = []; for (let c = 1; c <= W; c++) if (!used.has(c)) gaps.push(c); return gaps; };
      const rows = document.querySelectorAll('#duplex .drow'), arrows = document.querySelectorAll('#duplex .darr');
      return { top: strand(rows[3]), bottom: strand(rows[4]), arrowTop: col(arrows[0]), arrowBottom: col(arrows[1]) };
    }""")
    assert cols["top"] == [cols["arrowTop"]] and cols["bottom"] == [cols["arrowBottom"]], cols
    assert cols["arrowBottom"] - cols["arrowTop"] == 5  # the 5-nt overhang separates the two cuts
    # the homology arms are shaded behind the nucleotides on BOTH strands: exactly arm-length letters inside each shade
    for strand_row in (top, bottom):
        for kind, n in (("homology5", 90), ("homology3", 55)):
            sh = strand_row.locator(f".dshade-{kind}")
            assert sh.count() == 1
            a, b = page.evaluate("""(el) => { const m = /grid-column:\\s*(\\d+)\\s*\\/\\s*(\\d+)/.exec(el.getAttribute('style')); return [+m[1], +m[2]]; }""", sh.element_handle())
            inside = page.evaluate("""([row, a, b]) => [...row.querySelectorAll('.dc')].filter(e => { const c = +/grid-column:\\s*(\\d+)/.exec(e.getAttribute('style'))[1]; return c >= a && c < b; }).length;""", [strand_row.element_handle(), a, b])
            assert inside == n, (kind, inside, n)
    # stagger: the top arrow is left of the bottom arrow (left cut / right cut), whichever strand carries the PAM
    a, b = (arrows.nth(i).bounding_box() for i in range(2))
    assert a["x"] < b["x"]
    # nothing is clipped: every arrow lies inside the diagram box, and the box has no vertical overflow
    box = page.locator("#duplex").bounding_box()
    for i in range(2):
        r = arrows.nth(i).bounding_box()
        assert box["y"] <= r["y"] and r["y"] + r["height"] <= box["y"] + box["height"] + 1, f"arrow {i} is clipped"
    assert page.evaluate("(() => { const e = document.querySelector('#duplex'); return e.scrollHeight <= e.clientHeight + 1; })()")
    # both arms are drawn, and the box opens centred on the cut site
    assert page.locator("#duplex .dbar").count() == 2
    assert page.evaluate("(() => { const e = document.querySelector('#duplex'); return e.scrollLeft > 0; })()")
    cut = page.locator("#duplex [data-cut]").bounding_box()
    assert box["x"] + box["width"] * 0.25 <= cut["x"] <= box["x"] + box["width"] * 0.75, "the cut site is not centred"


def test_every_search_window_is_drawn_consistently_and_unclipped(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("#use-ext")
    page.wait_for_selector("#ext-table tbody tr")
    for table, window, ext in (("#m2-table", "direct", False), ("#m2-table", "reverse", False),
                               ("#ext-table", "direct*", True), ("#ext-table", "reverse*", True)):
        pam = _pick(page, table, window)
        page.wait_for_function(f"document.querySelector('#duplex-caption').innerText.includes('PAM {pam} ({window})')")
        _check_diagram(page, pam, window, extended=ext)


def test_both_homology_arms_are_in_the_window_and_labelled(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    labels = [t for t in page.locator("#duplex .drlab").all_inner_texts() if t]
    assert labels == ["5'HA 90 nt", "3'HA 55 nt", "- direct strand", "- reverse strand"]
    # the window is wide enough for the whole 5' arm: the caption starts at or before -100
    assert "showing \u2212100" in page.inner_text("#duplex-caption")
    assert page.evaluate("document.querySelector('#duplex .dbar-homology5').getBoundingClientRect().width") > 700  # 90 nt at 1ch each


def test_the_selected_oligo_panel_is_sticky_on_desktop_and_static_on_a_phone(browser, server):
    pg = _new_page(browser, server)
    pg.goto(server + "#tool")
    pg.wait_for_selector("#variants input", state="attached")
    pg.click("#btn-example")
    pg.wait_for_selector("#duplex .dgrid")
    assert pg.evaluate("getComputedStyle(document.querySelector('#duplex-panel')).position") == "sticky"
    # it stays in view while the tables are scrolled: scroll to the first table row, the panel is at the viewport bottom
    pg.locator("#m2-table").scroll_into_view_if_needed()
    panel = pg.locator("#duplex-panel").bounding_box()
    assert panel["y"] + panel["height"] <= 900 + 1
    phone = browser.new_context(viewport={"width": 390, "height": 800}).new_page()
    phone.route("https://rest.ensembl.org/**", lambda r, q: r.abort())
    phone.goto(server + "#tool")
    phone.wait_for_selector("#variants input", state="attached")
    phone.click("#btn-example")
    phone.wait_for_selector("#duplex .dgrid")
    assert phone.evaluate("getComputedStyle(document.querySelector('#duplex-panel')).position") == "static"


def test_the_panel_can_be_collapsed_and_reopens_centred(page):
    page.click("#btn-example")
    page.wait_for_selector("#duplex .dgrid")
    page.click("#so-toggle")
    assert not page.is_visible("#duplex") and page.inner_text("#so-toggle") == "Show"
    page.click("#so-toggle")
    assert page.is_visible("#duplex")
    page.wait_for_function("document.querySelector('#duplex').scrollLeft > 0")


# --- retrieval: bundled table, Ensembl, names ----------------------------------------------------------


def test_a_current_bundled_table_answers_with_two_range_requests_and_no_rest_lookup(browser, sites):
    base = sites["flanks"]
    pg = _new_page(browser, base)
    pg.goto(base + "#tool")
    pg.wait_for_selector("#variants input", state="attached")
    RangeHandler.requests.clear()
    pg.check("input[name=inputmethod][value=ensembl]")
    pg.fill("#inp-ensembl", "ENST00000284320.5")
    pg.click("#btn-ens")
    pg.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('TOMM70')")
    text = pg.inner_text("#ens-feedback")
    assert "bundled table" in text and f"release {BUNDLED_RELEASE}" in text
    assert pg.input_value("#genename") == "TOMM70"
    pg.wait_for_selector("#m2-table tbody tr")
    assert not [p for p in pg.ensembl if p.startswith(("/lookup", "/sequence"))], pg.ensembl
    ranged = [(p, r) for p, r in RangeHandler.requests if r and "/flanks/" in p]
    assert [p.rsplit(".", 1)[1] for p, _ in ranged] == ["keys", "rec"], ranged
    assert not pg.problems


def test_a_newer_live_release_goes_to_ensembl(browser, server):
    pg = _new_page(browser, server, release="117")
    pg.goto(server + "#tool")
    pg.wait_for_selector("#variants input", state="attached")
    pg.fill("#inp-ensembl", "ENST00000284320")
    pg.click("#btn-ens")
    pg.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('Ensembl REST')")
    assert any(p.startswith("/lookup/id/ENST00000284320") for p in pg.ensembl)


def test_without_bundled_tables_the_page_runs_against_ensembl_only(browser, sites):
    base = sites["plain"]
    pg = _new_page(browser, base)
    pg.goto(base + "#tool")
    pg.wait_for_selector("#variants input", state="attached")
    pg.wait_for_function("document.querySelector('#offline-note').innerText.includes('not installed')")
    pg.fill("#inp-ensembl", "ENST00000284320")
    pg.click("#btn-ens")
    pg.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('Ensembl REST')")
    assert pg.input_value("#genename") == "TOMM70"
    pg.wait_for_selector("#m2-table tbody tr")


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


# --- config.json: transcript_source --------------------------------------------------------------------


def _site_with_config(tmp_path, cfg):
    site = _site(tmp_path, with_flanks=True)
    (site / "config.json").write_text(json.dumps(cfg))
    return _serve(site)


def test_ensembl_first_asks_ensembl_and_makes_no_range_request(browser, tmp_path):
    srv, base = _site_with_config(tmp_path, {"transcript_source": "ensembl-first"})
    try:
        pg = _new_page(browser, base)
        pg.goto(base + "#tool")
        pg.wait_for_selector("#variants input", state="attached")
        RangeHandler.requests.clear()
        pg.fill("#inp-ensembl", "ENST00000284320")
        pg.click("#btn-ens")
        pg.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('Ensembl REST')")
        assert any(p.startswith("/lookup/id/ENST00000284320") for p in pg.ensembl), pg.ensembl
        assert not [p for p, r in RangeHandler.requests if r and "/flanks/" in p]
        assert pg.input_value("#genename") == "TOMM70" and not pg.problems
    finally:
        srv.shutdown()


def test_ensembl_first_falls_back_to_the_bundled_table_when_ensembl_is_blocked(browser, tmp_path):
    srv, base = _site_with_config(tmp_path, {"transcript_source": "ensembl-first"})
    try:
        pg = _new_page(browser, base)
        pg.route("https://rest.ensembl.org/**", lambda route, req: route.abort())  # unreachable, as behind a firewall
        pg.goto(base + "#tool")
        pg.wait_for_selector("#variants input", state="attached")
        pg.fill("#inp-ensembl", "ENST00000284320")
        pg.click("#btn-ens")
        pg.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('unreachable')", timeout=20000)
        text = pg.inner_text("#ens-feedback")
        assert "bundled table" in text and f"release {BUNDLED_RELEASE}" in text
        pg.wait_for_selector("#m2-table tbody tr")
    finally:
        srv.shutdown()


def test_an_unknown_transcript_source_behaves_like_auto(browser, tmp_path):
    srv, base = _site_with_config(tmp_path, {"transcript_source": "bundled-only"})
    try:
        pg = _new_page(browser, base)
        warnings = []
        pg.on("console", lambda m: warnings.append(m.text) if m.type == "warning" else None)
        pg.goto(base + "#tool")
        pg.wait_for_selector("#variants input", state="attached")
        pg.fill("#inp-ensembl", "ENST00000284320")
        pg.click("#btn-ens")
        pg.wait_for_function("document.querySelector('#ens-feedback').innerText.includes('bundled table')")
        assert not [p for p in pg.ensembl if p.startswith("/lookup")]
        assert any("transcript_source" in w for w in warnings), warnings
    finally:
        srv.shutdown()


# --- the selected-oligo box: titles, label columns, red stars ------------------------------------------------


def test_the_selected_oligo_box_has_the_intuitive_title(page):
    page.click("#btn-example")
    page.wait_for_selector("#duplex .dgrid")
    title = page.inner_text("#so-title")
    assert title.startswith("Oligo-dependent search space targeting")
    assert "Selected oligo: M2_TOMM70_" in title  # the label stays in front of the oligo name


def test_the_label_columns_never_wrap_and_are_never_overlapped_at_any_scroll_position(page):
    """Right-hand labels stay on one line; bars, arrows and nucleotides never paint over a label, wherever the box is scrolled."""
    page.click("#btn-example")
    page.wait_for_selector("#duplex .dgrid")
    page.check("#use-ext")
    page.wait_for_selector("#ext-table tbody tr")
    for table, window in (("#m2-table", "direct"), ("#ext-table", "reverse*")):
        _pick(page, table, window)
        page.wait_for_function(f"document.querySelector('#duplex-caption').innerText.includes('({window})')")
        widths = page.evaluate("[...document.querySelectorAll('#duplex .drlab')].map(e => e.getBoundingClientRect().width)")
        assert max(widths) - min(widths) < 1, f"label columns differ in width: {widths}"  # one fixed width in every row
        for pos in ("0", "document.querySelector('#duplex').scrollWidth / 2", "99999"):
            page.evaluate(f"document.querySelector('#duplex').scrollLeft = {pos}")
            problems = page.evaluate("""() => {
              const out = [];
              for (const lab of document.querySelectorAll('#duplex .drlab, #duplex .dlab')) {
                if (!lab.textContent) continue;
                const r = lab.getBoundingClientRect();
                if (r.height > parseFloat(getComputedStyle(lab).lineHeight) * 1.6) out.push('wrapped: ' + lab.textContent);
                // the label is what is painted at its own centre: nothing is drawn over it
                const top = document.elementFromPoint(r.left + r.width / 2, r.top + r.height / 2);
                if (top !== lab && !lab.contains(top)) out.push('covered: ' + lab.textContent + ' by ' + (top && top.className));
              }
              // no bar, arrow or nucleotide is visibly painted inside a label column (they are hidden beneath it)
              for (const lab of document.querySelectorAll('#duplex .drlab')) {
                const r = lab.getBoundingClientRect();
                for (const x of lab.parentElement.querySelectorAll('.dc, .dbar')) {
                  const b = x.getBoundingClientRect();
                  if (b.width && b.right > r.left + 1 && b.left < r.right - 1) {
                    const top = document.elementFromPoint(Math.min(Math.max(b.left + b.width / 2, r.left + 1), r.right - 1), r.top + r.height / 2);
                    if (top !== lab && !lab.contains(top)) out.push('overlap: ' + x.className + ' over ' + lab.textContent);
                  }
                }
              }
              return out;
            }""")
            assert not problems, (table, window, pos, problems)


def test_the_stars_in_the_ranking_note_are_red_like_the_rank_column(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    note = page.locator("#rank-note .star")
    assert note.count() == 2  # one in the criteria list, one in the closing sentence
    colour = lambda loc: page.evaluate("(e) => getComputedStyle(e).color", loc.first.element_handle())
    assert colour(note) == colour(page.locator("#m2-table td .star"))
    assert "* is not recommended" in page.inner_text("#rank-note")


def test_the_app_is_called_v2_and_the_about_page_records_the_rewrite(page):
    assert page.title() == "Mammalian PCR tagging v2"
    assert page.inner_text("header h1") == "Mammalian PCR tagging v2"
    page.click("#tabs a[data-tab=about]")
    page.wait_for_function("!document.querySelector('#tab-about').hidden")
    about = page.inner_text("#tab-about")
    assert "Mammalian PCR tagging v2: the whole application has been rewritten, backend and frontend." in about
    # the new entries come first, the earlier history is still there
    assert about.index("02.12.2026") < about.index("21.06.2022")
    assert about.index("Version 2 (02.12.2026)") < about.index("Earlier versions") < about.index("impLbCas12a PAM-sites were always shown")


# --- the extended search space size ----------------------------------------------------------------------------


def _ext_page(page):
    page.click("#btn-example")
    page.wait_for_selector("#m2-table tbody tr")
    page.check("#use-ext")
    page.wait_for_selector("#ext-table tbody tr")
    return page.locator("#ext-table tbody tr").count()


def test_an_invalid_extension_size_aborts_with_a_message_but_keeps_the_output_and_the_field(page):
    rows = _ext_page(page)
    for bad in ("", "0", "101", "-4", "7.5", "1000"):
        page.fill("#ext-n", bad)
        page.wait_for_function("document.querySelector('#ext-feedback').innerText.length > 0")
        msg = page.inner_text("#ext-feedback")
        assert "whole number of nucleotides between 1 and 100" in msg and "last valid setting (50 nt)" in msg, (bad, msg)
        # not broken: the results, the extended table and the field itself are all still there
        assert page.is_visible("#results") and page.is_visible("#ext-n") and page.is_visible("#ext-table")
        assert page.locator("#ext-table tbody tr").count() == rows
        assert page.get_attribute("#ext-n", "aria-invalid") == "true"
        assert "stale" in page.get_attribute("#results", "class")  # dimmed: it is the last valid result
        assert page.is_disabled("#dl-csv") and page.is_disabled("#dl-xlsx")  # no download of a setting that is not on screen
    assert not page.problems


def test_correcting_the_extension_size_recomputes_and_clears_the_message(page):
    _ext_page(page)
    page.fill("#ext-n", "")
    page.wait_for_function("document.querySelector('#ext-feedback').innerText.length > 0")
    page.fill("#ext-n", "30")
    page.wait_for_function("document.querySelector('#ext-feedback').innerText === ''")
    assert "stale" not in page.get_attribute("#results", "class")
    assert page.is_enabled("#dl-csv") and page.get_attribute("#ext-n", "aria-invalid") == "false"
    page.wait_for_function("document.querySelector('#ext-space .ssline .ss-ext').innerText.length === 30")
    assert page.locator("#ext-table tbody tr").count() == 4


def test_typing_over_the_field_passes_through_invalid_values_without_losing_it(page):
    _ext_page(page)
    page.click("#ext-n", click_count=3)
    page.keyboard.type("120")  # 1 -> 12 -> 120: the last one is out of range
    page.wait_for_function("document.querySelector('#ext-feedback').innerText.includes('between 1 and 100')")
    assert page.is_visible("#ext-n")
    page.keyboard.press("Backspace")  # 12 again: valid
    page.wait_for_function("document.querySelector('#ext-feedback').innerText === ''")
    assert page.input_value("#ext-n") == "12" and page.is_visible("#ext-table")


def test_the_whole_valid_range_computes_without_an_error(page):
    _ext_page(page)
    for ok in ("1", "2", "17", "18", "100"):
        page.fill("#ext-n", ok)
        page.wait_for_function(f"document.querySelector('#ext-space .ssline .ss-ext').innerText.length === {ok}")
        assert page.inner_text("#ext-feedback") == "" and page.is_visible("#ext-table") and not page.problems, ok


def test_an_invalid_extension_size_next_to_another_invalid_field_still_keeps_the_extension_field(page):
    _ext_page(page)
    page.fill("#threeha", "0")
    page.fill("#ext-n", "500")
    page.wait_for_function("document.querySelector('#ext-feedback').innerText.length > 0")
    assert page.is_visible("#ext-n") and page.inner_text("#arm-feedback") != ""  # both messages, and the field can be fixed
    page.fill("#threeha", "55")
    page.fill("#ext-n", "40")
    page.wait_for_function("document.querySelector('#ext-feedback').innerText === ''")
    assert page.is_visible("#ext-table")
