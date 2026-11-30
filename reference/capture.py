"""Drive the legacy Shiny app (the oracle) and save its outputs as golden fixtures.

    make reference-up          # legacy app on :3838
    python -m reference.capture [--only SUBSTR] [--limit N] [--url URL]

One *compute* per case yields the CSV and XLSX for BOTH tagging methods, because the
"fueller"/"seamless" radio only changes what the download handlers emit. Fixtures land
in tests/fixtures/golden/<case_id>/ and are committed: they must outlive the legacy
container. The CSV/XLSX are the parity gate; the HTML snippets and the one screenshot
are reference material for the UI redesign, never assertions.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import time
import urllib.request
import random
import re
import shutil
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path

from playwright.sync_api import TimeoutError as PWTimeout
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent.parent
GOLDEN = ROOT / "tests" / "fixtures" / "golden"
CHROMIUM = "/usr/bin/chromium"  # override with PCRTAG_CHROMIUM if elsewhere

ALL_VARIANTS = [
    "LbCpf1_TTTV", "LbCpf1_TYCV", "impLbCas12a", "AsCpf1_TTTV",
    "AsCpf1_TATV", "AsCpf1_TYCV", "enAsCas12a",
]
VARIANT_SETS = {
    "all": ALL_VARIANTS,
    "lbtttv": ["LbCpf1_TTTV"],
    # enAsCas12a alone leaves the `tycv` slot unassigned (app.R:1124-1146 has no final
    # else), so a FRESH R process fails here and a long-running one silently reuses
    # stale hits from a previous compute. Kept as a deliberate legacy-failure fixture.
    "enas": ["enAsCas12a"],
    "lbtttv_enas": ["LbCpf1_TTTV", "enAsCas12a"],
}

# TOMM70, the app's own built-in example (app.R:615-627).
TOMM70 = (
    "ATTGTGAAGTGCTTGTTGAATCTGAGACTTAAAAATTTTGTTCTTTTAGAGGAAACATGGAGAAAGCCATTGACATGTTCAACAAAGCTATTAACCTGGCCAAATCGGAAATGGAGATGGCCCATCTGTATTCACTTTGCGATGCCGCCCATGCCCAGACAGAAGTTGCAAAGAAATACGGATTAAAACCACCAACATTATAAAACAGGGGGAAAGCAGACTGACCCTCTTTTTAAAAGTTTACCCCCTCTTCAACTGAACCCTAAAGACACTGTCATGAACTGTGTTGAATGGTGGAAATCAGTATTTCTGTTTGTGGTGTTGTTATTTGTTACATCTGTTTCATGTCTAGGTGTTGTGGGTGTGGCTGTTGAAGGAAGTTTGCAGTCTTGCAGCTTTTATT"
)


def synth(seed: int, plants: dict[int, str]) -> str:
    """403-nt window: 200 random nt + TAA + 200 random nt, with 1-based *plants*."""
    rng = random.Random(seed)
    t = [rng.choice("ACGT") for _ in range(403)]
    t[200:203] = list("TAA")
    for pos1, s in plants.items():
        t[pos1 - 1 : pos1 - 1 + len(s)] = list(s)
    out = "".join(t)
    assert len(out) == 403 and out[200:203] == "TAA"
    return out


TARGETS = {
    "tomm70": TOMM70,
    "rand1": synth(1, {}),
    "rand2": synth(2, {}),
    # direct confined (window 184..203): TTTV right before the stop
    "dirconf": synth(3, {196: "TTTG"}),
    # reverse confined (revcomp of 201..220 must hold TTTV): plant BAAA downstream
    "revconf": synth(4, {210: "CAAA"}),
    # AAAA inside the spacer region -> rank 6 (PolIII terminator)
    "polIII": synth(5, {204: "AAAAAA", 196: "TTTA"}),
    # extended-space hits only (beyond the confined 17 nt)
    "extonly": synth(6, {230: "TTTC", 260: "GAAA"}),
}


@dataclass
class Case:
    target: str
    variants: str = "all"
    threeha: int = 55
    fiveha: int = 90
    phospho: bool = False
    extended: int | None = None  # None = off, else inp_ext
    custom_pam: str | None = None  # ticks "Other" and fills the three custom fields
    custom_dr: str | None = None
    custom_name: str = "myCas"

    @property
    def id(self) -> str:
        s = f"{self.target}__{self.variants}__3ha{self.threeha}_5ha{self.fiveha}"
        s += "__ps" if self.phospho else "__nops"
        if self.extended:
            s += f"__ext{self.extended}"
        if self.custom_pam:
            s += f"__custom-{self.custom_pam}"
        return s


def build_matrix() -> list[Case]:
    cases: list[Case] = []
    for tgt in TARGETS:
        for vs in VARIANT_SETS:
            for ps in (False, True):
                cases.append(Case(tgt, vs, phospho=ps))
    # homology-arm variation (TOMM70 only)
    cases.append(Case("tomm70", threeha=30, fiveha=60))
    cases.append(Case("tomm70", threeha=100, fiveha=120, phospho=True))
    # extended search space
    for tgt in ("tomm70", "dirconf", "extonly", "revconf"):
        cases.append(Case(tgt, extended=50))
    cases.append(Case("extonly", variants="enas", extended=100))
    # A long 3'-arm runs past the 403-nt window for some extended-space hits; the legacy app
    # then fails with "subscript contains out-of-bounds indices" and shows nothing (D22).
    # Kept as a deliberate legacy-failure fixture (no table).
    cases.append(Case("tomm70", threeha=200))
    # extended + phosphorothioates: pins the direct* arm offset (+200 with PS, +203 without)
    for tgt in ("tomm70", "extonly"):
        cases.append(Case(tgt, extended=50, phospho=True))
    # no PAM in the 17-nt space at all: the legacy app builds the extended table through a
    # separate branch (app.R:4240-4332; divergence D21). Reachable once "extended" is applied.
    cases.append(Case("rand2", variants="lbtttv", extended=50))
    # user-defined variant. The legacy app validates the direct repeat but never uses it
    # (always the AsCas12a one, D11): a DR different from AsCas12a's makes that visible.
    # The 3-nt PAM exercises D10 (a 3-nt hit "fits" inside the 4-nt RATR motif).
    # Ticked together with LbCas12a (TTTV): "Other" alone crashes the legacy app (the
    # `tycv` slot stays unassigned, D14).
    other_dr = "UAAUUUCUACGGUUGUAGAU"
    cases.append(Case("tomm70", variants="lbtttv", custom_pam="HSCC", custom_dr=other_dr))
    cases.append(Case("tomm70", variants="lbtttv", custom_pam="ATA", custom_dr=other_dr))
    return cases


def restart_legacy(container: str, url: str, timeout: int = 90) -> None:
    """Fresh R process per case. The legacy app keeps results in globals (`<<-`) that
    leak between compute runs and between sessions, so a shared process makes outputs
    depend on run order. A restart makes every fixture deterministic."""
    subprocess.run(["docker", "restart", "-t", "0", container], check=True, capture_output=True)
    deadline = time.time() + timeout
    while time.time() < deadline:
        try:
            with urllib.request.urlopen(url, timeout=3) as r:  # noqa: S310
                if r.status == 200:
                    return
        except Exception:
            time.sleep(1)
    raise RuntimeError("legacy app did not come back up")


def _set_number(page, sel: str, value: int) -> None:
    page.fill(sel, str(value))
    page.press(sel, "Tab")


def run_case(page, case: Case, out: Path, screenshot: bool) -> dict:
    page.click("a[data-value='Online oligo design tool']")
    page.locator("input[name=inputmethod][value=Sequence]").check(force=True)
    page.fill("#inp_target", TARGETS[case.target])
    page.fill("#genename", case.target.upper())
    page.press("#genename", "Tab")

    want = set(VARIANT_SETS[case.variants])
    for v in ALL_VARIANTS:
        box = page.locator(f"input[name=inp_cpf][value={v}]")
        if box.is_checked() != (v in want):
            box.click(force=True)

    if case.custom_pam:
        page.locator("input[name=inp_cpf][value=Other]").click(force=True)
        page.fill("#inp_pam", case.custom_pam)
        page.fill("#inp_dr", case.custom_dr)
        page.fill("#inp_name", case.custom_name)
        page.press("#inp_name", "Tab")

    _set_number(page, "#fiveha", case.fiveha)
    _set_number(page, "#threeha", case.threeha)
    ps = page.locator("#phospho")
    if ps.is_checked() != case.phospho:
        ps.click(force=True)

    page.wait_for_timeout(500)
    page.click("#compute")
    meta: dict = {"case": asdict(case), "id": case.id}
    try:
        # With no PAM in the confined space there is no #cpf table, but the extended
        # search space can still be applied (app.R:4240-4332).
        page.wait_for_selector("#extended" if case.extended else "#cpf table",
                               state="visible" if case.extended else "attached", timeout=45000)
        page.wait_for_timeout(1500)
    except PWTimeout:
        meta["no_table"] = True
        meta["nextstep"] = page.inner_text("#nextstep")[:500]
        return meta

    if case.extended:
        page.locator("#extended").check(force=True)
        _set_number(page, "#inp_ext", case.extended)
        page.click("#inp_apply")
        page.wait_for_selector("#cpf table, #cpfe table", timeout=30000)
        page.wait_for_timeout(3000)

    out.mkdir(parents=True, exist_ok=True)
    for sel, name in (("#cpf", "cpf"), ("#cpff", "cpff"), ("#cpfe", "cpfe")):
        (out / f"{name}.html").write_text(page.inner_html(sel))

    methods = ["fueller"] if case.extended else ["fueller", "seamless"]
    for method in methods:
        page.locator(f"input[name=mamTagMethod][value={method}]").check(force=True)
        page.wait_for_timeout(2500)
        for kind in ("csv", "xlsx"):
            if not page.locator(f"#download{kind}").is_visible():
                meta.setdefault("hidden_downloads", []).append(f"{method}.{kind}")
                continue
            # A Shiny download URL is re-registered whenever its output re-renders; a click
            # racing that returns the app's HTML home page instead of the file. Detect and retry.
            dest = out / f"{method}.{kind}"
            for attempt in range(4):
                with page.expect_download(timeout=30000) as d:
                    page.click(f"#download{kind}")
                d.value.save_as(dest)
                if not dest.read_bytes()[:15].lower().startswith((b"<!doctype html", b"<html")):
                    break
                page.wait_for_timeout(2000 * (attempt + 1))
            else:
                raise RuntimeError(f"download {dest.name} kept returning HTML")
    if screenshot:
        page.screenshot(path=str(out / "page.png"), full_page=True)
    (out / "case.json").write_text(json.dumps(meta, indent=2))
    return meta


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--url", default="http://localhost:3838/")
    ap.add_argument("--only", default="")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--force", action="store_true", help="recapture existing cases")
    ap.add_argument("--container", default="pcrtag-legacy")
    ap.add_argument("--shard", default="0/1",
                    help="i/N: run only cases with index %% N == i (use one legacy "
                         "container per shard, each on its own --url/--container)")
    ap.add_argument("--no-restart", action="store_true",
                    help="reuse one R process (outputs then depend on run order!)")
    args = ap.parse_args()

    cases = [c for c in build_matrix() if args.only in c.id]
    si, sn = (int(x) for x in args.shard.split("/"))
    cases = [c for k, c in enumerate(cases) if k % sn == si]
    if args.limit:
        cases = cases[: args.limit]
    (GOLDEN).mkdir(parents=True, exist_ok=True)
    (GOLDEN / "targets.json").write_text(json.dumps(TARGETS, indent=1))

    failures = []
    with sync_playwright() as p:
        browser = p.chromium.launch(
            executable_path=CHROMIUM, args=["--no-sandbox"]
        )
        for i, case in enumerate(cases, 1):
            out = GOLDEN / case.id
            if (out / "case.json").exists() and not args.force:
                print(f"[{i}/{len(cases)}] skip {case.id}")
                continue
            if not args.no_restart:
                restart_legacy(args.container, args.url)
            ctx = browser.new_context(viewport={"width": 1600, "height": 1200},
                                      accept_downloads=True)
            page = ctx.new_page()
            page.goto(args.url)
            try:
                meta = run_case(page, case, out, screenshot=(case.id == "tomm70__all__3ha55_5ha90__nops"))
                flag = "NO-TABLE" if meta.get("no_table") else "ok"
                if meta.get("no_table"):
                    out.mkdir(parents=True, exist_ok=True)
                    (out / "case.json").write_text(json.dumps(meta, indent=2))
                print(f"[{i}/{len(cases)}] {flag} {case.id}", flush=True)
            except Exception as e:  # keep going; report at the end
                failures.append((case.id, repr(e)[:200]))
                print(f"[{i}/{len(cases)}] FAIL {case.id}: {e!r:.160}", flush=True)
                shutil.rmtree(out, ignore_errors=True)
            finally:
                ctx.close()
        browser.close()
    print(f"done: {len(cases) - len(failures)}/{len(cases)} ok")
    for cid, err in failures:
        print("  FAIL", cid, err)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
