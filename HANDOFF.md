# Handoff — state of the rewrite

Read in this order: **this file** → `SPEC-legacy.md` (legacy semantics, all
reverse-engineered facts) → an approved rewrite plan, kept outside this repository.

## What this project is

A ground-up rewrite of the mammalian PCR tagging oligo design tool
(`pcr-tagging.com`, the tool behind Fueller et al. 2020 JCB `10.1083/jcb.201910210`
and the Lou et al. seamless-tagging manuscript). The old app is a 4,931-line Shiny
app in `../mammalian_PCR_tagging_oligo_design_tool` — unmaintainable and painful to
deploy (118 pinned packages, 34 Bioconductor). It stays untouched; it is the
reference oracle.

**Stack**: a purely static site. HTML/CSS/ES modules in `static/`; the design core is JavaScript
(`static/core/`), run in the browser and by the test gate under Node; Python is only build tooling
(`pipeline/`) and the pytest harness. No server process, no database. `master` is this build: the
earlier FastAPI application was dropped when `static-build` was merged into it (2026-12-23, merge
`8c22db9`), so the oligos are produced by exactly one implementation (the legacy app's worst defect
was building each oligo twice, in two places). The FastAPI code stays reachable in history up to
`8ae6858`.

## Decisions already made (do not relitigate)

- **Fidelity is asymmetric.** Oligo sequences and the CSV/XLSX downloads must match the
  legacy app except where a legacy defect is fixed; every such difference is registered
  in `tests/divergences.py` and logged in `BUGFIX-LOG.md`. The UI is a clean responsive rebuild
  *guided* by the old one — same prose, figures and workflow, not the same pixels.
  Do not reproduce `splitLayout(cellWidths = c(1200, 750))` or `width = 3000px`.
- **Legacy bugs are fixed properly. Never reproduce a defect and never add a flag or
  mode that does** (lab decision, 2026-11-30). Every fix is protocolled in
  `BUGFIX-LOG.md` (evidence, blast radius, tests) for the bug-fix report written after
  the rebuild; `CHANGELOG-divergences.md` is the index. The golden fixtures are the
  recorded legacy output and are never regenerated. Both former open items are decided (2026-12-23) and
  neither needed a code change: #1 the `direct*` 3'-arm starts at **+200**, abutting the protospacer,
  and #12 `MCCC` is an **AsCas12a** PAM. The affected golden rows stay registered divergences.
- **Google Analytics: optional, OFF by default.** One setting,
  `ga_measurement_id` in `static/config.json`, `null` as shipped. Unset ⇒ no `gtag.js`
  tag, no third-party request, no cookie. The event hooks are `data-track` attributes in the
  page, inert while it is unset. Do not enable it without a consent mechanism (README "Privacy statement").
- **Disqus is dropped** (already disabled in the legacy app; points at the dead
  `genetagging.com`; third-party ad-tech tracking). Replaced by the
  contact address in the page. The planned "Report an issue" link to the GitHub repo is **not
  built**: no repository URL is known yet (see Next steps).
- **Offline fallback replaces the "Local" mode.** No Bioconductor, no AnnotationHub.
  `pipeline/build_flanks.py` precomputes the 403-nt window around every annotated
  stop codon per species from the Ensembl FTP GTF + genome FASTA, stored 2-bit
  packed (codec in `static/core/sequence.js`). Species: **human, mouse, rat,
  zebrafish, fly**, listed in `pipeline/species.toml` (one block each). Measured, Ensembl
  116: 547,065 transcripts (all isoforms), 68 MB, read with two range requests per lookup
  (see "Offline tables" below). Failover is
  **automatic**; the result states which source answered and which Ensembl release.
  Windows were checked against live REST: 75/75 random transcripts identical (15 per species).
- **Out of scope** for this rebuild (both from the new manuscript, add later):
  `pMaCTag-2A-*` template cassettes, and a 5'-biotin modification toggle.

## Environment facts

- Reachable: `rest.ensembl.org`, `p3m.dev`, `bioconductor.org`, Docker Hub.
  Blocked: `cloud.r-project.org` (use p3m.dev for CRAN).
- `docker` works. R is **not** installed locally — the legacy app only runs in the
  reference container.
- The legacy repo is a sibling directory: `../mammalian_PCR_tagging_oligo_design_tool`.
- `ftp.ensembl.org` is reachable: `pub/release-N/gtf/<species>/` and `.../fasta/<species>/dna/`
  (`current_gtf` 404s). `make flanks` downloads into `pipeline/cache` (gitignored).

## State of the project

All committed on `master`; `make test` = 357 passed, 14 skipped by design
(2026-12-23; the skips are the seamless export, which has no extended layout).

**The port.** `static/core/*.js` is a line-for-line port of the Python core (~990 lines). It was
validated before the Python was deleted: 400 random requests (random targets with planted PAMs, random
variant sets, arm lengths, phosphorothioates, extension sizes, custom variants) compared on the design
JSON, the CSV and the XLSX cells of both methods with and without the extended layout, plus all 9,776
reachable attribution inputs: **0 differences**. After that the oracle gate itself was pointed at the JS
core and passes unchanged (D1 57, D7 22, D11 4, D16 2, D17 25; 24 of 51 cases byte-identical).

**Tests.** `tests/jscore.py` keeps one `node tools/design.mjs` process open and answers JSON requests, so
the oracle gate (`test_parity.py`), the divergence registry and `test_divergences.py` drive the exact
code the page runs. `tests/js/*.test.mjs` (Node's built-in runner, run from `tests/test_js.py`) cover the
Ensembl client, the range-request reader, the bundled-first decision, the API layer, the exhaustive
attribution table and an independent unzip of the XLSX package. `tests/test_flanks_format.py` has Python
write the tables and JavaScript read them back. `tests/test_ui.py` (Chromium) serves a temporary copy of
`static/` with `tools/serve.py`, intercepts Ensembl in the browser and asserts, among other things, that a
current bundled table answers with exactly two range requests and no REST lookup.

**Offline tables.** `pipeline/build_flanks.py` -> `static/flanks/` (gitignored): per species `*.keys`
(8 B/transcript) + `*.rec` (121 B: 101-byte window + 20-byte gene name) + `index.json` (every 1024th key).
Measured on Ensembl 116: 547,065 transcripts, 68 MB. A lookup is two range requests (8,192 + 121
bytes); 20,000 random lookups matched the Python reader exactly, absent ids are clean misses.

**Deployment.** `deploy/nginx-static.conf` (heavily commented: gzip must be off for `flanks/` or ranges
silently degrade to whole-file downloads), `deploy/Dockerfile` (nginx), `tools/check_deploy.mjs`
(`make check-deploy URL=...`). The image was built and run: all 16 checks pass on real nginx, and in a
browser against it all five species resolve in ~65 ms with only `/info/data` going to Ensembl. The check
also caught a real bug on first run: `static/style.css` had mode 0600 and nginx answered 403, so the
Dockerfile now does `chmod -R a+rX`.

**What changed against the FastAPI version** (history up to `8ae6858`). No `/api`: the page calls the core directly (`designJson`,
`exportFile`, `lookupTarget`). XLSX is written in the browser by `core/xlsx.js` (a minimal OOXML + ZIP
writer using `CompressionStream`). Ensembl is called with plain GETs (content type in the query string)
so no CORS preflight; `Retry-After` is unreadable from JS, so 429 back-off is a fixed schedule. Analytics
are enabled via `static/config.json` instead of an environment variable. Scripted use moves from HTTP to
`node tools/design.mjs`.

**Transcript source setting.** `static/config.json` has `transcript_source`: `"auto"` (default,
bundled table first when it is the current Ensembl release) or `"ensembl-first"` (REST first, bundled table
only on an outage; implemented in `core/target.js` by skipping the bundled-first branch, reusing the
existing outage fallback). The config promise is awaited before a lookup, so the first lookup cannot
race the setting.

**Template list PDF.** Generated from `static/data/templates.json` by `tools/make_template_list.py`
(`make template-list`); guarded by `tests/test_template_list.py`. The legacy PDF was LaTeX with no source
anywhere and a misaligned page-2 header (BUGFIX-LOG D24).

**Colouring and annotations (legacy parity).** Oligo parts are typed segments (`core/segments.js`: M1, M2,
M2*, M3, M4, tiled exactly over the string incl. phosphorothioate `*`; JSON fields `segments`, `m1.segments`,
`seamless_fixed`) that the page colours with the legacy palette (`--c-*` tokens), with a colour key line above
each table. STEP 1 shows the legacy 57-nt window (10 + 17 + STOP + 17 + 10) with the +/-17 nt PAM window in
teal on both strands (the legacy app coloured the downstream 17 nt only on the reverse strand; the schema
`searchspace_c.png` shows both, so that inconsistency is not reproduced); the extended search space is shown in
violet-red with `searchspace_e.png`. The selected-oligo diagram is a sticky bottom panel built from character
rows on a 1ch CSS grid (bars for the 5'/3' arm, arrow rows, strands) so nothing can be clipped: the previous
version drew the cut arrows with absolutely positioned pseudo-elements inside an `overflow:auto` box, which
clipped them, and its window excluded the 5' arm (`annotate.view` now includes both arms). Each strand is drawn with a one-character gap exactly at its own cut, with that strand's arrow in the gap
(top strand ▼ at the left cut, bottom strand ▲ at the right cut), so the strands are offset by one column
across the 5-nt overhang and line up again outside it; an earlier version put the gaps at the other strand's
cut, which looked wrong against the arrows. The homology arms are shaded behind the nucleotides on both
strands (grid items overlapping in one row, so PAM/target colours are untouched) and drawn as labelled bars.
The selected-oligo box is titled "Oligo-dependent search space targeting – Selected oligo: <oligo name>". Its two bar rows carry the
arm labels ("5'HA 90 nt", "3'HA 55 nt (M3)") in the same fixed right-hand column as "- direct strand" /
"- reverse strand": one width in every row, opaque, never wrapping, always in view, so nothing slides over a label
(an earlier version labelled the bars with per-bar sticky labels, which behaved differently for the long 5' arm
and the short 3' arm). All three strand displays (STEP 1, the extended search space, the selected oligo) carry 5'/3' marks at the
left and "- direct strand" / "- reverse strand" labels at the right; both stay in view (sticky) when the box
is scrolled. The stop codon is bold and red on both strands of the selected-oligo diagram, also where it overlaps
PAM or target.

**Invalid extended search size.** The size must be a whole number from 1 to 100. Otherwise the computation is
aborted with a message below the field, while the field and the last valid results stay up (dimmed, downloads
disabled). The field lives inside `#results`, so hiding the results would also hide the field to be corrected.

## Next steps

1. **No oligo question is open.** #1 (`direct*` arm start: +200) and #12 (`MCCC`: AsCas12a) were decided
   on 2026-12-23; evidence in `BUGFIX-LOG.md`. Item 4 below still needs a lab decision.
2. **Decided — `master` is the static build** (merge `8c22db9`, 2026-12-23). It is simpler to host and
   cannot go down with an app server; the cost is that the visitor's browser talks to Ensembl and the
   HTTP API is gone. Both versions passed the same oracle gate. `static-build` still points at the same
   tree and can be deleted.
3. Before go-live:
   - Privacy statement (Impressum & Privacy tab, EN/DE): a draft. The university DPO must review it and the 8
     `<mark class="todo">` placeholders must be filled (`make check-release` fails until then);
     `tests/test_privacy_statement.py` asserts the count of 8, so change that test at the same time.
   - Git: no remote is configured in this clone. Push to the final repository, let CI run, add the
     "Report an issue" link. The history was rewritten before any publication (2026-12-23): one author
     identity, no local absolute paths, `.DS_Store` blobs dropped. Nothing here has ever been pushed, so
     no force-push is involved.
   - Check the external links (template list, About) from a normal network; the build sandbox gets 403s.
   - Deploy with `flanks/` or without, install the nginx and logrotate configuration (README "Logging and usage
     statistics (nginx)"), set the real `server_name` and HTTPS (the shipped config is port 80 with an example host), then run `make check-deploy URL=...` against the real host.
   - Analytics stay off unless a consent mechanism is added. The About tab is done (v2 entry, 02.12.2026).
4. **Seamless + extended search space stays out** (decision, 2026-12-23). The legacy app meant to exclude
   it too (`app.R:3920`, "extended search not desired for seamless tagging"; `appUI.R:553`, "TODO: exclude
   for seamless???"), but it only hid the panel: the stacked table at `4517` survives a method switch, so
   the seamless downloads could still emit M2*/M3 rows for extended-space sites, with one M3 taken from the
   first row. BUGFIX-LOG D25 has the mechanism and the evidence (read from the source, not reproduced in
   the running app). Here it is structural: `core/export.js seamlessRecords` reads `d.confined` only,
   `api.exportFile` ignores `extended` for seamless, `app.js` hides the extension control, and
   `tests/js/api.test.mjs` pins it.
   **To implement it later**, M3 must be reported per site rather than once per table: confined sites all
   share one 3'-arm (it starts at 204 wherever the PAM is), extended sites are each anchored at their own
   cut. That changes the oligo set a user orders, so it needs a lab decision first.
5. Out of scope, later: `pMaCTag-2A-*` cassettes and the 5'-biotin toggle.

## Working agreements

- Pure functions in `static/core/*.js`; no DOM in the computation layer. The single worst
  property of the legacy code is that the oligo and its coloured markup were the
  same string, which is why the CSV and the display drifted apart.
- Encode design rules as **data** (`static/data/cas12a_variants.json`), not as `if/elif`
  chains. The legacy app spent ~570 lines on what is a lookup table.
- Every claim about legacy behaviour in a commit message or comment cites a line
  number in `app.R`.
