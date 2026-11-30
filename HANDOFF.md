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

**Stack**: Python 3.11+ / FastAPI / Jinja2 / static JS, no database, no runtime
network except Ensembl REST. Deliberately modelled on the sibling project
`../cds-recoder` — copy its conventions for `deploy/Dockerfile`,
`deploy/*.service`, `Makefile`, and the lifespan-loads-static-data-once pattern in
`app/main.py`. Read those files before writing the equivalents here.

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
  recorded legacy output and are never regenerated. Open items (#1 `direct*` arm start,
  #12 `MCCC`) keep one documented behaviour until the lab decides.
- **Google Analytics: optional, OFF by default.** One setting,
  `PCRTAG_GA_MEASUREMENT_ID`, unset in the shipped config. Unset ⇒ no `gtag.js`
  tag, no third-party request, no cookie. The GA4 snippet to preserve is
  `../mammalian_PCR_tagging_oligo_design_tool/google-analytics.html`; the custom
  event hooks to port (currently dead code) are in `google-analytics.js`.
- **Disqus is dropped** (already disabled in the legacy app; points at the dead
  `genetagging.com`; third-party ad-tech tracking). Replace with the Impressum
  contact address + a "Report an issue" link to the GitHub repo.
- **Offline fallback replaces the "Local" mode.** No Bioconductor, no AnnotationHub.
  `pipeline/build_flanks.py` precomputes the 403-nt window around every annotated
  stop codon per species from the Ensembl FTP GTF + genome FASTA, stored 2-bit
  packed (`app/sequence.py` has the codec). Species: **human, mouse, rat,
  zebrafish, fly**, listed in `pipeline/species.toml` (one line each — the
  `../cds-recoder/pipeline/organisms.toml` pattern). Est. ~34 MB total.
  Failover is **automatic**; the result states which source answered and which
  Ensembl release it came from.
- **Out of scope** for this rebuild (both from the new manuscript, add later):
  `pMaCTag-2A-*` template cassettes, and a 5'-biotin modification toggle.

## Environment facts

- Reachable: `rest.ensembl.org`, `p3m.dev`, `bioconductor.org`, Docker Hub.
  Blocked: `cloud.r-project.org` (use p3m.dev for CRAN).
- `docker` works. R is **not** installed locally — the legacy app only runs in the
  reference container.
- The legacy repo is a sibling directory: `../mammalian_PCR_tagging_oligo_design_tool`.

## Done so far (all committed; `make test` = 224 passing)

**Oracle + fixtures.** `reference/Dockerfile` runs the legacy app (ubuntu apt R 4.3.3 -
CRAN is firewalled here; documented deviation). `reference/capture.py` drives it with
Playwright + `/usr/bin/chromium`, restarting the container per case (the legacy keeps
results in `<<-` globals, so outputs otherwise depend on run order) and retrying when a
Shiny download race returns the HTML home page. `tests/fixtures/golden/` holds 65 cases
(3.9 MB): CSV + XLSX for standard and seamless, `cpf/cpfe/cpff.html` and one screenshot
as UI reference. Shard over N containers with `--shard i/N --container C --url U`.

**Core (pure Python, no HTML):** `sequence.py` (IUPAC, revcomp, 2-bit codec, `iupac_fits`),
`variants.py` + `data/cas12a_variants.json` (14-slot cascade), `pam.py` (4 windows, hit
table, distance/sort formulas), `crrna.py` (spacer, 4-rule ranking), `attribution.py` +
`data/attribution_rules.json` (36 ordered rules, last wins), `oligos.py` (M1, M2, M2*, M3,
M4, phosphorothioates), `design.py` (`Request` -> `Design`), `export.py` (CSV + XLSX).
There is no legacy mode: fixed defects stay fixed.

**Oracle gate:** `tests/test_parity.py` compares CSV and XLSX with the golden fixtures for
every captured case (standard and seamless, +/- phosphorothioates, +/- extended space,
extended-only, custom PAM + direct repeat). Every difference must be claimed by a
registered divergence in `tests/divergences.py` (D1, D7, D8, D11, D16, D17); per-id row
totals are pinned, so any other change fails. 24 of 51 cases are byte-identical.
`tests/test_divergences.py` proves each fix on its own terms; `tests/test_attribution.py`
exhaustively checks the rule table (no dead rule, Lb slots always get the Lb repeat).
`make findings` prints the numbers for the report.

**Ensembl:** `ensembl.py` - REST-only (`/lookup/id` + `/sequence/region`), typed errors,
retry/429 handling, offline mock tests + one `-m network` test that reproduces the legacy
TOMM70 example exactly. `Translation.start/end` INCLUDE the STOP codon; window is
`[S-200, S+202]` (minus) / `[E-202, E+200]` (plus); the code asserts a stop codon sits at
201-203. The Ensembl gene lookup is ~19 s; gene symbol is derived from the transcript
`display_name` instead.

## Findings that cost time (read before touching ranking or the oracle)

- **Ranking has a hidden fourth rule in the legacy HTML-rendering code**
  (`app.R:3111-3557`): a `reverse*` hit whose crRNA ends within 1 nt of the STOP codon is
  penalised +1. Now explicit in `crrna.stop_gap`. It was found by instrumenting a patched
  copy of `app.R` in a scratch container (`message()` at the sort) - that technique, plus
  running extracted legacy statements with `docker exec ... Rscript`, is far faster than
  inferring from the UI. Do the same for anything else that disagrees.
- `rvei` (extended size) defaults to **50**, so extended windows are always computed.
- With no confined hit the legacy takes a different branch (extended-only, `app.R:4240+`)
  and shows no `#cpf` table, but the extended box still works and the downloads appear; the
  capture waits for `#extended` instead of `#cpf table`. Pinned (D21). Its workbook has no
  empty `17 nt search space` sheet.
- The legacy app crashes with `Other` ticked alone (same cause as `enAsCas12a` alone, D14);
  the custom-PAM fixtures tick LbCas12a (TTTV) too.

## Next steps

1. **Awaiting the lab** (no work until they decide) - #1 `direct*` arm start (+200 in use)
   and #12 `MCCC` enzyme/direct repeat; evidence in `BUGFIX-LOG.md`.
2. `annotate.py` - typed segments (`pam`, `spacer`, `stop`, `cleavage`, `homology`) for the
   duplex figure; colours/legend follow the old app (`app.R:2283-3630`, `appelements.R`).
3. `api.py` + `main.py` (FastAPI, modelled on `../cds-recoder/app/main.py`): `/api/design`,
   `/api/target/{id}`, `/api/export.{csv,xlsx}`. Sync `def` endpoints (httpx is sync).
4. **Fallback:** `pipeline/build_flanks.py`, `pipeline/species.toml`, `app/localdb.py`;
   automatic failover on `EnsemblUnavailable`, result labelled with source + release.
   Reachable from here: `rest.ensembl.org`; `ftp.ensembl.org` returned 404 on the
   directory index probe - check the real GTF/FASTA paths before relying on it.
5. Frontend (`static/`): five live tabs, responsive, prose/figures from `appelements.R`
   and `www/` (drop the 5 unreferenced assets); optional GA behind
   `PCRTAG_GA_MEASUREMENT_ID` (off by default); no Disqus.
6. `deploy/` (Dockerfile, systemd, nginx), README, `make test` in CI.
7. Pin divergence #21 (extended-only branch) with a fixture; add custom-PAM and
   multi-variant-conflict cases (#7, #8) to the capture matrix before changing them.

## Working agreements

- Pure functions in `app/*.py`; no HTML in the computation layer. The single worst
  property of the legacy code is that the oligo and its coloured markup were the
  same string, which is why the CSV and the display drifted apart.
- Encode design rules as **data** (`data/cas12a_variants.json`), not as `if/elif`
  chains. The legacy app spent ~570 lines on what is a lookup table.
- Every claim about legacy behaviour in a commit message or comment cites a line
  number in `app.R`.
