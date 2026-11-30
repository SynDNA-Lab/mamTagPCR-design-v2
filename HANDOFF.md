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

- **Fidelity is asymmetric.** Oligo sequences and the CSV/XLSX downloads must be
  **byte-identical** to the legacy app. The UI is a clean responsive rebuild
  *guided* by the old one — same prose, figures and workflow, not the same pixels.
  Do not reproduce `splitLayout(cellWidths = c(1200, 750))` or `width = 3000px`.
- **Legacy bugs get fixed** where the papers are unambiguous, and **every** fix is
  written up in `CHANGELOG-divergences.md` with both sequences, the legacy line
  numbers and the rule that decided it. Six known defects are listed at the end of
  `SPEC-legacy.md`. Never silently change an output.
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
`Request.legacy_quirks=True` reproduces known defects bit-for-bit; default is corrected.

**Parity:** CSV byte-identical and XLSX cell-identical to the oracle for every captured case,
standard and seamless, +/- phosphorothioates, +/- extended space.
`tests/test_divergences.py` documents each deliberate difference.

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
  and shows no `#cpf` table. Not yet pinned - divergence #21.

## Next steps

1. **Decisions needed from the lab** - see the end of `CHANGELOG-divergences.md` (#1 is
   the important one: `direct*` arm offset, evidence in `tests/test_divergences.py`).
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
