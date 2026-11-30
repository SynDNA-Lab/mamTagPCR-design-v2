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

## Done so far

- Project skeleton: `app/ data/ static/ pipeline/ reference/ tests/ deploy/`,
  `pyproject.toml`, `Makefile` (targets: `dev test run flanks reference-up capture`),
  `LICENSE` (GPL-3, carried over), `.gitignore`. `git init` done, nothing committed.
- `SPEC-legacy.md` — the full reverse-engineering writeup. **This is the expensive
  artifact; trust it over re-reading `app.R`.**
- `app/sequence.py` — complete and smoke-tested: IUPAC matching with overlapping
  matches (`find_all`, `count_matches`), `reverse_complement`, `complement`,
  `to_rna`, `clean_sequence`/`validate_*`, and the 2-bit codec. Replaces Biostrings.
- `data/_extracted_rules.json` — machine-readable crRNA construction rules, ranking
  rules and the ~36-row variant→direct-repeat attribution table, extracted from
  `app.R:1408-2086`. **Verify it against the source before trusting it**; it was
  produced by an automated extraction pass.

## Next steps

1. **Tests for `app/sequence.py`** (`tests/test_sequence.py`) — none exist yet.
   IUPAC edge cases, overlapping matches, 2-bit round-trip, rejection of ambiguous
   targets.
2. **`reference/Dockerfile` + `reference/capture.py`** — Phase 1 of the plan, and
   the thing everything downstream depends on. Pin R 4.4.2 + Bioconductor 3.20 from
   the legacy `manifest.json` (install from p3m.dev), serve the unmodified legacy app
   on `:3838`, drive it with Playwright across the matrix described in the plan, and
   save CSV/XLSX into `tests/fixtures/golden/` (plus screenshots as redesign
   reference, not assertions). Commit the fixtures — they must outlive the container.
3. **`app/variants.py` + `data/cas12a_variants.json`** — encode the cascade table in
   `SPEC-legacy.md` as data. The ordering rule matters: slot-major within window,
   then window-major, because row order is positionally joined.
4. **`app/pam.py`** — the four search windows, using the offsets table in
   `SPEC-legacy.md`.
5. **`app/crrna.py`**, **`app/oligos.py`** — then parity-test against the golden
   fixtures. Get byte parity before touching any UI.
6. Then `annotate.py` (typed segments, no HTML), `ensembl.py` + `localdb.py`,
   the frontend, and `deploy/`.

## Working agreements

- Pure functions in `app/*.py`; no HTML in the computation layer. The single worst
  property of the legacy code is that the oligo and its coloured markup were the
  same string, which is why the CSV and the display drifted apart.
- Encode design rules as **data** (`data/cas12a_variants.json`), not as `if/elif`
  chains. The legacy app spent ~570 lines on what is a lookup table.
- Every claim about legacy behaviour in a commit message or comment cites a line
  number in `app.R`.
