# Divergences from the legacy Shiny app

One line per place where this tool differs from `mammalian_PCR_tagging_oligo_design_tool` (the
Shiny app behind pcr-tagging.com). The evidence, root causes and blast radius are in
**`BUGFIX-LOG.md`**; this is the index.

Policy (lab decision, 2026-11-30): defects are **fixed properly**; nothing reproduces a legacy
defect and there is no switch for it. The golden fixtures (`tests/fixtures/golden/`) are the
recorded legacy output and are never regenerated; `tests/divergences.py` explains every
difference from them, so an unexplained difference fails the build.

Status: **fixed** = legacy behaviour removed; **open** = decision pending, one documented
behaviour in use; **kept** = legacy behaviour is right and is now explicit.
Legacy line numbers refer to `app.R` unless noted; details in `SPEC-legacy.md`.

| # | Defect | Legacy | New | Status |
|---|---|---|---|---|
| 1 | `direct*` M2 3'-arm offset inconsistent: +200 (HTML 2185; CSV with phosphorothioates 3677) vs +203 (CSV without, 3701) | one behaviour, +200 (arm abuts the protospacer), for every output; lab decision 2026-12-23 | **fixed** (57 golden rows); see BUGFIX-LOG D1 |
| 2 | `csvoutput <- csvoutput[-c(n+1..n+3),]` inside the per-row loop (3765) | re-executed every iteration | removed (no-op by construction) | fixed |
| 3 | `mod_outtable_seamless(data)` ignores its argument (4811) | reads `rvoc$data` from closure | pure function of the design | fixed |
| 4 | Download filenames evaluated eagerly (4843, 4855) | captured at observer-run time | computed at request time | fixed |
| 5 | Dangling outputs: `offtarget`, `report` referenced, never assigned; `forwardoligo`, `drlink`, `fdrlink`, `nopam`, `targetsequence` assigned, never shown | dead | dropped | fixed |
| 6 | "Local" mode pinned to EnsDb `AH69187` (~Ensembl 94) while REST is live | same ID, different sequence, nothing on screen says so | bundled flank table is versioned; result states source + Ensembl release | **fixed** |
| 7 | Line 1853 `TTTV→enAsCas12a` lacks the `cpf == "As_TTTV"` guard | guard added: Lb-slot hits keep their Lb name and Lb direct repeat; duplicate `enAsCas12a` rows disappear | **fixed** |
| 8 | Line 1976 `TATV→enAsCas12a` lacks the `cpf == "As_TATV"` guard | guard added | **fixed** (not in golden matrix; unit-tested) |
| 9 | Line 1498 unreachable; line 1573 (`TCCV`) has no checkbox test | 1498 removed (dead over all 9,392 reachable inputs); 1573 kept (correct where it fires) | **fixed** / **kept** |
| 10 | Custom PAM length not validated (1041): 5-nt PAM aborts the result; 3-nt PAM "fits" inside `MCCC`/`RATR` and collects the +3 penalty | PAMs are compared whole; custom PAM validated as IUPAC | **fixed** |
| 11 | `Other` always gets the AsCas12a direct repeat; the user's own (`rvdr$data`) is never read (2045-2048) | the entered repeat is used; validated `ACGU`, > 10 nt | **fixed** |
| 12 | Line 1916: `MCCC` gets the AsCas12a DR although `appelements.R:3-20` lists it as an LbCas12a PAM | unchanged (As DR): `MCCC` is an AsCas12a PAM (lab decision, 2026-12-23); the legacy table row was the error | **kept** |
| 13 | `fixed = F > 0` typo (2038); `paste(rvname$data, sep="_")` no-op (2042) | accidentally correct | cleaned | fixed |
| 14 | `tycv` slot has no final `else` (1124-1146) | fresh process: `object 'tycv' not found`, no table, no message. Long-running process: **stale hits from the previous compute of any session** | empty slot yields no hits | fixed — e.g. `enAsCas12a` alone now works |
| 15 | Results stored via `<<-` globals (`sortedallpam`, `csvoutputr`, `revreport`) | shared across concurrent sessions | request-scoped | fixed |
| 16 | M1 length counts phosphorothioate `*` in the extended CSV (4209) and XLSX `Forward oligo` sheet (3818-3828) | stars never counted | **fixed** |
| 17 | `AAAA` Pol III check never inspects the direct repeat (1452): `dr[i]` is still the placeholder `"dr"` | `AAAA` anywhere in spacer + repeat (incl. the junction) is penalised; the leading `AAAAAA` is the intended terminator | **fixed** — the top-ranked oligo is never affected |
| 19 | **Undocumented ranking rule hidden in the HTML-rendering code** (3111-3557) | ten `reverse*` display branches each do `oligorank[i] <- oligorank[i] + 1` when the crRNA ends within 1 nt of the STOP codon or overlaps it (`(ext-start)-(len(PAM)+len(spacer)) <= 1`). Ranking therefore depends on which drawing branch runs, and is invisible in the ranking section (1452-1466) | made an explicit rule in `crrna.rank` / `crrna.stop_gap`; behaviour unchanged | **kept** (scientifically sensible: the cleavage site is too close to the insertion site). Found only because the extended-table order disagreed with the oracle |
| 20 | Seamless XLSX splits sheets by regex on the name (`M2\*_\|M3_` / `M1_\|M4`, 4861) | a gene whose name merely contains `M4` lands on both sheets | split by oligo type | fixed |
| 21 | Extended-only results (no PAM in the 17-nt space) take a separate branch (4240-4332) | pinned by `rand2__lbtttv…__ext50`; the legacy workbook has no empty `17 nt search space` sheet and the new one matches | **fixed** (pinned) |
| 22 | A 3'-arm running past the 403-nt window (extended-space sites, arm ≥ ~100-150 nt) aborts the whole result with an out-of-bounds error and no message | affected sites are returned as `skipped` with the available room; the others are shown | **fixed** |
| 23 | Nothing checks that positions 201-203 are a STOP codon (725-731 check length and alphabet only) | the API returns a non-blocking warning | **fixed** |
| 24 | Template list PDF: page-2 header shifted one column left; "S-Tag" vs "S-tag"; no source in the repository | regenerated from `templates.json` (`make template-list`), guarded by `tests/test_template_list.py` | **fixed** |
| 25 | Seamless + extended search space: the panel is hidden on method switch (3919-3921) but `input$extended` and the stacked table (4517) survive, so the seamless downloads (4847, 4860) can emit M2*/M3 rows for extended-space sites with a single M3 taken from the first row (4831) | excluded by construction: the seamless export reads the confined table only | **fixed** — lab decision 2026-12-23; see BUGFIX-LOG D25 |
| 18 | Reproduction environment | legacy deployed on R 4.4.2 / Bioc 3.20 | oracle image uses Ubuntu apt R 4.3.3 / Biostrings 2.70 (CRAN is firewalled in the build sandbox) | note |
