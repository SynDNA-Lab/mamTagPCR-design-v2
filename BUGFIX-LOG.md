# Bug-fix log — legacy Shiny app vs. this rewrite

The raw material for the bug-fix report. One entry per finding in the legacy app
(`mammalian_PCR_tagging_oligo_design_tool`, the version running at pcr-tagging.com), what was
wrong, who is affected, and what the rewrite does about it. `CHANGELOG-divergences.md` is the
one-line index; this file carries the evidence.

**Policy (lab decision, 2026-11-30).** Defects are fixed properly. There is no flag or mode that
reproduces a legacy defect, anywhere in the project. The golden fixtures in
`tests/fixtures/golden/` are the recorded output of the legacy app and are never regenerated;
`tests/divergences.py` is the registry that explains every difference from them, so an
unexplained difference fails the build. All numbers below come from `make findings`.

**Footprint over the golden matrix** (51 cases with a legacy table, 562 table rows, standard CSV):
24 cases are byte-identical to the legacy output; every other difference is claimed by one of the
ids below. No row appears or disappears — only the content of existing rows changes.

| id | status | rows explained | cases |
|---|---|---|---|
| D1 | fixed (lab decision, 2026-12-23) | 57 | 5 |
| D7 | fixed | 22 | 12 |
| D8 | fixed (not in golden matrix; unit-tested) | 0 | 0 |
| D11 | fixed | 4 | 2 |
| D16 | fixed | 2 | 2 |
| D17 | fixed | 25 | 13 |
| D25 | fixed by construction (lab decision, 2026-12-23) | — | — |
| D12 | kept (lab decision, 2026-12-23; no code change) | — | — |

Status legend: *fixed* = legacy behaviour removed; *open* = decision outstanding, the code has one
documented behaviour and no switch; *kept* = legacy behaviour is right and now explicit;
*rewrite* = disappears by construction, no output effect.

---

## Fixed findings that change output

### D7 — LbCas12a hits relabelled `enAsCas12a` (`app.R:1853`)
- **Decision:** fix (add the slot guard). 2026-11-30.
- **Root cause:** the sibling rule at 1838 tests `sortedallpam$cpf[i] == "As_TTTV"`; this rule tests
  only which boxes are ticked. A hit found by an **Lb** slot whose PAM also fits `TTTV` (e.g. `TTTC`,
  `TTTA`) is therefore renamed `enAsCas12a` and given the AsCas12a direct repeat.
- **Trigger:** `LbCas12a (TTTV)` or `LbCas12a (TYCV)` ticked together with `enAsCas12a`, and no
  `AsCpf1_*` variant ticked. Not triggered by `enAsCas12a` alone or by the full variant set.
- **Observable effect:** the LbCas12a row for those sites is missing, and the same site is listed twice
  as `enAsCas12a` (once from the Lb slot, once from the `As_TTTV` slot) with identical sequences
  (5 duplicated sites for TOMM70 with `LbCpf1_TTTV` + `enAsCas12a`). **Not** a non-functional oligo:
  en-As is an As-family enzyme and uses the As repeat, so each surviving row is self-consistent.
- **Blast radius:** 22 rows in 12 golden cases. Rows changed by selection, measured over the 7 targets
  before the legacy switch was removed: `LbCpf1_TTTV`+`enAsCas12a` 24/120; `LbCpf1_TYCV`+`enAsCas12a`
  24/147; `enAsCas12a` alone 0/96; full set 0/264.
- **Example:** `M2_DIRCONF_enAsCas12a`, 119 nt, As repeat → `M2_DIRCONF_LbCas12a_TTTV`, 120 nt, Lb
  repeat (`ATCTACACTTAGTAGAAATTA`); crRNA column and Cas12a column change with it.
- **Fix:** rule now requires `slot == "As_TTTV"` (`data/attribution_rules.json`).
- **Tests:** `test_d7_*`, `test_lb_slots_never_get_the_as_direct_repeat_or_vice_versa`,
  registry id `D7`.
- **Report sentence:** *Selecting LbCas12a together with enAsCas12a silently replaced LbCas12a entries
  with duplicate enAsCas12a entries; both enzymes' sites are now listed under their own name and
  direct repeat.*

### D8 — same defect for `TATV` (`app.R:1976`)
- **Decision:** fix. 2026-11-30. Same root cause, guard `slot == "As_TATV"`.
- **Trigger:** `impLbCas12a` + `enAsCas12a` (no `AsCpf1_TATV`): `Lb_TAYV` / `Lb_TRTV` rows with `TATA`
  become `enAsCas12a`. Measured 42/209 rows for that selection.
- **Golden matrix:** not exercised (no such variant set was captured); covered by `test_d8_*` and the
  exhaustive attribution test.

### D11 — user-entered direct repeat ignored (`app.R:2036-2048`)
- **Decision:** fix (use the user's repeat). 2026-11-30.
- **Root cause:** the UI collects `inp_dr`, validates it (RNA alphabet, > 10 nt) and the "Other" rule then
  hard-codes the AsCas12a repeat; `rvdr$data` is never read.
- **Observable effect:** every oligo for a user-defined Cas12a carried the AsCas12a repeat regardless of
  what the user typed.
- **Blast radius:** every "Other" row (4 rows in the 2 golden custom cases).
- **Fix:** the entered repeat (crRNA orientation, RNA 5'→3', as in the table) is reverse-complemented into
  the oligo. Validation narrowed to `ACGU` — legacy accepted ambiguity codes and gap characters
  (`M R W S Y K V H D B N - + .`) that cannot be synthesised.
- **Tests:** `test_d11_*`; registry id `D11`.
- **Report sentence:** *The direct repeat typed for a user-defined Cas12a is now used in the oligo; before,
  the AsCas12a repeat was always written.*

### D17 — `AAAA` terminator not checked at the spacer / direct-repeat junction (`app.R:1452`)
- **Decision:** fix. 2026-11-30.
- **Root cause:** `grepl("AAAA", paste0(crRNAs[i], dr[i]))` was meant to test spacer + repeat, but `dr[i]`
  is still the placeholder `"dr"` at that point (the real repeat is assigned later, 1483-2051), so only
  the spacer was checked.
- **Why it matters:** M2 reads `AAAAAA + spacer + repeat + …`; the transcript is `repeat + spacer +
  UUUUUU`. An `AAAA` inside `spacer + repeat` is a premature Pol III terminator. The leading `AAAAAA` is
  the intended terminator and is excluded.
- **Trigger:** spacer ending in `AAA` (both built-in repeats start with `A`); a custom repeat containing
  `AAAA` now stars every row.
- **Blast radius:** 25 rows in 13 golden cases gain rank > 5 and a star (14/504 rows across the variant
  sets × targets). **The top-ranked (recommended) oligo never changes** in any golden case — only the
  order below it (`test_d17_recommended_oligo_never_changes_only_lower_rows_reorder`).
- **Report sentence:** *Oligos whose crRNA would terminate Pol III transcription at the spacer/repeat
  junction are now flagged and ranked down; the first suggestion was never affected.*

### D16 — M1 length counts phosphorothioate `*` (`app.R:4209`, `3818-3828`)
- **Decision:** fix (made earlier). The extended CSV and the XLSX `Forward oligo` sheet reported 114 nt
  for a 109-nt oligo with 5 phosphorothioate bonds; the confined CSV (`4101`) excluded them. Stars are
  now never counted. 2 rows in 2 cases.

### D10 — custom PAM compared by offset, not whole (`app.R:1041`)
- **Decision:** fix (implied by the "fix properly" policy). 2026-11-30.
- **Root cause:** `countPattern(hit, motif)` finds the hit at any offset inside the motif, so a 3-nt custom
  PAM (legacy minimum `nchar > 2`) "fit" inside `MCCC` / `RATR` and collected the unconventional-PAM
  penalty (+3). A 5-nt PAM made the call throw and aborted the whole result.
- **Fix:** a PAM must equal the motif's length; built-in hits and motifs are all 4 nt, so their results
  are unchanged (the full attribution table is bit-identical, `test_attribution.py`). Custom PAMs are
  validated as IUPAC.
- **Effect:** rank only; one captured case (`custom-ATA`) pins the surrounding output.

### D14 — `enAsCas12a` alone crashes the legacy app (`app.R:1124-1146`)
- **Fixed.** The `tycv` search slot has no final `else`: in a fresh R process the app fails with
  `object 'tycv' not found` and shows nothing; in a long-running process it reuses the hits of the
  previous compute, possibly from another session. Also affects "Other" ticked on its own. An unselected
  slot now simply yields no hits. Oracle fixture: `tomm70__enas__…` (no table).

### D22 — a long 3'-homology arm makes the whole result fail silently (`app.R`, arm slicing)
- **Fixed.** Found while writing the API's input limits, then confirmed on the oracle
  (`tomm70__all__3ha200_5ha90__nops`, no table).
- **Root cause:** the 3'-arm of an extended-space oligo starts after the protospacer, so with the
  UI's maximum arm length (200) it can run past the 403-nt window. The legacy `DNAString(...)[a:b]`
  then throws `subscript contains out-of-bounds indices`, which aborts the *whole* result; the page
  shows nothing and no message. The extended windows are always computed (default 50 nt), so it
  happens even if the user never opens the extended search space.
- **Trigger:** 3'-arm ≥ ~100–150 nt, depending on where the extended sites fall; confined sites
  always fit. Never at the defaults (55 nt). Measured on the synthetic targets: 563 of 2,145 rows
  would not fit across ext ∈ {17, 50, 100} × arm ∈ {30…200}.
- **Fix:** sites that cannot carry the requested arm are not turned into a shorter oligo; they are
  returned in `Design.skipped` with the room that is available, and every other site is shown. The
  Length column is therefore always the real length.
- **Tests:** `test_d22_*`. **Report sentence:** *Requesting a long 3'-homology arm made the tool
  return nothing without a message; sites where the arm does not fit are now reported and the rest
  are shown.*

### D23 — nothing checks what sits at the STOP position (`app.R:725`)
- **Fixed (non-blocking).** The legacy form checked length (403 nt) and alphabet only. A pasted
  sequence whose positions 201-203 are not a stop codon (an off-by-one paste, a wrong strand) was
  designed around silently. The API now returns a warning naming the three bases; the design is still
  produced, because the user may know better. Transcript-ID retrieval already refuses such targets.
- **Tests:** `test_target_without_a_stop_codon_warns_but_still_designs`.

### D25 — seamless oligos from extended-space sites, with one M3 for all of them (`app.R:3919-3921`, `4517`, `4831`)
- **Decision:** seamless tagging keeps the confined 17-nt search space only. 2026-12-23. The rewrite
  excludes the combination by construction, so there is nothing to switch off.
- **Root cause:** selecting the seamless method only *hides* the extended panel
  (`3919-3921`, comment "extended search not desired for seamless tagging"; the author's own
  "TODO: exclude for seamless???" is still in `appUI.R:553`). It clears neither `input$extended` nor the
  computed table, and when extended hits exist `rvoc$data` is the two tables stacked (`4517`). Both
  seamless downloads transform that object (`4847`, `4860`).
- **Trigger:** compute in Fueller mode with the extended space applied, switch the radio to Seamless,
  download. No recompute happens in between.
- **Observable effect:** M2\*/M3 rows derived from extended-space sites, listed under the sheet titled
  `17 nt search space` (`4861`). M3 comes from the first M2 row only (`4831`, `m2_primer[1, 1:3]`), so it
  is right for that one site and wrong for every other row: an extended-space site's 3'-homology arm is
  anchored at its own cut, not at the STOP codon, so the arm differs per row. The wrong M3 is not
  visibly wrong — it is a plausible oligo of the expected length.
- **Evidence:** read from the legacy source; **not** reproduced in the running app. It is also not
  capturable as a fixture: `reference/capture.py:210` captures the seamless method for confined cases
  only (`methods = ["fueller"] if case.extended else ["fueller", "seamless"]`), which is why the 14
  seamless/extended parity tests skip by design.
- **Fix:** structural. `core/export.js seamlessRecords` builds from `d.confined` only, `api.exportFile`
  ignores `extended` for the seamless method, and `app.js` hides the extension control in seamless mode.
- **Tests:** `tests/js/api.test.mjs`, "the seamless download has no extended layout" — the seamless CSV
  with `extended: true` is byte-identical to the one without.
- **If it is implemented later:** M3 has to be reported **per site** instead of once per table. For
  confined sites every M2 row shares one arm, so a single M3 serves the whole table; for extended sites
  each selected site needs its own M3. That changes the set of oligos a user orders and how the table
  presents them, so it is a lab decision, not a UI change.
- **Report sentence:** *Seamless tagging was meant to exclude the extended search space, but the option
  was only hidden; switching method after an extended search produced seamless oligos with a single M3
  that was valid for just one of the listed sites. The combination is now impossible.*

---

## Decided by the lab

### D1 — `direct*` 3'-homology-arm start (`app.R:2185`, `3677`, `3701`)
- **Decision:** the arm starts **+200**, immediately after the protospacer, in every output.
  2026-12-23. No code change: this is what the rewrite already did.
- **Legacy behaviour:** the HTML figure (`2187`) and the CSV with phosphorothioates (`3689`) start the
  arm at +200; the CSV **without** phosphorothioates (`3705`) starts it at +203, 3 nt later and the same
  length, so the same site produced two different M2 oligos depending on the phosphorothioate checkbox.
- **Why +200 is the right one:** `lookforpam`'s `de` search (`appfunctions.R:38`) runs over
  `target[201:(203+ext)]`, so a `direct*` hit's absolute position is `start + 200` — the same constant
  the crRNA is built with (`app.R:1434`). With +200 the arm abuts the protospacer; with +203 a 3-nt gap
  opens between the cut site and the arm. The `203` is the end-of-STOP anchor that the `reverse*` branch
  legitimately uses (`2214`): the two conventions were mixed in that one `else`. The STOP codon is not
  being skipped — in every branch the 3' arm already starts at 204 or later (the 5' arm ends at 200), so
  the STOP codon lies in neither arm.
- **Evidence:** the corrected no-PS oligo equals the legacy app's own phosphorothioate oligo with `*`
  removed (`test_d1_direct_star_arm_start_is_consistent`); the `reverse*` geometry agrees with +200.
- **Blast radius:** 57 rows in 5 golden cases, all `direct*` (extended-space) rows without
  phosphorothioates; includes the extended-only case `rand2`. The golden fixtures keep the legacy
  output, so these rows stay registered divergences.
- **Tests:** `test_d1_direct_star_arm_start_is_consistent`, registry id `D1`.
- **Report sentence:** *Without phosphorothioates, extended-space oligos on the direct strand carried a
  homology arm shifted 3 nt away from the cut site, so the same target gave two different oligos
  depending on an unrelated checkbox; the arm now starts at the cut site in every output.*

### D12 — which enzyme and direct repeat for `MCCC` (`app.R:1916`)
- **Decision:** `MCCC` is an **AsCas12a** PAM. 2026-12-23. No code change: the behaviour the rewrite
  already had is now the decided one, and `MCCC` has no relation to LbCas12a anywhere in the tool.
- **Finding (what was unclear):** `appelements.R:3-20` listed `MCCC` in the **LbCas12a** row of the PAM
  table, with the Lb repeat, while `app.R:1916` assigns the **As** repeat and searches the `As_MCCC` slot
  only when `AsCas12a (TYCV)` is ticked. Table and code disagreed about which enzyme recognises `MCCC`,
  not just about the repeat. `endonucleases$PAM` is dropped at 1409 and never influenced the choice, so the
  code path — As — is what the legacy app actually did; the table row was the error.
- **In the rewrite:** the `As_MCCC` slot has the single candidate `AsCpf1_TYCV` → `MCCC` with the As direct
  repeat (`data/attribution_rules.json`, `data/cas12a_variants.json`: `AsCpf1_TYCV` lists `MCCC` under
  `also`). No Lb variant offers `MCCC`. The unconventional-PAM ranking (+3, `core/crrna.js`) is a separate
  rule and is unchanged.
- **Output effect:** none. The golden fixtures already agree, so no divergence row is attributed to D12.
- **Note:** `SPEC-legacy.md` still records the legacy table row as it was written, as a reverse-engineered
  fact about the old app, with a pointer to this decision.

---

## No output effect (fixed by the rewrite) or kept

| id | legacy | outcome |
|---|---|---|
| D2 | `csvoutput[-c(n+1..n+3),]` re-executed inside the per-row loop (3765) | removed; no-op by construction |
| D3 | `mod_outtable_seamless(data)` ignores its argument (4811) | pure function of the design |
| D4 | download filenames evaluated eagerly (4843, 4855) | computed at request time |
| D5 | dangling outputs (`offtarget`, `report`, `forwardoligo`, `drlink`, `fdrlink`, `nopam`, `targetsequence`) | dropped |
| D6 | "Local" mode pinned to EnsDb `AH69187` (~Ensembl 94) while REST is live: same transcript, different sequence, nothing on screen says so | planned: bundled flank table, source + Ensembl release shown in every result |
| D9 | rule at 1498 unreachable; rule at 1573 (`TCCV`) has no checkbox test | 1498 **removed** (proved dead over all 9,392 reachable inputs, `test_attribution.py`); 1573 **kept**: it only fires for the `Lb_TYCV` slot, where `LbCas12a_TYCV` is correct |
| D13 | `fixed = F > 0` typo (2038); `paste(..., sep="_")` no-op (2042) | cleaned |
| D15 | results in `<<-` globals shared across sessions | request-scoped |
| D19 | undocumented rank rule inside the HTML-rendering code (3111-3557): a `reverse*` hit whose crRNA ends within 1 nt of the STOP codon gets +1 | **kept**, made an explicit rule in `crrna.rank`; found only because the extended-table order disagreed with the oracle |
| D20 | seamless XLSX sheets split by regex on the oligo name (`M2\*_\|M3_`, `M1_\|M4`, 4861): a gene name containing `M4` landed on both sheets | split by oligo type |
| D21 | extended-only results (no PAM in the 17-nt space) take a separate branch (4240-4332) | **pinned** by `rand2__lbtttv…__ext50`: identical to the new output except D1; the legacy workbook has no empty `17 nt search space` sheet, and the new one matches |
| D24 | `data/template_list.pdf` (a download): page 2's group labels were shifted one column left ("bp" over the tag column, "plasmids.eu" over the sizes), and the tag was spelled "S-Tag" on page 2 but "S-tag" on page 1 and on the site. The PDF was typeset in LaTeX (pdfTeX, 2022-06-28) and its source is in neither repository, so it could not be corrected at the source | regenerated from `templates.json` by `tools/make_template_list.py` (`make template-list`), with a test that compares it to the JSON and checks the header alignment on both pages; the old file is rejected by that header check ("'bp' is not over the size columns on page 2") |
| D18 | oracle environment: legacy deploys on R 4.4.2 / Bioc 3.20, the oracle image uses Ubuntu's R 4.3.3 / Biostrings 2.70 (CRAN is firewalled in the build sandbox) | note; first thing to check if a result ever disagrees |

## Reproduce the numbers

```
make findings   # table + one before/after example per id, from the golden fixtures
make test       # includes tests/test_parity.py (the gate) and tests/test_divergences.py
```
