# Divergences from the legacy Shiny app

Every place where this tool deliberately differs from `mammalian_PCR_tagging_oligo_design_tool`
(the Shiny app behind pcr-tagging.com). Policy: output is first reproduced byte-for-byte
(`Request(legacy_quirks=True)`, pinned by `tests/test_parity.py` against fixtures captured
from the running legacy app), then each defect is fixed **deliberately** and recorded here
with both behaviours. Nothing changes silently.

Status: **pinned** = legacy behaviour reproduced and tested; **fixed** = new behaviour is
the default; **open** = needs a decision from the lab before changing.
Legacy line numbers refer to `app.R` unless noted; details in `SPEC-legacy.md`.

| # | Defect | Legacy | New | Status |
|---|---|---|---|---|
| 1 | `direct*` M2 3'-arm offset inconsistent | HTML path +200 (2185); CSV with phosphorothioates +200; CSV **without** phosphorothioates **+203** (3701) | +200 everywhere (arm starts immediately after the protospacer, as `reverse*` does) | **fixed by default, awaiting lab confirmation.** Evidence: `tests/test_divergences.py` shows the corrected no-PS oligo equals the oracle's own PS oligo with the stars removed, so legacy +203 is the outlier. Pinned under `legacy_quirks` |
| 2 | `csvoutput <- csvoutput[-c(n+1..n+3),]` inside the per-row loop (3765) | re-executed every iteration | removed (no-op by construction) | fixed |
| 3 | `mod_outtable_seamless(data)` ignores its argument (4811) | reads `rvoc$data` from closure | pure function of the design | fixed |
| 4 | Download filenames evaluated eagerly (4843, 4855) | captured at observer-run time | computed at request time | fixed |
| 5 | Dangling outputs: `offtarget`, `report` referenced, never assigned; `forwardoligo`, `drlink`, `fdrlink`, `nopam`, `targetsequence` assigned, never shown | dead | dropped | fixed |
| 6 | "Local" mode pinned to EnsDb `AH69187` (~Ensembl 94) while REST is live | same ID, different sequence, nothing on screen says so | bundled flank table is versioned; result states source + Ensembl release | planned |
| 7 | Line 1853 `TTTV→enAsCas12a` lacks `cpf == "As_TTTV"` guard | with `LbCpf1_TTTV`+`enAsCas12a` and no `AsCpf1_*`, an Lb_TYCV-slot row is renamed `enAsCas12a` and gets the **AsCas12a direct repeat** | **open** — reproduced for parity; decide whether the guard was intended |
| 8 | Line 1976 `TATV→enAsCas12a` lacks `cpf == "As_TATV"` guard | `impLbCas12a`+`enAsCas12a` corrupts `Lb_TAYV` rows the same way | **open** (same decision as 7) |
| 9 | Line 1498 unreachable; line 1573 (`TCCV`) has no checkbox test | dead / over-broad | kept in the rule table verbatim | **pinned** |
| 10 | Custom PAM length not validated beyond `nchar > 2` (1041) | 5-nt PAM: `countPattern` throws and aborts the whole result; 3-nt PAM spuriously matches inside 4-nt motifs | hit longer than motif never matches; custom PAM validated as IUPAC | partly fixed (crash) / **open** (3-nt spurious match is still reproduced) |
| 11 | `Other` always gets the AsCas12a direct repeat; user's own DR (`rvdr$data`) never read (2045-2048) | user-entered direct repeat silently ignored | **open** — should the custom DR be used? |
| 12 | Line 1916: `MCCC` gets the AsCas12a DR although `appelements.R:6,9` lists it as an LbCas12a PAM | | reproduced | **open** |
| 13 | `fixed = F > 0` typo (2038); `paste(rvname$data, sep="_")` no-op (2042) | accidentally correct | cleaned | fixed |
| 14 | `tycv` slot has no final `else` (1124-1146) | fresh process: `object 'tycv' not found`, no table, no message. Long-running process: **stale hits from the previous compute of any session** | empty slot yields no hits | fixed — e.g. `enAsCas12a` alone now works |
| 15 | Results stored via `<<-` globals (`sortedallpam`, `csvoutputr`, `revreport`) | shared across concurrent sessions | request-scoped | fixed |
| 16 | M1 length counts phosphorothioate `*` in the **extended CSV** (4209) and in the **XLSX `Forward oligo` sheet** (3818-3828) | 114 nt reported for a 109-nt oligo | stars excluded everywhere, as the confined CSV already does (4101) | **fixed by default**; pinned under `legacy_quirks` |
| 17 | `AAAA` PolIII-terminator rank penalty never inspects the direct repeat (1452) | `dr[i]` is still the placeholder `"dr"`, so only the spacer is checked | **pinned** — a spacer/DR junction `AAAA` is not penalised; decide whether it should be |
| 19 | **Undocumented ranking rule hidden in the HTML-rendering code** (3111-3557) | ten `reverse*` display branches each do `oligorank[i] <- oligorank[i] + 1` when the crRNA ends within 1 nt of the STOP codon or overlaps it (`(ext-start)-(len(PAM)+len(spacer)) <= 1`). Ranking therefore depends on which drawing branch runs, and is invisible in the ranking section (1452-1466) | made an explicit rule in `crrna.rank` / `crrna.stop_gap`; behaviour unchanged | **kept** (scientifically sensible: the cleavage site is too close to the insertion site). Found only because the extended-table order disagreed with the oracle |
| 20 | Seamless XLSX splits sheets by regex on the name (`M2\*_\|M3_` / `M1_\|M4`, 4861) | a gene whose name merely contains `M4` lands on both sheets | split by oligo type | fixed |
| 21 | Extended-only results (no PAM in the 17-nt space) take a separate code branch (4240-4332) with its own copy of the sort and `csvoutputr <<- NULL` | different path, never exercised by the golden matrix | not yet pinned | **open** — add a fixture |
| 18 | Reproduction environment | legacy deployed on R 4.4.2 / Bioc 3.20 | oracle image uses Ubuntu apt R 4.3.3 / Biostrings 2.70 (CRAN is firewalled in the build sandbox) | note |

## Decisions needed from the lab

1. **#1** — is +200 the right `direct*` arm start? (Recommended: yes; 2 of 3 legacy code paths and the `reverse*` geometry agree.)
2. **#7/#8** — were the missing slot guards intentional?
3. **#11** — should a user-defined direct repeat be used for `Other`?
4. **#12** — which direct repeat does `MCCC` take?
5. **#17** — should `AAAA` at the spacer/direct-repeat junction be penalised?
