# Legacy semantics reference

Everything a reimplementation needs to know about the old Shiny app
(`../mammalian_PCR_tagging_oligo_design_tool`), reverse-engineered from the source.
Line numbers are `app.R` unless stated. **R indices are 1-based inclusive; Python
slice equivalents are given alongside.**

## The target window

The design target is a **403 nt** window: 200 nt upstream + the 3 nt STOP codon +
200 nt downstream. The STOP codon is at R positions **201-203** (`py[200:203]`).
Several UI paths gate on `nchar(targetseq()) == 403` exactly (e.g. 4389).
Input is cleaned with `toupper(gsub("\\s", "", ...))` (line 647).

`ext` below is `rvei$data`: the extended search space size. **Default 50** (app.R:1108),
replaced by `input$inp_ext` only when the user clicks "Apply extended search space"
(1110-1112). The extended windows (`de`/`re`) are therefore *always computed* with
ext=50 and merely hidden until applied. The confined (17-nt) results are the first
`len(dc)+len(rc)` rows of the hit table; extended rows follow.

## PAM search windows — `appfunctions.R:26` `lookforpam()`

Returns `list(dc, rc, de, re)`; all four are empty unless the attributed variant
is among the user's ticked variants.

| Slot | R window | Python | Meaning |
|---|---|---|---|
| `dc` | `target[184:203]` | `t[183:203]` | direct, confined |
| `rc` | `revcomp(target[201:220])` | `rc(t[200:220])` | reverse, confined |
| `de` | `target[201:(203+ext)]` | `t[200:203+ext]` | direct, extended |
| `re` | `revcomp(target[218:(203+ext)])`, **only if `ext > 17`** | `rc(t[217:203+ext])` | reverse, extended |

Matching is `matchPattern(..., fixed = FALSE)`: IUPAC codes are interpreted **in
the pattern only**, overlapping matches are all reported. `static/core/sequence.js`
reproduces this.

## Variant cascade — lines 1124-1260

14 search slots. Each slot searches **one** motif, attributed to the
highest-priority ticked variant; if none of its candidates is ticked the slot is
empty. Checkbox values: `LbCpf1_TTTV`, `LbCpf1_TYCV`, `impLbCas12a`,
`AsCpf1_TTTV`, `AsCpf1_TATV`, `AsCpf1_TYCV`, `enAsCas12a`, `Other`.

| Slot | `cpfs` label | Candidates in priority order (variant → motif searched) |
|---|---|---|
| tycv | `Lb_TYCV` | LbCpf1_TYCV→**TYYV**; impLbCas12a→**TYTV**; LbCpf1_TTTV→**TTTV** |
| tayv | `Lb_TAYV` | impLbCas12a→**TAYV** |
| trtv | `Lb_TRTV` | impLbCas12a→**TRTV** |
| cycv | `Lb_CYCV` | impLbCas12a→**CYCV** |
| tytt | `Lb_TYTT` | impLbCas12a→**TYTT** |
| astttv | `As_TTTV` | AsCpf1_TATV; AsCpf1_TYCV; AsCpf1_TTTV; enAsCas12a — all →**TTTV** |
| astycv | `As_TYCV` | AsCpf1_TYCV→**TYCV**; else enAsCas12a→**TTCV** |
| astatv | `As_TATV` | AsCpf1_TATV→**TATV**; else enAsCas12a→**TATV** |
| mccc | `As_MCCC` | AsCpf1_TYCV→**MCCC** |
| ratr | `As_RATR` | AsCpf1_TATV→**RATR** |
| ttyt | `As_TTYN` | enAsCas12a→**TTYT** |
| vttv | `As_VTTV` | enAsCas12a→**VTTV** |
| tgtv | `As_TRTV` | enAsCas12a→**TGTV** |
| otherpams | `other` | `Other` → the user's `input$inp_pam` |

Note the label/motif mismatches carried over from the legacy UI (`As_TTYN` holds
TTYT hits, `As_TRTV` holds TGTV hits). Results are concatenated **slot-major
within each window**, then window-major (`[[1]]`=dc for all 14 slots, then
`[[2]]`=rc, `[[3]]`=de, `[[4]]`=re) — `cpfs` is built in exactly that order
(1262-1320) and is positionally joined to the hit table, so any reimplementation
must preserve the ordering to match row order.

## Hit table — lines 1344-1402

Four loops append to one table with columns
`start, width, PAM, strand, distance, sort, cpf`. `start` is the match offset
**within that slot's own window** (1-based), not within the 403-nt target.

| strand | `distance` | `sort` |
|---|---|---|
| `direct` | `200 - 17 + start + 22 - 203 - 1` | `start` |
| `reverse` | `abs(203 + 17 - start + 1 - 22 - 200)` | `start` |
| `direct*` | `start + 22 - 1` | `ext - start` |
| `reverse*` | `abs(ext - start + 1 - 22)` | `start` |

Rows are later ordered by `distance`, then by `oligorank`.

## crRNA + ranking — lines 1408-1468

Verified directly from app.R:1421-1468. `start` is the 1-based match offset within
the slot's window; `L = len(PAM)`; `ext` = extended search size; every spacer is 20 nt.
R ranges are 1-based inclusive; the Python slice is given for a 0-based `t`.

| strand | `crRNAstart` (R) | spacer |
|---|---|---|
| `direct` | `start + L + 200 - 17` | `rc(t_R[crRNAstart : crRNAstart+19])` → `rc(t[crRNAstart-1 : crRNAstart+19])` |
| `reverse` | `start - L + 2*(17+3-start) + 200 - 17 - 2` | `t_R[crRNAstart-19 : crRNAstart]` → `t[crRNAstart-20 : crRNAstart]` (no revcomp) |
| `direct*` | `start + L + 200` | `rc(t_R[crRNAstart : crRNAstart+19])` |
| `reverse*` | `ext - start - L + 1 + 203` | `t_R[crRNAstart-19 : crRNAstart]` (no revcomp) |

**Ranking** (lower = better; table is sorted by `distance`, then `oligorank`):
- `grepl("AAAA", crRNA + dr)` → `rank = 6` (PolIII terminator). **Legacy defect (D17):** `dr[i]` is
  still the placeholder string `"dr"` here (line 1447) — it is assigned later in the
  attribution loop — so only the **spacer** was ever checked for `AAAA`, never the
  direct repeat. Fixed in the rewrite (BUGFIX-LOG.md).
- PAM matches `MCCC` or `RATR` (unconventional) → `rank += 3`.
- `strand == "reverse"` → `rank += 1` (cleavage site always before the STOP).
- Rows with rank > 5 get a `*` appended in the result table.

**Attribution match semantics (affects all ~36 blocks below).** Every block tests
`countPattern(DNAString(hit_PAM), DNAString("MOTIF"), fixed = F) > 0` — the *found
hit* is the **pattern** and the *motif* is the **subject**. With `fixed = FALSE`
IUPAC codes match on **both** sides, and a pattern longer than its subject cannot
match. So the test is: *hit fits inside motif at some offset, every position having
overlapping IUPAC base sets.* Consequences: a 5-nt custom PAM hit never matches a
4-nt motif, and a **shorter** custom PAM hit (e.g. 3-nt `TTT`) matches *inside* a
4-nt motif like `TTCV` at offset 0. Do not "simplify" this to `find_all(motif, hit)`.

## Variant → direct-repeat attribution — lines 1480-2051

~36 near-identical blocks mapping (PAM motif, ticked variants) → display name,
suggested oligo name, DNA direct repeat (into M2) and RNA direct repeat (shown in
the crRNA column). Extracted to `data/_extracted_rules.json`.
Base table at `appelements.R:3` `endonucleases`:

| Name | PAM | Direct repeat (RNA) |
|---|---|---|
| LbCas12a | TTTV, TYCV, MCCC | `UAAUUUCUACUAAGUGUAGAU` |

The table above is quoted as written in `appelements.R:3`. Its `MCCC` entry is wrong: `MCCC` is an
**AsCas12a** PAM (lab decision, 2026-12-23; BUGFIX-LOG D12), which is also what `app.R:1916` does.
| AsCas12a | TATV, RATR | `UAAUUUCUACUCUUGUAGAU` |

## Oligo assembly

Constants at lines 24-26:
```
m2plus_side = ATGTGGCGGACCGCCCACTCAGACTTTATTTCAGCTAATTAA
m3_side     = TCAGAAGAACTCGTCAAGAAGG
m4_side     = TAAGATACATTGATGAGTTTGGACAAACC
```

**M2 (standard)** = `revcomp(3'-homology arm)` + `AAAAAA` + `crRNA spacer` +
`dr` + `GCTAGCTGCATCGGTACC` (the PolIII terminator). The 3'-arm start offset
depends on strand; for `direct`/`reverse` it is `target[(200+4) : (200+4+three_ha-1)]`
revcomp'd. Built twice in the legacy app — once with HTML spans (2087-2282) and
once as plaintext for the CSV (3632-3775). **These have drifted**: for `direct*`
the HTML path uses offset `+200` (line 2185) and the CSV path `+203` (line 3701).
Recorded as divergence #1.

**M1 (forward)** — lines 3818-3888, 5'-homology arm + tag junction.

**Phosphorothioates**: `input$phospho` on, `input$phosphonum` = n. The first n
bases of the oligo each get a `*` appended (`A*T*G*...`). Implemented inline in 9+
places in the legacy code plus `insert_PS_5pr()` (`appfunctions.R:98`) on the
seamless path only. Lengths reported in the UI **exclude** the `*` characters.

**Seamless** (`input$mamTagMethod == 'seamless'`, `mod_outtable_seamless()` at
4811) — per the Lou et al. manuscript: two PCR cassettes, primer pairs **M1+M3**
(tag) and **M4+M2\*** (crRNA), preserving the endogenous 3'UTR.
- `M2*` = `m2plus_side` + `M2[ha_length:]` (M2's homology arm replaced)
- `M3`  = `M2[:ha_length]` + `m3_side`
- `M4`  = `m4_side` (constant, 29 nt)
- `ha_length` = `three_ha` (+ `phosphonum` when PS is on)
- **Extended search space and seamless**: hidden, not prevented. The method switch calls
  `hideElement(id = 'fluidpage_extended')` (`app.R:3919-3921`, comment *"extended search not desired
  for seamless tagging"*; the author's own open question survives at `appUI.R:553`, *"TODO: exclude
  for seamless???"*). Hiding the panel is all it does: it clears neither `input$extended` nor the
  computed table. When extended hits exist, `rvoc$data` holds **both** tables stacked (`4517`,
  `rbind('17 nt search space' = csvoutputr, 'Extended search space' = csvoutputec)`), and both
  seamless downloads transform that object (`4847`, `4860`), so extended-space M2 rows can still
  become M2\*/M3 rows — filed under the sheet titled `17 nt search space` (`4861`).
- `M3` is built from the **first** M2 row only (`4831`, `m2_primer[1, 1:3]`). That is sound while all
  M2 rows share one 3'-arm — confined sites, where the arm starts at 204 wherever the PAM sits — and
  wrong once the arm is anchored at each site's own cut, as it is for extended-space sites. See
  BUGFIX-LOG D25.

## Data files

`data/*.rds` in the legacy repo are static lookup tables (~26 KB total), re-read
from disk on every Ensembl event (247, 278-280, 366-368):
- `prefixes.rds` 198x2 — Ensembl ID prefix → species name
- `species.rds` 199x12 — Ensembl REST `/info/species` dump (release 96)
- `gene_datasets.rds` 184x3 — biomaRt `listDatasets()`; **disappears with biomaRt**
- `templatedata.rds` 35x10 — pMaCTag table, cells are pre-baked `<a href>` HTML

`data/pMaCTag-sequences.zip` and `data/template_list.pdf` are served as downloads (the PDF was a LaTeX file with no source in the repo; it is now generated from `templates.json`, see BUGFIX-LOG D24).

## Known legacy defects (fix + record in CHANGELOG-divergences.md)

1. `direct*` M2 3'-arm offset `+200` (HTML, 2185) vs `+203` (CSV, 3701).
2. `csvoutput <- csvoutput[-c(pamnumber+1, …), ]` runs **inside** the per-row loop (3765).
3. `mod_outtable_seamless(data)` ignores its `data` argument, reading `rvoc$data` from the closure (4811).
4. Download filenames computed eagerly, not as functions (4843, 4855) — captured at observer-run time.
5. `output$offtarget` / `output$report` referenced in UI, never assigned; `output$forwardoligo`, `output$drlink`, `output$fdrlink`, `output$nopam`, `output$targetsequence` assigned, never shown.
6. "Local" mode pins EnsDb `AH69187` (~Ensembl 94) while the REST path is live — same ID, different sequence, no indication on screen.
7. Seamless + extended search space is hidden but reachable, and then reports one M3 for sites that each need their own (3919-3921, 4517, 4847, 4831) — see D25.

## Attribution engine (app.R:1483-2051) — extraction results

Machine-readable: `data/_extracted_rules.json` → `attribution` (36 ordered rows with
`pam`, `requires_selected`, `requires_not_selected`, `cpf_slot`, `cpfname`,
`cpfname_is_append`, `dr`, `crRNAdr`, line number). **Spot-check rows against the
source before relying on them** — it came from an automated pass — and the captured
oracle output (e.g. `M2_TOMM70_LbCas12a_TTTV/LbCas12a_TYCV/impLbCas12a`) is the
ground truth to verify the engine against.

**Semantics: 36 plain sequential `if`s, several fire per row, LAST ONE WINS** (some
rows *append* to `cpfname` with `/` instead of replacing — that is why display names
look like `AsCpf1_TATV/AsCpf1_TYCV`). Port as an ordered rule list evaluated in source
order, not as a lookup. Only two direct-repeat pairs exist:

| | DNA `dr` (goes into M2) | RNA `crRNAdr` (shown) |
|---|---|---|
| Lb | `ATCTACACTTAGTAGAAATTA` | `UAAUUUCUACUAAGUGUAGAU` |
| As | `ATCTACAAGAGTAGAAATTA` | `UAAUUUCUACUCUUGUAGAU` |

`sugname = "M2_" + genename + "_" + cpfname`. `crRNAs[i]` stores the **reverse
complement** of the biological spacer (it goes into the reverse oligo M2 as-is; the
display code revcomps it back).

### Defects found by the extraction (each → CHANGELOG-divergences.md entry)

7. **Line 1853** (`TTTV → enAsCas12a`) lacks the `cpf == "As_TTTV"` guard its sibling
   at 1838 has. With `LbCpf1_TTTV` + `enAsCas12a` ticked and no `AsCpf1_*`, a genuine
   Lb_TYCV-slot row is relabelled `enAsCas12a` **and gets the AsCas12a direct repeat**.
8. **Line 1976** (`TATV → enAsCas12a`) lacks `cpf == "As_TATV"` (sibling at 1961 has
   it): `impLbCas12a` + `enAsCas12a` corrupts `Lb_TAYV` rows the same way.
9. **Line 1498 is shadowed** — its output can never survive (overwritten by 1870/1900/
   2036). Line 1573 (`TCCV`) is the only block with no checkbox test at all.
10. **Custom PAM** (`Other`) is validated only as `nchar > 2` (1041-1044). A 5-nt custom
    PAM makes line 1483 throw "pattern is longer than the subject" and **aborts the
    whole result loop**; a 3-nt one matches built-in motifs spuriously (see swapped
    `countPattern` args above).
11. `Other` **always receives the hard-coded AsCas12a DR** (2045-2048). The user's own
    direct repeat `rvdr$data` is validated but **never read anywhere**.
12. Line 1916 gives `MCCC` the AsCas12a DR although `appelements.R:6,9` lists MCCC as an
    LbCas12a PAM; `endonucleases$PAM` is dropped at 1409 and never influences DR choice.
    **Resolved** (2026-12-23): `MCCC` is an AsCas12a PAM, so line 1916 is right and the
    `appelements.R` row is the error. See BUGFIX-LOG D12.
13. Line 2038: `fixed = F > 0` (typo, accidentally correct); line 2042
    `paste(rvname$data, sep="_")` is a no-op.

Decide per defect (policy: fix where the papers are unambiguous, else ask) — but
**first reproduce the legacy behaviour** so parity tests pin it, then change it
deliberately with a changelog entry.

14. **Stale global state / crash.** The `tycv` slot (1124-1146) has no final `else`:
    with none of `LbCpf1_TYCV`/`impLbCas12a`/`LbCpf1_TTTV` ticked, `tycv <<-` is not
    reassigned. In a **fresh R process** the compute then dies with
    `object 'tycv' not found` (no table, no message to the user); in a long-running
    process it silently reuses hits from the **previous compute of any session** and
    slices the *current* target with the old positions. `enAsCas12a` alone triggers it.
    New behaviour: an empty slot simply yields no hits. **Golden fixtures are captured
    with a fresh R process per case** (`reference/capture.py` restarts the container),
    because otherwise outputs depend on run order. The `enas`-only case is kept as a
    deliberate legacy-failure fixture (`no_table: true`).
15. Same `<<-` leakage affects `sortedallpam`, `csvoutputr`, `revreport` — shared across
    all concurrent sessions of the deployed app.
