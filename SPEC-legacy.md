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

`ext` below is `rvei$data` = `input$inp_ext`, the extended search space size
(default 17; the "extended" checkbox lets the user push into the 3'UTR).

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
the pattern only**, overlapping matches are all reported. `app/sequence.py`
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

See `data/_extracted_rules.json` (machine-readable, extracted separately) for the
exact per-strand `crRNAstart` formulas, the 20-nt slice and which strands get
`reverseComplement`. Ranking heuristics live there too: `AAAA` in the spacer →
rank 6 (it would terminate PolIII transcription); unconventional PAM `MCCC`/`RATR`
→ +3; `strand == "reverse"` → +1. Ranks > 5 get a `*` appended in the result table.

## Variant → direct-repeat attribution — lines 1480-2051

~36 near-identical blocks mapping (PAM motif, ticked variants) → display name,
suggested oligo name, DNA direct repeat (into M2) and RNA direct repeat (shown in
the crRNA column). Extracted to `data/_extracted_rules.json`.
Base table at `appelements.R:3` `endonucleases`:

| Name | PAM | Direct repeat (RNA) |
|---|---|---|
| LbCas12a | TTTV, TYCV, MCCC | `UAAUUUCUACUAAGUGUAGAU` |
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
- Extended search space is disabled for seamless.

## Data files

`data/*.rds` in the legacy repo are static lookup tables (~26 KB total), re-read
from disk on every Ensembl event (247, 278-280, 366-368):
- `prefixes.rds` 198x2 — Ensembl ID prefix → species name
- `species.rds` 199x12 — Ensembl REST `/info/species` dump (release 96)
- `gene_datasets.rds` 184x3 — biomaRt `listDatasets()`; **disappears with biomaRt**
- `templatedata.rds` 35x10 — pMaCTag table, cells are pre-baked `<a href>` HTML

`data/pMaCTag-sequences.zip` and `data/template_list.pdf` are served as downloads.

## Known legacy defects (fix + record in CHANGELOG-divergences.md)

1. `direct*` M2 3'-arm offset `+200` (HTML, 2185) vs `+203` (CSV, 3701).
2. `csvoutput <- csvoutput[-c(pamnumber+1, …), ]` runs **inside** the per-row loop (3765).
3. `mod_outtable_seamless(data)` ignores its `data` argument, reading `rvoc$data` from the closure (4811).
4. Download filenames computed eagerly, not as functions (4843, 4855) — captured at observer-run time.
5. `output$offtarget` / `output$report` referenced in UI, never assigned; `output$forwardoligo`, `output$drlink`, `output$fdrlink`, `output$nopam`, `output$targetsequence` assigned, never shown.
6. "Local" mode pins EnsDb `AH69187` (~Ensembl 94) while the REST path is live — same ID, different sequence, no indication on screen.
