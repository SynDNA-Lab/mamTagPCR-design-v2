"""Variant / direct-repeat attribution for each PAM hit (app.R:1483-2051).

The legacy code is 36 plain sequential ``if`` blocks per row. Several can fire for one
hit and **the last one wins**; some *append* to the current name. That is encoded as an
ordered rule list in ``data/attribution_rules.json`` and replayed here in source order.

State starts as the legacy placeholder strings, so a hit that no rule claims keeps
``cpfname``/``sugname``/``dr``/``crRNAdr`` literally -- exactly what the old table showed.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import lru_cache

from .sequence import iupac_fits, reverse_complement, to_rna
from .variants import DATA

CUSTOM = "@custom"


@dataclass(frozen=True)
class Attribution:
    cpfname: str  # "Cas12a (Cpf1)" column
    sugname: str  # "Suggested name" column
    dr: str  # DNA direct repeat that goes into the M2 oligo
    crrna_dr: str  # RNA direct repeat shown in the crRNA column


@lru_cache(maxsize=1)
def _rules() -> dict:
    return json.loads((DATA / "attribution_rules.json").read_text())


def attribute(
    pam: str,
    slot: str,
    selected: set[str] | frozenset[str],
    *,
    genename: str,
    custom_pam: str | None = None,
    custom_name: str = "",
    custom_dr: str | None = None,
) -> Attribution:
    cfg = _rules()
    drs = cfg["direct_repeats"]
    cpfname, sugname, dr, crrna_dr = "cpfname", "sugname", "dr", "crRNAdr"
    selected = set(selected)

    for rule in cfg["rules"]:
        if not all(v in selected for v in rule["selected"]):
            continue
        if any(v in selected for v in rule["not_selected"]):
            continue
        rs = rule["slot"]
        if rs == "Lb*":
            if "Lb" not in slot:  # grepl("Lb", cpf)
                continue
        elif rs is not None and slot != rs:
            continue
        motifs = [custom_pam if m == CUSTOM else m for m in rule["motifs"]]
        if any(m is None for m in motifs):
            continue
        if rule["dr"] == CUSTOM and not custom_dr:
            raise ValueError('the "Other" variant needs a direct repeat (custom_dr)')
        if not any(iupac_fits(pam, m) for m in motifs):
            continue

        mode = rule["name"]["mode"]
        if mode == "set":
            cpfname = rule["name"]["value"]
        elif mode == "append":
            cpfname = cpfname + "/" + rule["name"]["value"]  # paste0(cpfname[i], "/x")
        else:  # custom
            cpfname = custom_name
        sugname = f"M2_{genename}_{cpfname}"
        if rule["dr"] == CUSTOM:
            # The user's own direct repeat, entered like the table's (crRNA, RNA 5'->3').
            dr = reverse_complement(custom_dr.replace("U", "T"))
            crrna_dr = custom_dr
        else:
            dr = drs[rule["dr"]]["dna"]
            crrna_dr = to_rna(reverse_complement(dr))
    return Attribution(cpfname, sugname, dr, crrna_dr)
