"""JSON API. Stateless: one uvicorn process, no database.

``POST /api/design`` is the whole tool; the rest is retrieval of the target sequence
(``/api/target``), the static option lists the form needs (``/api/config``) and the CSV /
XLSX downloads, which re-run the same pure design function so a download can never disagree
with what was shown.
"""

from __future__ import annotations

import json
from dataclasses import asdict
from typing import Literal

from fastapi import APIRouter, HTTPException, Request
from fastapi.responses import Response
from pydantic import BaseModel, Field

from . import ensembl, export
from .annotate import annotate
from .design import Design, Request as DesignRequest
from .design import Row, design
from .localdb import LocalDB
from .pam import DEFAULT_EXT
from .sequence import SequenceError, safe_name
from .variants import DATA
from .variants import load as load_variants

router = APIRouter(prefix="/api")


def _json(name: str):
    return json.loads((DATA / name).read_text())

#: Input limits of the legacy form (appUI.R:474-573).
MAX_ARM = 200
MAX_EXT = 100
MAX_PS = 20


class DesignBody(BaseModel):
    target: str = Field(description="403 nt: 200 upstream + STOP codon + 200 downstream")
    genename: str = Field("GENE", max_length=60, pattern=r"^[\w.\-]+$")
    variants: list[str] | None = Field(None, description="Cas12a variant ids; default set when omitted")
    five_ha: int = Field(90, ge=1, le=MAX_ARM)
    three_ha: int = Field(55, ge=1, le=MAX_ARM)
    phospho: bool = False
    n_ps: int = Field(5, ge=1, le=MAX_PS)
    ext: int = Field(DEFAULT_EXT, ge=1, le=MAX_EXT, description="extended search space, nt")
    custom_pam: str | None = Field(None, max_length=12)
    custom_name: str = Field("", max_length=60)
    custom_dr: str | None = Field(None, max_length=120, description='direct repeat of "Other", RNA 5\'->3\'')

    def to_request(self) -> DesignRequest:
        known = set(load_variants().variant_ids)
        chosen = self.variants if self.variants is not None else list(load_variants().defaults)
        unknown = sorted(set(chosen) - known)
        if unknown:
            raise SequenceError("Unknown Cas12a variant(s): " + ", ".join(unknown))
        return DesignRequest(
            target=self.target, genename=self.genename, selected=frozenset(chosen),
            five_ha=self.five_ha, three_ha=self.three_ha, phospho=self.phospho,
            n_ps=self.n_ps, ext=self.ext, custom_pam=self.custom_pam,
            custom_name=self.custom_name or "Other", custom_dr=self.custom_dr,
        )


class ExportBody(DesignBody):
    method: Literal["fueller", "seamless"] = "fueller"
    extended: bool = Field(False, description="include the extended search space")


def _row(d: Design, r: Row, rank: int) -> dict:
    a = annotate(d, r)
    return {
        "rank": rank,
        "starred": r.penalty > 5,
        "penalty": r.penalty,
        "name": r.attribution.sugname,
        "sequence": r.sequence,
        "length": r.length,
        "crrna": r.crrna_column,
        "cpf": r.attribution.cpfname,
        "pam": r.hit.pam,
        "strand": r.csv_strand,
        "window": r.hit.strand,  # direct | reverse | direct* | reverse*
        "slot": r.hit.slot,
        "direct_repeat": r.attribution.dr,
        "spacer": r.spacer,
        "annotation": {
            "segments": [asdict(s) for s in a.segments],
            "cut_pam_strand": a.cut_pam_strand,
            "cut_other_strand": a.cut_other_strand,
            "view": a.view,
        },
    }


def serialise(d: Design) -> dict:
    req = d.request
    n = len(d.confined)
    confined = [_row(d, r, i) for i, r in enumerate(d.confined, 1)]
    # Seamless M2* rows are derived from the M2 rows in export.seamless_records (the single
    # source of those sequences); zip them back onto the confined rows by position so each
    # carries its annotation. The 3'-arm is identical: it is M2's arm in the standard method
    # and M3's arm in the seamless method.
    records = export.seamless_records(d)
    m2star = [r for r in records if r[0].startswith("M2*")]
    assert len(m2star) == len(confined), "seamless M2* rows must parallel the confined rows"
    seamless_m2 = [
        {**row, "name": rec[0], "sequence": rec[1], "length": int(rec[2].split()[0])}
        for row, rec in zip(confined, m2star)
    ]
    return {
        "genename": req.genename,
        "m1": {"name": f"M1_{req.genename}", "sequence": d.m1, "length": len(d.m1) - req.ps},
        "confined": confined,
        "extended": [_row(d, r, i + n) for i, r in enumerate(d.extended, 1)],
        "skipped": [
            {"strand": s.hit.strand, "pam": s.hit.pam, "slot": s.hit.slot, "available": s.available}
            for s in d.skipped
        ],
        # Header-less rows of the seamless export (M2*, M1, M3, M4), for the second method tab.
        "seamless": records,
        "seamless_m2": seamless_m2,
        "warnings": list(d.warnings),
        "target": req.target,
    }


def _run(body: DesignBody) -> Design:
    try:
        return design(body.to_request())
    except SequenceError as e:
        raise HTTPException(status_code=400, detail=str(e)) from e


@router.get("/config")
def config(request: Request) -> dict:
    v = load_variants()
    return {
        "variants": list(v.variants),
        "defaults": list(v.defaults),
        "limits": {"arm": MAX_ARM, "ext": MAX_EXT, "ps": MAX_PS, "default_ext": DEFAULT_EXT},
        "direct_repeats": {k: v["rna"] for k, v in _json("attribution_rules.json")["direct_repeats"].items()},
        "example": _json("example.json"),
        "offline_species": request.app.state.local.species(),
        "ensembl_release": request.app.state.ensembl.release_cached(),
        "ga_measurement_id": request.app.state.settings.ga_measurement_id,
    }


@router.get("/templates")
def templates() -> dict:
    return _json("templates.json")


@router.get("/target/{transcript_id}")
def target(transcript_id: str, request: Request,
           source: Literal["auto", "ensembl", "bundled"] = "auto") -> dict:
    """The 403-nt window around a transcript's STOP codon.

    ``auto`` answers from the bundled table when it is the same Ensembl release as the live
    service (no network at all; the windows were verified identical to REST), and otherwise
    asks Ensembl REST, falling back to the bundled table only when the service is
    unreachable. Every answer names its source and release, so a design is never silently
    based on a different annotation than the one the user expects. ``ensembl`` / ``bundled``
    force one side.
    """
    client: ensembl.Client = request.app.state.ensembl
    local: LocalDB = request.app.state.local
    note = None
    try:
        if source == "bundled":
            t = local.target(transcript_id)
        elif source == "auto" and (table := local.table_for(transcript_id)) is not None:
            live = client.release()  # one quick, cached probe
            if live is not None and live == table.release:
                t = local.target(transcript_id)  # current: no REST call needed
            elif live is None:
                t = local.target(transcript_id)
                note = ("Ensembl REST is unreachable right now; this sequence comes from the "
                        f"bundled table (Ensembl release {t.release}).")
            else:  # the live service is newer than the table: freshness wins
                t = client.target(transcript_id, gene_hint=local.gene_name(transcript_id))
        else:
            try:
                t = client.target(transcript_id)
            except ensembl.EnsemblUnavailable:
                if source == "ensembl":
                    raise
                try:
                    t = local.target(transcript_id)
                except ensembl.TranscriptNotFound:
                    raise HTTPException(
                        503, "Ensembl REST is unreachable and this ID is not in the bundled "
                             "offline table (human, mouse, rat, zebrafish, fruit fly).") from None
                note = ("Ensembl REST is unreachable right now; this sequence comes from the "
                        f"bundled table (Ensembl release {t.release}).")
    except ensembl.InvalidTranscriptId as e:
        raise HTTPException(400, str(e)) from e
    except ensembl.TranscriptNotFound as e:
        raise HTTPException(404, str(e) if source == "bundled"
                            else "Provided transcript ID was not found.") from e
    except (ensembl.NonCoding, ensembl.UnsuitableStop) as e:
        raise HTTPException(422, str(e)) from e
    except ensembl.EnsemblUnavailable as e:
        raise HTTPException(503, "Ensembl is not reachable right now.") from e
    return {**asdict(t), "note": note,
            "suggested_name": safe_name(t.gene_name, fallback=t.transcript_id)}


@router.post("/design")
def design_endpoint(body: DesignBody) -> dict:
    return serialise(_run(body))


_MEDIA = {
    "csv": "text/csv; charset=utf-8",
    "xlsx": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
}


@router.post("/export/{fmt}")
def export_endpoint(fmt: Literal["csv", "xlsx"], body: ExportBody) -> Response:
    d = _run(body)
    seamless = body.method == "seamless"
    if fmt == "csv":
        recs = export.seamless_records(d) if seamless else export.standard_records(d, extended=body.extended)
        data = export.to_csv(recs).encode()
    else:
        sheets = export.seamless_sheets(d) if seamless else export.standard_sheets(d, extended=body.extended)
        data = export.to_xlsx(sheets)
    name = f"{body.genename}_{'seamless' if seamless else 'oligos'}.{fmt}"
    return Response(data, media_type=_MEDIA[fmt],
                    headers={"Content-Disposition": f'attachment; filename="{name}"'})
