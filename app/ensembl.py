"""Target retrieval from Ensembl REST (replaces biomaRt + BSgenome + AnnotationHub).

Given a transcript ID this returns the 403-nt window the rest of the tool works on:
200 nt upstream of the STOP codon, the 3-nt STOP codon, 200 nt downstream, in transcript
orientation. Two REST calls (``/lookup/id`` and ``/sequence/region``) plus one for the
gene name. ``Translation.start/end`` include the STOP codon (verified against the TOMM70
example target shipped with the legacy app).

Failures are typed so the caller can decide between *user error* (bad ID, non-coding)
and *service trouble* (fall back to the bundled flank table).
"""

from __future__ import annotations

import re
import time
from dataclasses import dataclass

import httpx

SERVER = "https://rest.ensembl.org"
FLANK = 200
STOPS = {"TAA", "TAG", "TGA"}

#: Stable transcript IDs: ENS + optional species code + T + 11 digits, or FlyBase's
#: FBtr + 7 digits (``Drosophila melanogaster``); optionally followed by ``.version``.
_ID = re.compile(r"^(ENS[A-Z]{0,6}T\d{11}|FBTR\d{7})(?:\.\d+)?$", re.IGNORECASE)
#: Transcript display names: ``TOMM70-201`` (vertebrates) or ``CG10089-RE`` / ``sm-RAA`` (FlyBase).
#: Without this the gene name costs a second lookup (measured: every fruit-fly transcript).
_TX_NAME = re.compile(r"^(.+)-(?:\d{3}|R[A-Z]{1,2})$")
RELEASE_TTL = 24 * 3600  # Ensembl releases ~3x a year
RELEASE_RETRY = 60  # after a failed probe, do not ask again for this long
RELEASE_TIMEOUT = 2.0


class EnsemblError(Exception):
    """Base class."""


class InvalidTranscriptId(EnsemblError):
    """Not an Ensembl transcript ID (user error)."""


class TranscriptNotFound(EnsemblError):
    """Ensembl does not know this ID (user error)."""


class NonCoding(EnsemblError):
    """The transcript has no ORF (user error)."""


class UnsuitableStop(EnsemblError):
    """No clean STOP codon could be located (incomplete CDS, stop split across exons)."""


class EnsemblUnavailable(EnsemblError):
    """Network failure, timeout or 5xx -- the caller should fall back."""


@dataclass(frozen=True)
class Target:
    sequence: str  # 403 nt
    transcript_id: str
    gene_name: str
    species: str  # Ensembl species slug, e.g. "homo_sapiens"
    source: str  # "ensembl" | "bundled"
    release: str | None = None  # Ensembl release, when known


def normalize_id(raw: str) -> str:
    """Strip whitespace/tabs, upper-case and drop a version suffix (``ENST...5`` -> ``ENST...``).

    Mirrors app.R:273-276 / 361-364, but with a real pattern instead of the legacy
    ``grepl("*T[0-9]{11}")`` + prefix-table lookup.
    """
    cleaned = re.sub(r"\s", "", raw)
    m = _ID.match(cleaned.upper())
    if not m:
        raise InvalidTranscriptId(
            "Please provide a valid Ensembl transcript ID (e.g. ENST00000284320)."
        )
    tid = m.group(1)
    return "FBtr" + tid[4:] if tid.startswith("FBTR") else tid


class Client:
    def __init__(self, http: httpx.Client | None = None, *, retries: int = 3,
                 timeout: float = 15.0) -> None:
        self._http = http or httpx.Client(
            base_url=SERVER, timeout=timeout, headers={"User-Agent": "pcr-tagging/0.1"}
        )
        self._retries = retries
        self._release: str | None = None
        self._release_at = 0.0  # monotonic time of the last probe, successful or not

    # -- transport -------------------------------------------------------
    def _get(self, path: str, **params) -> httpx.Response:
        last: Exception | None = None
        for attempt in range(self._retries):
            try:
                r = self._http.get(path, params=params)
            except httpx.HTTPError as e:  # connect/read timeout, DNS, TLS...
                last = e
            else:
                if r.status_code == 429:  # rate limited: honour Retry-After
                    time.sleep(min(float(r.headers.get("Retry-After", 1)), 5))
                    last = EnsemblUnavailable("rate limited")
                    continue
                if r.status_code >= 500:
                    last = EnsemblUnavailable(f"Ensembl returned HTTP {r.status_code}")
                else:
                    return r
            time.sleep(0.4 * (attempt + 1))
        raise EnsemblUnavailable(str(last) if last else "Ensembl unreachable")

    def _json(self, path: str, **params) -> dict:
        r = self._get(path, **{"content-type": "application/json", **params})
        if r.status_code in (400, 404):  # Ensembl answers 400 for unknown IDs
            try:
                msg = r.json().get("error", "not found")
            except ValueError:
                msg = "not found"
            raise TranscriptNotFound(msg)
        if r.status_code != 200:
            raise EnsemblUnavailable(f"Ensembl returned HTTP {r.status_code}")
        return r.json()

    # -- API ---------------------------------------------------------------
    def release_cached(self) -> str | None:
        """The last known live release, never touching the network."""
        return self._release

    def release(self) -> str | None:
        """Current Ensembl release, re-checked after RELEASE_TTL.

        One quick probe (2 s, no retries): the caller uses it to decide whether the bundled
        tables are current, so it must never hold a request up. A failed probe is remembered
        for RELEASE_RETRY seconds and the last known value (if any) is kept.
        """
        now = time.monotonic()
        age = now - self._release_at
        fresh = self._release is not None and age < RELEASE_TTL
        recently_failed = self._release is None and self._release_at and age < RELEASE_RETRY
        if fresh or recently_failed:
            return self._release
        self._release_at = now
        try:
            r = self._http.get("/info/data", params={"content-type": "application/json"},
                               timeout=RELEASE_TIMEOUT)
            if r.status_code == 200:
                self._release = str(r.json()["releases"][0])
        except (httpx.HTTPError, ValueError, KeyError, IndexError):
            pass
        return self._release

    def target(self, raw_id: str, gene_hint: str | None = None) -> Target:
        tid = normalize_id(raw_id)
        tx = self._json(f"/lookup/id/{tid}", expand=1)
        if tx.get("object_type") != "Transcript":
            raise InvalidTranscriptId("That ID is not an Ensembl transcript.")
        tr = tx.get("Translation")
        if not tr:
            raise NonCoding("This transcript does not contain an ORF.")

        chrom, strand = tx["seq_region_name"], tx["strand"]
        lo, hi = tr["start"], tr["end"]  # genomic, ascending; includes the STOP codon
        if strand > 0:
            a, b = hi - 2 - FLANK, hi + FLANK  # STOP = hi-2..hi
        else:
            a, b = lo - FLANK, lo + 2 + FLANK  # STOP = lo..lo+2 (low coords)
        species = tx["species"]
        r = self._get(
            f"/sequence/region/{species}/{chrom}:{a}..{b}:{strand}",
            **{"content-type": "text/plain"},
        )
        if r.status_code != 200:
            raise EnsemblUnavailable(f"sequence/region returned HTTP {r.status_code}")
        seq = r.text.strip().upper()

        if len(seq) != 2 * FLANK + 3 or seq[FLANK : FLANK + 3] not in STOPS:
            # Incomplete CDS, a STOP split across exons (legacy TODO, retrieve_by_ENS.R:47),
            # or a selenoprotein. Refuse rather than return a plausible-looking wrong target.
            raise UnsuitableStop(
                "Could not locate a complete STOP codon for this transcript; "
                "please use the direct sequence input."
            )
        gene = gene_hint or self._gene_name(tx, tid)
        return Target(seq, tid, gene, species, "ensembl", self.release_cached() or self.release())

    def _gene_name(self, tx: dict, tid: str) -> str:
        """Gene symbol, without paying for a second lookup when avoidable.

        Ensembl names transcripts ``<gene>-<3 digits>`` (``TOMM70-201``), so the symbol
        is derived from ``display_name``. The gene lookup was measured at ~19 s on
        Ensembl's side (everything else ~20 ms), so it is only a last resort.
        """
        m = _TX_NAME.match(tx.get("display_name") or "")
        if m:
            return m.group(1)
        if tx.get("Parent"):
            try:
                return self._json(f"/lookup/id/{tx['Parent']}").get("display_name") or tid
            except EnsemblError:
                pass
        return tid
