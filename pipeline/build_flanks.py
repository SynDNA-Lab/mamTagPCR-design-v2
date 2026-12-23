"""Build the bundled stop-codon flank tables from Ensembl (``make flanks``).

    python -m pipeline.build_flanks --all
    python -m pipeline.build_flanks --species homo_sapiens --chroms 3     # quick trial

Per species: stream the Ensembl GTF to find the stop codon of every protein-coding
transcript, then stream the primary-assembly FASTA one chromosome at a time and cut
``200 nt + STOP + 200 nt`` in transcript orientation (the same window the REST path
returns, so both sources are interchangeable). Memory is bounded by the largest
chromosome, not the genome. Transcripts the REST path would also refuse are skipped and
counted: a stop codon split over exons (legacy TODO, retrieve_by_ENS.R:47), windows past a
chromosome end, windows with N, and windows whose bases 201-203 are not a stop codon.

Downloads are cached in ``pipeline/cache`` and are not committed.
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
import tomllib
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator

import httpx

from .flanks_format import write_index, write_species
from .seqtools import reverse_complement

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "static" / "flanks"  # served as-is by the web server; see deploy/nginx-static.conf
FLANK = 200
STOPS = {"TAA", "TAG", "TGA"}
_ATTR = re.compile(r'(\w+) "([^"]*)"')


@dataclass(frozen=True)
class Stop:
    chrom: str
    strand: str
    start: int  # 1-based inclusive, genomic (low coordinate first)
    end: int
    gene: str


# ---------------------------------------------------------------------------
# GTF / FASTA parsing (pure, unit-tested on small fixtures)
# ---------------------------------------------------------------------------


def parse_gtf(lines: Iterable[str]) -> tuple[dict[str, Stop], Counter]:
    """Stop codon of every protein-coding transcript that has exactly one 3-nt stop feature."""
    spans: dict[str, list[tuple[int, int]]] = defaultdict(list)
    meta: dict[str, tuple[str, str, str]] = {}
    for line in lines:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "stop_codon":
            continue
        attrs = dict(_ATTR.findall(f[8]))
        tid = attrs.get("transcript_id")
        if not tid:
            continue
        biotype = attrs.get("transcript_biotype") or attrs.get("gene_biotype") or "protein_coding"
        if biotype != "protein_coding":
            continue
        spans[tid].append((int(f[3]), int(f[4])))
        meta[tid] = (f[0], f[6], attrs.get("gene_name") or attrs.get("gene_id") or tid)
    stops: dict[str, Stop] = {}
    skipped: Counter = Counter()
    for tid, parts in spans.items():
        if len(parts) != 1 or parts[0][1] - parts[0][0] != 2:
            skipped["stop codon split over exons"] += 1
            continue
        chrom, strand, gene = meta[tid]
        if strand not in "+-":
            skipped["no strand"] += 1
            continue
        stops[tid] = Stop(chrom, strand, parts[0][0], parts[0][1], gene)
    return stops, skipped


def iter_fasta(lines: Iterable[str]) -> Iterator[tuple[str, Iterator[str]]]:
    """Yield (record name = first header token, lines of sequence) lazily per record."""
    it = iter(lines)
    header = None
    for line in it:
        if line.startswith(">"):
            header = line[1:].split()[0]
            break
    while header is not None:
        body: list[str] = []
        nxt = None
        for line in it:
            if line.startswith(">"):
                nxt = line[1:].split()[0]
                break
            body.append(line.strip())
        yield header, iter(body)
        header = nxt


def cut_window(chrom_seq: str, s: Stop) -> str | None:
    """200 nt + STOP + 200 nt in transcript orientation, or None if it cannot be trusted."""
    a, b = s.start - FLANK, s.end + FLANK  # 1-based inclusive
    if a < 1 or b > len(chrom_seq):
        return None
    w = chrom_seq[a - 1:b].upper()
    if s.strand == "-":
        w = reverse_complement(w)
    if len(w) != 2 * FLANK + 3 or w[FLANK:FLANK + 3] not in STOPS or set(w) - set("ACGT"):
        return None
    return w


def cut_windows(fasta_lines: Iterable[str], stops: dict[str, Stop]) -> tuple[dict, Counter]:
    by_chrom: dict[str, list[str]] = defaultdict(list)
    for tid, s in stops.items():
        by_chrom[s.chrom].append(tid)
    out: dict[str, tuple[str, str]] = {}
    skipped: Counter = Counter()
    seen = set()
    for name, body in iter_fasta(fasta_lines):
        if name not in by_chrom:
            continue
        seen.add(name)
        seq = "".join(body)
        for tid in by_chrom[name]:
            w = cut_window(seq, stops[tid])
            if w is None:
                skipped["window outside chromosome, N, or no STOP at 201-203"] += 1
            else:
                out[tid] = (stops[tid].gene, w)
    for chrom in set(by_chrom) - seen:
        skipped["chromosome missing from FASTA"] += len(by_chrom[chrom])
    return out, skipped


# ---------------------------------------------------------------------------
# Downloads
# ---------------------------------------------------------------------------


def _listing(client: httpx.Client, url: str) -> list[str]:
    r = client.get(url)
    r.raise_for_status()
    return re.findall(r'href="([^"?/][^"?]*)"', r.text)


def pick_fasta(names: list[str], chroms: set[str] | None = None) -> list[str]:
    """FASTA files to read, preferring small per-chromosome files (bounded memory, and a
    ``--chroms`` trial downloads only what it needs), then the single primary assembly."""
    def chrom_of(n: str, pat: str) -> str | None:
        m = re.search(pat, n)
        return m.group(1) if m else None

    per_chrom = [n for n in names if chrom_of(n, r"\.dna\.chromosome\.([^.]+)\.fa\.gz$")]
    pieces = [n for n in names if chrom_of(n, r"\.dna\.primary_assembly\.([^.]+)\.fa\.gz$")]
    for group, pat in ((per_chrom, r"\.dna\.chromosome\.([^.]+)\.fa\.gz$"),
                       (pieces, r"\.dna\.primary_assembly\.([^.]+)\.fa\.gz$")):
        if group:
            return [n for n in group if not chroms or chrom_of(n, pat) in chroms]
    single = [n for n in names if re.search(r"\.dna\.(primary_assembly|toplevel)\.fa\.gz$", n)]
    single.sort(key=lambda n: "primary_assembly" not in n)
    return single[:1]


def discover(client: httpx.Client, ftp: str, release: int, slug: str,
             chroms: set[str] | None = None) -> tuple[str, list[str]]:
    """GTF URL and FASTA URLs for a species (file names differ per species)."""
    gtf_dir = f"{ftp}/release-{release}/gtf/{slug}/"
    fa_dir = f"{ftp}/release-{release}/fasta/{slug}/dna/"
    gtf = [n for n in _listing(client, gtf_dir) if re.search(r"\.chr\.gtf\.gz$", n)]
    if len(gtf) != 1:
        raise RuntimeError(f"{slug}: expected one *.chr.gtf.gz in {gtf_dir}, found {gtf}")
    fa = pick_fasta(_listing(client, fa_dir), chroms)
    if not fa:
        raise RuntimeError(f"{slug}: no usable FASTA in {fa_dir} (chroms={chroms})")
    return gtf_dir + gtf[0], [fa_dir + n for n in fa]


def download(client: httpx.Client, url: str, cache: Path) -> Path:
    dest = cache / url.split("/release-", 1)[1].replace("/", "__")
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    cache.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"  downloading {url}", flush=True)
    with client.stream("GET", url) as r:
        r.raise_for_status()
        with open(tmp, "wb") as f:
            for chunk in r.iter_bytes(1 << 20):
                f.write(chunk)
    tmp.rename(dest)
    return dest


def _gz_lines(path: Path) -> Iterator[str]:
    with gzip.open(path, "rt", encoding="ascii", errors="replace") as f:
        yield from f


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------


def build_species(cfg: dict, release: int, gtf: Path, fastas: list[Path], out: Path,
                  chroms: set[str] | None = None) -> dict:
    stops, skipped = parse_gtf(_gz_lines(gtf))
    if chroms:
        stops = {t: s for t, s in stops.items() if s.chrom in chroms}
    records: dict[str, tuple[str, str]] = {}
    for fa in fastas:
        part, sk = cut_windows(_gz_lines(fa), {t: s for t, s in stops.items() if t not in records})
        records.update(part)
        skipped.update({k: v for k, v in sk.items() if k != "chromosome missing from FASTA"})
    skipped["chromosome missing from FASTA"] = 0
    skipped["no window (see above)"] = len(stops) - len(records)
    entry = write_species(out, slug=cfg["slug"], label=cfg["label"], assembly=cfg["assembly"],
                          release=str(release), records=records)
    size = sum((out / entry[k]).stat().st_size for k in ("keys", "rec"))
    return {"slug": cfg["slug"], "transcripts": len(records), "annotated_stops": len(stops),
            "skipped": {k: v for k, v in skipped.items() if v}, "bytes": size, "entry": entry}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--species", action="append", default=[])
    ap.add_argument("--chroms", default="", help="comma-separated chromosome names (trial runs)")
    ap.add_argument("--config", type=Path, default=HERE / "species.toml")
    ap.add_argument("--cache", type=Path, default=HERE / "cache")
    ap.add_argument("--out", type=Path, default=DATA)
    args = ap.parse_args(argv)
    cfg = tomllib.loads(args.config.read_text())
    todo = [s for s in cfg["species"] if args.all or s["slug"] in args.species]
    if not todo:
        ap.error("nothing to build: pass --all or --species SLUG")
    chroms = {c for c in args.chroms.split(",") if c} or None
    release, total, entries = cfg["release"], 0, []
    with httpx.Client(timeout=120, follow_redirects=True, headers={"User-Agent": "pcr-tagging-build/0.1"}) as c:
        for sp in todo:
            print(f"{sp['label']} ({sp['slug']}), Ensembl release {release}", flush=True)
            gtf_url, fa_urls = discover(c, cfg["ftp"], release, sp["slug"], chroms)
            gtf = download(c, gtf_url, args.cache)
            fastas = [download(c, u, args.cache) for u in fa_urls]
            res = build_species(sp, release, gtf, fastas, args.out, chroms)
            total += res["bytes"]
            entries.append(res["entry"])
            print(f"  {res['transcripts']:,} transcripts of {res['annotated_stops']:,} annotated "
                  f"stops, {res['bytes'] / 1e6:.1f} MB; skipped: {res['skipped'] or 'none'}", flush=True)
    write_index(args.out, entries)
    print(f"total {total / 1e6:.1f} MB in {args.out} (+ index.json)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
