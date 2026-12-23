#!/usr/bin/env python3
"""Anonymous usage statistics from the nginx access log of deploy/nginx-static.conf.

    python tools/usage_stats.py /var/log/nginx/pcr-tagging.access.log*          # markdown tables
    python tools/usage_stats.py --json /var/log/nginx/pcr-tagging.access.log    # machine readable

Reads the privacy log format (anonymised address, time, request line, status, bytes, referring HOST, user
agent; see the comments in deploy/nginx-static.conf) and prints per-day counts. Compressed rotations
(*.gz) are read too. Nothing is written anywhere: keep the printed numbers, and let logrotate delete the logs
after 30 days.

What this can and cannot count: the design runs in the visitor's browser, so the log shows page loads,
downloads of the template list and the plasmid zip, and offline transcript lookups (each one is exactly one
206 response for a flanks/*.rec file). It does NOT show design runs, CSV/XLSX downloads (generated in the
browser) or transcripts retrieved from Ensembl directly. "Visitors" are distinct (anonymised address, user
agent) pairs seen on the page-load requests of that day, computed in memory and not stored; they are an
approximation (one address can be many people, one person several addresses).
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

LINE = re.compile(
    r'^(?P<ip>\S+) \[(?P<time>[^\]]+)\] "(?P<method>\S+) (?P<path>\S*) (?P<proto>[^"]*)" '
    r'(?P<status>\d{3}) (?P<bytes>\d+) "(?P<ref>[^"]*)" "(?P<ua>[^"]*)"$'
)
BOT = re.compile(r"bot|crawl|spider|slurp|facebookexternalhit|preview|monitor|uptime|python-requests|curl|wget|headless", re.I)
PAGES = {"/", "/index.html"}
DOWNLOADS = {"/downloads/template_list.pdf": "template list (pdf)", "/downloads/pMaCTag-sequences.zip": "plasmid sequences (zip)"}
LOOKUP = re.compile(r"^/flanks/[^/]+\.rec$")


def browser(ua: str) -> str:
    for needle, name in (("Edg/", "Edge"), ("OPR/", "Opera"), ("Firefox/", "Firefox"), ("Chrome/", "Chrome"),
                         ("CriOS/", "Chrome"), ("FxiOS/", "Firefox"), ("Safari/", "Safari")):
        if needle in ua:
            return name
    return "other"


def _open(path: Path):
    return gzip.open(path, "rt", errors="replace") if path.suffix == ".gz" else open(path, errors="replace")


def parse(lines):
    """Yield dicts for well-formed lines; malformed lines are counted by the caller."""
    for raw in lines:
        m = LINE.match(raw.rstrip("\n"))
        yield m.groupdict() if m else None


def collect(paths) -> dict:
    days: dict[str, dict] = defaultdict(lambda: {
        "page_views": 0, "visitors": set(), "offline_lookups": 0, "bot_requests": 0,
        "downloads": Counter(), "client_errors": 0, "server_errors": 0, "browsers": Counter(), "referrers": Counter(),
    })
    unparsed = 0
    for path in paths:
        with _open(Path(path)) as f:
            for rec in parse(f):
                if rec is None:
                    unparsed += 1
                    continue
                day = datetime.strptime(rec["time"], "%d/%b/%Y:%H:%M:%S %z").strftime("%Y-%m-%d")
                d, status, p = days[day], int(rec["status"]), rec["path"]
                if status >= 500:
                    d["server_errors"] += 1
                elif status >= 400:
                    d["client_errors"] += 1
                if BOT.search(rec["ua"]) or rec["ua"] in ("", "-"):
                    d["bot_requests"] += 1
                    continue
                if rec["method"] == "GET" and p in PAGES and status in (200, 304):
                    d["page_views"] += 1
                    d["visitors"].add((rec["ip"], rec["ua"]))
                    d["browsers"][browser(rec["ua"])] += 1
                    if rec["ref"] not in ("-", ""):
                        d["referrers"][rec["ref"]] += 1
                elif rec["method"] == "GET" and status in (200, 206) and p in DOWNLOADS:
                    d["downloads"][DOWNLOADS[p]] += 1
                elif rec["method"] == "GET" and status == 206 and LOOKUP.match(p):
                    d["offline_lookups"] += 1
    out = {}
    for day in sorted(days):
        d = days[day]
        out[day] = {**d, "visitors": len(d["visitors"]), "downloads": dict(d["downloads"]),
                    "browsers": dict(d["browsers"]), "referrers": dict(d["referrers"].most_common(10))}
    return {"days": out, "unparsed_lines": unparsed}


def markdown(stats: dict) -> str:
    days = stats["days"]
    rows = ["| day | page views | visitors (approx.) | offline lookups | downloads | bot requests | 4xx | 5xx |", "|---|---|---|---|---|---|---|---|"]
    for day, d in days.items():
        rows.append(f"| {day} | {d['page_views']} | {d['visitors']} | {d['offline_lookups']} | {sum(d['downloads'].values())} "
                    f"| {d['bot_requests']} | {d['client_errors']} | {d['server_errors']} |")
    if days:
        tot = lambda k: sum(d[k] for d in days.values())
        rows.append(f"| **total** | {tot('page_views')} | {tot('visitors')} | {tot('offline_lookups')} | "
                    f"{sum(sum(d['downloads'].values()) for d in days.values())} | {tot('bot_requests')} | {tot('client_errors')} | {tot('server_errors')} |")
    br, ref, dl = Counter(), Counter(), Counter()
    for d in days.values():
        br.update(d["browsers"]); ref.update(d["referrers"]); dl.update(d["downloads"])
    fmt = lambda c: ", ".join(f"{k} {v}" for k, v in c.most_common()) or "-"
    rows += ["", f"Browsers: {fmt(br)}", f"Referring sites: {fmt(ref)}", f"Downloads: {fmt(dl)}"]
    if stats["unparsed_lines"]:
        rows.append(f"Lines not in the privacy log format (ignored): {stats['unparsed_lines']}")
    return "\n".join(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("logs", nargs="+", type=Path)
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    stats = collect(a.logs)
    print(json.dumps(stats, indent=1) if a.json else markdown(stats))
    return 0


if __name__ == "__main__":
    sys.exit(main())
