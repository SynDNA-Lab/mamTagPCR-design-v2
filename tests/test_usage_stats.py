"""tools/usage_stats.py on the REAL output of deploy/nginx-static.conf, and the privacy properties of that log.

tests/fixtures/nginx/access.real.log was produced by running the shipped config in the nginx container and
sending it requests (including a query string, a referrer with a query string and an e-mail address, a bot and
a 404); regenerate it the same way if the log format changes.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

from tools.usage_stats import LINE, collect, markdown

REAL = Path(__file__).parent / "fixtures" / "nginx" / "access.real.log"


def test_every_real_line_matches_the_documented_format():
    lines = REAL.read_text().splitlines()
    assert len(lines) == 12 and all(LINE.match(l) for l in lines)


def test_the_real_log_holds_no_full_address_no_query_string_and_no_referring_path():
    text = REAL.read_text()
    assert not re.search(r"\b\d+\.\d+\.\d+\.(?!0\b)\d+\b", text.split('"')[0]), "a full IPv4 address was logged"
    for line in text.splitlines():
        assert line.split(" ")[0].endswith(".0"), line  # the address is anonymised: a.b.c.0
        assert "?" not in line.split('"')[1], line  # the request path carries no query string
        assert "alice@example.org" not in line and "utm=secret" not in line and "x=1" not in line
    assert '"www.example.org"' in text  # only the HOST of the referrer, not its path or query


def test_counts_on_the_real_log():
    s = collect([REAL])
    (day, d), = s["days"].items()
    assert day == "2026-12-02"
    assert d["page_views"] == 2  # two human page loads (the third was a bot)
    assert d["visitors"] == 2  # distinct (anonymised address, user agent) pairs: Safari and Firefox
    assert d["bot_requests"] == 1
    assert d["offline_lookups"] == 2  # one 206 for a flanks/*.rec file each; the .keys reads and index.json do not count
    assert d["downloads"] == {"template list (pdf)": 1, "plasmid sequences (zip)": 1}
    assert d["client_errors"] == 1 and d["server_errors"] == 0
    assert d["browsers"] == {"Safari": 1, "Firefox": 1}
    assert d["referrers"] == {"www.example.org": 1}
    assert s["unparsed_lines"] == 0


def test_rotated_gzip_logs_and_several_files_are_read_together(tmp_path):
    gz = tmp_path / "pcr-tagging.access.log.2.gz"
    gz.write_bytes(gzip.compress(REAL.read_bytes().replace(b"02/Dec/2026", b"01/Dec/2026")))
    empty = tmp_path / "empty.log"
    empty.write_text("")
    s = collect([gz, REAL, empty])
    assert list(s["days"]) == ["2026-12-01", "2026-12-02"] and all(d["page_views"] == 2 for d in s["days"].values())


def test_lines_in_another_format_are_ignored_and_counted(tmp_path):
    f = tmp_path / "mixed.log"
    f.write_text('1.2.3.4 - - [02/Dec/2026:07:45:36 +0000] "GET / HTTP/1.1" 200 5 "-" "x"\n' + REAL.read_text())
    s = collect([f])
    assert s["unparsed_lines"] == 1 and s["days"]["2026-12-02"]["page_views"] == 2
    assert "Lines not in the privacy log format (ignored): 1" in markdown(s)


def test_the_markdown_report_has_a_total_row():
    out = markdown(collect([REAL]))
    assert "| **total** | 2 | 2 | 2 | 2 | 1 | 1 | 0 |" in out
