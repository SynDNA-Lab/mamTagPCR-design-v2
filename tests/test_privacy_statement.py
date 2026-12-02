"""The privacy statement on the Impressum page must say what the shipped configuration does.

The statement is only true if the deployment uses deploy/nginx-static.conf as shipped, so the facts it states
(logged fields, anonymisation, retention, no cookies, no third-party loads) are compared with the files that
implement them. Change the configuration and the statement together.
"""

from __future__ import annotations

import html as htmllib
import re
from pathlib import Path

import pytest

from tools.check_release import placeholders

ROOT = Path(__file__).resolve().parent.parent
HTML = (ROOT / "static" / "index.html").read_text()
CONF = (ROOT / "deploy" / "nginx-static.conf").read_text()
LOGROTATE = (ROOT / "deploy" / "logrotate-pcr-tagging").read_text()
STATEMENT = htmllib.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", HTML[HTML.index('id="privacy"'):HTML.index("</section>", HTML.index('id="privacy"'))])))
_cut = STATEMENT.index("Deutsch \u2013 Datenschutzerkl")
EN, DE = STATEMENT[:_cut], STATEMENT[_cut:]


def _log_format() -> str:
    m = re.search(r"log_format privacy (.*?);", CONF, re.S)
    return " ".join(re.findall(r"'([^']*)'", m.group(1)))


def test_the_log_format_records_exactly_the_fields_the_statement_lists():
    fmt = _log_format()
    assert set(re.findall(r"\$\w+", fmt)) == {
        "$ip_anonymized", "$time_local", "$request_method", "$uri", "$server_protocol",
        "$status", "$body_bytes_sent", "$referer_host", "$http_user_agent"}
    # what the statement says is NOT recorded really is not
    for forbidden in ("$remote_addr", "$request ", "$request_uri", "$args", "$query_string", "$http_referer", "$http_cookie", "$request_body"):
        assert forbidden not in fmt + " ", forbidden
    for word in ("shortened", "date and time", "query string", "status code", "host name only", "user agent"):
        assert word in EN, word


def test_the_access_log_uses_that_format_and_the_error_log_is_restricted_to_critical_errors():
    assert re.search(r"access_log\s+\S+\s+privacy;", CONF)
    assert re.search(r"error_log\s+\S+\s+crit;", CONF)
    assert "critical errors" in EN and "critical" in DE.replace("kritische", "critical")


def _map_rules(name: str) -> list[tuple[str, str]]:
    body = re.search(r"map [^{]*\$" + name + r"\s*\{(.*?)\n\}", CONF, re.S).group(1)
    return re.findall(r'^\s*("?[^\s"]*"?|"[^"]*")\s+([^;]+);', body, re.M)


def _anonymise(addr: str) -> str:
    """Evaluate the three nginx maps of the shipped config in Python (named groups are PCRE and Python alike)."""
    def apply(name: str, value: str, default: str, subst: dict) -> str:
        for pattern, result in re.findall(r'^\s*("(?:~)?[^"]*")\s+([^;#]+?)\s*;', re.search(r"map [^{]*\$" + name + r"\s*\{(.*?)\n\}", CONF, re.S).group(1), re.M):
            pattern = pattern.strip('"')
            if pattern.startswith("~"):
                m = re.search(pattern[1:], value)
                if m:
                    return result.replace("$ip", m.groupdict().get("ip", "")) if result.strip() == "$ip" else result
            elif pattern == value:
                return result
        return default
    a1 = apply("ip_anonym1", addr, "0.0.0.0", {})
    a2 = apply("ip_anonym2", addr, ".0", {})
    return apply("ip_anonymized", a1 + a2, "0.0.0.0", {})


@pytest.mark.parametrize("addr,want", [
    ("203.0.113.57", "203.0.113.0"), ("10.1.2.3", "10.1.2.0"),
    ("2001:db8:85a3:8d3:1319:8a2e:370:7348", "2001:db8::"), ("2001:db8::1", "2001:db8::"),
    ("::ffff:192.0.2.7", "192.0.2.0"), ("::1", "0.0.0.0"), ("garbage", "0.0.0.0"),
])
def test_addresses_are_shortened_before_they_are_written_as_the_statement_says(addr, want):
    """Same expectations as checked against a real nginx 1.27 container when the config was written."""
    assert _anonymise(addr) == want
    assert "last block is replaced by 0" in EN and "first 32 bits" in EN


def test_the_retention_in_the_statement_is_the_one_logrotate_enforces():
    days = int(re.search(r"^\s*rotate\s+(\d+)", LOGROTATE, re.M).group(1))
    assert days == 30
    assert f"deleted after {days} days" in EN and f"nach {days} Tagen" in DE
    assert re.search(r"^\s*daily", LOGROTATE, re.M)


def test_the_statement_names_the_browser_storage_key_the_page_really_uses():
    keys = set(re.findall(r"localStorage\.(?:get|set)Item\('([^']+)'", HTML + (ROOT / "static" / "app.js").read_text()))
    assert keys == {"pcrtag-theme"}
    assert "pcrtag-theme" in EN and "pcrtag-theme" in DE


def test_the_page_sets_no_cookies_and_loads_nothing_from_third_parties():
    code = HTML + "".join(p.read_text() for p in (ROOT / "static").glob("**/*.js") if "flanks" not in p.parts)
    assert "document.cookie" not in code and "sessionStorage" not in code
    # no external scripts, styles, fonts or images are referenced by the page
    assert not re.findall(r'<(?:script|link|img|iframe)[^>]+(?:src|href)="https?://', HTML.replace("rel=\"noopener\"", ""))
    assert not re.findall(r"@import|url\(\s*['\"]?https?://", (ROOT / "static" / "style.css").read_text())
    # the only hosts the code ever fetches from or loads scripts from: Ensembl (on request) and, only if switched on
    # in config.json, Google Tag Manager. Everything else in the code is a link the visitor clicks.
    js = "".join(p.read_text() for p in (ROOT / "static").glob("*.js")) + (ROOT / "static" / "core" / "ensembl.js").read_text()
    loads = {h for line in js.splitlines() if re.search(r"fetch\(|src:|SERVER\s*=", line) for h in re.findall(r"https://([a-z0-9.-]+)", line)}
    assert loads <= {"rest.ensembl.org", "www.googletagmanager.com"}, loads
    links = set(re.findall(r"https://([a-z0-9.-]+)", js)) - loads
    assert links <= {"www.addgene.org", "www.ensembl.org"}, links
    assert "rest.ensembl.org" in EN and "rest.ensembl.org" in DE


def test_analytics_default_matches_the_statement():
    cfg = (ROOT / "static" / "config.json").read_text()
    assert re.search(r'"ga_measurement_id"\s*:\s*null', cfg)
    assert "does not use web analytics" in EN


def test_both_language_versions_cover_the_same_nine_sections_and_the_same_rights():
    for text, n in ((EN, 9), (DE, 9)):
        assert len(re.findall(r"\b[1-9]\. [A-ZÄÖÜ]", text)) >= n
    for article in ("Art. 15", "Art. 16", "Art. 17", "Art. 18", "Art. 20", "Art. 21", "Art. 6"):
        assert article in EN and article in DE, article
    assert "Landesbeauftragte" in EN and "Landesbeauftragte" in DE


def test_unresolved_placeholders_are_highlighted_and_found_by_the_release_check():
    todo = placeholders(HTML)
    assert len(todo) == 8  # four facts only the university can confirm, in both languages
    assert any("data protection officer" in t for t in todo) and any("Datenschutzbeauftragte" in t for t in todo)
    assert placeholders('<p>fine</p><mark class="todo">[x <b>y</b>]</mark>') == ["[x y]"]
    assert placeholders("<p>clean</p>") == []
