#!/usr/bin/env python3
"""Pre-release checklist: things that must not go live by accident.

    make check-release          # == python tools/check_release.py

Fails (exit 1) while the privacy statement on the Impressum page still contains an unresolved placeholder
(<mark class="todo">...</mark>): the controller's legal name and address, the data protection officer, the
server operator and the legal basis for the transfer to the United Kingdom are facts only the university can
confirm. Also lists what to re-check whenever the logging or the analytics setting changes.
"""

from __future__ import annotations

import html as html_
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TODO = re.compile(r'<mark class="todo">(.*?)</mark>', re.S)


def placeholders(page: str) -> list[str]:
    return [" ".join(html_.unescape(re.sub(r"<[^>]+>", "", m)).split()) for m in TODO.findall(page)]


def main(argv=None) -> int:
    path = Path(argv[0]) if argv else ROOT / "static" / "index.html"
    todo = placeholders(path.read_text())
    if todo:
        print(f"{len(todo)} unresolved placeholder(s) in the privacy statement ({path.name}):")
        for t in todo:
            print(f"  - {t}")
        print("\nResolve them with the data protection officer, then remove the <mark class=\"todo\"> wrappers.")
        return 1
    print("privacy statement: no unresolved placeholders")
    cfg = (ROOT / "static" / "config.json").read_text()
    if re.search(r'"ga_measurement_id"\s*:\s*"G-', cfg):
        print("WARNING: analytics are switched on in config.json; the privacy statement says they are not.")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
