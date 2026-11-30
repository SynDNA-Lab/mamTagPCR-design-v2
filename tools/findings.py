"""Measure every divergence from the legacy oracle: the numbers behind BUGFIX-LOG.md.

    make findings          # prints markdown to stdout

Runs each golden case through the new code and the registry in tests/divergences.py,
so the figures quoted in the bug-fix report are computed, not estimated.
"""

from __future__ import annotations

import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tests.divergences import compare  # noqa: E402
from tests.test_parity import (  # noqa: E402
    TARGETS, VARIANT_SETS, _all_cases, _csv_rows, _ctx, _records, _request, design,
)


def main() -> None:
    claims: Counter = Counter()
    cases_by_id: dict[str, set[str]] = defaultdict(set)
    examples: dict = {}
    n_cases = n_rows = identical = 0
    for p in _all_cases():
        path, case = p.values
        old = _csv_rows((path / "fueller.csv").read_text())
        new = _records(design(_request(case)), "fueller", bool(case["extended"]))
        c = compare(old, new, _ctx(case), label=path.name, examples=examples)
        n_cases += 1
        n_rows += len(old) - 2  # blank separator + M1
        identical += not c
        for k, v in c.items():
            claims[k] += v
            cases_by_id[k].add(path.name)
    print(f"# Divergence footprint over the golden matrix\n")
    print(f"- {n_cases} cases with an oracle table, {n_rows} table rows (standard CSV)")
    print(f"- {identical} cases byte-identical; every other difference is explained below\n")
    print("| id | rows explained | cases affected |\n|---|---|---|")
    for k in sorted(claims, key=lambda s: int(s[1:])):
        print(f"| {k} | {claims[k]} | {len(cases_by_id[k])} |")
    print("\n## One example per id (legacy row -> new row)\n")
    for k in sorted(examples, key=lambda s: int(s[1:])):
        label, old, new = examples[k]
        print(f"**{k}** — `{label}`\n\n    legacy: {old}\n    new:    {new}\n")


if __name__ == "__main__":
    main()
