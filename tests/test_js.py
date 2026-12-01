"""Run the Node unit tests (tests/js/*.test.mjs) as part of the pytest suite, one test per file.

The design core is JavaScript, so its unit tests run under Node's built-in test runner; the oracle
gate and the divergence registry stay in pytest and drive the same code through tests/jscore.py.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
FILES = sorted((ROOT / "tests" / "js").glob("*.test.mjs"))


@pytest.mark.parametrize("path", FILES, ids=[p.stem for p in FILES])
def test_node_unit_tests(path):
    r = subprocess.run(["node", "--test", str(path)], capture_output=True, text=True, cwd=ROOT,
                       env={**os.environ, "NO_COLOR": "1"})
    assert r.returncode == 0, "\n".join(l for l in r.stdout.splitlines() if "✖" in l or "Error" in l or "expected" in l)[:3000] or r.stderr[-2000:]
