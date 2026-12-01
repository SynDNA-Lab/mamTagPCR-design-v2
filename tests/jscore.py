"""Bridge to the design core, which is JavaScript (static/core/*.js).

One long-lived ``node tools/design.mjs`` process answers JSON requests line by line, so the
whole suite (the oracle gate, the divergence registry, the exhaustive attribution check) drives
exactly the code the page runs, without paying Node's start-up cost per call.
"""

from __future__ import annotations

import base64
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


class JSError(Exception):
    """An error raised by the JS core, carrying its JS class name (SequenceError, RequestError...)."""

    def __init__(self, name: str, message: str):
        super().__init__(message)
        self.name = name


class SequenceError(JSError):
    pass


class JSCore:
    def __init__(self) -> None:
        self._p = subprocess.Popen(
            ["node", str(ROOT / "tools" / "design.mjs")],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, cwd=ROOT,
        )
        self.data = self._call(op="data")

    def close(self) -> None:
        self._p.stdin.close()
        self._p.wait(timeout=10)

    def _call(self, **msg):
        self._p.stdin.write(json.dumps(msg) + "\n")
        self._p.stdin.flush()
        out = json.loads(self._p.stdout.readline())
        if "error" in out:
            e = out["error"]
            cls = SequenceError if e["name"] in ("SequenceError", "RequestError") else JSError
            raise cls(e["name"], e["message"])
        return out["ok"]

    # -- designs ------------------------------------------------------------------------
    def design(self, body: dict) -> dict:  # the JSON the page renders
        return self._call(op="design", body=body)

    def raw(self, body: dict) -> dict:  # rows with their hit/penalty/attribution objects
        return self._call(op="raw", body=body)

    def records(self, body: dict) -> list[list[str]]:
        return self._call(op="records", body=body)

    def csv(self, body: dict) -> str:
        return self._call(op="csv", body=body)

    def xlsx(self, body: dict) -> bytes:
        return base64.b64decode(self._call(op="xlsx", body=body))

    # -- building blocks ------------------------------------------------------------------
    def attribute(self, pam, slot, selected, rules=None, **opts) -> dict:
        o = {"genename": "X", "customPam": None, "customName": "", "customDr": None}
        o.update({{"custom_pam": "customPam", "custom_name": "customName", "custom_dr": "customDr"}.get(k, k): v
                  for k, v in opts.items()})
        return self._call(op="attribute", args=[pam, slot, sorted(selected), o] + ([rules] if rules else []))

    def rank(self, hit: dict, crrna: str, dr: str, ext: int) -> int:
        return self._call(op="rank", args=[hit, crrna, dr, ext])

    def search(self, target: str, selected, ext: int = 50, custom_pam: str | None = None) -> list[dict]:
        return self._call(op="search", args=[target, sorted(selected), {"ext": ext, "customPam": custom_pam}])

    def seq(self, fn: str, *args):
        return self._call(op="seq", fmt=fn, args=list(args))


def ns(obj):
    """Attribute access over the JSON a design returns (camelCase keys also as snake_case)."""
    import re
    from types import SimpleNamespace
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            out[k] = ns(v)
            out[re.sub(r"(?<!^)(?=[A-Z])", "_", k).lower()] = out[k]
        return SimpleNamespace(**out)
    if isinstance(obj, list):
        return [ns(x) for x in obj]
    return obj


_core: JSCore | None = None


def core() -> JSCore:
    global _core
    if _core is None:
        _core = JSCore()
    return _core
