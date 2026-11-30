# PCR tagging oligo design tool

Design M1/M2 (standard) and M1/M2\*/M3/M4 (seamless) tagging oligos for
CRISPR-Cas12a-assisted PCR tagging of mammalian genes.

- Fueller et al. 2020, *J Cell Biol* — [10.1083/jcb.201910210](https://doi.org/10.1083/jcb.201910210)
- Lou et al. — seamless PCR tagging (in press)

A rewrite of the Shiny application that served `pcr-tagging.com`. It runs as a
single `uvicorn` process with no database and no background workers; the only
runtime network dependency is Ensembl REST, and transcript lookup falls back to
bundled stop-codon flank tables when Ensembl is unreachable.

## Status

Feature-complete rebuild: core, API, offline fallback, frontend and deployment files are in
place; the open items are the two lab decisions in `BUGFIX-LOG.md` (D1, D12) and go-live.
See `HANDOFF.md` for the state and `SPEC-legacy.md` for the reverse-engineered semantics of
the application being replaced.

Legacy defects are fixed, not reproduced. `BUGFIX-LOG.md` records each one (root cause,
who is affected, measured blast radius, fix, test); `make findings` regenerates its numbers
from the golden fixtures captured from the legacy app.

## Quick start

```sh
make venv     # create .venv and install with dev extras
make test     # unit tests + output-parity suite
make run      # http://localhost:8000
make flanks   # optional: build the offline Ensembl fallback tables (network, ~10 min)
make test-ui  # browser tests (need Chromium)
```

## Deployment

One process, no database. Either

```sh
make flanks && make docker          # image with the offline tables baked in
docker run -d -p 8000:8000 pcr-tagging
```

or the systemd unit and nginx snippet in `deploy/` (the unit's header lists the install
steps). The app calls Ensembl REST over HTTPS; if it is unreachable, transcript lookup
answers from the bundled tables (human, mouse, rat, zebrafish, fruit fly) and says which
Ensembl release they come from. Without `data/flanks` the app still runs but has no fallback.
Nothing holds a websocket open, so proxies cannot "grey out" a session as with Shiny.

## Analytics

Off by default. Nothing is loaded and no cookie is set unless
`PCRTAG_GA_MEASUREMENT_ID` is configured.
