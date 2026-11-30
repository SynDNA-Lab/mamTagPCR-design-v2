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

Early. See `HANDOFF.md` for what exists and what comes next, and `SPEC-legacy.md`
for the reverse-engineered semantics of the application being replaced.

Legacy defects are fixed, not reproduced. `BUGFIX-LOG.md` records each one (root cause,
who is affected, measured blast radius, fix, test); `make findings` regenerates its numbers
from the golden fixtures captured from the legacy app.

## Quick start

```sh
make venv     # create .venv and install with dev extras
make test     # unit tests + output-parity suite
make run      # http://localhost:8000
```

## Analytics

Off by default. Nothing is loaded and no cookie is set unless
`PCRTAG_GA_MEASUREMENT_ID` is configured.
