# PCR tagging oligo design tool

Design M1/M2 (standard) and M1/M2\*/M3/M4 (seamless) tagging oligos for
CRISPR-Cas12a-assisted PCR tagging of mammalian genes.

- Fueller et al. 2020, *J Cell Biol* — [10.1083/jcb.201910210](https://doi.org/10.1083/jcb.201910210)
- Lou et al. — seamless PCR tagging (in press)

A rewrite of the Shiny application that served `pcr-tagging.com`. **This branch is a purely static
site**: HTML, CSS and ES modules in `static/`. The design runs in the visitor's browser; transcripts
come straight from the Ensembl REST API, or, if you ship them, from bundled offline tables that are
read on demand with HTTP range requests. There is no application server, no database and nothing to
proxy, so it deploys by copying a directory to any web server.

## Status

Feature-complete. See `HANDOFF.md` for the state and `SPEC-legacy.md` for the reverse-engineered
semantics of the application being replaced. Legacy defects are fixed, not reproduced: `BUGFIX-LOG.md`
records each one (root cause, who is affected, measured blast radius, fix, test), and `make findings`
regenerates its numbers from the golden fixtures captured from the legacy app.

## Quick start

```sh
make venv       # test tooling (Python); needs Node.js >= 22 for the design core's tests
make test       # oracle gate + divergence registry + Node unit tests + pipeline (+ browser tests)
make run        # http://localhost:8000  (static/ with Range support)
make flanks     # optional: build the offline Ensembl fallback tables (network, ~10 min, ~3 GB download)
make test-ui    # only the browser tests (need Chromium)
```

The tool itself needs none of that: any static file server will do for the page. Range support is
only required for the optional offline tables (see below).

## How it is put together

```
static/               the whole site; copy its contents to the web root
  index.html style.css app.js         page, styles, UI (renders results; no sequence logic)
  core/               the design core, plain ES modules shared by the page and the tests
    sequence variants pam crrna attribution oligos design annotate export xlsx   the science
    api.js            request validation, JSON shape of a design, CSV/XLSX downloads
    ensembl.js        Ensembl REST client (browser fetch, typed errors, release probe)
    flanks.js         offline tables, read with two range requests per lookup
    target.js         bundled-first / Ensembl / outage fallback decision
  data/               Cas12a variants, attribution rules, template cassettes (JSON)
  flanks/             OPTIONAL offline tables, generated (gitignored): index.json + *.keys + *.rec
  assets/ downloads/  figures, plasmid sequence zip, template list
  config.json         site settings (analytics off by default)
pipeline/             builds flanks/ from the Ensembl FTP site (Python, build time only)
tools/                design.mjs (CLI over the core), serve.py (dev server), check_deploy.mjs, lookup.mjs
tests/                pytest: oracle gate (drives the JS core through tests/jscore.py), Node unit tests
reference/            runs the legacy Shiny app as the oracle and captures the golden fixtures
deploy/               nginx-static.conf, Dockerfile
```

The oligo sequences are the product, so the core has one implementation and the oracle gate points at
it: `tests/test_parity.py` replays 51 golden cases captured from the legacy app through
`tools/design.mjs` and requires every difference to be explained by a registered divergence
(`tests/divergences.py`). Scripted use is the same CLI (`echo '{"op":"design","body":{...}}' | node tools/design.mjs`)
or `import { designJson } from './static/core/api.js'`.

## Deployment

Copy the contents of `static/` to the web root of any web server. Two deployments are supported:

| | size | transcripts | needs |
|---|---|---|---|
| **Ensembl only** | ~5 MB | from `rest.ensembl.org` (a lookup is two calls) | any static server |
| **With offline tables** | ~73 MB | bundled table when it is the current Ensembl release (no network), Ensembl otherwise, bundled table again when Ensembl is down | a server that honours **HTTP Range** on `flanks/` |

In the second, **which source answers first** is a site setting, `transcript_source` in `static/config.json`:

| value | behaviour | cost per lookup |
|---|---|---|
| `"auto"` (default) | a bundled table that is the *current* Ensembl release answers; Ensembl is asked only for ids that are not bundled or when its release is newer; the table also covers an outage | ~65 ms, two range requests, no REST lookup |
| `"ensembl-first"` | Ensembl is the authority: REST first, the bundled table only when Ensembl cannot be reached (an answer from Ensembl, even "not found", is never overridden) | two sequential REST calls: 0.1-1.7 s from a fast link, several seconds on a slow one |

Either way the retrieval line names the source and the Ensembl release. An unknown value falls back to
`"auto"` with a console warning. To drop the offline tables entirely, simply do not deploy `flanks/`.

For the second deployment, run `make flanks` first (it writes `static/flanks/`), then deploy. With nginx use
`deploy/nginx-static.conf` — it documents the one trap that matters:

> **gzip and byte ranges do not mix.** nginx cannot serve a range of a response it compresses on the
> fly, so with `gzip on` for `flanks/` it silently answers `200` with the whole file (up to 31 MB)
> instead of `206` with the 8 KB / 121-byte slice the page asked for. The shipped config switches gzip
> off for that directory only. The same applies to a CDN or reverse proxy in front: it must pass
> `Range`/`Accept-Ranges`/`Content-Range` through untouched.

Verify any deployment (checks the module MIME types, `206` with the exact slice and no
`Content-Encoding` for every species):

```sh
make check-deploy URL=https://pcr-tagging.example.org/      # == node tools/check_deploy.mjs <url>
```

Or as a container: `make flanks && make docker && docker run -p 8080:80 pcr-tagging`.

Why the tables are laid out the way they are: each species has a sorted `*.keys` file (8 bytes per
transcript) and a `*.rec` file (121 bytes per transcript: the 2-bit-packed 403-nt window plus the gene
name). `index.json` carries every 1024th key, so a lookup binary-searches in memory, reads one 8 KB key
block and one 121-byte record — two requests, ~8 KB, whichever species it is. Nothing else is ever
downloaded, so a visitor who only looks up human genes never touches the mouse or fly files. Measured on
Ensembl 116: 547,065 transcripts, 68 MB, ~65 ms per lookup through nginx, windows identical to live REST
(75/75 random transcripts, 15 per species).

The page calls `rest.ensembl.org` from the visitor's browser (Ensembl allows this: `access-control-allow-origin: *`),
so the visitor's IP address goes to Ensembl, and an institutional block of that host affects the visitor,
not the server. Add that to the privacy text. The bundled tables cover the five species when it happens.

## Template cassette list

`static/data/templates.json` is the single source of the list of template cassettes (tag, reference, sizes,
Addgene and plasmids.eu ids, and the `citation` of the publication that describes the cassettes). The
**Template cassettes** tab renders the list, and
`static/downloads/template_list.pdf` is generated from it (A4, two pages, the citation printed under the table and linked to its DOI):

```sh
pip install -e ".[docs]"      # reportlab (part of the dev extra)
make template-list            # == python tools/make_template_list.py
```

Edit `templates.json`, run `make template-list`, commit both. `tests/test_template_list.py` fails when the
PDF and the JSON disagree (rows, sizes, links, and the group labels being centred over their columns on
both pages). The PDF used to be a separately typeset LaTeX file (pdfTeX, June 2022) whose source is not in
either repository; it is replaced by this generated one. `pMaCTag-sequences.zip` (the plasmid sequence
files) is still a hand-maintained download.

## Analytics

Off by default. Nothing is loaded and no cookie is set unless `config.json` (next to `index.html`)
contains a GA4 measurement id, e.g. `{ "ga_measurement_id": "G-XXXXXXXXXX" }` (the file also holds `transcript_source`, above). The event hooks are
`data-track` attributes in the page and are inert otherwise. If you enable it, the consent banner and
privacy text must match, and a Content-Security-Policy needs `www.googletagmanager.com` (see the
comments in `deploy/nginx-static.conf`).
