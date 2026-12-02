.PHONY: venv dev test test-ui docker findings run flanks check-deploy check-release usage-stats template-list reference-up reference-down capture clean

# Forward the sandbox proxy (and its CA) into the build when present.
PROXY_ARGS := $(if $(HTTPS_PROXY),--build-arg HTTPS_PROXY=$(HTTPS_PROXY) --build-arg HTTP_PROXY=$(HTTP_PROXY)) $(if $(PROXY_CA_CERT_B64),--build-arg PROXY_CA_CERT_B64=$(PROXY_CA_CERT_B64))

# A .venv is only used if it was created on THIS machine (`make venv` stamps it). A venv
# copied or mounted from another OS/arch has a python symlink into a foreign filesystem;
# on macOS that resolves to /usr/bin/python3, the stub that asks to install the Xcode
# command line tools ("xcode-select: Failed to locate 'python'").
HOST := $(shell uname -sm)
PY := $(shell [ -x .venv/bin/python ] && [ "`cat .venv/.host 2>/dev/null`" = "$(HOST)" ] && echo .venv/bin/python || echo python3)

# Prefers uv (no system Python needed: `brew install uv`), else python3 -m venv.
# --clear replaces a venv that was created on another machine.
venv:
	if command -v uv >/dev/null 2>&1; then uv venv --clear --python 3.12 .venv; else python3 -m venv --clear .venv; fi
	echo "$(HOST)" > .venv/.host
	$(MAKE) dev

dev:
	$(PY) -m pip install -e ".[dev,pipeline,reference]" || \
	  VIRTUAL_ENV=$(CURDIR)/.venv uv pip install -e ".[dev,pipeline,reference]"
	@command -v node >/dev/null || echo "NOTE: Node.js >= 22 is needed for the tests (the design core is JavaScript): brew install node"

# Oracle gate, divergence registry, Node unit tests, pipeline tests (and the browser tests when
# Chromium is available).
test:
	$(PY) -m pytest -q

# Browser tests (need Chromium; PCRTAG_CHROMIUM overrides the path).
test-ui:
	$(PY) -m pytest -q -m ui

# nginx image of the static site, offline tables baked in (run `make flanks` first).
docker:
	docker build -f deploy/Dockerfile -t pcr-tagging .

# Verify a deployed site serves what the page needs (Range requests, no gzip on flanks/):
#   make check-deploy URL=https://pcr-tagging.example.org/
check-deploy:
	node tools/check_deploy.mjs $(URL)

# Anonymous usage statistics from the nginx access log(s):  make usage-stats LOG='/var/log/nginx/pcr-tagging.access.log*'
usage-stats:
	$(PY) tools/usage_stats.py $(LOG)

# Fails while the privacy statement still has unresolved placeholders (or analytics are on).
check-release:
	$(PY) tools/check_release.py

# Regenerate the template list PDF from static/data/templates.json (the single source of the list).
template-list:
	$(PY) tools/make_template_list.py

# Measured divergence footprint vs the legacy oracle (the numbers in BUGFIX-LOG.md).
findings:
	$(PY) tools/findings.py

# Serve static/ on http://localhost:8000 (a dev server with Range support; production is nginx).
run:
	$(PY) tools/serve.py --port 8000

# Rebuild the bundled stop-codon flank tables from Ensembl. Needs network.
flanks:
	$(PY) -m pipeline.build_flanks --all

# The legacy Shiny app, used as the reference oracle for output parity.
reference-up:
	docker build $(PROXY_ARGS) -t pcrtag-legacy -f reference/Dockerfile ../mammalian_PCR_tagging_oligo_design_tool
	docker run -d --rm --name pcrtag-legacy -p 3838:3838 pcrtag-legacy

reference-down:
	docker rm -f pcrtag-legacy 2>/dev/null || true

capture:
	$(PY) -m reference.capture

clean:
	find . -name __pycache__ -type d -exec rm -rf {} + 2>/dev/null || true
