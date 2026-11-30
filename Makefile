.PHONY: venv install dev test test-ui docker findings run flanks reference-up reference-down capture clean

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

install:
	$(PY) -m pip install -e .

dev:
	$(PY) -m pip install -e ".[dev,pipeline,reference]" || \
	  VIRTUAL_ENV=$(CURDIR)/.venv uv pip install -e ".[dev,pipeline,reference]"

test:
	$(PY) -m pytest -q

# Browser tests (need Chromium; PCRTAG_CHROMIUM overrides the path).
test-ui:
	$(PY) -m pytest -q -m ui

# Image with the offline tables baked in (run `make flanks` first).
docker:
	docker build -f deploy/Dockerfile -t pcr-tagging .

# Measured divergence footprint vs the legacy oracle (the numbers in BUGFIX-LOG.md).
findings:
	$(PY) tools/findings.py

run:
	$(PY) -m uvicorn app.main:app --host 0.0.0.0 --port 8000 --reload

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
