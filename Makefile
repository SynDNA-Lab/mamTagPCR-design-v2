.PHONY: venv install dev test run flanks reference-up reference-down capture clean

PY := $(shell [ -x .venv/bin/python ] && echo .venv/bin/python || echo python3)

venv:
	python3 -m venv .venv || uv venv .venv
	$(MAKE) dev

install:
	$(PY) -m pip install -e .

dev:
	$(PY) -m pip install -e ".[dev,pipeline,reference]" || \
	  VIRTUAL_ENV=$(CURDIR)/.venv uv pip install -e ".[dev,pipeline,reference]"

test:
	$(PY) -m pytest -q

run:
	$(PY) -m uvicorn app.main:app --host 0.0.0.0 --port 8000 --reload

# Rebuild the bundled stop-codon flank tables from Ensembl. Needs network.
flanks:
	$(PY) -m pipeline.build_flanks --all

# The legacy Shiny app, used as the reference oracle for output parity.
reference-up:
	docker build -t pcrtag-legacy reference/
	docker run -d --rm --name pcrtag-legacy -p 3838:3838 pcrtag-legacy

reference-down:
	docker rm -f pcrtag-legacy 2>/dev/null || true

capture:
	$(PY) -m reference.capture

clean:
	find . -name __pycache__ -type d -exec rm -rf {} + 2>/dev/null || true
