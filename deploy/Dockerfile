# Single stage: four pure-Python dependencies; the app ships its own static data.
# Build from the repository root after `make flanks` so the offline tables in data/flanks
# are part of the image (the app starts without them but then has no Ensembl fallback):
#
#   make flanks && docker build -f deploy/Dockerfile -t pcr-tagging .
FROM python:3.12-slim

WORKDIR /app
COPY pyproject.toml README.md LICENSE ./
COPY app ./app
COPY pipeline ./pipeline
COPY static ./static
COPY data ./data

RUN pip install --no-cache-dir . && \
    useradd --create-home --uid 10001 pcrtag
USER pcrtag

EXPOSE 8000
# No analytics unless asked for:  docker run -e PCRTAG_GA_MEASUREMENT_ID=G-XXXXXXXXXX ...
HEALTHCHECK --interval=30s --timeout=3s --start-period=20s \
  CMD python3 -c "import urllib.request,sys; sys.exit(0 if urllib.request.urlopen('http://127.0.0.1:8000/healthz',timeout=2).status==200 else 1)"

CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "8000"]
