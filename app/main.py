"""Application entry point: ``uvicorn app.main:app --host 0.0.0.0 --port 8000``.

One process, no database, no workers. Everything static is loaded once at startup; the
only runtime network dependency is Ensembl REST.
"""

from __future__ import annotations

import logging
import os
import threading
from contextlib import asynccontextmanager
from dataclasses import dataclass
from pathlib import Path

from fastapi import FastAPI, HTTPException, Request
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from jinja2 import Environment, FileSystemLoader, select_autoescape

from . import ensembl
from .api import router
from .localdb import LocalDB
from .sequence import SequenceError

ROOT = Path(__file__).resolve().parent.parent
STATIC = ROOT / "static"
log = logging.getLogger("pcr_tagging")


@dataclass(frozen=True)
class Settings:
    #: Google Analytics 4 measurement id. Unset (the default) means no tag, no third-party
    #: request and no cookie are emitted.
    ga_measurement_id: str | None = None

    @classmethod
    def from_env(cls) -> Settings:
        return cls(ga_measurement_id=os.environ.get("PCRTAG_GA_MEASUREMENT_ID") or None)


def create_app(settings: Settings | None = None, client: ensembl.Client | None = None,
               local: LocalDB | None = None) -> FastAPI:
    @asynccontextmanager
    async def lifespan(app: FastAPI):
        app.state.settings = settings or Settings.from_env()
        app.state.ensembl = client or ensembl.Client()
        app.state.local = local if local is not None else LocalDB.load()
        if len(app.state.local):
            log.info("bundled offline tables: %s", app.state.local.species())
        else:
            log.warning("no bundled flank tables in data/flanks -- run `make flanks`; "
                        "transcript lookup has no offline fallback until then")
        # Warm the live-release probe off the request path: the first lookup then pays nothing.
        threading.Thread(target=app.state.ensembl.release, daemon=True).start()
        app.state.templates = Environment(
            loader=FileSystemLoader(STATIC), autoescape=select_autoescape(["html"])
        )
        yield

    app = FastAPI(
        title="PCR tagging oligo design",
        version="0.1.0",
        description="Oligo design for CRISPR-Cas12a-assisted mammalian PCR tagging.",
        lifespan=lifespan,
    )
    app.include_router(router)

    @app.exception_handler(SequenceError)
    async def sequence_error(_request, exc: SequenceError):
        return JSONResponse(status_code=400, content={"detail": str(exc)})

    @app.get("/healthz")
    def healthz() -> dict:
        return {"ok": True}

    @app.get("/", response_class=HTMLResponse)
    def index(request: Request) -> HTMLResponse:
        tpl = request.app.state.templates.get_template("index.html")
        return HTMLResponse(tpl.render(ga_id=request.app.state.settings.ga_measurement_id))

    downloads = {"pMaCTag-sequences.zip": "application/zip", "template_list.pdf": "application/pdf"}

    @app.get("/download/{name}")
    def download(name: str) -> FileResponse:
        if name not in downloads:  # a whitelist, never a path
            raise HTTPException(404)
        return FileResponse(ROOT / "data" / name, media_type=downloads[name], filename=name)

    if STATIC.is_dir():
        app.mount("/static", StaticFiles(directory=STATIC), name="static")
    return app


app = create_app()
