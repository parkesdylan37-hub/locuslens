"""LocusLens FastAPI application entrypoint."""
from __future__ import annotations

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles

from app.config import FRONTEND_DIST, get_allowed_origins, has_alphagenome_key
from app.schemas import HealthResponse, MotifScanRequest, VariantQuery
from app.services.alphagenome_service import is_sdk_installed, score_variant_live
from app.services.atlas_links import (
    build_locus_atlas_url,
    build_track_predictions_url,
    build_variant_atlas_url,
)
from app.services.genomics_clients import fetch_ensembl_gene_lookup, fetch_ensembl_ref_check
from app.services.motif_scanner import scan_variant_motifs
from app.services.showcase_store import get_index, get_locus, get_motifs

app = FastAPI(
    title="LocusLens API",
    version="0.1.0",
    description=(
        "Interactive regulatory variant exploration API powered by AlphaGenome 2 "
        "(non-commercial research use only: https://alphagenome.google/terms), "
        "Ensembl, ClinVar, gnomAD, GTEx, ENCODE cCREs, and JASPAR."
    ),
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=get_allowed_origins(),
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)


@app.get("/api/health", response_model=HealthResponse)
def health() -> HealthResponse:
    idx = get_index()
    return HealthResponse(
        status="ok",
        alphagenome_key_configured=has_alphagenome_key(),
        alphagenome_sdk_installed=is_sdk_installed(),
        showcase_loci=[item["symbol"] for item in idx.get("loci", [])],
        extra={"assembly": idx.get("assembly", "GRCh38")},
    )


@app.get("/api/loci")
def list_loci():
    return get_index()


@app.get("/api/loci/{symbol}")
def read_locus(symbol: str):
    doc = get_locus(symbol)
    if not doc:
        raise HTTPException(status_code=404, detail=f"Showcase locus '{symbol}' not found")
    return doc


@app.get("/api/motifs")
def read_motifs():
    return get_motifs()


@app.post("/api/motifs/scan")
def scan_motifs(req: MotifScanRequest):
    motifs = get_motifs()
    try:
        return scan_variant_motifs(
            sequence=req.sequence,
            seq_start=req.seq_start,
            mut_pos=req.mut_pos,
            alt_base=req.alt_base,
            motifs=motifs,
            motif_ids=req.motif_ids,
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/api/analyze/variant")
async def analyze_variant(req: VariantQuery):
    chrom, pos_s, _ = req.variant.split(":")
    pos = int(pos_s)
    interval = f"{chrom}:{max(1, pos - 2500)}-{pos + 2500}"

    atlas_url = build_variant_atlas_url(
        req.variant,
        biosample=req.biosample,
        modalities=req.modalities,
        focus_tf=req.focus_tf,
        interval=interval,
    )
    locus_url = build_locus_atlas_url(
        interval,
        biosample=req.biosample,
        modalities=req.modalities,
        focus_tf=req.focus_tf,
    )
    active_md = "SPLICE_JUNCTIONS" if any(m.upper().startswith("SPLICE") for m in req.modalities) else "RNA_SEQ"
    predictions_url = build_track_predictions_url(
        req.variant,
        interval=interval,
        active_modality=active_md,
        legend_title=f"{req.gene or req.variant} ({req.biosample})",
    )

    ref_check = None
    ref_error = None
    try:
        ref_check = await fetch_ensembl_ref_check(req.variant)
    except Exception as exc:  # noqa: BLE001
        ref_error = str(exc)

    alphagenome_result = score_variant_live(
        req.variant,
        condition_curie=req.condition_curie,
        modalities=req.modalities,
    )

    return {
        "variant": req.variant,
        "biosample": req.biosample,
        "interval": interval,
        "atlas_urls": {
            "variant": atlas_url,
            "locus": locus_url,
            "track_predictions": predictions_url,
        },
        "ref_check": ref_check,
        "ref_error": ref_error,
        "alphagenome": alphagenome_result,
        "research_use_only": True,
    }


@app.get("/api/lookup/gene/{symbol}")
async def lookup_gene(symbol: str):
    showcase = get_locus(symbol)
    if showcase:
        return {"source": "showcase", "locus": showcase}
    try:
        gene = await fetch_ensembl_gene_lookup(symbol)
        return {"source": "ensembl_live", "gene": gene}
    except Exception as exc:
        raise HTTPException(status_code=404, detail=f"Gene '{symbol}' lookup failed: {exc}") from exc


if FRONTEND_DIST.exists():
    app.mount("/", StaticFiles(directory=str(FRONTEND_DIST), html=True), name="static")
