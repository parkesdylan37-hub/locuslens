"""AlphaGenome 2 & Atlas AVI live integration service.

Outputs are strictly for non-commercial research use only
(https://alphagenome.google/terms). Never frame scores as clinical diagnoses.
"""
from __future__ import annotations

import importlib.util
import os
from typing import Any

from app.config import has_alphagenome_key


def is_sdk_installed() -> bool:
    return importlib.util.find_spec("alphagenome") is not None


def score_variant_live(
    variant_str: str,
    condition_curie: str | None = None,
    modalities: list[str] | None = None,
) -> dict[str, Any]:
    """Run live AlphaGenome 2 variant scoring + Atlas AVI lookup if configured."""
    if not has_alphagenome_key():
        return {
            "status": "missing_api_key",
            "research_use_only": True,
            "terms_url": "https://alphagenome.google/terms",
            "register_url": "https://alphagenome.google/api",
            "message": (
                "ALPHAGENOME_API_KEY is not configured on this server. Register at "
                "https://alphagenome.google/api (non-commercial research use only) to enable live scoring."
            ),
        }

    if not is_sdk_installed():
        return {
            "status": "missing_sdk",
            "research_use_only": True,
            "message": "Install optional dependency group: uv pip install -e '.[alphagenome]'",
        }

    from alphagenome.atlas import atlas
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers

    from app.services.atlas_parsing import (
        AVI_FEATURE_SCORER,
        AVI_SCORER,
        summarize_atlas,
    )

    api_key = os.environ["ALPHAGENOME_API_KEY"].strip()
    variant = genome.Variant.from_str(variant_str)

    # Precomputed Atlas AVI score + per-modality feature importances.
    # query_variant returns Mapping[scorer_name -> AnnData]: raw scores in .X,
    # calibrated scores in the 'quantiles' layer, feature names in .var.
    atlas_client = atlas.create(api_key, timeout=30)
    avi_response = atlas_client.query_variant(
        variant,
        requested_scorers=[AVI_SCORER, AVI_FEATURE_SCORER],
    )
    summary = summarize_atlas(avi_response)

    # Live AlphaGenome 2 multi-modality variant scoring (always pair RNA_SEQ with splicing)
    req_mods = [m.upper() for m in (modalities or ["RNA_SEQ", "DNASE", "ATAC"])]
    if any(m.startswith("SPLICE") for m in req_mods):
        for m in ("RNA_SEQ", "SPLICE_SITES", "SPLICE_SITE_USAGE"):
            if m not in req_mods:
                req_mods.append(m)

    dna = dna_client.create(api_key, timeout=30)
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    scorers = [
        variant_scorers.RECOMMENDED_VARIANT_SCORERS[m]
        for m in req_mods
        if m in variant_scorers.RECOMMENDED_VARIANT_SCORERS
    ]
    scores = dna.score_variant(
        interval=interval,
        variant=variant,
        condition=condition_curie,
        variant_scorers=scorers,
    )
    df = variant_scorers.tidy_scores(scores, stringify_objects=True)
    v2_scores = []
    # tidy_scores returns None when nothing survives filtering.
    if df is not None and len(df) > 0 and "raw_score" in df.columns:
        for out_type, grp in df.groupby("output_type"):
            best = grp.reindex(grp["raw_score"].abs().sort_values(ascending=False).index).iloc[0]
            v2_scores.append(
                {
                    "output_type": str(out_type),
                    "raw_score": round(float(best["raw_score"]), 5),
                    "gene_name": str(best.get("gene_name", "")),
                    "track_name": str(best.get("track_name", "")),
                    "imputation_mode": str(best.get("imputation_mode", "")),
                }
            )

    populated = summary["populated"] or bool(v2_scores)
    result = {
        "status": "ok" if populated else "empty_response",
        "model": "AlphaGenome 2 + Atlas AVI",
        "research_use_only": True,
        "terms_url": "https://alphagenome.google/terms",
        "condition": condition_curie,
        "avi_raw": summary["avi_raw"],
        "avi_quantile": summary["avi_quantile"],
        "top_percentile": summary["top_percentile"],
        "percentile_rank": summary["percentile_rank"],
        "top_modality": summary["top_modality"],
        "features": summary["features"],
        "v2_scores": v2_scores,
        "scorers_returned": summary["scorers_returned"],
    }
    if not populated and "diagnostic" in summary:
        result["message"] = summary["diagnostic"]
    return result
