"""Construct valid AlphaGenome Atlas deep-links (GRCh38).

Implements the Atlas URL rules including:
- Exact chr:pos:ref>alt variant format (1-based)
- Explicit SCORER_MODALITY filters alongside ASSAY_TRANSCRIPTOR_FACTOR so RNA-seq
  and DNase tracks are never filtered out by the Assay OR group
- Mandatory RNA_SEQ co-plotting when requesting splicing modalities
"""
from __future__ import annotations

from urllib.parse import urlencode

ATLAS_BASE = "https://deepmind.google.com/science/alphagenome/atlas"
ATLAS_PREDICTIONS_BASE = f"{ATLAS_BASE}/track-predictions"

_MODALITY_FILTER_MAP = {
    "RNA_SEQ": "RNA-seq",
    "DNASE": "DNase",
    "ATAC": "ATAC-seq",
    "CAGE": "CAGE",
    "SPLICE_JUNCTIONS": "Splice junctions",
    "SPLICE_SITES": "Splice sites",
    "SPLICE_SITE_USAGE": "Splice site usage",
}


def build_variant_atlas_url(
    variant: str,
    biosample: str = "K562",
    modalities: list[str] | None = None,
    focus_tf: str | None = None,
    interval: str | None = None,
) -> str:
    mods = list(dict.fromkeys(m.upper() for m in (modalities or ["RNA_SEQ", "DNASE", "CHIP_TF"])))
    if any(m.startswith("SPLICE") for m in mods) and "RNA_SEQ" not in mods:
        mods.insert(0, "RNA_SEQ")

    filters = [f"BIOSAMPLE_NAME:{biosample}"]
    for m in mods:
        if m in _MODALITY_FILTER_MAP:
            filters.append(f"SCORER_MODALITY:{_MODALITY_FILTER_MAP[m]}")
    if focus_tf and "CHIP_TF" in mods:
        filters.append(f"ASSAY_TRANSCRIPTOR_FACTOR:{focus_tf}")

    l_items = ["avi"] + [f"section:{m}" for m in mods]
    params: dict[str, str] = {
        "q": variant,
        "m": "variant",
        "f": ",".join(filters),
        "lItems": ",".join(l_items),
    }
    if interval:
        params["i"] = interval
    return f"{ATLAS_BASE}?{urlencode(params)}"


def build_locus_atlas_url(
    interval: str,
    biosample: str = "K562",
    modalities: list[str] | None = None,
    focus_tf: str | None = None,
) -> str:
    mods = list(dict.fromkeys(m.upper() for m in (modalities or ["RNA_SEQ", "DNASE", "CHIP_TF"])))
    if any(m.startswith("SPLICE") for m in mods) and "RNA_SEQ" not in mods:
        mods.insert(0, "RNA_SEQ")

    filters = [f"BIOSAMPLE_NAME:{biosample}"]
    for m in mods:
        if m in _MODALITY_FILTER_MAP:
            filters.append(f"SCORER_MODALITY:{_MODALITY_FILTER_MAP[m]}")
    if focus_tf and "CHIP_TF" in mods:
        filters.append(f"ASSAY_TRANSCRIPTOR_FACTOR:{focus_tf}")

    l_items = ["avi"] + [f"section:{m}" for m in mods]
    params = {
        "q": interval,
        "m": "locus",
        "f": ",".join(filters),
        "lItems": ",".join(l_items),
    }
    return f"{ATLAS_BASE}?{urlencode(params)}"


def build_track_predictions_url(
    variant: str,
    interval: str,
    active_modality: str = "RNA_SEQ",
    legend_title: str | None = None,
) -> str:
    md = active_modality.upper()
    params = {
        "q": variant,
        "i": interval,
        "md": md,
    }
    if legend_title:
        params["tpLegendTitle"] = legend_title
    return f"{ATLAS_PREDICTIONS_BASE}?{urlencode(params)}"
