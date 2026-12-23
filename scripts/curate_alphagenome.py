#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "alphagenome>=2.1.0",
#   "grpcio",
#   "pandas",
#   "pyarrow",
#   "python-dotenv",
# ]
# ///
"""Enrich LocusLens showcase loci with live AlphaGenome 2 & Atlas AVI scores.

NON-COMMERCIAL RESEARCH USE ONLY (https://alphagenome.google/terms).
Not for clinical diagnosis, medical advice, or training other ML models.

Usage:
  ALPHAGENOME_API_KEY=... uv run scripts/curate_alphagenome.py
  uv run scripts/curate_alphagenome.py --loci HBB BCL11A --scan-window 80
  uv run scripts/curate_alphagenome.py --list-scorers   # discover scorer names
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path

import dotenv

ROOT = Path(__file__).resolve().parent.parent
FRONTEND_DATA = ROOT / "frontend" / "public" / "data"
BACKEND_DATA = ROOT / "backend" / "app" / "data"

# Share the parsing logic with the FastAPI backend so the two cannot drift.
sys.path.insert(0, str(ROOT / "backend"))
from app.services.atlas_parsing import (  # noqa: E402
    AVI_FEATURE_SCORER,
    AVI_SCORER,
    summarize_atlas,
)


def ensure_api_key() -> str:
    dotenv.load_dotenv(os.path.expanduser("~/.env"))
    key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not key:
        sys.stderr.write(
            "ERROR: ALPHAGENOME_API_KEY is not set.\n"
            "Register at https://alphagenome.google/api (non-commercial research use only:\n"
            "https://alphagenome.google/terms) and set ALPHAGENOME_API_KEY in ~/.env or your environment.\n"
        )
        sys.exit(1)
    return key


def record_license_notice() -> None:
    lic_dir = ROOT / ".licenses"
    lic_dir.mkdir(exist_ok=True)
    ts = datetime.now(timezone.utc).isoformat()
    notice = (
        "AlphaGenome outputs are strictly for non-commercial research use only.\n"
        "Terms: https://alphagenome.google/terms\n"
        "GENCODE: https://www.ebi.ac.uk/about/terms-of-use\n"
        "No clinical diagnosis, medical advice, or training other ML models.\n"
        f"Recorded: {ts}\n"
    )
    (lic_dir / "alphagenome_model_LICENSE.txt").write_text(notice, encoding="utf-8")
    (lic_dir / "alphagenome_avi_score_LICENSE.txt").write_text(notice, encoding="utf-8")


def list_scorers(api_key: str) -> None:
    """Print the scorer names this API key is actually served.

    The constants in atlas_parsing are a best guess; the service is the
    authority. Run this first if scores come back empty.
    """
    from alphagenome.atlas import atlas
    from alphagenome.data import genome

    client = atlas.create(api_key, timeout=30)
    probe = genome.Variant.from_str("chr11:5227002:T>A")
    print("Probing Atlas with a known variant to see which scorers respond...\n")
    for name in (AVI_SCORER, AVI_FEATURE_SCORER):
        try:
            res = client.query_variant(probe, requested_scorers=[name])
            keys = sorted(res.keys()) if hasattr(res, "keys") else []
            status = f"returned {keys}" if keys else "returned NOTHING"
            print(f"  {name:34s} -> {status}")
        except Exception as exc:  # noqa: BLE001
            print(f"  {name:34s} -> ERROR: {type(exc).__name__}: {exc}")
    print(
        "\nIf a scorer returned nothing, update AVI_SCORER / AVI_FEATURE_SCORER in\n"
        "backend/app/services/atlas_parsing.py to the names shown above."
    )


def score_v2(dna, variant_scorers, genome_mod, dna_client, variant, condition) -> list[dict]:
    """Live AlphaGenome 2 multi-modality scoring, tidied to a small summary."""
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    scorer_keys = ["RNA_SEQ", "DNASE", "ATAC", "SPLICE_SITES", "SPLICE_SITE_USAGE"]
    scorers = [
        variant_scorers.RECOMMENDED_VARIANT_SCORERS[k]
        for k in scorer_keys
        if k in variant_scorers.RECOMMENDED_VARIANT_SCORERS
    ]
    scores = dna.score_variant(
        interval=interval,
        variant=variant,
        condition=condition,
        variant_scorers=scorers,
    )
    df = variant_scorers.tidy_scores(scores, stringify_objects=True)
    # tidy_scores returns None when nothing survives filtering.
    if df is None or len(df) == 0 or "raw_score" not in df.columns:
        return []
    out = []
    for out_type, grp in df.groupby("output_type"):
        best = grp.reindex(grp["raw_score"].abs().sort_values(ascending=False).index).iloc[0]
        out.append(
            {
                "output_type": str(out_type),
                "raw_score": round(float(best["raw_score"]), 5),
                "gene_name": str(best.get("gene_name", "")),
                "track_name": str(best.get("track_name", "")),
                "imputation_mode": str(best.get("imputation_mode", "")),
            }
        )
    return out


def enrich_locus(sym: str, api_key: str, scan_window: int) -> bool:
    """Populate one locus. Returns True only if real numbers were written."""
    from alphagenome.atlas import atlas
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers

    path = FRONTEND_DATA / f"locus_{sym}.json"
    if not path.exists():
        print(f"[skip] {sym}: fixture not found at {path}")
        return False

    doc = json.loads(path.read_text(encoding="utf-8"))
    atlas_client = atlas.create(api_key, timeout=30)
    dna = dna_client.create(api_key, timeout=30)

    condition = doc.get("condition_curie")
    any_populated = False

    for fv in doc.get("featured_variants", []):
        v_str = fv["id"]
        print(f"[query] {sym} {v_str} (condition={condition})")
        try:
            variant = genome.Variant.from_str(v_str)

            avi_raw_response = atlas_client.query_variant(
                variant,
                requested_scorers=[AVI_SCORER, AVI_FEATURE_SCORER],
            )
            summary = summarize_atlas(avi_raw_response)
            v2_summary = score_v2(
                dna, variant_scorers, genome, dna_client, variant, condition
            )
        except Exception as exc:  # noqa: BLE001
            # One bad variant must not abandon the run half-written.
            print(f"[error] {sym} {v_str}: {type(exc).__name__}: {exc}", file=sys.stderr)
            traceback.print_exc(limit=2, file=sys.stderr)
            fv["alphagenome"] = {
                "status": "error",
                "message": f"{type(exc).__name__}: {exc}",
                "features": [],
                "v2_scores": [],
                "research_use_only": True,
                "updated_at": datetime.now(timezone.utc).isoformat(),
            }
            continue

        populated = summary["populated"] or bool(v2_summary)
        any_populated = any_populated or populated

        if not populated:
            print(f"[empty] {sym} {v_str}: {summary.get('diagnostic', 'no scores')}", file=sys.stderr)

        fv["alphagenome"] = {
            "status": "populated" if populated else "empty_response",
            "model": "AlphaGenome 2 + Atlas AVI",
            "condition": condition,
            "avi_raw": summary["avi_raw"],
            "avi_quantile": summary["avi_quantile"],
            "top_percentile": summary["top_percentile"],
            "top_modality": summary["top_modality"],
            "features": summary["features"],
            "v2_scores": v2_summary,
            "scorers_returned": summary["scorers_returned"],
            "research_use_only": True,
            "updated_at": datetime.now(timezone.utc).isoformat(),
        }
        if not populated and "diagnostic" in summary:
            fv["alphagenome"]["message"] = summary["diagnostic"]

    # Optional dense AVI saturation scan around sequence window center
    sw = doc.get("sequence_window", {})
    if scan_window > 0 and sw.get("start") and sw.get("end"):
        mid = (int(sw["start"]) + int(sw["end"])) // 2
        half = scan_window // 2
        try:
            iv = genome.Interval(chromosome=sw["chromosome"], start=mid - half - 1, end=mid + half)
            print(f"[scan] {sym} saturation scan {sw['chromosome']}:{mid-half}-{mid+half}")
            scan_res = atlas_client.query_interval(iv, requested_scorers=[AVI_SCORER])
            doc["alphagenome_scan"] = {
                "chromosome": sw["chromosome"],
                "start": mid - half,
                "end": mid + half,
                "note": "Populated via AlphaGenome Atlas AVI query_interval",
                "scorers_returned": sorted(scan_res.keys()) if hasattr(scan_res, "keys") else [],
            }
        except Exception as exc:  # noqa: BLE001
            print(f"[error] {sym} saturation scan: {type(exc).__name__}: {exc}", file=sys.stderr)

    doc.setdefault("provenance", {})
    doc["provenance"]["alphagenome_populated"] = any_populated
    doc["provenance"]["alphagenome_updated_at"] = datetime.now(timezone.utc).isoformat()
    path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    shutil.copy2(path, BACKEND_DATA / path.name)
    state = "populated" if any_populated else "NO SCORES"
    print(f"[saved] {sym} -> {path} ({state})")
    return any_populated


def main() -> None:
    parser = argparse.ArgumentParser(description="Populate LocusLens showcase loci with live AlphaGenome 2 scores.")
    parser.add_argument("--loci", nargs="+", default=["HBB", "BCL11A", "CAPN3", "PCSK9"])
    parser.add_argument("--scan-window", type=int, default=80, help="Centered bp window for saturation AVI scan (0 to disable).")
    parser.add_argument("--list-scorers", action="store_true", help="Probe which Atlas scorer names this key is served, then exit.")
    args = parser.parse_args()

    api_key = ensure_api_key()

    if args.list_scorers:
        list_scorers(api_key)
        return

    record_license_notice()
    results = {}
    for sym in args.loci:
        results[sym] = enrich_locus(sym, api_key, args.scan_window)

    idx_path = FRONTEND_DATA / "index.json"
    if idx_path.exists():
        idx = json.loads(idx_path.read_text(encoding="utf-8"))
        for entry in idx.get("loci", []):
            lp = FRONTEND_DATA / f"locus_{entry['symbol']}.json"
            if lp.exists():
                entry["alphagenome_populated"] = json.loads(lp.read_text()).get("provenance", {}).get("alphagenome_populated", False)
        idx_path.write_text(json.dumps(idx, indent=2), encoding="utf-8")
        shutil.copy2(idx_path, BACKEND_DATA / "index.json")

    print("\n--- Summary ---")
    for sym, ok in results.items():
        print(f"  {sym:8s} {'populated' if ok else 'NO SCORES WRITTEN'}")
    if not any(results.values()):
        print(
            "\nNothing was populated. Run with --list-scorers to check the scorer\n"
            "names this API key is served, then update backend/app/services/atlas_parsing.py.",
            file=sys.stderr,
        )
        sys.exit(2)


if __name__ == "__main__":
    main()
