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
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import dotenv

ROOT = Path(__file__).resolve().parent.parent
FRONTEND_DATA = ROOT / "frontend" / "public" / "data"
BACKEND_DATA = ROOT / "backend" / "app" / "data"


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


def enrich_locus(sym: str, api_key: str, scan_window: int) -> None:
    from alphagenome.atlas import atlas
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers

    path = FRONTEND_DATA / f"locus_{sym}.json"
    if not path.exists():
        print(f"[skip] {sym}: fixture not found at {path}")
        return

    doc = json.loads(path.read_text(encoding="utf-8"))
    atlas_client = atlas.create(api_key, timeout=30)
    dna = dna_client.create(api_key, timeout=30)

    condition = doc.get("condition_curie")
    for fv in doc.get("featured_variants", []):
        v_str = fv["id"]
        variant = genome.Variant.from_str(v_str)
        print(f"[query] {sym} {v_str} (condition={condition})")

        # 1. Precomputed Atlas AVI score + 18 biological feature attributions
        avi_res = atlas_client.query_variant(
            variant,
            requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
        )
        avi_score = getattr(avi_res, "avi_score", None)
        features = []
        fi_dict = getattr(avi_res, "feature_importance", {}) or {}
        if isinstance(fi_dict, dict):
            for k, val in sorted(fi_dict.items(), key=lambda kv: abs(float(kv[1])), reverse=True):
                features.append({"modality": k, "importance": round(float(val), 5)})

        phred = float(getattr(avi_score, "phred", 0.0)) if avi_score else None
        raw = float(getattr(avi_score, "raw", 0.0)) if avi_score else None
        top_pct = round((10 ** (-phred / 10.0)) * 100.0, 4) if phred is not None else None

        # 2. Live AlphaGenome 2 multi-modality variant scoring (paired RNA_SEQ + splicing)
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
        v2_summary = []
        if len(df) > 0 and "raw_score" in df.columns:
            for col_val, grp in df.groupby("output_type"):
                best = grp.reindex(grp["raw_score"].abs().sort_values(ascending=False).index).iloc[0]
                v2_summary.append(
                    {
                        "output_type": str(col_val),
                        "raw_score": round(float(best["raw_score"]), 5),
                        "gene_name": str(best.get("gene_name", "")),
                        "track_name": str(best.get("track_name", "")),
                        "imputation_mode": str(best.get("imputation_mode", "")),
                    }
                )

        fv["alphagenome"] = {
            "status": "populated",
            "model": "AlphaGenome 2 + Atlas AVI",
            "condition": condition,
            "avi_phred": round(phred, 3) if phred is not None else None,
            "avi_raw": round(raw, 4) if raw is not None else None,
            "top_percentile": top_pct,
            "top_modality": features[0]["modality"] if features else None,
            "features": features[:18],
            "v2_scores": v2_summary,
            "updated_at": datetime.now(timezone.utc).isoformat(),
        }

    # Optional dense AVI saturation scan around sequence window center
    sw = doc.get("sequence_window", {})
    if scan_window > 0 and sw.get("start") and sw.get("end"):
        mid = (int(sw["start"]) + int(sw["end"])) // 2
        half = scan_window // 2
        iv = genome.Interval(chromosome=sw["chromosome"], start=mid - half - 1, end=mid + half)
        print(f"[scan] {sym} saturation scan {sw['chromosome']}:{mid-half}-{mid+half}")
        scan_res = atlas_client.query_interval(iv, requested_scorers=["AVI_SCORE"])
        doc["alphagenome_scan"] = {
            "chromosome": sw["chromosome"],
            "start": mid - half,
            "end": mid + half,
            "note": "Populated via AlphaGenome Atlas AVI query_interval",
            "raw_count": len(scan_res) if hasattr(scan_res, "__len__") else None,
        }

    doc["provenance"]["alphagenome_populated"] = True
    doc["provenance"]["alphagenome_updated_at"] = datetime.now(timezone.utc).isoformat()
    path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    shutil.copy2(path, BACKEND_DATA / path.name)
    print(f"[saved] {sym} -> {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Populate LocusLens showcase loci with live AlphaGenome 2 scores.")
    parser.add_argument("--loci", nargs="+", default=["HBB", "BCL11A", "CAPN3", "PCSK9"])
    parser.add_argument("--scan-window", type=int, default=80, help="Centered bp window for saturation AVI scan (0 to disable).")
    args = parser.parse_args()

    api_key = ensure_api_key()
    record_license_notice()
    for sym in args.loci:
        enrich_locus(sym, api_key, args.scan_window)

    # Update index.json flag
    idx_path = FRONTEND_DATA / "index.json"
    if idx_path.exists():
        idx = json.loads(idx_path.read_text(encoding="utf-8"))
        for entry in idx.get("loci", []):
            lp = FRONTEND_DATA / f"locus_{entry['symbol']}.json"
            if lp.exists():
                entry["alphagenome_populated"] = json.loads(lp.read_text()).get("provenance", {}).get("alphagenome_populated", False)
        idx_path.write_text(json.dumps(idx, indent=2), encoding="utf-8")
        shutil.copy2(idx_path, BACKEND_DATA / "index.json")


if __name__ == "__main__":
    main()
