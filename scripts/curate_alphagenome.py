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
from datetime import datetime, timezone
from pathlib import Path

import dotenv
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
FRONTEND_DATA = ROOT / "frontend" / "public" / "data"
BACKEND_DATA = ROOT / "backend" / "app" / "data"

# Share the parsing logic with the FastAPI backend so the two cannot drift.
sys.path.insert(0, str(ROOT / "backend"))
from app.services.atlas_parsing import (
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


def list_conditions(api_key: str, pattern: str | None) -> None:
    """Print the conditions AlphaGenome 2 actually supports.

    The condition strings in the locus fixtures must match one of these. A
    composite like 'UBERON:0000178_CL:0000558' parses fine client-side but is
    rejected by the server unless that exact combination is supported.
    """
    from alphagenome.models.v2 import dna_client

    dna = dna_client.create(api_key, timeout=60)
    df = dna.supported_conditions()
    if df is None or len(df) == 0:
        print("The service returned no supported conditions.")
        return

    if pattern:
        mask = df.apply(
            lambda row: row.astype(str).str.contains(pattern, case=False, na=False).any(),
            axis=1,
        )
        df = df[mask]
        print(f"Supported conditions matching {pattern!r}: {len(df)}\n")
    else:
        print(f"Supported conditions: {len(df)} (use --match TEXT to filter)\n")

    with pd.option_context("display.max_rows", 80, "display.width", 200):
        print(df.head(80).to_string())


def _error_payload(message: str) -> dict:
    return {
        "status": "error",
        "message": message,
        "features": [],
        "v2_scores": [],
        "research_use_only": True,
        "updated_at": datetime.now(timezone.utc).isoformat(),
    }


def _is_condition_error(exc: Exception) -> bool:
    """True when the service rejected the condition specifically."""
    return "condition" in str(exc).lower()


def score_v2(dna, variant_scorers, genome_mod, dna_client, variant, condition) -> list[dict]:
    """Live AlphaGenome 2 multi-modality scoring, tidied to a small summary."""
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    scorer_keys = ["RNA_SEQ", "DNASE", "ATAC", "SPLICE_SITES", "SPLICE_SITE_USAGE"]
    scorers = [
        variant_scorers.RECOMMENDED_VARIANT_SCORERS[k]
        for k in scorer_keys
        if k in variant_scorers.RECOMMENDED_VARIANT_SCORERS
    ]
    condition_used = condition
    try:
        scores = dna.score_variant(
            interval=interval,
            variant=variant,
            condition=condition,
            variant_scorers=scorers,
        )
    except Exception as exc:
        if condition is None or not _is_condition_error(exc):
            raise
        # The condition is not in the model's supported set. Unconditioned
        # predictions are still real and worth having; record the downgrade
        # rather than discarding the variant.
        print(
            f"[warn] condition {condition!r} unsupported; retrying unconditioned",
            file=sys.stderr,
        )
        condition_used = None
        scores = dna.score_variant(
            interval=interval,
            variant=variant,
            condition=None,
            variant_scorers=scorers,
        )

    df = variant_scorers.tidy_scores(scores, stringify_objects=True)
    # tidy_scores returns None when nothing survives filtering.
    if df is None or len(df) == 0 or "raw_score" not in df.columns:
        return [], condition_used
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
    return out, condition_used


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
        except Exception as exc:
            print(f"[error] {sym} {v_str}: unparseable variant: {exc}", file=sys.stderr)
            fv["alphagenome"] = _error_payload(f"Unparseable variant: {exc}")
            continue

        # The Atlas lookup and the AlphaGenome 2 scoring are independent
        # requests. Keep their failures independent too, so a rejected
        # condition in one does not discard a good result from the other.
        errors: list[str] = []

        try:
            summary = summarize_atlas(
                atlas_client.query_variant(
                    variant,
                    requested_scorers=[AVI_SCORER, AVI_FEATURE_SCORER],
                )
            )
        except Exception as exc:  # noqa: BLE001
            print(f"[error] {sym} {v_str} atlas: {type(exc).__name__}: {exc}", file=sys.stderr)
            errors.append(f"Atlas: {type(exc).__name__}: {exc}")
            summary = summarize_atlas(None)

        condition_used = condition
        try:
            v2_summary, condition_used = score_v2(
                dna, variant_scorers, genome, dna_client, variant, condition
            )
        except Exception as exc:  # noqa: BLE001
            print(f"[error] {sym} {v_str} scoring: {type(exc).__name__}: {exc}", file=sys.stderr)
            errors.append(f"Scoring: {type(exc).__name__}: {exc}")
            v2_summary = []

        populated = summary["populated"] or bool(v2_summary)
        any_populated = any_populated or populated

        if not populated:
            print(f"[empty] {sym} {v_str}: {summary.get('diagnostic', 'no scores')}", file=sys.stderr)

        if populated:
            status = "populated"
        elif errors:
            status = "error"
        else:
            status = "empty_response"

        fv["alphagenome"] = {
            "status": status,
            "model": "AlphaGenome 2 + Atlas AVI",
            "condition": condition_used,
            "condition_requested": condition,
            "condition_fallback": condition_used != condition,
            "avi_raw": summary["avi_raw"],
            "avi_quantile": summary["avi_quantile"],
            "top_percentile": summary["top_percentile"],
            "percentile_rank": summary["percentile_rank"],
            "top_modality": summary["top_modality"],
            "features": summary["features"],
            "v2_scores": v2_summary,
            "scorers_returned": summary["scorers_returned"],
            "research_use_only": True,
            "updated_at": datetime.now(timezone.utc).isoformat(),
        }
        messages = list(errors)
        if condition_used != condition:
            messages.append(
                f"Condition {condition!r} is not supported by the model; "
                "AlphaGenome 2 scores are unconditioned. Run --list-conditions "
                "to find a supported condition for this biosample."
            )
        if not populated and "diagnostic" in summary:
            messages.append(summary["diagnostic"])
        if messages:
            fv["alphagenome"]["message"] = " | ".join(messages)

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
    parser.add_argument("--list-conditions", action="store_true", help="List the conditions AlphaGenome 2 supports, then exit.")
    parser.add_argument("--match", help="Filter --list-conditions by this text (e.g. K562).")
    args = parser.parse_args()

    api_key = ensure_api_key()

    if args.list_scorers:
        list_scorers(api_key)
        return

    if args.list_conditions:
        list_conditions(api_key, args.match)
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
