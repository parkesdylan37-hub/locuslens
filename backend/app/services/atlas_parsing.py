"""Parsing helpers for AlphaGenome Atlas responses.

The Atlas client returns ``Mapping[str, anndata.AnnData]`` keyed by scorer
name -- raw scores in ``.X``, per-observation metadata in ``.obs``, per-track
(feature) metadata in ``.var``, scorer info in ``.uns``, and calibrated
scores in the optional ``'quantiles'`` layer.

Nothing here touches the network, so every branch is unit-testable without an
API key. Functions are duck-typed against the AnnData surface rather than
importing anndata, which keeps the FastAPI backend free of that dependency
when the optional AlphaGenome extra is not installed.

Research use only: https://alphagenome.google/terms
"""
from __future__ import annotations

import math
from typing import Any

# Scorer names requested from Atlas. Verify against the live service with
# `scripts/curate_alphagenome.py --list-scorers`; the service is the authority,
# not this list.
AVI_SCORER = "AVI_SCORE"
AVI_FEATURE_SCORER = "AVI_SCORE_FEATURE_IMPORTANCE"


class AtlasParseError(RuntimeError):
    """Raised when a response cannot be interpreted as Atlas scores."""


def _as_float(value: Any) -> float | None:
    """Coerce a numpy scalar, Python number or string to a finite float."""
    if value is None:
        return None
    try:
        out = float(value)
    except (TypeError, ValueError):
        return None
    if math.isnan(out) or math.isinf(out):
        return None
    return out


def _flatten(matrix: Any) -> list[float]:
    """Flatten an ``.X``-like array to a list of finite floats."""
    if matrix is None:
        return []
    # scipy sparse matrices carry .toarray(); dense numpy does not.
    if hasattr(matrix, "toarray"):
        matrix = matrix.toarray()
    if hasattr(matrix, "ravel"):
        flat = matrix.ravel().tolist()
    elif isinstance(matrix, (list, tuple)):
        flat = []
        for row in matrix:
            if isinstance(row, (list, tuple)):
                flat.extend(row)
            else:
                flat.append(row)
    else:
        flat = [matrix]
    return [v for v in (_as_float(x) for x in flat) if v is not None]


#: Columns of ``.var`` that may carry human-readable feature names, in
#: preference order. Atlas uses ``name``; the others cover related responses.
NAME_COLUMNS = ("name", "track_name", "modality", "feature", "output_type")


def _usable_labels(values: Any, width: int) -> list[str] | None:
    """Return labels only if they match ``width`` and actually name something.

    A purely numeric set of labels is a positional index, not a name, and
    using it silently turns 'ALPHAMISSENSE' into '10'.
    """
    try:
        labels = [str(x) for x in list(values)]
    except TypeError:
        return None
    if len(labels) != width:
        return None
    if all(label.strip().isdigit() for label in labels):
        return None
    return labels


def _column_labels(adata: Any, width: int) -> list[str]:
    """Best-effort names for the columns of ``.X``, from ``.var``.

    Named columns are checked before ``.var.index``, because Atlas returns a
    default integer index alongside a ``name`` column holding the real
    modality names.
    """
    var = getattr(adata, "var", None)
    if var is not None:
        for col in NAME_COLUMNS:
            try:
                series = var[col]
            except (KeyError, TypeError, IndexError):
                continue
            labels = _usable_labels(series, width)
            if labels is not None:
                return labels

        idx = getattr(var, "index", None)
        if idx is not None:
            labels = _usable_labels(idx, width)
            if labels is not None:
                return labels

    return [f"feature_{i}" for i in range(width)]


def _layer(adata: Any, name: str) -> Any:
    layers = getattr(adata, "layers", None)
    if layers is None:
        return None
    try:
        return layers[name]
    except (KeyError, TypeError, IndexError):
        return None


def quantile_to_percentile(quantile: float | None) -> float | None:
    """Convert a calibrated quantile in [0, 1] to a 'top N%' figure.

    A quantile near 1.0 means the variant scores above almost all others, so
    the top-percentile figure is small. This is only a meaningful phrasing for
    high quantiles; see ``quantile_to_rank`` for the unambiguous form.
    """
    q = _as_float(quantile)
    if q is None:
        return None
    if not 0.0 <= q <= 1.0:
        return None
    return round((1.0 - q) * 100.0, 4)


def quantile_to_rank(quantile: float | None) -> float | None:
    """Convert a calibrated quantile to a percentile rank in [0, 100].

    A rank of 99.9 means the variant scores above 99.9% of variants; a rank of
    1.2 means it scores above only 1.2% of them. Unlike 'top N%', this reads
    correctly at both ends -- a low-scoring variant rendered as 'top 98.8%'
    looks impressive while meaning the opposite.
    """
    q = _as_float(quantile)
    if q is None:
        return None
    if not 0.0 <= q <= 1.0:
        return None
    return round(q * 100.0, 4)


def extract_avi_score(result: Any) -> dict[str, Any]:
    """Pull the AVI score and its calibrated quantile out of an Atlas result.

    Returns a dict with ``raw``, ``quantile``, ``top_percentile`` and
    ``scorer``; values are ``None`` when the service returned nothing usable.
    """
    adata = _get(result, AVI_SCORER)
    if adata is None:
        return {"raw": None, "quantile": None, "top_percentile": None, "scorer": None}

    raw_values = _flatten(getattr(adata, "X", None))
    quantiles = _flatten(_layer(adata, "quantiles"))

    raw = max(raw_values, key=abs) if raw_values else None
    quantile = max(quantiles) if quantiles else None

    return {
        "raw": round(raw, 5) if raw is not None else None,
        "quantile": round(quantile, 5) if quantile is not None else None,
        "top_percentile": quantile_to_percentile(quantile),
        "scorer": AVI_SCORER,
    }


def extract_feature_importance(result: Any, limit: int = 18) -> list[dict[str, Any]]:
    """Pull per-modality feature importances, ordered by absolute magnitude."""
    adata = _get(result, AVI_FEATURE_SCORER)
    if adata is None:
        return []

    values = _flatten(getattr(adata, "X", None))
    if not values:
        return []

    labels = _column_labels(adata, len(values))
    pairs = [
        {"modality": label, "importance": round(value, 5)}
        for label, value in zip(labels, values)
    ]
    pairs.sort(key=lambda item: abs(item["importance"]), reverse=True)
    return pairs[:limit]


def _get(result: Any, scorer: str) -> Any:
    """Fetch one scorer's AnnData from the response mapping."""
    if result is None:
        return None
    if isinstance(result, dict):
        return result.get(scorer)
    try:
        return result[scorer]
    except (KeyError, TypeError, IndexError):
        return None


def available_scorers(result: Any) -> list[str]:
    """Names the service actually returned, for diagnostics."""
    if result is None or not hasattr(result, "keys"):
        return []
    return sorted(str(k) for k in result)


def summarize_atlas(result: Any, limit: int = 18) -> dict[str, Any]:
    """Build the payload the frontend consumes from a raw Atlas response.

    ``populated`` is True only when at least one real number came back, so a
    caller can tell an empty success apart from a real one.
    """
    avi = extract_avi_score(result)
    features = extract_feature_importance(result, limit=limit)
    returned = available_scorers(result)

    populated = avi["raw"] is not None or avi["quantile"] is not None or bool(features)

    summary: dict[str, Any] = {
        "avi_raw": avi["raw"],
        "avi_quantile": avi["quantile"],
        "top_percentile": avi["top_percentile"],
        "percentile_rank": quantile_to_rank(avi["quantile"]),
        "top_modality": features[0]["modality"] if features else None,
        "features": features,
        "scorers_returned": returned,
        "populated": populated,
    }
    if not populated:
        requested = [AVI_SCORER, AVI_FEATURE_SCORER]
        missing = [s for s in requested if s not in returned]
        summary["diagnostic"] = (
            "Atlas returned no usable scores. "
            + (
                f"Requested scorers absent from the response: {', '.join(missing)}. "
                if missing
                else ""
            )
            + f"Scorers present: {', '.join(returned) if returned else 'none'}. "
            "Run scripts/curate_alphagenome.py --list-scorers to see the names "
            "this API key is served."
        )
    return summary
