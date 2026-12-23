"""Load curated real genomics showcase fixtures from disk."""
from __future__ import annotations

import json
from functools import lru_cache
from typing import Any

from app.config import DATA_DIR


@lru_cache(maxsize=1)
def get_index() -> dict[str, Any]:
    path = DATA_DIR / "index.json"
    if not path.exists():
        return {"assembly": "GRCh38", "loci": []}
    return json.loads(path.read_text(encoding="utf-8"))


@lru_cache(maxsize=16)
def get_locus(symbol: str) -> dict[str, Any] | None:
    sym = symbol.upper()
    path = DATA_DIR / f"locus_{sym}.json"
    if not path.exists():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


@lru_cache(maxsize=1)
def get_motifs() -> dict[str, dict[str, Any]]:
    path = DATA_DIR / "motifs.json"
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))
