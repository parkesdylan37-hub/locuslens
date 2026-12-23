"""Runtime configuration for LocusLens backend."""
from __future__ import annotations

import os
from pathlib import Path

from dotenv import load_dotenv

load_dotenv(os.path.expanduser("~/.env"))

APP_DIR = Path(__file__).resolve().parent
DATA_DIR = APP_DIR / "data"
FRONTEND_DIST = APP_DIR.parent.parent / "frontend" / "dist"


def has_alphagenome_key() -> bool:
    """Safely check whether ALPHAGENOME_API_KEY is present without exposing it."""
    return bool(os.environ.get("ALPHAGENOME_API_KEY", "").strip())


def get_allowed_origins() -> list[str]:
    raw = os.environ.get("LOCUSLENS_CORS_ORIGINS", "http://localhost:5173,http://127.0.0.1:5173")
    return [o.strip() for o in raw.split(",") if o.strip()]
