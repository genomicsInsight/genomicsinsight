"""
config.py — Central configuration for GenomicsInsight.

All settings are loaded from environment variables with sensible defaults
for local development. Set GI_ENV=production for customer deployments.
"""

from __future__ import annotations

import os
from pathlib import Path

# ── Environment ────────────────────────────────────────────────────
ENV = os.environ.get("GI_ENV", "development").lower()
IS_PRODUCTION = ENV == "production"

# ── Server ─────────────────────────────────────────────────────────
HOST = os.environ.get("GI_HOST", "127.0.0.1")
PORT = int(os.environ.get("GI_PORT", "8000"))
APP_VERSION = "1.0.0"

# ── Storage ────────────────────────────────────────────────────────
BASE_DIR = Path(__file__).parent.resolve()
DATA_DIR = Path(os.environ.get("GI_DATA_DIR", BASE_DIR / "genomicsinsight_data"))
DATA_DIR.mkdir(parents=True, exist_ok=True)

# ── Upload limits ──────────────────────────────────────────────────
MAX_UPLOAD_MB = int(os.environ.get("GI_MAX_UPLOAD_MB", "2048"))  # 2 GB default
MAX_UPLOAD_BYTES = MAX_UPLOAD_MB * 1024 * 1024

# ── Security ───────────────────────────────────────────────────────
# Set GI_ADMIN_KEY in production to protect purge/delete/admin routes.
ADMIN_KEY = os.environ.get("GI_ADMIN_KEY", "")
ALLOWED_ORIGINS = [
    o.strip()
    for o in os.environ.get("GI_ALLOWED_ORIGINS", "").split(",")
    if o.strip()
]
if not ALLOWED_ORIGINS:
    ALLOWED_ORIGINS = ["http://127.0.0.1:8000", "http://localhost:8000"]

# Local path registration (symlink large files) — disable in hosted prod
ENABLE_LOCAL_PATH = os.environ.get("GI_ENABLE_LOCAL_PATH", "true" if not IS_PRODUCTION else "false").lower() == "true"

# ── Rate limiting ──────────────────────────────────────────────────
RATE_LIMIT_REQUESTS = int(os.environ.get("GI_RATE_LIMIT", "120"))   # per window
RATE_LIMIT_WINDOW_SEC = int(os.environ.get("GI_RATE_WINDOW", "60"))

# ── Demo dataset ───────────────────────────────────────────────────
DEMO_H5AD = Path(os.environ.get("GI_DEMO_H5AD", BASE_DIR / "data" / "pbmc3k_raw.h5ad"))

# ── LLM / privacy (re-export for convenience) ──────────────────────
OFFLINE_MODE = os.environ.get("OFFLINE_MODE", "false").lower() == "true"
FILE_RETENTION_HOURS = int(os.environ.get("GI_RETENTION_HOURS", "24"))
