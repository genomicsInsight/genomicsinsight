"""
privacy.py
==========
GenomicsInsight privacy and compliance module.

Provides:
  - Audit logging: who ran what analysis, when, on which file
  - Session cleanup: auto-delete files after N hours
  - Data retention policy enforcement
  - Privacy report generation

This module is what allows GenomicsInsight to be used in
hospitals, pharma companies, and institutions with data
governance requirements.

Usage in server.py:
    from privacy import AuditLog, SessionCleaner, log_event

Import and call log_event() at each API endpoint.
SessionCleaner runs as a background thread.
"""

import json
import logging
import os
import shutil
import threading
import time
from datetime import datetime, timedelta
from pathlib import Path

log = logging.getLogger("genomicsinsight.privacy")


# ─────────────────────────────────────────────────────────────────────
# 1. CONFIGURATION
# ─────────────────────────────────────────────────────────────────────

# How long to keep uploaded files (hours). 0 = never auto-delete.
FILE_RETENTION_HOURS = int(os.environ.get("GI_RETENTION_HOURS", "24"))

# Whether to store audit log to disk
AUDIT_LOG_ENABLED = os.environ.get("GI_AUDIT_LOG", "true").lower() == "true"

# Where audit log lives
DATA_DIR   = Path(os.environ.get("GI_DATA_DIR", "genomicsinsight_data"))
AUDIT_FILE = DATA_DIR / "audit.log"


# ─────────────────────────────────────────────────────────────────────
# 2. AUDIT LOG
# ─────────────────────────────────────────────────────────────────────

class AuditLog:
    """
    Append-only audit log.

    Each entry records: timestamp, event type, file_id,
    action details, and (optionally) the requesting IP.

    Format: one JSON object per line (JSONL) for easy parsing.

    Events logged:
      file.upload       — file uploaded or registered by path
      file.delete       — file and all data deleted
      analysis.profile  — dataset profiled
      analysis.qc       — QC pipeline run
      analysis.cluster  — clustering + annotation run
      analysis.chat     — question asked about dataset
      report.download   — PDF report downloaded
      session.cleanup   — file auto-deleted by retention policy
      privacy.purge     — all data purged on demand
    """

    _lock = threading.Lock()

    @classmethod
    def log(cls, event: str, file_id: str = None,
            details: dict = None, ip: str = "local"):
        """Write one audit log entry."""
        if not AUDIT_LOG_ENABLED:
            return

        entry = {
            "ts":      datetime.utcnow().isoformat() + "Z",
            "event":   event,
            "file_id": file_id,
            "ip":      ip,
            "details": details or {},
        }

        DATA_DIR.mkdir(exist_ok=True)

        with cls._lock:
            with open(AUDIT_FILE, "a") as f:
                f.write(json.dumps(entry) + "\n")

        log.info(f"AUDIT  {event}  file={file_id}  {details or ''}")

    @classmethod
    def read(cls, limit: int = 100) -> list:
        """Read the last N audit log entries."""
        if not AUDIT_FILE.exists():
            return []
        with cls._lock:
            lines = AUDIT_FILE.read_text().strip().split("\n")
        entries = []
        for line in lines[-limit:]:
            try:
                entries.append(json.loads(line))
            except Exception:
                continue
        return list(reversed(entries))

    @classmethod
    def clear(cls):
        """Wipe the audit log (use with caution)."""
        with cls._lock:
            if AUDIT_FILE.exists():
                AUDIT_FILE.unlink()
        log.warning("Audit log cleared")

    @classmethod
    def export_json(cls) -> str:
        """Export full audit log as JSON string."""
        return json.dumps(cls.read(limit=10000), indent=2)


# Convenience shortcut
def log_event(event: str, file_id: str = None,
              details: dict = None, ip: str = "local"):
    AuditLog.log(event, file_id, details, ip)


# ─────────────────────────────────────────────────────────────────────
# 3. SESSION CLEANER
# ─────────────────────────────────────────────────────────────────────

class SessionCleaner:
    """
    Background thread that auto-deletes uploaded files
    after FILE_RETENTION_HOURS hours.

    This enforces the privacy promise:
    "Your data is never permanently stored."

    Files uploaded via /api/open (local path symlinks) are also
    cleaned — the symlink is removed but the original file is
    never touched.
    """

    def __init__(self, data_dir: Path, interval_sec: int = 3600):
        self.data_dir     = data_dir
        self.interval_sec = interval_sec
        self._thread      = None
        self._stop        = threading.Event()

    def start(self):
        """Start the cleanup background thread."""
        if FILE_RETENTION_HOURS == 0:
            log.info("SessionCleaner disabled (GI_RETENTION_HOURS=0)")
            return
        self._thread = threading.Thread(
            target=self._run, daemon=True, name="session-cleaner"
        )
        self._thread.start()
        log.info(f"SessionCleaner started — retention: {FILE_RETENTION_HOURS}h")

    def stop(self):
        """Signal the thread to stop."""
        self._stop.set()

    def _run(self):
        while not self._stop.wait(self.interval_sec):
            self._sweep()

    def _sweep(self):
        """Check all file directories and delete expired ones."""
        if not self.data_dir.exists():
            return

        cutoff = datetime.utcnow() - timedelta(hours=FILE_RETENTION_HOURS)
        deleted = 0

        for d in self.data_dir.iterdir():
            if not d.is_dir():
                continue
            meta_path = d / "meta.json"
            if not meta_path.exists():
                continue
            try:
                meta = json.loads(meta_path.read_text())
                uploaded_at = datetime.fromisoformat(
                    meta["uploaded_at"].replace("Z", "")
                )
                if uploaded_at < cutoff:
                    file_id  = meta.get("file_id", d.name)
                    filename = meta.get("filename", "unknown")
                    shutil.rmtree(d)
                    log_event("session.cleanup", file_id=file_id,
                              details={"filename": filename,
                                       "age_hours": FILE_RETENTION_HOURS})
                    deleted += 1
            except Exception as e:
                log.warning(f"Cleanup error for {d}: {e}")

        if deleted:
            log.info(f"SessionCleaner: deleted {deleted} expired session(s)")

    def run_now(self) -> int:
        """Run a cleanup sweep immediately. Returns count of deleted dirs."""
        before = len(list(self.data_dir.glob("*"))) if self.data_dir.exists() else 0
        self._sweep()
        after  = len(list(self.data_dir.glob("*"))) if self.data_dir.exists() else 0
        return before - after


# ─────────────────────────────────────────────────────────────────────
# 4. PRIVACY REPORT
# ─────────────────────────────────────────────────────────────────────

def generate_privacy_report() -> dict:
    """
    Generate a privacy status report.
    Shows: what data is stored, for how long, audit log summary.
    Useful for IT departments evaluating the tool.
    """
    files_stored = []
    total_size   = 0

    if DATA_DIR.exists():
        for d in DATA_DIR.iterdir():
            if not d.is_dir():
                continue
            meta_path = d / "meta.json"
            if not meta_path.exists():
                continue
            try:
                meta = json.loads(meta_path.read_text())
                size = sum(f.stat().st_size for f in d.rglob("*") if f.is_file())
                total_size += size
                files_stored.append({
                    "file_id":    meta.get("file_id"),
                    "filename":   meta.get("filename"),
                    "uploaded_at": meta.get("uploaded_at"),
                    "size_mb":    round(size / 1024 / 1024, 2),
                    "source":     meta.get("source", "upload"),
                })
            except Exception:
                continue

    recent_events = AuditLog.read(limit=20)

    return {
        "generated_at":      datetime.utcnow().isoformat() + "Z",
        "privacy_settings": {
            "retention_hours":   FILE_RETENTION_HOURS,
            "audit_log_enabled": AUDIT_LOG_ENABLED,
            "offline_mode":      os.environ.get("OFFLINE_MODE", "false"),
            "data_directory":    str(DATA_DIR.resolve()),
        },
        "data_stored": {
            "n_files":       len(files_stored),
            "total_size_mb": round(total_size / 1024 / 1024, 2),
            "files":         files_stored,
        },
        "audit_log": {
            "n_entries":     len(AuditLog.read(limit=10000)),
            "recent_events": recent_events,
        },
        "guarantees": [
            "Files are stored locally only — never sent to cloud storage",
            f"Files auto-deleted after {FILE_RETENTION_HOURS} hours (configurable)",
            "LLM calls send only statistical summaries — raw data never sent",
            "Full offline mode available via Ollama — zero external API calls",
            "Audit log records every analysis action with timestamp",
            "Delete endpoint wipes all data for a file immediately",
        ],
    }


def purge_all_data() -> dict:
    """
    Emergency purge — delete ALL stored data.
    Used when a user wants to completely wipe GenomicsInsight data.
    """
    deleted_files = 0
    if DATA_DIR.exists():
        for d in DATA_DIR.iterdir():
            if d.is_dir() and d.name != "audit.log":
                shutil.rmtree(d)
                deleted_files += 1

    log_event("privacy.purge", details={"files_deleted": deleted_files})

    return {
        "purged":        True,
        "files_deleted": deleted_files,
        "timestamp":     datetime.utcnow().isoformat() + "Z",
        "message":       "All uploaded data has been permanently deleted.",
    }
