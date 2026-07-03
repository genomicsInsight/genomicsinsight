"""
middleware.py — Production middleware for GenomicsInsight.

Security headers, rate limiting, request logging, and admin authentication.
"""

from __future__ import annotations

import logging
import time
import uuid
from collections import defaultdict
from typing import Callable

from fastapi import HTTPException, Request, Response
from starlette.middleware.base import BaseHTTPMiddleware

from config import ADMIN_KEY, IS_PRODUCTION, RATE_LIMIT_REQUESTS, RATE_LIMIT_WINDOW_SEC

log = logging.getLogger("genomicsinsight")


class RequestLoggingMiddleware(BaseHTTPMiddleware):
    """Attach request ID and log method/path/duration."""

    async def dispatch(self, request: Request, call_next: Callable) -> Response:
        req_id = request.headers.get("X-Request-ID", str(uuid.uuid4())[:8])
        request.state.request_id = req_id
        start = time.perf_counter()
        try:
            response = await call_next(request)
        except Exception:
            log.exception("[%s] %s %s — unhandled error", req_id, request.method, request.url.path)
            raise
        elapsed_ms = (time.perf_counter() - start) * 1000
        log.info(
            "[%s] %s %s → %s (%.0fms)",
            req_id, request.method, request.url.path, response.status_code, elapsed_ms,
        )
        response.headers["X-Request-ID"] = req_id
        return response


class SecurityHeadersMiddleware(BaseHTTPMiddleware):
    """Add standard security headers for browser clients."""

    async def dispatch(self, request: Request, call_next: Callable) -> Response:
        response = await call_next(request)
        response.headers["X-Content-Type-Options"] = "nosniff"
        response.headers["X-Frame-Options"] = "DENY"
        response.headers["Referrer-Policy"] = "strict-origin-when-cross-origin"
        if IS_PRODUCTION:
            response.headers["Strict-Transport-Security"] = "max-age=31536000; includeSubDomains"
        return response


class RateLimitMiddleware(BaseHTTPMiddleware):
    """Simple in-memory sliding-window rate limiter per client IP."""

    def __init__(self, app, max_requests: int = RATE_LIMIT_REQUESTS, window_sec: int = RATE_LIMIT_WINDOW_SEC):
        super().__init__(app)
        self.max_requests = max_requests
        self.window_sec = window_sec
        self._hits: dict[str, list[float]] = defaultdict(list)

    def _client_ip(self, request: Request) -> str:
        forwarded = request.headers.get("X-Forwarded-For")
        if forwarded:
            return forwarded.split(",")[0].strip()
        return request.client.host if request.client else "unknown"

    async def dispatch(self, request: Request, call_next: Callable) -> Response:
        # Skip rate limit for health checks
        if request.url.path in ("/api/health", "/api/config"):
            return await call_next(request)

        ip = self._client_ip(request)
        now = time.time()
        window_start = now - self.window_sec
        hits = [t for t in self._hits[ip] if t > window_start]
        if len(hits) >= self.max_requests:
            raise HTTPException(429, "Rate limit exceeded. Please try again shortly.")
        hits.append(now)
        self._hits[ip] = hits
        return await call_next(request)


def require_admin(request: Request) -> None:
    """
    Dependency-style guard for destructive/admin endpoints.
    In development without ADMIN_KEY set, all requests are allowed.
    """
    if not ADMIN_KEY:
        return
    key = request.headers.get("X-Admin-Key", "")
    if key != ADMIN_KEY:
        raise HTTPException(403, "Admin key required for this operation")
