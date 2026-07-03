# GenomicsInsight — Production Dockerfile
# ─────────────────────────────────────────────────────────────────
#   docker build -t genomicsinsight .
#   docker run -p 8000:8000 -v $(pwd)/.env:/app/.env:ro genomicsinsight
# Or: docker compose up
# ─────────────────────────────────────────────────────────────────

FROM python:3.11-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    gcc g++ libhdf5-dev libopenblas-dev pkg-config curl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

# Application code
COPY *.py .
COPY index.html landing.html ./
COPY data/ ./data/

RUN mkdir -p /app/genomicsinsight_data

ENV GI_ENV=production
ENV GI_HOST=0.0.0.0
ENV GI_PORT=8000

EXPOSE 8000

HEALTHCHECK --interval=30s --timeout=10s --start-period=60s --retries=3 \
  CMD curl -f http://localhost:8000/api/health || exit 1

CMD ["python", "server.py", "--host", "0.0.0.0", "--port", "8000", "--no-browser"]
