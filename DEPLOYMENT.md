# Production Deployment Guide

This guide covers deploying GenomicsInsight for real customers — labs, biotech teams, and institutional users.

---

## Quick deploy (Docker)

```bash
cp .env.example .env
# Edit .env — add API keys and set GI_ADMIN_KEY to a strong random string

docker compose up -d
# Open http://your-server:8000
```

For offline-only deployments (no cloud LLM):

```bash
OFFLINE_MODE=true docker compose --profile offline up -d
```

---

## Environment variables

| Variable | Default | Description |
|----------|---------|-------------|
| `GI_ENV` | `development` | Set to `production` for hardened mode |
| `GI_ADMIN_KEY` | _(empty)_ | Protects `/api/privacy/purge` — **required in production** |
| `GI_MAX_UPLOAD_MB` | `2048` | Maximum upload size |
| `GI_RETENTION_HOURS` | `24` | Auto-delete sessions after N hours |
| `GI_ALLOWED_ORIGINS` | localhost | Comma-separated CORS origins |
| `GI_ENABLE_LOCAL_PATH` | `true` (dev) | Allow symlink registration of local files |
| `GI_RATE_LIMIT` | `120` | Requests per IP per window |
| `OFFLINE_MODE` | `false` | Use only local Ollama (no cloud LLM) |

---

## Reverse proxy (HTTPS)

Place nginx or Caddy in front of the app:

```nginx
server {
    listen 443 ssl;
    server_name genomics.yourlab.edu;

    client_max_body_size 2048M;

    location / {
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host $host;
        proxy_set_header X-Forwarded-For $remote_addr;
        proxy_read_timeout 600s;
    }
}
```

Set in `.env`:
```env
GI_ENV=production
GI_ALLOWED_ORIGINS=https://genomics.yourlab.edu
GI_ADMIN_KEY=your-strong-random-key-here
GI_ENABLE_LOCAL_PATH=false
```

---

## Customer demo flow

1. Customer opens your hosted URL
2. Clicks **Try demo dataset** — loads PBMC3k instantly (no upload)
3. Clicks **Run full analysis** — sees full pipeline in ~60 seconds
4. Explores UMAP, cell types, AI chat, downloads PDF report

No account required for evaluation. For multi-tenant SaaS, add authentication in front of the API.

---

## Security checklist

- [ ] Set `GI_ADMIN_KEY` before exposing to the internet
- [ ] Set `GI_ENV=production`
- [ ] Restrict `GI_ALLOWED_ORIGINS` to your domain
- [ ] Disable `GI_ENABLE_LOCAL_PATH` for hosted deployments
- [ ] Use HTTPS via reverse proxy
- [ ] Review `GI_RETENTION_HOURS` for your compliance needs
- [ ] Set `OFFLINE_MODE=true` for HIPAA-sensitive environments with Ollama

---

## API endpoints (for integrations)

| Endpoint | Method | Description |
|----------|--------|-------------|
| `/api/health` | GET | Health check |
| `/api/config` | GET | Public config for UI |
| `/api/demo` | POST | Load demo dataset |
| `/api/upload` | POST | Upload `.h5ad` file |
| `/api/profile/{id}` | POST | Start profile job |
| `/api/qc/{id}` | POST | Start QC job |
| `/api/cluster/{id}` | POST | Start clustering job |
| `/api/status/{job_id}` | GET | Poll job progress |
| `/api/results/{id}` | GET | Get all results |
| `/api/download/{id}/{file}` | GET | Download output file |

Full interactive docs at `/docs`.

---

## Support & updates

- Privacy report: `GET /api/privacy`
- Audit log: `GET /api/privacy/audit`
- Emergency purge: `POST /api/privacy/purge` (requires `X-Admin-Key` header)
