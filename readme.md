# GenomicsInsight

**LLM-powered scRNA-seq dataset analyzer — local, free, no-code**

> Upload your `.h5ad` file → get QC, UMAP, cell type annotations, and a publication-ready PDF report in under 60 seconds. No cloud. No credit card. No coding required.

![GenomicsInsight UI](docs/screenshot_ui.png)

---

## What it does

GenomicsInsight runs a complete single-cell RNA-seq analysis pipeline on your local machine and uses free LLMs to explain what your data means in plain English.

**One command. Everything automated.**

```bash
python server.py
# Open http://localhost:8000 — drag in your .h5ad file — done
```

### Pipeline

| Step | What happens | Time |
|------|-------------|------|
| **Profile** | Shape, sparsity, metadata, gene names | ~2s |
| **QC** | Mitochondrial %, cell filtering, 6-panel QC plots | ~5s |
| **Cluster** | Normalize → HVG → PCA → Leiden → UMAP | ~30s |
| **Annotate** | LLM identifies cell types from marker genes | ~10s |
| **Report** | 5-page PDF with methods section for your paper | ~3s |

### What you get

- **QC plots** — histograms of genes/cell, UMI/cell, mito % before and after filtering
- **UMAP** — 4-panel figure coloured by cluster, mito %, UMI, cell type
- **Cell type table** — every cluster labelled with confidence score and reasoning
- **PDF report** — publication-ready, includes a copy-paste Methods section
- **AI chat** — ask anything about your dataset, with full conversation memory
- **Scanpy code** — auto-generated pipeline script tailored to your data

---

## Why GenomicsInsight

| | GenomicsInsight | ChatGPT | DataRobot | CellAnnotator |
|--|--|--|--|--|
| Free | ✅ | ✅ limited | ❌ | ✅ |
| Local / offline | ✅ | ❌ | ❌ | ❌ |
| Cell type annotation | ✅ | manual | ❌ | ✅ |
| PDF report | ✅ | ❌ | ✅ | ❌ |
| No-code UI | ✅ | partial | ✅ | ❌ |
| 500GB+ files | ✅ | ❌ | ❌ | ❌ |
| Conversation memory | ✅ | ✅ | ❌ | ❌ |
| Privacy / offline mode | ✅ | ❌ | ❌ | ❌ |

---

## Quick start

### Requirements

- Python 3.9+
- 8GB RAM minimum (16GB recommended for large datasets)
- Mac, Linux, or Windows

### Install

```bash
# Clone the repository
git clone https://github.com/YOUR_USERNAME/genomicsinsight.git
cd genomicsinsight

# Create virtual environment
python3 -m venv venv
source venv/bin/activate        # Mac/Linux
# venv\Scripts\activate         # Windows

# Install dependencies
pip install -r requirements.txt
```

### Configure API keys

```bash
cp .env.example .env
# Edit .env and add your free API keys:
```

```env
GEMINI_API_KEY=your_key_here       # aistudio.google.com (free, no card)
GROQ_API_KEY=your_key_here         # console.groq.com (free, no card)
OPENROUTER_API_KEY=your_key_here   # openrouter.ai (free, no card)
```

> All three keys are free with no credit card required. Getting all three takes about 10 minutes.

### Run

```bash
python server.py
```

Open **http://localhost:8000** in your browser.

---

## Usage

### Browser UI (recommended)

1. Open `http://localhost:8000`
2. Drag your `.h5ad` file into the upload zone
3. Set tissue type and organism in the sidebar
4. Click **Run full analysis**
5. Watch the pipeline complete step by step
6. Download your PDF report

### Command line

```bash
# Profile a dataset
python h5ad_profiler.py data/myfile.h5ad --out profile.json

# Run QC
python qc_pipeline.py data/myfile.h5ad --out qc_results/

# Full Phase 2 pipeline (clustering + annotation)
python run_phase2.py qc_results/myfile_filtered.h5ad \
  --tissue PBMC --organism human \
  --profile profile.json

# Ask a question via CLI
python llm_router.py \
  --task deep_analysis \
  --profile profile.json \
  --prompt "What cell types are in this dataset?"
```

### Large files (500GB+)

For files too large to upload, use the local path endpoint — the server reads directly from disk:

```bash
# In the UI: paste your file path in the "Open local file" box
# Or via API:
curl -X POST "http://localhost:8000/api/open?path=/data/large_experiment.h5ad"
```

---

## Privacy & security

GenomicsInsight is designed for sensitive data.

- **Data never leaves your machine** — all analysis runs locally
- **LLMs receive only statistical summaries** — raw expression data is never sent
- **Auto-deletion** — uploaded files deleted after 24 hours (configurable)
- **Audit log** — every analysis action logged with timestamp
- **Full offline mode** — set `OFFLINE_MODE=true` to use only Ollama (no internet required)

```bash
# Check privacy status
curl http://localhost:8000/api/privacy

# View audit log
curl http://localhost:8000/api/privacy/audit

# Emergency purge — delete all stored data
curl -X POST http://localhost:8000/api/privacy/purge
```

---

## Free model stack

GenomicsInsight uses a smart routing system that assigns each task to the best free model and automatically falls back if rate limits are hit.

| Model | Provider | Best for | Free limit |
|-------|----------|----------|-----------|
| Gemini 2.5 Flash | Google AI Studio | Deep analysis, long context | 1,500 req/day |
| Llama 3.3 70B | Groq | Fast chat (315 tok/s) | 14,400 req/day |
| DeepSeek R1 | OpenRouter | Reasoning, science | 200 req/day |
| Qwen3-Coder 480B | OpenRouter | Code generation | 200 req/day |
| Llama 3.1 | Ollama (local) | Offline/privacy mode | Unlimited |

**Fallback chain:** if the primary model hits its rate limit, the next model is tried automatically. Ollama is always the last resort — works with no internet.

---

## Docker deployment

For institutional or team deployment:

```bash
cp .env.example .env   # add API keys + GI_ADMIN_KEY
docker compose up -d
# Open http://localhost:8000
```

For offline-only mode with local Ollama:

```bash
docker compose --profile offline up -d
```

See **[DEPLOYMENT.md](DEPLOYMENT.md)** for production hardening, HTTPS, and security checklist.

---

## Project structure

```
genomicsinsight/
├── config.py                 # Central configuration (env vars)
├── middleware.py             # Security headers, rate limiting, logging
├── server.py                 # FastAPI backend — all API endpoints
├── index.html                # Browser UI (single file, no build step)
├── landing.html              # Marketing page (served at /welcome)
├── DEPLOYMENT.md             # Production deployment guide
├── h5ad_profiler.py          # Dataset profiler — reads h5ad without loading full file
├── llm_router.py             # Smart model router with fallback chain
├── qc_pipeline.py            # QC metrics, filtering, plot generation
├── report_generator.py       # PDF report builder
├── clustering_pipeline.py    # Normalize → HVG → PCA → Leiden
├── umap_generator.py         # UMAP plots + marker gene extraction
├── cell_type_annotator.py    # LLM cell type annotation
├── run_phase2.py             # Full Phase 2 pipeline runner
├── privacy.py                # Audit log, session cleanup, data retention
├── requirements.txt          # Python dependencies
├── Dockerfile                # Container build
├── docker-compose.yml        # Full stack with Ollama
└── .env.example              # API key template
```

---

## Supported file formats

| Format | Support | Notes |
|--------|---------|-------|
| `.h5ad` (AnnData) | ✅ Full | Primary format — all features available |
| `.h5` (HDF5) | ✅ | Via AnnData reader |
| `.csv` | 🔜 Coming soon | Cell × gene matrix |
| `.mtx` (10x) | 🔜 Coming soon | Cell Ranger output |
| FASTQ | ❌ | Upstream of this tool |

---

## Contributing

GenomicsInsight is open source. Contributions welcome.

```bash
git clone https://github.com/YOUR_USERNAME/genomicsinsight.git
cd genomicsinsight
python3 -m venv venv && source venv/bin/activate
pip install -r requirements.txt
python server.py   # start developing
```

Please open an issue before submitting large PRs.

---

## Citation

If GenomicsInsight contributed to your research, please cite:

```bibtex
@software{genomicsinsight2026,
  title  = {GenomicsInsight: LLM-powered scRNA-seq analysis},
  author = {Patel, Kavya},
  year   = {2026},
  url    = {https://github.com/YOUR_USERNAME/genomicsinsight}
}
```

This tool uses [Scanpy](https://scanpy.readthedocs.io/):

> Wolf, F.A., Angerer, P. & Theis, F.J. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19, 15 (2018).

---

## Roadmap

- [ ] CSV and 10x MTX support
- [ ] Trajectory analysis (PAGA, diffusion pseudotime)
- [ ] Multi-dataset integration
- [ ] Batch correction recommendations
- [ ] Differential expression between conditions
- [ ] Hosted version at genomicsinsight.app

---

## License

MIT License — free to use, modify, and distribute.

---

<p align="center">
  Built with Python, FastAPI, Scanpy, and free LLMs<br/>
  <a href="https://linkedin.com/company/genomicsinsight">LinkedIn</a> ·
  <a href="https://youtube.com/@genomicsinsight">YouTube</a> ·
  <a href="https://instagram.com/genomicsinsight">Instagram</a>
</p>
