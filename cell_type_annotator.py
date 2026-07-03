"""
cell_type_annotator.py
======================
The core intelligence of GenomicsInsight Phase 2.

Takes the marker genes JSON from umap_generator.py,
sends each cluster's top markers to the best available free LLM,
and returns cell type labels with confidence scores and reasoning.

This is the feature that makes researchers say "I need this" —
no other free tool does automated cell type annotation with
plain-English reasoning from marker genes.

Usage
-----
  python cell_type_annotator.py clustering_results/marker_genes.json
  python cell_type_annotator.py marker_genes.json --tissue PBMC --organism human
  python cell_type_annotator.py marker_genes.json --out annotations.json

Install
-------
  pip install google-genai groq requests  (already installed)
"""

import argparse
import json
import os
import re
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")


# ── Auto-load .env ─────────────────────────────────────────────────
def _load_env():
    for p in [Path(__file__).parent / ".env", Path.cwd() / ".env"]:
        if p.exists():
            with open(p) as f:
                for line in f:
                    line = line.strip()
                    if not line or line.startswith("#") or "=" not in line:
                        continue
                    k, _, v = line.partition("=")
                    k = k.strip(); v = v.strip().strip('"').strip("'")
                    if k and k not in os.environ:
                        os.environ[k] = v
            return
_load_env()


# ─────────────────────────────────────────────────────────────────────
# 1. SYSTEM PROMPT
#    Bioinformatics-specific, structured JSON output
# ─────────────────────────────────────────────────────────────────────

SYSTEM_PROMPT = """You are an expert computational biologist specialising in
single-cell RNA sequencing and cell type annotation.

You will receive the top marker genes for each cluster from a scRNA-seq experiment.
For each cluster, identify the most likely cell type based on the marker genes provided.

Use well-established marker gene knowledge:
- CD3D, CD3E, CD3G → T cells
- CD4 → CD4+ T helper cells
- CD8A, CD8B → CD8+ cytotoxic T cells
- CD19, MS4A1, CD79A → B cells
- CD14, LYZ, CST3 → Monocytes (classical)
- FCGR3A, MS4A7 → Non-classical monocytes
- GNLY, NKG7, NCAM1 → NK cells
- PPBP, PF4 → Platelets / Megakaryocytes
- IL3RA, FCER1A, TPSAB1 → Dendritic cells or Mast cells
- HBA1, HBA2, HBB → Erythrocytes
- And all standard scRNA-seq cell type markers

Respond ONLY with a valid JSON object — no markdown, no explanation outside JSON:
{
  "annotations": {
    "0": {
      "cell_type": "CD4+ T cells",
      "confidence": "high",
      "key_markers": ["CD3D", "CD4", "IL7R"],
      "reasoning": "Expresses canonical T cell markers CD3D and CD3E, plus CD4 and IL7R indicating naive/memory CD4+ T helper cells.",
      "alternative": "Regulatory T cells (if FOXP3 is expressed)"
    },
    "1": { ... }
  },
  "summary": "Brief 2-sentence overview of what cell populations are present",
  "tissue_consistency": "Does the cell type composition make sense for the tissue/context provided?",
  "annotation_confidence": "overall|high|medium|low"
}

Be specific. If markers are ambiguous, say so in reasoning and lower confidence to medium/low.
Never guess confidently with insufficient evidence."""


# ─────────────────────────────────────────────────────────────────────
# 2. PROMPT BUILDER
# ─────────────────────────────────────────────────────────────────────

def build_annotation_prompt(markers: dict, tissue: str = "unknown",
                             organism: str = "human") -> str:
    """Build the user prompt from marker genes dict."""

    lines = [
        f"Organism: {organism}",
        f"Tissue/context: {tissue}",
        f"Number of clusters: {len(markers)}",
        "",
        "Marker genes per cluster (top genes, ordered by score):",
        "",
    ]

    for cl, data in sorted(markers.items(), key=lambda x: int(x[0])
                           if x[0].isdigit() else 999):
        genes   = data.get("genes", [])[:8]
        scores  = data.get("scores", [])[:8]
        log2fc  = data.get("log2fc", [])[:8]

        gene_str = ", ".join(
            f"{g} (score={s:.1f}, log2FC={f:.2f})"
            for g, s, f in zip(genes, scores, log2fc)
        ) if scores else ", ".join(genes)

        lines.append(f"Cluster {cl}: {gene_str}")

    lines += [
        "",
        "Please annotate each cluster with the most likely cell type.",
    ]

    return "\n".join(lines)


# ─────────────────────────────────────────────────────────────────────
# 3. API CALLERS (same pattern as llm_router.py)
# ─────────────────────────────────────────────────────────────────────

def _call_gemini(system: str, user: str) -> str:
    from google import genai
    from google.genai import types
    key = os.environ.get("GEMINI_API_KEY", "")
    if not key:
        raise ValueError("GEMINI_API_KEY not set")
    client = genai.Client(api_key=key)
    response = client.models.generate_content(
        model="gemini-2.5-flash",
        contents=user,
        config=types.GenerateContentConfig(
            system_instruction=system,
            max_output_tokens=3000,
        ),
    )
    return response.text


def _call_groq(system: str, user: str) -> str:
    from groq import Groq
    key = os.environ.get("GROQ_API_KEY", "")
    if not key:
        raise ValueError("GROQ_API_KEY not set")
    client = Groq(api_key=key)
    resp = client.chat.completions.create(
        model="llama-3.3-70b-versatile",
        max_tokens=3000,
        messages=[
            {"role": "system", "content": system},
            {"role": "user",   "content": user},
        ],
    )
    return resp.choices[0].message.content


def _call_deepseek(system: str, user: str) -> str:
    import requests
    key = os.environ.get("OPENROUTER_API_KEY", "")
    if not key:
        raise ValueError("OPENROUTER_API_KEY not set")
    resp = requests.post(
        "https://openrouter.ai/api/v1/chat/completions",
        headers={
            "Authorization": f"Bearer {key}",
            "Content-Type":  "application/json",
            "HTTP-Referer":  "https://genomicsinsight.app",
            "X-Title":       "GenomicsInsight",
        },
        json={
            "model": "deepseek/deepseek-r1:free",
            "max_tokens": 3000,
            "messages": [
                {"role": "system", "content": system},
                {"role": "user",   "content": user},
            ],
        },
        timeout=90,
    )
    if resp.status_code == 429:
        raise RuntimeError("rate_limit")
    resp.raise_for_status()
    return resp.json()["choices"][0]["message"]["content"]


def _parse_json_response(raw: str) -> dict:
    """Strip markdown fences and parse JSON robustly."""
    raw = raw.strip()
    raw = re.sub(r"^```json\s*", "", raw)
    raw = re.sub(r"^```\s*",     "", raw)
    raw = re.sub(r"\s*```$",     "", raw)
    # Extract first JSON object if there's surrounding text
    match = re.search(r"\{.*\}", raw, re.DOTALL)
    if match:
        raw = match.group(0)
    return json.loads(raw)


# ─────────────────────────────────────────────────────────────────────
# 4. MAIN ANNOTATOR
# ─────────────────────────────────────────────────────────────────────

def annotate_cell_types(markers: dict, tissue: str = "unknown",
                         organism: str = "human",
                         verbose: bool = True) -> dict:
    """
    Send marker genes to the best available free LLM and return
    structured cell type annotations.

    Uses Gemini first (best biology knowledge), falls back to
    DeepSeek R1 (strong reasoning), then Groq Llama (fast fallback).

    Parameters
    ----------
    markers  : dict from marker_genes.json
    tissue   : tissue context (e.g. 'PBMC', 'lung', 'brain')
    organism : 'human' or 'mouse'
    verbose  : print progress

    Returns
    -------
    dict with annotations per cluster + summary
    """
    user_prompt = build_annotation_prompt(markers, tissue, organism)

    if verbose:
        print(f"\n── Cell Type Annotation ─────────────────────────────────")
        print(f"  Clusters to annotate: {len(markers)}")
        print(f"  Tissue context: {tissue}")
        print(f"  Organism: {organism}")
        print(f"  Prompt size: {len(user_prompt)} chars")

    # Fallback chain: Gemini → DeepSeek R1 → Groq
    callers = [
        ("gemini-2.5-flash",  _call_gemini),
        ("deepseek-r1",       _call_deepseek),
        ("groq-llama-3.3-70b",_call_groq),
    ]

    last_error = None
    for model_id, caller in callers:
        if verbose:
            print(f"\n  Trying {model_id}...")
        try:
            raw = caller(SYSTEM_PROMPT, user_prompt)
            result = _parse_json_response(raw)

            # Validate structure
            if "annotations" not in result:
                raise ValueError("Response missing 'annotations' key")

            result["_meta"] = {
                "model_used":  model_id,
                "tissue":      tissue,
                "organism":    organism,
                "n_clusters":  len(markers),
            }

            if verbose:
                print(f"  ✅  {model_id} responded")
                print(f"\n  Cell type annotations:")
                for cl, ann in sorted(result["annotations"].items(),
                                      key=lambda x: int(x[0])
                                      if x[0].isdigit() else 999):
                    conf = ann.get("confidence", "?")
                    ct   = ann.get("cell_type", "?")
                    km   = ", ".join(ann.get("key_markers", [])[:3])
                    icon = "✓" if conf == "high" else "~" if conf == "medium" else "?"
                    print(f"    {icon} Cluster {cl:>2}: {ct:<35} [{conf}]  ({km})")

                if "summary" in result:
                    print(f"\n  Summary: {result['summary']}")

            return result

        except ValueError as e:
            if verbose:
                print(f"  ⚠  {model_id} skipped — {e}")
            continue
        except Exception as e:
            last_error = str(e)
            reason = "rate limit" if "rate_limit" in str(e).lower() else str(e)[:60]
            if verbose:
                print(f"  ✗  {model_id} failed — {reason}")
            continue

    raise RuntimeError(
        f"All annotation models failed. Last error: {last_error}\n"
        f"Check API keys in .env file."
    )


# ─────────────────────────────────────────────────────────────────────
# 5. APPLY ANNOTATIONS BACK TO H5AD
# ─────────────────────────────────────────────────────────────────────

def apply_annotations_to_adata(adata, annotations: dict) -> None:
    """
    Add cell type labels back to the AnnData object as obs columns.
    Modifies adata in-place.

    Adds:
      adata.obs["cell_type"]            — full label e.g. "CD4+ T cells"
      adata.obs["cell_type_confidence"] — high / medium / low
      adata.obs["cell_type_short"]      — shortened label for plotting
    """
    import pandas as pd

    ann = annotations.get("annotations", {})

    cell_types  = []
    confidences = []
    shorts      = []

    for leiden_cl in adata.obs["leiden"]:
        info = ann.get(str(leiden_cl), {})
        ct   = info.get("cell_type",  f"Cluster {leiden_cl}")
        conf = info.get("confidence", "unknown")

        # Short label: first two words max
        short = " ".join(ct.split()[:2])

        cell_types.append(ct)
        confidences.append(conf)
        shorts.append(short)

    adata.obs["cell_type"]            = pd.Categorical(cell_types)
    adata.obs["cell_type_confidence"] = pd.Categorical(confidences)
    adata.obs["cell_type_short"]      = pd.Categorical(shorts)

    print(f"\n  Cell type columns added to AnnData:")
    print(f"    obs['cell_type']            — {adata.obs['cell_type'].nunique()} unique types")
    print(f"    obs['cell_type_confidence'] — distribution:")
    for conf, count in adata.obs["cell_type_confidence"].value_counts().items():
        print(f"      {conf}: {count} clusters")


# ─────────────────────────────────────────────────────────────────────
# 6. MAIN
# ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="GenomicsInsight cell type annotator — LLM-powered cluster annotation"
    )
    parser.add_argument("markers",
                        help="Path to marker_genes.json from umap_generator.py")
    parser.add_argument("--tissue",   default="unknown",
                        help="Tissue context: PBMC, lung, brain, etc. (default: unknown)")
    parser.add_argument("--organism", default="human",
                        help="Organism: human or mouse (default: human)")
    parser.add_argument("--h5ad",     default=None,
                        help="Optional: apply annotations back to this h5ad file")
    parser.add_argument("--out",      default=None,
                        help="Output JSON path (default: annotations.json in same dir)")
    args = parser.parse_args()

    markers_path = Path(args.markers)
    if not markers_path.exists():
        print(f"Error: file not found: {markers_path}")
        return

    markers = json.loads(markers_path.read_text())

    out_path = Path(args.out) if args.out else markers_path.parent / "annotations.json"

    # Run annotation
    result = annotate_cell_types(
        markers,
        tissue=args.tissue,
        organism=args.organism,
    )

    # Save annotations
    out_path.write_text(json.dumps(result, indent=2))
    print(f"\n  Annotations saved: {out_path}")

    # Apply to h5ad if provided
    if args.h5ad:
        import anndata as ad
        h5ad_path = Path(args.h5ad)
        print(f"\n  Applying to {h5ad_path.name}...")
        adata = ad.read_h5ad(h5ad_path)
        apply_annotations_to_adata(adata, result)
        adata.write_h5ad(h5ad_path)
        print(f"  Saved annotated h5ad: {h5ad_path}")

    print(f"\n✅  Annotation complete.")
    print(f"    Run umap_generator.py again with --label cell_type to see annotated UMAP")
    print(f"    Or run report_generator.py to include annotations in the PDF")
    print()


if __name__ == "__main__":
    main()