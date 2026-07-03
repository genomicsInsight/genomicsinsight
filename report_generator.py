"""
report_generator.py
===================
Generates a publication-ready PDF QC report for a scRNA-seq dataset.
Combines the dataset profile, QC summary, QC plots, and LLM analysis
into a single clean document a researcher can put in a paper or share.

Usage
-----
  # Basic (profile + QC summary + plot):
  python report_generator.py \\
      --profile profile.json \\
      --qc      qc_results/qc_summary.json \\
      --plot    qc_results/qc_plots.png

  # Full (includes LLM analysis from llm_router):
  python report_generator.py \\
      --profile  profile.json \\
      --qc       qc_results/qc_summary.json \\
      --plot     qc_results/qc_plots.png \\
      --analysis analysis.json \\
      --out      genomicsinsight_report.pdf

Install
-------
  pip install reportlab
"""

import argparse
import io
import json
import os
from datetime import datetime
from pathlib import Path

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.colors import HexColor
from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_RIGHT
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table,
    TableStyle, Image, HRFlowable, PageBreak
)
from reportlab.platypus.flowables import Flowable

# ── Colours (dark palette rendered on white PDF) ───────────────────
# We use a light-mode PDF (white bg) for print compatibility,
# but keep the accent colours from the GenomicsInsight UI.
WHITE   = HexColor("#FFFFFF")
BG      = HexColor("#F8F8FC")       # page background
CARD    = HexColor("#F0F0FA")       # card/table background
ACCENT  = HexColor("#5A52E8")       # purple accent
GREEN   = HexColor("#16A34A")
AMBER   = HexColor("#D97706")
RED     = HexColor("#DC2626")
TEXT    = HexColor("#0F0F1A")       # near-black body
TEXT2   = HexColor("#4A4A6A")       # muted grey
BORDER  = HexColor("#DDDDF0")
LINE    = HexColor("#C8C8E8")


# ─────────────────────────────────────────────────────────────────────
# 1. STYLES
# ─────────────────────────────────────────────────────────────────────

def make_styles():
    return {
        "title": ParagraphStyle(
            "title", fontSize=22, textColor=TEXT, fontName="Helvetica-Bold",
            spaceAfter=4, alignment=TA_LEFT,
        ),
        "subtitle": ParagraphStyle(
            "subtitle", fontSize=11, textColor=TEXT2, fontName="Helvetica",
            spaceAfter=2,
        ),
        "h2": ParagraphStyle(
            "h2", fontSize=13, textColor=ACCENT, fontName="Helvetica-Bold",
            spaceBefore=16, spaceAfter=6,
        ),
        "h3": ParagraphStyle(
            "h3", fontSize=10, textColor=TEXT, fontName="Helvetica-Bold",
            spaceBefore=8, spaceAfter=3,
        ),
        "body": ParagraphStyle(
            "body", fontSize=9, textColor=TEXT2, fontName="Helvetica",
            leading=13, spaceAfter=3,
        ),
        "body_dark": ParagraphStyle(
            "body_dark", fontSize=9, textColor=TEXT, fontName="Helvetica",
            leading=13, spaceAfter=3,
        ),
        "mono": ParagraphStyle(
            "mono", fontSize=8, textColor=HexColor("#2244AA"),
            fontName="Courier", leading=12, spaceAfter=3,
            backColor=CARD, leftIndent=8, rightIndent=8,
            spaceBefore=3, wordWrap="CJK",
        ),
        "flag": ParagraphStyle(
            "flag", fontSize=9, textColor=HexColor("#7C1D1D"),
            fontName="Helvetica", leading=13, spaceAfter=3,
            backColor=HexColor("#FEE2E2"), leftIndent=8,
        ),
        "good": ParagraphStyle(
            "good", fontSize=9, textColor=HexColor("#14532D"),
            fontName="Helvetica", leading=13, spaceAfter=3,
            backColor=HexColor("#DCFCE7"), leftIndent=8,
        ),
        "caption": ParagraphStyle(
            "caption", fontSize=8, textColor=TEXT2, fontName="Helvetica-Oblique",
            alignment=TA_CENTER, spaceAfter=6,
        ),
        "footer": ParagraphStyle(
            "footer", fontSize=7, textColor=TEXT2, fontName="Helvetica",
            alignment=TA_CENTER,
        ),
    }


# ─────────────────────────────────────────────────────────────────────
# 2. HELPER FLOWABLES
# ─────────────────────────────────────────────────────────────────────

def hr(color=LINE, space_before=4, space_after=8):
    return HRFlowable(
        width="100%", thickness=0.5, color=color,
        spaceAfter=space_after, spaceBefore=space_before
    )


def stat_table(rows, col_widths=None):
    """
    Two-column key-value table styled as a stats panel.
    rows: list of (label, value) tuples
    """
    data = [["Metric", "Value"]] + [[r[0], str(r[1])] for r in rows]
    w = col_widths or [10 * cm, 7 * cm]
    t = Table(data, colWidths=w)
    t.setStyle(TableStyle([
        ("BACKGROUND",   (0, 0), (-1, 0),  ACCENT),
        ("TEXTCOLOR",    (0, 0), (-1, 0),  WHITE),
        ("FONTNAME",     (0, 0), (-1, 0),  "Helvetica-Bold"),
        ("FONTSIZE",     (0, 0), (-1, -1), 8),
        ("FONTNAME",     (0, 1), (-1, -1), "Helvetica"),
        ("TEXTCOLOR",    (0, 1), (-1, -1), TEXT2),
        ("TEXTCOLOR",    (1, 1), (-1, -1), TEXT),
        ("BACKGROUND",   (0, 1), (-1, -1), WHITE),
        ("ROWBACKGROUNDS",(0, 1),(-1, -1), [WHITE, BG]),
        ("GRID",         (0, 0), (-1, -1), 0.3, BORDER),
        ("TOPPADDING",   (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING",(0, 0), (-1, -1), 5),
        ("LEFTPADDING",  (0, 0), (-1, -1), 8),
    ]))
    return t


def qc_comparison_table(qc: dict):
    """Before/after QC comparison table."""
    af = qc.get("after_filter", {})
    th = qc.get("thresholds", {})
    data = [
        ["Metric",             "Before QC",
         "After QC",           "Threshold Applied"],
        ["Cells",
         f"{qc['n_cells_before']:,}",
         f"{qc['n_cells_after']:,} ({qc['pct_removed']:.1f}% removed)",
         "—"],
        ["Mito genes in dataset",
         f"{qc['n_mito_genes']}",
         f"{qc['n_mito_genes']}",
         "—"],
        ["Median genes/cell",
         "—",
         f"{af.get('median_genes', 0):.0f}",
         f"≥{th.get('min_genes', '?')}  ≤{th.get('max_genes', '?')}"],
        ["Median UMI/cell",
         "—",
         f"{af.get('median_umi', 0):.0f}",
         f"≥{th.get('min_umi', '?')}  ≤{th.get('max_umi', '?')}"],
        ["Mean mito %",
         "not calculated",
         f"{af.get('mean_mito_pct', 0):.2f}%",
         f"≤{th.get('max_mito', '?')}%"],
        ["Cells with >10% mito",
         "—",
         f"{af.get('pct_high_mito', 0):.1f}% of cells",
         "—"],
    ]
    col_w = [5.5 * cm, 3.5 * cm, 5 * cm, 4 * cm]
    t = Table(data, colWidths=col_w)
    t.setStyle(TableStyle([
        ("BACKGROUND",    (0, 0), (-1, 0),  ACCENT),
        ("TEXTCOLOR",     (0, 0), (-1, 0),  WHITE),
        ("FONTNAME",      (0, 0), (-1, 0),  "Helvetica-Bold"),
        ("FONTSIZE",      (0, 0), (-1, -1), 8),
        ("FONTNAME",      (0, 1), (-1, -1), "Helvetica"),
        ("TEXTCOLOR",     (0, 1), (-1, -1), TEXT2),
        ("TEXTCOLOR",     (1, 1), (-1, -1), TEXT),
        ("BACKGROUND",    (0, 1), (-1, -1), WHITE),
        ("ROWBACKGROUNDS",(0, 1), (-1, -1), [WHITE, BG]),
        ("GRID",          (0, 0), (-1, -1), 0.3, BORDER),
        ("TOPPADDING",    (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("LEFTPADDING",   (0, 0), (-1, -1), 6),
    ]))
    return t


# ─────────────────────────────────────────────────────────────────────
# 3. SECTION BUILDERS
# ─────────────────────────────────────────────────────────────────────

def section_header(story, title, styles):
    story.append(Spacer(1, 8))
    story.append(Paragraph(title, styles["h2"]))
    story.append(hr())


def build_cover(story, profile, qc, styles, filename):
    """Page 1 — cover / header."""
    shape   = profile.get("shape", {})
    n_cells = shape.get("n_cells", "?")
    n_genes = shape.get("n_genes", "?")
    now     = datetime.now().strftime("%B %d, %Y  %H:%M")

    story.append(Paragraph("GenomicsInsight", ParagraphStyle(
        "brand", fontSize=20, textColor=ACCENT, fontName="Helvetica-Bold",
        spaceAfter=6, spaceBefore=0)))
    story.append(Paragraph("scRNA-seq Quality Control Report",
        ParagraphStyle("rptitle", fontSize=18, textColor=TEXT,
                       fontName="Helvetica-Bold", spaceAfter=8, spaceBefore=0)))
    story.append(hr(ACCENT, 2, 10))
    story.append(Paragraph(
        f"<b>File:</b> {filename}   &nbsp;|&nbsp;   "
        f"<b>Cells:</b> {n_cells:,}   &nbsp;|&nbsp;   "
        f"<b>Genes:</b> {n_genes:,}   &nbsp;|&nbsp;   "
        f"<b>Generated:</b> {now}",
        styles["body"],
    ))
    story.append(Spacer(1, 6))

    # QC verdict banner
    n_removed = qc.get("n_removed", 0)
    n_before  = qc.get("n_cells_before", 1)
    pct       = qc.get("pct_removed", 0)
    if pct < 5:
        verdict, vstyle = f"PASS — {pct:.1f}% cells removed. Dataset quality is good.", "good"
    elif pct < 20:
        verdict, vstyle = f"ACCEPTABLE — {pct:.1f}% cells removed. Review QC plots.", "good"
    else:
        verdict, vstyle = f"REVIEW NEEDED — {pct:.1f}% cells removed ({n_removed:,}). Check thresholds.", "flag"
    story.append(Paragraph(f"QC Verdict: {verdict}", styles[vstyle]))
    story.append(Spacer(1, 4))


def build_dataset_overview(story, profile, styles):
    section_header(story, "1.  Dataset Overview", styles)
    shape  = profile.get("shape", {})
    matrix = profile.get("matrix", {})
    cpc    = matrix.get("counts_per_cell", {})
    gpc    = matrix.get("genes_per_cell", {})
    reductions = profile.get("reductions", {})

    rows = [
        ("Cells",                f"{shape.get('n_cells', '?'):,}"),
        ("Genes",                f"{shape.get('n_genes', '?'):,}"),
        ("Sparsity",             f"{matrix.get('sparsity', 0):.1%} zeros"),
        ("Median UMI / cell",    f"{cpc.get('median', '?'):,}"),
        ("Mean UMI / cell",      f"{cpc.get('mean', '?'):,.1f}"),
        ("Median genes / cell",  f"{gpc.get('median', '?'):,}"),
        ("UMAP precomputed",     "Yes" if reductions.get("umap") else "No"),
        ("PCA precomputed",      "Yes" if reductions.get("pca")  else "No"),
        ("Layers",               ", ".join(profile.get("layers", [])) or "None"),
    ]
    story.append(stat_table(rows))

    # Obs columns — show categorical only (numeric QC cols clutter page 1)
    obs = profile.get("obs_columns", {})
    cat_cols = {k: v for k, v in obs.items() if v.get("type") == "categorical"}
    if cat_cols:
        story.append(Spacer(1, 8))
        story.append(Paragraph("Cell metadata columns (categorical):", styles["h3"]))
        for col, info in cat_cols.items():
            top = list(info.get("top_values", {}).keys())[:4]
            detail = f"categorical  ·  {info.get('n_unique','?')} unique  ·  e.g. {', '.join(top)}"
            story.append(Paragraph(f"<b>{col}</b>  —  {detail}", styles["body"]))

    # Gene sample
    genes = profile.get("gene_names_sample", [])
    if genes:
        story.append(Spacer(1, 4))
        story.append(Paragraph("Sample gene names (first 15):", styles["h3"]))
        story.append(Paragraph(", ".join(genes[:15]), styles["mono"]))


def build_qc_section(story, qc, styles):
    section_header(story, "2.  Quality Control", styles)

    af = qc.get("after_filter", {})
    th = qc.get("thresholds", {})

    # Thresholds used
    story.append(Paragraph("Thresholds applied:", styles["h3"]))
    thresh_str = (
        f"min_genes={th.get('min_genes','?')}  ·  "
        f"max_genes={th.get('max_genes','?')}  ·  "
        f"min_umi={th.get('min_umi','?')}  ·  "
        f"max_umi={th.get('max_umi','?')}  ·  "
        f"max_mito={th.get('max_mito','?')}%"
    )
    story.append(Paragraph(thresh_str, styles["mono"]))
    story.append(Spacer(1, 8))

    # Before/after table
    story.append(Paragraph("Before / After comparison:", styles["h3"]))
    story.append(qc_comparison_table(qc))
    story.append(Spacer(1, 6))

    # Flags
    flags = []
    if af.get("pct_high_mito", 0) > 15:
        flags.append(f"⚠ High proportion of cells with >10% mito ({af['pct_high_mito']:.1f}%). Consider lowering max_mito threshold.")
    if qc.get("pct_removed", 0) > 25:
        flags.append(f"⚠ Large fraction of cells removed ({qc['pct_removed']:.1f}%). Thresholds may be too strict.")
    if af.get("median_genes", 0) < 500:
        flags.append("⚠ Low median genes/cell after filtering. May indicate shallow sequencing depth.")
    if qc.get("n_mito_genes", 0) == 0:
        flags.append("⚠ No mitochondrial genes detected. Check that gene names start with MT- or mt-.")

    if flags:
        story.append(Paragraph("Quality flags:", styles["h3"]))
        for f in flags:
            story.append(Paragraph(f, styles["flag"]))
    else:
        story.append(Paragraph("✓ No quality flags raised.", styles["good"]))


def build_plot_section(story, plot_path, styles):
    section_header(story, "3.  QC Plots", styles)
    story.append(Paragraph(
        "Six-panel figure: histograms of genes/cell, UMI/cell, and mitochondrial % "
        "before and after filtering. Bottom-right: UMI vs genes scatter coloured by mito %.",
        styles["body"],
    ))
    story.append(Spacer(1, 6))

    # Fit image to page width
    page_w = A4[0] - 4 * cm   # 2cm margins each side
    img = Image(str(plot_path), width=page_w, height=page_w * 0.63)
    story.append(img)
    story.append(Paragraph(
        "Figure 1. QC distributions before and after filtering.",
        styles["caption"],
    ))


def build_analysis_section(story, analysis, styles):
    section_header(story, "4.  LLM-Powered Dataset Analysis", styles)

    model = analysis.get("_meta", {}).get("model_used", "unknown")
    story.append(Paragraph(
        f"Analysis generated by <b>{model}</b> based on the dataset profile.",
        styles["body"],
    ))
    story.append(Spacer(1, 4))

    # Summary
    summary = analysis.get("dataset_summary", "")
    if summary:
        story.append(Paragraph("Dataset Summary", styles["h3"]))
        story.append(Paragraph(summary, styles["body_dark"]))

    # Estimated context
    ctx = analysis.get("estimated_context", {})
    if ctx:
        story.append(Paragraph("Estimated Context", styles["h3"]))
        ctx_str = (f"Organism: <b>{ctx.get('organism','?')}</b>  ·  "
                   f"Tissue: <b>{ctx.get('tissue_guess','?')}</b>  ·  "
                   f"Disease: <b>{ctx.get('disease_context','?')}</b>  ·  "
                   f"Confidence: {ctx.get('confidence','?')}")
        story.append(Paragraph(ctx_str, styles["body"]))

    # Quality assessment
    qa = analysis.get("quality_assessment", {})
    if qa:
        story.append(Paragraph("Quality Assessment", styles["h3"]))
        overall = qa.get("overall", "").upper()
        vstyle = "good" if overall in ("GOOD","ACCEPTABLE") else "flag"
        story.append(Paragraph(f"Overall: {overall}", styles[vstyle]))
        for key in ["cell_count_verdict","gene_coverage_verdict","mito_verdict","sparsity_verdict"]:
            val = qa.get(key,"")
            if val:
                label = key.replace("_verdict","").replace("_"," ").title()
                story.append(Paragraph(f"<b>{label}:</b>  {val}", styles["body"]))
        for flag in qa.get("flags", []):
            story.append(Paragraph(f"⚠ {flag}", styles["flag"]))

    # Cell type hints — table with constrained column widths
    hints = analysis.get("cell_type_hints", [])
    if hints:
        story.append(Paragraph("Cell Type Hints", styles["h3"]))
        ct_data = [["Cluster", "Cell Type", "Conf.", "Reasoning"]]
        for h in hints:
            cluster = h.get("cluster_or_column", "?")
            hint    = h.get("hint", "")
            conf    = h.get("confidence", "?")
            # Split "CellType — reasoning" on the em dash
            if " — " in hint:
                parts     = hint.split(" — ", 1)
                cell_type = parts[0].strip()
                r_text = parts[1].strip()
                if len(r_text) > 160:
                    r_text = r_text[:160].rsplit(' ', 1)[0] + "…"
                reasoning = r_text
            else:
                cell_type = hint[:40]
                reasoning = ""
            ct_data.append([
                Paragraph(cluster,   styles["body"]),
                Paragraph(cell_type, styles["body_dark"]),
                Paragraph(conf,      styles["body"]),
                Paragraph(reasoning, styles["body"]),
            ])
        ct = Table(ct_data, colWidths=[2.8*cm, 4.2*cm, 1.8*cm, 8.2*cm])
        ct.setStyle(TableStyle([
            ("BACKGROUND",    (0,0), (-1,0),  ACCENT),
            ("TEXTCOLOR",     (0,0), (-1,0),  WHITE),
            ("FONTNAME",      (0,0), (-1,0),  "Helvetica-Bold"),
            ("FONTSIZE",      (0,0), (-1,-1), 8),
            ("FONTNAME",      (0,1), (-1,-1), "Helvetica"),
            ("TEXTCOLOR",     (0,1), (-1,-1), TEXT2),
            ("BACKGROUND",    (0,1), (-1,-1), WHITE),
            ("ROWBACKGROUNDS",(0,1), (-1,-1), [WHITE, BG]),
            ("GRID",          (0,0), (-1,-1), 0.3, BORDER),
            ("TOPPADDING",    (0,0), (-1,-1), 4),
            ("BOTTOMPADDING", (0,0), (-1,-1), 4),
            ("LEFTPADDING",   (0,0), (-1,-1), 5),
            ("VALIGN",        (0,0), (-1,-1), "TOP"),
            ("WORDWRAP",      (0,0), (-1,-1), True),
        ]))
        story.append(ct)
        story.append(Spacer(1, 6))

    # Recommended steps
    steps = analysis.get("recommended_steps", [])
    if steps:
        story.append(PageBreak())
        section_header(story, "5.  Recommended Analysis Steps", styles)
        for s in steps:
            priority = s.get("priority","optional")
            icon = {"must-do":"🔴","recommended":"🟡","optional":"🟢"}.get(priority,"•")
            # Truncate why/code to avoid overflow
            why  = (s.get("why","") or "")[:300]
            code = (s.get("scanpy_code","") or "")[:200]
            story.append(Paragraph(
                f"Step {s['step']}: <b>{s.get('title','')}</b>  [{priority}]",
                styles["h3"],
            ))
            if why:
                story.append(Paragraph(why, styles["body"]))
            if code:
                story.append(Paragraph(code.replace("\n","<br/>"), styles["mono"]))
            story.append(Spacer(1, 6))

    # Parameters
    params = analysis.get("parameter_suggestions", {})
    if params:
        story.append(Paragraph("Suggested Parameters", styles["h3"]))
        rows = [(k, v) for k, v in params.items()]
        story.append(stat_table(rows, col_widths=[6*cm, 10*cm]))

    # Questions for researcher
    questions = analysis.get("questions_for_researcher", [])
    if questions:
        story.append(Spacer(1, 8))
        story.append(Paragraph("Questions to Clarify", styles["h3"]))
        for q in questions:
            story.append(Paragraph(f"• {q}", styles["body"]))


def build_methods_section(story, profile, qc, styles):
    """Auto-generated Methods section suitable for copy-pasting into a paper."""
    section_header(story, "6.  Methods (for paper)", styles)
    shape = profile.get("shape", {})
    th    = qc.get("thresholds", {})
    af    = qc.get("after_filter", {})

    methods_text = (
        f"scRNA-seq data was loaded and analysed using Scanpy (Wolf et al., 2018). "
        f"The dataset comprised {shape.get('n_cells','?'):,} cells and {shape.get('n_genes','?'):,} genes. "
        f"Quality control was performed using GenomicsInsight. "
        f"Mitochondrial gene percentages were computed using genes prefixed with 'MT-'. "
        f"Cells were filtered to retain those with at least {th.get('min_genes','?')} and at most "
        f"{th.get('max_genes','?')} genes detected, total UMI counts between "
        f"{th.get('min_umi','?')} and {th.get('max_umi','?')}, and mitochondrial gene percentage "
        f"below {th.get('max_mito','?')}%. "
        f"After filtering, {qc.get('n_cells_after','?'):,} cells were retained "
        f"(median {af.get('median_genes',0):.0f} genes/cell, "
        f"median {af.get('median_umi',0):.0f} UMI/cell, "
        f"mean mitochondrial percentage {af.get('mean_mito_pct',0):.1f}%). "
        f"Counts were normalised to 10,000 UMI per cell and log-transformed (log1p). "
        f"Highly variable genes were identified and used for PCA, followed by "
        f"neighbour graph construction and UMAP visualisation. "
        f"Cell clusters were identified using the Leiden algorithm."
    )
    story.append(Paragraph(methods_text, styles["body_dark"]))
    story.append(Spacer(1, 6))
    story.append(Paragraph(
        "<b>Citation:</b> Wolf, F.A., Angerer, P. & Theis, F.J. "
        "SCANPY: large-scale single-cell gene expression data analysis. "
        "<i>Genome Biology</i> 19, 15 (2018).",
        styles["body"],
    ))


# ─────────────────────────────────────────────────────────────────────
# 4. MAIN PDF BUILDER
# ─────────────────────────────────────────────────────────────────────

def build_report(profile: dict, qc: dict, plot_path: Path,
                 analysis: dict = None, out_path: Path = None,
                 filename: str = "dataset.h5ad") -> Path:

    if out_path is None:
        out_path = Path("genomicsinsight_report.pdf")

    styles = make_styles()

    # Page template with footer
    def on_page(canvas, doc):
        canvas.saveState()
        canvas.setFillColor(TEXT2)
        canvas.setFont("Helvetica", 7)
        page_str = f"GenomicsInsight QC Report  ·  Page {doc.page}  ·  {datetime.now().strftime('%Y-%m-%d')}"
        canvas.drawCentredString(A4[0] / 2, 1.2 * cm, page_str)
        canvas.restoreState()

    doc = SimpleDocTemplate(
        str(out_path), pagesize=A4,
        leftMargin=2.2*cm, rightMargin=2.2*cm,
        topMargin=2.2*cm, bottomMargin=2.2*cm,
        title="GenomicsInsight QC Report",
        author="GenomicsInsight",
    )

    story = []

    # Page 1 — Cover + dataset overview (compact)
    build_cover(story, profile, qc, styles, filename)
    story.append(Spacer(1, 6))
    build_dataset_overview(story, profile, styles)

    # Page 2 — QC metrics table (always fresh page — avoids split table)
    story.append(PageBreak())
    build_qc_section(story, qc, styles)

    # Page 3 — QC plots
    if plot_path and Path(plot_path).exists():
        story.append(PageBreak())
        build_plot_section(story, plot_path, styles)

    # Page 4 — Cell types + biological analysis
    if analysis:
        story.append(PageBreak())
        build_analysis_section(story, analysis, styles)

    # Last page — Methods (copy-paste for papers)
    story.append(PageBreak())
    build_methods_section(story, profile, qc, styles)

    doc.build(story, onFirstPage=on_page, onLaterPages=on_page)
    print(f"\n✅  Report saved: {out_path}  ({out_path.stat().st_size // 1024} KB)\n")
    return out_path


# ─────────────────────────────────────────────────────────────────────
# 5. CLI
# ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="GenomicsInsight — generate PDF QC report"
    )
    parser.add_argument("--profile",  required=True,  help="profile.json from h5ad_profiler.py")
    parser.add_argument("--qc",       required=True,  help="qc_summary.json from qc_pipeline.py")
    parser.add_argument("--plot",     required=True,  help="qc_plots.png from qc_pipeline.py")
    parser.add_argument("--analysis", default=None,   help="analysis.json from llm_router.py (optional)")
    parser.add_argument("--out",      default="genomicsinsight_report.pdf", help="Output PDF path")
    parser.add_argument("--filename", default="dataset.h5ad",        help="Original filename (for cover page)")
    args = parser.parse_args()

    profile  = json.loads(Path(args.profile).read_text())
    qc       = json.loads(Path(args.qc).read_text())

    # Load analysis — handle plain text, partial JSON, or empty files gracefully
    analysis = None
    if args.analysis:
        raw = Path(args.analysis).read_text().strip()
        if raw:
            # Strip markdown fences if present
            import re
            raw = re.sub(r"^```json\s*", "", raw)
            raw = re.sub(r"\s*```$", "", raw)
            raw = raw.strip()
            try:
                analysis = json.loads(raw)
            except json.JSONDecodeError:
                # File contains plain text (not JSON) — wrap it as a summary
                print(f"  Note: {args.analysis} is not valid JSON — using as plain text summary")
                analysis = {
                    "dataset_summary": raw[:2000],
                    "_meta": {"model_used": "unknown", "label": "unknown"},
                }
        else:
            print(f"  Note: {args.analysis} is empty — skipping analysis section")

    plot     = Path(args.plot)
    out      = Path(args.out)

    print(f"\nBuilding PDF report...")
    print(f"  Profile:  {args.profile}")
    print(f"  QC:       {args.qc}")
    print(f"  Plot:     {args.plot}")
    if analysis:
        print(f"  Analysis: {args.analysis}")

    build_report(profile, qc, plot, analysis, out, args.filename)


if __name__ == "__main__":
    main()