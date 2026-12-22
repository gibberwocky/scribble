#!/usr/bin/env python3
"""
DGE_comprehensive.py
====================

Description
-----------
Build a self-contained, offline-capable interactive HTML5 workbench for
exploring pseudobulk differential gene expression (DGE), gene set enrichment
analysis (GSEA), cross-analysis concordance, and model QC diagnostics generated
by `scripts/DGE_v3.py` and/or `scripts/DGE_compare.py`.

Unlike the static summary tables produced by `scripts/DGE_report.py`, the HTML
report generated here is designed to act as the primary user-facing interface
for the entire analysis. All data, styling, and interactive plotting code are
embedded directly into a single `.html` file with zero external CDN
dependencies and no static PNG images so it opens reliably via `file://` on
both laptops and air-gapped HPC clusters.

Interactive Features (6 Tabs)
-----------------------------
1. **Overview & QC**
   - Live KPI summary cards, interactive diverging bar chart of Up/Down DE
     hits per cell type, stacked bar chart of enriched/depleted GSEA pathways,
     sortable/searchable Cell-Type QC Triage table (with depth-confounding and
     global BH-FDR indicators), and Run Manifest / Experimental Design viewer.
   - Custom overview thresholds recalculate hit counts across all cell types on
     the fly.
2. **Cell Counts & Sample Coverage**
   - Automatically discovers `<input_stem>_<annotation_safe>_counts.csv` (and
     `<annotation_safe>_sample_design.csv`) from `DGE_v3.py` or
     `<comparison_dir>/cell_counts/` from `DGE_compare.py` without requiring
     extra CLI paths.
   - Interactive filters for Analysis, live `Min Cells / Sample` pseudobulk
     eligibility cutoff (preloaded from `run_manifest.json`), Heatmap Scale
     (`Raw Counts`, `log10(Cells + 1)`, `% of Sample`), Sample Grouping,
     Composition Mode (`100% Proportional` vs. `Absolute`), Min Total Cells,
     and Cell-Type / Sample search.
   - Interactive Total Cells & Eligible Samples bar chart, Per-Sample Stacked
     Composition chart, full Cell-Type x Sample Counts Heatmap (highlighting
     below-cutoff dropouts), and sortable Counts Matrix table with CSV export.
3. **Differential Expression (DE)**
   - Custom filters for Analysis, Cell Type, Max within-cell-type FDR, Max
     Global BH-FDR (when present), Max Nominal p-value, Min |log2FC|, MLE vs.
     Shrunken LFC toggle (when present), Min |stat|, Min baseMean, Direction,
     multi-gene symbol search/highlight, ribosomal gene exclusion, and Top-N
     plot label density.
   - Interactive HiDPI Volcano Plot and MA Plot with moving threshold guides,
     colorblind-safe legends, hover tooltips, click-to-highlight, PNG export,
     and plain-English interpretation callouts.
   - Sortable, paginated gene table with filtered CSV export.
4. **Pathway Enrichment (GSEA)**
   - Custom filters for Analysis, Cell Type, Gene-Set Collection, Max FDR
     q-val, Max Global GSEA FDR (when present), Min |NES|, Direction, Term or
     Leading-Edge Gene search, and Top-N plot count.
   - Interactive GSEA Lollipop/Dot Plot (size = Tag %, color = direction &
     significance, SVG export) and Pathway Volcano Plot (NES vs -log10 FDR,
     PNG export), plus plain-English interpretation boxes.
   - Sortable, paginated pathway table with clickable Leading-Edge gene chips
     that jump directly to the DE tab highlighted on that gene, plus CSV export.
5. **Cross-Analysis Comparison** (active when `--comparison_dir` is provided)
   - Live pairwise concordance exploration across analyses for both DE
     (`log2FoldChange` or `stat`) and GSEA (`NES`), with interactive controls
     for Reference FDR, Concordance FDR, Min |log2FC|/|NES|, Min |delta| for
     shift/discordance, Min supporting analyses, Concordance Category,
     Direction, and Gene/Term search.
   - Interactive Pairwise Concordance Scatter Plot (with identity line, live
     Pearson r, Spearman rho, % same-direction statistics, category legend, and
     PNG export), Cross-Cell-Type Concordance Heatmap (click any cell to jump
     the scatter plot to that pair), Wide Comparison Table with CSV export, and
     Recurrent Leading-Edge Genes explorer with ribosomal filtering.
6. **Model Diagnostics & Inspection**
   - Interactive Pseudobulk PCA Plot (rendered live from `pca.csv`, colorable
     by contrast variable, donor, cell_line, n_cells, or library_size),
     Interactive Sample-Sample Correlation Heatmap (`sample_correlation.csv`),
     Sample Library Size & Size-Factor Bar Charts (`sample_qc.csv`, colored by
     contrast group to expose depth confounding), Interactive Dispersion/BCV Fit
     (`dispersion.csv`, with gene-level hover metrics, trend-curve hover, gene
     highlighting, and click-to-DE links), Interactive Cook's Distance Boxplots
     (`cooks_by_sample.csv`), Sample QC table, and full `diagnostics.txt` viewer.

Inputs
------
At least one of `--dge_dir` or `--comparison_dir` must be supplied:
- `--dge_dir <path>` : Output directory from a single `scripts/DGE_v3.py` run:
    - `<annotation>_DE_GSEA_summary.csv`
    - `<annotation_safe>_run_manifest.json` (or legacy `run_manifest.json`)
    - `<annotation_safe>_sample_design.csv` (or legacy `sample_design.csv`)
    - `<input_stem>_<annotation_safe>_counts.csv` (post-filtering cell counts, optional)
    - `DE/<annotation>/<cell_safe>_all_genes.csv`
    - `DE/<annotation>/all_celltypes_global_fdr.csv` (optional)
    - `GSEA/<annotation>/<cell_safe>/<gene_set>/all_pathways.csv` (optional)
    - `GSEA/<annotation>/all_pathways_global_fdr.csv` (optional)
    - `inspection/<annotation>/<cell_safe>/` (`pca.csv`,
      `sample_correlation.csv`, `sample_qc.csv`, `diagnostics.txt`,
      `dispersion.csv`, `cooks_by_sample.csv`; optional)
- `--comparison_dir <path>` : Output directory from `scripts/DGE_compare.py`:
    - `comparison_manifest.json`
    - `analysis_summary_long.csv`
    - `cell_counts/<analysis_safe>_counts.csv` (copied by `DGE_compare.py`, optional;
      falls back to source `DGE_v3.py` directories when absent)
    - `DE/all_DE_long.csv` (or `DE/by_cell_type/*.csv`)
    - `DE/pairwise_log2FC_concordance.csv`, `DE/pairwise_stat_concordance.csv`
    - `GSEA/all_GSEA_long.csv` (or `GSEA/by_cell_type/*/*.csv`, optional)
    - `GSEA/pairwise_NES_concordance.csv` (optional)
    - Automatically checks `analysis_dirs` from `comparison_manifest.json` (or
      user-supplied `--dge_dirs`) to enrich the report with `inspection/`
      diagnostics, manifests, shrunken LFCs, and global BH-FDR tables whenever
      those source directories are accessible on disk.

Outputs
-------
- A single self-contained HTML file written to `--output` (or defaulting to
  `<comparison_dir>/<comparison_name>_comprehensive_report.html` in comparison
  mode, or `<dge_dir>/<annotation_safe>_comprehensive_report.html` in
  single-analysis mode).

Usage Examples
--------------
Single `DGE_v3.py` analysis:
    python scripts/DGE_comprehensive.py \\
        --dge_dir results/my_dge_run \\
        --output results/my_dge_run/comprehensive_report.html

Multi-analysis `DGE_compare.py` comparison (auto-discovers source diagnostics):
    python scripts/DGE_comprehensive.py \\
        --comparison_dir results/my_comparison \\
        --output results/my_comparison/comprehensive_report.html
"""

import argparse
from datetime import datetime, timezone
import html
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Constants and numeric formatting configuration
# ---------------------------------------------------------------------------

# Canonical DE columns kept in the compact embedded table (in deterministic order)
DE_EMBED_COLUMNS = [
    "gene",
    "baseMean",
    "log2FoldChange",
    "log2FoldChange_shrunk",
    "lfcSE",
    "stat",
    "pval",
    "FDR",
    "FDR_global",
]

# Canonical GSEA columns kept in the compact embedded table
GSEA_EMBED_COLUMNS = [
    "Term",
    "ES",
    "NES",
    "NOM p-val",
    "FDR q-val",
    "FWER p-val",
    "Tag %",
    "Gene %",
    "Lead_genes",
    "FDR_global",
]

# Scientific-notation / high-precision columns (preserve significant digits
# instead of rounding small p-values, dispersions, or Cook's distances down to 0.0)
HIGH_PRECISION_COLS = {
    "pval",
    "FDR",
    "FDR_global",
    "NOM p-val",
    "FDR q-val",
    "FWER p-val",
    "n_cells_contrast_pval",
    "library_size_contrast_pval",
    "mean_count",
    "genewise_dispersion",
    "fitted_dispersion",
    "final_dispersion",
    "tagwise_dispersion",
    "trended_dispersion",
    "common_dispersion",
    "ql_dispersion",
    "min",
    "whisker_low",
    "q05",
    "q25",
    "median",
    "q75",
    "q95",
    "q99",
    "whisker_high",
    "max",
    "max_cooks",
    "median_cooks",
    "cooks_q95",
    "cooks_q99",
}

# Standard floating-point decimal places for non-p-value numeric columns
STANDARD_DECIMALS = 4


# ---------------------------------------------------------------------------
# CLI argument parsing
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    """
    Parse and validate command-line arguments for `DGE_comprehensive.py`.

    Why:
        Explicit validation upfront prevents partial runs and gives clear
        guidance when neither `--dge_dir` nor `--comparison_dir` is provided
        or when `--dge_dirs` / `--dge_names` lengths disagree.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Generate a self-contained interactive HTML5 exploration workbench "
            "from DGE_v3.py and/or DGE_compare.py result directories, complete "
            "with custom statistical filters, interactive plots with legends, "
            "CSV/PNG/SVG exports, and plain-English interpretation guides."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # Input sources
    parser.add_argument(
        "--dge_dir",
        type=str,
        default=None,
        help=(
            "Path to a single DGE_v3.py output directory containing summary, "
            "DE/, GSEA/, and inspection/ outputs. Use alone for single-analysis "
            "exploration, or omit when --comparison_dir is supplied."
        ),
    )
    parser.add_argument(
        "--comparison_dir",
        type=str,
        default=None,
        help=(
            "Path to a DGE_compare.py output directory containing "
            "comparison_manifest.json, analysis_summary_long.csv, DE/, and "
            "GSEA/ folders. Source DGE_v3.py directories listed in the manifest "
            "are automatically scanned for diagnostics and global FDR tables."
        ),
    )
    parser.add_argument(
        "--dge_dirs",
        nargs="+",
        default=None,
        help=(
            "Optional space-separated paths to source DGE_v3.py directories "
            "used to enrich --comparison_dir with inspection/ diagnostics, "
            "manifests, shrunken LFCs, and global BH-FDR tables if source "
            "directories were relocated after DGE_compare.py ran."
        ),
    )
    parser.add_argument(
        "--dge_names",
        nargs="+",
        default=None,
        help=(
            "Optional analysis names corresponding 1-to-1 with --dge_dirs "
            "(matching the names recorded in comparison_manifest.json). If "
            "omitted alongside --dge_dirs, directory basenames are matched."
        ),
    )
    parser.add_argument(
        "--annotation",
        type=str,
        default=None,
        help=(
            "Cell-type annotation column name used in DGE_v3.py / DGE_compare.py "
            "(e.g., cell_type_coarse). Auto-inferred from comparison_manifest.json "
            "or *_DE_GSEA_summary.csv when omitted."
        ),
    )

    # Output configuration
    parser.add_argument(
        "--output",
        type=str,
        default=None,
        help=(
            "Path for the generated self-contained HTML report file. Defaults "
            "to <comparison_dir>/<comparison_name>_comprehensive_report.html "
            "or <dge_dir>/<annotation>_comprehensive_report.html."
        ),
    )
    parser.add_argument(
        "--title",
        type=str,
        default=None,
        help=(
            "Custom title shown in the report header and browser tab. Defaults "
            "to an automatic title derived from the analysis or comparison name."
        ),
    )

    # Initial interactive filter thresholds (users can modify all of these live in HTML)
    parser.add_argument(
        "--default_fdr",
        type=float,
        default=0.05,
        help=(
            "Initial within-cell-type DE FDR threshold preloaded into the "
            "interactive Overview, DE, and Comparison reference filters."
        ),
    )
    parser.add_argument(
        "--default_nominal_p",
        type=float,
        default=1.0,
        help=(
            "Initial nominal p-value upper bound preloaded into the DE filter "
            "bar (1.0 disables nominal p-value filtering by default so FDR "
            "controls selection cleanly; presets 0.05 and 0.01 remain one click away)."
        ),
    )
    parser.add_argument(
        "--default_min_log2fc",
        type=float,
        default=0.5,
        help=(
            "Initial minimum absolute log2FoldChange threshold preloaded into "
            "the DE volcano/MA plots, DE filter bar, and comparison classifier."
        ),
    )
    parser.add_argument(
        "--default_gsea_fdr",
        type=float,
        default=0.05,
        help=(
            "Initial GSEA FDR q-val threshold preloaded into the Overview, "
            "Pathway Enrichment, and Recurrent Leading-Edge filters."
        ),
    )
    parser.add_argument(
        "--default_min_nes",
        type=float,
        default=0.0,
        help=(
            "Initial minimum absolute Normalized Enrichment Score (|NES|) "
            "filter preloaded into the Pathway Enrichment tab."
        ),
    )
    parser.add_argument(
        "--default_concordance_fdr",
        type=float,
        default=0.20,
        help=(
            "Initial secondary/concordance FDR threshold used by the live "
            "cross-analysis classifier to judge supporting evidence in "
            "lower-powered cohorts."
        ),
    )
    parser.add_argument(
        "--default_min_delta_log2fc",
        type=float,
        default=0.5,
        help=(
            "Initial minimum absolute effect-size difference (|secondary - ref| "
            "for log2FC or NES) used to flag DIRECTIONAL_DISCORDANCE (opposite "
            "sign) or MAGNITUDE_SHIFT (same sign) in the Cross-Analysis "
            "Comparison tab."
        ),
    )
    parser.add_argument(
        "--default_min_supporting",
        type=int,
        default=2,
        help=(
            "Initial minimum number of supporting analyses required to call a "
            "gene SUPPORTED_SUBSET_HIT or REFERENCE_HIT_CONCORDANT in the "
            "Cross-Analysis Comparison tab."
        ),
    )

    # File-size and embedding controls
    parser.add_argument(
        "--max_genes_per_celltype",
        type=int,
        default=0,
        help=(
            "Optional cap on the number of DE genes embedded per (analysis, "
            "cell_type) to reduce HTML file size on very large multi-cohort "
            "runs (0 embeds every tested gene). When > 0, genes are prioritized "
            "by smallest p-value then largest |stat|."
        ),
    )
    parser.add_argument(
        "--max_pathways_per_set",
        type=int,
        default=0,
        help=(
            "Optional cap on GSEA pathways embedded per (analysis, cell_type, "
            "gene_set) (0 embeds every tested pathway). When > 0, pathways are "
            "prioritized by smallest FDR q-val then largest |NES|."
        ),
    )
    parser.add_argument(
        "--embed_pngs",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "Deprecated no-op kept for CLI backwards compatibility. All "
            "diagnostic plots (including Dispersion/BCV and Cook's distance) "
            "are now rendered interactively from CSV files with no static "
            "PNG images embedded in the HTML report."
        ),
    )

    args = parser.parse_args(argv)

    # Validate mutually required inputs and paired arguments
    if not args.dge_dir and not args.comparison_dir:
        parser.error("Provide at least one of --dge_dir or --comparison_dir.")
    if args.dge_names and not args.dge_dirs:
        parser.error("--dge_names requires --dge_dirs to be specified.")
    if args.dge_dirs and args.dge_names and len(args.dge_dirs) != len(args.dge_names):
        parser.error("--dge_dirs and --dge_names must have the same number of entries.")
    if args.max_genes_per_celltype < 0:
        parser.error("--max_genes_per_celltype must be >= 0.")
    if args.max_pathways_per_set < 0:
        parser.error("--max_pathways_per_set must be >= 0.")

    return args


# ---------------------------------------------------------------------------
# Generic filesystem, sanitization, and JSON serialization helpers
# ---------------------------------------------------------------------------

def safe_filename(name):
    """
    Convert an arbitrary label (cell type, annotation, or comparison name) into
    the filesystem-safe slug convention shared with `DGE_v3.py` and
    `DGE_compare.py`.

    Why:
        Cell-type names frequently contain spaces, slashes, or plus signs
        (e.g., `CD4+ T / Memory`). Matching the exact sanitization regex ensures
        DE, GSEA, cell-count, and inspection files align reliably across all
        three scripts.
    """
    value = str(name).strip()
    value = re.sub(r"[^\w.-]+", "_", value)
    value = re.sub(r"_+", "_", value)
    return value.strip("_.")


def clean_scalar(value, col_name=None):
    """
    Convert a pandas/NumPy scalar into a strict JSON-safe Python primitive
    (`None`, `bool`, `int`, `float`, or `str`), rounding floats sensibly to
    keep the embedded HTML payload compact without losing scientific precision.

    Why:
        Standard Python `json.dumps(..., allow_nan=False)` rejects `NaN` and
        `±Inf`, and browser `JSON.parse()` rejects non-standard `NaN` tokens.
        Preserving significant figures for p-values/FDRs while rounding effect
        sizes to 4 decimal places shrinks multi-cohort HTML reports by 40–60%
        without altering statistical conclusions.
    """
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        fval = float(value)
        if not math.isfinite(fval):
            return None
        if fval == 0.0:
            return 0.0
        if col_name in HIGH_PRECISION_COLS:
            # Keep 5 significant figures so values like 3.42e-18 remain exact
            return float(f"{fval:.5g}")
        return round(fval, STANDARD_DECIMALS)
    # Handle pandas NA / NaT / NaN objects
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        pass
    return str(value)


def dataframe_to_table(df, columns=None):
    """
    Serialize a pandas DataFrame into a compact columnar-header + row-array
    dictionary (`{"columns": [...], "rows": [[...], ...]}`) for JSON embedding.

    Why:
        Storing repeated column names once in `columns` rather than as dict
        keys on every row cuts the embedded JSON payload size by roughly 3x on
        20,000-gene DE tables and speeds up browser `JSON.parse()`.
    """
    if df is None or df.empty:
        cols = list(columns) if columns is not None else []
        return {"columns": cols, "rows": []}

    if columns is not None:
        cols = [c for c in columns if c in df.columns]
    else:
        cols = [str(c) for c in df.columns]

    sub = df[cols]
    rows = []
    # Iterate over raw tuple rows for speed and sanitize each cell per column
    for tup in sub.itertuples(index=False, name=None):
        rows.append([clean_scalar(val, col) for val, col in zip(tup, cols)])
    return {"columns": cols, "rows": rows}


def safe_json_for_script(obj):
    """
    Serialize a Python object to compact JSON that is safe to embed inside an
    HTML `<script type="application/json">` tag.

    Why:
        If any gene description, pathway term, or path contains `</script>` or
        HTML comment sequences (`<!--`), the HTML parser would prematurely close
        the `<script>` element. Escaping `<`, `>`, and `&` to Unicode escapes
        (`\u003c`, `\u003e`, `\u0026`) plus escaping line separators (`\u2028`,
        `\u2029`) guarantees valid, injection-safe inline JSON.
    """
    raw = json.dumps(obj, allow_nan=False, separators=(",", ":"))
    return (
        raw.replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def infer_annotation_from_dge_dir(dge_dir):
    """
    Auto-detect the cell-type annotation name inside a `DGE_v3.py` output
    directory by inspecting `*_run_manifest.json`, `*_DE_GSEA_summary.csv`,
    or subdirectories under `DE/`.

    Why:
        Letting users omit `--annotation` eliminates friction when running
        `DGE_comprehensive.py` interactively on a standard `DGE_v3.py` folder.
    """
    root = Path(dge_dir)

    # 1. Check run manifests first (stores the exact unsanitized annotation string)
    manifest_candidates = sorted(root.glob("*_run_manifest.json"))
    legacy_manifest = root / "run_manifest.json"
    if legacy_manifest.is_file():
        manifest_candidates.append(legacy_manifest)
    for mp in manifest_candidates:
        try:
            data = json.loads(mp.read_text(encoding="utf-8"))
            if isinstance(data, dict) and data.get("annotation"):
                return str(data["annotation"])
        except (OSError, json.JSONDecodeError):
            pass

    # 2. Check *_DE_GSEA_summary.csv filenames
    summaries = sorted(root.glob("*_DE_GSEA_summary.csv"))
    if len(summaries) == 1:
        return summaries[0].name[: -len("_DE_GSEA_summary.csv")]
    if len(summaries) > 1:
        found = [s.name[: -len("_DE_GSEA_summary.csv")] for s in summaries]
        raise ValueError(
            f"Multiple annotation summaries found in {root}: {found}. "
            "Please pass --annotation explicitly."
        )

    # 3. Fallback: inspect DE/ subdirectories
    de_root = root / "DE"
    if de_root.is_dir():
        subdirs = sorted([p.name for p in de_root.iterdir() if p.is_dir()])
        if len(subdirs) == 1:
            return subdirs[0]
        if len(subdirs) > 1:
            raise ValueError(
                f"Multiple DE annotation directories found in {de_root}: {subdirs}. "
                "Please pass --annotation explicitly."
            )

    raise FileNotFoundError(
        f"Could not infer --annotation from {root}. "
        "Ensure it is a valid DGE_v3.py output directory or pass --annotation."
    )


def read_json_safe(path):
    """Read a JSON file if it exists and is valid, otherwise return None."""
    p = Path(path)
    if not p.is_file():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def read_csv_safe(path, **kwargs):
    """Read a CSV file if it exists and is non-empty, otherwise return empty DataFrame."""
    p = Path(path)
    if not p.is_file():
        return pd.DataFrame()
    try:
        return pd.read_csv(p, **kwargs)
    except (OSError, pd.errors.EmptyDataError):
        return pd.DataFrame()


def sanitize_dict(obj):
    """
    Recursively sanitize nested dicts/lists (such as run manifests) so every
    value is strictly JSON-serializable without NaN/Inf or Path objects.
    """
    if isinstance(obj, dict):
        return {str(k): sanitize_dict(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_dict(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    return clean_scalar(obj)


# ---------------------------------------------------------------------------
# DGE_v3.py single-analysis ingestion helpers
# ---------------------------------------------------------------------------

def load_run_manifest(dge_dir, annotation):
    """
    Load `<annotation_safe>_run_manifest.json` (with fallback to legacy
    `run_manifest.json`) from a `DGE_v3.py` output directory.
    """
    root = Path(dge_dir)
    ann_safe = safe_filename(annotation)
    for candidate in (
        root / f"{ann_safe}_run_manifest.json",
        root / f"{annotation}_run_manifest.json",
        root / "run_manifest.json",
    ):
        data = read_json_safe(candidate)
        if isinstance(data, dict):
            return sanitize_dict(data)
    return {}


def load_summary_table(dge_dir, annotation, analysis_name=None):
    """
    Load `<annotation>_DE_GSEA_summary.csv` from a `DGE_v3.py` output directory,
    ensuring canonical `analysis`, `cell_type`, and `cell_type_safe` columns
    exist for downstream display and cross-tab linking.
    """
    root = Path(dge_dir)
    ann_safe = safe_filename(annotation)
    df = pd.DataFrame()
    for candidate in (
        root / f"{annotation}_DE_GSEA_summary.csv",
        root / f"{ann_safe}_DE_GSEA_summary.csv",
    ):
        df = read_csv_safe(candidate)
        if not df.empty:
            break
    if df.empty:
        return df

    if "analysis" not in df.columns:
        if "analysis_name" in df.columns and df["analysis_name"].notna().any():
            df.insert(0, "analysis", df["analysis_name"].astype(str))
        else:
            df.insert(0, "analysis", analysis_name or root.name)
    if "cell_type" in df.columns and "cell_type_safe" not in df.columns:
        df["cell_type_safe"] = df["cell_type"].map(safe_filename)
    return df


def load_global_de_fdr(dge_dir, annotation):
    """
    Load `DE/<annotation>/all_celltypes_global_fdr.csv` (produced by
    `DGE_v3.py`) and return a lookup dict `{(cell_safe, gene): FDR_global}`.

    Why:
        Merging `FDR_global` directly onto per-cell-type DE tables lets the
        interactive DE tab expose a live Global BH-FDR filter without storing
        a second copy of every gene.
    """
    root = Path(dge_dir)
    lookup = {}
    for ann_dir in (annotation, safe_filename(annotation)):
        path = root / "DE" / ann_dir / "all_celltypes_global_fdr.csv"
        df = read_csv_safe(path)
        if df.empty or "gene" not in df.columns or "FDR_global" not in df.columns:
            continue
        if "cell_type_safe" in df.columns:
            ct_col = df["cell_type_safe"].astype(str)
        elif "cell_type" in df.columns:
            ct_col = df["cell_type"].map(safe_filename)
        else:
            continue
        genes = df["gene"].astype(str)
        vals = pd.to_numeric(df["FDR_global"], errors="coerce")
        for ct, g, v in zip(ct_col, genes, vals):
            if pd.notna(v) and math.isfinite(float(v)):
                lookup[(ct, g)] = float(v)
        if lookup:
            break
    return lookup


def load_global_gsea_fdr(dge_dir, annotation):
    """
    Load `GSEA/<annotation>/all_pathways_global_fdr.csv` and return a lookup
    dict `{(cell_safe, gene_set, Term): FDR_global}`.
    """
    root = Path(dge_dir)
    lookup = {}
    for ann_dir in (annotation, safe_filename(annotation)):
        path = root / "GSEA" / ann_dir / "all_pathways_global_fdr.csv"
        df = read_csv_safe(path)
        if df.empty or not {"Term", "gene_set", "FDR_global"}.issubset(df.columns):
            continue
        if "cell_type_safe" in df.columns:
            ct_col = df["cell_type_safe"].astype(str)
        elif "cell_type" in df.columns:
            ct_col = df["cell_type"].map(safe_filename)
        else:
            continue
        gsets = df["gene_set"].astype(str)
        terms = df["Term"].astype(str)
        vals = pd.to_numeric(df["FDR_global"], errors="coerce")
        for ct, gs, term, v in zip(ct_col, gsets, terms, vals):
            if pd.notna(v) and math.isfinite(float(v)):
                lookup[(ct, gs, term)] = float(v)
        if lookup:
            break
    return lookup


def prioritize_and_cap_de(df, max_genes, analysis, cell_safe, truncation_notes):
    """
    Optionally cap a per-cell-type DE DataFrame to `max_genes` rows, retaining
    the strongest statistical signals first (ascending `pval`, then descending
    `|stat|`).

    Why:
        Users exploring 10+ cell types across 4 analyses may want a lighter
        HTML file. Prioritizing by `pval` and `|stat|` guarantees all
        significant and borderline genes remain visible while recording an
        explicit disclosure in `truncation_notes`.
    """
    if max_genes <= 0 or len(df) <= max_genes:
        return df

    work = df.copy()
    work["_sort_pval"] = pd.to_numeric(work.get("pval"), errors="coerce").fillna(1.0)
    work["_sort_abs_stat"] = (
        pd.to_numeric(work.get("stat"), errors="coerce").abs().fillna(0.0)
    )
    work = work.sort_values(
        by=["_sort_pval", "_sort_abs_stat"],
        ascending=[True, False],
    ).head(max_genes)
    truncation_notes.append(
        f"DE [{analysis} / {cell_safe}]: retained top {max_genes:,} of {len(df):,} genes "
        "(ranked by pval then |stat|)."
    )
    return work.drop(columns=["_sort_pval", "_sort_abs_stat"])


def prioritize_and_cap_gsea(df, max_pathways, analysis, cell_safe, gene_set, truncation_notes):
    """
    Optionally cap a per-(cell_type, gene_set) GSEA DataFrame to `max_pathways`
    rows, retaining the strongest pathways first (ascending `FDR q-val`, then
    descending `|NES|`).
    """
    if max_pathways <= 0 or len(df) <= max_pathways:
        return df

    work = df.copy()
    work["_sort_fdr"] = pd.to_numeric(work.get("FDR q-val"), errors="coerce").fillna(1.0)
    work["_sort_abs_nes"] = (
        pd.to_numeric(work.get("NES"), errors="coerce").abs().fillna(0.0)
    )
    work = work.sort_values(
        by=["_sort_fdr", "_sort_abs_nes"],
        ascending=[True, False],
    ).head(max_pathways)
    truncation_notes.append(
        f"GSEA [{analysis} / {cell_safe} / {gene_set}]: retained top "
        f"{max_pathways:,} of {len(df):,} pathways (ranked by FDR q-val then |NES|)."
    )
    return work.drop(columns=["_sort_fdr", "_sort_abs_nes"])


def load_de_tables_from_dge_dir(
    dge_dir,
    annotation,
    analysis_name,
    max_genes=0,
    truncation_notes=None,
):
    """
    Load all `DE/<annotation>/<cell_safe>_all_genes.csv` files from a single
    `DGE_v3.py` directory, enrich them with `FDR_global` when present, and
    return `{cell_safe: compact_table_dict}` along with feature flags.
    """
    root = Path(dge_dir)
    if truncation_notes is None:
        truncation_notes = []

    global_fdr = load_global_de_fdr(root, annotation)
    de_root = None
    for ann_dir in (annotation, safe_filename(annotation)):
        cand = root / "DE" / ann_dir
        if cand.is_dir():
            de_root = cand
            break

    tables = {}
    has_global = False
    has_shrunk = False

    if de_root is None:
        return tables, has_global, has_shrunk

    for path in sorted(de_root.glob("*_all_genes.csv")):
        cell_safe = path.name[: -len("_all_genes.csv")]
        df = read_csv_safe(path)
        if df.empty or "gene" not in df.columns:
            continue

        # Normalize numeric columns safely
        for col in ("baseMean", "log2FoldChange", "log2FoldChange_shrunk", "lfcSE", "stat", "pval", "FDR"):
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce")

        if "log2FoldChange_shrunk" in df.columns and df["log2FoldChange_shrunk"].notna().any():
            has_shrunk = True

        # Attach cross-cell-type global BH-FDR if available
        if global_fdr:
            mapped = [global_fdr.get((cell_safe, str(g)), np.nan) for g in df["gene"]]
            if any(pd.notna(v) for v in mapped):
                df["FDR_global"] = mapped
                has_global = True

        # Deterministic sort by FDR then pval so tables open with strongest hits first
        sort_cols = [c for c in ("FDR", "pval") if c in df.columns]
        if sort_cols:
            df = df.sort_values(sort_cols, na_position="last")

        df = prioritize_and_cap_de(df, max_genes, analysis_name, cell_safe, truncation_notes)
        tables[cell_safe] = dataframe_to_table(df, columns=DE_EMBED_COLUMNS)

    return tables, has_global, has_shrunk


def load_gsea_tables_from_dge_dir(
    dge_dir,
    annotation,
    analysis_name,
    max_pathways=0,
    truncation_notes=None,
):
    """
    Load all `GSEA/<annotation>/<cell_safe>/<gene_set>/all_pathways.csv` files
    from a `DGE_v3.py` directory, attach `FDR_global` when available, and return
    `{cell_safe: {gene_set: compact_table_dict}}`.
    """
    root = Path(dge_dir)
    if truncation_notes is None:
        truncation_notes = []

    global_fdr = load_global_gsea_fdr(root, annotation)
    gsea_root = None
    for ann_dir in (annotation, safe_filename(annotation)):
        cand = root / "GSEA" / ann_dir
        if cand.is_dir():
            gsea_root = cand
            break

    tables = {}
    has_global = False
    gene_sets = set()

    if gsea_root is None:
        return tables, sorted(gene_sets), has_global

    for path in sorted(gsea_root.glob("*/*/all_pathways.csv")):
        rel = path.relative_to(gsea_root)
        if len(rel.parts) != 3:
            continue
        cell_safe, gene_set, _ = rel.parts
        df = read_csv_safe(path)
        if df.empty or "Term" not in df.columns:
            continue

        for col in ("ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"):
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors="coerce")

        if global_fdr:
            mapped = [
                global_fdr.get((cell_safe, gene_set, str(t)), np.nan)
                for t in df["Term"]
            ]
            if any(pd.notna(v) for v in mapped):
                df["FDR_global"] = mapped
                has_global = True

        sort_cols = [c for c in ("FDR q-val", "NOM p-val") if c in df.columns]
        if sort_cols:
            df = df.sort_values(sort_cols, na_position="last")

        df = prioritize_and_cap_gsea(
            df, max_pathways, analysis_name, cell_safe, gene_set, truncation_notes
        )
        tables.setdefault(cell_safe, {})[gene_set] = dataframe_to_table(
            df, columns=GSEA_EMBED_COLUMNS
        )
        gene_sets.add(gene_set)

    return tables, sorted(gene_sets), has_global


def load_dispersion_from_cell_dir(cell_dir, max_genes=0):
    """
    Load structured per-gene dispersion/BCV data from `dispersion.csv` inside a
    cell-type inspection directory for interactive plotting in the HTML report.

    Why:
        Reading `dispersion.csv` (exported by `DGE_v3.py`) removes the need for
        static `dispersion.png` images while enabling gene-level hover metrics,
        outlier inspection, trend-curve hover, and click-through to the DE tab.
    """
    df = read_csv_safe(Path(cell_dir) / "dispersion.csv")
    if df.empty:
        return None

    # edgeR schema
    if "ave_log_cpm" in df.columns or "tagwise_dispersion" in df.columns:
        num_cols = (
            "ave_log_cpm",
            "tagwise_dispersion",
            "trended_dispersion",
            "common_dispersion",
            "ql_dispersion",
            "ql_df_prior",
        )
        work = df.copy()
        for col in num_cols:
            if col in work.columns:
                work[col] = pd.to_numeric(work[col], errors="coerce")

        common_bcv = None
        if "common_dispersion" in work.columns:
            valid_common = work["common_dispersion"].dropna()
            valid_common = valid_common[np.isfinite(valid_common) & (valid_common > 0)]
            if not valid_common.empty:
                common_bcv = clean_scalar(
                    math.sqrt(float(valid_common.iloc[0])),
                    col_name="common_dispersion",
                )

        if "ave_log_cpm" not in work.columns:
            return None
        has_tag = (
            work["tagwise_dispersion"].gt(0) & np.isfinite(work["tagwise_dispersion"])
            if "tagwise_dispersion" in work.columns
            else pd.Series(False, index=work.index)
        )
        has_trend = (
            work["trended_dispersion"].gt(0) & np.isfinite(work["trended_dispersion"])
            if "trended_dispersion" in work.columns
            else pd.Series(False, index=work.index)
        )
        work = work[np.isfinite(work["ave_log_cpm"]) & (has_tag | has_trend)].copy()
        if work.empty:
            return None

        work = work.sort_values("ave_log_cpm", ascending=True).reset_index(drop=True)
        if max_genes > 0 and len(work) > max_genes:
            out_mask = pd.Series(False, index=work.index)
            if "is_outlier" in work.columns:
                out_mask |= work["is_outlier"].fillna(False).astype(bool)
            if "ql_outlier" in work.columns:
                out_mask |= work["ql_outlier"].fillna(False).astype(bool)
            keep_idx = set(work.index[out_mask].tolist())
            remaining = max(0, max_genes - len(keep_idx))
            if remaining > 0:
                candidates = work.index[~out_mask].to_numpy()
                if len(candidates) <= remaining:
                    keep_idx.update(candidates.tolist())
                else:
                    sample_pos = np.linspace(0, len(candidates) - 1, num=remaining, dtype=int)
                    keep_idx.update(candidates[sample_pos].tolist())
            work = work.loc[sorted(keep_idx)].reset_index(drop=True)

        cols = [
            c
            for c in (
                "gene",
                "ave_log_cpm",
                "tagwise_dispersion",
                "trended_dispersion",
                "ql_dispersion",
                "ql_df_prior",
                "is_outlier",
                "ql_outlier",
            )
            if c in work.columns
        ]
        tbl = dataframe_to_table(work, columns=cols)
        return {"method": "edger", "common_bcv": common_bcv, **tbl}

    # PyDESeq2 schema
    if "mean_count" in df.columns or "final_dispersion" in df.columns:
        num_cols = (
            "mean_count",
            "genewise_dispersion",
            "fitted_dispersion",
            "final_dispersion",
        )
        work = df.copy()
        for col in num_cols:
            if col in work.columns:
                work[col] = pd.to_numeric(work[col], errors="coerce")

        if "mean_count" not in work.columns:
            return None
        valid_mean = np.isfinite(work["mean_count"]) & work["mean_count"].gt(0)
        any_disp = pd.Series(False, index=work.index)
        for dcol in ("genewise_dispersion", "fitted_dispersion", "final_dispersion"):
            if dcol in work.columns:
                any_disp |= np.isfinite(work[dcol]) & work[dcol].gt(0)
        work = work[valid_mean & any_disp].copy()
        if work.empty:
            return None

        work = work.sort_values("mean_count", ascending=True).reset_index(drop=True)
        if max_genes > 0 and len(work) > max_genes:
            out_mask = (
                work["is_outlier"].fillna(False).astype(bool)
                if "is_outlier" in work.columns
                else pd.Series(False, index=work.index)
            )
            keep_idx = set(work.index[out_mask].tolist())
            remaining = max(0, max_genes - len(keep_idx))
            if remaining > 0:
                candidates = work.index[~out_mask].to_numpy()
                if len(candidates) <= remaining:
                    keep_idx.update(candidates.tolist())
                else:
                    sample_pos = np.linspace(0, len(candidates) - 1, num=remaining, dtype=int)
                    keep_idx.update(candidates[sample_pos].tolist())
            work = work.loc[sorted(keep_idx)].reset_index(drop=True)

        cols = [
            c
            for c in (
                "gene",
                "mean_count",
                "genewise_dispersion",
                "fitted_dispersion",
                "final_dispersion",
                "is_outlier",
                "map_converged",
            )
            if c in work.columns
        ]
        tbl = dataframe_to_table(work, columns=cols)
        return {"method": "pydeseq2", **tbl}

    return None


def load_cooks_from_cell_dir(cell_dir):
    """
    Load per-sample Cook's distance boxplot summary statistics from
    `cooks_by_sample.csv` inside a cell-type inspection directory.

    Why:
        Embedding the pre-aggregated quantiles, Tukey whiskers, and top
        influential genes keeps the HTML file compact while supporting full
        interactive log-scale boxplots and hover inspection without PNGs.
    """
    df = read_csv_safe(Path(cell_dir) / "cooks_by_sample.csv")
    if df.empty:
        return None

    has_valid = False
    if "n_valid" in df.columns:
        n_valid = pd.to_numeric(df["n_valid"], errors="coerce").fillna(0)
        has_valid = bool((n_valid > 0).any())
    if not has_valid:
        for col in ("median", "q99", "max"):
            if col in df.columns:
                vals = pd.to_numeric(df[col], errors="coerce")
                if bool((np.isfinite(vals) & vals.gt(0)).any()):
                    has_valid = True
                    break
    if not has_valid:
        return None

    return dataframe_to_table(df)


def load_inspection_from_dge_dir(
    dge_dir,
    annotation,
    summary_df=None,
    manifest=None,
    max_genes=0,
):
    """
    Load per-cell-type model diagnostics from `inspection/<annotation>/<cell_safe>/`
    including `pca.csv`, `sample_correlation.csv`, `sample_qc.csv`,
    `diagnostics.txt`, `dispersion.csv`, and `cooks_by_sample.csv`.

    Why:
        Parsing all diagnostic tables into structured JSON lets the Diagnostics
        tab render every plot interactively (PCA, correlation heatmap, library
        size bars, dispersion/BCV fit, and Cook's distance boxplots) with hover
        details and crisp PNG/SVG exports instead of static embedded PNGs.
    """
    root = Path(dge_dir)
    insp_root = None
    for ann_dir in (annotation, safe_filename(annotation)):
        cand = root / "inspection" / ann_dir
        if cand.is_dir():
            insp_root = cand
            break

    if insp_root is None:
        return {}

    # Build quick lookup from summary_df for PC1/PC2 explained variance & contrast variable
    summary_lookup = {}
    if summary_df is not None and not summary_df.empty:
        ct_safe_col = (
            summary_df["cell_type_safe"]
            if "cell_type_safe" in summary_df.columns
            else summary_df["cell_type"].map(safe_filename)
            if "cell_type" in summary_df.columns
            else None
        )
        if ct_safe_col is not None:
            for idx, ct_safe in enumerate(ct_safe_col):
                summary_lookup[str(ct_safe)] = summary_df.iloc[idx]

    default_contrast_var = (
        manifest.get("contrast_variable") if isinstance(manifest, dict) else None
    )

    result = {}
    for cell_dir in sorted(p for p in insp_root.iterdir() if p.is_dir()):
        cell_safe = cell_dir.name
        entry = {}

        # 1. Pseudobulk PCA coordinates + sample metadata
        pca_df = read_csv_safe(cell_dir / "pca.csv")
        if not pca_df.empty:
            # First unnamed column in pca.csv is the pseudobulk sample index
            first_col = pca_df.columns[0]
            if str(first_col).startswith("Unnamed:") or first_col == "":
                pca_df = pca_df.rename(columns={first_col: "sample"})
            elif "sample" not in pca_df.columns:
                pca_df.insert(0, "sample", pca_df.index.astype(str))

            srow = summary_lookup.get(cell_safe)
            pc1_var = (
                clean_scalar(srow.get("PC1_variance_pct"))
                if srow is not None and "PC1_variance_pct" in srow
                else None
            )
            pc2_var = (
                clean_scalar(srow.get("PC2_variance_pct"))
                if srow is not None and "PC2_variance_pct" in srow
                else None
            )
            contrast_var = (
                clean_scalar(srow.get("contrast_variable"))
                if srow is not None and "contrast_variable" in srow
                else default_contrast_var
            )
            pca_table = dataframe_to_table(pca_df)
            pca_table["pc1_var"] = pc1_var
            pca_table["pc2_var"] = pc2_var
            pca_table["contrast_variable"] = contrast_var
            entry["pca"] = pca_table

        # 2. Pairwise sample-sample Pearson correlation matrix
        corr_df = read_csv_safe(cell_dir / "sample_correlation.csv", index_col=0)
        if not corr_df.empty:
            samples = [str(s) for s in corr_df.index]
            matrix = [
                [clean_scalar(v) for v in row]
                for row in corr_df.to_numpy(dtype=float)
            ]
            entry["corr"] = {"samples": samples, "matrix": matrix}

        # 3. Sample-level QC table (library_size, size_factor, n_cells, Cook's quantiles)
        sqc_df = read_csv_safe(cell_dir / "sample_qc.csv")
        if not sqc_df.empty:
            first_col = sqc_df.columns[0]
            if str(first_col).startswith("Unnamed:") or first_col == "":
                sqc_df = sqc_df.rename(columns={first_col: "sample"})
            entry["sample_qc"] = dataframe_to_table(sqc_df)

        # 4. Human-readable diagnostics.txt
        diag_path = cell_dir / "diagnostics.txt"
        if diag_path.is_file():
            try:
                entry["diagnostics"] = diag_path.read_text(encoding="utf-8")
            except OSError:
                pass

        # 5. Structured dispersion/BCV and Cook's distance tables for interactive plots
        disp_data = load_dispersion_from_cell_dir(cell_dir, max_genes=max_genes)
        if disp_data is not None:
            entry["dispersion"] = disp_data

        cooks_data = load_cooks_from_cell_dir(cell_dir)
        if cooks_data is not None:
            entry["cooks"] = cooks_data

        if entry:
            result[cell_safe] = entry

    return result


# ---------------------------------------------------------------------------
# DGE_compare.py multi-analysis ingestion helpers
# ---------------------------------------------------------------------------

def resolve_source_analysis_dirs(comp_manifest, dge_dirs_arg=None, dge_names_arg=None, extra_dge_dir=None):
    """
    Build a mapping `{analysis_name: Path}` of reachable source `DGE_v3.py`
    directories for a `DGE_compare.py` report so diagnostics, manifests,
    shrunken LFCs, and global BH-FDR tables can be attached automatically.

    Why:
        Users often copy a `comparison_dir` onto a laptop where the original
        HPC paths inside `comparison_manifest.json` no longer exist. Checking
        manifest paths first and allowing `--dge_dirs` / `--dge_names` overrides
        ensures graceful degradation rather than crashing on missing paths.
    """
    resolved = {}
    analyses = comp_manifest.get("analysis_names") or []
    manifest_dirs = comp_manifest.get("analysis_dirs") or []

    # 1. Start with paths recorded in comparison_manifest.json if they still exist
    for name, raw_dir in zip(analyses, manifest_dirs):
        p = Path(str(raw_dir))
        if p.is_dir():
            resolved[str(name)] = p

    # 2. Apply explicit --dge_dirs overrides
    if dge_dirs_arg:
        if dge_names_arg:
            for name, raw_dir in zip(dge_names_arg, dge_dirs_arg):
                p = Path(raw_dir)
                if p.is_dir():
                    resolved[str(name)] = p
        else:
            for raw_dir in dge_dirs_arg:
                p = Path(raw_dir)
                if not p.is_dir():
                    continue
                if p.name in analyses:
                    resolved[p.name] = p

    # 3. Optional single --dge_dir hint passed alongside --comparison_dir
    if extra_dge_dir:
        p = Path(extra_dge_dir)
        if p.is_dir():
            if p.name in analyses:
                resolved[p.name] = p
            elif len(analyses) == 1:
                resolved[analyses[0]] = p

    return resolved


def load_comparison_de_tables(
    comp_dir,
    analyses,
    source_dirs,
    annotation,
    max_genes=0,
    truncation_notes=None,
):
    """
    Load per-(analysis, cell_type) DE tables from a `DGE_compare.py` directory
    (`DE/all_DE_long.csv`, with fallback to `DE/by_cell_type/*.csv`), and
    enrich with `log2FoldChange_shrunk` and `FDR_global` whenever source
    `DGE_v3.py` directories are accessible.
    """
    root = Path(comp_dir)
    if truncation_notes is None:
        truncation_notes = []

    de_by_analysis = {a: {} for a in analyses}
    has_global = False
    has_shrunk = False

    # Preload optional global FDR and shrunk LFC lookups from reachable source dirs
    global_lookups = {}
    shrunk_lookups = {}
    for analysis, src_dir in source_dirs.items():
        g_map = load_global_de_fdr(src_dir, annotation)
        if g_map:
            global_lookups[analysis] = g_map
        # Check for log2FoldChange_shrunk in source DE CSVs
        for ann_dir in (annotation, safe_filename(annotation)):
            src_de = src_dir / "DE" / ann_dir
            if not src_de.is_dir():
                continue
            for p in sorted(src_de.glob("*_all_genes.csv")):
                c_safe = p.name[: -len("_all_genes.csv")]
                # Read only header first to avoid loading large CSVs unnecessarily
                try:
                    header_cols = pd.read_csv(p, nrows=0).columns.tolist()
                except (OSError, pd.errors.EmptyDataError):
                    continue
                if "log2FoldChange_shrunk" in header_cols and "gene" in header_cols:
                    mini = read_csv_safe(p, usecols=["gene", "log2FoldChange_shrunk"])
                    if not mini.empty:
                        vals = pd.to_numeric(mini["log2FoldChange_shrunk"], errors="coerce")
                        s_map = {
                            str(g): float(v)
                            for g, v in zip(mini["gene"], vals)
                            if pd.notna(v) and math.isfinite(float(v))
                        }
                        if s_map:
                            shrunk_lookups.setdefault(analysis, {})[c_safe] = s_map
            break

    # Load all_DE_long.csv if available
    long_df = read_csv_safe(root / "DE" / "all_DE_long.csv")
    if not long_df.empty and {"analysis", "cell_type", "gene"}.issubset(long_df.columns):
        for col in ("baseMean", "log2FoldChange", "log2FoldChange_shrunk", "lfcSE", "stat", "pval", "FDR"):
            if col in long_df.columns:
                long_df[col] = pd.to_numeric(long_df[col], errors="coerce")

        for (analysis, cell_raw), sub in long_df.groupby(["analysis", "cell_type"], sort=True):
            analysis_str = str(analysis)
            cell_safe = safe_filename(cell_raw)
            sub = sub.copy()

            # Enrich with shrunken LFC from source dir if not already present
            if "log2FoldChange_shrunk" not in sub.columns:
                s_map = shrunk_lookups.get(analysis_str, {}).get(cell_safe)
                if s_map:
                    sub["log2FoldChange_shrunk"] = [
                        s_map.get(str(g), np.nan) for g in sub["gene"]
                    ]
            if (
                "log2FoldChange_shrunk" in sub.columns
                and sub["log2FoldChange_shrunk"].notna().any()
            ):
                has_shrunk = True

            # Enrich with global BH-FDR from source dir if available
            g_map = global_lookups.get(analysis_str)
            if g_map:
                mapped = [g_map.get((cell_safe, str(g)), np.nan) for g in sub["gene"]]
                if any(pd.notna(v) for v in mapped):
                    sub["FDR_global"] = mapped
                    has_global = True

            sort_cols = [c for c in ("FDR", "pval") if c in sub.columns]
            if sort_cols:
                sub = sub.sort_values(sort_cols, na_position="last")

            sub = prioritize_and_cap_de(
                sub, max_genes, analysis_str, cell_safe, truncation_notes
            )
            de_by_analysis.setdefault(analysis_str, {})[cell_safe] = dataframe_to_table(
                sub, columns=DE_EMBED_COLUMNS
            )

    return de_by_analysis, has_global, has_shrunk


def load_comparison_gsea_tables(
    comp_dir,
    analyses,
    source_dirs,
    annotation,
    max_pathways=0,
    truncation_notes=None,
):
    """
    Load per-(analysis, cell_type, gene_set) GSEA tables from a
    `DGE_compare.py` directory (`GSEA/all_GSEA_long.csv`), enriching with
    `FDR_global` when reachable source `DGE_v3.py` directories exist.
    """
    root = Path(comp_dir)
    if truncation_notes is None:
        truncation_notes = []

    gsea_by_analysis = {a: {} for a in analyses}
    gene_sets = set()
    has_global = False

    global_lookups = {}
    for analysis, src_dir in source_dirs.items():
        g_map = load_global_gsea_fdr(src_dir, annotation)
        if g_map:
            global_lookups[analysis] = g_map

    long_df = read_csv_safe(root / "GSEA" / "all_GSEA_long.csv")
    if not long_df.empty and {"analysis", "cell_type", "gene_set", "Term"}.issubset(long_df.columns):
        for col in ("ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"):
            if col in long_df.columns:
                long_df[col] = pd.to_numeric(long_df[col], errors="coerce")

        for (analysis, cell_raw, gene_set), sub in long_df.groupby(
            ["analysis", "cell_type", "gene_set"], sort=True
        ):
            analysis_str = str(analysis)
            cell_safe = safe_filename(cell_raw)
            gs_str = str(gene_set)
            sub = sub.copy()

            g_map = global_lookups.get(analysis_str)
            if g_map:
                mapped = [
                    g_map.get((cell_safe, gs_str, str(t)), np.nan)
                    for t in sub["Term"]
                ]
                if any(pd.notna(v) for v in mapped):
                    sub["FDR_global"] = mapped
                    has_global = True

            sort_cols = [c for c in ("FDR q-val", "NOM p-val") if c in sub.columns]
            if sort_cols:
                sub = sub.sort_values(sort_cols, na_position="last")

            sub = prioritize_and_cap_gsea(
                sub, max_pathways, analysis_str, cell_safe, gs_str, truncation_notes
            )
            gsea_by_analysis.setdefault(analysis_str, {}).setdefault(cell_safe, {})[
                gs_str
            ] = dataframe_to_table(sub, columns=GSEA_EMBED_COLUMNS)
            gene_sets.add(gs_str)

    return gsea_by_analysis, sorted(gene_sets), has_global


# ---------------------------------------------------------------------------
# Post-filtering cell-count matrix (<input_stem>_<annotation_safe>_counts.csv)
# ---------------------------------------------------------------------------

def find_cell_counts_file(dge_dir, annotation, manifest=None):
    """
    Auto-discover `<input_stem>_<annotation_safe>_counts.csv` inside a
    `DGE_v3.py` output directory without requiring the user to provide its path.

    Why:
        `DGE_v3.py` prefixes the post-filtering cell-type x sample count CSV
        with `Path(args.input_file).stem`. Checking `manifest["input_file"]`
        first and falling back to top-level `*_<annotation_safe>_counts.csv`
        globbing finds the right file deterministically while ignoring
        gene-level pseudobulk matrices under `pseudobulk/<annotation>/`.
    """
    root = Path(dge_dir)
    ann_safe = safe_filename(annotation)
    if manifest is None:
        manifest = load_run_manifest(root, annotation)

    input_file = manifest.get("input_file") if isinstance(manifest, dict) else None
    if input_file:
        stem = Path(str(input_file)).stem
        for suffix_ann in (ann_safe, annotation):
            exact = root / f"{stem}_{suffix_ann}_counts.csv"
            if exact.is_file():
                return exact

    seen = set()
    matches = []
    for pattern in (f"*_{ann_safe}_counts.csv", f"*_{annotation}_counts.csv"):
        for p in sorted(root.glob(pattern)):
            if p.is_file() and p not in seen:
                seen.add(p)
                matches.append(p)

    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        matches.sort(key=lambda p: p.stat().st_mtime, reverse=True)
        return matches[0]
    return None


def find_sample_design_file(dge_dir, annotation):
    """
    Locate `<annotation_safe>_sample_design.csv` (or legacy `sample_design.csv`)
    inside a `DGE_v3.py` output directory.
    """
    root = Path(dge_dir)
    ann_safe = safe_filename(annotation)
    for candidate in (
        root / f"{ann_safe}_sample_design.csv",
        root / f"{annotation}_sample_design.csv",
        root / "sample_design.csv",
    ):
        if candidate.is_file():
            return candidate
    return None


def _coerce_optional_bool(value):
    """Parse a JSON/CSV boolean-like value into True, False, or None."""
    if value is None:
        return None
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, str):
        low = value.strip().lower()
        if low in ("true", "1", "yes"):
            return True
        if low in ("false", "0", "no"):
            return False
    return None


def _read_sample_design_df(design_path):
    """
    Load a sample design CSV and normalize an unnamed index column to `sample`.
    """
    if design_path is None or not Path(design_path).is_file():
        return pd.DataFrame()
    df = read_csv_safe(design_path)
    if not df.empty and "sample" not in df.columns:
        first_col = df.columns[0]
        if str(first_col).startswith("Unnamed:") or first_col == "":
            df = df.rename(columns={first_col: "sample"})
    return df


def summarize_donor_replicate_collapse(design_df, manifest=None, summary_df=None):
    """
    Summarize per-stratum (`donor`, `contrast_level`) sample counts before and
    after applying `DGE_v3.py`'s `--collapse_donor_replicates` option, together
    with an automated interpretation of whether the resulting counts are likely
    to be problematic for fixed-effect pseudobulk GLMs.

    Why:
        The DE and GSEA results in the report depend directly on whether
        within-donor replicate samples were collapsed into one pseudobulk
        profile per `(donor, contrast_level)` stratum. Computing both before
        and after counts regardless of which flag was selected makes
        pseudoreplication risk and post-collapse power loss immediately visible.
    """
    manifest = manifest if isinstance(manifest, dict) else {}

    # Option status from manifest (True / False / None if unavailable)
    collapse_applied = _coerce_optional_bool(manifest.get("collapse_donor_replicates"))
    drop_singletons = _coerce_optional_bool(manifest.get("drop_singleton_unpaired_donors"))
    require_informative = _coerce_optional_bool(manifest.get("require_informative_donors"))

    formula = str(manifest.get("formula") or "").strip()
    contrast_var = str(manifest.get("contrast_variable") or "").strip()
    contrast_test = str(manifest.get("contrast_test") or "").strip()
    contrast_ref = str(manifest.get("contrast_reference") or "").strip()

    min_samples_per_group = 2
    min_informative_donors = 3
    if manifest.get("min_samples_per_group") is not None:
        try:
            min_samples_per_group = int(manifest["min_samples_per_group"])
        except (TypeError, ValueError):
            pass
    if manifest.get("min_informative_donors") is not None:
        try:
            min_informative_donors = int(manifest["min_informative_donors"])
        except (TypeError, ValueError):
            pass

    # Fallback metadata lookup from summary table if manifest is absent
    ct_total = 0
    ct_replicated = 0
    ct_collapsed = 0
    ct_pseudorep_warn = 0
    if summary_df is not None and not summary_df.empty:
        ct_total = int(len(summary_df))
        row0 = summary_df.iloc[0]
        if not formula and "formula" in summary_df.columns and pd.notna(row0.get("formula")):
            formula = str(row0["formula"])
        if not contrast_var and "contrast_variable" in summary_df.columns and pd.notna(row0.get("contrast_variable")):
            contrast_var = str(row0["contrast_variable"])
        if not contrast_test and "contrast_test" in summary_df.columns and pd.notna(row0.get("contrast_test")):
            contrast_test = str(row0["contrast_test"])
        if not contrast_ref and "contrast_reference" in summary_df.columns and pd.notna(row0.get("contrast_reference")):
            contrast_ref = str(row0["contrast_reference"])
        if "has_replicated_donors" in summary_df.columns:
            ct_replicated = int(
                sum(_coerce_optional_bool(v) is True for v in summary_df["has_replicated_donors"])
            )
        if "donor_replicates_collapsed" in summary_df.columns:
            ct_collapsed = int(
                sum(_coerce_optional_bool(v) is True for v in summary_df["donor_replicates_collapsed"])
            )
        if "design_warning" in summary_df.columns:
            ct_pseudorep_warn = int(
                summary_df["design_warning"]
                .fillna("")
                .astype(str)
                .str.contains("REPLICATED_DONORS_PSEUDOREPLICATION", regex=False)
                .sum()
            )
        if collapse_applied is None and ct_collapsed > 0:
            collapse_applied = True

    donor_in_formula = bool(re.search(r"\bdonor\b", formula)) if formula else False

    result = {
        "collapse_applied": collapse_applied,
        "drop_singleton_unpaired_donors": drop_singletons,
        "require_informative_donors": require_informative,
        "donor_in_formula": donor_in_formula,
        "formula": formula or None,
        "contrast_variable": contrast_var or None,
        "contrast_test": contrast_test or None,
        "contrast_reference": contrast_ref or None,
        "min_samples_per_group": min_samples_per_group,
        "min_informative_donors": min_informative_donors,
        "has_design": bool(design_df is not None and not design_df.empty),
        "has_donor_column": False,
        "has_contrast_column": False,
        "n_strata": 0,
        "n_donors": 0,
        "n_informative_donors": 0,
        "n_singleton_unpaired_donors": 0,
        "n_replicated_strata": 0,
        "n_samples_before": 0,
        "n_samples_after": 0,
        "n_samples_effective": 0,
        "max_replicates_per_stratum": 0,
        "min_replicates_per_stratum": 0,
        "level_counts": {},
        "strata": [],
        "celltype_stats": {
            "n_total": ct_total,
            "n_replicated": ct_replicated,
            "n_collapsed": ct_collapsed,
            "n_pseudorep_warning": ct_pseudorep_warn,
        },
        "assessment": {
            "status": "UNKNOWN",
            "headline": "",
            "comments": [],
        },
    }

    option_text = (
        "APPLIED (--collapse_donor_replicates)"
        if collapse_applied is True
        else (
            "NOT APPLIED (--collapse_donor_replicates)"
            if collapse_applied is False
            else "status unknown (run manifest missing)"
        )
    )

    if design_df is None or design_df.empty:
        result["assessment"] = {
            "status": "CHECK" if ct_pseudorep_warn > 0 else "UNKNOWN",
            "headline": f"Sample design table unavailable; option {option_text}.",
            "comments": [
                "No sample_design.csv was found for this analysis, so per-stratum sample counts before and after --collapse_donor_replicates could not be computed.",
                (
                    f"Summary table flags {ct_pseudorep_warn} cell type(s) with REPLICATED_DONORS_PSEUDOREPLICATION."
                    if ct_pseudorep_warn > 0
                    else "Re-run with sample_design.csv present alongside the DGE outputs to inspect per-stratum replicate counts."
                ),
            ],
        }
        return result

    work = design_df.copy()
    if "sample" in work.columns:
        work["sample"] = work["sample"].astype(str)
        work = work.drop_duplicates(subset=["sample"]).copy()

    has_donor = "donor" in work.columns
    has_contrast = bool(contrast_var) and contrast_var in work.columns
    result["has_donor_column"] = has_donor
    result["has_contrast_column"] = has_contrast

    if not has_donor or not has_contrast:
        missing = []
        if not has_donor:
            missing.append("'donor'")
        if not has_contrast:
            missing.append(f"'{contrast_var or 'contrast_variable'}'")
        result["n_samples_before"] = int(len(work))
        result["n_samples_after"] = int(len(work))
        result["n_samples_effective"] = int(len(work))
        result["assessment"] = {
            "status": "OK" if not has_donor and not donor_in_formula else "UNKNOWN",
            "headline": f"Per-stratum donor collapse not applicable (missing {', '.join(missing)}); option {option_text}.",
            "comments": [
                f"sample_design.csv does not contain {', '.join(missing)}, so (donor, contrast_level) strata could not be tabulated.",
                (
                    "Because no 'donor' column is used in this design, --collapse_donor_replicates has no effect on the sample counts."
                    if not has_donor and not donor_in_formula
                    else "Ensure both 'donor' and the contrast variable are recorded in sample_design.csv to evaluate within-donor replication."
                ),
            ],
        }
        return result

    work["_donor"] = work["donor"].fillna("NA").astype(str)
    work["_level"] = work[contrast_var].fillna("NA").astype(str)
    if "sample" not in work.columns:
        work["sample"] = [f"sample_{i + 1}" for i in range(len(work))]

    strata = []
    level_counts = {}
    donor_levels = {}
    donor_totals = {}

    for (donor_id, level_id), grp in work.groupby(["_donor", "_level"], sort=True, observed=True):
        sample_ids = sorted(grp["sample"].astype(str).tolist())
        n_before = len(sample_ids)
        n_after = 1
        n_effective = n_after if collapse_applied is True else n_before
        strata.append(
            {
                "donor": donor_id,
                "contrast_level": level_id,
                "n_before": n_before,
                "n_after": n_after,
                "n_effective": n_effective,
                "delta": n_after - n_before,
                "has_replicates": n_before > 1,
                "samples": ", ".join(sample_ids),
            }
        )
        lc = level_counts.setdefault(
            level_id,
            {"before": 0, "after": 0, "effective": 0, "n_replicated_strata": 0},
        )
        lc["before"] += n_before
        lc["after"] += n_after
        lc["effective"] += n_effective
        if n_before > 1:
            lc["n_replicated_strata"] += 1

        donor_levels.setdefault(donor_id, set()).add(level_id)
        donor_totals[donor_id] = donor_totals.get(donor_id, 0) + n_before

    n_strata = len(strata)
    n_donors = len(donor_totals)
    expected_levels = {contrast_test, contrast_ref} - {""}
    if len(expected_levels) == 2:
        n_informative = sum(1 for lvls in donor_levels.values() if expected_levels.issubset(lvls))
    else:
        n_informative = sum(1 for lvls in donor_levels.values() if len(lvls) >= 2)
    n_singletons = sum(1 for total in donor_totals.values() if total == 1)
    n_before_total = sum(s["n_before"] for s in strata)
    n_after_total = sum(s["n_after"] for s in strata)
    n_effective_total = n_after_total if collapse_applied is True else n_before_total
    rep_counts = [s["n_before"] for s in strata]
    n_replicated = sum(1 for c in rep_counts if c > 1)
    max_rep = max(rep_counts) if rep_counts else 0
    min_rep = min(rep_counts) if rep_counts else 0

    result.update(
        {
            "n_strata": n_strata,
            "n_donors": n_donors,
            "n_informative_donors": n_informative,
            "n_singleton_unpaired_donors": n_singletons,
            "n_replicated_strata": n_replicated,
            "n_samples_before": n_before_total,
            "n_samples_after": n_after_total,
            "n_samples_effective": n_effective_total,
            "max_replicates_per_stratum": max_rep,
            "min_replicates_per_stratum": min_rep,
            "level_counts": level_counts,
            "strata": strata,
        }
    )

    # Diagnostic commentary inferring whether the resulting counts are likely problematic
    comments = []
    status = "OK"
    n_extra_reps = n_before_total - n_after_total
    low_group_levels = [
        f"{lvl} ({cnt['effective']})"
        for lvl, cnt in sorted(level_counts.items())
        if cnt["effective"] < min_samples_per_group
    ]

    if n_replicated == 0:
        headline = (
            f"No within-donor replicates detected (1 sample in every stratum). "
            f"--collapse_donor_replicates is a no-op ({n_before_total} → {n_after_total} samples)."
        )
        comments.append(
            "Every (donor, contrast_level) stratum already contains exactly 1 sample, so the counts before and after collapsing are identical."
        )
        comments.append(
            "Within-donor pseudoreplication is NOT a concern for these counts, regardless of whether --collapse_donor_replicates was enabled."
        )
    elif collapse_applied is False:
        status = "REVIEW"
        headline = (
            f"Likely problematic: {n_replicated} of {n_strata} strata have within-donor replicates "
            f"(+{n_extra_reps} extra sample(s), max {max_rep}/stratum) and --collapse_donor_replicates was NOT applied."
        )
        comments.append(
            f"Because --collapse_donor_replicates was NOT applied, the report treats {n_before_total} samples as independent instead of {n_after_total} donor × {contrast_var} strata."
        )
        comments.append(
            "Fixed-effect GLMs (PyDESeq2 / edgeR) do not account for within-donor correlation, which can underestimate variance and inflate Type I error (false positives)."
        )
        if max_rep - min_rep >= 2:
            comments.append(
                f"Replicate depth is unbalanced across strata (range {min_rep}–{max_rep} samples/stratum), which gives heavily replicated donors disproportionate weight in the model fit."
            )
        if ct_pseudorep_warn > 0:
            comments.append(
                f"In the summary table, {ct_pseudorep_warn} of {ct_total} cell type(s) were explicitly flagged with REPLICATED_DONORS_PSEUDOREPLICATION."
            )
        comments.append(
            "Recommendation: consider re-running scripts/DGE_v3.py with --collapse_donor_replicates (or using a mixed-effects model) to eliminate within-donor pseudoreplication."
        )
    elif collapse_applied is True:
        status = "OK"
        headline = (
            f"Replicates collapsed ({n_before_total} → {n_after_total} samples across {n_replicated} replicated strata). "
            "Within-donor pseudoreplication is eliminated."
        )
        comments.append(
            f"Summing replicate samples within each (donor, {contrast_var}) stratum reduced the count from {n_before_total} samples to {n_after_total} independent donor-level strata (removing {n_extra_reps} replicate row(s))."
        )
        comments.append(
            "For pseudoreplication control, the resulting counts are NOT problematic: each donor contributes at most one pseudobulk profile per contrast level."
        )
        if max_rep - min_rep >= 2:
            status = "CHECK"
            comments.append(
                f"Note: replicate counts before collapsing were uneven (range {min_rep}–{max_rep} samples/stratum). "
                "Collapsing produces larger library sizes and lower sampling variance for donors with more pooled replicates; check size factors and dispersion diagnostics."
            )
        if n_after_total <= 6:
            status = "CHECK"
            comments.append(
                f"Note: only {n_after_total} total strata remain after collapsing, which limits residual degrees of freedom and statistical power for detecting subtle DE effects."
            )
    else:
        status = "CHECK"
        headline = (
            f"{n_replicated} of {n_strata} strata contain within-donor replicates "
            f"({n_before_total} before vs {n_after_total} after collapse), but run manifest status is unavailable."
        )
        comments.append(
            "Verify whether --collapse_donor_replicates was enabled when DGE_v3.py ran: if it was not applied, the resulting counts risk within-donor pseudoreplication."
        )

    # Secondary sample-size / pairing checks on effective counts
    if low_group_levels:
        status = "REVIEW"
        comments.append(
            f"Effective sample count is below --min_samples_per_group ({min_samples_per_group}) in level(s): {', '.join(low_group_levels)}. "
            "DE testing will be skipped or severely underpowered for these groups."
        )
    if (require_informative is True or donor_in_formula) and n_informative < min_informative_donors:
        if status == "OK":
            status = "CHECK"
        comments.append(
            f"Only {n_informative} informative donor(s) appear in both contrast levels (threshold: {min_informative_donors}); "
            "donor-blocked models may have low power or skip cell types."
        )
    if n_singletons > 0 and donor_in_formula:
        if drop_singletons is True:
            comments.append(
                f"{n_singletons} singleton unpaired donor(s) (1 total sample) are present in sample_design.csv; "
                "with --drop_singleton_unpaired_donors enabled, DGE_v3.py drops them before fitting (leverage = 1, 0 residual df)."
            )
        elif drop_singletons is False:
            if status == "OK":
                status = "CHECK"
            comments.append(
                f"{n_singletons} singleton unpaired donor(s) (1 total sample) are present with --no-drop_singleton_unpaired_donors; "
                "under a donor-blocked formula they have leverage = 1 and contribute 0 residual df."
            )

    result["assessment"] = {
        "status": status,
        "headline": headline,
        "comments": comments,
    }
    return result


def parse_cell_counts_bundle(
    counts_path,
    design_path=None,
    manifest=None,
    summary_df=None,
    min_cells_override=None,
):
    """
    Parse a post-filtering cell-type x sample count CSV (and optional sample
    design table) into a compact JSON-serializable bundle for the Cell Counts tab.

    Why:
        Embedding the full cell-type x sample count matrix alongside sample-level
        covariates (`treatment`, `donor`, etc.) and the run's
        `min_cells_per_sample` threshold enables live exploration of sample
        composition, rare-population dropouts, and pseudobulk sample eligibility.
    """
    if counts_path is None or not Path(counts_path).is_file():
        return None

    df = read_csv_safe(counts_path, index_col=0)
    if df.empty or df.shape[1] == 0:
        return None

    # Coerce counts to non-negative integers safely
    numeric_df = df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    matrix = np.rint(np.clip(numeric_df.to_numpy(dtype=float), 0.0, None)).astype(int).tolist()
    cell_types_raw = [str(idx) for idx in numeric_df.index]
    cell_types_safe = [safe_filename(idx) for idx in cell_types_raw]
    samples = [str(col) for col in numeric_df.columns]

    design_df = read_csv_safe(design_path) if design_path is not None else pd.DataFrame()
    if not design_df.empty and "sample" not in design_df.columns:
        first_col = design_df.columns[0]
        if str(first_col).startswith("Unnamed:") or first_col == "":
            design_df = design_df.rename(columns={first_col: "sample"})

    min_cells = 20
    min_samples_per_group = 2
    contrast_var = None
    if isinstance(manifest, dict):
        if manifest.get("min_cells_per_sample") is not None:
            try:
                min_cells = int(manifest["min_cells_per_sample"])
            except (TypeError, ValueError):
                pass
        if manifest.get("min_samples_per_group") is not None:
            try:
                min_samples_per_group = int(manifest["min_samples_per_group"])
            except (TypeError, ValueError):
                pass
        if manifest.get("contrast_variable"):
            contrast_var = str(manifest["contrast_variable"])

    if min_cells_override is not None:
        try:
            min_cells = int(min_cells_override)
        except (TypeError, ValueError):
            pass

    if not contrast_var and summary_df is not None and not summary_df.empty:
        if "contrast_variable" in summary_df.columns:
            non_na = summary_df["contrast_variable"].dropna()
            if not non_na.empty:
                contrast_var = str(non_na.iloc[0])

    return {
        "source_file": Path(counts_path).name,
        "cell_types": cell_types_raw,
        "cell_types_safe": cell_types_safe,
        "samples": samples,
        "matrix": matrix,
        "sample_design": dataframe_to_table(design_df),
        "min_cells_default": min_cells,
        "min_samples_per_group": min_samples_per_group,
        "contrast_variable": contrast_var,
    }


def load_comparison_cell_counts(
    comp_dir,
    comp_manifest,
    analyses,
    source_dirs,
    annotation,
    manifests,
    summary_df,
):
    """
    Load per-analysis cell-count bundles for a `DGE_compare.py` report, checking
    copied files under `<comparison_dir>/cell_counts/` first and falling back to
    source `DGE_v3.py` directories when available.

    Why:
        Checking `<comparison_dir>/cell_counts/` first makes relocated
        comparison folders completely self-contained without user-supplied
        file paths, while the source-directory fallback supports comparison
        folders generated by older versions of `DGE_compare.py`.
    """
    root = Path(comp_dir)
    manifest_counts = (
        comp_manifest.get("cell_counts_files")
        if isinstance(comp_manifest, dict) and isinstance(comp_manifest.get("cell_counts_files"), dict)
        else {}
    )
    manifest_designs = (
        comp_manifest.get("sample_design_files")
        if isinstance(comp_manifest, dict) and isinstance(comp_manifest.get("sample_design_files"), dict)
        else {}
    )
    manifest_min_cells = (
        comp_manifest.get("min_cells_per_sample")
        if isinstance(comp_manifest, dict) and isinstance(comp_manifest.get("min_cells_per_sample"), dict)
        else {}
    )

    bundles = {}
    for analysis in analyses:
        slug = safe_filename(analysis)
        counts_path = None
        design_path = None

        # 1. Check comparison_manifest relative path or <comp_dir>/cell_counts/<slug>_counts.csv
        rel_c = manifest_counts.get(analysis)
        if rel_c and (root / rel_c).is_file():
            counts_path = root / rel_c
        elif (root / "cell_counts" / f"{slug}_counts.csv").is_file():
            counts_path = root / "cell_counts" / f"{slug}_counts.csv"

        rel_d = manifest_designs.get(analysis)
        if rel_d and (root / rel_d).is_file():
            design_path = root / rel_d
        elif (root / "cell_counts" / f"{slug}_sample_design.csv").is_file():
            design_path = root / "cell_counts" / f"{slug}_sample_design.csv"

        # 2. Fallback to reachable source DGE_v3.py directory
        src_dir = source_dirs.get(analysis)
        m = manifests.get(analysis) or {}
        if counts_path is None and src_dir is not None:
            counts_path = find_cell_counts_file(src_dir, annotation, manifest=m)
        if design_path is None and src_dir is not None:
            design_path = find_sample_design_file(src_dir, annotation)

        sub_summary = (
            summary_df[summary_df["analysis"] == analysis]
            if summary_df is not None and not summary_df.empty and "analysis" in summary_df.columns
            else summary_df
        )
        bundle = parse_cell_counts_bundle(
            counts_path,
            design_path=design_path,
            manifest=m,
            summary_df=sub_summary,
            min_cells_override=manifest_min_cells.get(analysis),
        )
        if bundle is not None:
            bundles[analysis] = bundle

    return bundles


# ---------------------------------------------------------------------------
# Payload assembly (unified model for single-analysis & comparison modes)
# ---------------------------------------------------------------------------

def build_cell_type_labels(summary_df, de_by_analysis, gsea_by_analysis, inspection_by_analysis):
    """
    Build an ordered list of canonical `cell_type_safe` keys and a mapping
    `{cell_type_safe: human_readable_label}` across summary, DE, GSEA, and
    inspection artifacts.

    Why:
        Summary CSVs preserve original human-readable cell-type names (e.g.,
        `CD4+ T cells`), whereas DE/GSEA/inspection file names use
        `safe_filename()` slugs (`CD4_T_cells`). Maintaining one unified
        label map keeps every dropdown, axis label, and cross-tab jump synced.
    """
    labels = {}
    if summary_df is not None and not summary_df.empty and "cell_type" in summary_df.columns:
        for _, row in summary_df.iterrows():
            raw = str(row["cell_type"])
            safe = (
                str(row["cell_type_safe"])
                if "cell_type_safe" in summary_df.columns and pd.notna(row["cell_type_safe"])
                else safe_filename(raw)
            )
            labels.setdefault(safe, raw)

    for container in (de_by_analysis, gsea_by_analysis, inspection_by_analysis):
        for per_ct in container.values():
            for ct_safe in per_ct.keys():
                labels.setdefault(ct_safe, ct_safe)

    ordered_keys = sorted(labels.keys(), key=lambda k: labels[k].lower())
    return ordered_keys, labels


def build_report_payload(args):
    """
    Ingest all requested `DGE_v3.py` and/or `DGE_compare.py` outputs and
    assemble the unified JSON-serializable payload embedded in the HTML report.

    Why:
        Using one unified schema for both single-analysis and multi-analysis
        comparison modes lets all five frontend tabs share the same filtering,
        plotting, and export logic without brittle mode-specific forks.
    """
    truncation_notes = []
    manifests = {}
    inspection_by_analysis = {}
    cell_counts_by_analysis = {}
    donor_collapse_by_analysis = {}
    comparison_manifest = None
    comparison_tables = {
        "pairwise_lfc": {"columns": [], "rows": []},
        "pairwise_stat": {"columns": [], "rows": []},
        "pairwise_nes": {"columns": [], "rows": []},
    }

    if args.comparison_dir:
        # ------------------------------------------------------------------
        # Mode A: Multi-analysis comparison (`DGE_compare.py` directory)
        # ------------------------------------------------------------------
        comp_dir = Path(args.comparison_dir).resolve()
        if not comp_dir.is_dir():
            raise FileNotFoundError(f"Comparison directory not found: {comp_dir}")

        comp_manifest_raw = read_json_safe(comp_dir / "comparison_manifest.json")
        if not isinstance(comp_manifest_raw, dict):
            raise FileNotFoundError(
                f"comparison_manifest.json not found or invalid in {comp_dir}"
            )
        comparison_manifest = sanitize_dict(comp_manifest_raw)

        annotation = args.annotation or str(comparison_manifest.get("annotation", ""))
        if not annotation:
            raise ValueError(
                "Could not determine annotation from comparison_manifest.json; "
                "please pass --annotation."
            )

        analyses = [str(a) for a in (comparison_manifest.get("analysis_names") or [])]
        reference_analysis = str(
            comparison_manifest.get("reference_analysis")
            or (analyses[0] if analyses else "")
        )
        mode = "comparison" if len(analyses) >= 2 else "single"

        # Load collated summary table and normalize analysis key for legacy DGE_compare.py outputs
        summary_df = read_csv_safe(comp_dir / "analysis_summary_long.csv")
        if not summary_df.empty:
            if "analysis" not in summary_df.columns:
                if "analysis_dir" in summary_df.columns and summary_df["analysis_dir"].notna().any():
                    summary_df.insert(0, "analysis", summary_df["analysis_dir"].astype(str))
                elif "analysis_name" in summary_df.columns and summary_df["analysis_name"].notna().any():
                    summary_df.insert(0, "analysis", summary_df["analysis_name"].astype(str))
            if "cell_type" in summary_df.columns and "cell_type_safe" not in summary_df.columns:
                summary_df["cell_type_safe"] = summary_df["cell_type"].map(safe_filename)

        # Auto-discover reachable source DGE_v3.py dirs for diagnostics/manifests/global FDR
        source_dirs = resolve_source_analysis_dirs(
            comparison_manifest,
            dge_dirs_arg=args.dge_dirs,
            dge_names_arg=args.dge_names,
            extra_dge_dir=args.dge_dir,
        )

        # Load DE and GSEA tables
        de_by_analysis, has_global_de, has_shrunk = load_comparison_de_tables(
            comp_dir,
            analyses,
            source_dirs,
            annotation,
            max_genes=args.max_genes_per_celltype,
            truncation_notes=truncation_notes,
        )
        gsea_by_analysis, gene_sets, has_global_gsea = load_comparison_gsea_tables(
            comp_dir,
            analyses,
            source_dirs,
            annotation,
            max_pathways=args.max_pathways_per_set,
            truncation_notes=truncation_notes,
        )

        # Load pairwise concordance summary tables for the heatmap matrix
        lfc_conc = read_csv_safe(comp_dir / "DE" / "pairwise_log2FC_concordance.csv")
        stat_conc = read_csv_safe(comp_dir / "DE" / "pairwise_stat_concordance.csv")
        nes_conc = read_csv_safe(comp_dir / "GSEA" / "pairwise_NES_concordance.csv")
        comparison_tables = {
            "pairwise_lfc": dataframe_to_table(lfc_conc),
            "pairwise_stat": dataframe_to_table(stat_conc),
            "pairwise_nes": dataframe_to_table(nes_conc),
        }

        # Pull manifests and inspection/ diagnostics from any reachable source dirs
        for analysis, src_dir in source_dirs.items():
            m = load_run_manifest(src_dir, annotation)
            if m:
                manifests[analysis] = m
            sub_summary = (
                summary_df[summary_df["analysis"] == analysis]
                if not summary_df.empty and "analysis" in summary_df.columns
                else None
            )
            insp = load_inspection_from_dge_dir(
                src_dir,
                annotation,
                summary_df=sub_summary,
                manifest=m,
                max_genes=args.max_genes_per_celltype,
            )
            if insp:
                inspection_by_analysis[analysis] = insp

        cell_counts_by_analysis = load_comparison_cell_counts(
            comp_dir,
            comparison_manifest,
            analyses,
            source_dirs,
            annotation,
            manifests,
            summary_df,
        )

        # Build per-analysis donor replicate collapse summary (independent of counts CSV)
        manifest_designs = (
            comparison_manifest.get("sample_design_files")
            if isinstance(comparison_manifest, dict) and isinstance(comparison_manifest.get("sample_design_files"), dict)
            else {}
        )
        for analysis in analyses:
            slug = safe_filename(analysis)
            design_path = None
            rel_d = manifest_designs.get(analysis)
            if rel_d and (comp_dir / rel_d).is_file():
                design_path = comp_dir / rel_d
            elif (comp_dir / "cell_counts" / f"{slug}_sample_design.csv").is_file():
                design_path = comp_dir / "cell_counts" / f"{slug}_sample_design.csv"
            elif source_dirs.get(analysis) is not None:
                design_path = find_sample_design_file(source_dirs[analysis], annotation)
            design_df = _read_sample_design_df(design_path)
            sub_summary = (
                summary_df[summary_df["analysis"] == analysis]
                if not summary_df.empty and "analysis" in summary_df.columns
                else summary_df
            )
            donor_collapse_by_analysis[analysis] = summarize_donor_replicate_collapse(
                design_df,
                manifest=manifests.get(analysis),
                summary_df=sub_summary,
            )

        default_title = (
            f"Comprehensive DGE & GSEA Comparison — "
            f"{comparison_manifest.get('comparison_name', comp_dir.name)}"
        )
        default_output = (
            comp_dir
            / f"{safe_filename(comparison_manifest.get('comparison_name', comp_dir.name))}_comprehensive_report.html"
        )

    else:
        # ------------------------------------------------------------------
        # Mode B: Single `DGE_v3.py` analysis directory
        # ------------------------------------------------------------------
        dge_dir = Path(args.dge_dir).resolve()
        if not dge_dir.is_dir():
            raise FileNotFoundError(f"DGE directory not found: {dge_dir}")

        annotation = args.annotation or infer_annotation_from_dge_dir(dge_dir)
        manifest = load_run_manifest(dge_dir, annotation)
        analysis_name = str(manifest.get("analysis_name") or dge_dir.name)
        analyses = [analysis_name]
        reference_analysis = analysis_name
        mode = "single"

        if manifest:
            manifests[analysis_name] = manifest

        summary_df = load_summary_table(dge_dir, annotation, analysis_name=analysis_name)

        de_tables, has_global_de, has_shrunk = load_de_tables_from_dge_dir(
            dge_dir,
            annotation,
            analysis_name,
            max_genes=args.max_genes_per_celltype,
            truncation_notes=truncation_notes,
        )
        de_by_analysis = {analysis_name: de_tables}

        gsea_tables, gene_sets, has_global_gsea = load_gsea_tables_from_dge_dir(
            dge_dir,
            annotation,
            analysis_name,
            max_pathways=args.max_pathways_per_set,
            truncation_notes=truncation_notes,
        )
        gsea_by_analysis = {analysis_name: gsea_tables}

        insp = load_inspection_from_dge_dir(
            dge_dir,
            annotation,
            summary_df=summary_df,
            manifest=manifest,
            max_genes=args.max_genes_per_celltype,
        )
        if insp:
            inspection_by_analysis[analysis_name] = insp

        design_path_single = find_sample_design_file(dge_dir, annotation)
        counts_bundle = parse_cell_counts_bundle(
            find_cell_counts_file(dge_dir, annotation, manifest=manifest),
            design_path=design_path_single,
            manifest=manifest,
            summary_df=summary_df,
        )
        if counts_bundle is not None:
            cell_counts_by_analysis[analysis_name] = counts_bundle

        donor_collapse_by_analysis[analysis_name] = summarize_donor_replicate_collapse(
            _read_sample_design_df(design_path_single),
            manifest=manifest,
            summary_df=summary_df,
        )

        default_title = f"Comprehensive DGE & GSEA Explorer — {analysis_name}"
        default_output = (
            dge_dir / f"{safe_filename(annotation)}_comprehensive_report.html"
        )

    # Assemble canonical cell-type list and human-readable labels
    cell_types, cell_type_labels = build_cell_type_labels(
        summary_df, de_by_analysis, gsea_by_analysis, inspection_by_analysis
    )

    # Extract concise contrast headline for the report banner
    contrast_summary = ""
    if not summary_df.empty:
        row0 = summary_df.iloc[0]
        parts = []
        if "method" in summary_df.columns and pd.notna(row0.get("method")):
            parts.append(str(row0["method"]))
        if "formula" in summary_df.columns and pd.notna(row0.get("formula")):
            parts.append(f"formula: {row0['formula']}")
        cvar = row0.get("contrast_variable") if "contrast_variable" in summary_df.columns else None
        ctest = row0.get("contrast_test") if "contrast_test" in summary_df.columns else None
        cref = row0.get("contrast_reference") if "contrast_reference" in summary_df.columns else None
        if pd.notna(cvar) and pd.notna(ctest) and pd.notna(cref):
            parts.append(f"{cvar}: {ctest} vs {cref}")
        contrast_summary = " · ".join(parts)

    payload = {
        "meta": {
            "title": args.title or default_title,
            "mode": mode,
            "annotation": annotation,
            "contrast_summary": contrast_summary,
            "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
            "reference_analysis": reference_analysis,
            "analyses": analyses,
            "cell_types": cell_types,
            "cell_type_labels": cell_type_labels,
            "gene_sets": gene_sets,
            "has_global_de_fdr": bool(has_global_de),
            "has_global_gsea_fdr": bool(has_global_gsea),
            "has_shrunk_lfc": bool(has_shrunk),
            "has_comparison": bool(len(analyses) >= 2),
            "has_cell_counts": bool(cell_counts_by_analysis),
            "has_inspection": bool(any(inspection_by_analysis.values())),
            "truncation_notes": truncation_notes,
            "defaults": {
                "fdr": float(args.default_fdr),
                "nominal_p": float(args.default_nominal_p),
                "min_log2fc": float(args.default_min_log2fc),
                "gsea_fdr": float(args.default_gsea_fdr),
                "min_nes": float(args.default_min_nes),
                "concordance_fdr": float(args.default_concordance_fdr),
                "min_delta_log2fc": float(args.default_min_delta_log2fc),
                "min_supporting": int(args.default_min_supporting),
            },
        },
        "manifests": manifests,
        "comparison_manifest": comparison_manifest,
        "donor_collapse": donor_collapse_by_analysis,
        "summary": dataframe_to_table(summary_df),
        "cell_counts": cell_counts_by_analysis,
        "de": de_by_analysis,
        "gsea": gsea_by_analysis,
        "comparison": comparison_tables,
        "inspection": inspection_by_analysis,
    }

    output_path = Path(args.output).resolve() if args.output else default_output
    return payload, output_path


# ---------------------------------------------------------------------------
# HTML / CSS / JS Workbench Builders
# ---------------------------------------------------------------------------

def build_css():
    """
    Return the self-contained stylesheet for the HTML workbench.

    Why:
        Using a clean scientific light palette with high-contrast typography,
        Okabe-Ito colorblind-safe chart accents, sticky tab navigation, and
        explicit styling for filter guides and plot interpretation callouts
        makes statistical controls and biological conclusions immediately clear.
    """
    return r"""
:root {
  --bg: #f4f6f9;
  --surface: #ffffff;
  --surface-alt: #f8fafc;
  --border: #dce3ec;
  --border-strong: #c2ccd9;
  --text: #14213d;
  --text-muted: #52627a;
  --accent: #0072B2;
  --accent-soft: #e6f2fa;
  --up: #D55E00;
  --up-soft: #fdf0e6;
  --down: #0072B2;
  --down-soft: #e6f2fa;
  --ok: #009E73;
  --ok-soft: #e5f7f1;
  --warn: #b86e00;
  --warn-soft: #fef6e4;
  --danger: #c0392b;
  --danger-soft: #fdecea;
  --purple: #9b4d96;
  --gold: #E69F00;
  --slate: #cbd5e1;
  --shadow: 0 1px 3px rgba(20, 33, 61, 0.06), 0 4px 14px rgba(20, 33, 61, 0.04);
  --radius: 10px;
  --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", monospace;
  --sans: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
}

* { box-sizing: border-box; }

body {
  margin: 0;
  font-family: var(--sans);
  background: var(--bg);
  color: var(--text);
  line-height: 1.5;
  font-size: 14px;
}

a { color: var(--accent); text-decoration: none; }
a:hover { text-decoration: underline; }

/* Header & Navigation */
.topbar {
  background: linear-gradient(135deg, #102a43 0%, #1d3f5e 60%, #174c6b 100%);
  color: #ffffff;
  padding: 18px 28px 14px;
  border-bottom: 1px solid rgba(255,255,255,0.12);
}
.topbar-row {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: flex-start;
  gap: 12px;
}
.topbar h1 {
  margin: 0;
  font-size: 21px;
  font-weight: 700;
  letter-spacing: -0.01em;
}
.topbar-meta {
  margin-top: 5px;
  font-size: 12.5px;
  color: rgba(255,255,255,0.82);
  display: flex;
  flex-wrap: wrap;
  gap: 10px;
  align-items: center;
}
.meta-pill {
  display: inline-flex;
  align-items: center;
  padding: 2px 9px;
  border-radius: 999px;
  background: rgba(255,255,255,0.14);
  font-size: 11.5px;
  font-weight: 600;
  color: #fff;
}
.topbar-actions {
  display: flex;
  gap: 8px;
  align-items: center;
}

/* Sticky Tab Bar */
.tabbar {
  position: sticky;
  top: 0;
  z-index: 50;
  background: var(--surface);
  border-bottom: 1px solid var(--border);
  padding: 0 24px;
  display: flex;
  gap: 4px;
  overflow-x: auto;
  box-shadow: 0 2px 6px rgba(20, 33, 61, 0.04);
}
.tab-btn {
  appearance: none;
  border: none;
  background: transparent;
  padding: 13px 16px;
  font-size: 13.5px;
  font-weight: 600;
  color: var(--text-muted);
  cursor: pointer;
  border-bottom: 3px solid transparent;
  white-space: nowrap;
  display: inline-flex;
  align-items: center;
  gap: 7px;
  transition: color 0.15s, border-color 0.15s, background 0.15s;
}
.tab-btn:hover { color: var(--text); background: var(--surface-alt); }
.tab-btn.active {
  color: var(--accent);
  border-bottom-color: var(--accent);
}
.tab-badge {
  font-size: 11px;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--surface-alt);
  border: 1px solid var(--border);
  color: var(--text-muted);
  font-weight: 600;
}
.tab-btn.active .tab-badge {
  background: var(--accent-soft);
  border-color: #b7daf0;
  color: var(--accent);
}

/* Main container */
.main {
  max-width: 1520px;
  margin: 0 auto;
  padding: 20px 24px 48px;
}
.tab-panel { display: none; }
.tab-panel.active { display: block; }

/* Collapsible Glossary & Notices */
.glossary-box {
  background: #ffffff;
  border: 1px solid var(--border);
  border-left: 4px solid var(--accent);
  border-radius: var(--radius);
  padding: 14px 18px;
  margin-bottom: 16px;
  box-shadow: var(--shadow);
}
.glossary-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(260px, 1fr));
  gap: 10px 18px;
  margin-top: 10px;
  font-size: 12.5px;
}
.glossary-item strong { color: var(--text); }
.glossary-item { color: var(--text-muted); }

.notice-banner {
  background: var(--warn-soft);
  border: 1px solid #f2d399;
  border-left: 4px solid var(--gold);
  border-radius: 8px;
  padding: 10px 14px;
  margin-bottom: 16px;
  font-size: 12.5px;
  color: #6b4300;
}

/* Cards & Layouts */
.kpi-grid {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(195px, 1fr));
  gap: 14px;
  margin-bottom: 18px;
}
.kpi-card {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: var(--radius);
  padding: 14px 16px;
  box-shadow: var(--shadow);
}
.kpi-label {
  font-size: 11.5px;
  font-weight: 600;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--text-muted);
}
.kpi-value {
  font-size: 25px;
  font-weight: 700;
  margin-top: 4px;
  color: var(--text);
  line-height: 1.15;
}
.kpi-sub {
  font-size: 12px;
  color: var(--text-muted);
  margin-top: 4px;
}

.card {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: var(--radius);
  padding: 16px 18px;
  margin-bottom: 18px;
  box-shadow: var(--shadow);
}
.card-header {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 10px;
  margin-bottom: 12px;
}
.card-title {
  margin: 0;
  font-size: 16px;
  font-weight: 700;
  color: var(--text);
}
.card-subtitle {
  margin: 2px 0 0;
  font-size: 12.5px;
  color: var(--text-muted);
}

.grid-2 {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  gap: 18px;
  margin-bottom: 18px;
}
@media (max-width: 1100px) {
  .grid-2 { grid-template-columns: 1fr; }
}

/* Filter panels & guides */
.filter-panel {
  background: var(--surface);
  border: 1px solid var(--border);
  border-radius: var(--radius);
  padding: 15px 18px;
  margin-bottom: 18px;
  box-shadow: var(--shadow);
}
.filter-header {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 10px;
  margin-bottom: 10px;
}
.filter-title {
  font-size: 14.5px;
  font-weight: 700;
  margin: 0;
}
.filter-grid {
  display: grid;
  grid-template-columns: repeat(auto-fill, minmax(185px, 1fr));
  gap: 12px 14px;
  align-items: end;
}
.field {
  display: flex;
  flex-direction: column;
  gap: 4px;
}
.field label {
  font-size: 11.5px;
  font-weight: 600;
  color: var(--text-muted);
  display: flex;
  justify-content: space-between;
  align-items: center;
}
.field input[type="number"],
.field input[type="text"],
.field select {
  width: 100%;
  padding: 6px 9px;
  border: 1px solid var(--border-strong);
  border-radius: 6px;
  font-size: 13px;
  color: var(--text);
  background: #fff;
  font-family: var(--sans);
}
.field input:focus, .field select:focus {
  outline: 2px solid rgba(0, 114, 178, 0.25);
  border-color: var(--accent);
}
.preset-row {
  display: flex;
  flex-wrap: wrap;
  gap: 4px;
  margin-top: 2px;
}
.preset-btn {
  appearance: none;
  border: 1px solid var(--border);
  background: var(--surface-alt);
  color: var(--text-muted);
  font-size: 10.5px;
  font-weight: 600;
  padding: 1px 6px;
  border-radius: 4px;
  cursor: pointer;
}
.preset-btn:hover { background: var(--accent-soft); color: var(--accent); border-color: #b7daf0; }

.check-row {
  display: flex;
  align-items: center;
  gap: 7px;
  padding: 6px 0;
  font-size: 12.5px;
  color: var(--text);
  cursor: pointer;
}
.check-row input { cursor: pointer; }

.guide-box {
  background: var(--surface-alt);
  border: 1px solid var(--border);
  border-left: 3px solid var(--accent);
  border-radius: 7px;
  padding: 9px 13px;
  margin-top: 12px;
  font-size: 12.5px;
  color: var(--text-muted);
}
.guide-box summary {
  cursor: pointer;
  font-weight: 600;
  color: var(--text);
  list-style: none;
}
.guide-box summary::-webkit-details-marker { display: none; }
.guide-box summary::before {
  content: "▸ ";
  color: var(--accent);
}
.guide-box[open] summary::before { content: "▾ "; }
.guide-box ul {
  margin: 7px 0 2px;
  padding-left: 18px;
}
.guide-box li { margin-bottom: 4px; }

.interp-box {
  background: #f8fafd;
  border: 1px solid #dde6f2;
  border-left: 3px solid #009E73;
  border-radius: 7px;
  padding: 9px 12px;
  margin-top: 10px;
  font-size: 12.5px;
  color: #36475e;
}
.interp-box strong { color: var(--text); }
.interp-box.status-ok { background: var(--ok-soft); border-left-color: var(--ok); }
.interp-box.status-check { background: var(--warn-soft); border-left-color: var(--warn); }
.interp-box.status-review { background: var(--danger-soft); border-left-color: var(--danger); }
.collapse-metrics {
  display: grid;
  grid-template-columns: repeat(auto-fit, minmax(150px, 1fr));
  gap: 10px;
  margin-bottom: 12px;
}
.collapse-metric {
  background: var(--surface-alt);
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 9px 12px;
}
.collapse-metric-label {
  font-size: 11px;
  font-weight: 700;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--text-muted);
}
.collapse-metric-val {
  font-size: 16px;
  font-weight: 700;
  margin-top: 2px;
  color: var(--text);
}
.collapse-metric-sub {
  font-size: 11.5px;
  color: var(--text-muted);
  margin-top: 1px;
}
tr.row-replicated td {
  background: #fffaf0;
}

/* Buttons & Badges */
.btn {
  appearance: none;
  border: 1px solid var(--border-strong);
  background: #ffffff;
  color: var(--text);
  padding: 6px 11px;
  border-radius: 6px;
  font-size: 12.5px;
  font-weight: 600;
  cursor: pointer;
  display: inline-flex;
  align-items: center;
  gap: 5px;
  transition: background 0.12s, border-color 0.12s;
}
.btn:hover { background: var(--surface-alt); border-color: var(--accent); color: var(--accent); }
.btn-primary { background: var(--accent); border-color: var(--accent); color: #ffffff; }
.btn-primary:hover { background: #005b8f; color: #ffffff; }
.btn-ghost {
  background: rgba(255,255,255,0.14);
  border-color: rgba(255,255,255,0.28);
  color: #ffffff;
}
.btn-ghost:hover { background: rgba(255,255,255,0.24); border-color: #ffffff; color: #ffffff; }
.btn-sm { padding: 4px 8px; font-size: 11.5px; }

.status-pill {
  display: inline-block;
  padding: 2px 8px;
  border-radius: 999px;
  font-size: 11.5px;
  font-weight: 700;
  white-space: nowrap;
}
.pill-ok { background: var(--ok-soft); color: #006b4e; border: 1px solid #a8e6d2; }
.pill-check { background: var(--warn-soft); color: #8c5300; border: 1px solid #f2d399; }
.pill-review { background: var(--danger-soft); color: #96281b; border: 1px solid #f5b7b1; }
.pill-neutral { background: var(--surface-alt); color: var(--text-muted); border: 1px solid var(--border); }
.pill-up { background: var(--up-soft); color: #9c4200; border: 1px solid #f5c6a5; }
.pill-down { background: var(--down-soft); color: #00507d; border: 1px solid #a9d4ee; }
.pill-purple { background: #f6ecf5; color: #6f2c6b; border: 1px solid #dfc1dc; }

/* Plots & Legends */
.plot-wrap {
  position: relative;
  width: 100%;
  background: #ffffff;
  border: 1px solid var(--border);
  border-radius: 8px;
  padding: 6px;
  overflow: hidden;
}
.plot-canvas {
  display: block;
  width: 100%;
  height: 410px;
  cursor: crosshair;
}
.svg-container {
  width: 100%;
  overflow-x: auto;
}
.svg-container svg {
  display: block;
  max-width: 100%;
  height: auto;
}
.legend-bar {
  display: flex;
  flex-wrap: wrap;
  gap: 12px 18px;
  align-items: center;
  padding: 7px 10px;
  margin-top: 6px;
  background: var(--surface-alt);
  border: 1px solid var(--border);
  border-radius: 6px;
  font-size: 12px;
  color: var(--text);
}
.legend-item {
  display: inline-flex;
  align-items: center;
  gap: 6px;
}
.legend-swatch {
  width: 11px;
  height: 11px;
  border-radius: 50%;
  display: inline-block;
  flex-shrink: 0;
}
.legend-swatch.square { border-radius: 2px; }
.legend-swatch.ring {
  background: transparent;
  border: 2.5px solid var(--gold);
}
.metric-strip {
  display: flex;
  flex-wrap: wrap;
  gap: 10px 18px;
  padding: 8px 12px;
  background: var(--surface-alt);
  border: 1px solid var(--border);
  border-radius: 6px;
  margin-bottom: 10px;
  font-size: 12.5px;
}
.metric-strip span strong { color: var(--text); }

/* Floating Tooltip */
#tooltip {
  position: fixed;
  z-index: 9999;
  pointer-events: none;
  display: none;
  max-width: 340px;
  background: rgba(16, 42, 67, 0.96);
  color: #ffffff;
  padding: 9px 12px;
  border-radius: 7px;
  font-size: 12px;
  line-height: 1.45;
  box-shadow: 0 8px 24px rgba(0, 0, 0, 0.25);
}
#tooltip .tt-title {
  font-weight: 700;
  font-size: 13px;
  margin-bottom: 4px;
  color: #ffe08a;
  word-break: break-word;
}
#tooltip .tt-row {
  display: flex;
  justify-content: space-between;
  gap: 14px;
}
#tooltip .tt-k { color: rgba(255,255,255,0.72); }
#tooltip .tt-v { font-family: var(--mono); font-weight: 600; }

/* Tables */
.table-toolbar {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 10px;
  margin-bottom: 10px;
}
.table-scroll {
  overflow-x: auto;
  border: 1px solid var(--border);
  border-radius: 8px;
}
table.data-table {
  width: 100%;
  border-collapse: collapse;
  font-size: 12.5px;
}
table.data-table th {
  background: #f1f5f9;
  color: var(--text);
  font-weight: 700;
  text-align: left;
  padding: 8px 10px;
  border-bottom: 1px solid var(--border-strong);
  white-space: nowrap;
  cursor: pointer;
  user-select: none;
}
table.data-table th:hover { background: #e6edf5; }
table.data-table th .sort-ind { margin-left: 4px; color: var(--accent); font-size: 10.5px; }
table.data-table td {
  padding: 7px 10px;
  border-bottom: 1px solid #edf1f7;
  vertical-align: middle;
}
table.data-table tbody tr:hover { background: #f5f9ff; }
table.data-table td.num { font-family: var(--mono); text-align: right; white-space: nowrap; }
table.data-table th.num { text-align: right; }

.pager {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 10px;
  margin-top: 10px;
  font-size: 12.5px;
  color: var(--text-muted);
}
.pager-controls { display: flex; align-items: center; gap: 6px; }

/* Gene chips & Diagnostics */
.gene-chip {
  display: inline-block;
  margin: 2px 3px 2px 0;
  padding: 1px 6px;
  border-radius: 4px;
  background: var(--accent-soft);
  color: #00507d;
  border: 1px solid #c3e0f2;
  font-family: var(--mono);
  font-size: 11px;
  cursor: pointer;
}
.gene-chip:hover { background: var(--accent); color: #ffffff; }
.gene-chip.ribo { background: #f3f4f6; color: #64748b; border-color: #d8dee6; }

pre.diag-text {
  background: #0f172a;
  color: #e2e8f0;
  padding: 14px 16px;
  border-radius: 8px;
  font-family: var(--mono);
  font-size: 12px;
  line-height: 1.5;
  overflow-x: auto;
  max-height: 420px;
  margin: 0;
}

.empty-state {
  padding: 28px 20px;
  text-align: center;
  color: var(--text-muted);
  background: var(--surface-alt);
  border: 1px dashed var(--border-strong);
  border-radius: 8px;
}
"""


def build_html_body(meta):
    """
    Build the semantic HTML5 body shell containing the header, glossary drawer,
    sticky 5-tab bar, and all filter/plot/table containers.

    Why:
        Every filter panel and visualization card ships with dedicated guide
        and interpretation blocks right in the markup so users never have to
        guess what a statistic means or how a filter impacts downstream plots.
    """
    title_esc = html.escape(meta["title"])
    ann_esc = html.escape(meta["annotation"])
    mode_label = "Multi-Analysis Comparison" if meta["has_comparison"] else "Single Analysis"
    contrast_html = (
        f'<span class="meta-pill">{html.escape(meta["contrast_summary"])}</span>'
        if meta.get("contrast_summary")
        else ""
    )
    gen_esc = html.escape(meta["generated_at"])

    return f"""
<header class="topbar">
  <div class="topbar-row">
    <div>
      <h1>{title_esc}</h1>
      <div class="topbar-meta">
        <span class="meta-pill">{mode_label}</span>
        <span class="meta-pill">Annotation: {ann_esc}</span>
        {contrast_html}
        <span>Generated {gen_esc}</span>
      </div>
    </div>
    <div class="topbar-actions">
      <button type="button" class="btn btn-ghost" id="btn-toggle-glossary">How to Read This Report</button>
    </div>
  </div>
</header>

<nav class="tabbar" role="tablist">
  <button type="button" class="tab-btn active" data-tab="overview" role="tab">
    1. Overview &amp; QC <span class="tab-badge" id="badge-overview">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="counts" role="tab">
    2. Cell Counts <span class="tab-badge" id="badge-counts">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="de" role="tab">
    3. Differential Expression <span class="tab-badge" id="badge-de">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="gsea" role="tab">
    4. Pathway Enrichment (GSEA) <span class="tab-badge" id="badge-gsea">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="compare" role="tab">
    5. Cross-Analysis Comparison <span class="tab-badge" id="badge-compare">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="diagnostics" role="tab">
    6. Model Diagnostics &amp; Inspection <span class="tab-badge" id="badge-diag">0</span>
  </button>
</nav>

<main class="main">
  <!-- Collapsible Quick Statistical Glossary -->
  <section id="glossary-drawer" class="glossary-box" style="display:none;">
    <div style="display:flex;justify-content:space-between;align-items:center;">
      <strong>Quick Statistical &amp; Interpretation Glossary</strong>
      <button type="button" class="btn btn-sm" id="btn-close-glossary">Hide</button>
    </div>
    <div class="glossary-grid">
      <div class="glossary-item">
        <strong>FDR vs. Global BH-FDR:</strong> Within-cell-type <code>FDR</code> adjusts for all genes tested inside one cell type. <code>FDR_global</code> pools p-values across <em>all cell types</em> (or all GSEA collections) to control the study-wide false discovery rate.
      </div>
      <div class="glossary-item">
        <strong>log2FoldChange (MLE vs. Shrunken):</strong> Positive values mean higher expression in the test group relative to reference (<code>+1.0</code> = 2-fold up, <code>-1.0</code> = 2-fold down). Shrunken LFCs damp extreme fold changes on low-count or noisy genes while leaving hypothesis test p-values unchanged.
      </div>
      <div class="glossary-item">
        <strong>stat (Test Statistic):</strong> Signed Wald z-score (PyDESeq2) or signed normal z-score derived from the QL F-test (edgeR). Combines both effect magnitude and precision; useful for ranking genes for GSEA and comparing across cohorts.
      </div>
      <div class="glossary-item">
        <strong>NES &amp; Tag % (GSEA):</strong> Normalized Enrichment Score (<code>NES</code>) adjusts raw enrichment for pathway size so pathways can be compared. <code>Tag %</code> indicates the fraction of pathway genes in the leading-edge subset driving enrichment. Pre-ranked GSEA uses gene-label permutation, which can be anti-conservative under inter-gene correlation.
      </div>
      <div class="glossary-item">
        <strong>QC Status (OK / CHECK / REVIEW):</strong> Automated triage summarizing library-size imbalance, depth confounding across the contrast, dispersion/Cook's outliers, and model convergence. Always inspect the Model Diagnostics tab before trusting hits in a <code>REVIEW</code> cell type.
      </div>
      <div class="glossary-item">
        <strong>Cross-Analysis Concordance:</strong> Compares direction and magnitude across runs (e.g. full cohort vs. subsets or PyDESeq2 vs. edgeR). Lower-powered subsets may miss strict FDR 0.05 yet remain directionally concordant at relaxed <code>concordance FDR</code>.
      </div>
    </div>
  </section>

  <div id="truncation-notice" class="notice-banner" style="display:none;"></div>

  <!-- ================================================================== -->
  <!-- TAB 1: OVERVIEW & QC                                               -->
  <!-- ================================================================== -->
  <section id="tab-overview" class="tab-panel active">
    <div class="kpi-grid" id="ov-kpis"></div>

    <div class="filter-panel">
      <div class="filter-header">
        <h2 class="filter-title">Overview Filters &amp; Live Thresholds</h2>
        <div style="display:flex;gap:8px;align-items:center;">
          <button type="button" class="btn btn-sm" id="ov-reset">Reset Overview Filters</button>
        </div>
      </div>
      <div class="filter-grid">
        <div class="field">
          <label for="ov-analysis">Analysis</label>
          <select id="ov-analysis"></select>
        </div>
        <div class="field">
          <label for="ov-qc">QC Triage Status</label>
          <select id="ov-qc">
            <option value="ALL">All QC Statuses</option>
            <option value="OK">OK only</option>
            <option value="CHECK">CHECK only</option>
            <option value="REVIEW">REVIEW only</option>
          </select>
        </div>
        <div class="field">
          <label for="ov-fdr">Live DE Max FDR</label>
          <input type="number" id="ov-fdr" step="0.01" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.01">0.01</button>
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.1">0.10</button>
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.2">0.20</button>
          </div>
        </div>
        <div class="field">
          <label for="ov-lfc">Live DE Min |log2FC|</label>
          <input type="number" id="ov-lfc" step="0.1" min="0" max="20">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="ov-lfc" data-val="0">0</button>
            <button type="button" class="preset-btn" data-target="ov-lfc" data-val="0.25">0.25</button>
            <button type="button" class="preset-btn" data-target="ov-lfc" data-val="0.5">0.5</button>
            <button type="button" class="preset-btn" data-target="ov-lfc" data-val="1">1.0</button>
          </div>
        </div>
        <div class="field">
          <label for="ov-gsea-fdr">Live GSEA Max FDR q-val</label>
          <input type="number" id="ov-gsea-fdr" step="0.01" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="ov-gsea-fdr" data-val="0.01">0.01</button>
            <button type="button" class="preset-btn" data-target="ov-gsea-fdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="ov-gsea-fdr" data-val="0.25">0.25</button>
          </div>
        </div>
        <div class="field">
          <label for="ov-search">Filter Cell Types</label>
          <input type="text" id="ov-search" placeholder="e.g. Microglia, T cell...">
        </div>
      </div>
      <details class="guide-box">
        <summary>How to use Overview filters</summary>
        <ul>
          <li><strong>Live DE Max FDR &amp; Min |log2FC|:</strong> Dynamically recount Up- and Down-regulated genes directly from the full gene tables for every cell type, updating both the KPI cards and the diverging bar chart below.</li>
          <li><strong>QC Triage Status:</strong> Filter the summary table to focus on cell types flagged <code>CHECK</code> or <code>REVIEW</code> (for example, depth-confounded cell types or high outlier percentages).</li>
          <li><strong>Click any bar</strong> in either overview chart to jump straight into the Differential Expression or Pathway Enrichment tab pre-selected on that cell type.</li>
        </ul>
      </details>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">DE Genes by Cell Type (Up vs. Down)</h3>
            <p class="card-subtitle" id="ov-de-chart-sub"></p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-ov-de-svg">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="ov-de-chart" class="svg-container"></div>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch square" style="background:var(--down);"></span>Down-regulated (log2FC &lt; 0)</span>
            <span class="legend-item"><span class="legend-swatch square" style="background:var(--up);"></span>Up-regulated (log2FC &gt; 0)</span>
            <span class="legend-item" style="color:var(--text-muted);">Click any cell-type row to explore its Volcano &amp; MA plots</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Longer bars indicate cell types with larger transcriptional responses at your active thresholds. Compare bar lengths against sample counts (<code>n_samples</code>) and QC badges in the table below: cell types with more cells or deeper pseudobulk counts have higher statistical power, whereas strongly asymmetric Up/Down counts can reflect genuine activation or sequencing-depth confounding.
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Significant GSEA Pathways by Cell Type</h3>
            <p class="card-subtitle" id="ov-gsea-chart-sub"></p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-ov-gsea-svg">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="ov-gsea-chart" class="svg-container"></div>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch square" style="background:var(--down);"></span>Depleted pathways (NES &lt; 0)</span>
            <span class="legend-item"><span class="legend-swatch square" style="background:var(--up);"></span>Enriched pathways (NES &gt; 0)</span>
            <span class="legend-item" style="color:var(--text-muted);">Click any row to open Pathway Enrichment</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Counts are summed across all gene-set collections tested for each cell type at the active GSEA FDR threshold. Pathway enrichment can detect coordinated subtle shifts even in cell types with few individual FDR-significant DE genes, though redundant gene sets across libraries inflate raw counts.
        </div>
      </div>
    </div>

    <div class="card" id="ov-donor-collapse-card">
      <div class="card-header">
        <div>
          <h3 class="card-title">Donor Replicate Collapsing (<code>--collapse_donor_replicates</code>)</h3>
          <p class="card-subtitle" id="ov-dc-subtitle">Per-stratum sample counts before and after collapsing within-donor replicates (shown regardless of whether the option was selected).</p>
        </div>
        <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
          <span class="status-pill pill-neutral" id="ov-dc-option-pill">OPTION</span>
          <span class="status-pill pill-neutral" id="ov-dc-status-pill">STATUS</span>
          <button type="button" class="btn btn-sm" id="btn-export-ov-dc-csv">Export CSV</button>
        </div>
      </div>
      <div id="ov-dc-body"></div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <h3 class="card-title">Cell-Type Summary &amp; QC Triage Table</h3>
          <p class="card-subtitle">Click column headers to sort. Depth-confounding or REVIEW flags should be checked in the Model Diagnostics tab.</p>
        </div>
        <button type="button" class="btn btn-sm" id="btn-export-ov-csv">Export CSV</button>
      </div>
      <div class="table-scroll">
        <table class="data-table" id="ov-summary-table"></table>
      </div>
    </div>

    <div class="card">
      <details>
        <summary style="cursor:pointer;font-weight:700;font-size:14.5px;">Run Manifest &amp; Experimental Design Details</summary>
        <div id="ov-manifest-content" style="margin-top:12px;"></div>
      </details>
    </div>
  </section>

  <!-- ================================================================== -->
  <!-- TAB 2: CELL COUNTS & SAMPLE COVERAGE                               -->
  <!-- ================================================================== -->
  <section id="tab-counts" class="tab-panel">
    <div id="cnt-unavailable" class="card empty-state" style="display:none;">
      <h3 style="margin-top:0;color:var(--text);">No Post-Filtering Cell Counts CSV Found</h3>
      <p style="max-width:680px;margin:8px auto;">
        No <code>&lt;input_stem&gt;_&lt;annotation_safe&gt;_counts.csv</code> file was found in the analysis directory
        (or under <code>&lt;comparison_dir&gt;/cell_counts/</code>). Re-run <code>scripts/DGE_compare.py</code> to copy
        per-analysis cell-count tables into the comparison directory automatically, or ensure the <code>DGE_v3.py</code>
        output directory contains its top-level <code>*_counts.csv</code> file.
      </p>
    </div>

    <div id="cnt-content">
      <div class="kpi-grid" id="cnt-kpis"></div>

      <div class="filter-panel">
        <div class="filter-header">
          <h2 class="filter-title">Cell Counts &amp; Pseudobulk Coverage Filters</h2>
          <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
            <span class="status-pill pill-neutral" id="cnt-source-pill">counts.csv</span>
            <button type="button" class="btn btn-sm" id="cnt-reset">Reset Count Filters</button>
          </div>
        </div>
        <div class="filter-grid">
          <div class="field">
            <label for="cnt-analysis">Analysis</label>
            <select id="cnt-analysis"></select>
          </div>
          <div class="field">
            <label for="cnt-min-cells">Min Cells / Sample Cutoff</label>
            <input type="number" id="cnt-min-cells" step="1" min="1" max="10000" value="20">
            <div class="preset-row">
              <button type="button" class="preset-btn" data-target="cnt-min-cells" data-val="5">5</button>
              <button type="button" class="preset-btn" data-target="cnt-min-cells" data-val="10">10</button>
              <button type="button" class="preset-btn" data-target="cnt-min-cells" data-val="20">20</button>
              <button type="button" class="preset-btn" data-target="cnt-min-cells" data-val="50">50</button>
            </div>
          </div>
          <div class="field">
            <label for="cnt-scale">Heatmap Value Scale</label>
            <select id="cnt-scale">
              <option value="log10" selected>log10(Cells + 1)</option>
              <option value="raw">Raw Cell Counts</option>
              <option value="pct_sample">% of Sample (Composition)</option>
            </select>
          </div>
          <div class="field">
            <label for="cnt-group">Group / Color Samples By</label>
            <select id="cnt-group"></select>
          </div>
          <div class="field">
            <label for="cnt-comp-mode">Sample Composition Bar Mode</label>
            <select id="cnt-comp-mode">
              <option value="prop" selected>Proportional (100% Stacked)</option>
              <option value="abs">Absolute Cell Counts</option>
            </select>
          </div>
          <div class="field">
            <label for="cnt-sort-ct">Order Cell Types By</label>
            <select id="cnt-sort-ct">
              <option value="total_desc" selected>Total Cells (high → low)</option>
              <option value="eligible_desc">Eligible Samples (high → low)</option>
              <option value="alpha">Alphabetical (A → Z)</option>
            </select>
          </div>
          <div class="field">
            <label for="cnt-min-total">Min Total Cells (Cell Type)</label>
            <input type="number" id="cnt-min-total" step="10" min="0" value="0">
          </div>
          <div class="field">
            <label for="cnt-search-ct">Filter Cell Types</label>
            <input type="text" id="cnt-search-ct" placeholder="e.g. Microglia, T cell...">
          </div>
          <div class="field">
            <label for="cnt-search-sample">Filter Samples</label>
            <input type="text" id="cnt-search-sample" placeholder="e.g. S1, Drug...">
          </div>
        </div>
        <details class="guide-box">
          <summary>Filter Guide — Exploring cell counts &amp; pseudobulk sample eligibility</summary>
          <ul>
            <li><strong>Min Cells / Sample Cutoff:</strong> Preloaded with the run's <code>--min_cells_per_sample</code> threshold (default <code>20</code> in <code>DGE_v3.py</code>). Samples with fewer cells than this cutoff in a given cell type are excluded from that cell type's pseudobulk DE fit. Adjust this live to explore how stricter or looser cutoffs change sample retention.</li>
            <li><strong>Heatmap Value Scale:</strong> <code>log10(Cells + 1)</code> prevents abundant populations (thousands of cells) from washing out rare populations; switch to <code>% of Sample</code> to compare cell-type proportions across samples of unequal total yield.</li>
            <li><strong>Group / Color Samples By:</strong> Orders and color-tags samples by experimental metadata from <code>sample_design.csv</code> (such as treatment or donor) so group-specific cell dropouts or abundance shifts are easy to spot.</li>
          </ul>
        </details>
      </div>

      <div class="grid-2">
        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Total Cells &amp; Eligible Samples by Cell Type</h3>
              <p class="card-subtitle" id="cnt-ct-sub"></p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-cnt-ct-svg">Download SVG</button>
          </div>
          <div class="plot-wrap">
            <div id="cnt-ct-chart" class="svg-container"></div>
            <div class="legend-bar" id="cnt-ct-legend"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Bar length shows total cells captured per annotation label (stacked by sample group when a grouping variable is selected). The right-hand label <code>(k/N &ge; M)</code> reports how many samples meet your active <code>Min Cells / Sample</code> cutoff. Cell types with too few eligible samples in either contrast arm cannot be fitted reliably for pseudobulk DE. Click any tested cell type to open its Differential Expression results.
          </div>
        </div>

        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Per-Sample Cell Yield &amp; Composition</h3>
              <p class="card-subtitle" id="cnt-comp-sub"></p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-cnt-comp-svg">Download SVG</button>
          </div>
          <div class="plot-wrap">
            <div id="cnt-comp-chart" class="svg-container"></div>
            <div class="legend-bar" id="cnt-comp-legend"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> In <em>Proportional (100% Stacked)</em> mode, inspect whether cell-type proportions stay broadly comparable across samples or shift dramatically with condition/donor. Switch to <em>Absolute Cell Counts</em> to identify low-yield samples whose sparse cell counts may cause multiple cell types to drop below the pseudobulk threshold.
          </div>
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Cell Type &times; Sample Counts Heatmap</h3>
            <p class="card-subtitle" id="cnt-hm-sub"></p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-cnt-hm-svg">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="cnt-heatmap" class="svg-container"></div>
          <div class="legend-bar" id="cnt-hm-legend"></div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Each tile represents one <code>(cell_type, sample)</code> count after initial sample/contrast filtering. Tiles outlined in <strong>dashed amber</strong> contain <code>1</code> to <code>M &minus; 1</code> cells (present, but excluded from pseudobulk aggregation at cutoff <code>M</code>), while pale grey tiles have <code>0</code> cells. If dashed/grey tiles cluster predominantly in one contrast group (top color bar), differential sample retention may reduce DE power or reflect strong compositional depletion.
        </div>
      </div>

      <div class="card">
        <div class="table-toolbar">
          <div>
            <h3 class="card-title">Cell Counts Matrix &amp; Pseudobulk Eligibility Table</h3>
            <p class="card-subtitle" id="cnt-table-sub">Click any column header to sort. Amber cells fall below the active Min Cells / Sample cutoff.</p>
          </div>
          <button type="button" class="btn btn-sm btn-primary" id="btn-export-cnt-csv">Export Filtered Counts CSV</button>
        </div>
        <div class="table-scroll">
          <table class="data-table" id="cnt-table"></table>
        </div>
      </div>
    </div>
  </section>

  <!-- ================================================================== -->
  <!-- TAB 3: DIFFERENTIAL EXPRESSION                                     -->
  <!-- ================================================================== -->
  <section id="tab-de" class="tab-panel">
    <div class="filter-panel">
      <div class="filter-header">
        <h2 class="filter-title">Differential Expression Filters</h2>
        <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
          <span class="status-pill pill-neutral" id="de-filter-status">0 genes passing</span>
          <button type="button" class="btn btn-sm" id="de-reset">Reset DE Filters</button>
        </div>
      </div>
      <div class="filter-grid">
        <div class="field">
          <label for="de-analysis">Analysis</label>
          <select id="de-analysis"></select>
        </div>
        <div class="field">
          <label for="de-celltype">Cell Type</label>
          <select id="de-celltype"></select>
        </div>
        <div class="field">
          <label for="de-fdr">Max FDR (within cell type)</label>
          <input type="number" id="de-fdr" step="0.01" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="de-fdr" data-val="0.01">0.01</button>
            <button type="button" class="preset-btn" data-target="de-fdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="de-fdr" data-val="0.1">0.10</button>
            <button type="button" class="preset-btn" data-target="de-fdr" data-val="0.2">0.20</button>
            <button type="button" class="preset-btn" data-target="de-fdr" data-val="1">All (1)</button>
          </div>
        </div>
        <div class="field" id="de-global-fdr-wrap">
          <label for="de-global-fdr">Max Global BH-FDR</label>
          <input type="number" id="de-global-fdr" step="0.01" min="0" max="1" value="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="de-global-fdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="de-global-fdr" data-val="0.1">0.10</button>
            <button type="button" class="preset-btn" data-target="de-global-fdr" data-val="1">Off (1)</button>
          </div>
        </div>
        <div class="field">
          <label for="de-pval">Max Nominal p-value</label>
          <input type="number" id="de-pval" step="0.01" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="de-pval" data-val="0.001">0.001</button>
            <button type="button" class="preset-btn" data-target="de-pval" data-val="0.01">0.01</button>
            <button type="button" class="preset-btn" data-target="de-pval" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="de-pval" data-val="1">Off (1)</button>
          </div>
        </div>
        <div class="field">
          <label for="de-lfc">Min |log2FC|</label>
          <input type="number" id="de-lfc" step="0.1" min="0" max="20">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="de-lfc" data-val="0">0</button>
            <button type="button" class="preset-btn" data-target="de-lfc" data-val="0.25">0.25</button>
            <button type="button" class="preset-btn" data-target="de-lfc" data-val="0.5">0.5</button>
            <button type="button" class="preset-btn" data-target="de-lfc" data-val="1">1.0</button>
            <button type="button" class="preset-btn" data-target="de-lfc" data-val="2">2.0</button>
          </div>
        </div>
        <div class="field" id="de-lfc-col-wrap">
          <label for="de-lfc-col">Effect-Size Column</label>
          <select id="de-lfc-col">
            <option value="log2FoldChange">MLE log2FoldChange</option>
            <option value="log2FoldChange_shrunk">Shrunken log2FoldChange</option>
          </select>
        </div>
        <div class="field">
          <label for="de-stat">Min |stat|</label>
          <input type="number" id="de-stat" step="0.5" min="0" value="0">
        </div>
        <div class="field">
          <label for="de-basemean">Min baseMean</label>
          <input type="number" id="de-basemean" step="5" min="0" value="0">
        </div>
        <div class="field">
          <label for="de-dir">Direction</label>
          <select id="de-dir">
            <option value="ALL">All (Up &amp; Down)</option>
            <option value="UP">Up-regulated (log2FC &gt; 0)</option>
            <option value="DOWN">Down-regulated (log2FC &lt; 0)</option>
          </select>
        </div>
        <div class="field">
          <label for="de-search">Gene Search / Highlight</label>
          <input type="text" id="de-search" placeholder="e.g. APOE, TREM2, SPP1">
        </div>
        <div class="field">
          <label for="de-top-labels">Auto-Label Top N Hits <span id="de-top-labels-val">12</span></label>
          <input type="range" id="de-top-labels" min="0" max="30" step="1" value="12">
        </div>
        <div class="field">
          <label>Options</label>
          <label class="check-row"><input type="checkbox" id="de-search-filter"> Filter table to search</label>
          <label class="check-row"><input type="checkbox" id="de-hide-ribo"> Hide ribosomal (RP[SL]/MRP[SL])</label>
        </div>
      </div>
      <details class="guide-box">
        <summary>Filter Guide — What each DE filter controls</summary>
        <ul>
          <li><strong>Max FDR (within cell type):</strong> Benjamini-Hochberg adjusted p-value within this cell type. Standard significance threshold is <code>0.05</code>; set to <code>1</code> to browse all tested genes.</li>
          <li><strong>Max Global BH-FDR:</strong> Cross-cell-type BH adjustment (from <code>all_celltypes_global_fdr.csv</code>). Use <code>0.05</code> when making simultaneous claims across many cell types.</li>
          <li><strong>Min |log2FC| &amp; Effect-Size Column:</strong> Filters on biological effect magnitude (<code>0.5</code> ≈ 1.41× change, <code>1.0</code> = 2× change). Switch to <em>Shrunken log2FoldChange</em> when available to prioritize well-supported effect sizes over noisy low-count estimates.</li>
          <li><strong>Min |stat| &amp; Min baseMean:</strong> Filter out genes with weak precision-weighted test statistics or very low average normalized expression.</li>
          <li><strong>Gene Search / Highlight:</strong> Enter one or more comma/space-separated gene symbols to highlight them in gold on both Volcano and MA plots. Check <em>Filter table to search</em> to narrow the table strictly to those matches.</li>
        </ul>
      </details>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Volcano Plot</h3>
            <p class="card-subtitle" id="de-volcano-sub">log2FoldChange vs. &minus;log10(p-value)</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-volcano">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="de-volcano-canvas" class="plot-canvas"></canvas>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>Passing filters (Up)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>Passing filters (Down)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--purple);"></span>Passes FDR only (|log2FC| below cutoff)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--slate);"></span>Not passing</span>
            <span class="legend-item"><span class="legend-swatch ring"></span>Searched / Pinned</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Points in the upper-right (vermilion) and upper-left (blue) wings combine large fold change with strong statistical confidence. Dashed vertical lines show your active <code>±Min |log2FC|</code> cutoff, and the dashed horizontal line marks the empirical p-value boundary matching your active <code>Max FDR</code> (or nominal p-value). Genes far left/right near the bottom have large point-estimate fold changes but high variance across donors. Hover any point for full stats; click a point to pin its label.
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">MA Plot</h3>
            <p class="card-subtitle" id="de-ma-sub">log10(baseMean + 1) vs. log2FoldChange</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-ma">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="de-ma-canvas" class="plot-canvas"></canvas>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>Passing filters (Up)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>Passing filters (Down)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--purple);"></span>Passes FDR only</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--slate);"></span>Not passing</span>
            <span class="legend-item"><span class="legend-swatch ring"></span>Searched / Pinned</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Displays fold change as a function of mean normalized expression (<code>baseMean</code>). In a well-normalized dataset, the bulk of grey points should stay centered symmetrically around the solid <code>log2FC = 0</code> horizontal line across the full expression range, forming a funnel that narrows at high expression. Systematic upward or downward tilt indicates normalization bias or library-size confounding.
        </div>
      </div>
    </div>

    <div class="card">
      <div class="table-toolbar">
        <div>
          <h3 class="card-title">Filtered Differential Expression Table</h3>
          <p class="card-subtitle" id="de-table-sub">Click any column header to sort; click a gene name to pin it on the plots.</p>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          <label style="font-size:12px;color:var(--text-muted);">Rows/page
            <select id="de-page-size" style="margin-left:4px;padding:3px 6px;border:1px solid var(--border-strong);border-radius:4px;">
              <option value="25" selected>25</option>
              <option value="50">50</option>
              <option value="100">100</option>
              <option value="250">250</option>
            </select>
          </label>
          <button type="button" class="btn btn-sm btn-primary" id="btn-export-de-csv">Export Filtered CSV</button>
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table" id="de-table"></table>
      </div>
      <div class="pager" id="de-pager"></div>
    </div>
  </section>

  <!-- ================================================================== -->
  <!-- TAB 3: PATHWAY ENRICHMENT (GSEA)                                   -->
  <!-- ================================================================== -->
  <section id="tab-gsea" class="tab-panel">
    <div class="filter-panel">
      <div class="filter-header">
        <h2 class="filter-title">Pathway Enrichment (GSEA) Filters</h2>
        <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
          <span class="status-pill pill-neutral" id="gsea-filter-status">0 pathways passing</span>
          <button type="button" class="btn btn-sm" id="gsea-reset">Reset GSEA Filters</button>
        </div>
      </div>
      <div class="filter-grid">
        <div class="field">
          <label for="gsea-analysis">Analysis</label>
          <select id="gsea-analysis"></select>
        </div>
        <div class="field">
          <label for="gsea-celltype">Cell Type</label>
          <select id="gsea-celltype"></select>
        </div>
        <div class="field">
          <label for="gsea-geneset">Gene-Set Collection</label>
          <select id="gsea-geneset"></select>
        </div>
        <div class="field">
          <label for="gsea-fdr">Max FDR q-val</label>
          <input type="number" id="gsea-fdr" step="0.01" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="gsea-fdr" data-val="0.01">0.01</button>
            <button type="button" class="preset-btn" data-target="gsea-fdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="gsea-fdr" data-val="0.1">0.10</button>
            <button type="button" class="preset-btn" data-target="gsea-fdr" data-val="0.25">0.25</button>
            <button type="button" class="preset-btn" data-target="gsea-fdr" data-val="1">All (1)</button>
          </div>
        </div>
        <div class="field" id="gsea-global-fdr-wrap">
          <label for="gsea-global-fdr">Max Global GSEA FDR</label>
          <input type="number" id="gsea-global-fdr" step="0.01" min="0" max="1" value="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="gsea-global-fdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="gsea-global-fdr" data-val="0.25">0.25</button>
            <button type="button" class="preset-btn" data-target="gsea-global-fdr" data-val="1">Off (1)</button>
          </div>
        </div>
        <div class="field">
          <label for="gsea-nes">Min |NES|</label>
          <input type="number" id="gsea-nes" step="0.1" min="0" max="10">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="gsea-nes" data-val="0">0</button>
            <button type="button" class="preset-btn" data-target="gsea-nes" data-val="1">1.0</button>
            <button type="button" class="preset-btn" data-target="gsea-nes" data-val="1.5">1.5</button>
            <button type="button" class="preset-btn" data-target="gsea-nes" data-val="2">2.0</button>
          </div>
        </div>
        <div class="field">
          <label for="gsea-dir">Direction</label>
          <select id="gsea-dir">
            <option value="ALL">All (Enriched &amp; Depleted)</option>
            <option value="UP">Enriched (NES &gt; 0)</option>
            <option value="DOWN">Depleted (NES &lt; 0)</option>
          </select>
        </div>
        <div class="field">
          <label for="gsea-search">Search Term or Leading-Edge Gene</label>
          <input type="text" id="gsea-search" placeholder="e.g. INTERFERON or STAT1">
        </div>
        <div class="field">
          <label for="gsea-topn">Top N in Lollipop Plot</label>
          <select id="gsea-topn">
            <option value="12">12</option>
            <option value="20" selected>20</option>
            <option value="30">30</option>
            <option value="50">50</option>
          </select>
        </div>
      </div>
      <details class="guide-box">
        <summary>Filter Guide — How to explore GSEA pathways</summary>
        <ul>
          <li><strong>Max FDR q-val vs. Global GSEA FDR:</strong> <code>FDR q-val</code> adjusts within one gene-set collection; <code>FDR_global</code> adjusts across all collections and cell types tested in the run. Exploratory GSEA often inspects <code>FDR &lt; 0.25</code>, while stringent reporting uses <code>FDR &lt; 0.05</code>.</li>
          <li><strong>Min |NES|:</strong> Filters on the magnitude of Normalized Enrichment Score (typically <code>|NES| ≥ 1.5</code> indicates strong coordinated enrichment).</li>
          <li><strong>Search Term or Leading-Edge Gene:</strong> Matches pathway names <em>and</em> individual genes inside <code>Lead_genes</code> — useful for checking which pathways a gene of interest drives.</li>
          <li><strong>Clickable Leading-Edge Chips:</strong> Clicking any gene chip in the table jumps to the Differential Expression tab for the same analysis &amp; cell type and highlights that gene on the Volcano and MA plots.</li>
        </ul>
      </details>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Top Pathways Lollipop / Dot Plot</h3>
            <p class="card-subtitle" id="gsea-lollipop-sub">Balanced top enriched &amp; depleted pathways passing active filters</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-gsea-svg">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="gsea-lollipop" class="svg-container"></div>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>Enriched (NES &gt; 0)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>Depleted (NES &lt; 0)</span>
            <span class="legend-item">Dot size = Leading-edge Tag % (smaller &lt; 25%, medium 25–50%, larger &gt; 50%)</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Positive <code>NES</code> (right, vermilion) marks pathways whose member genes cluster toward the top (up-regulated end) of the ranked DE stat list; negative <code>NES</code> (left, blue) marks pathways enriched among down-regulated genes. Larger dots signify a larger fraction of pathway genes participating in the leading edge. Note that pre-ranked GSEA permutes gene labels rather than samples, so correlated gene sets can yield optimistic q-values.
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Pathway Enrichment Volcano</h3>
            <p class="card-subtitle" id="gsea-volcano-sub">NES vs. &minus;log10(FDR q-val) across all tested pathways</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-gsea-volcano">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="gsea-volcano-canvas" class="plot-canvas"></canvas>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>Passing (Enriched)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>Passing (Depleted)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--slate);"></span>Not passing</span>
            <span class="legend-item"><span class="legend-swatch ring"></span>Search match</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Gives a global view of all pathways in the selected collection(s). Dashed lines show your active <code>Max FDR q-val</code> and <code>±Min |NES|</code> cutoffs. Hover any point to inspect exact <code>NES</code>, <code>FDR q-val</code>, <code>Tag %</code>, and leading-edge gene count.
        </div>
      </div>
    </div>

    <div class="card">
      <div class="table-toolbar">
        <div>
          <h3 class="card-title">Filtered Pathway Enrichment Table</h3>
          <p class="card-subtitle">Click any leading-edge gene chip to inspect that gene's DE statistics in the Differential Expression tab.</p>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          <label style="font-size:12px;color:var(--text-muted);">Rows/page
            <select id="gsea-page-size" style="margin-left:4px;padding:3px 6px;border:1px solid var(--border-strong);border-radius:4px;">
              <option value="25" selected>25</option>
              <option value="50">50</option>
              <option value="100">100</option>
            </select>
          </label>
          <button type="button" class="btn btn-sm btn-primary" id="btn-export-gsea-csv">Export Filtered CSV</button>
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table" id="gsea-table"></table>
      </div>
      <div class="pager" id="gsea-pager"></div>
    </div>
  </section>

  <!-- ================================================================== -->
  <!-- TAB 4: CROSS-ANALYSIS COMPARISON                                   -->
  <!-- ================================================================== -->
  <section id="tab-compare" class="tab-panel">
    <div id="cmp-unavailable" class="card empty-state" style="display:none;">
      <h3 style="margin-top:0;color:var(--text);">Cross-Analysis Comparison Requires &ge; 2 Analyses</h3>
      <p style="max-width:680px;margin:8px auto;">
        This report was built from a single <code>DGE_v3.py</code> run. To unlock pairwise concordance scatter plots,
        cross-cell-type concordance heatmaps, live discordance classification, and recurrent leading-edge synthesis,
        run <code>scripts/DGE_compare.py</code> across two or more analyses and pass <code>--comparison_dir</code> to
        <code>scripts/DGE_comprehensive.py</code>.
      </p>
    </div>

    <div id="cmp-content">
      <div class="filter-panel">
        <div class="filter-header">
          <h2 class="filter-title">Cross-Analysis Comparison &amp; Live Concordance Classifier</h2>
          <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
            <span class="status-pill pill-neutral" id="cmp-filter-status">0 items</span>
            <button type="button" class="btn btn-sm" id="cmp-reset">Reset Comparison Filters</button>
          </div>
        </div>
        <div class="filter-grid">
          <div class="field">
            <label for="cmp-celltype">Cell Type</label>
            <select id="cmp-celltype"></select>
          </div>
          <div class="field">
            <label for="cmp-domain">Data Domain</label>
            <select id="cmp-domain">
              <option value="DE">Differential Expression (Genes)</option>
              <option value="GSEA">Pathway Enrichment (GSEA)</option>
            </select>
          </div>
          <div class="field" id="cmp-geneset-wrap" style="display:none;">
            <label for="cmp-geneset">Gene-Set Collection</label>
            <select id="cmp-geneset"></select>
          </div>
          <div class="field">
            <label for="cmp-metric">Scatter Metric</label>
            <select id="cmp-metric">
              <option value="log2FoldChange">log2FoldChange</option>
              <option value="stat">Signed Test Statistic (stat)</option>
            </select>
          </div>
          <div class="field">
            <label for="cmp-x">X-Axis (Reference) Analysis</label>
            <select id="cmp-x"></select>
          </div>
          <div class="field">
            <label for="cmp-y">Y-Axis (Comparison) Analysis</label>
            <select id="cmp-y"></select>
          </div>
          <div class="field">
            <label for="cmp-ref-fdr">Reference Hit FDR</label>
            <input type="number" id="cmp-ref-fdr" step="0.01" min="0" max="1">
          </div>
          <div class="field">
            <label for="cmp-conc-fdr">Concordance / Supporting FDR</label>
            <input type="number" id="cmp-conc-fdr" step="0.01" min="0" max="1">
          </div>
          <div class="field">
            <label for="cmp-min-eff">Min |log2FC| (or |NES|)</label>
            <input type="number" id="cmp-min-eff" step="0.1" min="0" max="20">
          </div>
          <div class="field">
            <label for="cmp-min-delta">Min |&Delta;| (Shift / Discordance)</label>
            <input type="number" id="cmp-min-delta" step="0.1" min="0" max="20">
          </div>
          <div class="field">
            <label for="cmp-min-supp">Min Supporting Analyses</label>
            <input type="number" id="cmp-min-supp" step="1" min="1" max="20">
          </div>
          <div class="field">
            <label for="cmp-category">Concordance Category</label>
            <select id="cmp-category">
              <option value="ALL">All Categories</option>
              <option value="REFERENCE_HIT_CONCORDANT">REFERENCE_HIT_CONCORDANT (same dir, stable)</option>
              <option value="MAGNITUDE_SHIFT">MAGNITUDE_SHIFT (same dir, |&Delta;| &ge; cutoff)</option>
              <option value="DIRECTIONAL_DISCORDANCE">DIRECTIONAL_DISCORDANCE (opposite dir)</option>
              <option value="SUPPORTED_SUBSET_HIT">SUPPORTED_SUBSET_HIT</option>
              <option value="POTENTIAL_SUBSET_SPECIFIC">POTENTIAL_SUBSET_SPECIFIC</option>
              <option value="OTHER">OTHER</option>
            </select>
          </div>
          <div class="field">
            <label for="cmp-dir">Cross-Run Direction</label>
            <select id="cmp-dir">
              <option value="ALL">All Directions</option>
              <option value="CONSISTENT_POSITIVE">Consistent Positive</option>
              <option value="CONSISTENT_NEGATIVE">Consistent Negative</option>
              <option value="MIXED_DIRECTION">Mixed Direction</option>
            </select>
          </div>
          <div class="field">
            <label for="cmp-search">Gene / Term Search</label>
            <input type="text" id="cmp-search" placeholder="e.g. APOE, SPP1">
          </div>
        </div>
        <details class="guide-box">
          <summary>Filter &amp; Concordance Category Guide</summary>
          <ul>
            <li><strong>REFERENCE_HIT_CONCORDANT (Teal):</strong> Significant in the X-axis (Reference) analysis at <code>Reference Hit FDR</code>, supported by at least <code>Min Supporting Analyses</code> at <code>Concordance FDR</code>, directionally consistent across all tested analyses, and with <code>|Y &minus; X| &lt; Min |&Delta;|</code>.</li>
            <li><strong>MAGNITUDE_SHIFT (Purple):</strong> Significant in at least one analysis with the <em>same direction</em> across all tested analyses (e.g., positive in both datasets), <code>|effect| &ge; Min |effect|</code>, and a large amplitude difference <code>|Y &minus; X| &ge; Min |&Delta;|</code>. Both datasets agree biologically on sign, but effect strength differs substantially.</li>
            <li><strong>DIRECTIONAL_DISCORDANCE (Vermilion):</strong> Significant in at least one analysis with <em>opposite signs</em> across analyses (<code>MIXED_DIRECTION</code>), <code>|effect| &ge; Min |effect|</code>, and <code>|Y &minus; X| &ge; Min |&Delta;|</code>. Indicates a genuine biological sign reversal between datasets.</li>
            <li><strong>SUPPORTED_SUBSET_HIT (Blue):</strong> Not significant in the Reference at strict <code>Reference Hit FDR</code>, but passes <code>Concordance FDR</code> in &ge; <code>Min Supporting Analyses</code> with consistent direction and <code>|Y &minus; X| &lt; Min |&Delta;|</code>.</li>
            <li><strong>POTENTIAL_SUBSET_SPECIFIC (Amber):</strong> Not significant in the Reference at strict <code>Reference Hit FDR</code>, passes <code>Concordance FDR</code> and <code>Min |effect|</code> in a non-reference analysis without multi-run support (and without exceeding <code>Min |&Delta;|</code>).</li>
            <li><strong>Scatter Metric:</strong> Comparing <code>stat</code> is less sensitive to noisy low-count fold changes than raw MLE <code>log2FoldChange</code>.</li>
          </ul>
        </details>
      </div>

      <div class="grid-2">
        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Pairwise Concordance Scatter Plot</h3>
              <p class="card-subtitle" id="cmp-scatter-sub"></p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-cmp-scatter">Download PNG</button>
          </div>
          <div class="metric-strip" id="cmp-metrics-strip"></div>
          <div class="plot-wrap">
            <canvas id="cmp-scatter-canvas" class="plot-canvas"></canvas>
            <div class="legend-bar">
              <span class="legend-item"><span class="legend-swatch" style="background:var(--ok);"></span>REFERENCE_HIT_CONCORDANT (same dir, stable)</span>
              <span class="legend-item"><span class="legend-swatch" style="background:var(--purple);"></span>MAGNITUDE_SHIFT (same dir, |&Delta;| &ge; cutoff)</span>
              <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>DIRECTIONAL_DISCORDANCE (opposite dir, |&Delta;| &ge; cutoff)</span>
              <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>SUPPORTED_SUBSET_HIT</span>
              <span class="legend-item"><span class="legend-swatch" style="background:var(--gold);"></span>POTENTIAL_SUBSET_SPECIFIC</span>
              <span class="legend-item"><span class="legend-swatch" style="background:var(--slate);"></span>OTHER</span>
            </div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Points clustering tightly along the dashed diagonal <code>y = x</code> line (teal) agree in both direction and magnitude. Points in the top-right or bottom-left quadrants that pull away from <code>y = x</code> by at least <code>Min |&Delta;|</code> are highlighted in <strong>purple (<code>MAGNITUDE_SHIFT</code>)</strong>: both datasets agree on sign, but one shows a notably stronger fold change or NES. Points in the top-left or bottom-right quadrants are highlighted in <strong>vermilion (<code>DIRECTIONAL_DISCORDANCE</code>)</strong>: genuine sign reversals across datasets. Adjust <code>Reference Hit FDR</code>, <code>Concordance FDR</code>, and <code>Min |&Delta;|</code> above to re-classify live.
          </div>
        </div>

        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Cross-Cell-Type Concordance Matrix</h3>
              <p class="card-subtitle">Click any heatmap tile to switch the scatter plot to that cell type and analysis pair.</p>
            </div>
            <div style="display:flex;gap:6px;align-items:center;">
              <select id="cmp-hm-source" style="padding:4px 7px;border:1px solid var(--border-strong);border-radius:5px;font-size:12px;">
                <option value="pairwise_lfc:pearson">DE log2FC — Pearson r</option>
                <option value="pairwise_lfc:spearman">DE log2FC — Spearman &rho;</option>
                <option value="pairwise_lfc:fraction_sig_same_direction">DE Shared Sig — % Same Dir</option>
                <option value="pairwise_lfc:fraction_effect_same_direction">DE Effect Hits — % Same Dir</option>
                <option value="pairwise_stat:pearson">DE stat — Pearson r</option>
                <option value="pairwise_stat:spearman">DE stat — Spearman &rho;</option>
                <option value="pairwise_nes:pearson">GSEA NES — Pearson r</option>
                <option value="pairwise_nes:spearman">GSEA NES — Spearman &rho;</option>
                <option value="pairwise_nes:fraction_pathways_same_direction">GSEA Shared Sig — % Same Dir</option>
              </select>
              <button type="button" class="btn btn-sm" id="btn-export-cmp-hm">Download SVG</button>
            </div>
          </div>
          <div class="plot-wrap">
            <div id="cmp-heatmap" class="svg-container"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Summarizes global reproducibility across every cell type and analysis pair at a glance. High positive values (deep blue/teal) indicate strong agreement; pale or negative tiles highlight cell types where subsets or statistical methods diverge and deserve closer inspection.
          </div>
        </div>
      </div>

      <div class="card">
        <div class="table-toolbar">
          <div>
            <h3 class="card-title">Wide Cross-Analysis Comparison Table</h3>
            <p class="card-subtitle" id="cmp-table-sub">Shows per-analysis effect sizes, FDRs, reference delta, and live concordance category.</p>
          </div>
          <div style="display:flex;gap:8px;align-items:center;">
            <label style="font-size:12px;color:var(--text-muted);">Rows/page
              <select id="cmp-page-size" style="margin-left:4px;padding:3px 6px;border:1px solid var(--border-strong);border-radius:4px;">
                <option value="25" selected>25</option>
                <option value="50">50</option>
                <option value="100">100</option>
              </select>
            </label>
            <button type="button" class="btn btn-sm btn-primary" id="btn-export-cmp-csv">Export Filtered CSV</button>
          </div>
        </div>
        <div class="table-scroll">
          <table class="data-table" id="cmp-table"></table>
        </div>
        <div class="pager" id="cmp-pager"></div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Recurrent Leading-Edge Genes Across Analyses</h3>
            <p class="card-subtitle">Genes repeatedly driving significant GSEA pathways (at the active GSEA FDR) across analyses for the selected cell type.</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-le-csv">Export CSV</button>
        </div>
        <div class="filter-grid" style="margin-bottom:12px;">
          <div class="field">
            <label for="le-fdr">Pathway Max FDR q-val</label>
            <input type="number" id="le-fdr" step="0.01" min="0" max="1" value="0.05">
          </div>
          <div class="field">
            <label for="le-min-analyses">Min Analyses</label>
            <input type="number" id="le-min-analyses" step="1" min="1" max="20" value="2">
          </div>
          <div class="field">
            <label for="le-min-pathways">Min Pathways</label>
            <input type="number" id="le-min-pathways" step="1" min="1" max="100" value="2">
          </div>
          <div class="field">
            <label for="le-dir">Pathway NES Direction</label>
            <select id="le-dir">
              <option value="ALL">All</option>
              <option value="UP">Enriched (NES &gt; 0)</option>
              <option value="DOWN">Depleted (NES &lt; 0)</option>
            </select>
          </div>
          <div class="field">
            <label>Housekeeping Filter</label>
            <label class="check-row"><input type="checkbox" id="le-hide-ribo" checked> Exclude ribosomal genes (RP[SL]/MRP[SL])</label>
          </div>
        </div>
        <div class="table-scroll">
          <table class="data-table" id="le-table"></table>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Leading-edge genes that recur across multiple independent analyses and multiple pathways represent core transcriptional drivers of the phenotype. Excluding ribosomal protein genes (<code>RP[SL]*</code>, <code>MRP[SL]*</code>) by default prevents translation-machinery ubiquity from overshadowing pathway-specific regulators.
        </div>
      </div>
    </div>
  </section>

  <!-- ================================================================== -->
  <!-- TAB 5: MODEL DIAGNOSTICS & INSPECTION                              -->
  <!-- ================================================================== -->
  <section id="tab-diagnostics" class="tab-panel">
    <div id="diag-unavailable" class="card empty-state" style="display:none;">
      <h3 style="margin-top:0;color:var(--text);">No Inspection / Diagnostics Artifacts Found</h3>
      <p style="max-width:680px;margin:8px auto;">
        No <code>inspection/&lt;annotation&gt;/&lt;cell_type&gt;/</code> outputs were located. If this report was generated
        from a relocated <code>DGE_compare.py</code> folder, pass <code>--dge_dirs</code> (and optionally <code>--dge_names</code>)
        pointing to the source <code>DGE_v3.py</code> directories to embed interactive PCA, sample correlation, library-size QC,
        dispersion/BCV, and Cook's distance diagnostics.
      </p>
    </div>

    <div id="diag-content">
      <div class="filter-panel">
        <div class="filter-header">
          <h2 class="filter-title">Model Diagnostics &amp; Pseudobulk Inspection Controls</h2>
          <span class="status-pill pill-neutral" id="diag-qc-badge">QC</span>
        </div>
        <div class="filter-grid">
          <div class="field">
            <label for="diag-analysis">Analysis</label>
            <select id="diag-analysis"></select>
          </div>
          <div class="field">
            <label for="diag-celltype">Cell Type</label>
            <select id="diag-celltype"></select>
          </div>
          <div class="field">
            <label for="diag-pca-color">Color PCA Points By</label>
            <select id="diag-pca-color"></select>
          </div>
          <div class="field">
            <label>PCA Sample Labels</label>
            <label class="check-row"><input type="checkbox" id="diag-pca-labels" checked> Show sample labels</label>
          </div>
        </div>
        <details class="guide-box">
          <summary>Diagnostics Guide — What to verify before trusting DE hits</summary>
          <ul>
            <li><strong>Pseudobulk PCA:</strong> Check whether PC1/PC2 separate samples cleanly by the biological contrast or are dominated by <code>donor</code>, <code>n_cells</code>, or <code>library_size</code>.</li>
            <li><strong>Sample-Sample Correlation Heatmap:</strong> Look for low-correlation stripes indicating degraded, mislabeled, or outlier pseudobulk samples.</li>
            <li><strong>Library Size &amp; Normalization Factors:</strong> Check whether one contrast group systematically has much higher total counts (depth confounding).</li>
            <li><strong>Dispersion / BCV &amp; Cook's Distance:</strong> Verify smooth mean-dispersion shrinkage and check whether a single sample drives extreme Cook's distances.</li>
          </ul>
        </details>
      </div>

      <div class="grid-2">
        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Interactive Pseudobulk PCA</h3>
              <p class="card-subtitle" id="diag-pca-sub">Top highly variable normalized genes</p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-pca-svg">Download SVG</button>
          </div>
          <div class="plot-wrap">
            <div id="diag-pca-plot" class="svg-container"></div>
            <div class="legend-bar" id="diag-pca-legend"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Switch the <em>Color PCA Points By</em> dropdown between the contrast variable, <code>donor</code>, <code>n_cells</code>, and <code>library_size</code>. Strong donor clustering is expected in paired designs (and handled by including <code>donor</code> in the model formula), whereas strong alignment of PC1 with <code>library_size</code> or <code>n_cells</code> warns of technical depth effects.
          </div>
        </div>

        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Sample-Sample Correlation Heatmap</h3>
              <p class="card-subtitle">Pairwise Pearson correlation across top HVGs</p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-corr-svg">Download SVG</button>
          </div>
          <div class="plot-wrap">
            <div id="diag-corr-plot" class="svg-container"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Pseudobulk replicates of the same cell type normally show high pairwise correlations (often <code>r &gt; 0.85</code>). An isolated pale/blue row or column marks an anomalous sample whose counts or cell-type purity should be inspected in the Sample QC table below.
          </div>
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Library Size &amp; Model Normalization Factors by Sample</h3>
            <p class="card-subtitle">Colored by contrast group to expose systematic depth imbalance</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-lib-svg">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="diag-lib-plot" class="svg-container"></div>
          <div class="legend-bar" id="diag-lib-legend"></div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> In well-balanced pseudobulk experiments, library sizes and DESeq2 size factors (or edgeR normalization factors) interleave across contrast groups. If nearly all samples from one condition sit at the top or bottom of the library-size bars, differential power and dropout rates may confound DE results.
        </div>
      </div>

      <div class="grid-2" id="diag-model-grid">
        <div class="card" id="diag-disp-card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Interactive Dispersion / BCV Fit</h3>
              <p class="card-subtitle" id="diag-disp-sub">Hover over points or trend curve for metrics; click a gene to open in DE tab</p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-disp-png">Download PNG</button>
          </div>
          <div style="display:flex;flex-wrap:wrap;align-items:center;gap:10px;margin-bottom:8px;">
            <input type="text" id="diag-disp-search" placeholder="Highlight gene (comma-separated)..." style="max-width:240px;padding:4px 8px;font-size:12px;">
            <label class="check-row" id="diag-disp-gw-wrap" style="font-size:12px;"><input type="checkbox" id="diag-disp-show-gw" checked> Show gene-wise points</label>
          </div>
          <div id="diag-disp-empty" class="empty-state" style="display:none;"></div>
          <div id="diag-disp-wrap" class="plot-wrap">
            <div class="canvas-wrap"><canvas id="diag-disp-canvas"></canvas></div>
            <div class="legend-bar" id="diag-disp-legend"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> For PyDESeq2, final (blue) dispersions should shrink smoothly from gene-wise (grey) estimates toward the red fitted trend curve across mean counts, with only a modest fraction of high-variance outliers (amber ring) kept unshrunk. For edgeR, tagwise BCV points (blue) should track the red trended BCV curve smoothly around the dashed common BCV line; typical pseudobulk BCV ranges around <code>0.1–0.4</code>. Hover over any gene or the red trend curve for detailed fit metrics and linked DE statistics; click a gene to inspect it in the DE tab.
          </div>
        </div>

        <div class="card" id="diag-cooks-card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Interactive Cook's Distance by Sample</h3>
              <p class="card-subtitle" id="diag-cooks-sub">PyDESeq2 sample influence diagnostic — hover over samples for quantiles &amp; top genes</p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-cooks-svg">Download SVG</button>
          </div>
          <div class="plot-wrap">
            <div id="diag-cooks-plot" class="svg-container"></div>
            <div class="legend-bar" id="diag-cooks-legend"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Cook's distance measures how strongly each sample pulls fitted gene-level coefficients. Samples with markedly elevated medians, Q99 diamonds, or <code>D &gt; 1</code> / <code>D &gt; 5</code> gene counts relative to peers may represent biological outliers or sample-prep artifacts that disproportionately drive DE calls. Hover over any sample column to inspect exact quantiles and top influential genes. (Not applicable to edgeR quasi-likelihood runs.)
          </div>
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Sample-Level QC Metrics</h3>
            <p class="card-subtitle">From <code>sample_qc.csv</code> — click headers to sort</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-sqc-csv">Export CSV</button>
        </div>
        <div class="table-scroll">
          <table class="data-table" id="diag-sqc-table"></table>
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Full Automated Diagnostics Log (<code>diagnostics.txt</code>)</h3>
            <p class="card-subtitle">Raw model QC summary, depth balance tests, and multiplicity caveats</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-copy-diag">Copy Text</button>
        </div>
        <pre id="diag-txt" class="diag-text"></pre>
      </div>
    </div>
  </section>
</main>

<div id="tooltip"></div>
"""


def build_javascript():
    """
    Return the self-contained vanilla ES6 JavaScript workbench engine embedded
    at the bottom of the HTML document.

    Why:
        Using zero external JS libraries guarantees the report works completely
        offline via `file://` forever (no broken CDN URLs or version drift).
        Using HTML5 HiDPI Canvas for dense gene/pathway scatter plots keeps
        20,000-gene volcano/MA/concordance filtering responsive at 60 FPS,
        while crisp vector SVG is used for bar charts, lollipop plots, PCA,
        and heatmaps.
    """
    return r"""
(function() {
  "use strict";

  // -------------------------------------------------------------------------
  // 1. Load embedded JSON payload & shared constants
  // -------------------------------------------------------------------------
  const DATA = JSON.parse(document.getElementById("dge-data").textContent);
  const META = DATA.meta;
  const DEFAULTS = META.defaults || {};

  // Okabe-Ito colorblind-safe palette for categorical series (PCA, groups, etc.)
  const PALETTE = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7",
    "#E69F00", "#56B4E9", "#000000", "#8c564b",
    "#332288", "#117733", "#882255", "#44AA99"
  ];
  const COLORS = {
    up: "#D55E00",
    down: "#0072B2",
    ok: "#009E73",
    purple: "#9b4d96",
    gold: "#E69F00",
    slate: "#cbd5e1",
    text: "#14213d",
    muted: "#52627a",
    grid: "#e6ecf3",
    axis: "#94a3b8"
  };

  const RIBO_RE = /^(RP[SL]\d|MRP[SL])/i;

  // Global mutable UI state
  const STATE = {
    activeTab: "overview",
    pinnedGenes: new Set(),
    ovSort: { col: "cell_type", asc: true },
    deSort: { col: "FDR", asc: true },
    dePage: 1,
    dePageSize: 25,
    gseaSort: { col: "FDR q-val", asc: true },
    gseaPage: 1,
    gseaPageSize: 25,
    cmpSort: { col: "ref_fdr", asc: true },
    cmpPage: 1,
    cmpPageSize: 25,
    sqcSort: { col: "cooks_q99", asc: false },
    leSort: { col: "n_analyses", asc: false },
    cntSort: { col: "total_cells", asc: false },
    // Cache unpacked arrays so repeated filter tweaks stay instant
    deCache: {},
    gseaCache: {},
    summaryRows: []
  };

  // -------------------------------------------------------------------------
  // 2. General formatting, statistical, and DOM helpers
  // -------------------------------------------------------------------------
  function escHtml(s) {
    if (s === null || s === undefined) return "";
    return String(s)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;")
      .replace(/'/g, "&#39;");
  }

  function isFiniteNum(v) {
    return typeof v === "number" && Number.isFinite(v);
  }

  function numVal(v) {
    if (v === null || v === undefined || v === "") return NaN;
    const n = Number(v);
    return Number.isFinite(n) ? n : NaN;
  }

  function finiteOr(v, fallback) {
    const n = numVal(v);
    return Number.isFinite(n) ? n : fallback;
  }

  function fmtNum(v, digits = 3) {
    if (!isFiniteNum(v)) return "—";
    return v.toFixed(digits);
  }

  function fmtInt(v) {
    if (!isFiniteNum(v)) return "—";
    return Math.round(v).toLocaleString();
  }

  function fmtP(v) {
    if (!isFiniteNum(v)) return "—";
    if (v === 0) return "< 1e-300";
    if (v < 0.001) return v.toExponential(2);
    return v.toFixed(4);
  }

  function parseTagPct(raw) {
    if (raw === null || raw === undefined) return NaN;
    const s = String(raw).replace("%", "").trim();
    const n = Number(s);
    return Number.isFinite(n) ? n : NaN;
  }

  function isRibosomal(gene) {
    return RIBO_RE.test(String(gene || ""));
  }

  function ctLabel(ctSafe) {
    return (META.cell_type_labels && META.cell_type_labels[ctSafe]) || ctSafe;
  }

  function unpackTable(tbl) {
    if (!tbl || !Array.isArray(tbl.columns) || !Array.isArray(tbl.rows)) return [];
    const cols = tbl.columns;
    return tbl.rows.map(row => {
      const obj = {};
      for (let i = 0; i < cols.length; i++) obj[cols[i]] = row[i];
      return obj;
    });
  }

  function getDeRows(analysis, cellSafe) {
    const key = analysis + "||" + cellSafe;
    if (!STATE.deCache[key]) {
      const tbl = (DATA.de && DATA.de[analysis] && DATA.de[analysis][cellSafe]) || null;
      STATE.deCache[key] = unpackTable(tbl);
    }
    return STATE.deCache[key];
  }

  function getGseaRows(analysis, cellSafe, geneSet) {
    const key = analysis + "||" + cellSafe + "||" + geneSet;
    if (!STATE.gseaCache[key]) {
      const perCt = (DATA.gsea && DATA.gsea[analysis] && DATA.gsea[analysis][cellSafe]) || {};
      let out = [];
      if (geneSet === "__ALL__") {
        for (const gs of Object.keys(perCt)) {
          const rows = unpackTable(perCt[gs]);
          for (const r of rows) {
            r.gene_set = gs;
            out.push(r);
          }
        }
      } else if (perCt[geneSet]) {
        const rows = unpackTable(perCt[geneSet]);
        for (const r of rows) {
          r.gene_set = geneSet;
          out.push(r);
        }
      }
      STATE.gseaCache[key] = out;
    }
    return STATE.gseaCache[key];
  }

  function parseSearchTerms(raw) {
    if (!raw) return [];
    return raw
      .split(/[\s,;]+/)
      .map(s => s.trim().toLowerCase())
      .filter(Boolean);
  }

  function matchesSearch(text, terms) {
    if (!terms.length) return false;
    const hay = String(text || "").toLowerCase();
    for (const t of terms) {
      if (hay.includes(t)) return true;
    }
    return false;
  }

  function sortRows(rows, col, asc) {
    const dir = asc ? 1 : -1;
    return rows.slice().sort((a, b) => {
      const va = a[col];
      const vb = b[col];
      const na = isFiniteNum(va) ? va : (va === null || va === undefined || va === "" ? NaN : Number(va));
      const nb = isFiniteNum(vb) ? vb : (vb === null || vb === undefined || vb === "" ? NaN : Number(vb));
      const aMiss = va === null || va === undefined || va === "";
      const bMiss = vb === null || vb === undefined || vb === "";
      if (aMiss && bMiss) return 0;
      if (aMiss) return 1;
      if (bMiss) return -1;
      if (Number.isFinite(na) && Number.isFinite(nb)) {
        return na === nb ? 0 : (na < nb ? -dir : dir);
      }
      return String(va).localeCompare(String(vb)) * dir;
    });
  }

  function pearsonCorr(xs, ys) {
    const n = xs.length;
    if (n < 3) return NaN;
    let sx = 0, sy = 0;
    for (let i = 0; i < n; i++) { sx += xs[i]; sy += ys[i]; }
    const mx = sx / n, my = sy / n;
    let num = 0, dx2 = 0, dy2 = 0;
    for (let i = 0; i < n; i++) {
      const dx = xs[i] - mx, dy = ys[i] - my;
      num += dx * dy;
      dx2 += dx * dx;
      dy2 += dy * dy;
    }
    if (dx2 === 0 || dy2 === 0) return NaN;
    return num / Math.sqrt(dx2 * dy2);
  }

  function rankArray(arr) {
    const idx = arr.map((v, i) => ({ v, i })).sort((a, b) => a.v - b.v);
    const ranks = new Array(arr.length);
    let i = 0;
    while (i < idx.length) {
      let j = i;
      while (j + 1 < idx.length && idx[j + 1].v === idx[i].v) j++;
      const avg = (i + j) / 2 + 1;
      for (let k = i; k <= j; k++) ranks[idx[k].i] = avg;
      i = j + 1;
    }
    return ranks;
  }

  function spearmanCorr(xs, ys) {
    if (xs.length < 3) return NaN;
    return pearsonCorr(rankArray(xs), rankArray(ys));
  }

  function niceTicks(minVal, maxVal, count = 5) {
    if (!Number.isFinite(minVal) || !Number.isFinite(maxVal)) return [0];
    if (minVal === maxVal) return [minVal];
    const range = maxVal - minVal;
    const rawStep = range / Math.max(1, count);
    const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
    const norm = rawStep / mag;
    let step = mag;
    if (norm >= 5) step = 5 * mag;
    else if (norm >= 2) step = 2 * mag;
    const start = Math.ceil(minVal / step) * step;
    const ticks = [];
    for (let v = start; v <= maxVal + step * 1e-6; v += step) {
      ticks.push(Math.abs(v) < step * 1e-9 ? 0 : Number(v.toPrecision(6)));
      if (ticks.length > 20) break;
    }
    return ticks.length ? ticks : [minVal, maxVal];
  }

  function fmtSig(v, sig = 3) {
    if (!isFiniteNum(v)) return "—";
    if (v === 0) return "0";
    const av = Math.abs(v);
    if (av < 1e-3 || av >= 1e5) return v.toExponential(Math.max(1, sig - 1));
    return String(Number(v.toPrecision(sig)));
  }

  function fmtLogTick(exp) {
    const val = Math.pow(10, exp);
    const isInt = Math.abs(exp - Math.round(exp)) < 1e-6;
    if (isInt) {
      const e = Math.round(exp);
      if (e >= 6) return `${Math.pow(10, e - 6)}M`;
      if (e >= 3) return `${Math.pow(10, e - 3)}k`;
      if (e >= 0) return String(Math.pow(10, e));
      if (e >= -3) return val.toFixed(-e);
      return `1e${e}`;
    }
    return fmtSig(val, 2);
  }

  function log10DecadeTicks(minExp, maxExp) {
    if (!Number.isFinite(minExp) || !Number.isFinite(maxExp)) return [];
    const span = maxExp - minExp;
    const ticks = [];
    const step = span < 2.2 ? 0.5 : 1;
    const start = Math.ceil(minExp / step) * step;
    for (let e = start; e <= maxExp + 1e-6; e += step) {
      const rounded = Math.round(e * 100) / 100;
      ticks.push({ exp: rounded, label: fmtLogTick(rounded) });
      if (ticks.length > 16) break;
    }
    if (!ticks.length) {
      ticks.push({ exp: minExp, label: fmtLogTick(minExp) });
      ticks.push({ exp: maxExp, label: fmtLogTick(maxExp) });
    }
    return ticks;
  }

  // Tooltip controls
  const tooltipEl = document.getElementById("tooltip");
  function showTooltip(evt, title, pairs) {
    let html = `<div class="tt-title">${escHtml(title)}</div>`;
    for (const [k, v] of pairs) {
      html += `<div class="tt-row"><span class="tt-k">${escHtml(k)}</span><span class="tt-v">${escHtml(v)}</span></div>`;
    }
    tooltipEl.innerHTML = html;
    tooltipEl.style.display = "block";
    const pad = 14;
    const w = tooltipEl.offsetWidth || 240;
    const h = tooltipEl.offsetHeight || 120;
    let left = evt.clientX + pad;
    let top = evt.clientY + pad;
    if (left + w > window.innerWidth - 10) left = evt.clientX - w - pad;
    if (top + h > window.innerHeight - 10) top = evt.clientY - h - pad;
    tooltipEl.style.left = Math.max(8, left) + "px";
    tooltipEl.style.top = Math.max(8, top) + "px";
  }
  function hideTooltip() {
    tooltipEl.style.display = "none";
  }

  // Export helpers (CSV, PNG, SVG)
  function downloadBlob(blob, filename) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function exportCsv(rows, columns, filename) {
    const escCell = val => {
      if (val === null || val === undefined) return "";
      const s = String(val);
      return /[",\n\r]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
    };
    const lines = [columns.map(escCell).join(",")];
    for (const r of rows) {
      lines.push(columns.map(c => escCell(r[c])).join(","));
    }
    downloadBlob(new Blob([lines.join("\n")], { type: "text/csv;charset=utf-8;" }), filename);
  }

  function exportCanvasPng(canvasId, filename) {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return;
    canvas.toBlob(blob => {
      if (blob) downloadBlob(blob, filename);
    }, "image/png");
  }

  function exportSvg(containerId, filename) {
    const svg = document.querySelector("#" + containerId + " svg");
    if (!svg) return;
    const xml = new XMLSerializer().serializeToString(svg);
    downloadBlob(new Blob([xml], { type: "image/svg+xml;charset=utf-8;" }), filename);
  }

  function fillSelect(selectEl, items, selectedVal) {
    selectEl.innerHTML = "";
    for (const item of items) {
      const opt = document.createElement("option");
      if (typeof item === "string") {
        opt.value = item;
        opt.textContent = item;
      } else {
        opt.value = item.value;
        opt.textContent = item.label;
      }
      selectEl.appendChild(opt);
    }
    if (selectedVal !== undefined && Array.from(selectEl.options).some(o => o.value === selectedVal)) {
      selectEl.value = selectedVal;
    }
  }

  function qcBadgeHtml(status) {
    const s = String(status || "—").toUpperCase();
    if (s === "OK") return `<span class="status-pill pill-ok">OK</span>`;
    if (s === "CHECK") return `<span class="status-pill pill-check">CHECK</span>`;
    if (s === "REVIEW" || s === "ERROR") return `<span class="status-pill pill-review">${escHtml(s)}</span>`;
    return `<span class="status-pill pill-neutral">${escHtml(s)}</span>`;
  }

  function categoryBadgeHtml(cat) {
    if (cat === "REFERENCE_HIT_CONCORDANT") return `<span class="status-pill pill-ok">REFERENCE_HIT_CONCORDANT</span>`;
    if (cat === "MAGNITUDE_SHIFT") return `<span class="status-pill pill-purple">MAGNITUDE_SHIFT</span>`;
    if (cat === "DIRECTIONAL_DISCORDANCE") return `<span class="status-pill pill-up">DIRECTIONAL_DISCORDANCE</span>`;
    if (cat === "SUPPORTED_SUBSET_HIT") return `<span class="status-pill pill-down">SUPPORTED_SUBSET_HIT</span>`;
    if (cat === "POTENTIAL_SUBSET_SPECIFIC") return `<span class="status-pill pill-check">POTENTIAL_SUBSET_SPECIFIC</span>`;
    return `<span class="status-pill pill-neutral">OTHER</span>`;
  }

  // -------------------------------------------------------------------------
  // 3. Reusable HiDPI Interactive Canvas Scatter Engine
  // -------------------------------------------------------------------------
  const canvasRegistry = {};

  function renderScatterCanvas(canvasId, cfg) {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const rect = canvas.getBoundingClientRect();
    const cssW = Math.max(320, rect.width || 620);
    const cssH = Math.max(300, rect.height || 410);
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, cssW, cssH);

    const pad = { top: 20, right: 24, bottom: 48, left: 62 };
    const plotW = cssW - pad.left - pad.right;
    const plotH = cssH - pad.top - pad.bottom;

    const pts = cfg.points || [];
    if (!pts.length) {
      ctx.fillStyle = COLORS.muted;
      ctx.font = "13px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText(cfg.emptyMessage || "No finite data points available for this selection.", cssW / 2, cssH / 2);
      canvasRegistry[canvasId] = { pts: [], cfg };
      return;
    }

    let xMin = Infinity, xMax = -Infinity, yMin = Infinity, yMax = -Infinity;
    for (const p of pts) {
      if (p.x < xMin) xMin = p.x;
      if (p.x > xMax) xMax = p.x;
      if (p.y < yMin) yMin = p.y;
      if (p.y > yMax) yMax = p.y;
    }
    if (cfg.symmetricX) {
      const m = Math.max(Math.abs(xMin), Math.abs(xMax), 1);
      xMin = -m;
      xMax = m;
    }
    if (cfg.symmetricXY) {
      const m = Math.max(Math.abs(xMin), Math.abs(xMax), Math.abs(yMin), Math.abs(yMax), 1);
      xMin = -m; xMax = m; yMin = -m; yMax = m;
    }
    if (cfg.yFloor !== undefined) yMin = Math.min(yMin, cfg.yFloor);
    const xSpan = (xMax - xMin) || 1;
    const ySpan = (yMax - yMin) || 1;
    xMin -= xSpan * 0.05; xMax += xSpan * 0.05;
    yMin -= ySpan * (cfg.yFloor !== undefined ? 0.02 : 0.05);
    yMax += ySpan * 0.08;

    const sx = x => pad.left + ((x - xMin) / (xMax - xMin)) * plotW;
    const sy = y => pad.top + plotH - ((y - yMin) / (yMax - yMin)) * plotH;

    // Gridlines and axes
    const xTicks = niceTicks(xMin, xMax, 6);
    const yTicks = niceTicks(yMin, yMax, 5);

    ctx.strokeStyle = COLORS.grid;
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (const xt of xTicks) {
      const px = sx(xt);
      if (px >= pad.left && px <= pad.left + plotW) {
        ctx.moveTo(px, pad.top);
        ctx.lineTo(px, pad.top + plotH);
      }
    }
    for (const yt of yTicks) {
      const py = sy(yt);
      if (py >= pad.top && py <= pad.top + plotH) {
        ctx.moveTo(pad.left, py);
        ctx.lineTo(pad.left + plotW, py);
      }
    }
    ctx.stroke();

    // Reference lines (zero lines, thresholds, identity y=x)
    ctx.save();
    ctx.beginPath();
    ctx.rect(pad.left, pad.top, plotW, plotH);
    ctx.clip();

    if (cfg.vLines) {
      for (const vl of cfg.vLines) {
        if (!isFiniteNum(vl.val)) continue;
        const px = sx(vl.val);
        ctx.save();
        ctx.strokeStyle = vl.color || "#64748b";
        ctx.lineWidth = vl.width || 1.1;
        if (vl.dash) ctx.setLineDash(vl.dash);
        ctx.beginPath();
        ctx.moveTo(px, pad.top);
        ctx.lineTo(px, pad.top + plotH);
        ctx.stroke();
        ctx.restore();
      }
    }
    if (cfg.hLines) {
      for (const hl of cfg.hLines) {
        if (!isFiniteNum(hl.val)) continue;
        const py = sy(hl.val);
        ctx.save();
        ctx.strokeStyle = hl.color || "#64748b";
        ctx.lineWidth = hl.width || 1.1;
        if (hl.dash) ctx.setLineDash(hl.dash);
        ctx.beginPath();
        ctx.moveTo(pad.left, py);
        ctx.lineTo(pad.left + plotW, py);
        ctx.stroke();
        ctx.restore();
      }
    }
    if (cfg.diagonalLine) {
      const lo = Math.max(xMin, yMin);
      const hi = Math.min(xMax, yMax);
      ctx.save();
      ctx.strokeStyle = "#475569";
      ctx.lineWidth = 1.2;
      ctx.setLineDash([5, 4]);
      ctx.beginPath();
      ctx.moveTo(sx(lo), sy(lo));
      ctx.lineTo(sx(hi), sy(hi));
      ctx.stroke();
      ctx.restore();
    }

    // Draw points layered by z-order (background grey first, highlights last)
    const ordered = pts.slice().sort((a, b) => (a.z || 0) - (b.z || 0));
    const projected = [];
    for (const p of ordered) {
      const px = sx(p.x);
      const py = sy(p.y);
      const r = p.r || 2.8;
      ctx.globalAlpha = p.alpha !== undefined ? p.alpha : 0.78;
      ctx.fillStyle = p.color || COLORS.slate;
      ctx.beginPath();
      ctx.arc(px, py, r, 0, Math.PI * 2);
      ctx.fill();
      if (p.highlight) {
        ctx.globalAlpha = 1.0;
        ctx.strokeStyle = COLORS.gold;
        ctx.lineWidth = 2.2;
        ctx.beginPath();
        ctx.arc(px, py, r + 2.5, 0, Math.PI * 2);
        ctx.stroke();
      }
      projected.push({ px, py, r, data: p });
    }
    ctx.globalAlpha = 1.0;

    // Simple collision-avoided labels for highlighted + top labeled points
    const toLabel = ordered
      .filter(p => p.highlight || p.labelPriority > 0)
      .sort((a, b) => (b.highlight ? 1 : 0) - (a.highlight ? 1 : 0) || (b.labelPriority || 0) - (a.labelPriority || 0));

    const placedBoxes = [];
    ctx.font = "600 11px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textBaseline = "middle";
    let labelCount = 0;
    const maxLabels = (cfg.maxLabels || 12) + ordered.filter(p => p.highlight).length;

    for (const p of toLabel) {
      if (labelCount >= maxLabels && !p.highlight) break;
      const text = String(p.label || "");
      if (!text) continue;
      const px = sx(p.x);
      const py = sy(p.y);
      const tw = ctx.measureText(text).width + 6;
      const th = 14;
      const lx = px + tw + 8 > pad.left + plotW ? px - tw - 6 : px + 7;
      const ly = Math.max(pad.top + 8, Math.min(pad.top + plotH - 8, py - 6));
      const box = { x1: lx - 2, y1: ly - th / 2, x2: lx + tw, y2: ly + th / 2 };

      let collides = false;
      if (!p.highlight) {
        for (const b of placedBoxes) {
          if (!(box.x2 < b.x1 || box.x1 > b.x2 || box.y2 < b.y1 || box.y1 > b.y2)) {
            collides = true;
            break;
          }
        }
      }
      if (collides) continue;
      placedBoxes.push(box);
      labelCount++;

      // Subtle pill backdrop for readability over dense clusters
      ctx.fillStyle = p.highlight ? "rgba(255, 248, 225, 0.94)" : "rgba(255, 255, 255, 0.86)";
      ctx.fillRect(box.x1, box.y1, box.x2 - box.x1, box.y2 - box.y1);
      if (p.highlight) {
        ctx.strokeStyle = COLORS.gold;
        ctx.lineWidth = 1;
        ctx.strokeRect(box.x1, box.y1, box.x2 - box.x1, box.y2 - box.y1);
      }
      ctx.fillStyle = COLORS.text;
      ctx.textAlign = "left";
      ctx.fillText(text, lx + 1, ly);
    }
    ctx.restore();

    // Axis frame
    ctx.strokeStyle = COLORS.axis;
    ctx.lineWidth = 1;
    ctx.strokeRect(pad.left, pad.top, plotW, plotH);

    // Tick labels
    ctx.fillStyle = COLORS.muted;
    ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    for (const xt of xTicks) {
      const px = sx(xt);
      if (px >= pad.left - 2 && px <= pad.left + plotW + 2) {
        ctx.fillText(String(xt), px, pad.top + plotH + 6);
      }
    }
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    for (const yt of yTicks) {
      const py = sy(yt);
      if (py >= pad.top - 2 && py <= pad.top + plotH + 2) {
        ctx.fillText(String(yt), pad.left - 7, py);
      }
    }

    // Axis titles
    ctx.fillStyle = COLORS.text;
    ctx.font = "600 12px -apple-system, BlinkMacSystemFont, sans-serif";
    ctx.textAlign = "center";
    ctx.textBaseline = "bottom";
    ctx.fillText(cfg.xLabel || "", pad.left + plotW / 2, cssH - 6);

    ctx.save();
    ctx.translate(16, pad.top + plotH / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    ctx.fillText(cfg.yLabel || "", 0, 0);
    ctx.restore();

    canvasRegistry[canvasId] = { pts: projected, cfg };

    // Attach mouse listeners once per canvas
    if (!canvas.dataset.bound) {
      canvas.dataset.bound = "1";
      canvas.addEventListener("mousemove", evt => {
        const reg = canvasRegistry[canvasId];
        if (!reg || !reg.pts.length) { hideTooltip(); return; }
        const r = canvas.getBoundingClientRect();
        const mx = evt.clientX - r.left;
        const my = evt.clientY - r.top;
        let best = null, bestD2 = 144; // 12px hit radius
        // Search backwards so foreground (higher z-order) points win ties
        for (let i = reg.pts.length - 1; i >= 0; i--) {
          const pt = reg.pts[i];
          const dx = pt.px - mx, dy = pt.py - my;
          const d2 = dx * dx + dy * dy;
          if (d2 < bestD2) {
            bestD2 = d2;
            best = pt;
          }
        }
        if (best && reg.cfg.tooltipFn) {
          const tt = reg.cfg.tooltipFn(best.data);
          showTooltip(evt, tt.title, tt.rows);
        } else {
          hideTooltip();
        }
      });
      canvas.addEventListener("mouseleave", hideTooltip);
      canvas.addEventListener("click", evt => {
        const reg = canvasRegistry[canvasId];
        if (!reg || !reg.pts.length || !reg.cfg.onClickPoint) return;
        const r = canvas.getBoundingClientRect();
        const mx = evt.clientX - r.left;
        const my = evt.clientY - r.top;
        let best = null, bestD2 = 144;
        for (let i = reg.pts.length - 1; i >= 0; i--) {
          const pt = reg.pts[i];
          const dx = pt.px - mx, dy = pt.py - my;
          const d2 = dx * dx + dy * dy;
          if (d2 < bestD2) { bestD2 = d2; best = pt; }
        }
        if (best) reg.cfg.onClickPoint(best.data);
      });
    }
  }

  // -------------------------------------------------------------------------
  // 4. TAB 1: Overview & QC
  // -------------------------------------------------------------------------
  function initOverview() {
    STATE.summaryRows = unpackTable(DATA.summary);
    const analyses = META.analyses || [];
    fillSelect(
      document.getElementById("ov-analysis"),
      analyses.map(a => ({ value: a, label: a })),
      META.reference_analysis || analyses[0]
    );
    document.getElementById("ov-fdr").value = DEFAULTS.fdr ?? 0.05;
    document.getElementById("ov-lfc").value = DEFAULTS.min_log2fc ?? 0.5;
    document.getElementById("ov-gsea-fdr").value = DEFAULTS.gsea_fdr ?? 0.05;

    for (const id of ["ov-analysis", "ov-qc", "ov-fdr", "ov-lfc", "ov-gsea-fdr", "ov-search"]) {
      document.getElementById(id).addEventListener("input", renderOverview);
      document.getElementById(id).addEventListener("change", renderOverview);
    }
    document.getElementById("ov-reset").addEventListener("click", () => {
      document.getElementById("ov-qc").value = "ALL";
      document.getElementById("ov-fdr").value = DEFAULTS.fdr ?? 0.05;
      document.getElementById("ov-lfc").value = DEFAULTS.min_log2fc ?? 0.5;
      document.getElementById("ov-gsea-fdr").value = DEFAULTS.gsea_fdr ?? 0.05;
      document.getElementById("ov-search").value = "";
      renderOverview();
    });
    document.getElementById("btn-export-ov-de-svg").addEventListener("click", () => exportSvg("ov-de-chart", "overview_de_by_celltype.svg"));
    document.getElementById("btn-export-ov-gsea-svg").addEventListener("click", () => exportSvg("ov-gsea-chart", "overview_gsea_by_celltype.svg"));

    renderManifestDetails();
    renderOverview();
  }

  function renderManifestDetails() {
    const el = document.getElementById("ov-manifest-content");
    const blocks = [];
    if (DATA.comparison_manifest) {
      blocks.push(`<h4 style="margin:0 0 6px;">Comparison Manifest</h4><pre class="diag-text">${escHtml(JSON.stringify(DATA.comparison_manifest, null, 2))}</pre>`);
    }
    const manifests = DATA.manifests || {};
    for (const [name, m] of Object.entries(manifests)) {
      blocks.push(`<h4 style="margin:12px 0 6px;">Run Manifest — ${escHtml(name)}</h4><pre class="diag-text">${escHtml(JSON.stringify(m, null, 2))}</pre>`);
    }
    el.innerHTML = blocks.length ? blocks.join("") : `<p style="color:var(--text-muted);margin:0;">No run_manifest.json metadata was found in the input directory.</p>`;
  }

  function computeLiveCounts(analysis, maxFdr, minLfc, gseaFdr) {
    const deMap = {};
    const gseaMap = {};
    for (const ct of META.cell_types || []) {
      const genes = getDeRows(analysis, ct);
      let up = 0, down = 0, tested = 0;
      for (const g of genes) {
        if (isFiniteNum(g.FDR)) tested++;
        if (isFiniteNum(g.FDR) && g.FDR <= maxFdr && isFiniteNum(g.log2FoldChange) && Math.abs(g.log2FoldChange) >= minLfc) {
          if (g.log2FoldChange > 0) up++;
          else if (g.log2FoldChange < 0) down++;
        }
      }
      deMap[ct] = { up, down, total: up + down, tested };

      const paths = getGseaRows(analysis, ct, "__ALL__");
      let pUp = 0, pDown = 0;
      for (const p of paths) {
        const q = p["FDR q-val"];
        if (isFiniteNum(q) && q <= gseaFdr && isFiniteNum(p.NES)) {
          if (p.NES > 0) pUp++;
          else if (p.NES < 0) pDown++;
        }
      }
      gseaMap[ct] = { up: pUp, down: pDown, total: pUp + pDown };
    }
    return { deMap, gseaMap };
  }

  function renderOverview() {
    const analysis = document.getElementById("ov-analysis").value;
    const qcFilter = document.getElementById("ov-qc").value;
    const maxFdr = Math.max(0, Math.min(1, finiteOr(document.getElementById("ov-fdr").value, 0.05)));
    const minLfc = Math.max(0, finiteOr(document.getElementById("ov-lfc").value, 0));
    const gseaFdr = Math.max(0, Math.min(1, finiteOr(document.getElementById("ov-gsea-fdr").value, 0.05)));
    const search = document.getElementById("ov-search").value.trim().toLowerCase();

    const { deMap, gseaMap } = computeLiveCounts(analysis, maxFdr, minLfc, gseaFdr);

    // Build enriched rows for this analysis (merging summary rows + live counts)
    const rawRows = STATE.summaryRows.filter(r => {
      const rAnalysis = r.analysis ?? r.analysis_dir ?? r.analysis_name;
      return !rAnalysis || String(rAnalysis) === analysis;
    });
    const byCt = {};
    for (const r of rawRows) {
      const ctSafe = r.cell_type_safe || String(r.cell_type || "");
      byCt[ctSafe] = r;
    }

    const enriched = (META.cell_types || []).map(ctSafe => {
      const s = byCt[ctSafe] || {};
      const de = deMap[ctSafe] || { up: 0, down: 0, total: 0, tested: 0 };
      const gs = gseaMap[ctSafe] || { up: 0, down: 0, total: 0 };
      return Object.assign({}, s, {
        cell_type_safe: ctSafe,
        cell_type: s.cell_type || ctLabel(ctSafe),
        live_de_total: de.total,
        live_de_up: de.up,
        live_de_down: de.down,
        live_gsea_total: gs.total,
        live_gsea_up: gs.up,
        live_gsea_down: gs.down,
        qc_status: s.qc_status || "—"
      });
    });

    const filtered = enriched.filter(r => {
      if (qcFilter !== "ALL" && String(r.qc_status).toUpperCase() !== qcFilter) return false;
      if (search && !String(r.cell_type).toLowerCase().includes(search)) return false;
      return true;
    });

    // Update tab badge & KPIs
    document.getElementById("badge-overview").textContent = String(enriched.length);
    const totalDe = filtered.reduce((s, r) => s + r.live_de_total, 0);
    const totalUp = filtered.reduce((s, r) => s + r.live_de_up, 0);
    const totalDown = filtered.reduce((s, r) => s + r.live_de_down, 0);
    const totalGsea = filtered.reduce((s, r) => s + r.live_gsea_total, 0);
    const nOk = filtered.filter(r => String(r.qc_status).toUpperCase() === "OK").length;
    const nCheck = filtered.filter(r => String(r.qc_status).toUpperCase() === "CHECK").length;
    const nReview = filtered.filter(r => String(r.qc_status).toUpperCase() === "REVIEW").length;
    const nConf = filtered.filter(r => r.contrast_depth_confounded === true || String(r.contrast_depth_confounded).toLowerCase() === "true").length;

    document.getElementById("ov-kpis").innerHTML = `
      <div class="kpi-card">
        <div class="kpi-label">Cell Types Shown</div>
        <div class="kpi-value">${filtered.length} <span style="font-size:14px;color:var(--text-muted);font-weight:500;">/ ${enriched.length}</span></div>
        <div class="kpi-sub">Analysis: ${escHtml(analysis)}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Active DE Hits</div>
        <div class="kpi-value">${totalDe.toLocaleString()}</div>
        <div class="kpi-sub"><span style="color:var(--up);font-weight:600;">▲ ${totalUp.toLocaleString()} up</span> · <span style="color:var(--down);font-weight:600;">▼ ${totalDown.toLocaleString()} down</span> (FDR ≤ ${maxFdr}, |log2FC| ≥ ${minLfc})</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Active GSEA Pathways</div>
        <div class="kpi-value">${totalGsea.toLocaleString()}</div>
        <div class="kpi-sub">Across ${(META.gene_sets || []).length} gene-set collection(s) at FDR ≤ ${gseaFdr}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">QC Triage Status</div>
        <div class="kpi-value" style="font-size:19px;">
          <span class="status-pill pill-ok">OK: ${nOk}</span>
          <span class="status-pill pill-check">CHECK: ${nCheck}</span>
          <span class="status-pill pill-review">REVIEW: ${nReview}</span>
        </div>
        <div class="kpi-sub">${nConf > 0 ? `<strong style="color:var(--danger);">⚠ ${nConf} depth-confounded cell type(s)</strong>` : "No contrast depth-confounding alerts"}</div>
      </div>
    `;

    document.getElementById("ov-de-chart-sub").textContent =
      `${analysis} · FDR ≤ ${maxFdr}, |log2FC| ≥ ${minLfc}`;
    document.getElementById("ov-gsea-chart-sub").textContent =
      `${analysis} · All collections, FDR q-val ≤ ${gseaFdr}`;

    renderDivergingBarSvg("ov-de-chart", filtered, r => r.live_de_down, r => r.live_de_up, "DE Genes", ctSafe => {
      jumpToDe(analysis, ctSafe);
    });
    renderDivergingBarSvg("ov-gsea-chart", filtered, r => r.live_gsea_down, r => r.live_gsea_up, "Pathways", ctSafe => {
      jumpToGsea(analysis, ctSafe);
    });

    renderDonorCollapseSummary(analysis);
    renderOverviewTable(filtered, analysis);
  }

  function renderDonorCollapseSummary(analysis) {
    const optPill = document.getElementById("ov-dc-option-pill");
    const statusPill = document.getElementById("ov-dc-status-pill");
    const subEl = document.getElementById("ov-dc-subtitle");
    const bodyEl = document.getElementById("ov-dc-body");
    const exportBtn = document.getElementById("btn-export-ov-dc-csv");
    if (!bodyEl) return;

    const dc = (DATA.donor_collapse || {})[analysis];
    if (!dc) {
      optPill.className = "status-pill pill-neutral";
      optPill.textContent = "STATUS UNKNOWN";
      statusPill.className = "status-pill pill-neutral";
      statusPill.textContent = "NO DATA";
      bodyEl.innerHTML = `<div class="empty-state">No donor-replicate summary metadata was found for analysis <code>${escHtml(analysis)}</code>.</div>`;
      exportBtn.style.display = "none";
      return;
    }

    if (dc.collapse_applied === true) {
      optPill.className = "status-pill pill-ok";
      optPill.textContent = "--collapse_donor_replicates: APPLIED";
    } else if (dc.collapse_applied === false) {
      optPill.className = "status-pill pill-check";
      optPill.textContent = "--collapse_donor_replicates: NOT APPLIED";
    } else {
      optPill.className = "status-pill pill-neutral";
      optPill.textContent = "--collapse_donor_replicates: UNKNOWN";
    }

    const assess = dc.assessment || {};
    const st = String(assess.status || "UNKNOWN").toUpperCase();
    statusPill.className =
      st === "OK" ? "status-pill pill-ok" :
      st === "CHECK" ? "status-pill pill-check" :
      st === "REVIEW" ? "status-pill pill-review" :
      "status-pill pill-neutral";
    statusPill.textContent =
      st === "OK" ? "ASSESSMENT: OK" :
      st === "CHECK" ? "ASSESSMENT: CHECK" :
      st === "REVIEW" ? "ASSESSMENT: LIKELY PROBLEMATIC" :
      "ASSESSMENT: UNKNOWN";

    const cvar = dc.contrast_variable || "contrast_level";
    subEl.textContent = `Analysis: ${analysis} · Strata defined by (donor, ${cvar}). Counts are shown before and after collapsing whether or not the option was applied.`;

    const boxClass =
      st === "OK" ? "interp-box status-ok" :
      st === "CHECK" ? "interp-box status-check" :
      st === "REVIEW" ? "interp-box status-review" :
      "interp-box";

    const commentsHtml = (assess.comments || [])
      .map(c => `<li style="margin:3px 0;">${escHtml(c)}</li>`)
      .join("");

    const levelParts = Object.entries(dc.level_counts || {})
      .sort((a, b) => a[0].localeCompare(b[0]))
      .map(([lvl, cnt]) => `<strong>${escHtml(lvl)}</strong>: ${cnt.before} → ${cnt.after} (used: ${cnt.effective})`)
      .join(" · ");

    const ctStats = dc.celltype_stats || {};
    const metricsHtml = dc.strata && dc.strata.length ? `
      <div class="collapse-metrics">
        <div class="collapse-metric">
          <div class="collapse-metric-label">Samples Before → After</div>
          <div class="collapse-metric-val">${dc.n_samples_before} → ${dc.n_samples_after}</div>
          <div class="collapse-metric-sub">${dc.n_samples_before - dc.n_samples_after} replicate sample(s) pooled if applied</div>
        </div>
        <div class="collapse-metric">
          <div class="collapse-metric-label">Effective Samples Used</div>
          <div class="collapse-metric-val">${dc.n_samples_effective}</div>
          <div class="collapse-metric-sub">${dc.collapse_applied === true ? "Collapsed counts active in report" : dc.collapse_applied === false ? "Uncollapsed counts active in report" : "Manifest status unavailable"}</div>
        </div>
        <div class="collapse-metric">
          <div class="collapse-metric-label">Replicated Strata</div>
          <div class="collapse-metric-val">${dc.n_replicated_strata} <span style="font-size:12.5px;font-weight:500;color:var(--text-muted);">/ ${dc.n_strata}</span></div>
          <div class="collapse-metric-sub">Range: ${dc.min_replicates_per_stratum}–${dc.max_replicates_per_stratum} samples/stratum</div>
        </div>
        <div class="collapse-metric">
          <div class="collapse-metric-label">Donors (Informative)</div>
          <div class="collapse-metric-val">${dc.n_donors} <span style="font-size:12.5px;font-weight:500;color:var(--text-muted);">(${dc.n_informative_donors} paired)</span></div>
          <div class="collapse-metric-sub">${dc.n_singleton_unpaired_donors} singleton unpaired donor(s)</div>
        </div>
        ${ctStats.n_total ? `
        <div class="collapse-metric">
          <div class="collapse-metric-label">Cell-Type Summary</div>
          <div class="collapse-metric-val">${ctStats.n_replicated} <span style="font-size:12.5px;font-weight:500;color:var(--text-muted);">/ ${ctStats.n_total} replicated</span></div>
          <div class="collapse-metric-sub">${ctStats.n_collapsed} collapsed · ${ctStats.n_pseudorep_warning} pseudorep flag(s)</div>
        </div>` : ""}
      </div>
      ${levelParts ? `<div style="font-size:12.5px;color:var(--text-muted);margin:0 0 10px;">By ${escHtml(cvar)} (before → after): ${levelParts}</div>` : ""}
    ` : "";

    const commentHtml = `
      <div class="${boxClass}" style="margin:0 0 12px;">
        <strong>${escHtml(assess.headline || "Donor replicate collapse summary")}</strong>
        ${commentsHtml ? `<ul style="margin:6px 0 0 18px;padding:0;">${commentsHtml}</ul>` : ""}
      </div>
    `;

    let tableHtml = "";
    const strata = dc.strata || [];
    if (strata.length) {
      exportBtn.style.display = "inline-block";
      exportBtn.onclick = () => {
        exportCsv(
          strata.map(r => ({
            donor: r.donor,
            contrast_level: r.contrast_level,
            samples_before: r.n_before,
            samples_after_collapse: r.n_after,
            effective_samples_used: r.n_effective,
            delta: r.delta,
            has_replicates: r.has_replicates,
            collapse_applied: dc.collapse_applied,
            samples: r.samples
          })),
          ["donor", "contrast_level", "samples_before", "samples_after_collapse", "effective_samples_used", "delta", "has_replicates", "collapse_applied", "samples"],
          `donor_collapse_strata_${analysis}.csv`
        );
      };

      const rowsHtml = strata.map(r => {
        const cls = r.has_replicates ? ` class="row-replicated"` : "";
        const stBadge = r.has_replicates
          ? (dc.collapse_applied === true
              ? `<span class="status-pill pill-ok">Collapsed (${r.n_before}→1)</span>`
              : dc.collapse_applied === false
                ? `<span class="status-pill pill-review">Uncollapsed (${r.n_before} reps)</span>`
                : `<span class="status-pill pill-check">Replicated (${r.n_before})</span>`)
          : `<span class="status-pill pill-neutral">Single (1)</span>`;
        return `<tr${cls}>
          <td><strong>${escHtml(r.donor)}</strong></td>
          <td>${escHtml(r.contrast_level)}</td>
          <td class="num">${r.n_before}</td>
          <td class="num">${r.n_after}</td>
          <td class="num"><strong>${r.n_effective}</strong></td>
          <td class="num">${r.delta === 0 ? "0" : escHtml(String(r.delta))}</td>
          <td>${stBadge}</td>
          <td style="font-family:var(--mono);font-size:11.5px;color:var(--text-muted);">${escHtml(r.samples)}</td>
        </tr>`;
      }).join("");

      const openAttr = strata.length <= 30 ? " open" : "";
      tableHtml = `
        <details${openAttr}>
          <summary style="cursor:pointer;font-weight:600;font-size:13px;margin-bottom:8px;">
            Per-Stratum Sample Counts Table (${strata.length} strata · ${dc.n_replicated_strata} with replicates)
          </summary>
          <div class="table-scroll" style="max-height:320px;">
            <table class="data-table">
              <thead>
                <tr>
                  <th>Donor</th>
                  <th>${escHtml(cvar)}</th>
                  <th class="num">Before Collapse</th>
                  <th class="num">After Collapse</th>
                  <th class="num">Used in Report</th>
                  <th class="num">Δ</th>
                  <th>Stratum Status</th>
                  <th>Sample IDs</th>
                </tr>
              </thead>
              <tbody>${rowsHtml}</tbody>
            </table>
          </div>
        </details>
      `;
    } else {
      exportBtn.style.display = "none";
    }

    bodyEl.innerHTML = metricsHtml + commentHtml + tableHtml;
  }

  function renderDivergingBarSvg(containerId, rows, downFn, upFn, unitLabel, onClickCt) {
    const el = document.getElementById(containerId);
    if (!rows.length) {
      el.innerHTML = `<div class="empty-state">No cell types match the current overview filters.</div>`;
      return;
    }
    const sorted = rows.slice().sort((a, b) => (upFn(b) + downFn(b)) - (upFn(a) + downFn(a)));
    const rowH = 28;
    const padL = 175, padR = 30, padT = 22, padB = 34;
    const w = 640;
    const h = Math.max(180, padT + padB + sorted.length * rowH);
    const maxSide = Math.max(1, ...sorted.map(r => Math.max(downFn(r), upFn(r))));
    const plotW = w - padL - padR;
    const midX = padL + plotW / 2;
    const halfW = plotW / 2 - 22;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    // Vertical grid & zero axis
    const ticks = niceTicks(0, maxSide, 3);
    for (const t of ticks) {
      const dx = (t / maxSide) * halfW;
      if (t > 0) {
        svg += `<line x1="${midX - dx}" y1="${padT - 4}" x2="${midX - dx}" y2="${h - padB}" stroke="#edf1f7"/>`;
        svg += `<line x1="${midX + dx}" y1="${padT - 4}" x2="${midX + dx}" y2="${h - padB}" stroke="#edf1f7"/>`;
        svg += `<text x="${midX - dx}" y="${h - padB + 14}" text-anchor="middle" font-size="10.5" fill="#52627a">${t}</text>`;
        svg += `<text x="${midX + dx}" y="${h - padB + 14}" text-anchor="middle" font-size="10.5" fill="#52627a">${t}</text>`;
      }
    }
    svg += `<line x1="${midX}" y1="${padT - 4}" x2="${midX}" y2="${h - padB}" stroke="#64748b" stroke-width="1.2"/>`;
    svg += `<text x="${midX}" y="${h - padB + 14}" text-anchor="middle" font-size="10.5" fill="#52627a">0</text>`;
    svg += `<text x="${midX - halfW / 2}" y="${h - 6}" text-anchor="middle" font-size="11" font-weight="600" fill="${COLORS.down}">← Down / Depleted (${unitLabel})</text>`;
    svg += `<text x="${midX + halfW / 2}" y="${h - 6}" text-anchor="middle" font-size="11" font-weight="600" fill="${COLORS.up}">Up / Enriched (${unitLabel}) →</text>`;

    sorted.forEach((r, idx) => {
      const y = padT + idx * rowH;
      const d = downFn(r);
      const u = upFn(r);
      const dw = (d / maxSide) * halfW;
      const uw = (u / maxSide) * halfW;
      const lbl = r.cell_type.length > 24 ? r.cell_type.slice(0, 22) + "…" : r.cell_type;

      svg += `<g class="ov-bar-row" data-ct="${escHtml(r.cell_type_safe)}" data-label="${escHtml(r.cell_type)}" data-up="${u}" data-down="${d}" data-qc="${escHtml(r.qc_status)}" style="cursor:pointer;">`;
      svg += `<rect x="2" y="${y + 1}" width="${w - 4}" height="${rowH - 2}" fill="transparent" class="row-bg"/>`;
      svg += `<text x="${padL - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="11.5" fill="#14213d">${escHtml(lbl)}</text>`;
      if (d > 0) {
        svg += `<rect x="${midX - dw}" y="${y + 5}" width="${dw}" height="${rowH - 10}" rx="2" fill="${COLORS.down}" opacity="0.88"/>`;
        svg += `<text x="${midX - dw - 4}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="10.5" fill="#00507d">${d}</text>`;
      }
      if (u > 0) {
        svg += `<rect x="${midX}" y="${y + 5}" width="${uw}" height="${rowH - 10}" rx="2" fill="${COLORS.up}" opacity="0.88"/>`;
        svg += `<text x="${midX + uw + 4}" y="${y + rowH / 2 + 4}" text-anchor="start" font-size="10.5" fill="#9c4200">${u}</text>`;
      }
      svg += `</g>`;
    });

    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".ov-bar-row").forEach(g => {
      g.addEventListener("mousemove", evt => {
        showTooltip(evt, g.dataset.label, [
          ["Up / Enriched", g.dataset.up],
          ["Down / Depleted", g.dataset.down],
          ["Total Active", String(Number(g.dataset.up) + Number(g.dataset.down))],
          ["QC Status", g.dataset.qc]
        ]);
      });
      g.addEventListener("mouseleave", hideTooltip);
      g.addEventListener("click", () => onClickCt(g.dataset.ct));
    });
  }

  function renderOverviewTable(rows, analysis) {
    const cols = [
      { key: "cell_type", label: "Cell Type", num: false },
      { key: "qc_status", label: "QC", num: false },
      { key: "n_samples", label: "Samples", num: true },
      { key: "n_genes_tested", label: "Genes Tested", num: true },
      { key: "live_de_total", label: "Active DE Hits", num: true },
      { key: "live_de_up", label: "Up", num: true },
      { key: "live_de_down", label: "Down", num: true },
      { key: "n_global_FDR_005", label: "Global FDR<0.05", num: true },
      { key: "live_gsea_total", label: "Active GSEA", num: true },
      { key: "library_size_ratio", label: "Lib Ratio", num: true },
      { key: "contrast_depth_confounded", label: "Depth Confounded", num: false },
      { key: "qc_flags", label: "QC Flags", num: false }
    ];

    const sorted = sortRows(rows, STATE.ovSort.col, STATE.ovSort.asc);
    const table = document.getElementById("ov-summary-table");
    let thead = "<thead><tr>";
    for (const c of cols) {
      const ind = STATE.ovSort.col === c.key ? (STATE.ovSort.asc ? "▲" : "▼") : "";
      thead += `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${escHtml(c.label)}<span class="sort-ind">${ind}</span></th>`;
    }
    thead += "</tr></thead>";

    let tbody = "<tbody>";
    for (const r of sorted) {
      const depthFlag = r.contrast_depth_confounded === true || String(r.contrast_depth_confounded).toLowerCase() === "true";
      tbody += `<tr>
        <td><a href="#" class="ov-ct-link" data-ct="${escHtml(r.cell_type_safe)}"><strong>${escHtml(r.cell_type)}</strong></a></td>
        <td>${qcBadgeHtml(r.qc_status)}</td>
        <td class="num">${fmtInt(r.n_samples)}</td>
        <td class="num">${fmtInt(r.n_genes_tested)}</td>
        <td class="num"><strong>${fmtInt(r.live_de_total)}</strong></td>
        <td class="num" style="color:var(--up);">${fmtInt(r.live_de_up)}</td>
        <td class="num" style="color:var(--down);">${fmtInt(r.live_de_down)}</td>
        <td class="num">${fmtInt(r.n_global_FDR_005)}</td>
        <td class="num">${fmtInt(r.live_gsea_total)}</td>
        <td class="num">${fmtNum(r.library_size_ratio, 2)}</td>
        <td>${depthFlag ? '<span class="status-pill pill-review">YES</span>' : '<span style="color:var(--text-muted);">No</span>'}</td>
        <td style="font-size:11.5px;color:var(--text-muted);max-width:260px;">${escHtml(r.qc_flags || "—")}</td>
      </tr>`;
    }
    tbody += "</tbody>";
    table.innerHTML = thead + tbody;

    table.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const col = th.dataset.col;
        if (STATE.ovSort.col === col) STATE.ovSort.asc = !STATE.ovSort.asc;
        else { STATE.ovSort.col = col; STATE.ovSort.asc = col === "cell_type"; }
        renderOverview();
      });
    });
    table.querySelectorAll(".ov-ct-link").forEach(a => {
      a.addEventListener("click", evt => {
        evt.preventDefault();
        jumpToDe(analysis, a.dataset.ct);
      });
    });
    document.getElementById("btn-export-ov-csv").onclick = () => {
      exportCsv(sorted, cols.map(c => c.key), `overview_${analysis}.csv`);
    };
  }

  // -------------------------------------------------------------------------
  // -------------------------------------------------------------------------
  // 4B. TAB 2: Cell Counts & Sample Coverage
  // -------------------------------------------------------------------------
  function countHeatColor(t) {
    // Colorblind-safe sequential pale-sky -> teal -> deep-navy ramp
    const c = Math.max(0, Math.min(1, t));
    const r = Math.round(240 - c * (240 - 16));
    const g = Math.round(249 - c * (249 - 78));
    const b = Math.round(255 - c * (255 - 139));
    return `rgb(${r},${g},${b})`;
  }

  function initCountsTab() {
    const countsByAnalysis = DATA.cell_counts || {};
    const avail = (META.analyses || []).filter(a => countsByAnalysis[a]);
    if (!avail.length) {
      document.getElementById("badge-counts").textContent = "0";
      document.getElementById("cnt-unavailable").style.display = "block";
      document.getElementById("cnt-content").style.display = "none";
      return;
    }

    const defaultA = avail.includes(META.reference_analysis) ? META.reference_analysis : avail[0];
    fillSelect(document.getElementById("cnt-analysis"), avail.map(a => ({ value: a, label: a })), defaultA);

    const syncAnalysisDefaults = () => {
      const a = document.getElementById("cnt-analysis").value;
      const bundle = countsByAnalysis[a];
      if (!bundle) return;
      document.getElementById("cnt-min-cells").value = bundle.min_cells_default ?? 20;

      // Populate Group / Color Samples By dropdown from sample_design
      const dCols = (bundle.sample_design && bundle.sample_design.columns) || [];
      const metaCols = dCols.filter(c => c !== "sample");
      const opts = [{ value: "", label: "None (sample order)" }].concat(
        metaCols.map(c => ({ value: c, label: c }))
      );
      const pref = bundle.contrast_variable && metaCols.includes(bundle.contrast_variable)
        ? bundle.contrast_variable
        : (metaCols[0] || "");
      fillSelect(document.getElementById("cnt-group"), opts, pref);
    };

    syncAnalysisDefaults();

    document.getElementById("cnt-analysis").addEventListener("change", () => {
      syncAnalysisDefaults();
      renderCountsTab();
    });
    for (const id of [
      "cnt-min-cells", "cnt-scale", "cnt-group", "cnt-comp-mode",
      "cnt-sort-ct", "cnt-min-total", "cnt-search-ct", "cnt-search-sample"
    ]) {
      document.getElementById(id).addEventListener("input", renderCountsTab);
      document.getElementById(id).addEventListener("change", renderCountsTab);
    }
    document.getElementById("cnt-reset").addEventListener("click", () => {
      syncAnalysisDefaults();
      document.getElementById("cnt-scale").value = "log10";
      document.getElementById("cnt-comp-mode").value = "prop";
      document.getElementById("cnt-sort-ct").value = "total_desc";
      document.getElementById("cnt-min-total").value = 0;
      document.getElementById("cnt-search-ct").value = "";
      document.getElementById("cnt-search-sample").value = "";
      renderCountsTab();
    });

    document.getElementById("btn-export-cnt-ct-svg").addEventListener("click", () => {
      exportSvg("cnt-ct-chart", `cell_counts_by_celltype_${document.getElementById("cnt-analysis").value}.svg`);
    });
    document.getElementById("btn-export-cnt-comp-svg").addEventListener("click", () => {
      exportSvg("cnt-comp-chart", `sample_composition_${document.getElementById("cnt-analysis").value}.svg`);
    });
    document.getElementById("btn-export-cnt-hm-svg").addEventListener("click", () => {
      exportSvg("cnt-heatmap", `cell_counts_heatmap_${document.getElementById("cnt-analysis").value}.svg`);
    });

    renderCountsTab();
  }

  function renderCountsTab() {
    const countsByAnalysis = DATA.cell_counts || {};
    const analysis = document.getElementById("cnt-analysis").value;
    const bundle = countsByAnalysis[analysis];
    if (!bundle) return;

    const minCells = Math.max(1, Math.round(finiteOr(document.getElementById("cnt-min-cells").value, bundle.min_cells_default ?? 20)));
    const scale = document.getElementById("cnt-scale").value;
    const groupCol = document.getElementById("cnt-group").value;
    const compMode = document.getElementById("cnt-comp-mode").value;
    const sortCt = document.getElementById("cnt-sort-ct").value;
    const minTotal = Math.max(0, finiteOr(document.getElementById("cnt-min-total").value, 0));
    const searchCt = document.getElementById("cnt-search-ct").value.trim().toLowerCase();
    const searchSample = document.getElementById("cnt-search-sample").value.trim().toLowerCase();

    document.getElementById("cnt-source-pill").textContent =
      `${bundle.source_file} (${bundle.cell_types.length} cell types × ${bundle.samples.length} samples)`;

    // Build sample metadata map {sample: rowObj}
    const designRows = unpackTable(bundle.sample_design);
    const metaBySample = {};
    for (const r of designRows) {
      if (r.sample !== undefined && r.sample !== null) metaBySample[String(r.sample)] = r;
    }

    // Filter and order samples (group together when groupCol is active)
    let sampleIndices = bundle.samples.map((s, idx) => ({
      idx,
      sample: s,
      group: groupCol && metaBySample[s] ? String(metaBySample[s][groupCol] ?? "NA") : ""
    })).filter(item => {
      if (!searchSample) return true;
      return item.sample.toLowerCase().includes(searchSample) || item.group.toLowerCase().includes(searchSample);
    });

    if (groupCol) {
      sampleIndices.sort((a, b) => a.group.localeCompare(b.group) || a.sample.localeCompare(b.sample));
    }

    const groupLevels = groupCol ? Array.from(new Set(sampleIndices.map(s => s.group))) : [];
    const groupColors = {};
    groupLevels.forEach((lv, i) => { groupColors[lv] = PALETTE[i % PALETTE.length]; });

    // Full sample totals (across all cell types in matrix, for accurate % composition)
    const sampleTotalsAll = new Array(bundle.samples.length).fill(0);
    for (let i = 0; i < bundle.cell_types.length; i++) {
      const row = bundle.matrix[i] || [];
      for (let j = 0; j < bundle.samples.length; j++) {
        sampleTotalsAll[j] += (row[j] || 0);
      }
    }

    // Summarize and filter cell types across visible samples
    const minSampPerGrp = bundle.min_samples_per_group || 2;
    let ctEntries = [];
    for (let i = 0; i < bundle.cell_types.length; i++) {
      const rawName = bundle.cell_types[i];
      const safeName = (bundle.cell_types_safe && bundle.cell_types_safe[i]) || rawName;
      if (searchCt && !rawName.toLowerCase().includes(searchCt)) continue;

      const fullRow = bundle.matrix[i] || [];
      const counts = sampleIndices.map(s => fullRow[s.idx] || 0);
      const total = counts.reduce((acc, v) => acc + v, 0);
      if (total < minTotal) continue;

      const eligible = counts.filter(v => v >= minCells).length;
      const sortedCounts = counts.slice().sort((a, b) => a - b);
      const mid = Math.floor(sortedCounts.length / 2);
      const median = sortedCounts.length
        ? (sortedCounts.length % 2 ? sortedCounts[mid] : (sortedCounts[mid - 1] + sortedCounts[mid]) / 2)
        : 0;

      // Per-group totals and per-group eligible sample counts
      const byGroupTotal = {};
      const byGroupElig = {};
      for (const lv of groupLevels) { byGroupTotal[lv] = 0; byGroupElig[lv] = 0; }
      sampleIndices.forEach((s, k) => {
        if (groupCol) {
          byGroupTotal[s.group] += counts[k];
          if (counts[k] >= minCells) byGroupElig[s.group]++;
        }
      });

      const passesPseudobulk = groupLevels.length >= 2
        ? groupLevels.every(lv => byGroupElig[lv] >= minSampPerGrp)
        : eligible >= 2 * minSampPerGrp;

      ctEntries.push({
        rawIdx: i,
        cell_type: rawName,
        cell_type_safe: safeName,
        counts,
        total_cells: total,
        eligible_samples: eligible,
        median_cells: median,
        byGroupTotal,
        byGroupElig,
        passesPseudobulk
      });
    }

    if (sortCt === "total_desc") {
      ctEntries.sort((a, b) => b.total_cells - a.total_cells || a.cell_type.localeCompare(b.cell_type));
    } else if (sortCt === "eligible_desc") {
      ctEntries.sort((a, b) => b.eligible_samples - a.eligible_samples || b.total_cells - a.total_cells);
    } else {
      ctEntries.sort((a, b) => a.cell_type.localeCompare(b.cell_type));
    }

    // Update badge & KPI strip
    document.getElementById("badge-counts").textContent = String(bundle.cell_types.length);
    const grandTotal = ctEntries.reduce((s, r) => s + r.total_cells, 0);
    const nCtEligible = ctEntries.filter(r => r.passesPseudobulk).length;
    const totalPairs = ctEntries.length * sampleIndices.length;
    const eligPairs = ctEntries.reduce((s, r) => s + r.eligible_samples, 0);
    const pctPairs = totalPairs ? ((100 * eligPairs) / totalPairs).toFixed(1) + "%" : "0%";
    const grpSummary = groupLevels.length
      ? groupLevels.map(lv => `${escHtml(lv)}: ${sampleIndices.filter(s => s.group === lv).length}`).join(" · ")
      : `Source: ${escHtml(bundle.source_file)}`;

    document.getElementById("cnt-kpis").innerHTML = `
      <div class="kpi-card">
        <div class="kpi-label">Total Cells Shown</div>
        <div class="kpi-value">${grandTotal.toLocaleString()}</div>
        <div class="kpi-sub">Across ${ctEntries.length} cell type(s) &times; ${sampleIndices.length} sample(s)</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Pseudobulk-Ready Cell Types</div>
        <div class="kpi-value">${nCtEligible} <span style="font-size:14px;color:var(--text-muted);font-weight:500;">/ ${ctEntries.length}</span></div>
        <div class="kpi-sub">&ge; ${minSampPerGrp} eligible samples (${minCells}+ cells) per group</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Samples Displayed</div>
        <div class="kpi-value">${sampleIndices.length}</div>
        <div class="kpi-sub">${grpSummary}</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Cell-Type &times; Sample Coverage</div>
        <div class="kpi-value">${pctPairs}</div>
        <div class="kpi-sub">${eligPairs.toLocaleString()} of ${totalPairs.toLocaleString()} pairs have &ge; ${minCells} cells</div>
      </div>
    `;

    renderCountsByCellTypeSvg(ctEntries, sampleIndices, minCells, groupCol, groupLevels, groupColors, analysis);
    renderSampleCompositionSvg(ctEntries, sampleIndices, compMode, groupCol, groupColors);
    renderCountsHeatmapSvg(ctEntries, sampleIndices, sampleTotalsAll, minCells, scale, groupCol, groupLevels, groupColors);
    renderCountsTable(ctEntries, sampleIndices, minCells, analysis);
  }

  function renderCountsByCellTypeSvg(ctEntries, sampleIndices, minCells, groupCol, groupLevels, groupColors, analysis) {
    const el = document.getElementById("cnt-ct-chart");
    const legEl = document.getElementById("cnt-ct-legend");
    document.getElementById("cnt-ct-sub").textContent =
      `${analysis} · Cutoff ≥ ${minCells} cells/sample (${sampleIndices.length} samples)`;

    if (!ctEntries.length || !sampleIndices.length) {
      el.innerHTML = `<div class="empty-state">No cell types or samples match the current count filters.</div>`;
      legEl.innerHTML = "";
      return;
    }

    if (groupCol && groupLevels.length) {
      legEl.innerHTML = groupLevels.map(lv =>
        `<span class="legend-item"><span class="legend-swatch square" style="background:${groupColors[lv]};"></span>${escHtml(groupCol)}: ${escHtml(lv)}</span>`
      ).join("") + `<span class="legend-item" style="color:var(--text-muted);">Right label = Total cells (eligible/total samples)</span>`;
    } else {
      legEl.innerHTML = `<span class="legend-item"><span class="legend-swatch square" style="background:var(--down);"></span>Total cells across samples</span><span class="legend-item" style="color:var(--text-muted);">Right label = Total cells (eligible/total samples)</span>`;
    }

    const rowH = 26;
    const padL = 175, padR = 115, padT = 18, padB = 30;
    const w = 640;
    const h = Math.max(170, padT + padB + ctEntries.length * rowH);
    const maxTot = Math.max(1, ...ctEntries.map(r => r.total_cells));
    const plotW = w - padL - padR;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    for (const t of niceTicks(0, maxTot, 4)) {
      const px = padL + (t / maxTot) * plotW;
      svg += `<line x1="${px}" y1="${padT - 4}" x2="${px}" y2="${h - padB}" stroke="#edf1f7"/>`;
      svg += `<text x="${px}" y="${h - padB + 14}" text-anchor="middle" font-size="10" fill="#52627a">${t.toLocaleString()}</text>`;
    }

    const testedSet = new Set(META.cell_types || []);
    ctEntries.forEach((r, i) => {
      const y = padT + i * rowH;
      const lbl = r.cell_type.length > 24 ? r.cell_type.slice(0, 22) + "…" : r.cell_type;
      const isTested = testedSet.has(r.cell_type_safe);
      svg += `<g class="cnt-ct-row" data-idx="${i}" data-ct="${escHtml(r.cell_type_safe)}" data-tested="${isTested ? "1" : "0"}" style="cursor:${isTested ? "pointer" : "default"};">`;
      svg += `<text x="${padL - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="11" fill="${r.passesPseudobulk ? "#14213d" : "#64748b"}">${escHtml(lbl)}</text>`;

      let curX = padL;
      if (groupCol && groupLevels.length) {
        for (const lv of groupLevels) {
          const bw = ((r.byGroupTotal[lv] || 0) / maxTot) * plotW;
          if (bw > 0) {
            svg += `<rect x="${curX}" y="${y + 4}" width="${bw}" height="${rowH - 8}" fill="${groupColors[lv]}" opacity="0.88"/>`;
            curX += bw;
          }
        }
      } else {
        const bw = (r.total_cells / maxTot) * plotW;
        svg += `<rect x="${padL}" y="${y + 4}" width="${bw}" height="${rowH - 8}" rx="2" fill="${COLORS.down}" opacity="0.88"/>`;
        curX = padL + bw;
      }

      const tagColor = r.passesPseudobulk ? "#006b4e" : "#8c5300";
      svg += `<text x="${curX + 5}" y="${y + rowH / 2 + 3.5}" font-size="10" font-weight="600" fill="${tagColor}">${r.total_cells.toLocaleString()} (${r.eligible_samples}/${sampleIndices.length})</text>`;
      svg += `</g>`;
    });

    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".cnt-ct-row").forEach(g => {
      g.addEventListener("mousemove", evt => {
        const r = ctEntries[Number(g.dataset.idx)];
        const pairs = [
          ["Total cells", r.total_cells.toLocaleString()],
          ["Median cells / sample", fmtNum(r.median_cells, 1)],
          [`Samples ≥ ${minCells} cells`, `${r.eligible_samples} / ${sampleIndices.length}`],
          ["Pseudobulk-ready", r.passesPseudobulk ? "Yes" : "Below group sample cutoff"]
        ];
        for (const lv of groupLevels) {
          pairs.push([`${groupCol}=${lv}`, `${(r.byGroupTotal[lv] || 0).toLocaleString()} cells (${r.byGroupElig[lv] || 0} elig.)`]);
        }
        showTooltip(evt, r.cell_type, pairs);
      });
      g.addEventListener("mouseleave", hideTooltip);
      g.addEventListener("click", () => {
        if (g.dataset.tested === "1") jumpToDe(analysis, g.dataset.ct);
      });
    });
  }

  function renderSampleCompositionSvg(ctEntries, sampleIndices, compMode, groupCol, groupColors) {
    const el = document.getElementById("cnt-comp-chart");
    const legEl = document.getElementById("cnt-comp-legend");
    document.getElementById("cnt-comp-sub").textContent =
      compMode === "prop" ? "100% stacked cell-type composition per sample" : "Absolute stacked cell counts per sample";

    if (!ctEntries.length || !sampleIndices.length) {
      el.innerHTML = `<div class="empty-state">No samples available for composition plot.</div>`;
      legEl.innerHTML = "";
      return;
    }

    // Color top 10 cell types distinctly; group remainder into "Other"
    const byAbund = ctEntries.slice().sort((a, b) => b.total_cells - a.total_cells);
    const topCts = byAbund.slice(0, 10);
    const restCts = byAbund.slice(10);
    const ctColorMap = {};
    topCts.forEach((r, i) => { ctColorMap[r.cell_type] = PALETTE[i % PALETTE.length]; });

    let legHtml = topCts.map(r =>
      `<span class="legend-item"><span class="legend-swatch square" style="background:${ctColorMap[r.cell_type]};"></span>${escHtml(r.cell_type)}</span>`
    ).join("");
    if (restCts.length) {
      legHtml += `<span class="legend-item"><span class="legend-swatch square" style="background:#94a3b8;"></span>Other (${restCts.length} cell types)</span>`;
    }
    legEl.innerHTML = legHtml;

    const sampleTotals = sampleIndices.map((_, sIdx) =>
      ctEntries.reduce((acc, r) => acc + (r.counts[sIdx] || 0), 0)
    );
    const maxSampleTot = Math.max(1, ...sampleTotals);

    const rowH = 22;
    const padL = 135, padR = 56, padT = 18, padB = 30;
    const w = 640;
    const h = Math.max(170, padT + padB + sampleIndices.length * rowH);
    const plotW = w - padL - padR;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    const maxAxis = compMode === "prop" ? 100 : maxSampleTot;
    for (const t of niceTicks(0, maxAxis, 4)) {
      const px = padL + (t / maxAxis) * plotW;
      svg += `<line x1="${px}" y1="${padT - 4}" x2="${px}" y2="${h - padB}" stroke="#edf1f7"/>`;
      svg += `<text x="${px}" y="${h - padB + 14}" text-anchor="middle" font-size="10" fill="#52627a">${compMode === "prop" ? t + "%" : t.toLocaleString()}</text>`;
    }

    sampleIndices.forEach((sObj, sIdx) => {
      const y = padT + sIdx * rowH;
      const tot = sampleTotals[sIdx];
      const denom = compMode === "prop" ? (tot || 1) : maxSampleTot;
      const lbl = sObj.sample.length > 18 ? sObj.sample.slice(0, 16) + "…" : sObj.sample;

      if (groupCol && sObj.group) {
        svg += `<rect x="${padL - 8}" y="${y + 4}" width="4" height="${rowH - 8}" fill="${groupColors[sObj.group] || COLORS.slate}"/>`;
      }
      svg += `<text x="${padL - 12}" y="${y + rowH / 2 + 3.5}" text-anchor="end" font-size="10.5" fill="#14213d">${escHtml(lbl)}</text>`;

      let curX = padL;
      for (const r of topCts) {
        const c = r.counts[sIdx] || 0;
        if (c <= 0) continue;
        const bw = (c / denom) * plotW;
        const pct = tot ? ((100 * c) / tot).toFixed(1) + "%" : "0%";
        svg += `<rect class="cnt-comp-seg" data-sample="${escHtml(sObj.sample)}" data-grp="${escHtml(sObj.group || "—")}" data-ct="${escHtml(r.cell_type)}" data-c="${c}" data-pct="${pct}" x="${curX}" y="${y + 3}" width="${bw}" height="${rowH - 6}" fill="${ctColorMap[r.cell_type]}" opacity="0.9"/>`;
        curX += bw;
      }
      if (restCts.length) {
        const restSum = restCts.reduce((acc, r) => acc + (r.counts[sIdx] || 0), 0);
        if (restSum > 0) {
          const bw = (restSum / denom) * plotW;
          const pct = tot ? ((100 * restSum) / tot).toFixed(1) + "%" : "0%";
          svg += `<rect class="cnt-comp-seg" data-sample="${escHtml(sObj.sample)}" data-grp="${escHtml(sObj.group || "—")}" data-ct="Other (${restCts.length} cell types)" data-c="${restSum}" data-pct="${pct}" x="${curX}" y="${y + 3}" width="${bw}" height="${rowH - 6}" fill="#94a3b8" opacity="0.9"/>`;
          curX += bw;
        }
      }
      svg += `<text x="${curX + 4}" y="${y + rowH / 2 + 3.5}" font-size="9.5" fill="#52627a">${tot.toLocaleString()}</text>`;
    });

    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".cnt-comp-seg").forEach(rect => {
      rect.addEventListener("mousemove", evt => {
        showTooltip(evt, `${rect.dataset.sample} · ${rect.dataset.ct}`, [
          ["Cell count", Number(rect.dataset.c).toLocaleString()],
          ["% of sample", rect.dataset.pct],
          ["Sample group", rect.dataset.grp]
        ]);
      });
      rect.addEventListener("mouseleave", hideTooltip);
    });
  }

  function renderCountsHeatmapSvg(ctEntries, sampleIndices, sampleTotalsAll, minCells, scale, groupCol, groupLevels, groupColors) {
    const el = document.getElementById("cnt-heatmap");
    const legEl = document.getElementById("cnt-hm-legend");
    const scaleLabel = scale === "log10" ? "log10(Cells + 1)" : (scale === "pct_sample" ? "% of Sample" : "Raw Cell Counts");
    document.getElementById("cnt-hm-sub").textContent =
      `${ctEntries.length} cell types × ${sampleIndices.length} samples · Color = ${scaleLabel} · Dashed amber = 1 to ${minCells - 1} cells`;

    if (!ctEntries.length || !sampleIndices.length) {
      el.innerHTML = `<div class="empty-state">No cells match the active filters.</div>`;
      legEl.innerHTML = "";
      return;
    }

    // Compute scaled values & range
    let maxScaled = 0;
    const scaledMat = ctEntries.map(r =>
      r.counts.map((c, k) => {
        const origSampleIdx = sampleIndices[k].idx;
        const sTot = sampleTotalsAll[origSampleIdx] || 1;
        const v = scale === "log10" ? Math.log10(c + 1) : (scale === "pct_sample" ? (100 * c) / sTot : c);
        if (v > maxScaled) maxScaled = v;
        return v;
      })
    );
    maxScaled = maxScaled || 1;

    const nS = sampleIndices.length;
    const cellW = Math.max(24, Math.min(58, Math.floor(1100 / Math.max(1, nS))));
    const cellH = 26;
    const grpBarH = groupCol ? 14 : 0;
    const padL = 185, padT = 92 + grpBarH, padR = 26, padB = 18;
    const w = padL + nS * cellW + padR;
    const h = padT + ctEntries.length * cellH + padB;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    // Sample labels & optional group annotation bar along the top
    sampleIndices.forEach((sObj, j) => {
      const x = padL + j * cellW;
      const lbl = sObj.sample.length > 16 ? sObj.sample.slice(0, 14) + "…" : sObj.sample;
      svg += `<text x="${x + cellW / 2}" y="${padT - grpBarH - 7}" transform="rotate(-45 ${x + cellW / 2} ${padT - grpBarH - 7})" text-anchor="start" font-size="10" fill="#14213d">${escHtml(lbl)}</text>`;
      if (groupCol) {
        svg += `<rect x="${x + 1}" y="${padT - grpBarH - 2}" width="${cellW - 2}" height="${grpBarH - 3}" rx="2" fill="${groupColors[sObj.group] || COLORS.slate}"/>`;
      }
    });

    ctEntries.forEach((r, i) => {
      const y = padT + i * cellH;
      const lbl = r.cell_type.length > 25 ? r.cell_type.slice(0, 23) + "…" : r.cell_type;
      svg += `<text x="${padL - 8}" y="${y + cellH / 2 + 4}" text-anchor="end" font-size="11" fill="#14213d">${escHtml(lbl)}</text>`;

      r.counts.forEach((c, j) => {
        const x = padL + j * cellW;
        const sv = scaledMat[i][j];
        const frac = sv / maxScaled;
        const bg = c === 0 ? "#f1f5f9" : countHeatColor(frac);
        const below = c > 0 && c < minCells;
        const sObj = sampleIndices[j];
        const sTot = sampleTotalsAll[sObj.idx] || 1;
        const pctSample = ((100 * c) / sTot).toFixed(1) + "%";
        const pctCt = r.total_cells ? ((100 * c) / r.total_cells).toFixed(1) + "%" : "0%";

        svg += `<g class="cnt-hm-tile" data-ct="${escHtml(r.cell_type)}" data-s="${escHtml(sObj.sample)}" data-grp="${escHtml(sObj.group || "—")}" data-c="${c}" data-ps="${pctSample}" data-pct="${pctCt}" data-elig="${c >= minCells ? "Yes" : (c === 0 ? "No (0 cells)" : `Below cutoff (< ${minCells})`)}">`;
        svg += `<rect x="${x + 1}" y="${y + 1}" width="${cellW - 2}" height="${cellH - 2}" rx="2" fill="${bg}" ${below ? 'stroke="#d97706" stroke-width="1.5" stroke-dasharray="3 2"' : 'stroke="#ffffff" stroke-width="0.8"'}/>`;
        if (cellW >= 32) {
          const txt = scale === "pct_sample" ? Math.round((100 * c) / sTot) + "%" : (c >= 10000 ? (c / 1000).toFixed(1) + "k" : String(c));
          const tCol = c === 0 ? "#94a3b8" : (frac > 0.55 ? "#ffffff" : "#14213d");
          svg += `<text x="${x + cellW / 2}" y="${y + cellH / 2 + 3.5}" text-anchor="middle" font-size="9.5" font-weight="${c >= minCells ? "600" : "400"}" fill="${tCol}">${txt}</text>`;
        }
        svg += `</g>`;
      });
    });

    svg += `</svg>`;
    el.innerHTML = svg;

    const maxDisp = scale === "pct_sample" ? maxScaled.toFixed(1) + "%" : (scale === "log10" ? maxScaled.toFixed(2) : Math.round(maxScaled).toLocaleString());
    let leg = `
      <span class="legend-item"><strong>${escHtml(scaleLabel)}:</strong> 0 <span style="display:inline-block;width:90px;height:10px;border-radius:3px;background:linear-gradient(90deg,rgb(240,249,255),rgb(128,164,197),rgb(16,78,139));vertical-align:middle;margin:0 4px;"></span> ${maxDisp}</span>
      <span class="legend-item"><span class="legend-swatch square" style="background:#f1f5f9;border:1px solid #cbd5e1;"></span>0 cells</span>
      <span class="legend-item"><span class="legend-swatch square" style="background:#e0f2fe;border:1.5px dashed #d97706;"></span>1–${Math.max(1, minCells - 1)} cells (below cutoff)</span>
    `;
    if (groupCol && groupLevels.length) {
      leg += groupLevels.map(lv =>
        `<span class="legend-item"><span class="legend-swatch square" style="background:${groupColors[lv]};"></span>${escHtml(groupCol)}: ${escHtml(lv)}</span>`
      ).join("");
    }
    legEl.innerHTML = leg;

    el.querySelectorAll(".cnt-hm-tile").forEach(tile => {
      tile.addEventListener("mousemove", evt => {
        showTooltip(evt, `${tile.dataset.ct} · ${tile.dataset.s}`, [
          ["Cell count", Number(tile.dataset.c).toLocaleString()],
          ["% of sample", tile.dataset.ps],
          ["% of cell type", tile.dataset.pct],
          ["Sample group", tile.dataset.grp],
          [`Passes ≥ ${minCells} cutoff`, tile.dataset.elig]
        ]);
      });
      tile.addEventListener("mouseleave", hideTooltip);
    });
  }

  function renderCountsTable(ctEntries, sampleIndices, minCells, analysis) {
    const table = document.getElementById("cnt-table");
    const rows = ctEntries.map(r => {
      const obj = {
        cell_type: r.cell_type,
        total_cells: r.total_cells,
        eligible_samples: r.eligible_samples,
        median_cells: r.median_cells
      };
      sampleIndices.forEach((sObj, j) => {
        obj["s_" + sObj.sample] = r.counts[j];
      });
      return obj;
    });

    const cols = [
      { key: "cell_type", label: "Cell Type", num: false },
      { key: "total_cells", label: "Total Cells", num: true },
      { key: "eligible_samples", label: `Eligible (≥${minCells})`, num: true },
      { key: "median_cells", label: "Median / Sample", num: true },
      ...sampleIndices.map(sObj => ({ key: "s_" + sObj.sample, label: sObj.sample, num: true, isSample: true }))
    ];

    const sortCol = cols.some(c => c.key === STATE.cntSort.col) ? STATE.cntSort.col : "total_cells";
    const sorted = sortRows(rows, sortCol, STATE.cntSort.asc);

    let thead = "<thead><tr>";
    for (const c of cols) {
      const ind = sortCol === c.key ? (STATE.cntSort.asc ? "▲" : "▼") : "";
      thead += `<th class="${c.num ? "num" : ""}" data-col="${escHtml(c.key)}">${escHtml(c.label)}<span class="sort-ind">${ind}</span></th>`;
    }
    thead += "</tr></thead><tbody>";

    if (!sorted.length) {
      thead += `<tr><td colspan="${cols.length}" style="text-align:center;color:var(--text-muted);padding:18px;">No cell types match the active filters.</td></tr>`;
    } else {
      for (const r of sorted) {
        thead += `<tr>
          <td><strong>${escHtml(r.cell_type)}</strong></td>
          <td class="num"><strong>${fmtInt(r.total_cells)}</strong></td>
          <td class="num">${r.eligible_samples} / ${sampleIndices.length}</td>
          <td class="num">${fmtNum(r.median_cells, 1)}</td>`;
        for (const sObj of sampleIndices) {
          const v = r["s_" + sObj.sample];
          const bg = v === 0 ? "background:#f8fafc;color:#94a3b8;" : (v < minCells ? "background:#fef6e4;color:#8c5300;" : "");
          thead += `<td class="num" style="${bg}">${fmtInt(v)}</td>`;
        }
        thead += `</tr>`;
      }
    }
    thead += "</tbody>";
    table.innerHTML = thead;

    table.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const col = th.dataset.col;
        if (STATE.cntSort.col === col) STATE.cntSort.asc = !STATE.cntSort.asc;
        else { STATE.cntSort.col = col; STATE.cntSort.asc = col === "cell_type"; }
        renderCountsTable(ctEntries, sampleIndices, minCells, analysis);
      });
    });

    document.getElementById("btn-export-cnt-csv").onclick = () => {
      const exportCols = ["cell_type", "total_cells", "eligible_samples", "median_cells", ...sampleIndices.map(s => s.sample)];
      const exportRows = sorted.map(r => {
        const o = {
          cell_type: r.cell_type,
          total_cells: r.total_cells,
          eligible_samples: r.eligible_samples,
          median_cells: r.median_cells
        };
        for (const s of sampleIndices) o[s.sample] = r["s_" + s.sample];
        return o;
      });
      exportCsv(exportRows, exportCols, `cell_counts_${analysis}_filtered.csv`);
    };
  }

  // -------------------------------------------------------------------------
  // 5. TAB 3: Differential Expression
  // -------------------------------------------------------------------------
  function initDeTab() {
    const analyses = META.analyses || [];
    const cts = META.cell_types || [];
    fillSelect(document.getElementById("de-analysis"), analyses.map(a => ({ value: a, label: a })), META.reference_analysis || analyses[0]);
    fillSelect(document.getElementById("de-celltype"), cts.map(c => ({ value: c, label: ctLabel(c) })), cts[0]);

    document.getElementById("de-fdr").value = DEFAULTS.fdr ?? 0.05;
    document.getElementById("de-pval").value = DEFAULTS.nominal_p ?? 1.0;
    document.getElementById("de-lfc").value = DEFAULTS.min_log2fc ?? 0.5;
    document.getElementById("de-global-fdr").value = 1;
    document.getElementById("de-global-fdr-wrap").style.display = META.has_global_de_fdr ? "" : "none";
    document.getElementById("de-lfc-col-wrap").style.display = META.has_shrunk_lfc ? "" : "none";

    const rerender = () => { STATE.dePage = 1; renderDeTab(); };
    for (const id of [
      "de-analysis", "de-celltype", "de-fdr", "de-global-fdr", "de-pval",
      "de-lfc", "de-lfc-col", "de-stat", "de-basemean", "de-dir",
      "de-search", "de-search-filter", "de-hide-ribo"
    ]) {
      document.getElementById(id).addEventListener("input", rerender);
      document.getElementById(id).addEventListener("change", rerender);
    }
    document.getElementById("de-top-labels").addEventListener("input", evt => {
      document.getElementById("de-top-labels-val").textContent = evt.target.value;
      renderDeTab();
    });
    document.getElementById("de-page-size").addEventListener("change", evt => {
      STATE.dePageSize = Number(evt.target.value) || 25;
      STATE.dePage = 1;
      renderDeTab();
    });
    document.getElementById("de-reset").addEventListener("click", () => {
      document.getElementById("de-fdr").value = DEFAULTS.fdr ?? 0.05;
      document.getElementById("de-global-fdr").value = 1;
      document.getElementById("de-pval").value = DEFAULTS.nominal_p ?? 1.0;
      document.getElementById("de-lfc").value = DEFAULTS.min_log2fc ?? 0.5;
      document.getElementById("de-lfc-col").value = "log2FoldChange";
      document.getElementById("de-stat").value = 0;
      document.getElementById("de-basemean").value = 0;
      document.getElementById("de-dir").value = "ALL";
      document.getElementById("de-search").value = "";
      document.getElementById("de-search-filter").checked = false;
      document.getElementById("de-hide-ribo").checked = false;
      document.getElementById("de-top-labels").value = 12;
      document.getElementById("de-top-labels-val").textContent = "12";
      STATE.pinnedGenes.clear();
      STATE.dePage = 1;
      renderDeTab();
    });

    document.getElementById("btn-export-volcano").addEventListener("click", () => {
      exportCanvasPng("de-volcano-canvas", `volcano_${document.getElementById("de-analysis").value}_${document.getElementById("de-celltype").value}.png`);
    });
    document.getElementById("btn-export-ma").addEventListener("click", () => {
      exportCanvasPng("de-ma-canvas", `ma_${document.getElementById("de-analysis").value}_${document.getElementById("de-celltype").value}.png`);
    });

    renderDeTab();
  }

  function renderDeTab() {
    const analysis = document.getElementById("de-analysis").value;
    const cellSafe = document.getElementById("de-celltype").value;
    const maxFdr = numVal(document.getElementById("de-fdr").value);
    const maxGlobalFdr = numVal(document.getElementById("de-global-fdr").value);
    const maxPval = numVal(document.getElementById("de-pval").value);
    const minLfc = Math.max(0, numVal(document.getElementById("de-lfc").value) || 0);
    const lfcCol = document.getElementById("de-lfc-col").value || "log2FoldChange";
    const minStat = Math.max(0, numVal(document.getElementById("de-stat").value) || 0);
    const minBase = Math.max(0, numVal(document.getElementById("de-basemean").value) || 0);
    const dirFilter = document.getElementById("de-dir").value;
    const searchTerms = parseSearchTerms(document.getElementById("de-search").value);
    const filterToSearch = document.getElementById("de-search-filter").checked;
    const hideRibo = document.getElementById("de-hide-ribo").checked;
    const topLabels = Number(document.getElementById("de-top-labels").value) || 0;

    const allGenes = getDeRows(analysis, cellSafe);
    const fdrCut = Number.isFinite(maxFdr) ? maxFdr : 1.0;
    const gfdrCut = Number.isFinite(maxGlobalFdr) ? maxGlobalFdr : 1.0;
    const pvalCut = Number.isFinite(maxPval) ? maxPval : 1.0;

    // Determine largest positive p-value among genes passing FDR cutoff (for volcano horizontal guide)
    let empPvalLine = pvalCut < 1 ? pvalCut : NaN;
    let maxPassP = 0;
    let minPosP = 1;
    for (const g of allGenes) {
      if (isFiniteNum(g.pval) && g.pval > 0 && g.pval < minPosP) minPosP = g.pval;
      if (isFiniteNum(g.FDR) && g.FDR <= fdrCut && isFiniteNum(g.pval) && g.pval > maxPassP) {
        maxPassP = g.pval;
      }
    }
    if (fdrCut < 1 && maxPassP > 0) {
      empPvalLine = Number.isFinite(empPvalLine) ? Math.min(empPvalLine, maxPassP) : maxPassP;
    }
    const zeroPFloor = Math.max(minPosP * 0.1, 1e-300);

    const passing = [];
    const volcanoPts = [];
    const maPts = [];

    for (const g of allGenes) {
      if (hideRibo && isRibosomal(g.gene)) continue;
      const lfc = isFiniteNum(g[lfcCol]) ? g[lfcCol] : g.log2FoldChange;
      const fdrOk = !isFiniteNum(fdrCut) || fdrCut >= 1 || (isFiniteNum(g.FDR) && g.FDR <= fdrCut);
      const gfdrOk = !META.has_global_de_fdr || gfdrCut >= 1 || (isFiniteNum(g.FDR_global) && g.FDR_global <= gfdrCut);
      const pOk = pvalCut >= 1 || (isFiniteNum(g.pval) && g.pval <= pvalCut);
      const lfcOk = isFiniteNum(lfc) && Math.abs(lfc) >= minLfc;
      const statOk = minStat <= 0 || (isFiniteNum(g.stat) && Math.abs(g.stat) >= minStat);
      const baseOk = minBase <= 0 || (isFiniteNum(g.baseMean) && g.baseMean >= minBase);
      const dirOk = dirFilter === "ALL" || (dirFilter === "UP" ? lfc > 0 : lfc < 0);

      const isSigOnly = fdrOk && gfdrOk && pOk && statOk && baseOk && dirOk;
      const passesAll = isSigOnly && lfcOk;
      const isMatch = matchesSearch(g.gene, searchTerms) || STATE.pinnedGenes.has(g.gene);

      if (passesAll && (!filterToSearch || !searchTerms.length || matchesSearch(g.gene, searchTerms))) {
        passing.push(Object.assign({ _active_lfc: lfc }, g));
      }

      let color = COLORS.slate, z = 0, r = 2.4, alpha = 0.55;
      if (passesAll) {
        color = lfc >= 0 ? COLORS.up : COLORS.down;
        z = 2; r = 3.2; alpha = 0.85;
      } else if (isSigOnly && minLfc > 0) {
        color = COLORS.purple;
        z = 1; r = 2.6; alpha = 0.7;
      }
      if (isMatch) { z = 5; r = 4.5; alpha = 1.0; }

      if (isFiniteNum(lfc) && isFiniteNum(g.pval)) {
        const yNegLogP = -Math.log10(g.pval > 0 ? g.pval : zeroPFloor);
        volcanoPts.push({
          x: lfc,
          y: yNegLogP,
          color, z, r, alpha,
          highlight: isMatch,
          label: g.gene,
          labelPriority: passesAll ? (yNegLogP * (1 + Math.abs(lfc))) : 0,
          raw: g,
          activeLfc: lfc
        });
      }

      if (isFiniteNum(lfc) && isFiniteNum(g.baseMean) && g.baseMean >= 0) {
        maPts.push({
          x: Math.log10(g.baseMean + 1),
          y: lfc,
          color, z, r, alpha,
          highlight: isMatch,
          label: g.gene,
          labelPriority: passesAll ? (Math.abs(lfc) * (1 + Math.abs(g.stat || 0))) : 0,
          raw: g,
          activeLfc: lfc
        });
      }
    }

    document.getElementById("de-filter-status").textContent =
      `${passing.length.toLocaleString()} of ${allGenes.length.toLocaleString()} genes passing`;
    document.getElementById("badge-de").textContent = passing.length.toLocaleString();
    document.getElementById("de-volcano-sub").textContent =
      `${analysis} · ${ctLabel(cellSafe)} · ${lfcCol} vs. −log10(pval)`;
    document.getElementById("de-ma-sub").textContent =
      `${analysis} · ${ctLabel(cellSafe)} · log10(baseMean + 1) vs. ${lfcCol}`;

    const deTooltip = pt => {
      const g = pt.raw;
      const rows = [
        ["log2FC (MLE)", fmtNum(g.log2FoldChange, 3)],
        ["p-value", fmtP(g.pval)],
        ["FDR (within CT)", fmtP(g.FDR)],
        ["stat", fmtNum(g.stat, 3)],
        ["baseMean", fmtNum(g.baseMean, 1)]
      ];
      if (META.has_shrunk_lfc) rows.splice(1, 0, ["log2FC (shrunk)", fmtNum(g.log2FoldChange_shrunk, 3)]);
      if (META.has_global_de_fdr) rows.splice(rows.length - 2, 0, ["Global BH-FDR", fmtP(g.FDR_global)]);
      return { title: g.gene, rows };
    };
    const onPinGene = pt => {
      const gene = pt.raw.gene;
      if (STATE.pinnedGenes.has(gene)) STATE.pinnedGenes.delete(gene);
      else STATE.pinnedGenes.add(gene);
      renderDeTab();
    };

    const vLines = [{ val: 0, color: "#94a3b8", width: 1 }];
    if (minLfc > 0) {
      vLines.push({ val: -minLfc, color: COLORS.down, dash: [4, 4] });
      vLines.push({ val: minLfc, color: COLORS.up, dash: [4, 4] });
    }
    const hLines = [];
    if (Number.isFinite(empPvalLine) && empPvalLine > 0 && empPvalLine < 1) {
      hLines.push({ val: -Math.log10(empPvalLine), color: "#475569", dash: [4, 4] });
    }

    renderScatterCanvas("de-volcano-canvas", {
      points: volcanoPts,
      xLabel: lfcCol,
      yLabel: "-log10(p-value)",
      symmetricX: true,
      yFloor: 0,
      vLines,
      hLines,
      maxLabels: topLabels,
      tooltipFn: deTooltip,
      onClickPoint: onPinGene
    });

    const maHLines = [{ val: 0, color: "#475569", width: 1.1 }];
    if (minLfc > 0) {
      maHLines.push({ val: minLfc, color: COLORS.up, dash: [4, 4] });
      maHLines.push({ val: -minLfc, color: COLORS.down, dash: [4, 4] });
    }
    renderScatterCanvas("de-ma-canvas", {
      points: maPts,
      xLabel: "log10(baseMean + 1)",
      yLabel: lfcCol,
      hLines: maHLines,
      maxLabels: topLabels,
      tooltipFn: deTooltip,
      onClickPoint: onPinGene
    });

    renderDeTable(passing, analysis, cellSafe);
  }

  function renderDeTable(rows, analysis, cellSafe) {
    const cols = [
      { key: "gene", label: "Gene", num: false },
      { key: "log2FoldChange", label: "log2FC", num: true },
      ...(META.has_shrunk_lfc ? [{ key: "log2FoldChange_shrunk", label: "Shrunk LFC", num: true }] : []),
      { key: "lfcSE", label: "lfcSE", num: true },
      { key: "stat", label: "stat", num: true },
      { key: "pval", label: "p-value", num: true },
      { key: "FDR", label: "FDR", num: true },
      ...(META.has_global_de_fdr ? [{ key: "FDR_global", label: "Global FDR", num: true }] : []),
      { key: "baseMean", label: "baseMean", num: true }
    ];

    const sorted = sortRows(rows, STATE.deSort.col, STATE.deSort.asc);
    const totalPages = Math.max(1, Math.ceil(sorted.length / STATE.dePageSize));
    STATE.dePage = Math.min(STATE.dePage, totalPages);
    const start = (STATE.dePage - 1) * STATE.dePageSize;
    const slice = sorted.slice(start, start + STATE.dePageSize);

    const table = document.getElementById("de-table");
    let thead = "<thead><tr>";
    for (const c of cols) {
      const ind = STATE.deSort.col === c.key ? (STATE.deSort.asc ? "▲" : "▼") : "";
      thead += `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${escHtml(c.label)}<span class="sort-ind">${ind}</span></th>`;
    }
    thead += "</tr></thead>";

    let tbody = "<tbody>";
    if (!slice.length) {
      tbody += `<tr><td colspan="${cols.length}" style="text-align:center;color:var(--text-muted);padding:20px;">No genes pass the active filters. Try relaxing Max FDR or Min |log2FC|.</td></tr>`;
    } else {
      for (const r of slice) {
        const pinned = STATE.pinnedGenes.has(r.gene);
        const lfcColor = isFiniteNum(r.log2FoldChange) ? (r.log2FoldChange > 0 ? "var(--up)" : "var(--down)") : "inherit";
        tbody += `<tr>
          <td><a href="#" class="de-gene-pin" data-gene="${escHtml(r.gene)}"><strong>${escHtml(r.gene)}</strong>${pinned ? ' <span class="status-pill pill-check">pinned</span>' : ""}</a></td>
          <td class="num" style="color:${lfcColor};font-weight:600;">${fmtNum(r.log2FoldChange, 3)}</td>
          ${META.has_shrunk_lfc ? `<td class="num">${fmtNum(r.log2FoldChange_shrunk, 3)}</td>` : ""}
          <td class="num">${fmtNum(r.lfcSE, 3)}</td>
          <td class="num">${fmtNum(r.stat, 3)}</td>
          <td class="num">${fmtP(r.pval)}</td>
          <td class="num">${fmtP(r.FDR)}</td>
          ${META.has_global_de_fdr ? `<td class="num">${fmtP(r.FDR_global)}</td>` : ""}
          <td class="num">${fmtNum(r.baseMean, 1)}</td>
        </tr>`;
      }
    }
    tbody += "</tbody>";
    table.innerHTML = thead + tbody;

    table.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const col = th.dataset.col;
        if (STATE.deSort.col === col) STATE.deSort.asc = !STATE.deSort.asc;
        else { STATE.deSort.col = col; STATE.deSort.asc = (col === "FDR" || col === "pval" || col === "FDR_global" || col === "gene"); }
        renderDeTab();
      });
    });
    table.querySelectorAll(".de-gene-pin").forEach(a => {
      a.addEventListener("click", evt => {
        evt.preventDefault();
        const g = a.dataset.gene;
        if (STATE.pinnedGenes.has(g)) STATE.pinnedGenes.delete(g);
        else STATE.pinnedGenes.add(g);
        renderDeTab();
      });
    });

    renderPager("de-pager", sorted.length, STATE.dePage, totalPages, STATE.dePageSize, newPage => {
      STATE.dePage = newPage;
      renderDeTab();
    });

    document.getElementById("btn-export-de-csv").onclick = () => {
      exportCsv(sorted, cols.map(c => c.key), `DE_${analysis}_${cellSafe}_filtered.csv`);
    };
  }

  function renderPager(elId, totalRows, curPage, totalPages, pageSize, onPage) {
    const el = document.getElementById(elId);
    const start = totalRows ? (curPage - 1) * pageSize + 1 : 0;
    const end = Math.min(totalRows, curPage * pageSize);
    el.innerHTML = `
      <div>Showing <strong>${start.toLocaleString()}–${end.toLocaleString()}</strong> of <strong>${totalRows.toLocaleString()}</strong> rows</div>
      <div class="pager-controls">
        <button type="button" class="btn btn-sm" id="${elId}-prev" ${curPage <= 1 ? "disabled" : ""}>← Prev</button>
        <span>Page ${curPage} / ${totalPages}</span>
        <button type="button" class="btn btn-sm" id="${elId}-next" ${curPage >= totalPages ? "disabled" : ""}>Next →</button>
      </div>
    `;
    const prev = document.getElementById(elId + "-prev");
    const next = document.getElementById(elId + "-next");
    if (prev) prev.onclick = () => { if (curPage > 1) onPage(curPage - 1); };
    if (next) next.onclick = () => { if (curPage < totalPages) onPage(curPage + 1); };
  }

  // -------------------------------------------------------------------------
  // 6. TAB 3: Pathway Enrichment (GSEA)
  // -------------------------------------------------------------------------
  function initGseaTab() {
    const analyses = META.analyses || [];
    const cts = META.cell_types || [];
    const gsets = [{ value: "__ALL__", label: "All Collections" }].concat(
      (META.gene_sets || []).map(gs => ({ value: gs, label: gs }))
    );

    fillSelect(document.getElementById("gsea-analysis"), analyses.map(a => ({ value: a, label: a })), META.reference_analysis || analyses[0]);
    fillSelect(document.getElementById("gsea-celltype"), cts.map(c => ({ value: c, label: ctLabel(c) })), cts[0]);
    fillSelect(document.getElementById("gsea-geneset"), gsets, "__ALL__");

    document.getElementById("gsea-fdr").value = DEFAULTS.gsea_fdr ?? 0.05;
    document.getElementById("gsea-global-fdr").value = 1;
    document.getElementById("gsea-nes").value = DEFAULTS.min_nes ?? 0.0;
    document.getElementById("gsea-global-fdr-wrap").style.display = META.has_global_gsea_fdr ? "" : "none";

    const rerender = () => { STATE.gseaPage = 1; renderGseaTab(); };
    for (const id of ["gsea-analysis", "gsea-celltype", "gsea-geneset", "gsea-fdr", "gsea-global-fdr", "gsea-nes", "gsea-dir", "gsea-search", "gsea-topn"]) {
      document.getElementById(id).addEventListener("input", rerender);
      document.getElementById(id).addEventListener("change", rerender);
    }
    document.getElementById("gsea-page-size").addEventListener("change", evt => {
      STATE.gseaPageSize = Number(evt.target.value) || 25;
      STATE.gseaPage = 1;
      renderGseaTab();
    });
    document.getElementById("gsea-reset").addEventListener("click", () => {
      document.getElementById("gsea-geneset").value = "__ALL__";
      document.getElementById("gsea-fdr").value = DEFAULTS.gsea_fdr ?? 0.05;
      document.getElementById("gsea-global-fdr").value = 1;
      document.getElementById("gsea-nes").value = DEFAULTS.min_nes ?? 0.0;
      document.getElementById("gsea-dir").value = "ALL";
      document.getElementById("gsea-search").value = "";
      document.getElementById("gsea-topn").value = "20";
      STATE.gseaPage = 1;
      renderGseaTab();
    });

    document.getElementById("btn-export-gsea-svg").addEventListener("click", () => {
      exportSvg("gsea-lollipop", `gsea_lollipop_${document.getElementById("gsea-analysis").value}_${document.getElementById("gsea-celltype").value}.svg`);
    });
    document.getElementById("btn-export-gsea-volcano").addEventListener("click", () => {
      exportCanvasPng("gsea-volcano-canvas", `gsea_volcano_${document.getElementById("gsea-analysis").value}_${document.getElementById("gsea-celltype").value}.png`);
    });

    renderGseaTab();
  }

  function renderGseaTab() {
    const analysis = document.getElementById("gsea-analysis").value;
    const cellSafe = document.getElementById("gsea-celltype").value;
    const geneSet = document.getElementById("gsea-geneset").value;
    const maxFdr = numVal(document.getElementById("gsea-fdr").value);
    const maxGlobal = numVal(document.getElementById("gsea-global-fdr").value);
    const minNes = Math.max(0, numVal(document.getElementById("gsea-nes").value) || 0);
    const dirFilter = document.getElementById("gsea-dir").value;
    const search = document.getElementById("gsea-search").value.trim().toLowerCase();
    const topN = Number(document.getElementById("gsea-topn").value) || 20;

    const fdrCut = Number.isFinite(maxFdr) ? maxFdr : 1.0;
    const gCut = Number.isFinite(maxGlobal) ? maxGlobal : 1.0;

    const allRows = getGseaRows(analysis, cellSafe, geneSet);
    const passing = [];
    const volcanoPts = [];

    let minPosQ = 1;
    for (const r of allRows) {
      const q = r["FDR q-val"];
      if (isFiniteNum(q) && q > 0 && q < minPosQ) minPosQ = q;
    }
    const zeroQFloor = Math.max(minPosQ * 0.2, 1e-6);

    for (const r of allRows) {
      const q = r["FDR q-val"];
      const nes = r.NES;
      const fdrOk = fdrCut >= 1 || (isFiniteNum(q) && q <= fdrCut);
      const gfdrOk = !META.has_global_gsea_fdr || gCut >= 1 || (isFiniteNum(r.FDR_global) && r.FDR_global <= gCut);
      const nesOk = isFiniteNum(nes) && Math.abs(nes) >= minNes;
      const dirOk = dirFilter === "ALL" || (dirFilter === "UP" ? nes > 0 : nes < 0);
      const hay = (String(r.Term || "") + " " + String(r.Lead_genes || "")).toLowerCase();
      const searchOk = !search || hay.includes(search);
      const isMatch = Boolean(search && hay.includes(search));

      const ok = fdrOk && gfdrOk && nesOk && dirOk && searchOk;
      if (ok) passing.push(r);

      if (isFiniteNum(nes) && isFiniteNum(q)) {
        const yVal = -Math.log10(q > 0 ? q : zeroQFloor);
        volcanoPts.push({
          x: nes,
          y: yVal,
          color: ok ? (nes >= 0 ? COLORS.up : COLORS.down) : COLORS.slate,
          z: isMatch ? 5 : (ok ? 2 : 0),
          r: isMatch ? 4.8 : (ok ? 3.5 : 2.4),
          alpha: ok ? 0.88 : 0.55,
          highlight: isMatch,
          label: r.Term,
          labelPriority: ok ? (yVal * Math.abs(nes)) : 0,
          raw: r
        });
      }
    }

    document.getElementById("gsea-filter-status").textContent =
      `${passing.length.toLocaleString()} of ${allRows.length.toLocaleString()} pathways passing`;
    document.getElementById("badge-gsea").textContent = passing.length.toLocaleString();

    renderGseaLollipop(passing, topN, dirFilter);

    const vLines = [{ val: 0, color: "#94a3b8" }];
    if (minNes > 0) {
      vLines.push({ val: minNes, color: COLORS.up, dash: [4, 4] });
      vLines.push({ val: -minNes, color: COLORS.down, dash: [4, 4] });
    }
    const hLines = fdrCut < 1 && fdrCut > 0 ? [{ val: -Math.log10(fdrCut), color: "#475569", dash: [4, 4] }] : [];

    renderScatterCanvas("gsea-volcano-canvas", {
      points: volcanoPts,
      xLabel: "Normalized Enrichment Score (NES)",
      yLabel: "-log10(FDR q-val)",
      symmetricX: true,
      yFloor: 0,
      vLines,
      hLines,
      maxLabels: 8,
      emptyMessage: "No GSEA pathways available for this selection.",
      tooltipFn: pt => {
        const r = pt.raw;
        const leads = String(r.Lead_genes || "").split(/[;,]+/).filter(Boolean).length;
        const rows = [
          ["Collection", r.gene_set || "—"],
          ["NES", fmtNum(r.NES, 3)],
          ["FDR q-val", fmtP(r["FDR q-val"])],
          ["NOM p-val", fmtP(r["NOM p-val"])],
          ["Tag %", String(r["Tag %"] ?? "—")],
          ["Leading-edge genes", String(leads)]
        ];
        if (META.has_global_gsea_fdr) rows.splice(3, 0, ["Global FDR", fmtP(r.FDR_global)]);
        return { title: r.Term, rows };
      }
    });

    renderGseaTable(passing, analysis, cellSafe);
  }

  function renderGseaLollipop(rows, topN, dirFilter) {
    const el = document.getElementById("gsea-lollipop");
    if (!rows.length) {
      el.innerHTML = `<div class="empty-state">No pathways pass the active GSEA filters. Try relaxing Max FDR q-val (e.g. 0.25) or Min |NES|.</div>`;
      return;
    }

    // Balanced selection: half top enriched + half top depleted when dirFilter === ALL
    let shown = [];
    if (dirFilter === "ALL") {
      const up = rows.filter(r => r.NES > 0).sort((a, b) => (a["FDR q-val"] - b["FDR q-val"]) || (b.NES - a.NES));
      const dn = rows.filter(r => r.NES < 0).sort((a, b) => (a["FDR q-val"] - b["FDR q-val"]) || (a.NES - b.NES));
      const half = Math.ceil(topN / 2);
      const takeUp = up.slice(0, half);
      const takeDn = dn.slice(0, topN - takeUp.length);
      const remain = topN - takeUp.length - takeDn.length;
      shown = takeUp.concat(takeDn, remain > 0 ? up.slice(half, half + remain) : []);
    } else {
      shown = rows.slice().sort((a, b) => (a["FDR q-val"] - b["FDR q-val"]) || (Math.abs(b.NES) - Math.abs(a.NES))).slice(0, topN);
    }
    shown.sort((a, b) => b.NES - a.NES);

    const rowH = 26;
    const padL = 260, padR = 26, padT = 18, padB = 34;
    const w = 640;
    const h = Math.max(190, padT + padB + shown.length * rowH);
    const maxAbs = Math.max(1.5, ...shown.map(r => Math.abs(r.NES || 0))) * 1.1;
    const sx = v => padL + ((v + maxAbs) / (2 * maxAbs)) * (w - padL - padR);
    const zeroX = sx(0);

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    const ticks = niceTicks(-maxAbs, maxAbs, 5);
    for (const t of ticks) {
      const px = sx(t);
      svg += `<line x1="${px}" y1="${padT}" x2="${px}" y2="${h - padB}" stroke="${t === 0 ? "#64748b" : "#edf1f7"}" stroke-width="${t === 0 ? 1.2 : 1}"/>`;
      svg += `<text x="${px}" y="${h - padB + 14}" text-anchor="middle" font-size="10.5" fill="#52627a">${t}</text>`;
    }
    svg += `<text x="${(padL + w - padR) / 2}" y="${h - 5}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#14213d">Normalized Enrichment Score (NES)</text>`;

    shown.forEach((r, idx) => {
      const cy = padT + idx * rowH + rowH / 2;
      const cx = sx(r.NES);
      const col = r.NES >= 0 ? COLORS.up : COLORS.down;
      const tag = parseTagPct(r["Tag %"]);
      const rad = Number.isFinite(tag) ? Math.max(4, Math.min(10, 3.5 + tag / 12)) : 6;
      const cleanTerm = String(r.Term || "").replace(/_/g, " ");
      const shortTerm = cleanTerm.length > 36 ? cleanTerm.slice(0, 34) + "…" : cleanTerm;

      svg += `<g class="gsea-lolli-row" data-term="${escHtml(r.Term)}" data-gs="${escHtml(r.gene_set || "")}" data-nes="${fmtNum(r.NES, 3)}" data-fdr="${fmtP(r["FDR q-val"])}" data-tag="${escHtml(r["Tag %"] ?? "—")}" style="cursor:pointer;">`;
      svg += `<line x1="${zeroX}" y1="${cy}" x2="${cx}" y2="${cy}" stroke="${col}" stroke-width="2" opacity="0.65"/>`;
      svg += `<circle cx="${cx}" cy="${cy}" r="${rad}" fill="${col}" stroke="#ffffff" stroke-width="1"/>`;
      svg += `<text x="${padL - 8}" y="${cy + 4}" text-anchor="end" font-size="11" fill="#14213d">${escHtml(shortTerm)}</text>`;
      svg += `</g>`;
    });

    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".gsea-lolli-row").forEach(g => {
      g.addEventListener("mousemove", evt => {
        showTooltip(evt, g.dataset.term, [
          ["Collection", g.dataset.gs],
          ["NES", g.dataset.nes],
          ["FDR q-val", g.dataset.fdr],
          ["Tag %", g.dataset.tag]
        ]);
      });
      g.addEventListener("mouseleave", hideTooltip);
    });
  }

  function renderGseaTable(rows, analysis, cellSafe) {
    const cols = [
      { key: "gene_set", label: "Collection", num: false },
      { key: "Term", label: "Pathway Term", num: false },
      { key: "NES", label: "NES", num: true },
      { key: "ES", label: "ES", num: true },
      { key: "NOM p-val", label: "NOM p-val", num: true },
      { key: "FDR q-val", label: "FDR q-val", num: true },
      ...(META.has_global_gsea_fdr ? [{ key: "FDR_global", label: "Global FDR", num: true }] : []),
      { key: "Tag %", label: "Tag %", num: true },
      { key: "Lead_genes", label: "Leading-Edge Genes (click to inspect DE)", num: false }
    ];

    const sorted = sortRows(rows, STATE.gseaSort.col, STATE.gseaSort.asc);
    const totalPages = Math.max(1, Math.ceil(sorted.length / STATE.gseaPageSize));
    STATE.gseaPage = Math.min(STATE.gseaPage, totalPages);
    const start = (STATE.gseaPage - 1) * STATE.gseaPageSize;
    const slice = sorted.slice(start, start + STATE.gseaPageSize);

    const table = document.getElementById("gsea-table");
    let thead = "<thead><tr>";
    for (const c of cols) {
      const ind = STATE.gseaSort.col === c.key ? (STATE.gseaSort.asc ? "▲" : "▼") : "";
      thead += `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${escHtml(c.label)}<span class="sort-ind">${ind}</span></th>`;
    }
    thead += "</tr></thead>";

    let tbody = "<tbody>";
    if (!slice.length) {
      tbody += `<tr><td colspan="${cols.length}" style="text-align:center;color:var(--text-muted);padding:20px;">No pathways pass the active filters.</td></tr>`;
    } else {
      for (const r of slice) {
        const nesColor = isFiniteNum(r.NES) ? (r.NES >= 0 ? "var(--up)" : "var(--down)") : "inherit";
        const genes = String(r.Lead_genes || "").split(/[;,]+/).map(s => s.trim()).filter(Boolean);
        const chips = genes.slice(0, 12).map(g =>
          `<span class="gene-chip ${isRibosomal(g) ? "ribo" : ""}" data-gene="${escHtml(g)}">${escHtml(g)}</span>`
        ).join("") + (genes.length > 12 ? `<span style="font-size:11px;color:var(--text-muted);"> +${genes.length - 12} more</span>` : "");

        tbody += `<tr>
          <td style="font-size:11.5px;color:var(--text-muted);">${escHtml(r.gene_set || "—")}</td>
          <td style="max-width:300px;font-weight:600;">${escHtml(r.Term)}</td>
          <td class="num" style="color:${nesColor};font-weight:700;">${fmtNum(r.NES, 3)}</td>
          <td class="num">${fmtNum(r.ES, 3)}</td>
          <td class="num">${fmtP(r["NOM p-val"])}</td>
          <td class="num">${fmtP(r["FDR q-val"])}</td>
          ${META.has_global_gsea_fdr ? `<td class="num">${fmtP(r.FDR_global)}</td>` : ""}
          <td class="num">${escHtml(r["Tag %"] ?? "—")}</td>
          <td style="min-width:220px;">${chips || "—"}</td>
        </tr>`;
      }
    }
    tbody += "</tbody>";
    table.innerHTML = thead + tbody;

    table.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const col = th.dataset.col;
        if (STATE.gseaSort.col === col) STATE.gseaSort.asc = !STATE.gseaSort.asc;
        else { STATE.gseaSort.col = col; STATE.gseaSort.asc = (col === "FDR q-val" || col === "NOM p-val" || col === "Term"); }
        renderGseaTab();
      });
    });
    table.querySelectorAll(".gene-chip").forEach(chip => {
      chip.addEventListener("click", () => {
        jumpToDe(analysis, cellSafe, chip.dataset.gene);
      });
    });

    renderPager("gsea-pager", sorted.length, STATE.gseaPage, totalPages, STATE.gseaPageSize, newPage => {
      STATE.gseaPage = newPage;
      renderGseaTab();
    });

    document.getElementById("btn-export-gsea-csv").onclick = () => {
      exportCsv(sorted, cols.map(c => c.key), `GSEA_${analysis}_${cellSafe}_filtered.csv`);
    };
  }

  // -------------------------------------------------------------------------
  // 7. TAB 4: Cross-Analysis Comparison
  // -------------------------------------------------------------------------
  function initCompareTab() {
    const analyses = META.analyses || [];
    document.getElementById("badge-compare").textContent = String(analyses.length);

    if (!META.has_comparison || analyses.length < 2) {
      document.getElementById("cmp-unavailable").style.display = "block";
      document.getElementById("cmp-content").style.display = "none";
      return;
    }

    const cts = META.cell_types || [];
    fillSelect(document.getElementById("cmp-celltype"), cts.map(c => ({ value: c, label: ctLabel(c) })), cts[0]);
    fillSelect(document.getElementById("cmp-geneset"), (META.gene_sets || []).map(g => ({ value: g, label: g })), (META.gene_sets || [])[0]);

    const refA = META.reference_analysis && analyses.includes(META.reference_analysis) ? META.reference_analysis : analyses[0];
    const secA = analyses.find(a => a !== refA) || analyses[1];
    fillSelect(document.getElementById("cmp-x"), analyses.map(a => ({ value: a, label: a })), refA);
    fillSelect(document.getElementById("cmp-y"), analyses.map(a => ({ value: a, label: a })), secA);

    document.getElementById("cmp-ref-fdr").value = DEFAULTS.fdr ?? 0.05;
    document.getElementById("cmp-conc-fdr").value = DEFAULTS.concordance_fdr ?? 0.20;
    document.getElementById("cmp-min-eff").value = DEFAULTS.min_log2fc ?? 0.5;
    document.getElementById("cmp-min-delta").value = DEFAULTS.min_delta_log2fc ?? 0.5;
    document.getElementById("cmp-min-supp").value = Math.min(DEFAULTS.min_supporting ?? 2, analyses.length);
    document.getElementById("le-fdr").value = DEFAULTS.gsea_fdr ?? 0.05;
    document.getElementById("le-min-analyses").value = Math.min(2, analyses.length);

    document.getElementById("cmp-domain").addEventListener("change", () => {
      const isGsea = document.getElementById("cmp-domain").value === "GSEA";
      document.getElementById("cmp-geneset-wrap").style.display = isGsea ? "" : "none";
      const metricSel = document.getElementById("cmp-metric");
      if (isGsea) {
        fillSelect(metricSel, [{ value: "NES", label: "Normalized Enrichment Score (NES)" }], "NES");
      } else {
        fillSelect(metricSel, [
          { value: "log2FoldChange", label: "log2FoldChange" },
          { value: "stat", label: "Signed Test Statistic (stat)" }
        ], "log2FoldChange");
      }
      STATE.cmpPage = 1;
      renderCompareTab();
    });

    const rerender = () => { STATE.cmpPage = 1; renderCompareTab(); };
    for (const id of [
      "cmp-celltype", "cmp-geneset", "cmp-metric", "cmp-x", "cmp-y",
      "cmp-ref-fdr", "cmp-conc-fdr", "cmp-min-eff", "cmp-min-delta",
      "cmp-min-supp", "cmp-category", "cmp-dir", "cmp-search"
    ]) {
      document.getElementById(id).addEventListener("input", rerender);
      document.getElementById(id).addEventListener("change", rerender);
    }
    document.getElementById("cmp-hm-source").addEventListener("change", renderCompareHeatmap);
    document.getElementById("cmp-page-size").addEventListener("change", evt => {
      STATE.cmpPageSize = Number(evt.target.value) || 25;
      STATE.cmpPage = 1;
      renderCompareTab();
    });
    for (const id of ["le-fdr", "le-min-analyses", "le-min-pathways", "le-dir", "le-hide-ribo"]) {
      document.getElementById(id).addEventListener("input", renderRecurrentLeadingEdge);
      document.getElementById(id).addEventListener("change", renderRecurrentLeadingEdge);
    }
    document.getElementById("cmp-reset").addEventListener("click", () => {
      document.getElementById("cmp-ref-fdr").value = DEFAULTS.fdr ?? 0.05;
      document.getElementById("cmp-conc-fdr").value = DEFAULTS.concordance_fdr ?? 0.20;
      document.getElementById("cmp-min-eff").value = DEFAULTS.min_log2fc ?? 0.5;
      document.getElementById("cmp-min-delta").value = DEFAULTS.min_delta_log2fc ?? 0.5;
      document.getElementById("cmp-min-supp").value = Math.min(DEFAULTS.min_supporting ?? 2, analyses.length);
      document.getElementById("cmp-category").value = "ALL";
      document.getElementById("cmp-dir").value = "ALL";
      document.getElementById("cmp-search").value = "";
      STATE.cmpPage = 1;
      renderCompareTab();
    });
    document.getElementById("btn-export-cmp-scatter").addEventListener("click", () => {
      exportCanvasPng("cmp-scatter-canvas", `concordance_${document.getElementById("cmp-celltype").value}_${document.getElementById("cmp-x").value}_vs_${document.getElementById("cmp-y").value}.png`);
    });
    document.getElementById("btn-export-cmp-hm").addEventListener("click", () => {
      exportSvg("cmp-heatmap", "cross_celltype_concordance_heatmap.svg");
    });

    renderCompareTab();
    renderCompareHeatmap();
  }

  function classifyDirectionList(vals) {
    const finite = vals.filter(isFiniteNum);
    if (!finite.length) return "NOT_TESTED";
    const nonZero = finite.filter(v => v !== 0);
    if (!nonZero.length) return "ZERO_ONLY";
    if (nonZero.every(v => v > 0)) return "CONSISTENT_POSITIVE";
    if (nonZero.every(v => v < 0)) return "CONSISTENT_NEGATIVE";
    return "MIXED_DIRECTION";
  }

  function buildWideComparisonRows(cellSafe, domain, geneSet, metric, refA, compA, cfg) {
    const analyses = META.analyses || [];
    const byKey = new Map();

    // Outer-join all analyses on gene or pathway Term
    for (const a of analyses) {
      const rows = domain === "DE" ? getDeRows(a, cellSafe) : getGseaRows(a, cellSafe, geneSet || "__ALL__");
      for (const r of rows) {
        const key = domain === "DE" ? r.gene : (geneSet ? r.Term : `${r.gene_set}::${r.Term}`);
        if (!key) continue;
        if (!byKey.has(key)) byKey.set(key, { key, label: domain === "DE" ? r.gene : r.Term, per: {} });
        byKey.get(key).per[a] = r;
      }
    }

    const effKey = domain === "DE" ? "log2FoldChange" : "NES";
    const fdrKey = domain === "DE" ? "FDR" : "FDR q-val";
    const out = [];

    for (const item of byKey.values()) {
      const row = {
        id: item.label,
        ref_eff: NaN,
        comp_eff: NaN,
        x_val: NaN,
        y_val: NaN,
        ref_fdr: NaN,
        comp_fdr: NaN,
        delta: NaN,
        n_tested: 0,
        n_sig_conc: 0,
        direction_class: "NOT_TESTED",
        category: "OTHER"
      };

      const effVals = [];
      let anySig = false;
      let anyStrongNonRef = false;
      let maxAbsDelta = 0;
      let maxAbsEff = 0;

      const refRec = item.per[refA];
      const refEff = refRec ? refRec[effKey] : NaN;
      const refFdr = refRec ? refRec[fdrKey] : NaN;
      const refHit = isFiniteNum(refFdr) && refFdr < cfg.refFdr;

      for (const a of analyses) {
        const rec = item.per[a];
        const eff = rec ? rec[effKey] : NaN;
        const fdr = rec ? rec[fdrKey] : NaN;
        row[a + "_eff"] = eff;
        row[a + "_fdr"] = fdr;
        if (isFiniteNum(eff)) {
          row.n_tested++;
          effVals.push(eff);
          if (Math.abs(eff) > maxAbsEff) maxAbsEff = Math.abs(eff);
        }
        const sigConc = isFiniteNum(fdr) && fdr < cfg.concFdr;
        if (sigConc) {
          row.n_sig_conc++;
          anySig = true;
          if (a !== refA && isFiniteNum(eff) && Math.abs(eff) >= cfg.minEff) {
            anyStrongNonRef = true;
          }
        }
        if (a !== refA && isFiniteNum(eff) && isFiniteNum(refEff)) {
          const d = Math.abs(eff - refEff);
          if (d > maxAbsDelta) maxAbsDelta = d;
        }
      }

      row.ref_eff = refEff;
      row.ref_fdr = refFdr;
      row.comp_eff = item.per[compA] ? item.per[compA][effKey] : NaN;
      row.comp_fdr = item.per[compA] ? item.per[compA][fdrKey] : NaN;
      row.x_val = item.per[refA] ? item.per[refA][metric] : NaN;
      row.y_val = item.per[compA] ? item.per[compA][metric] : NaN;
      row.delta = (isFiniteNum(row.comp_eff) && isFiniteNum(row.ref_eff)) ? (row.comp_eff - row.ref_eff) : NaN;
      row.direction_class = classifyDirectionList(effVals);
      const allSameDir = row.direction_class === "CONSISTENT_POSITIVE" || row.direction_class === "CONSISTENT_NEGATIVE";

      // Split true opposite-sign reversals (DIRECTIONAL_DISCORDANCE) from
      // same-direction amplitude changes (MAGNITUDE_SHIFT), evaluating both
      // before concordant categories so large shifts are never silently masked.
      const isDirectionalDiscordance =
        (anySig || refHit) &&
        row.direction_class === "MIXED_DIRECTION" &&
        maxAbsEff >= cfg.minEff &&
        maxAbsDelta >= cfg.minDelta;

      const isMagnitudeShift =
        (anySig || refHit) &&
        allSameDir &&
        maxAbsEff >= cfg.minEff &&
        maxAbsDelta >= cfg.minDelta;

      if (isDirectionalDiscordance) {
        row.category = "DIRECTIONAL_DISCORDANCE";
      } else if (isMagnitudeShift) {
        row.category = "MAGNITUDE_SHIFT";
      } else if (refHit && row.n_sig_conc >= cfg.minSupp && allSameDir) {
        row.category = "REFERENCE_HIT_CONCORDANT";
      } else if (!refHit && row.n_sig_conc >= cfg.minSupp && allSameDir) {
        row.category = "SUPPORTED_SUBSET_HIT";
      } else if (!refHit && anyStrongNonRef) {
        row.category = "POTENTIAL_SUBSET_SPECIFIC";
      } else {
        row.category = "OTHER";
      }

      out.push(row);
    }

    return out;
  }

  function renderCompareTab() {
    if (!META.has_comparison) return;
    const cellSafe = document.getElementById("cmp-celltype").value;
    const domain = document.getElementById("cmp-domain").value;
    const geneSet = document.getElementById("cmp-geneset").value;
    const metric = document.getElementById("cmp-metric").value;
    const refA = document.getElementById("cmp-x").value;
    const compA = document.getElementById("cmp-y").value;
    const catFilter = document.getElementById("cmp-category").value;
    const dirFilter = document.getElementById("cmp-dir").value;
    const searchTerms = parseSearchTerms(document.getElementById("cmp-search").value);

    const cfg = {
      refFdr: Math.max(0, Math.min(1, finiteOr(document.getElementById("cmp-ref-fdr").value, 0.05))),
      concFdr: Math.max(0, Math.min(1, finiteOr(document.getElementById("cmp-conc-fdr").value, 0.20))),
      minEff: Math.max(0, finiteOr(document.getElementById("cmp-min-eff").value, 0)),
      minDelta: Math.max(0, finiteOr(document.getElementById("cmp-min-delta").value, 0.5)),
      minSupp: Math.max(1, Math.round(finiteOr(document.getElementById("cmp-min-supp").value, 2)))
    };

    const wide = buildWideComparisonRows(cellSafe, domain, geneSet, metric, refA, compA, cfg);

    // Pairwise concordance statistics across jointly finite items
    const xs = [], ys = [];
    let sameAll = 0, nzAll = 0, sharedSig = 0, sharedSigSame = 0;
    for (const r of wide) {
      if (isFiniteNum(r.x_val) && isFiniteNum(r.y_val)) {
        xs.push(r.x_val);
        ys.push(r.y_val);
        if (r.x_val !== 0 && r.y_val !== 0) {
          nzAll++;
          if ((r.x_val > 0) === (r.y_val > 0)) sameAll++;
        }
        const sA = isFiniteNum(r.ref_fdr) && r.ref_fdr < cfg.concFdr;
        const sB = isFiniteNum(r.comp_fdr) && r.comp_fdr < cfg.concFdr;
        if (sA && sB) {
          sharedSig++;
          if (r.x_val !== 0 && r.y_val !== 0 && ((r.x_val > 0) === (r.y_val > 0))) sharedSigSame++;
        }
      }
    }
    const pr = pearsonCorr(xs, ys);
    const sr = spearmanCorr(xs, ys);
    const pctAll = nzAll ? (100 * sameAll / nzAll).toFixed(1) + "%" : "—";
    const pctShared = sharedSig ? (100 * sharedSigSame / sharedSig).toFixed(1) + "%" : "—";

    document.getElementById("cmp-scatter-sub").textContent =
      `${ctLabel(cellSafe)} · ${domain}${domain === "GSEA" ? " (" + geneSet + ")" : ""} · ${metric}: ${refA} (X) vs ${compA} (Y)`;
    document.getElementById("cmp-metrics-strip").innerHTML = `
      <span><strong>Common:</strong> ${xs.length.toLocaleString()}</span>
      <span><strong>Pearson r:</strong> ${fmtNum(pr, 3)}</span>
      <span><strong>Spearman &rho;:</strong> ${fmtNum(sr, 3)}</span>
      <span><strong>Same Dir (all):</strong> ${pctAll}</span>
      <span><strong>Shared FDR&lt;${cfg.concFdr}:</strong> ${sharedSig} (${pctShared} same dir)</span>
    `;

    // Filter rows for display
    const filtered = wide.filter(r => {
      if (catFilter !== "ALL" && r.category !== catFilter) return false;
      if (dirFilter !== "ALL" && r.direction_class !== dirFilter) return false;
      if (searchTerms.length && !matchesSearch(r.id, searchTerms)) return false;
      return true;
    });
    document.getElementById("cmp-filter-status").textContent =
      `${filtered.length.toLocaleString()} of ${wide.length.toLocaleString()} items`;

    const catColor = {
      REFERENCE_HIT_CONCORDANT: COLORS.ok,
      MAGNITUDE_SHIFT: COLORS.purple,
      DIRECTIONAL_DISCORDANCE: COLORS.up,
      SUPPORTED_SUBSET_HIT: COLORS.down,
      POTENTIAL_SUBSET_SPECIFIC: COLORS.gold,
      OTHER: COLORS.slate
    };
    const catZ = {
      OTHER: 0, POTENTIAL_SUBSET_SPECIFIC: 1, SUPPORTED_SUBSET_HIT: 2,
      REFERENCE_HIT_CONCORDANT: 3, MAGNITUDE_SHIFT: 4, DIRECTIONAL_DISCORDANCE: 5
    };

    const pts = [];
    for (const r of filtered) {
      if (!isFiniteNum(r.x_val) || !isFiniteNum(r.y_val)) continue;
      const isMatch = searchTerms.length && matchesSearch(r.id, searchTerms);
      pts.push({
        x: r.x_val,
        y: r.y_val,
        color: catColor[r.category] || COLORS.slate,
        z: isMatch ? 6 : (catZ[r.category] || 0),
        r: isMatch ? 4.8 : (r.category === "OTHER" ? 2.2 : 3.4),
        alpha: r.category === "OTHER" ? 0.45 : 0.88,
        highlight: isMatch,
        label: r.id,
        labelPriority: r.category === "OTHER" ? 0 : (Math.abs(r.x_val) + Math.abs(r.y_val)),
        raw: r
      });
    }

    renderScatterCanvas("cmp-scatter-canvas", {
      points: pts,
      xLabel: `${refA} (${metric})`,
      yLabel: `${compA} (${metric})`,
      symmetricXY: true,
      diagonalLine: true,
      vLines: [{ val: 0, color: "#94a3b8" }],
      hLines: [{ val: 0, color: "#94a3b8" }],
      maxLabels: 12,
      emptyMessage: "No overlapping finite values between these two analyses.",
      tooltipFn: pt => {
        const r = pt.raw;
        return {
          title: r.id,
          rows: [
            [`${refA} (${metric})`, fmtNum(r.x_val, 3)],
            [`${compA} (${metric})`, fmtNum(r.y_val, 3)],
            ["Δ (Y − X effect)", fmtNum(r.delta, 3)],
            [`${refA} FDR`, fmtP(r.ref_fdr)],
            [`${compA} FDR`, fmtP(r.comp_fdr)],
            ["Category", r.category],
            ["Direction", r.direction_class]
          ]
        };
      }
    });

    renderCompareTable(filtered, refA, compA, cellSafe, domain);
    renderRecurrentLeadingEdge();
  }

  function renderCompareTable(rows, refA, compA, cellSafe, domain) {
    const analyses = META.analyses || [];
    const cols = [
      { key: "id", label: domain === "DE" ? "Gene" : "Pathway Term", num: false },
      { key: "category", label: "Category", num: false },
      { key: "direction_class", label: "Direction", num: false },
      { key: "delta", label: `Δ (${compA} − ${refA})`, num: true }
    ];
    for (const a of analyses) {
      cols.push({ key: a + "_eff", label: `${a} ${domain === "DE" ? "LFC" : "NES"}`, num: true });
      cols.push({ key: a + "_fdr", label: `${a} FDR`, num: true });
    }

    const sorted = sortRows(rows, STATE.cmpSort.col, STATE.cmpSort.asc);
    const totalPages = Math.max(1, Math.ceil(sorted.length / STATE.cmpPageSize));
    STATE.cmpPage = Math.min(STATE.cmpPage, totalPages);
    const start = (STATE.cmpPage - 1) * STATE.cmpPageSize;
    const slice = sorted.slice(start, start + STATE.cmpPageSize);

    const table = document.getElementById("cmp-table");
    let thead = "<thead><tr>";
    for (const c of cols) {
      const ind = STATE.cmpSort.col === c.key ? (STATE.cmpSort.asc ? "▲" : "▼") : "";
      thead += `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${escHtml(c.label)}<span class="sort-ind">${ind}</span></th>`;
    }
    thead += "</tr></thead>";

    let tbody = "<tbody>";
    if (!slice.length) {
      tbody += `<tr><td colspan="${cols.length}" style="text-align:center;color:var(--text-muted);padding:20px;">No items match the current comparison filters.</td></tr>`;
    } else {
      for (const r of slice) {
        tbody += `<tr>
          <td style="font-weight:600;max-width:260px;">${escHtml(r.id)}</td>
          <td>${categoryBadgeHtml(r.category)}</td>
          <td style="font-size:11.5px;color:var(--text-muted);">${escHtml(r.direction_class)}</td>
          <td class="num">${fmtNum(r.delta, 3)}</td>`;
        for (const a of analyses) {
          const eff = r[a + "_eff"];
          const colStyle = isFiniteNum(eff) ? (eff > 0 ? "color:var(--up);" : "color:var(--down);") : "";
          tbody += `<td class="num" style="${colStyle}">${fmtNum(eff, 3)}</td>`;
          tbody += `<td class="num">${fmtP(r[a + "_fdr"])}</td>`;
        }
        tbody += `</tr>`;
      }
    }
    tbody += "</tbody>";
    table.innerHTML = thead + tbody;

    table.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const col = th.dataset.col;
        if (STATE.cmpSort.col === col) STATE.cmpSort.asc = !STATE.cmpSort.asc;
        else { STATE.cmpSort.col = col; STATE.cmpSort.asc = col.endsWith("_fdr") || col === "id"; }
        renderCompareTab();
      });
    });

    renderPager("cmp-pager", sorted.length, STATE.cmpPage, totalPages, STATE.cmpPageSize, newPage => {
      STATE.cmpPage = newPage;
      renderCompareTab();
    });

    document.getElementById("btn-export-cmp-csv").onclick = () => {
      exportCsv(sorted, cols.map(c => c.key), `comparison_${domain}_${cellSafe}.csv`);
    };
  }

  function corrColor(val, diverging) {
    if (!isFiniteNum(val)) return "#f1f5f9";
    if (diverging) {
      const clamped = Math.max(-1, Math.min(1, val));
      if (clamped >= 0) {
        const t = clamped;
        const r = Math.round(248 - t * (248 - 0));
        const g = Math.round(250 - t * (250 - 114));
        const b = Math.round(252 - t * (252 - 178));
        return `rgb(${r},${g},${b})`;
      } else {
        const t = -clamped;
        const r = Math.round(248 - t * (248 - 213));
        const g = Math.round(250 - t * (250 - 94));
        const b = Math.round(252 - t * (252 - 0));
        return `rgb(${r},${g},${b})`;
      }
    } else {
      const t = Math.max(0, Math.min(1, val));
      const r = Math.round(245 - t * (245 - 0));
      const g = Math.round(249 - t * (249 - 158));
      const b = Math.round(248 - t * (248 - 115));
      return `rgb(${r},${g},${b})`;
    }
  }

  function renderCompareHeatmap() {
    const el = document.getElementById("cmp-heatmap");
    const [srcKey, metricKey] = document.getElementById("cmp-hm-source").value.split(":");
    const raw = unpackTable((DATA.comparison && DATA.comparison[srcKey]) || null);
    if (!raw.length) {
      el.innerHTML = `<div class="empty-state">No pairwise concordance summary data found for this metric.</div>`;
      return;
    }

    // Aggregate by (cell_type, pair) — averaging across gene_sets when srcKey === pairwise_nes
    const cellSet = [];
    const pairSet = [];
    const grid = {};
    for (const r of raw) {
      const ct = String(r.cell_type);
      const pair = `${r.analysis_a} vs ${r.analysis_b}`;
      if (!cellSet.includes(ct)) cellSet.push(ct);
      if (!pairSet.includes(pair)) pairSet.push(pair);
      const k = ct + "||" + pair;
      if (!grid[k]) grid[k] = { vals: [], a: r.analysis_a, b: r.analysis_b, n: 0 };
      const v = numVal(r[metricKey]);
      if (Number.isFinite(v)) grid[k].vals.push(v);
      if (isFiniteNum(r.n_common)) grid[k].n += r.n_common;
    }

    const diverging = metricKey === "pearson" || metricKey === "spearman";
    const cellW = Math.max(82, Math.min(150, Math.floor(380 / Math.max(1, pairSet.length))));
    const cellH = 30;
    const padL = 175, padT = 66, padR = 24, padB = 42;
    const w = padL + pairSet.length * cellW + padR;
    const h = padT + cellSet.length * cellH + padB;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    pairSet.forEach((p, j) => {
      const x = padL + j * cellW + cellW / 2;
      const lbl = p.length > 22 ? p.slice(0, 20) + "…" : p;
      svg += `<text x="${x}" y="${padT - 10}" text-anchor="middle" font-size="11" font-weight="600" fill="#14213d">${escHtml(lbl)}</text>`;
    });

    cellSet.forEach((ct, i) => {
      const y = padT + i * cellH;
      const lbl = ct.length > 24 ? ct.slice(0, 22) + "…" : ct;
      svg += `<text x="${padL - 8}" y="${y + cellH / 2 + 4}" text-anchor="end" font-size="11.5" fill="#14213d">${escHtml(lbl)}</text>`;
      pairSet.forEach((pair, j) => {
        const x = padL + j * cellW;
        const entry = grid[ct + "||" + pair];
        const avg = entry && entry.vals.length ? entry.vals.reduce((s, v) => s + v, 0) / entry.vals.length : NaN;
        const bg = corrColor(avg, diverging);
        const textColor = Number.isFinite(avg) && Math.abs(avg) > 0.55 ? "#ffffff" : "#14213d";
        const disp = Number.isFinite(avg)
          ? (diverging ? avg.toFixed(2) : Math.round(avg * 100) + "%")
          : "—";

        svg += `<g class="cmp-hm-tile" data-ct="${escHtml(ct)}" data-a="${escHtml(entry ? entry.a : "")}" data-b="${escHtml(entry ? entry.b : "")}" data-val="${disp}" data-n="${entry ? entry.n : 0}" style="cursor:pointer;">`;
        svg += `<rect x="${x + 1}" y="${y + 1}" width="${cellW - 2}" height="${cellH - 2}" rx="3" fill="${bg}" stroke="#ffffff"/>`;
        svg += `<text x="${x + cellW / 2}" y="${y + cellH / 2 + 4}" text-anchor="middle" font-size="11.5" font-weight="600" fill="${textColor}">${disp}</text>`;
        svg += `</g>`;
      });
    });

    // Colorbar legend
    const cbY = h - 22;
    const cbW = Math.min(220, w - padL - padR);
    const steps = 20;
    for (let s = 0; s < steps; s++) {
      const frac = s / (steps - 1);
      const val = diverging ? (-1 + 2 * frac) : frac;
      svg += `<rect x="${padL + frac * cbW}" y="${cbY}" width="${cbW / steps + 1}" height="9" fill="${corrColor(val, diverging)}"/>`;
    }
    svg += `<text x="${padL}" y="${cbY - 3}" font-size="10" fill="#52627a">${diverging ? "-1.0 (inverse)" : "0%"}</text>`;
    if (diverging) svg += `<text x="${padL + cbW / 2}" y="${cbY - 3}" text-anchor="middle" font-size="10" fill="#52627a">0</text>`;
    svg += `<text x="${padL + cbW}" y="${cbY - 3}" text-anchor="end" font-size="10" fill="#52627a">${diverging ? "+1.0 (concordant)" : "100%"}</text>`;

    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".cmp-hm-tile").forEach(tile => {
      tile.addEventListener("mousemove", evt => {
        showTooltip(evt, `${tile.dataset.ct} · ${tile.dataset.a} vs ${tile.dataset.b}`, [
          ["Metric", metricKey],
          ["Value", tile.dataset.val],
          ["Common items", tile.dataset.n]
        ]);
      });
      tile.addEventListener("mouseleave", hideTooltip);
      tile.addEventListener("click", () => {
        // Match safe key from human label
        const targetLabel = tile.dataset.ct;
        const matchedCt = (META.cell_types || []).find(k => k === targetLabel || ctLabel(k) === targetLabel);
        if (matchedCt) document.getElementById("cmp-celltype").value = matchedCt;
        if (tile.dataset.a) document.getElementById("cmp-x").value = tile.dataset.a;
        if (tile.dataset.b) document.getElementById("cmp-y").value = tile.dataset.b;
        renderCompareTab();
      });
    });
  }

  function renderRecurrentLeadingEdge() {
    if (!META.has_comparison) return;
    const cellSafe = document.getElementById("cmp-celltype").value;
    const maxFdr = Math.max(0, Math.min(1, finiteOr(document.getElementById("le-fdr").value, 0.05)));
    const minAnalyses = Math.max(1, Math.round(finiteOr(document.getElementById("le-min-analyses").value, 1)));
    const minPathways = Math.max(1, Math.round(finiteOr(document.getElementById("le-min-pathways").value, 1)));
    const dirFilter = document.getElementById("le-dir").value;
    const hideRibo = document.getElementById("le-hide-ribo").checked;

    const geneMap = new Map();
    for (const a of META.analyses || []) {
      const rows = getGseaRows(a, cellSafe, "__ALL__");
      for (const r of rows) {
        const q = r["FDR q-val"];
        if (!isFiniteNum(q) || q > maxFdr || !isFiniteNum(r.NES)) continue;
        if (dirFilter === "UP" && r.NES <= 0) continue;
        if (dirFilter === "DOWN" && r.NES >= 0) continue;
        const leads = String(r.Lead_genes || "").split(/[;,]+/).map(s => s.trim()).filter(Boolean);
        for (const g of leads) {
          if (hideRibo && isRibosomal(g)) continue;
          if (!geneMap.has(g)) geneMap.set(g, { gene: g, analyses: new Set(), pathways: new Set(), up: 0, down: 0 });
          const rec = geneMap.get(g);
          rec.analyses.add(a);
          rec.pathways.add(`${r.gene_set}:${r.Term}`);
          if (r.NES > 0) rec.up++; else rec.down++;
        }
      }
    }

    const out = [];
    for (const rec of geneMap.values()) {
      if (rec.analyses.size >= minAnalyses && rec.pathways.size >= minPathways) {
        out.push({
          gene: rec.gene,
          n_analyses: rec.analyses.size,
          n_pathways: rec.pathways.size,
          up_hits: rec.up,
          down_hits: rec.down,
          analyses_list: Array.from(rec.analyses).join(", "),
          sample_pathways: Array.from(rec.pathways).slice(0, 4).join("; ")
        });
      }
    }

    const cols = [
      { key: "gene", label: "Gene", num: false },
      { key: "n_analyses", label: "Analyses", num: true },
      { key: "n_pathways", label: "Unique Pathways", num: true },
      { key: "up_hits", label: "Enriched Hits", num: true },
      { key: "down_hits", label: "Depleted Hits", num: true },
      { key: "analyses_list", label: "Supporting Analyses", num: false },
      { key: "sample_pathways", label: "Example Pathways", num: false }
    ];
    const sorted = sortRows(out, STATE.leSort.col, STATE.leSort.asc);
    const table = document.getElementById("le-table");
    let thead = "<thead><tr>";
    for (const c of cols) {
      const ind = STATE.leSort.col === c.key ? (STATE.leSort.asc ? "▲" : "▼") : "";
      thead += `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${escHtml(c.label)}<span class="sort-ind">${ind}</span></th>`;
    }
    thead += "</tr></thead>";

    let tbody = "<tbody>";
    if (!sorted.length) {
      tbody += `<tr><td colspan="${cols.length}" style="text-align:center;color:var(--text-muted);padding:18px;">No leading-edge genes meet these recurrence thresholds for ${escHtml(ctLabel(cellSafe))}.</td></tr>`;
    } else {
      for (const r of sorted.slice(0, 100)) {
        tbody += `<tr>
          <td><span class="gene-chip" data-gene="${escHtml(r.gene)}">${escHtml(r.gene)}</span></td>
          <td class="num"><strong>${r.n_analyses}</strong></td>
          <td class="num">${r.n_pathways}</td>
          <td class="num" style="color:var(--up);">${r.up_hits}</td>
          <td class="num" style="color:var(--down);">${r.down_hits}</td>
          <td style="font-size:11.5px;">${escHtml(r.analyses_list)}</td>
          <td style="font-size:11.5px;color:var(--text-muted);max-width:340px;">${escHtml(r.sample_pathways)}</td>
        </tr>`;
      }
    }
    tbody += "</tbody>";
    table.innerHTML = thead + tbody;

    table.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const col = th.dataset.col;
        if (STATE.leSort.col === col) STATE.leSort.asc = !STATE.leSort.asc;
        else { STATE.leSort.col = col; STATE.leSort.asc = col === "gene"; }
        renderRecurrentLeadingEdge();
      });
    });
    table.querySelectorAll(".gene-chip").forEach(chip => {
      chip.addEventListener("click", () => {
        jumpToDe(document.getElementById("cmp-x").value, cellSafe, chip.dataset.gene);
      });
    });
    document.getElementById("btn-export-le-csv").onclick = () => {
      exportCsv(sorted, cols.map(c => c.key), `recurrent_leading_edge_${cellSafe}.csv`);
    };
  }

  // -------------------------------------------------------------------------
  // 8. TAB 5: Model Diagnostics & Inspection
  // -------------------------------------------------------------------------
  function initDiagnosticsTab() {
    const insp = DATA.inspection || {};
    const availAnalyses = Object.keys(insp).filter(a => Object.keys(insp[a] || {}).length > 0);
    let totalCells = 0;
    for (const a of availAnalyses) totalCells += Object.keys(insp[a]).length;
    document.getElementById("badge-diag").textContent = String(totalCells);

    if (!availAnalyses.length) {
      document.getElementById("diag-unavailable").style.display = "block";
      document.getElementById("diag-content").style.display = "none";
      return;
    }

    fillSelect(document.getElementById("diag-analysis"), availAnalyses.map(a => ({ value: a, label: a })), availAnalyses[0]);

    const syncCellTypes = () => {
      const a = document.getElementById("diag-analysis").value;
      const cts = Object.keys(insp[a] || {});
      const prev = document.getElementById("diag-celltype").value;
      fillSelect(document.getElementById("diag-celltype"), cts.map(c => ({ value: c, label: ctLabel(c) })), cts.includes(prev) ? prev : cts[0]);
      syncPcaColorOptions();
      renderDiagnosticsTab();
    };

    const syncPcaColorOptions = () => {
      const a = document.getElementById("diag-analysis").value;
      const ct = document.getElementById("diag-celltype").value;
      const entry = (insp[a] && insp[a][ct]) || {};
      const pcaCols = (entry.pca && entry.pca.columns) || [];
      const candidates = pcaCols.filter(c => !["sample", "PC1", "PC2"].includes(c));
      const pref = entry.pca && entry.pca.contrast_variable && candidates.includes(entry.pca.contrast_variable)
        ? entry.pca.contrast_variable
        : candidates[0];
      fillSelect(
        document.getElementById("diag-pca-color"),
        candidates.length ? candidates.map(c => ({ value: c, label: c })) : [{ value: "", label: "None" }],
        pref
      );
    };

    document.getElementById("diag-analysis").addEventListener("change", syncCellTypes);
    document.getElementById("diag-celltype").addEventListener("change", () => {
      syncPcaColorOptions();
      renderDiagnosticsTab();
    });
    document.getElementById("diag-pca-color").addEventListener("change", renderDiagnosticsTab);
    document.getElementById("diag-pca-labels").addEventListener("change", renderDiagnosticsTab);
    document.getElementById("diag-disp-search").addEventListener("input", renderDiagnosticsTab);
    document.getElementById("diag-disp-show-gw").addEventListener("change", renderDiagnosticsTab);

    document.getElementById("btn-export-pca-svg").addEventListener("click", () => {
      exportSvg("diag-pca-plot", `pca_${document.getElementById("diag-analysis").value}_${document.getElementById("diag-celltype").value}.svg`);
    });
    document.getElementById("btn-export-corr-svg").addEventListener("click", () => {
      exportSvg("diag-corr-plot", `sample_corr_${document.getElementById("diag-analysis").value}_${document.getElementById("diag-celltype").value}.svg`);
    });
    document.getElementById("btn-export-lib-svg").addEventListener("click", () => {
      exportSvg("diag-lib-plot", `library_size_${document.getElementById("diag-analysis").value}_${document.getElementById("diag-celltype").value}.svg`);
    });
    document.getElementById("btn-export-disp-png").addEventListener("click", () => {
      exportCanvasPng("diag-disp-canvas", `dispersion_${document.getElementById("diag-analysis").value}_${document.getElementById("diag-celltype").value}.png`);
    });
    document.getElementById("btn-export-cooks-svg").addEventListener("click", () => {
      exportSvg("diag-cooks-plot", `cooks_${document.getElementById("diag-analysis").value}_${document.getElementById("diag-celltype").value}.svg`);
    });
    document.getElementById("btn-copy-diag").addEventListener("click", () => {
      const txt = document.getElementById("diag-txt").textContent || "";
      if (navigator.clipboard) navigator.clipboard.writeText(txt);
    });

    syncCellTypes();
  }

  function renderDiagnosticsTab() {
    const a = document.getElementById("diag-analysis").value;
    const ct = document.getElementById("diag-celltype").value;
    const entry = (DATA.inspection && DATA.inspection[a] && DATA.inspection[a][ct]) || {};

    // Update QC badge from summary table
    const sRow = STATE.summaryRows.find(r => {
      const rAnalysis = r.analysis ?? r.analysis_dir ?? r.analysis_name;
      return (!rAnalysis || String(rAnalysis) === a) && (r.cell_type_safe === ct || r.cell_type === ctLabel(ct));
    });
    const badgeEl = document.getElementById("diag-qc-badge");
    badgeEl.outerHTML = `<span id="diag-qc-badge">${qcBadgeHtml(sRow ? sRow.qc_status : "—")}</span>`;

    renderPcaSvg(entry.pca);
    renderSampleCorrSvg(entry.corr);
    renderLibrarySizeSvg(entry.sample_qc, entry.pca && entry.pca.contrast_variable);
    renderDispersionCanvas(entry.dispersion, a, ct);
    renderCooksSvg(entry.cooks, entry.sample_qc, entry.pca && entry.pca.contrast_variable);
    renderSampleQcTable(entry.sample_qc, a, ct);
    document.getElementById("diag-txt").textContent = entry.diagnostics || "No diagnostics.txt recorded for this cell type.";
  }

  function seqColor(t) {
    // Viridis-inspired colorblind-safe ramp from deep indigo to bright gold
    const c = Math.max(0, Math.min(1, t));
    const r = Math.round(68 + c * (230 - 68));
    const g = Math.round(1 + c * (175 - 1));
    const b = Math.round(84 + (c < 0.5 ? c * 2 * 60 : (1 - c) * 2 * 60) - c * 40);
    return `rgb(${r},${g},${Math.max(0, Math.min(255, b))})`;
  }

  function renderPcaSvg(pcaObj) {
    const el = document.getElementById("diag-pca-plot");
    const legEl = document.getElementById("diag-pca-legend");
    if (!pcaObj || !pcaObj.rows || !pcaObj.rows.length) {
      el.innerHTML = `<div class="empty-state">No pca.csv available for this cell type.</div>`;
      legEl.innerHTML = "";
      return;
    }

    const rows = unpackTable(pcaObj).filter(r => isFiniteNum(r.PC1) && isFiniteNum(r.PC2));
    if (!rows.length) {
      el.innerHTML = `<div class="empty-state">PCA coordinates are non-finite (too few samples or zero variance).</div>`;
      legEl.innerHTML = "";
      return;
    }

    const colorCol = document.getElementById("diag-pca-color").value;
    const showLabels = document.getElementById("diag-pca-labels").checked;
    const isContinuous = colorCol === "n_cells" || colorCol === "library_size";

    let colorOf = () => COLORS.down;
    let legendHtml = "";
    if (colorCol && isContinuous) {
      const vals = rows.map(r => numVal(r[colorCol])).filter(Number.isFinite);
      const lo = Math.min(...vals), hi = Math.max(...vals);
      const span = (hi - lo) || 1;
      colorOf = r => {
        const v = numVal(r[colorCol]);
        return Number.isFinite(v) ? seqColor((v - lo) / span) : COLORS.slate;
      };
      legendHtml = `<span class="legend-item"><strong>${escHtml(colorCol)}:</strong> ${fmtInt(lo)} <span style="display:inline-block;width:90px;height:10px;border-radius:3px;background:linear-gradient(90deg,rgb(68,1,84),rgb(149,88,124),rgb(230,175,44));vertical-align:middle;margin:0 4px;"></span> ${fmtInt(hi)}</span>`;
    } else if (colorCol) {
      const levels = Array.from(new Set(rows.map(r => String(r[colorCol] ?? "NA"))));
      const map = {};
      levels.forEach((lv, i) => { map[lv] = PALETTE[i % PALETTE.length]; });
      colorOf = r => map[String(r[colorCol] ?? "NA")] || COLORS.slate;
      legendHtml = levels.map(lv =>
        `<span class="legend-item"><span class="legend-swatch" style="background:${map[lv]};"></span>${escHtml(lv)}</span>`
      ).join("");
    }
    legEl.innerHTML = legendHtml || `<span style="color:var(--text-muted);">Colored uniformly</span>`;

    const w = 580, h = 380;
    const pad = { l: 58, r: 26, t: 20, b: 46 };
    const xs = rows.map(r => r.PC1), ys = rows.map(r => r.PC2);
    let xMin = Math.min(...xs), xMax = Math.max(...xs);
    let yMin = Math.min(...ys), yMax = Math.max(...ys);
    const dx = (xMax - xMin) || 1, dy = (yMax - yMin) || 1;
    xMin -= dx * 0.12; xMax += dx * 0.12;
    yMin -= dy * 0.12; yMax += dy * 0.12;
    const sx = x => pad.l + ((x - xMin) / (xMax - xMin)) * (w - pad.l - pad.r);
    const sy = y => pad.t + (h - pad.t - pad.b) - ((y - yMin) / (yMax - yMin)) * (h - pad.t - pad.b);

    const pc1Lbl = isFiniteNum(pcaObj.pc1_var) ? `PC1 (${pcaObj.pc1_var.toFixed(1)}% variance)` : "PC1";
    const pc2Lbl = isFiniteNum(pcaObj.pc2_var) ? `PC2 (${pcaObj.pc2_var.toFixed(1)}% variance)` : "PC2";
    document.getElementById("diag-pca-sub").textContent = `${rows.length} pseudobulk samples · colored by ${colorCol || "none"}`;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    for (const xt of niceTicks(xMin, xMax, 5)) {
      const px = sx(xt);
      svg += `<line x1="${px}" y1="${pad.t}" x2="${px}" y2="${h - pad.b}" stroke="#edf1f7"/>`;
      svg += `<text x="${px}" y="${h - pad.b + 15}" text-anchor="middle" font-size="10.5" fill="#52627a">${xt}</text>`;
    }
    for (const yt of niceTicks(yMin, yMax, 5)) {
      const py = sy(yt);
      svg += `<line x1="${pad.l}" y1="${py}" x2="${w - pad.r}" y2="${py}" stroke="#edf1f7"/>`;
      svg += `<text x="${pad.l - 7}" y="${py + 4}" text-anchor="end" font-size="10.5" fill="#52627a">${yt}</text>`;
    }
    if (xMin < 0 && xMax > 0) svg += `<line x1="${sx(0)}" y1="${pad.t}" x2="${sx(0)}" y2="${h - pad.b}" stroke="#cbd5e1" stroke-dasharray="4 3"/>`;
    if (yMin < 0 && yMax > 0) svg += `<line x1="${pad.l}" y1="${sy(0)}" x2="${w - pad.r}" y2="${sy(0)}" stroke="#cbd5e1" stroke-dasharray="4 3"/>`;
    svg += `<rect x="${pad.l}" y="${pad.t}" width="${w - pad.l - pad.r}" height="${h - pad.t - pad.b}" fill="none" stroke="#94a3b8"/>`;
    svg += `<text x="${pad.l + (w - pad.l - pad.r) / 2}" y="${h - 8}" text-anchor="middle" font-size="12" font-weight="600" fill="#14213d">${escHtml(pc1Lbl)}</text>`;
    svg += `<text x="16" y="${pad.t + (h - pad.t - pad.b) / 2}" transform="rotate(-90 16 ${pad.t + (h - pad.t - pad.b) / 2})" text-anchor="middle" font-size="12" font-weight="600" fill="#14213d">${escHtml(pc2Lbl)}</text>`;

    rows.forEach((r, idx) => {
      const cx = sx(r.PC1), cy = sy(r.PC2);
      svg += `<circle class="pca-pt" data-idx="${idx}" cx="${cx}" cy="${cy}" r="6.5" fill="${colorOf(r)}" stroke="#ffffff" stroke-width="1.4" opacity="0.92" style="cursor:pointer;"/>`;
      if (showLabels) {
        svg += `<text x="${cx + 8}" y="${cy + 3.5}" font-size="10" fill="#334155">${escHtml(r.sample)}</text>`;
      }
    });
    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".pca-pt").forEach(pt => {
      pt.addEventListener("mousemove", evt => {
        const r = rows[Number(pt.dataset.idx)];
        const pairs = Object.keys(r)
          .filter(k => k !== "sample")
          .map(k => [k, isFiniteNum(r[k]) ? fmtNum(r[k], 2) : String(r[k] ?? "—")]);
        showTooltip(evt, r.sample, pairs);
      });
      pt.addEventListener("mouseleave", hideTooltip);
    });
  }

  function renderSampleCorrSvg(corrObj) {
    const el = document.getElementById("diag-corr-plot");
    if (!corrObj || !corrObj.samples || !corrObj.samples.length) {
      el.innerHTML = `<div class="empty-state">No sample_correlation.csv available for this cell type.</div>`;
      return;
    }
    const samples = corrObj.samples;
    const mat = corrObj.matrix;
    const n = samples.length;
    const cell = Math.max(14, Math.min(34, Math.floor(330 / n)));
    const padL = 120, padT = 95, padR = 24, padB = 40;
    const w = padL + n * cell + padR;
    const h = padT + n * cell + padB;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    for (let i = 0; i < n; i++) {
      const lbl = samples[i].length > 16 ? samples[i].slice(0, 14) + "…" : samples[i];
      svg += `<text x="${padL - 6}" y="${padT + i * cell + cell / 2 + 3.5}" text-anchor="end" font-size="10" fill="#14213d">${escHtml(lbl)}</text>`;
      svg += `<text x="${padL + i * cell + cell / 2}" y="${padT - 6}" transform="rotate(-45 ${padL + i * cell + cell / 2} ${padT - 6})" text-anchor="start" font-size="10" fill="#14213d">${escHtml(lbl)}</text>`;
      for (let j = 0; j < n; j++) {
        const v = mat[i][j];
        const bg = corrColor(v, true);
        svg += `<rect class="corr-cell" data-r="${escHtml(samples[i])}" data-c="${escHtml(samples[j])}" data-v="${fmtNum(v, 3)}" x="${padL + j * cell}" y="${padT + i * cell}" width="${cell - 0.8}" height="${cell - 0.8}" fill="${bg}"/>`;
        if (cell >= 26 && isFiniteNum(v)) {
          svg += `<text x="${padL + j * cell + cell / 2}" y="${padT + i * cell + cell / 2 + 3.5}" text-anchor="middle" font-size="9.5" fill="${Math.abs(v) > 0.55 ? "#ffffff" : "#14213d"}">${v.toFixed(2)}</text>`;
        }
      }
    }

    const cbY = h - 20, cbW = Math.min(200, n * cell);
    for (let s = 0; s < 20; s++) {
      const frac = s / 19;
      svg += `<rect x="${padL + frac * cbW}" y="${cbY}" width="${cbW / 20 + 1}" height="9" fill="${corrColor(-1 + 2 * frac, true)}"/>`;
    }
    svg += `<text x="${padL}" y="${cbY - 3}" font-size="9.5" fill="#52627a">-1.0</text>`;
    svg += `<text x="${padL + cbW / 2}" y="${cbY - 3}" text-anchor="middle" font-size="9.5" fill="#52627a">0</text>`;
    svg += `<text x="${padL + cbW}" y="${cbY - 3}" text-anchor="end" font-size="9.5" fill="#52627a">+1.0</text>`;
    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".corr-cell").forEach(rect => {
      rect.addEventListener("mousemove", evt => {
        showTooltip(evt, "Sample Correlation", [
          ["Sample A", rect.dataset.r],
          ["Sample B", rect.dataset.c],
          ["Pearson r", rect.dataset.v]
        ]);
      });
      rect.addEventListener("mouseleave", hideTooltip);
    });
  }

  function renderLibrarySizeSvg(sqcObj, contrastVar) {
    const el = document.getElementById("diag-lib-plot");
    const legEl = document.getElementById("diag-lib-legend");
    if (!sqcObj || !sqcObj.rows || !sqcObj.rows.length) {
      el.innerHTML = `<div class="empty-state">No sample_qc.csv available for this cell type.</div>`;
      legEl.innerHTML = "";
      return;
    }

    const rows = unpackTable(sqcObj);
    const hasLib = rows.some(r => isFiniteNum(r.library_size));
    const sfCol = rows.some(r => isFiniteNum(r.size_factor)) ? "size_factor"
      : rows.some(r => isFiniteNum(r.norm_factor)) ? "norm_factor"
      : rows.some(r => isFiniteNum(r.n_cells)) ? "n_cells" : null;

    if (!hasLib) {
      el.innerHTML = `<div class="empty-state">library_size column not found in sample_qc.csv.</div>`;
      legEl.innerHTML = "";
      return;
    }

    const grpCol = contrastVar && rows[0] && (contrastVar in rows[0]) ? contrastVar : null;
    const levels = grpCol ? Array.from(new Set(rows.map(r => String(r[grpCol] ?? "NA")))) : [];
    const colMap = {};
    levels.forEach((lv, i) => { colMap[lv] = PALETTE[i % PALETTE.length]; });
    const colorOf = r => grpCol ? (colMap[String(r[grpCol] ?? "NA")] || COLORS.down) : COLORS.down;
    legEl.innerHTML = levels.length
      ? levels.map(lv => `<span class="legend-item"><span class="legend-swatch square" style="background:${colMap[lv]};"></span>${escHtml(grpCol)}: ${escHtml(lv)}</span>`).join("")
      : `<span class="legend-item"><span class="legend-swatch square" style="background:var(--down);"></span>Sample</span>`;

    const sorted = rows.slice().sort((a, b) => (b.library_size || 0) - (a.library_size || 0));
    const rowH = 22;
    const padL = 140, padT = 26, padB = 26, gap = 42;
    const panelW = 280;
    const w = padL + panelW + (sfCol ? gap + panelW : 0) + 28;
    const h = Math.max(150, padT + padB + sorted.length * rowH);
    const maxLib = Math.max(1, ...sorted.map(r => r.library_size || 0));
    const maxSf = sfCol ? Math.max(1e-6, ...sorted.map(r => r[sfCol] || 0)) : 1;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;
    svg += `<text x="${padL + panelW / 2}" y="16" text-anchor="middle" font-size="11.5" font-weight="700" fill="#14213d">Total Pseudobulk Library Size (counts)</text>`;
    if (sfCol) {
      svg += `<text x="${padL + panelW + gap + panelW / 2}" y="16" text-anchor="middle" font-size="11.5" font-weight="700" fill="#14213d">${escHtml(sfCol)}</text>`;
    }

    sorted.forEach((r, i) => {
      const y = padT + i * rowH;
      const col = colorOf(r);
      const libW = ((r.library_size || 0) / maxLib) * (panelW - 44);
      const lbl = String(r.sample || "").length > 18 ? String(r.sample).slice(0, 16) + "…" : String(r.sample || "");
      svg += `<g class="lib-row" data-sample="${escHtml(r.sample)}" data-lib="${fmtInt(r.library_size)}" data-sf="${sfCol ? fmtNum(r[sfCol], 3) : "—"}" data-grp="${grpCol ? escHtml(r[grpCol]) : "—"}" style="cursor:pointer;">`;
      svg += `<text x="${padL - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="10.5" fill="#14213d">${escHtml(lbl)}</text>`;
      svg += `<rect x="${padL}" y="${y + 3}" width="${libW}" height="${rowH - 6}" rx="2" fill="${col}" opacity="0.88"/>`;
      svg += `<text x="${padL + libW + 4}" y="${y + rowH / 2 + 3.5}" font-size="9.5" fill="#52627a">${fmtInt(r.library_size)}</text>`;
      if (sfCol) {
        const x2 = padL + panelW + gap;
        const sfW = ((r[sfCol] || 0) / maxSf) * (panelW - 44);
        svg += `<rect x="${x2}" y="${y + 3}" width="${sfW}" height="${rowH - 6}" rx="2" fill="${col}" opacity="0.72"/>`;
        svg += `<text x="${x2 + sfW + 4}" y="${y + rowH / 2 + 3.5}" font-size="9.5" fill="#52627a">${fmtNum(r[sfCol], 2)}</text>`;
      }
      svg += `</g>`;
    });
    svg += `</svg>`;
    el.innerHTML = svg;

    el.querySelectorAll(".lib-row").forEach(g => {
      g.addEventListener("mousemove", evt => {
        showTooltip(evt, g.dataset.sample, [
          ["Group", g.dataset.grp],
          ["Library size", g.dataset.lib],
          [sfCol || "Factor", g.dataset.sf]
        ]);
      });
      g.addEventListener("mouseleave", hideTooltip);
    });
  }

  function renderDispersionCanvas(dispObj, analysis, cellSafe) {
    const emptyEl = document.getElementById("diag-disp-empty");
    const wrapEl = document.getElementById("diag-disp-wrap");
    const legEl = document.getElementById("diag-disp-legend");
    const subEl = document.getElementById("diag-disp-sub");
    const gwWrap = document.getElementById("diag-disp-gw-wrap");
    const canvas = document.getElementById("diag-disp-canvas");

    if (!dispObj || !dispObj.rows || !dispObj.rows.length) {
      wrapEl.style.display = "none";
      gwWrap.style.display = "none";
      emptyEl.style.display = "block";
      emptyEl.textContent = "dispersion.csv was not found for this cell type. Re-run scripts/DGE_v3.py to generate interactive dispersion/BCV data.";
      legEl.innerHTML = "";
      subEl.textContent = "No interactive dispersion data available";
      canvasRegistry["diag-disp-canvas"] = null;
      return;
    }

    wrapEl.style.display = "";
    emptyEl.style.display = "none";

    const method = dispObj.method || "pydeseq2";
    const rows = unpackTable(dispObj);
    const searchTerms = parseSearchTerms(document.getElementById("diag-disp-search").value);
    const showGw = document.getElementById("diag-disp-show-gw").checked;

    // Cross-link DE statistics by gene symbol so hover shows live log2FC & FDR
    const deByGene = {};
    for (const d of getDeRows(analysis, cellSafe)) {
      if (d && d.gene !== undefined && d.gene !== null) deByGene[String(d.gene)] = d;
    }

    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const rect = canvas.getBoundingClientRect();
    const cssW = Math.max(320, rect.width || 600);
    const cssH = Math.max(300, rect.height || 390);
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, cssW, cssH);

    const pad = { top: 20, right: 24, bottom: 48, left: 66 };
    const plotW = cssW - pad.left - pad.right;
    const plotH = cssH - pad.top - pad.bottom;

    let xMin = Infinity, xMax = -Infinity, yMin = Infinity, yMax = -Infinity;
    const trendPts = [];
    const hitPts = [];
    const gwPts = [];
    const mainPts = [];
    let outlierCount = 0;

    if (method === "edger") {
      gwWrap.style.display = "none";
      const commonBcv = isFiniteNum(dispObj.common_bcv) && dispObj.common_bcv > 0 ? dispObj.common_bcv : null;
      const bcvVals = [];

      for (const r of rows) {
        if (!isFiniteNum(r.ave_log_cpm)) continue;
        const x = r.ave_log_cpm;
        if (x < xMin) xMin = x;
        if (x > xMax) xMax = x;

        const hasTag = isFiniteNum(r.tagwise_dispersion) && r.tagwise_dispersion > 0;
        const hasTrend = isFiniteNum(r.trended_dispersion) && r.trended_dispersion > 0;
        if (hasTag) {
          const bcv = Math.sqrt(r.tagwise_dispersion);
          const ly = Math.log10(bcv);
          if (ly < yMin) yMin = ly;
          if (ly > yMax) yMax = ly;
          bcvVals.push(bcv);
          const isOut = Boolean(r.is_outlier || r.ql_outlier);
          if (isOut) outlierCount++;
          const isMatch = matchesSearch(r.gene, searchTerms);
          mainPts.push({ x, ly, bcv, isOut, isMatch, raw: r });
        }
        if (hasTrend) {
          const tBcv = Math.sqrt(r.trended_dispersion);
          const tLy = Math.log10(tBcv);
          if (tLy < yMin) yMin = tLy;
          if (tLy > yMax) yMax = tLy;
          trendPts.push({ x, ly: tLy, val: tBcv, disp: r.trended_dispersion });
        }
      }
      if (commonBcv !== null) {
        const cLy = Math.log10(commonBcv);
        if (cLy < yMin) yMin = cLy;
        if (cLy > yMax) yMax = cLy;
      }

      if (!Number.isFinite(xMin) || !Number.isFinite(yMin)) {
        wrapEl.style.display = "none";
        emptyEl.style.display = "block";
        emptyEl.textContent = "No valid positive edgeR BCV estimates available.";
        return;
      }

      const xPad = ((xMax - xMin) || 1) * 0.05;
      const yPad = ((yMax - yMin) || 0.5) * 0.08;
      xMin -= xPad; xMax += xPad;
      yMin -= yPad; yMax += yPad;
      const sx = x => pad.left + ((x - xMin) / (xMax - xMin)) * plotW;
      const sy = ly => pad.top + plotH - ((ly - yMin) / (yMax - yMin)) * plotH;

      const xTicks = niceTicks(xMin, xMax, 6);
      const yTicks = log10DecadeTicks(yMin, yMax);

      ctx.strokeStyle = COLORS.grid;
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (const xt of xTicks) {
        const px = sx(xt);
        ctx.moveTo(px, pad.top); ctx.lineTo(px, pad.top + plotH);
      }
      for (const yt of yTicks) {
        const py = sy(yt.exp);
        ctx.moveTo(pad.left, py); ctx.lineTo(pad.left + plotW, py);
      }
      ctx.stroke();

      ctx.save();
      ctx.beginPath();
      ctx.rect(pad.left, pad.top, plotW, plotH);
      ctx.clip();

      // 1. Tagwise BCV points
      ctx.fillStyle = "#1f77b4";
      ctx.globalAlpha = 0.38;
      for (const p of mainPts) {
        if (p.isOut || p.isMatch) continue;
        const px = sx(p.x), py = sy(p.ly);
        ctx.beginPath(); ctx.arc(px, py, 2.3, 0, Math.PI * 2); ctx.fill();
        hitPts.push({ px, py, z: 1, raw: p.raw, isMatch: false });
      }
      // 2. Outliers (amber ring)
      ctx.globalAlpha = 0.9;
      for (const p of mainPts) {
        if (!p.isOut || p.isMatch) continue;
        const px = sx(p.x), py = sy(p.ly);
        ctx.fillStyle = "#1f77b4";
        ctx.beginPath(); ctx.arc(px, py, 3.4, 0, Math.PI * 2); ctx.fill();
        ctx.strokeStyle = "#d97706";
        ctx.lineWidth = 1.4;
        ctx.beginPath(); ctx.arc(px, py, 3.4, 0, Math.PI * 2); ctx.stroke();
        hitPts.push({ px, py, z: 3, raw: p.raw, isMatch: false });
      }
      // 3. Common BCV dashed line
      if (commonBcv !== null) {
        const py = sy(Math.log10(commonBcv));
        ctx.save();
        ctx.strokeStyle = "#333333";
        ctx.lineWidth = 1.6;
        ctx.setLineDash([6, 4]);
        ctx.beginPath(); ctx.moveTo(pad.left, py); ctx.lineTo(pad.left + plotW, py); ctx.stroke();
        ctx.restore();
      }
      // 4. Red Trended BCV curve
      trendPts.sort((a, b) => a.x - b.x);
      const trendScreen = trendPts.map(tp => ({ px: sx(tp.x), py: sy(tp.ly), x: tp.x, val: tp.val, disp: tp.disp }));
      if (trendScreen.length > 1) {
        ctx.globalAlpha = 1.0;
        ctx.strokeStyle = "#d62728";
        ctx.lineWidth = 2.4;
        ctx.beginPath();
        ctx.moveTo(trendScreen[0].px, trendScreen[0].py);
        for (let i = 1; i < trendScreen.length; i++) ctx.lineTo(trendScreen[i].px, trendScreen[i].py);
        ctx.stroke();
      }
      // 5. Search-highlighted gene gold rings + pill labels
      ctx.globalAlpha = 1.0;
      for (const p of mainPts) {
        if (!p.isMatch) continue;
        const px = sx(p.x), py = sy(p.ly);
        ctx.fillStyle = "#1f77b4";
        ctx.beginPath(); ctx.arc(px, py, 4.5, 0, Math.PI * 2); ctx.fill();
        ctx.strokeStyle = COLORS.gold;
        ctx.lineWidth = 2.2;
        ctx.beginPath(); ctx.arc(px, py, 6.2, 0, Math.PI * 2); ctx.stroke();
        ctx.font = "600 11px -apple-system, BlinkMacSystemFont, sans-serif";
        const lbl = String(p.raw.gene || "");
        const tw = ctx.measureText(lbl).width + 6;
        const lx = px + tw + 10 > pad.left + plotW ? px - tw - 8 : px + 8;
        const ly = Math.max(pad.top + 8, Math.min(pad.top + plotH - 8, py - 6));
        ctx.fillStyle = "rgba(255, 248, 225, 0.94)";
        ctx.fillRect(lx - 2, ly - 7, tw, 14);
        ctx.strokeStyle = COLORS.gold;
        ctx.lineWidth = 1;
        ctx.strokeRect(lx - 2, ly - 7, tw, 14);
        ctx.fillStyle = COLORS.text;
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(lbl, lx + 1, ly);
        hitPts.push({ px, py, z: 5, raw: p.raw, isMatch: true });
      }
      ctx.restore();

      // Frame, ticks, and axis labels
      ctx.strokeStyle = COLORS.axis;
      ctx.lineWidth = 1;
      ctx.strokeRect(pad.left, pad.top, plotW, plotH);
      ctx.fillStyle = COLORS.muted;
      ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      for (const xt of xTicks) ctx.fillText(String(xt), sx(xt), pad.top + plotH + 6);
      ctx.textAlign = "right"; ctx.textBaseline = "middle";
      for (const yt of yTicks) ctx.fillText(yt.label, pad.left - 7, sy(yt.exp));
      ctx.fillStyle = COLORS.text;
      ctx.font = "600 12px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      ctx.fillText("Average logCPM", pad.left + plotW / 2, cssH - 6);
      ctx.save();
      ctx.translate(16, pad.top + plotH / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      ctx.fillText("Biological coefficient of variation (BCV)", 0, 0);
      ctx.restore();

      // Median BCV for subtitle
      bcvVals.sort((a, b) => a - b);
      const medBcv = bcvVals.length ? bcvVals[Math.floor(bcvVals.length / 2)] : NaN;
      subEl.textContent = `edgeR · ${mainPts.length.toLocaleString()} genes${commonBcv !== null ? ` · Common BCV = ${commonBcv.toFixed(3)}` : ""}${Number.isFinite(medBcv) ? ` · Median BCV = ${medBcv.toFixed(3)}` : ""} · ${outlierCount} outlier(s)`;

      let legHtml = `<span class="legend-item"><span class="legend-swatch" style="background:#1f77b4;"></span>Tagwise BCV</span>`;
      if (trendScreen.length > 1) legHtml += `<span class="legend-item"><span style="display:inline-block;width:16px;height:3px;background:#d62728;vertical-align:middle;"></span>Trended BCV</span>`;
      if (commonBcv !== null) legHtml += `<span class="legend-item"><span style="display:inline-block;width:16px;border-top:2px dashed #333333;vertical-align:middle;"></span>Common BCV (${commonBcv.toFixed(3)})</span>`;
      if (outlierCount > 0) legHtml += `<span class="legend-item"><span class="legend-swatch" style="background:#1f77b4;border:2px solid #d97706;"></span>Outlier / QL outlier</span>`;
      legEl.innerHTML = legHtml;

      canvasRegistry["diag-disp-canvas"] = {
        method: "edger",
        pts: hitPts.sort((a, b) => a.z - b.z),
        trendScreen,
        commonBcv,
        deByGene,
        analysis,
        cellSafe
      };
    } else {
      // PyDESeq2 branch (log-log)
      gwWrap.style.display = "";
      for (const r of rows) {
        if (!isFiniteNum(r.mean_count) || r.mean_count <= 0) continue;
        const lx = Math.log10(r.mean_count);
        if (lx < xMin) xMin = lx;
        if (lx > xMax) xMax = lx;

        const hasGw = isFiniteNum(r.genewise_dispersion) && r.genewise_dispersion > 0;
        const hasFit = isFiniteNum(r.fitted_dispersion) && r.fitted_dispersion > 0;
        const hasFin = isFiniteNum(r.final_dispersion) && r.final_dispersion > 0;
        const isOut = Boolean(r.is_outlier);
        const isMatch = matchesSearch(r.gene, searchTerms);

        if (showGw && hasGw) {
          const ly = Math.log10(r.genewise_dispersion);
          if (ly < yMin) yMin = ly;
          if (ly > yMax) yMax = ly;
          gwPts.push({ lx, ly, raw: r });
        }
        if (hasFin) {
          const ly = Math.log10(r.final_dispersion);
          if (ly < yMin) yMin = ly;
          if (ly > yMax) yMax = ly;
          if (isOut) outlierCount++;
          mainPts.push({ lx, ly, isOut, isMatch, raw: r });
        } else if (hasGw) {
          if (isOut) outlierCount++;
          mainPts.push({ lx, ly: Math.log10(r.genewise_dispersion), isOut, isMatch, raw: r, gwOnly: true });
        }
        if (hasFit) {
          const tLy = Math.log10(r.fitted_dispersion);
          if (tLy < yMin) yMin = tLy;
          if (tLy > yMax) yMax = tLy;
          trendPts.push({ x: r.mean_count, lx, ly: tLy, disp: r.fitted_dispersion });
        }
      }

      if (!Number.isFinite(xMin) || !Number.isFinite(yMin)) {
        wrapEl.style.display = "none";
        emptyEl.style.display = "block";
        emptyEl.textContent = "No valid positive PyDESeq2 dispersion estimates available.";
        return;
      }

      const xPad = ((xMax - xMin) || 1) * 0.05;
      const yPad = ((yMax - yMin) || 1) * 0.08;
      xMin -= xPad; xMax += xPad;
      yMin -= yPad; yMax += yPad;
      const sx = lx => pad.left + ((lx - xMin) / (xMax - xMin)) * plotW;
      const sy = ly => pad.top + plotH - ((ly - yMin) / (yMax - yMin)) * plotH;

      const xTicks = log10DecadeTicks(xMin, xMax);
      const yTicks = log10DecadeTicks(yMin, yMax);

      ctx.strokeStyle = COLORS.grid;
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (const xt of xTicks) {
        const px = sx(xt.exp);
        ctx.moveTo(px, pad.top); ctx.lineTo(px, pad.top + plotH);
      }
      for (const yt of yTicks) {
        const py = sy(yt.exp);
        ctx.moveTo(pad.left, py); ctx.lineTo(pad.left + plotW, py);
      }
      ctx.stroke();

      ctx.save();
      ctx.beginPath();
      ctx.rect(pad.left, pad.top, plotW, plotH);
      ctx.clip();

      // 1. Gene-wise scatter (grey)
      if (showGw) {
        ctx.fillStyle = "#4d4d4d";
        ctx.globalAlpha = 0.24;
        for (const p of gwPts) {
          const px = sx(p.lx), py = sy(p.ly);
          ctx.beginPath(); ctx.arc(px, py, 2.0, 0, Math.PI * 2); ctx.fill();
        }
      }
      // 2. Final MAP scatter (blue)
      ctx.fillStyle = "#1f77b4";
      ctx.globalAlpha = 0.4;
      for (const p of mainPts) {
        if (p.gwOnly || p.isOut || p.isMatch) continue;
        const px = sx(p.lx), py = sy(p.ly);
        ctx.beginPath(); ctx.arc(px, py, 2.3, 0, Math.PI * 2); ctx.fill();
        hitPts.push({ px, py, z: 2, raw: p.raw, isMatch: false });
      }
      // 3. Dispersion outliers (blue fill + amber ring)
      ctx.globalAlpha = 0.9;
      for (const p of mainPts) {
        if (!p.isOut || p.isMatch) continue;
        const px = sx(p.lx), py = sy(p.ly);
        ctx.fillStyle = "#1f77b4";
        ctx.beginPath(); ctx.arc(px, py, 3.4, 0, Math.PI * 2); ctx.fill();
        ctx.strokeStyle = "#d97706";
        ctx.lineWidth = 1.4;
        ctx.beginPath(); ctx.arc(px, py, 3.4, 0, Math.PI * 2); ctx.stroke();
        hitPts.push({ px, py, z: 3, raw: p.raw, isMatch: false });
      }
      // 4. Red fitted trend curve
      trendPts.sort((a, b) => a.x - b.x);
      const trendScreen = trendPts.map(tp => ({ px: sx(tp.lx), py: sy(tp.ly), x: tp.x, disp: tp.disp, val: Math.sqrt(tp.disp) }));
      if (trendScreen.length > 1) {
        ctx.globalAlpha = 1.0;
        ctx.strokeStyle = "#d62728";
        ctx.lineWidth = 2.4;
        ctx.beginPath();
        ctx.moveTo(trendScreen[0].px, trendScreen[0].py);
        for (let i = 1; i < trendScreen.length; i++) ctx.lineTo(trendScreen[i].px, trendScreen[i].py);
        ctx.stroke();
      }
      // 5. Search-highlighted gene gold rings + pill labels
      ctx.globalAlpha = 1.0;
      for (const p of mainPts) {
        if (!p.isMatch) continue;
        const px = sx(p.lx), py = sy(p.ly);
        ctx.fillStyle = "#1f77b4";
        ctx.beginPath(); ctx.arc(px, py, 4.5, 0, Math.PI * 2); ctx.fill();
        ctx.strokeStyle = COLORS.gold;
        ctx.lineWidth = 2.2;
        ctx.beginPath(); ctx.arc(px, py, 6.2, 0, Math.PI * 2); ctx.stroke();
        ctx.font = "600 11px -apple-system, BlinkMacSystemFont, sans-serif";
        const lbl = String(p.raw.gene || "");
        const tw = ctx.measureText(lbl).width + 6;
        const lx = px + tw + 10 > pad.left + plotW ? px - tw - 8 : px + 8;
        const ly = Math.max(pad.top + 8, Math.min(pad.top + plotH - 8, py - 6));
        ctx.fillStyle = "rgba(255, 248, 225, 0.94)";
        ctx.fillRect(lx - 2, ly - 7, tw, 14);
        ctx.strokeStyle = COLORS.gold;
        ctx.lineWidth = 1;
        ctx.strokeRect(lx - 2, ly - 7, tw, 14);
        ctx.fillStyle = COLORS.text;
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(lbl, lx + 1, ly);
        hitPts.push({ px, py, z: 5, raw: p.raw, isMatch: true });
      }
      ctx.restore();

      // Frame, ticks, and axis labels
      ctx.strokeStyle = COLORS.axis;
      ctx.lineWidth = 1;
      ctx.strokeRect(pad.left, pad.top, plotW, plotH);
      ctx.fillStyle = COLORS.muted;
      ctx.font = "11px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      for (const xt of xTicks) ctx.fillText(xt.label, sx(xt.exp), pad.top + plotH + 6);
      ctx.textAlign = "right"; ctx.textBaseline = "middle";
      for (const yt of yTicks) ctx.fillText(yt.label, pad.left - 7, sy(yt.exp));
      ctx.fillStyle = COLORS.text;
      ctx.font = "600 12px -apple-system, BlinkMacSystemFont, sans-serif";
      ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      ctx.fillText("Mean normalized count", pad.left + plotW / 2, cssH - 6);
      ctx.save();
      ctx.translate(16, pad.top + plotH / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center"; ctx.textBaseline = "top";
      ctx.fillText("Dispersion", 0, 0);
      ctx.restore();

      subEl.textContent = `PyDESeq2 · ${rows.length.toLocaleString()} genes · ${outlierCount} dispersion outlier(s) · Hover for metrics, click to open in DE`;
      let legHtml = "";
      if (showGw) legHtml += `<span class="legend-item"><span class="legend-swatch" style="background:#4d4d4d;"></span>Gene-wise</span>`;
      legHtml += `<span class="legend-item"><span class="legend-swatch" style="background:#1f77b4;"></span>Final (MAP)</span>`;
      if (trendScreen.length > 1) legHtml += `<span class="legend-item"><span style="display:inline-block;width:16px;height:3px;background:#d62728;vertical-align:middle;"></span>Fitted trend</span>`;
      if (outlierCount > 0) legHtml += `<span class="legend-item"><span class="legend-swatch" style="background:#1f77b4;border:2px solid #d97706;"></span>Dispersion outlier</span>`;
      legEl.innerHTML = legHtml;

      canvasRegistry["diag-disp-canvas"] = {
        method: "pydeseq2",
        pts: hitPts.sort((a, b) => a.z - b.z),
        trendScreen,
        deByGene,
        analysis,
        cellSafe
      };
    }

    // Bind hover & click listeners once
    if (!canvas.dataset.bound) {
      canvas.dataset.bound = "1";
      canvas.addEventListener("mousemove", evt => {
        const reg = canvasRegistry["diag-disp-canvas"];
        if (!reg) { hideTooltip(); return; }
        const r = canvas.getBoundingClientRect();
        const mx = evt.clientX - r.left;
        const my = evt.clientY - r.top;

        // 1. Check nearest gene point (within 10px)
        let best = null, bestD2 = 100;
        for (let i = reg.pts.length - 1; i >= 0; i--) {
          const pt = reg.pts[i];
          const dx = pt.px - mx, dy = pt.py - my;
          const d2 = dx * dx + dy * dy;
          if (d2 < bestD2) { bestD2 = d2; best = pt; }
        }
        if (best) {
          const g = best.raw;
          const geneName = String(g.gene || "Gene");
          const de = reg.deByGene[geneName];
          if (reg.method === "edger") {
            const flags = [];
            if (g.is_outlier) flags.push("Outlier");
            if (g.ql_outlier) flags.push("QL Outlier");
            const title = flags.length ? `${geneName} [${flags.join(", ")}]` : geneName;
            const tagBcv = isFiniteNum(g.tagwise_dispersion) && g.tagwise_dispersion > 0 ? Math.sqrt(g.tagwise_dispersion) : null;
            const trBcv = isFiniteNum(g.trended_dispersion) && g.trended_dispersion > 0 ? Math.sqrt(g.trended_dispersion) : null;
            const pairs = [
              ["Average logCPM", fmtNum(g.ave_log_cpm, 3)],
              ["Tagwise BCV", tagBcv !== null ? `${fmtSig(tagBcv, 3)} (disp=${fmtSig(g.tagwise_dispersion, 3)})` : "—"],
              ["Trended BCV", trBcv !== null ? `${fmtSig(trBcv, 3)} (disp=${fmtSig(g.trended_dispersion, 3)})` : "—"]
            ];
            if (reg.commonBcv !== null) pairs.push(["Common BCV", fmtSig(reg.commonBcv, 3)]);
            if (tagBcv !== null && trBcv !== null && trBcv > 0) pairs.push(["BCV / Trend ratio", fmtNum(tagBcv / trBcv, 2) + "×"]);
            if (isFiniteNum(g.ql_dispersion)) pairs.push(["QL posterior disp (s2.post)", fmtSig(g.ql_dispersion, 3)]);
            if (isFiniteNum(g.ql_df_prior)) pairs.push(["QL prior df", `${fmtNum(g.ql_df_prior, 2)}${g.ql_outlier ? " (down-weighted)" : ""}`]);
            if (de) {
              pairs.push(["DE log2FC", fmtNum(de.log2FoldChange, 3)]);
              pairs.push(["DE FDR", fmtP(de.FDR)]);
            }
            pairs.push(["Action", "Click to view in DE tab"]);
            showTooltip(evt, title, pairs);
          } else {
            const title = g.is_outlier ? `${geneName} [Dispersion Outlier]` : geneName;
            const gwBcv = isFiniteNum(g.genewise_dispersion) && g.genewise_dispersion > 0 ? Math.sqrt(g.genewise_dispersion) : null;
            const finBcv = isFiniteNum(g.final_dispersion) && g.final_dispersion > 0 ? Math.sqrt(g.final_dispersion) : null;
            const pairs = [
              ["Mean normalized count", fmtSig(g.mean_count, 4)],
              ["Gene-wise dispersion", isFiniteNum(g.genewise_dispersion) ? `${fmtSig(g.genewise_dispersion, 3)}${gwBcv !== null ? ` (BCV=${fmtSig(gwBcv, 2)})` : ""}` : "—"],
              ["Fitted trend dispersion", fmtSig(g.fitted_dispersion, 3)],
              ["Final (MAP) dispersion", isFiniteNum(g.final_dispersion) ? `${fmtSig(g.final_dispersion, 3)}${finBcv !== null ? ` (BCV=${fmtSig(finBcv, 2)})` : ""}` : "—"]
            ];
            if (isFiniteNum(g.final_dispersion) && isFiniteNum(g.genewise_dispersion) && g.genewise_dispersion > 0) {
              pairs.push(["Shrinkage (Final / Gene-wise)", fmtNum(g.final_dispersion / g.genewise_dispersion, 2) + "×"]);
            }
            if (isFiniteNum(g.final_dispersion) && isFiniteNum(g.fitted_dispersion) && g.fitted_dispersion > 0) {
              pairs.push(["Ratio to trend (Final / Fitted)", fmtNum(g.final_dispersion / g.fitted_dispersion, 2) + "×"]);
            }
            pairs.push(["Dispersion outlier", g.is_outlier ? "Yes (unshrunk)" : "No"]);
            if (g.map_converged !== undefined && g.map_converged !== null) {
              pairs.push(["MAP converged", g.map_converged ? "Yes" : "No"]);
            }
            if (de) {
              pairs.push(["DE log2FC", fmtNum(de.log2FoldChange, 3)]);
              pairs.push(["DE FDR", fmtP(de.FDR)]);
            }
            pairs.push(["Action", "Click to view in DE tab"]);
            showTooltip(evt, title, pairs);
          }
          return;
        }

        // 2. Otherwise check distance to red trend curve (within 8px)
        const ts = reg.trendScreen || [];
        let bestSegD = 8, bestTrend = null;
        for (let i = 0; i < ts.length - 1; i++) {
          const a = ts[i], b = ts[i + 1];
          const dx = b.px - a.px, dy = b.py - a.py;
          const len2 = dx * dx + dy * dy;
          const t = len2 > 0 ? Math.max(0, Math.min(1, ((mx - a.px) * dx + (my - a.py) * dy) / len2)) : 0;
          const projX = a.px + t * dx, projY = a.py + t * dy;
          const d = Math.hypot(mx - projX, my - projY);
          if (d < bestSegD) {
            bestSegD = d;
            bestTrend = {
              x: a.x + t * (b.x - a.x),
              val: a.val + t * (b.val - a.val),
              disp: a.disp + t * (b.disp - a.disp)
            };
          }
        }
        if (bestTrend) {
          if (reg.method === "edger") {
            showTooltip(evt, "Trended BCV Curve", [
              ["Average logCPM", fmtNum(bestTrend.x, 2)],
              ["Trended BCV", fmtSig(bestTrend.val, 3)],
              ["Trended dispersion", fmtSig(bestTrend.disp, 3)]
            ]);
          } else {
            showTooltip(evt, "Fitted Dispersion Trend", [
              ["Mean count", fmtSig(bestTrend.x, 3)],
              ["Fitted dispersion", fmtSig(bestTrend.disp, 3)],
              ["Implied BCV (√disp)", fmtSig(bestTrend.val, 3)]
            ]);
          }
          return;
        }

        hideTooltip();
      });
      canvas.addEventListener("mouseleave", hideTooltip);
      canvas.addEventListener("click", evt => {
        const reg = canvasRegistry["diag-disp-canvas"];
        if (!reg || !reg.pts.length) return;
        const r = canvas.getBoundingClientRect();
        const mx = evt.clientX - r.left;
        const my = evt.clientY - r.top;
        let best = null, bestD2 = 100;
        for (let i = reg.pts.length - 1; i >= 0; i--) {
          const pt = reg.pts[i];
          const dx = pt.px - mx, dy = pt.py - my;
          const d2 = dx * dx + dy * dy;
          if (d2 < bestD2) { bestD2 = d2; best = pt; }
        }
        if (best && best.raw && best.raw.gene) {
          jumpToDe(reg.analysis, reg.cellSafe, String(best.raw.gene));
        }
      });
    }
  }

  function renderCooksSvg(cooksObj, sqcObj, contrastVar) {
    const el = document.getElementById("diag-cooks-plot");
    const legEl = document.getElementById("diag-cooks-legend");
    const subEl = document.getElementById("diag-cooks-sub");

    const sqcRows = sqcObj && sqcObj.rows ? unpackTable(sqcObj) : [];
    const sqcBySample = {};
    for (const r of sqcRows) {
      if (r.sample !== undefined && r.sample !== null) sqcBySample[String(r.sample)] = r;
    }

    const grpCol = contrastVar && sqcRows.length && (contrastVar in sqcRows[0]) ? contrastVar : null;
    const levels = grpCol ? Array.from(new Set(sqcRows.map(r => String(r[grpCol] ?? "NA")))) : [];
    const colMap = {};
    levels.forEach((lv, i) => { colMap[lv] = PALETTE[i % PALETTE.length]; });
    const colorOfSample = sName => {
      const meta = sqcBySample[String(sName)];
      if (grpCol && meta) return colMap[String(meta[grpCol] ?? "NA")] || COLORS.down;
      return COLORS.down;
    };

    const hasFullCooks = cooksObj && cooksObj.rows && cooksObj.rows.length > 0;
    let mode = "none";
    let plotRows = [];

    if (hasFullCooks) {
      plotRows = unpackTable(cooksObj).filter(r =>
        (isFiniteNum(r.q25) && r.q25 > 0) || (isFiniteNum(r.median) && r.median > 0) || (isFiniteNum(r.q99) && r.q99 > 0)
      );
      if (plotRows.length) mode = "boxplot";
    }
    if (mode === "none" && sqcRows.length) {
      plotRows = sqcRows.filter(r =>
        (isFiniteNum(r.median_cooks) && r.median_cooks > 0) ||
        (isFiniteNum(r.cooks_q95) && r.cooks_q95 > 0) ||
        (isFiniteNum(r.cooks_q99) && r.cooks_q99 > 0) ||
        (isFiniteNum(r.max_cooks) && r.max_cooks > 0)
      ).map(r => ({
        sample: r.sample,
        median: r.median_cooks,
        q95: r.cooks_q95,
        q99: r.cooks_q99,
        max: r.max_cooks,
        n_gt_1: r.n_cooks_gt_1,
        n_gt_5: r.n_cooks_gt_5
      })).sort((a, b) => (b.q99 || 0) - (a.q99 || 0));
      if (plotRows.length) mode = "quantiles";
    }

    if (mode === "none") {
      el.innerHTML = `<div class="empty-state">Cook's distance is a PyDESeq2-only diagnostic (not applicable to edgeR quasi-likelihood runs).</div>`;
      legEl.innerHTML = "";
      subEl.textContent = "Not applicable / no positive Cook's distances";
      return;
    }

    const posVals = [];
    for (const r of plotRows) {
      for (const k of (mode === "boxplot" ? ["whisker_low", "q25", "median", "q75", "q99", "whisker_high", "max"] : ["median", "q95", "q99", "max"])) {
        if (isFiniteNum(r[k]) && r[k] > 0) posVals.push(r[k]);
      }
    }
    if (!posVals.length) {
      el.innerHTML = `<div class="empty-state">No positive finite Cook's distances available.</div>`;
      legEl.innerHTML = "";
      return;
    }

    let yMin = Math.min(...posVals.map(v => Math.log10(v)));
    let yMax = Math.max(...posVals.map(v => Math.log10(v)));
    if (yMax < 0.05 && yMax > -1.0) yMax = 0.05; // keep D=1 guide visible when close
    const yPad = ((yMax - yMin) || 1) * 0.08;
    yMin -= yPad; yMax += yPad;

    const n = plotRows.length;
    const colW = Math.max(22, Math.min(54, Math.floor(500 / Math.max(1, n))));
    const padL = 62, padR = 24, padT = 22, padB = 96;
    const w = Math.max(460, padL + padR + n * colW);
    const h = 380;
    const plotW = w - padL - padR;
    const plotH = h - padT - padB;
    const sy = val => padT + plotH - ((Math.log10(val) - yMin) / (yMax - yMin)) * plotH;
    const yTicks = log10DecadeTicks(yMin, yMax);

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,BlinkMacSystemFont,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#ffffff"/>`;

    for (const yt of yTicks) {
      const py = padT + plotH - ((yt.exp - yMin) / (yMax - yMin)) * plotH;
      svg += `<line x1="${padL}" y1="${py}" x2="${padL + plotW}" y2="${py}" stroke="#edf1f7"/>`;
      svg += `<text x="${padL - 7}" y="${py + 4}" text-anchor="end" font-size="10.5" fill="#52627a">${escHtml(yt.label)}</text>`;
    }

    // Threshold guides D = 1 and D = 5 when in range
    if (0 >= yMin && 0 <= yMax) {
      const py1 = sy(1);
      svg += `<line x1="${padL}" y1="${py1}" x2="${padL + plotW}" y2="${py1}" stroke="#d97706" stroke-width="1.2" stroke-dasharray="5 4"/>`;
      svg += `<text x="${padL + plotW - 4}" y="${py1 - 4}" text-anchor="end" font-size="9.5" fill="#b45309">D = 1</text>`;
    }
    const log5 = Math.log10(5);
    if (log5 >= yMin && log5 <= yMax) {
      const py5 = sy(5);
      svg += `<line x1="${padL}" y1="${py5}" x2="${padL + plotW}" y2="${py5}" stroke="#d62728" stroke-width="1.2" stroke-dasharray="5 4"/>`;
      svg += `<text x="${padL + plotW - 4}" y="${py5 - 4}" text-anchor="end" font-size="9.5" fill="#b91c1c">D = 5</text>`;
    }

    svg += `<rect x="${padL}" y="${padT}" width="${plotW}" height="${plotH}" fill="none" stroke="#94a3b8"/>`;
    svg += `<text x="16" y="${padT + plotH / 2}" transform="rotate(-90 16 ${padT + plotH / 2})" text-anchor="middle" font-size="12" font-weight="600" fill="#14213d">Cook's distance (log scale)</text>`;

    const boxW = Math.max(8, Math.min(26, colW * 0.56));
    const stepX = plotW / Math.max(1, n);
    plotRows.forEach((r, i) => {
      const cx = padL + stepX * (i + 0.5);
      const col = colorOfSample(r.sample);
      const lbl = String(r.sample || "").length > 16 ? String(r.sample).slice(0, 14) + "…" : String(r.sample || "");

      svg += `<g class="cooks-col" data-idx="${i}" style="cursor:pointer;">`;
      // Full-height transparent hit target for effortless hovering
      svg += `<rect x="${padL + stepX * i}" y="${padT}" width="${stepX}" height="${plotH}" fill="transparent"/>`;

      if (mode === "boxplot") {
        if (isFiniteNum(r.whisker_low) && r.whisker_low > 0 && isFiniteNum(r.whisker_high) && r.whisker_high > 0) {
          const yLow = sy(r.whisker_low), yHigh = sy(r.whisker_high);
          svg += `<line x1="${cx}" y1="${yLow}" x2="${cx}" y2="${yHigh}" stroke="#475569" stroke-width="1.2"/>`;
          svg += `<line x1="${cx - boxW * 0.3}" y1="${yLow}" x2="${cx + boxW * 0.3}" y2="${yLow}" stroke="#475569" stroke-width="1.2"/>`;
          svg += `<line x1="${cx - boxW * 0.3}" y1="${yHigh}" x2="${cx + boxW * 0.3}" y2="${yHigh}" stroke="#475569" stroke-width="1.2"/>`;
        }
        if (isFiniteNum(r.q25) && r.q25 > 0 && isFiniteNum(r.q75) && r.q75 > 0) {
          const yTop = sy(r.q75), yBot = sy(r.q25);
          svg += `<rect x="${cx - boxW / 2}" y="${yTop}" width="${boxW}" height="${Math.max(1.5, yBot - yTop)}" rx="2" fill="${col}" fill-opacity="0.65" stroke="#1e293b" stroke-width="1"/>`;
        }
        if (isFiniteNum(r.median) && r.median > 0) {
          const yMed = sy(r.median);
          svg += `<line x1="${cx - boxW / 2}" y1="${yMed}" x2="${cx + boxW / 2}" y2="${yMed}" stroke="#0f172a" stroke-width="2.2"/>`;
        }
        if (isFiniteNum(r.q99) && r.q99 > 0) {
          const yQ99 = sy(r.q99);
          svg += `<polygon points="${cx},${yQ99 - 4.2} ${cx + 4.2},${yQ99} ${cx},${yQ99 + 4.2} ${cx - 4.2},${yQ99}" fill="#d62728" stroke="#ffffff" stroke-width="0.7"/>`;
        }
        if (isFiniteNum(r.max) && r.max > 0 && (!isFiniteNum(r.whisker_high) || r.max > r.whisker_high)) {
          const yMaxPt = sy(r.max);
          svg += `<circle cx="${cx}" cy="${yMaxPt}" r="3.2" fill="#ffffff" stroke="#1e293b" stroke-width="1.2"/>`;
        }
      } else {
        // Fallback quantile-marker plot from sample_qc.csv
        if (isFiniteNum(r.median) && r.median > 0 && isFiniteNum(r.max) && r.max > 0) {
          svg += `<line x1="${cx}" y1="${sy(r.median)}" x2="${cx}" y2="${sy(r.max)}" stroke="${col}" stroke-width="1.6"/>`;
        }
        if (isFiniteNum(r.median) && r.median > 0) {
          const yM = sy(r.median);
          svg += `<line x1="${cx - boxW * 0.38}" y1="${yM}" x2="${cx + boxW * 0.38}" y2="${yM}" stroke="#0f172a" stroke-width="2.2"/>`;
        }
        if (isFiniteNum(r.q95) && r.q95 > 0) {
          const y95 = sy(r.q95);
          svg += `<line x1="${cx - boxW * 0.28}" y1="${y95}" x2="${cx + boxW * 0.28}" y2="${y95}" stroke="${col}" stroke-width="1.8"/>`;
        }
        if (isFiniteNum(r.q99) && r.q99 > 0) {
          const y99 = sy(r.q99);
          svg += `<polygon points="${cx},${y99 - 4.2} ${cx + 4.2},${y99} ${cx},${y99 + 4.2} ${cx - 4.2},${y99}" fill="#d62728" stroke="#ffffff" stroke-width="0.7"/>`;
        }
        if (isFiniteNum(r.max) && r.max > 0) {
          svg += `<circle cx="${cx}" cy="${sy(r.max)}" r="3.2" fill="#ffffff" stroke="#1e293b" stroke-width="1.2"/>`;
        }
      }

      svg += `<text x="${cx}" y="${padT + plotH + 10}" transform="rotate(-45 ${cx} ${padT + plotH + 10})" text-anchor="end" font-size="10" fill="#14213d">${escHtml(lbl)}</text>`;
      svg += `</g>`;
    });

    svg += `</svg>`;
    el.innerHTML = svg;

    subEl.textContent = mode === "boxplot"
      ? `${plotRows.length} samples sorted by Q99 (from cooks_by_sample.csv) · hover for quantiles & top genes`
      : `${plotRows.length} samples sorted by Q99 (quantile summary from sample_qc.csv — re-run DGE_v3.py for full boxplots)`;

    let legHtml = levels.map(lv =>
      `<span class="legend-item"><span class="legend-swatch square" style="background:${colMap[lv]};"></span>${escHtml(grpCol)}: ${escHtml(lv)}</span>`
    ).join("");
    legHtml += `<span class="legend-item"><span style="display:inline-block;width:12px;height:2px;background:#0f172a;vertical-align:middle;"></span>Median</span>`;
    legHtml += `<span class="legend-item"><span style="display:inline-block;width:8px;height:8px;background:#d62728;transform:rotate(45deg);vertical-align:middle;"></span>Q99</span>`;
    legHtml += `<span class="legend-item"><span class="legend-swatch" style="background:#ffffff;border:1.5px solid #1e293b;"></span>Max</span>`;
    legEl.innerHTML = legHtml;

    el.querySelectorAll(".cooks-col").forEach(g => {
      g.addEventListener("mousemove", evt => {
        const r = plotRows[Number(g.dataset.idx)];
        const meta = sqcBySample[String(r.sample)] || {};
        const pairs = [];
        if (grpCol && meta[grpCol] !== undefined) pairs.push([grpCol, String(meta[grpCol])]);
        if (meta.donor !== undefined && meta.donor !== null) pairs.push(["Donor", String(meta.donor)]);
        if (isFiniteNum(meta.n_cells)) pairs.push(["Cells (n_cells)", fmtInt(meta.n_cells)]);
        if (isFiniteNum(meta.library_size)) pairs.push(["Library size", fmtInt(meta.library_size)]);
        if (isFiniteNum(meta.size_factor)) pairs.push(["Size factor", fmtNum(meta.size_factor, 3)]);
        if (isFiniteNum(r.n_valid)) pairs.push(["Valid genes", fmtInt(r.n_valid)]);
        pairs.push(["Median (Q50)", fmtSig(r.median, 3)]);
        if (isFiniteNum(r.q25) && isFiniteNum(r.q75)) pairs.push(["IQR (Q25 – Q75)", `${fmtSig(r.q25, 3)} – ${fmtSig(r.q75, 3)}`]);
        if (isFiniteNum(r.whisker_low) && isFiniteNum(r.whisker_high)) pairs.push(["Whiskers (1.5×IQR)", `${fmtSig(r.whisker_low, 3)} – ${fmtSig(r.whisker_high, 3)}`]);
        if (isFiniteNum(r.q95) || isFiniteNum(r.q99)) pairs.push(["Q95 / Q99", `${fmtSig(r.q95, 3)} / ${fmtSig(r.q99, 3)}`]);
        const maxStr = `${fmtSig(r.max, 3)}${r.max_gene ? ` (${r.max_gene})` : ""}`;
        pairs.push(["Max Cook's", maxStr]);
        if (isFiniteNum(r.n_gt_1) || isFiniteNum(r.n_gt_5)) pairs.push(["Genes D > 1 / D > 5", `${fmtInt(r.n_gt_1 || 0)} / ${fmtInt(r.n_gt_5 || 0)}`]);
        if (isFiniteNum(r.n_fliers)) pairs.push(["High fliers", fmtInt(r.n_fliers)]);
        if (r.top_genes) pairs.push(["Top influential genes", String(r.top_genes)]);
        showTooltip(evt, String(r.sample || "Sample"), pairs);
      });
      g.addEventListener("mouseleave", hideTooltip);
    });
  }

  function renderSampleQcTable(sqcObj, analysis, cellSafe) {
    const table = document.getElementById("diag-sqc-table");
    if (!sqcObj || !sqcObj.rows || !sqcObj.rows.length) {
      table.innerHTML = `<tbody><tr><td style="text-align:center;color:var(--text-muted);padding:16px;">No sample_qc.csv data available.</td></tr></tbody>`;
      return;
    }
    const cols = sqcObj.columns;
    const rows = unpackTable(sqcObj);
    const sortCol = cols.includes(STATE.sqcSort.col) ? STATE.sqcSort.col : cols[0];
    const sorted = sortRows(rows, sortCol, STATE.sqcSort.asc);

    let thead = "<thead><tr>";
    for (const c of cols) {
      const ind = sortCol === c ? (STATE.sqcSort.asc ? "▲" : "▼") : "";
      const isNum = rows.some(r => isFiniteNum(r[c]));
      thead += `<th class="${isNum ? "num" : ""}" data-col="${escHtml(c)}">${escHtml(c)}<span class="sort-ind">${ind}</span></th>`;
    }
    thead += "</tr></thead><tbody>";
    for (const r of sorted) {
      thead += "<tr>";
      for (const c of cols) {
        const v = r[c];
        if (isFiniteNum(v)) {
          thead += `<td class="num">${Math.abs(v) >= 100 && Number.isInteger(v) ? fmtInt(v) : fmtNum(v, 3)}</td>`;
        } else {
          thead += `<td>${escHtml(v ?? "—")}</td>`;
        }
      }
      thead += "</tr>";
    }
    thead += "</tbody>";
    table.innerHTML = thead;

    table.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const col = th.dataset.col;
        if (STATE.sqcSort.col === col) STATE.sqcSort.asc = !STATE.sqcSort.asc;
        else { STATE.sqcSort.col = col; STATE.sqcSort.asc = false; }
        renderSampleQcTable(sqcObj, analysis, cellSafe);
      });
    });
    document.getElementById("btn-export-sqc-csv").onclick = () => {
      exportCsv(sorted, cols, `sample_qc_${analysis}_${cellSafe}.csv`);
    };
  }

  // -------------------------------------------------------------------------
  // 9. Navigation, cross-tab deep links, and global event bindings
  // -------------------------------------------------------------------------
  function switchTab(tabName) {
    STATE.activeTab = tabName;
    document.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", b.dataset.tab === tabName));
    document.querySelectorAll(".tab-panel").forEach(p => p.classList.toggle("active", p.id === "tab-" + tabName));
    hideTooltip();
    // Re-render visible canvases because hidden tabs have width === 0 on initial load
    requestAnimationFrame(() => {
      if (tabName === "counts") renderCountsTab();
      else if (tabName === "de") renderDeTab();
      else if (tabName === "gsea") renderGseaTab();
      else if (tabName === "compare") { renderCompareTab(); renderCompareHeatmap(); }
      else if (tabName === "diagnostics") renderDiagnosticsTab();
    });
  }

  function jumpToDe(analysis, cellSafe, gene) {
    if (analysis) document.getElementById("de-analysis").value = analysis;
    if (cellSafe) document.getElementById("de-celltype").value = cellSafe;
    if (gene) {
      document.getElementById("de-search").value = gene;
      STATE.pinnedGenes.add(gene);
    }
    STATE.dePage = 1;
    switchTab("de");
  }

  function jumpToGsea(analysis, cellSafe) {
    if (analysis) document.getElementById("gsea-analysis").value = analysis;
    if (cellSafe) document.getElementById("gsea-celltype").value = cellSafe;
    STATE.gseaPage = 1;
    switchTab("gsea");
  }

  function boot() {
    // Show truncation disclosure banner if --max_genes_per_celltype or --max_pathways_per_set capped data
    if (META.truncation_notes && META.truncation_notes.length) {
      const el = document.getElementById("truncation-notice");
      el.style.display = "block";
      el.innerHTML = `<strong>Embedded Data Cap Notice:</strong> ${META.truncation_notes.length} table(s) were capped to keep HTML file size compact (ordered by strongest statistical signal). <details style="margin-top:4px;"><summary style="cursor:pointer;">View details</summary><ul style="margin:6px 0 0;padding-left:18px;">${META.truncation_notes.map(n => `<li>${escHtml(n)}</li>`).join("")}</ul></details>`;
    }

    // Wire tab bar
    document.querySelectorAll(".tab-btn").forEach(btn => {
      btn.addEventListener("click", () => switchTab(btn.dataset.tab));
    });

    // Wire quick glossary drawer
    const drawer = document.getElementById("glossary-drawer");
    document.getElementById("btn-toggle-glossary").addEventListener("click", () => {
      drawer.style.display = drawer.style.display === "none" ? "block" : "none";
    });
    document.getElementById("btn-close-glossary").addEventListener("click", () => {
      drawer.style.display = "none";
    });

    // Wire preset buttons uniformly across all filter bars
    document.querySelectorAll(".preset-btn").forEach(btn => {
      btn.addEventListener("click", () => {
        const target = document.getElementById(btn.dataset.target);
        if (!target) return;
        target.value = btn.dataset.val;
        target.dispatchEvent(new Event("input", { bubbles: true }));
      });
    });

    // Responsive redraw of active Canvas plots on window resize
    let resizeTimer = null;
    window.addEventListener("resize", () => {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(() => {
        if (STATE.activeTab === "de") renderDeTab();
        else if (STATE.activeTab === "gsea") renderGseaTab();
        else if (STATE.activeTab === "compare") renderCompareTab();
        else if (STATE.activeTab === "diagnostics") renderDiagnosticsTab();
      }, 150);
    });

    // Initialize all six tabs
    initOverview();
    initCountsTab();
    initDeTab();
    initGseaTab();
    initCompareTab();
    initDiagnosticsTab();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", boot);
  } else {
    boot();
  }
})();
"""


def render_html(payload):
    """
    Assemble the final self-contained HTML5 document combining the CSS styles,
    semantic 5-tab markup, safely escaped inline JSON payload, and interactive
    JavaScript workbench.

    Why:
        Embedding the JSON inside `<script id="dge-data" type="application/json">`
        keeps browser parsing fast and avoids evaluating data as JavaScript code.
    """
    meta = payload["meta"]
    title_esc = html.escape(meta["title"])
    css = build_css()
    body = build_html_body(meta)
    js = build_javascript()
    json_blob = safe_json_for_script(payload)

    return (
        "<!DOCTYPE html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '  <meta charset="UTF-8">\n'
        '  <meta name="viewport" content="width=device-width, initial-scale=1.0">\n'
        f"  <title>{title_esc}</title>\n"
        f"  <style>{css}</style>\n"
        "</head>\n"
        "<body>\n"
        f"{body}\n"
        f'<script id="dge-data" type="application/json">{json_blob}</script>\n'
        f"<script>{js}</script>\n"
        "</body>\n"
        "</html>\n"
    )


# ---------------------------------------------------------------------------
# Main CLI entrypoint
# ---------------------------------------------------------------------------

def main(argv=None):
    """
    Run the end-to-end report builder: parse CLI options, ingest DGE/GSEA/
    comparison/inspection outputs, render the self-contained interactive HTML
    workbench, and print a concise build summary to stdout.
    """
    args = parse_args(argv)
    payload, output_path = build_report_payload(args)
    html_doc = render_html(payload)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(html_doc, encoding="utf-8")

    meta = payload["meta"]
    size_kb = output_path.stat().st_size / 1024.0
    print(f"Wrote comprehensive interactive HTML report: {output_path} ({size_kb:.1f} KB)")
    print(
        f"  Mode: {meta['mode']} | Annotation: {meta['annotation']} | "
        f"Analyses: {len(meta['analyses'])} | Cell types: {len(meta['cell_types'])} | "
        f"Gene-set collections: {len(meta['gene_sets'])}"
    )
    print(
        f"  Optional features detected — Cell Counts: {meta['has_cell_counts']}, "
        f"Global DE FDR: {meta['has_global_de_fdr']}, "
        f"Global GSEA FDR: {meta['has_global_gsea_fdr']}, "
        f"Shrunken LFC: {meta['has_shrunk_lfc']}, "
        f"Model Diagnostics: {meta['has_inspection']}"
    )
    if meta["truncation_notes"]:
        print(f"  Note: {len(meta['truncation_notes'])} table(s) capped by --max_* flags.")
    return output_path


if __name__ == "__main__":
    main()
