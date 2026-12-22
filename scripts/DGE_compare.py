#!/usr/bin/env python3
"""
Collate and compare differential expression (DE) and gene set enrichment
analysis (GSEA) outputs across multiple completed DGE analysis directories.

Description
-----------
Downstream single-cell perturbation studies routinely run sensitivity analyses,
method comparisons (e.g., PyDESeq2 vs. edgeR), biological subset analyses
(e.g., ex vivo tissue vs. organoids), or alternative blocking designs. This
script gathers those independent `scripts/DGE_v3.py` output trees into
harmonized long- and wide-format tables and computes pairwise effect-size
(`log2FoldChange`), test-statistic (`stat`), and pathway enrichment (`NES`)
concordance metrics so downstream reporting (`scripts/DGE_report.py`) and
manual review operate on a single consistent schema.

Inputs (read-only; produced by scripts/DGE_v3.py)
-------------------------------------------------
For each directory listed in `--analysis_dirs`:
- `<analysis_dir>/<annotation>_DE_GSEA_summary.csv`
    Required column: `cell_type` (optional `cell_type_safe`, derived via
    `safe_filename()` if absent).
- `<analysis_dir>/DE/<annotation>/*_all_genes.csv`
    Required columns: `gene`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`,
    `pval`, `FDR`.
- `<analysis_dir>/GSEA/<annotation>/<cell_type>/<gene_set>/all_pathways.csv`
    Required columns: `Term`, `NES`, `FDR q-val` (optional: `ES`, `NOM p-val`,
    `FWER p-val`, `Tag %`, `Gene %`, `Lead_genes`).
- `<analysis_dir>/<input_stem>_<annotation_safe>_counts.csv` (optional)
    Cell counts per annotation label x sample after initial sample/contrast
    filtering; discovered automatically via `<annotation_safe>_run_manifest.json`
    (or filename glob) and copied into `<outdir>/cell_counts/`.
- `<analysis_dir>/<annotation_safe>_sample_design.csv` (optional)
    Sample-level metadata table copied alongside cell counts into
    `<outdir>/cell_counts/` for downstream reporting.

Outputs (written under `<outdir>/`)
-----------------------------------
  comparison_manifest.json                     Provenance manifest (comparison name, analyses, directories, annotation, copied counts paths)
  analysis_summary_long.csv                    Stacked per-analysis DE/GSEA/QC summary rows (when summaries exist)
  analysis_summary_wide.csv                    Per-cell-type side-by-side summary keyed by `cell_type_safe`
  cell_counts/
      <analysis_safe>_counts.csv               Copied cell-type x sample cell count matrix for each analysis (when present)
      <analysis_safe>_sample_design.csv        Copied sample-level design table for each analysis (when present)
  DE/
      all_DE_long.csv                          Concatenated long-format DE results across all analyses and cell types
      pairwise_log2FC_concordance.csv          Pairwise Pearson/Spearman log2FC correlation and direction agreement
      pairwise_stat_concordance.csv            Pairwise Pearson/Spearman signed test-statistic correlation
      by_cell_type/<cell_type_safe>.csv        Wide per-gene DE comparison table with reference-relative deltas
  GSEA/
      all_GSEA_long.csv                        Concatenated long-format GSEA results across analyses, cell types, and libraries
      pairwise_NES_concordance.csv             Pairwise Pearson/Spearman NES correlation and shared-pathway direction agreement
      by_cell_type/<cell_type_safe>/<gene_set_safe>.csv
                                               Wide per-pathway GSEA comparison table with reference-relative NES deltas

This script is strictly read-only with respect to source analysis directories
and never modifies any upstream DE or GSEA results.
"""

import argparse
import json
import re
import shutil
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# General filesystem, CLI, and schema-validation utilities
# ---------------------------------------------------------------------------

def safe_filename(value):
    """
    Convert an arbitrary string label into a deterministic, filesystem-safe
    filename component.

    Why:
        Cell-type labels and comparison names frequently contain spaces,
        slashes, or parentheses (e.g. "Neurons (L2/3)"). Sanitizing them with
        the exact same regex used in DGE_v3.py ensures that summary keys,
        per-cell-type DE CSVs, and GSEA directory names match deterministically.

    Parameters
    ----------
    value : Any
        Raw label to sanitize.

    Returns
    -------
    str
        Cleaned string containing only word characters, hyphens, and dots,
        with leading/trailing underscores and dots stripped.
    """
    value = str(value).strip()
    # Replace runs of non-word/non-dot/non-hyphen characters with a single '_'
    value = re.sub(r"[^\w.-]+", "_", value)
    # Collapse consecutive underscores so separators stay readable and canonical
    value = re.sub(r"_+", "_", value)
    return value.strip("_.")


def parse_args():
    """
    Parse command-line arguments defining which analyses to compare, which
    analysis serves as the prespecified reference, and which reporting/
    concordance thresholds to apply.

    Why:
        Decoupling directory paths (--analysis_dirs) from human-readable labels
        (--analysis_names) allows clean column prefixes (e.g. `exvivo_FDR`)
        regardless of directory layout. Exposing concordance thresholds on the
        CLI ensures sensitivity analyses are transparent and reproducible.
    """
    p = argparse.ArgumentParser(
        description=(
            "Collate per-cell-type DE and GSEA outputs across multiple "
            "completed DGE_v3.py analysis directories and compute pairwise "
            "effect-size, test-statistic, and pathway NES concordance metrics."
        )
    )
    # Ordered list of source DGE analysis directories (must align 1:1 with --analysis_names)
    p.add_argument(
        "--analysis_dirs",
        nargs="+",
        required=True,
        help=(
            "One or more paths to completed DGE_v3.py analysis directories "
            "(e.g. .../DGE/exvivo_major .../DGE/organoid_major). Must match "
            "the order and length of --analysis_names."
        ),
    )
    # Short identifiers used to prefix wide-table columns and label pairwise rows
    p.add_argument(
        "--analysis_names",
        nargs="+",
        required=True,
        help=(
            "Human-readable labels corresponding 1:1 to --analysis_dirs, used "
            "as column prefixes in wide tables and labels in pairwise concordance outputs."
        ),
    )
    # Annotation granularity shared across all compared analyses (e.g., cell_type_major)
    p.add_argument(
        "--annotation",
        required=True,
        help="Cell-type annotation level shared across all input analyses (e.g. 'cell_type_major' or 'cell_type_minor').",
    )
    # Primary analysis against which deltas (analysis - reference) and default sort order are computed
    p.add_argument(
        "--reference_analysis",
        required=True,
        help=(
            "Name of the primary/reference analysis used to compute reference-relative "
            "deltas and default sort ordering. Must be included in --analysis_names."
        ),
    )
    # Descriptive identifier persisted to comparison_manifest.json for provenance
    p.add_argument(
        "--comparison_name",
        required=True,
        help="Descriptive name for this comparison recorded in comparison_manifest.json (e.g. 'biological_subsets').",
    )
    # Destination directory for all collated tables and concordance summaries
    p.add_argument(
        "--outdir",
        required=True,
        help="Destination directory where collated long/wide tables, concordance CSVs, and manifest will be written.",
    )
    # Lenient FDR threshold (default 0.20) for cross-analysis concordance checks
    # so underpowered secondary subsets can still be evaluated for replication
    p.add_argument(
        "--concordance_fdr",
        type=float,
        default=0.2,
        help=(
            "FDR threshold used to define significant DE genes and GSEA pathways "
            "when measuring cross-analysis overlap and directional concordance (default: 0.2)."
        ),
    )
    # Effect-size cutoff used to identify genes with biologically notable shifts
    p.add_argument(
        "--min_logFC",
        type=float,
        default=0.5,
        help=(
            "Minimum absolute log2FoldChange required for a gene to count toward "
            "effect-size concordance metrics (default: 0.5)."
        ),
    )
    # Unadjusted nominal p-value threshold for exploratory pairwise direction agreement
    p.add_argument(
        "--concordance_pval",
        type=float,
        default=0.05,
        help=(
            "Nominal (unadjusted) p-value threshold used for exploratory shared-nominal "
            "DE direction concordance (default: 0.05)."
        ),
    )
    return p.parse_args()


def require_columns(df, columns, path):
    """
    Fail fast if a required set of columns is missing from an input CSV.

    Why:
        Explicit schema validation prevents opaque KeyErrors deep inside merge
        or concordance calculations and points directly to the offending file.

    Parameters
    ----------
    df : pandas.DataFrame
        Loaded table to validate.
    columns : Iterable[str]
        Column names that must be present in `df`.
    path : Path or str
        Source file path included in the error message for debugging.
    """
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(f"Missing columns {missing} in {path}")


# ---------------------------------------------------------------------------
# Summary-table discovery, loading, and wide reshaping
# ---------------------------------------------------------------------------

def find_de_files(analysis_dir, annotation):
    """
    Locate all per-cell-type complete DE result tables (`*_all_genes.csv`) for
    a given analysis directory and annotation granularity.

    Why:
        Uses `*_all_genes.csv` (the unfiltered tested universe) rather than
        `*_significant.csv` so cross-analysis correlations and directional
        checks are not biased by truncation/selection.
    """
    root = Path(analysis_dir) / "DE" / annotation
    if not root.exists():
        return []
    return sorted(root.glob("*_all_genes.csv"))


def cell_type_from_de_filename(path):
    """
    Extract the sanitized cell-type identifier from `<cell_type>_all_genes.csv`.

    Why:
        DGE_v3.py encodes the cell-type identity in the filename prefix using
        `safe_filename()`. Validating the expected suffix guards against
        accidentally ingesting unrelated CSVs (e.g. `all_celltypes_global_fdr.csv`).
    """
    suffix = "_all_genes.csv"
    if not path.name.endswith(suffix):
        raise ValueError(f"Unexpected DE filename: {path}")
    return path.name[:-len(suffix)]


def load_summary(analysis_dir, analysis_name, annotation):
    """
    Load one analysis's `<annotation>_DE_GSEA_summary.csv` and standardize its
    analysis-identifier and sanitized cell-type columns.

    Why:
        Older DGE runs wrote only raw `cell_type` (e.g., "Excitatory Neurons")
        in the summary CSV while naming DE/GSEA files using `safe_filename()`
        ("Excitatory_Neurons"). Ensuring `cell_type_safe` always exists lets
        downstream wide summaries align seamlessly with DE and GSEA tables.
    """
    path = Path(analysis_dir) / f"{annotation}_DE_GSEA_summary.csv"
    if not path.exists():
        print(f"WARNING: summary missing: {path}")
        return None
    df = pd.read_csv(path)
    require_columns(df, ["cell_type"], path)
    # Backfill sanitized cell-type key for compatibility with pre-audit DGE outputs
    if "cell_type_safe" not in df.columns:
        df["cell_type_safe"] = df["cell_type"].map(safe_filename)
    # Overwrite or prepend analysis / analysis_name with the user-supplied
    # comparison label so colliding internal analysis names cannot merge into
    # the same slot and schema matches DE/GSEA long tables ("analysis").
    if "analysis_name" not in df.columns:
        df.insert(0, "analysis_name", analysis_name)
    else:
        df["analysis_name"] = analysis_name
    if "analysis" not in df.columns:
        df.insert(0, "analysis", analysis_name)
    else:
        df["analysis"] = analysis_name
    df["analysis_dir"] = analysis_name
    return df


def collect_summaries(analysis_dirs, analysis_names, annotation):
    """
    Stack per-analysis summary CSVs vertically into a single long-format table.

    Why:
        `pd.concat(..., sort=False)` preserves union schemas cleanly when
        different analyses contain method-specific diagnostic columns (e.g.,
        PyDESeq2 Cook's metrics vs. edgeR BCV/QL metrics).
    """
    frames = []

    for analysis_dir, analysis_name in zip(
        analysis_dirs,
        analysis_names,
    ):
        df = load_summary(
            analysis_dir,
            analysis_name,
            annotation,
        )
        if df is not None:
            frames.append(df)

    return (
        pd.concat(
            frames,
            ignore_index=True,
            sort=False,
        )
        if frames
        else pd.DataFrame()
    )


def make_summary_wide(summary_long, analyses):
    """
    Pivot the long-format analysis summary into one row per cell type with
    `<analysis>_<metric>` columns for side-by-side comparison.

    Why:
        Keying rows on `cell_type_safe` guarantees exact join parity with
        `DE/by_cell_type/<cell_type>.csv` and `GSEA/by_cell_type/<cell_type>/`,
        while retaining the human-readable `cell_type_label` for reports.
    """
    if summary_long.empty:
        return pd.DataFrame()

    # Identifier/design columns are not repeated as per-analysis metric columns
    id_cols = {
        "analysis",
        "analysis_name",
        "analysis_dir",
        "method",
        "cell_type",
        "cell_type_safe",
        "formula",
        "contrast_variable",
        "contrast_test",
        "contrast_reference",
    }
    value_cols = [c for c in summary_long.columns if c not in id_cols]
    parts = []

    # Use sanitized key when available so raw labels with spaces/punctuation
    # align deterministically with DE and GSEA file identifiers
    key_col = "cell_type_safe" if "cell_type_safe" in summary_long.columns else "cell_type"
    cell_keys = sorted(summary_long[key_col].dropna().astype(str).unique())

    for cell_key in cell_keys:
        sub = summary_long[summary_long[key_col].astype(str) == cell_key]
        # Preserve original display label alongside the canonical sanitized key
        raw_label = (
            sub["cell_type"].dropna().astype(str).iloc[0]
            if not sub["cell_type"].dropna().empty
            else cell_key
        )
        row = {"cell_type": cell_key, "cell_type_label": raw_label}
        # Populate metrics in the exact user-specified analysis order
        for analysis in analyses:
            a = sub[sub["analysis_dir"] == analysis]
            if a.empty:
                continue
            rec = a.iloc[0]
            for col in value_cols:
                row[f"{analysis}_{col}"] = rec.get(col, np.nan)
        parts.append(row)
    return pd.DataFrame(parts)


# ---------------------------------------------------------------------------
# Cell-count matrix & sample-design discovery and copying
# ---------------------------------------------------------------------------

def load_source_run_manifest(analysis_dir, annotation):
    """
    Read `<annotation_safe>_run_manifest.json` (or legacy `run_manifest.json`)
    from a `DGE_v3.py` directory if available, returning `{}` otherwise.

    Why:
        The manifest records the exact `input_file` path used by `DGE_v3.py`,
        allowing deterministic resolution of `<input_stem>_<annotation_safe>_counts.csv`
        even if multiple `.h5ad` inputs were written into the same directory.
    """
    root = Path(analysis_dir)
    ann_safe = safe_filename(annotation)
    for candidate in (
        root / f"{ann_safe}_run_manifest.json",
        root / f"{annotation}_run_manifest.json",
        root / "run_manifest.json",
    ):
        if candidate.is_file():
            try:
                data = json.loads(candidate.read_text(encoding="utf-8"))
                if isinstance(data, dict):
                    return data
            except (OSError, json.JSONDecodeError):
                pass
    return {}


def find_cell_counts_file(analysis_dir, annotation, manifest=None):
    """
    Locate `<input_stem>_<annotation_safe>_counts.csv` inside a `DGE_v3.py`
    output directory without requiring the user to supply the input `.h5ad` stem.

    Why:
        `DGE_v3.py` prefixes the post-filtering cell-type x sample count table
        with `Path(args.input_file).stem`. Resolving that stem from
        `run_manifest.json` first and falling back to top-level
        `*_<annotation_safe>_counts.csv` globbing lets `DGE_compare.py` archive
        per-analysis cell counts automatically while ignoring gene-level
        pseudobulk count matrices stored under `pseudobulk/<annotation>/`.
    """
    root = Path(analysis_dir)
    ann_safe = safe_filename(annotation)
    if manifest is None:
        manifest = load_source_run_manifest(root, annotation)

    # 1. Exact resolution via manifest["input_file"] stem when available
    input_file = manifest.get("input_file") if isinstance(manifest, dict) else None
    if input_file:
        stem = Path(str(input_file)).stem
        for suffix_ann in (ann_safe, annotation):
            exact = root / f"{stem}_{suffix_ann}_counts.csv"
            if exact.is_file():
                return exact

    # 2. Top-level glob matching *_<annotation_safe>_counts.csv (or raw annotation)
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
        # Pick most recently modified file and warn when multiple stems share one folder
        matches.sort(key=lambda p: p.stat().st_mtime, reverse=True)
        print(
            f"WARNING: multiple cell counts files found in {root} for annotation "
            f"'{annotation}'; using most recent: {matches[0].name}"
        )
        return matches[0]
    return None


def find_sample_design_file(analysis_dir, annotation):
    """
    Locate `<annotation_safe>_sample_design.csv` (or legacy `sample_design.csv`)
    in a `DGE_v3.py` directory if present.

    Why:
        Copying sample-level metadata alongside the cell-count matrix preserves
        contrast-group and donor annotations when `<outdir>` is moved offline.
    """
    root = Path(analysis_dir)
    ann_safe = safe_filename(annotation)
    for candidate in (
        root / f"{ann_safe}_sample_design.csv",
        root / f"{annotation}_sample_design.csv",
        root / "sample_design.csv",
    ):
        if candidate.is_file():
            return candidate
    return None


def copy_cell_counts_and_designs(analysis_dirs, analysis_names, annotation, outdir):
    """
    Discover and copy per-analysis `<input_stem>_<annotation_safe>_counts.csv`
    and `<annotation_safe>_sample_design.csv` files into `<outdir>/cell_counts/`.

    Why:
        Archiving lightweight cell-count and sample-design CSVs directly inside
        `<outdir>/cell_counts/` makes the comparison directory self-contained so
        `DGE_comprehensive.py` can render the Cell Counts tab even when the
        original `DGE_v3.py` output directories are no longer mounted.
    """
    out_root = Path(outdir)
    counts_dir = out_root / "cell_counts"
    copied_counts = {}
    copied_designs = {}
    min_cells_by_analysis = {}

    # Guard against two distinct analysis names collapsing to the same safe slug
    used_slugs = {}
    for analysis_dir, analysis in zip(analysis_dirs, analysis_names):
        slug = safe_filename(analysis)
        if slug in used_slugs and used_slugs[slug] != analysis:
            raise ValueError(
                f"Analysis names '{used_slugs[slug]}' and '{analysis}' collide "
                f"after filename sanitization ('{slug}')."
            )
        used_slugs[slug] = analysis

        manifest = load_source_run_manifest(analysis_dir, annotation)
        if isinstance(manifest, dict) and manifest.get("min_cells_per_sample") is not None:
            try:
                min_cells_by_analysis[analysis] = int(manifest["min_cells_per_sample"])
            except (TypeError, ValueError):
                pass

        src_counts = find_cell_counts_file(analysis_dir, annotation, manifest=manifest)
        if src_counts is not None:
            counts_dir.mkdir(parents=True, exist_ok=True)
            dst_counts = counts_dir / f"{slug}_counts.csv"
            if src_counts.resolve() != dst_counts.resolve():
                shutil.copy2(src_counts, dst_counts)
            copied_counts[analysis] = str(dst_counts.relative_to(out_root))

        src_design = find_sample_design_file(analysis_dir, annotation)
        if src_design is not None:
            counts_dir.mkdir(parents=True, exist_ok=True)
            dst_design = counts_dir / f"{slug}_sample_design.csv"
            if src_design.resolve() != dst_design.resolve():
                shutil.copy2(src_design, dst_design)
            copied_designs[analysis] = str(dst_design.relative_to(out_root))

    return {
        "cell_counts_files": copied_counts,
        "sample_design_files": copied_designs,
        "min_cells_per_sample": min_cells_by_analysis,
    }


# ---------------------------------------------------------------------------
# Differential expression (DE) loading, directional classification, and
# cross-analysis concordance
# ---------------------------------------------------------------------------

def collect_de(analysis_dirs, analysis_names, annotation):
    """
    Read every per-cell-type `*_all_genes.csv` across all analyses and combine
    them into a standardized long-format DataFrame.

    Why:
        Restricting to the 7 canonical DE schema columns (`gene`, `baseMean`,
        `log2FoldChange`, `lfcSE`, `stat`, `pval`, `FDR`) ensures PyDESeq2 and
        edgeR runs concatenate cleanly without unexpected column drift.
    """
    frames = []
    for analysis_dir, analysis in zip(analysis_dirs, analysis_names):
        for path in find_de_files(analysis_dir, annotation):
            df = pd.read_csv(path)
            require_columns(
                df,
                [
                    "gene",
                    "baseMean",
                    "log2FoldChange",
                    "lfcSE",
                    "stat",
                    "pval",
                    "FDR",
                ],
                path,
            )

            df = df[
                [
                    "gene",
                    "baseMean",
                    "log2FoldChange",
                    "lfcSE",
                    "stat",
                    "pval",
                    "FDR",
                ]
            ].copy()
            # Prepend provenance keys identifying which cell type and analysis produced each row
            df.insert(0, "cell_type", cell_type_from_de_filename(path))
            df.insert(0, "analysis", analysis)
            frames.append(df)
    return pd.concat(frames, ignore_index=True, sort=False) if frames else pd.DataFrame()


def classify_direction(values):
    """
    Classify the directional agreement of a 1D collection of signed effect
    estimates (e.g., log2FoldChange or NES) across analyses.

    Why:
        Distinguishing `NOT_TESTED` (all NaN), `ZERO_ONLY` (all exact zeros),
        `CONSISTENT_POSITIVE`, `CONSISTENT_NEGATIVE`, and `MIXED_DIRECTION`
        prevents exact zeros or missing entries from being misrepresented as
        consistent biological regulation.
    """
    vals = pd.Series(values, dtype=float).dropna()
    if vals.empty:
        return "NOT_TESTED"
    signs = np.sign(vals[vals != 0])
    if signs.empty:
        return "ZERO_ONLY"
    if (signs > 0).all():
        return "CONSISTENT_POSITIVE"
    if (signs < 0).all():
        return "CONSISTENT_NEGATIVE"
    return "MIXED_DIRECTION"


def classify_direction_matrix(df_values):
    """
    Vectorized row-wise equivalent of `classify_direction()` operating over a
    2D numeric DataFrame (rows = genes or pathways, columns = analyses).

    Why:
        Running row-wise Python `.apply(classify_direction, axis=1)` over
        15,000–30,000 genes per cell type allocates tens of thousands of
        temporary pandas Series objects. Vectorized NumPy boolean masks yield
        identical labels orders of magnitude faster while treating ±inf as
        non-finite (untested).
    """
    if df_values.shape[1] == 0:
        return pd.Series("NOT_TESTED", index=df_values.index, dtype=object)
    arr = df_values.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    finite = np.isfinite(arr)
    has_any = finite.any(axis=1)
    has_pos = (finite & (arr > 0)).any(axis=1)
    has_neg = (finite & (arr < 0)).any(axis=1)
    # Default to MIXED_DIRECTION, then overwrite the four mutually exclusive non-mixed states
    out = np.full(arr.shape[0], "MIXED_DIRECTION", dtype=object)
    out[~has_any] = "NOT_TESTED"
    out[has_any & ~has_pos & ~has_neg] = "ZERO_ONLY"
    out[has_pos & ~has_neg] = "CONSISTENT_POSITIVE"
    out[has_neg & ~has_pos] = "CONSISTENT_NEGATIVE"
    return pd.Series(out, index=df_values.index, dtype=object)


def _nonzero_same_direction(series_a, series_b):
    """
    Element-wise check returning True only when both values are finite,
    strictly non-zero, and share the same sign.

    Why:
        Naive `np.sign(a) == np.sign(b)` evaluates `0.0 == 0.0` as True,
        falsely crediting zero-effect genes or pathways as directionally
        concordant. Requiring non-zero values eliminates that artifact.
    """
    a = pd.to_numeric(series_a, errors="coerce")
    b = pd.to_numeric(series_b, errors="coerce")
    return a.notna() & b.notna() & (a != 0) & (b != 0) & (np.sign(a) == np.sign(b))


def make_de_wide_for_cell(de_cell, analyses, reference_analysis, concordance_fdr, min_logFC):
    """
    Build the per-cell-type wide DE comparison table merging all analyses on
    `gene` and annotating cross-analysis testing, significance, pairwise
    overlap, directional agreement, and reference-relative differences.

    Why:
        An outer join on `gene` retains genes expressed/tested in only a subset
        of analyses (for example, genes passing filtering in tissue but absent
        in organoids) so coverage differences remain explicit rather than
        silently dropped.
    """
    metrics = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pval", "FDR"]
    merged = None

    # -----------------------------------------------------------------------
    # 1. Outer-merge per-analysis DE tables on gene identifier
    # -----------------------------------------------------------------------
    for analysis in analyses:
        a = de_cell[de_cell["analysis"] == analysis][["gene"] + metrics].copy()
        # Guard against Cartesian blow-up during merges if upstream data had duplicate genes
        if a["gene"].duplicated().any():
            dups = a.loc[a["gene"].duplicated(keep=False), "gene"].unique().tolist()
            raise ValueError(
                f"Duplicate gene identifiers in {analysis}: {dups[:10]}"
            )
        a = a.rename(columns={m: f"{analysis}_{m}" for m in metrics})
        merged = a if merged is None else merged.merge(a, on="gene", how="outer")

    if merged is None:
        return pd.DataFrame()

    # -----------------------------------------------------------------------
    # 2. Per-analysis tested/significant indicators and cross-analysis rollups
    # -----------------------------------------------------------------------
    tested_cols = []
    lfc_cols = []
    for analysis in analyses:
        stat = f"{analysis}_stat"
        lfc = f"{analysis}_log2FoldChange"
        fdr = f"{analysis}_FDR"
        tested = f"{analysis}_tested"
        sig = f"{analysis}_significant"
        # A gene is counted as tested only if its model produced a non-NaN test statistic
        merged[tested] = merged[stat].notna() if stat in merged.columns else False
        # Significance here uses the concordance FDR threshold (default 0.20) for cross-run comparison
        merged[sig] = merged[fdr].lt(concordance_fdr) if fdr in merged.columns else False
        tested_cols.append(tested)
        if lfc in merged.columns:
            lfc_cols.append(lfc)

    merged["n_analyses_tested"] = merged[tested_cols].sum(axis=1)
    merged["n_significant"] = merged[[f"{a}_significant" for a in analyses]].sum(axis=1)
    merged["direction_class"] = classify_direction_matrix(merged[lfc_cols])
    merged["all_same_direction"] = merged["direction_class"].isin(
        ["CONSISTENT_POSITIVE", "CONSISTENT_NEGATIVE"]
    )

    # -----------------------------------------------------------------------
    # 3. Pairwise shared-significance and direction-agreement flags
    # -----------------------------------------------------------------------
    for a, b in combinations(analyses, 2):
        shared_sig = merged[f"{a}_significant"] & merged[f"{b}_significant"]
        merged[f"{a}_{b}_shared_sig"] = shared_sig
        merged[f"{a}_{b}_shared_sig_same_direction"] = (
            shared_sig
            & _nonzero_same_direction(
                merged[f"{a}_log2FoldChange"],
                merged[f"{b}_log2FoldChange"],
            )
        )

    # -----------------------------------------------------------------------
    # 4. Pairwise effect-size (|log2FC| > min_logFC) direction flags
    #    Useful when one subset has smaller N (higher FDR) but still shows a
    #    large fold change whose direction can be checked against the other run.
    # -----------------------------------------------------------------------
    for a, b in combinations(analyses, 2):
        effect_a = merged[f"{a}_log2FoldChange"].abs() > min_logFC
        effect_b = merged[f"{b}_log2FoldChange"].abs() > min_logFC
        effect_either = effect_a | effect_b
        merged[f"{a}_{b}_effect_either"] = effect_either
        merged[f"{a}_{b}_effect_same_direction"] = (
            effect_either
            & _nonzero_same_direction(
                merged[f"{a}_log2FoldChange"],
                merged[f"{b}_log2FoldChange"],
            )
        )

    # -----------------------------------------------------------------------
    # 5. Reference-relative deltas (secondary - reference) and sign match
    # -----------------------------------------------------------------------
    ref_lfc = f"{reference_analysis}_log2FoldChange"
    if ref_lfc in merged.columns:
        for analysis in analyses:
            if analysis == reference_analysis:
                continue
            col = f"{analysis}_log2FoldChange"
            if col in merged.columns:
                merged[f"{analysis}_minus_{reference_analysis}_log2FC"] = (
                    merged[col] - merged[ref_lfc]
                )
                merged[f"{analysis}_same_direction_as_{reference_analysis}"] = (
                    _nonzero_same_direction(merged[col], merged[ref_lfc])
                )

    # -----------------------------------------------------------------------
    # 6. Deterministic sort ordered by reference analysis evidence
    # -----------------------------------------------------------------------
    sort_cols = []
    if f"{reference_analysis}_FDR" in merged.columns:
        sort_cols.append(f"{reference_analysis}_FDR")
    if f"{reference_analysis}_pval" in merged.columns:
        sort_cols.append(f"{reference_analysis}_pval")
    if sort_cols:
        merged = merged.sort_values(sort_cols, na_position="last")
    return merged


def stat_concordance(
    de_long,
    analyses,
    reference_analysis,
    concordance_fdr,
    min_logFC,
):
    """
    Compute pairwise Pearson and Spearman correlations of signed DE test
    statistics (`stat`) across all common genes for every cell type.

    Why:
        Test statistics combine both effect size and precision (inverse SE).
        Comparing `stat` across runs (e.g., PyDESeq2 Wald z vs. edgeR signed
        normal z) is less distorted by noisy low-count fold-change outliers
        than raw MLE log2FoldChange correlation alone.
    """
    rows = []

    if de_long.empty:
        return pd.DataFrame()

    for cell_type, sub in de_long.groupby("cell_type", sort=True):
        wide = make_de_wide_for_cell(
            sub,
            analyses,
            reference_analysis,
            concordance_fdr,
            min_logFC,
        )

        for a, b in combinations(analyses, 2):
            x = f"{a}_stat"
            y = f"{b}_stat"
            if x not in wide.columns or y not in wide.columns:
                continue

            stats = correlation_pair(wide, x, y)
            rows.append(
                {
                    "cell_type": cell_type,
                    "analysis_a": a,
                    "analysis_b": b,
                    **stats,
                }
            )

    return pd.DataFrame(rows)


def correlation_pair(df, x, y):
    """
    Compute finite-pair count, Pearson r, and Spearman rho between two columns.

    Why:
        Requiring at least 3 finite pairs and non-constant variance in both
        vectors avoids NaN/divide-by-zero correlation warnings and undefined
        correlations on degenerate 1- or 2-gene overlaps.
    """
    tmp = df[[x, y]].replace([np.inf, -np.inf], np.nan).dropna()
    out = {"n_common": len(tmp), "pearson": np.nan, "spearman": np.nan}
    if len(tmp) >= 3 and tmp[x].nunique() > 1 and tmp[y].nunique() > 1:
        out["pearson"] = tmp[x].corr(tmp[y], method="pearson")
        out["spearman"] = tmp[x].corr(tmp[y], method="spearman")
    return out


def de_concordance(
    de_long,
    analyses,
    reference_analysis,
    concordance_fdr,
    min_logFC,
    concordance_pval,
):
    """
    Quantify pairwise DE agreement per cell type across four complementary
    lenses:
      1. Genome-wide log2FoldChange Pearson & Spearman correlation.
      2. Directional concordance among genes nominally significant in both runs.
      3. Directional concordance among genes FDR-significant in both runs.
      4. Directional concordance among genes reaching FDR + |log2FC| > min_logFC
         in at least one run (evaluates whether hits in a well-powered cohort
         shift in the same direction in a lower-powered cohort).
    """
    rows = []
    if de_long.empty:
        return pd.DataFrame()
    for cell_type, sub in de_long.groupby("cell_type", sort=True):
        wide = make_de_wide_for_cell(
            sub, analyses, reference_analysis, concordance_fdr, min_logFC
        )
        for a, b in combinations(analyses, 2):
            x, y = f"{a}_log2FoldChange", f"{b}_log2FoldChange"
            if x not in wide.columns or y not in wide.columns:
                continue

            # 1. Continuous fold-change correlation across all jointly tested genes
            stats = correlation_pair(wide, x, y)

            # 2. Shared FDR-significant overlap and directional agreement
            sig_a = wide[f"{a}_FDR"] < concordance_fdr
            sig_b = wide[f"{b}_FDR"] < concordance_fdr
            shared_sig = sig_a & sig_b
            same_direction = shared_sig & _nonzero_same_direction(wide[x], wide[y])

            # 3. Shared nominal p-value overlap and directional agreement
            nominal_a = wide[f"{a}_pval"] < concordance_pval
            nominal_b = wide[f"{b}_pval"] < concordance_pval
            shared_nominal = nominal_a & nominal_b
            nominal_same_direction = (
                shared_nominal & _nonzero_same_direction(wide[x], wide[y])
            )

            # 4. Asymmetric effect-size hits (significant with notable LFC in either run)
            effect_a = (wide[f"{a}_FDR"] < concordance_fdr) & (
                wide[f"{a}_log2FoldChange"].abs() > min_logFC
            )
            effect_b = (wide[f"{b}_FDR"] < concordance_fdr) & (
                wide[f"{b}_log2FoldChange"].abs() > min_logFC
            )
            either_effect = effect_a | effect_b
            effect_same_direction = (
                either_effect & _nonzero_same_direction(wide[x], wide[y])
            )

            # Store counts and guard denominators against division by zero
            stats["n_nominal_shared"] = shared_nominal.sum()
            stats["n_nominal_same_direction"] = nominal_same_direction.sum()
            stats["fraction_nominal_same_direction"] = (
                nominal_same_direction.sum() / shared_nominal.sum()
                if shared_nominal.sum() > 0
                else np.nan
            )

            stats["n_sig_shared"] = shared_sig.sum()
            stats["n_sig_same_direction"] = same_direction.sum()
            stats["fraction_sig_same_direction"] = (
                same_direction.sum() / shared_sig.sum()
                if shared_sig.sum() > 0
                else np.nan
            )

            stats["n_effect_either"] = either_effect.sum()
            stats["n_effect_same_direction"] = effect_same_direction.sum()
            stats["fraction_effect_same_direction"] = (
                effect_same_direction.sum() / either_effect.sum()
                if either_effect.sum() > 0
                else np.nan
            )

            rows.append(
                {"cell_type": cell_type, "analysis_a": a, "analysis_b": b, **stats}
            )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Gene set enrichment analysis (GSEA) discovery, reshaping, and concordance
# ---------------------------------------------------------------------------

def find_gsea_files(analysis_dir, annotation):
    """
    Locate all complete per-(cell_type, gene_set) GSEA tables (`all_pathways.csv`).

    Why:
        Expects the exact two-level `<cell_type>/<gene_set>/all_pathways.csv`
        layout created by DGE_v3.py so unrelated helper CSVs in `GSEA/` (such
        as `*_ranking.csv` or `all_pathways_global_fdr.csv`) are ignored.
    """
    root = Path(analysis_dir) / "GSEA" / annotation
    if not root.exists():
        return []
    return sorted(root.glob("*/*/all_pathways.csv"))


def parse_gsea_path(path, analysis_dir, annotation):
    """
    Parse `(cell_type, gene_set)` from the relative directory path of a GSEA
    `all_pathways.csv` file, raising ValueError if the nesting depth differs.
    """
    root = Path(analysis_dir) / "GSEA" / annotation
    rel = path.relative_to(root)
    if len(rel.parts) != 3:
        raise ValueError(f"Unexpected GSEA path: {path}")
    cell_type, gene_set, _ = rel.parts
    return cell_type, gene_set


def collect_gsea(analysis_dirs, analysis_names, annotation):
    """
    Read every per-(cell_type, gene_set) `all_pathways.csv` across analyses and
    concatenate them into a standardized long-format DataFrame.

    Why:
        Retaining `Lead_genes` alongside `NES` and `FDR q-val` enables
        downstream recurrent leading-edge synthesis in DGE_report.py.
    """
    frames = []
    keep = [
        "Term",
        "ES",
        "NES",
        "NOM p-val",
        "FDR q-val",
        "FWER p-val",
        "Tag %",
        "Gene %",
        "Lead_genes",
    ]
    for analysis_dir, analysis in zip(analysis_dirs, analysis_names):
        for path in find_gsea_files(analysis_dir, annotation):
            cell_type, gene_set = parse_gsea_path(path, analysis_dir, annotation)
            df = pd.read_csv(path)
            require_columns(df, ["Term", "NES", "FDR q-val"], path)
            # Keep only the canonical subset of columns present in this GSEApy version
            cols = [c for c in keep if c in df.columns]
            df = df[cols].copy()
            df.insert(0, "gene_set", gene_set)
            df.insert(0, "cell_type", cell_type)
            df.insert(0, "analysis", analysis)
            frames.append(df)
    return pd.concat(frames, ignore_index=True, sort=False) if frames else pd.DataFrame()


def make_gsea_wide(group, analyses, reference_analysis, concordance_fdr, min_logFC):
    """
    Build a wide comparison table for one `(cell_type, gene_set)` slice,
    outer-merging analyses on pathway `Term` and computing cross-analysis
    direction consistency and reference-relative NES deltas.

    Why:
        Using NES (Normalized Enrichment Score) rather than raw ES accounts for
        differences in pathway gene-set size across libraries and analyses.
        `min_logFC` is retained in the signature for API symmetry with
        `make_de_wide_for_cell()`.
    """
    metrics = [
        "ES",
        "NES",
        "NOM p-val",
        "FDR q-val",
        "FWER p-val",
        "Tag %",
        "Gene %",
        "Lead_genes",
    ]
    merged = None

    # 1. Outer-merge each analysis on pathway Term
    for analysis in analyses:
        cols = ["Term"] + [m for m in metrics if m in group.columns]
        a = group[group["analysis"] == analysis][cols].copy()
        if a["Term"].duplicated().any():
            dups = a.loc[a["Term"].duplicated(keep=False), "Term"].unique().tolist()
            raise ValueError(f"Duplicate GSEA terms in {analysis}: {dups[:10]}")
        a = a.rename(columns={m: f"{analysis}_{m}" for m in cols if m != "Term"})
        merged = a if merged is None else merged.merge(a, on="Term", how="outer")
    if merged is None:
        return pd.DataFrame()

    # 2. Per-analysis testing/significance flags and vectorized NES direction rollup
    tested_cols, nes_cols, sig_cols = [], [], []
    for analysis in analyses:
        nes = f"{analysis}_NES"
        fdr = f"{analysis}_FDR q-val"
        tested = f"{analysis}_tested"
        sig = f"{analysis}_significant"
        merged[tested] = merged[nes].notna() if nes in merged.columns else False
        merged[sig] = merged[fdr].lt(concordance_fdr) if fdr in merged.columns else False
        tested_cols.append(tested)
        sig_cols.append(sig)
        if nes in merged.columns:
            nes_cols.append(nes)

    merged["n_tested"] = merged[tested_cols].sum(axis=1)
    merged["n_significant"] = merged[sig_cols].sum(axis=1)
    merged["direction_class"] = classify_direction_matrix(merged[nes_cols])
    merged["all_same_direction"] = merged["direction_class"].isin(
        ["CONSISTENT_POSITIVE", "CONSISTENT_NEGATIVE"]
    )

    # 3. Reference-relative NES deltas and non-zero directional agreement
    ref_nes = f"{reference_analysis}_NES"
    if ref_nes in merged.columns:
        for analysis in analyses:
            if analysis == reference_analysis:
                continue
            col = f"{analysis}_NES"
            if col in merged.columns:
                merged[f"{analysis}_minus_{reference_analysis}_NES"] = (
                    merged[col] - merged[ref_nes]
                )
                merged[f"{analysis}_same_direction_as_{reference_analysis}"] = (
                    _nonzero_same_direction(merged[col], merged[ref_nes])
                )

    # 4. Sort by reference FDR (ascending) and reference NES (descending)
    sort_cols = []
    if f"{reference_analysis}_FDR q-val" in merged.columns:
        sort_cols.append(f"{reference_analysis}_FDR q-val")
    if f"{reference_analysis}_NES" in merged.columns:
        sort_cols.append(f"{reference_analysis}_NES")
    if sort_cols:
        asc = [True] + ([False] if len(sort_cols) > 1 else [])
        merged = merged.sort_values(sort_cols, ascending=asc, na_position="last")
    return merged


def gsea_concordance(gsea_long, analyses, reference_analysis, concordance_fdr, min_logFC):
    """
    Compute pairwise pathway-level NES correlation and shared-significance
    directional agreement for every `(cell_type, gene_set)` combination.

    Why:
        Pathway-level agreement often remains strong even when individual-gene
        overlap is modest across noisy or smaller-sample scRNA-seq cohorts.
    """
    rows = []
    if gsea_long.empty:
        return pd.DataFrame()
    for (cell_type, gene_set), sub in gsea_long.groupby(
        ["cell_type", "gene_set"], sort=True
    ):
        wide = make_gsea_wide(
            sub, analyses, reference_analysis, concordance_fdr, min_logFC
        )
        for a, b in combinations(analyses, 2):
            x, y = f"{a}_NES", f"{b}_NES"
            if x not in wide.columns or y not in wide.columns:
                continue
            stats = correlation_pair(wide, x, y)
            sig_a = wide[f"{a}_FDR q-val"] < concordance_fdr
            sig_b = wide[f"{b}_FDR q-val"] < concordance_fdr
            shared_sig = sig_a & sig_b
            same_direction = shared_sig & _nonzero_same_direction(wide[x], wide[y])

            stats["n_pathways_shared"] = shared_sig.sum()
            stats["n_pathways_same_direction"] = same_direction.sum()
            stats["fraction_pathways_same_direction"] = (
                same_direction.sum() / shared_sig.sum()
                if shared_sig.sum() > 0
                else np.nan
            )
            rows.append(
                {
                    "cell_type": cell_type,
                    "gene_set": gene_set,
                    "analysis_a": a,
                    "analysis_b": b,
                    **stats,
                }
            )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Main CLI entrypoint
# ---------------------------------------------------------------------------

def main():
    """
    Orchestrate input validation, manifest writing, summary collation, DE
    collation/concordance, and GSEA collation/concordance across analyses.
    """
    args = parse_args()

    # -----------------------------------------------------------------------
    # 1. Validate CLI arguments and source directories upfront
    # -----------------------------------------------------------------------
    analysis_dirs = [Path(x).resolve() for x in args.analysis_dirs]
    analyses = args.analysis_names

    if len(analysis_dirs) != len(analyses):
        raise ValueError(
            "--analysis_dirs and --analysis_names must have the same length"
        )

    if args.reference_analysis not in analyses:
        raise ValueError(
            "--reference_analysis must also be listed in --analysis_names"
        )

    missing_analysis_dirs = [str(x) for x in analysis_dirs if not x.exists()]
    if missing_analysis_dirs:
        raise FileNotFoundError(
            f"Analysis directories not found: {missing_analysis_dirs}"
        )

    # -----------------------------------------------------------------------
    # 2. Prepare output directory hierarchy and persist comparison manifest
    # -----------------------------------------------------------------------
    comparison_name = safe_filename(args.comparison_name)

    outdir = Path(args.outdir)
    de_out = outdir / "DE"
    de_by_cell = de_out / "by_cell_type"
    gsea_out = outdir / "GSEA"
    gsea_by_cell = gsea_out / "by_cell_type"
    for p in [outdir, de_out, de_by_cell, gsea_out, gsea_by_cell]:
        p.mkdir(parents=True, exist_ok=True)

    # Copy post-filtering cell-type x sample count tables (and sample designs)
    # into <outdir>/cell_counts/ so downstream reports require no extra paths.
    copied_count_artifacts = copy_cell_counts_and_designs(
        analysis_dirs,
        analyses,
        args.annotation,
        outdir,
    )

    comparison_manifest = {
        "comparison_name": args.comparison_name,
        "comparison_name_safe": comparison_name,
        "annotation": args.annotation,
        "reference_analysis": args.reference_analysis,
        "analysis_names": args.analysis_names,
        "analysis_dirs": args.analysis_dirs,
        "outdir": str(args.outdir),
        **copied_count_artifacts,
    }

    with open(outdir / "comparison_manifest.json", "w") as handle:
        json.dump(comparison_manifest, handle, indent=2)

    # -----------------------------------------------------------------------
    # 3. Collate high-level DE/GSEA/QC summary tables (long + wide)
    # -----------------------------------------------------------------------
    summary_long = collect_summaries(
        analysis_dirs,
        analyses,
        args.annotation,
    )
    if not summary_long.empty:
        summary_long.to_csv(outdir / "analysis_summary_long.csv", index=False)
        summary_wide = make_summary_wide(summary_long, analyses)
        summary_wide.to_csv(outdir / "analysis_summary_wide.csv", index=False)

    # -----------------------------------------------------------------------
    # 4. Collate per-gene DE tables and compute pairwise LFC + stat concordance
    # -----------------------------------------------------------------------
    de_long = collect_de(
        analysis_dirs,
        analyses,
        args.annotation,
    )
    if not de_long.empty:
        de_long.to_csv(de_out / "all_DE_long.csv", index=False)
        for cell_type, sub in de_long.groupby("cell_type", sort=True):
            wide = make_de_wide_for_cell(
                sub,
                analyses,
                args.reference_analysis,
                args.concordance_fdr,
                args.min_logFC,
            )
            wide.to_csv(de_by_cell / f"{safe_filename(cell_type)}.csv", index=False)
        de_corr = de_concordance(
            de_long,
            analyses,
            args.reference_analysis,
            args.concordance_fdr,
            args.min_logFC,
            args.concordance_pval,
        )
        de_corr.to_csv(de_out / "pairwise_log2FC_concordance.csv", index=False)
        stat_corr = stat_concordance(
            de_long,
            analyses,
            args.reference_analysis,
            args.concordance_fdr,
            args.min_logFC,
        )
        stat_corr.to_csv(de_out / "pairwise_stat_concordance.csv", index=False)
    else:
        print("WARNING: no DE all_genes files found")

    # -----------------------------------------------------------------------
    # 5. Collate per-pathway GSEA tables and compute pairwise NES concordance
    # -----------------------------------------------------------------------
    gsea_long = collect_gsea(
        analysis_dirs,
        analyses,
        args.annotation,
    )
    if not gsea_long.empty:
        gsea_long.to_csv(gsea_out / "all_GSEA_long.csv", index=False)
        for (cell_type, gene_set), sub in gsea_long.groupby(
            ["cell_type", "gene_set"], sort=True
        ):
            target = gsea_by_cell / safe_filename(cell_type)
            target.mkdir(parents=True, exist_ok=True)
            wide = make_gsea_wide(
                sub,
                analyses,
                args.reference_analysis,
                args.concordance_fdr,
                args.min_logFC,
            )
            wide.to_csv(target / f"{safe_filename(gene_set)}.csv", index=False)
        gsea_corr = gsea_concordance(
            gsea_long,
            analyses,
            args.reference_analysis,
            args.concordance_fdr,
            args.min_logFC,
        )
        gsea_corr.to_csv(gsea_out / "pairwise_NES_concordance.csv", index=False)
    else:
        print("WARNING: no GSEA all_pathways files found")

    print(f"Comparison outputs written to: {outdir}")


if __name__ == "__main__":
    main()
