#!/usr/bin/env python
"""
Perform pseudobulk differential expression (DE) and pre-ranked gene set
enrichment analysis (GSEA) per annotated cell population from a single-cell
AnnData (`.h5ad`) object.

Description
-----------
For each cell population in `--annotation`, this CLI aggregates raw UMI counts
to sample-level pseudobulk profiles, applies donor-design hygiene (optional
removal of leverage-1 singleton unpaired donors and optional collapsing of
within-donor replicates), checks replication eligibility, filters lowly
expressed genes with a library-size- and group-size-aware CPM prefilter, fits
either PyDESeq2 (negative-binomial Wald test) or edgeR (robust quasi-likelihood
F-test), produces automated model/QC diagnostics, runs pre-ranked GSEA across
configured gene-set collections using unfiltered signed test statistics, and
computes study-wide Benjamini-Hochberg global FDR across all cell types.

This CLI supports arbitrary additive model adjustment formulas (including
safe single-variable transforms such as `scale()`, `log()`, `log1p()`, and
explicit `C()`/`factor()` wrappers) with simple three-part categorical
contrasts (`VARIABLE TEST_LEVEL REFERENCE_LEVEL`). Interaction-specific
hypotheses (`*`, `:`) are rejected and require dedicated implementation.

Inputs
------
- `--input_file`: Annotated `.h5ad` AnnData object containing:
    - Raw integer UMI counts, discovered in priority order:
        1. Scribble full-space backup (`adata.uns["counts_full"]`,
           `adata.uns["obs_full_names"]`, `adata.uns["var_full"]`)
        2. `adata.layers["counts"]`
        3. `adata.raw`
        4. `adata.X`
    - Required `adata.obs` columns: `"sample"`, `<annotation>`,
      `<contrast_variable>`, and all covariates referenced in `--formula`
      (plus `"donor"` when donor blocking or `--require_informative_donors`
      is enabled).
    - Unique gene identifiers in `adata.var_names`.
- Optional local gene sets via `--gene_sets_dir` (directory of `.gmt` files)
  or `--gene_sets_json` (JSON mapping collection names to `.gmt` paths or
  Enrichr library names); defaults to 5 human Enrichr collections (`Hallmark`,
  `KEGG`, `GO_BP`, `Reactome`, `Wiki`).

Outputs (written under `<project_dir>/scribble/DGE/<analysis_name_safe>/`)
--------------------------------------------------------------------------
  <annotation>_DE_GSEA_summary.csv                    Per-cell-type summary of design, DE, GSEA, and QC metrics
                                                      - Design: cell_type, cell_type_safe, analysis_status,
                                                                inspection_status, n_samples, n_<REF>, n_<TEST>,
                                                                n_donors, n_informative_donors, n_1to1_paired_donors,
                                                                n_singleton_unpaired_donors_dropped,
                                                                has_replicated_donors, donor_replicates_collapsed,
                                                                design_warning
                                                      - DE:     n_genes_fitted, n_genes_with_pval, n_genes_tested,
                                                                n_FDR_005, n_FDR_005_<TEST>_up, n_FDR_005_<TEST>_down,
                                                                n_FDR_005_log2FC1, n_nominal, n_global_FDR_005
                                                      - GSEA:   gsea_duplicate_rank_pct, n_global_GSEA_FDR_005,
                                                                <geneset>_sig_pathways, <geneset>_sig_up,
                                                                <geneset>_sig_down, <geneset>_gene_overlap_pct
                                                      - QC:     qc_status, qc_flags, n_samples_qc, n_genes_qc,
                                                                library_size_ratio, size_factor_ratio,
                                                                size_factor_library_corr, cell_count_library_corr,
                                                                n_cells_group_median_ratio, n_cells_contrast_pval,
                                                                library_size_group_median_ratio,
                                                                library_size_contrast_pval, contrast_depth_confounded,
                                                                PC1_variance_pct, PC2_variance_pct
                                                      - Fit:    n_dispersion_outliers, pct_dispersion_outliers,
                                                                n_cooks_outlier_genes, pct_cooks_outlier_genes,
                                                                n_lfc_not_converged, pct_lfc_not_converged,
                                                                n_MAP_not_converged, pct_MAP_not_converged,
                                                                n_genewise_not_converged, pct_genewise_not_converged,
                                                                median_dispersion, mean_dispersion, max_dispersion,
                                                                median_bcv, mean_bcv, max_bcv, median_AveLogCPM,
                                                                pct_AveLogCPM_lt0, median_ql_df_prior, min_ql_df_prior,
                                                                median_ql_dispersion, n_ql_outlier_genes
                                                      - Cook:   worst_cooks_sample, worst_sample_n_cooks_gt1,
                                                                worst_cooks_q99_sample, max_cooks_q99,
                                                                max_cooks_sample, max_cooks_value
  <annotation_safe>_run_manifest.json                 Annotation-scoped run manifest (CLI args, selected samples, software versions)
  <annotation_safe>_checkpoints.log                   Annotation-scoped timestamped progress log
  <annotation_safe>_sample_design.csv                 Unique sample-level metadata table for model variables
  <input_stem>_<annotation_safe>_counts.csv           Cell counts per annotation label x sample after initial filtering
  pseudobulk/<annotation>/
      <celltype_safe>_samples.csv                     Retained sample-level metadata for each eligible/assessed cell type
      <celltype_safe>_counts.csv                      Filtered integer pseudobulk count matrix (samples x genes)
  DE/<annotation>/
      all_celltypes_global_fdr.csv                    Cross-cell-type BH-FDR adjusted DE table
      <celltype_safe>_all_genes.csv                   Complete DE table for all genes passing expression filtering
      <celltype_safe>_nominal.csv                     Exploratory DE genes with pval < 0.05 and |log2FC| > 0.5
      <celltype_safe>_significant.csv                 DE genes with within-cell-type FDR < 0.05
      <celltype_safe>_significant_log2FC1.csv         DE genes with FDR < 0.05 and |log2FC| > 1
  GSEA/<annotation>/
      all_pathways_global_fdr.csv                     Cross-cell-type & cross-collection BH-FDR adjusted GSEA table
      <celltype_safe>_ranking.csv                     Unfiltered signed test statistics (PyDESeq2 Wald z or edgeR signed normal z)
                                                      - large +ve: strong evidence gene increased in TEST vs REFERENCE
                                                      - near zero: little evidence for condition-associated change
                                                      - large -ve: strong evidence gene decreased in TEST vs REFERENCE
      <celltype_safe>/
          <geneset>/
              all_pathways.csv                        All pathways passing GSEA size filters (min_size=10, max_size=500)
              significant_pathways.csv                Pathways with within-collection FDR q-val < 0.05
              significant_<TEST>_down.csv             Significantly depleted pathways (FDR < 0.05 and NES < 0)
              significant_<TEST>_up.csv               Significantly enriched pathways (FDR < 0.05 and NES > 0)
              top25_<TEST>_down.csv                   Top 25 depleted pathways (NES < 0, sorted by FDR then NES)
              top25_<TEST>_up.csv                     Top 25 enriched pathways (NES > 0, sorted by FDR then NES)
              (plus GSEApy-generated gene_sets.gmt, report CSV, and enrichment PDFs)
  inspection/<annotation>/
      <celltype_safe>/
          cooks_by_sample.csv                         Sample-level Cook's distance boxplot summary, quantiles, and top genes (PyDESeq2 only)
          cooks_by_sample.png                         Sample-level Cook's distance boxplots (PyDESeq2 only)
          diagnostics.txt                             Human-readable QC summary, depth balance, and multiplicity caveats
          dispersion.csv                              Per-gene PyDESeq2 dispersion or edgeR BCV/QL diagnostic table
          dispersion.png                              PyDESeq2 dispersion or edgeR BCV diagnostic scatter plot
          pca_donor.png                               Pseudobulk PCA coloured by donor (when donor column is present)
          pca_<contrast_variable_safe>.png            Pseudobulk PCA coloured by contrast variable
          pca.csv                                     Sample PC1, PC2, and sample metadata
          sample_correlation.csv                      Pairwise sample Pearson correlation across top 1000 HVGs
          sample_correlation.png                      Heatmap of sample correlation matrix
          sample_qc.csv                               Sample-level QC table (detected genes, Cook's quantiles, size factors)
          size_factors.png                            Two-panel plot of raw library sizes and model size/normalisation factors
"""

import os

# Cap BLAS/OpenMP threads by default to prevent thread oversubscription when
# PyDESeq2 or GSEApy spawns parallel workers (users can still override via env).
for _thread_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_thread_var, "1")

import argparse
import gc
import importlib.metadata
import inspect
import json
import random
import re
import subprocess
import sys
import traceback
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse, stats

# Module-level runtime defaults (populated by main() when run as CLI;
# helper functions accept explicit parameters so they can be imported and
# unit-tested without global state).
args = None
CONTRAST_VARIABLE = None
CONTRAST_TEST = None
CONTRAST_REFERENCE = None
FORMULA_VARIABLES = set()
EXPLICIT_FORMULA_CATEGORICALS = set()
CATEGORICAL_COVARIATES = set()
CONTINUOUS_COVARIATES = set()
DONOR_IN_MODEL = False
REQUIRED_MODEL_COLUMNS = set()
INSPECTION_DIR = None
CHECKPOINT_FILE = None


# ------------------------------------------------------------------
# Reproducibility, environment provenance, and lazy backend loaders
# ------------------------------------------------------------------

def set_global_seeds(seed):
    """
    Seed Python's `random` module and NumPy's legacy RNG for reproducible runs.

    Why:
        Setting a single user-controlled seed at startup ensures deterministic
        behavior across any stochastic sub-steps (and is propagated separately
        to R via `set.seed()` in `run_edger()` and to GSEApy's permutation RNG).
    """
    seed = int(seed)
    random.seed(seed)
    np.random.seed(seed)
    return seed


def collect_environment_metadata():
    """
    Capture runtime provenance (UTC timestamp, Python version, git commit hash,
    installed library versions, and BLAS/OpenMP thread environment variables).

    Why:
        DE/GSEA outputs are sensitive to minor version changes in PyDESeq2,
        edgeR, GSEApy, and SciPy (e.g., dispersion shrinkage defaults or
        Enrichr backends). Embedding this snapshot in the run manifest makes
        historical comparisons auditable.
    """
    packages = [
        "numpy",
        "pandas",
        "scipy",
        "scanpy",
        "anndata",
        "pydeseq2",
        "gseapy",
        "rpy2",
        "matplotlib",
        "seaborn",
    ]
    pkg_versions = {}
    for pkg in packages:
        try:
            pkg_versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            pkg_versions[pkg] = None

    # Best-effort short git SHA; silently skipped when run outside a git clone
    git_commit = None
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=str(Path(__file__).resolve().parent),
            capture_output=True,
            text=True,
            timeout=2,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            git_commit = proc.stdout.strip()
    except Exception:
        git_commit = None

    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "python_version": sys.version.split()[0],
        "git_commit": git_commit,
        "packages": pkg_versions,
        "thread_env": {
            var: os.environ.get(var)
            for var in (
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS",
            )
        },
    }


def _load_scanpy():
    """Lazily import Scanpy so lightweight helper tests avoid slow AnnData startup."""
    import scanpy as sc
    return sc


def _load_pydeseq2():
    """Lazily import PyDESeq2 so `--method edger` does not require PyDESeq2 installed."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats
    return DeseqDataSet, DeseqStats, DefaultInference


def _load_gseapy():
    """Lazily import GSEApy only when at least one cell type has enough ranked genes."""
    import gseapy as gp
    return gp


def _load_rpy2():
    """
    Lazily configure `R_HOME` (only when unset and `<sys.exec_prefix>/lib/R`
    exists) and import `rpy2` components required by `run_edger()`.

    Why:
        Unconditionally setting `R_HOME` or importing `rpy2` at module load
        time breaks `--method pydeseq2` in Python-only environments and breaks
        macOS/system R installs where R lives outside `sys.exec_prefix/lib/R`.
    """
    if "R_HOME" not in os.environ:
        candidate_r_home = Path(sys.exec_prefix) / "lib" / "R"
        if candidate_r_home.is_dir():
            os.environ["R_HOME"] = str(candidate_r_home)
    try:
        import rpy2.robjects as ro
        from rpy2.robjects import pandas2ri
        from rpy2.robjects.conversion import localconverter
    except ImportError as exc:
        raise ImportError(
            "rpy2 is required for --method edger but could not be imported. "
            "Install rpy2 and R's edgeR package, or use --method pydeseq2."
        ) from exc
    return ro, localconverter, pandas2ri


# ------------------------------------------------------------------
# Filesystem sanitization and durable progress checkpointing
# ------------------------------------------------------------------

def safe_filename(value):
    """
    Convert an arbitrary label into a filesystem-safe filename component.

    Why:
        Cell-type annotations often include spaces, slashes, or punctuation
        (e.g., "Excitatory Neurons (L2/3)"). Matching the exact regex used in
        `DGE_compare.py` keeps file prefixes consistent across the pipeline.
    """
    value = str(value).strip()
    value = re.sub(r"[^\w.-]+", "_", value)
    value = re.sub(r"_+", "_", value)
    return value.strip("_.")


def build_safe_celltype_map(cell_types):
    """
    Map every raw cell-type label to its sanitized filename and reject empty
    names or collisions upfront.

    Why:
        Without collision detection, two distinct labels such as "CD4+ T" and
        "CD4/T" would both sanitize to "CD4_T" and silently overwrite each
        other's DE tables, GSEA directories, pseudobulk CSVs, and QC plots.
    """
    mapping = {}
    reverse = {}
    for cell_type in cell_types:
        safe = safe_filename(cell_type)
        if not safe:
            raise ValueError(
                f"Cell type label {cell_type!r} sanitizes to an empty filename."
            )
        if safe in reverse and reverse[safe] != cell_type:
            raise ValueError(
                "Cell type safe_filename collision detected: "
                f"{reverse[safe]!r} and {cell_type!r} both map to {safe!r}. "
                "Rename cell types to avoid overwriting DE/GSEA outputs."
            )
        mapping[cell_type] = safe
        reverse[safe] = cell_type
    return mapping


def checkpoint(message, checkpoint_file=None):
    """
    Print a timestamped milestone message and durably append it to the
    annotation-scoped checkpoint log (`flush` + `os.fsync`).

    Why:
        Long-running HPC jobs (20+ cell types x 5 GSEA libraries) can be killed
        by wall-time or OOM limits. Flushing and fsyncing each milestone ensures
        the log pinpoints the exact stage where a job stopped.
    """
    target_file = checkpoint_file if checkpoint_file is not None else CHECKPOINT_FILE
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    entry = f"[{timestamp}] {message}\n"
    print(entry.strip(), flush=True)
    if target_file is not None:
        with open(target_file, "a") as handle:
            handle.write(entry)
            handle.flush()
            os.fsync(handle.fileno())


# ------------------------------------------------------------------
# Design formula validation, backend translation, and contrast vectors
# ------------------------------------------------------------------

# Common experimental blocking/grouping column names (lowercased) that must be
# treated as categorical factors even when encoded as integers (e.g. donor=1,2,3)
DEFAULT_CATEGORICAL_COLUMNS = {
    "donor",
    "batch",
    "batchinfo",
    "batch_info",
    "sex",
    "cell_line",
    "plate",
    "lane",
    "pool",
    "library",
    "replicate",
    "treatment",
    "condition",
    "genotype",
    "tissue",
    "region",
    "origin",
    "cohort",
    "site",
    "study",
}


ALLOWED_FORMULA_FUNCTIONS = {
    "C",
    "I",
    "factor",
    "scale",
    "log",
    "log1p",
    "log2",
    "log10",
    "sqrt",
}

FORMULA_CONTRAST_HELPERS = {
    "Treatment",
    "Sum",
    "Helmert",
}

FORMULA_RESERVED_TOKENS = (
    ALLOWED_FORMULA_FUNCTIONS
    | FORMULA_CONTRAST_HELPERS
    | {"reference", "base", "df", "degree"}
)


def _strip_quoted_literals(text):
    """Remove single- and double-quoted string literals prior to formula token scanning."""
    return re.sub(r"""(['"])(?:(?=(\\?))\2.)*?\1""", " ", text)


def validate_formula(formula):
    """
    Validate that a design formula is a simple additive model without
    interactions or unsafe R/Formulaic syntax.
    """
    if not isinstance(formula, str) or not formula.strip():
        raise ValueError("Design formula must be a non-empty string.")
    stripped = formula.strip()
    if not stripped.startswith("~"):
        raise ValueError(
            f"Design formula must start with '~': '{formula}'"
        )
    unquoted = _strip_quoted_literals(stripped)
    if "*" in unquoted or ":" in unquoted:
        raise ValueError(
            f"Interaction terms ('*' or ':') are not supported by this CLI: '{formula}'. "
            "Use an additive adjustment formula for three-part categorical contrasts."
        )
    # Reject unsafe/arbitrary R code constructs (semicolons, assignment, newlines, etc.)
    if not re.fullmatch(r"""~[\s\w+\-().,='"]+""", stripped):
        raise ValueError(
            f"Unsupported or unsafe characters in design formula: '{formula}'"
        )
    # Only allow explicitly allowlisted function calls
    func_calls = re.findall(r"\b([A-Za-z_]\w*)\s*\(", unquoted)
    allowed_calls = ALLOWED_FORMULA_FUNCTIONS | FORMULA_CONTRAST_HELPERS
    disallowed = [fn for fn in func_calls if fn not in allowed_calls]
    if disallowed:
        raise ValueError(
            f"Unsupported function call(s) {sorted(set(disallowed))} in design formula: '{formula}'. "
            f"Allowed functions: {sorted(ALLOWED_FORMULA_FUNCTIONS)}"
        )
    rhs = stripped[1:].strip()
    if not rhs:
        raise ValueError(f"Design formula has an empty right-hand side: '{formula}'")
    return stripped


def get_explicit_categorical_formula_vars(formula):
    """Extract variable names explicitly wrapped in C(var, ...) or factor(var)."""
    return set(
        re.findall(
            r"\b(?:C|factor)\s*\(\s*([A-Za-z_]\w*)(?:\s*,[^)]*)?\)",
            formula,
        )
    )


def translate_formula_for_r(formula):
    """
    Validate and normalize an additive design formula for R model.matrix().
    Replaces Formulaic C(var[, ...]) and R factor(var) wrappers with plain
    variable names because categorical covariates are explicitly coerced to R
    factors prior to calling model.matrix(). Safe numeric transforms such as
    scale(age) or log1p(n_cells) are preserved.
    """
    validated = validate_formula(formula)
    translated = re.sub(
        r"\b(?:C|factor)\s*\(\s*([A-Za-z_]\w*)(?:\s*,\s*(?:Treatment|Sum|Helmert)\s*\([^)]*\))?\s*\)",
        r"\1",
        validated,
    )
    unquoted = _strip_quoted_literals(translated)
    remaining_calls = re.findall(r"\b([A-Za-z_]\w*)\s*\(", unquoted)
    r_allowed = {"scale", "log", "log1p", "log2", "log10", "sqrt", "I"}
    bad_calls = [fn for fn in remaining_calls if fn not in r_allowed]
    if bad_calls:
        raise ValueError(
            f"Unsupported function call(s) {sorted(set(bad_calls))} for R/edgeR formula: '{formula}'"
        )
    return translated


def translate_formula_for_pydeseq2(formula):
    """
    Validate and normalize an additive design formula for Formulaic/PyDESeq2.
    Replaces R-style factor(var) and 1-argument C(var) wrappers with plain
    variable names because categorical covariates are explicitly coerced to
    string/categorical prior to fitting.
    """
    validated = validate_formula(formula)
    translated = re.sub(
        r"\b(?:C|factor)\s*\(\s*([A-Za-z_]\w*)\s*\)",
        r"\1",
        validated,
    )
    return translated


def build_edger_contrast_vector(
    design_cols,
    contrast_variable,
    contrast_test,
    contrast_reference,
):
    """
    Construct an exact edgeR contrast vector for TEST vs REFERENCE from
    R model.matrix() column names.

    Handles both:
      - Intercept models (~ donor + treatment): +1 on '<var><test>'
      - No-intercept models (~ 0 + treatment + donor): +1 on '<var><test>',
        -1 on '<var><ref>'
    """
    cols = [str(c) for c in design_cols]
    if len(cols) != len(set(cols)):
        raise ValueError(
            f"Duplicate column names in edgeR design matrix: {cols}"
        )
    test_col = f"{contrast_variable}{contrast_test}"
    ref_col = f"{contrast_variable}{contrast_reference}"
    has_test = test_col in cols
    has_ref = ref_col in cols
    if not has_test:
        raise ValueError(
            "Unable to locate exact edgeR contrast column "
            f"'{test_col}' for {contrast_variable} "
            f"{contrast_test} vs {contrast_reference}. "
            f"Design columns: {cols}"
        )
    contrast_vec = np.zeros(len(cols), dtype=float)
    contrast_vec[cols.index(test_col)] = 1.0
    if has_ref:
        contrast_vec[cols.index(ref_col)] = -1.0
    return contrast_vec


def get_formula_variables(formula):
    """
    Extract metadata variable names from an additive design formula.
    Handles standard covariates and safe wrappers such as:
      ~ donor + treatment
      ~ C(donor) + treatment
      ~ C(donor, Treatment(reference='D1')) + scale(age) + treatment
      ~ factor(donor) + log1p(n_cells) + treatment
    """
    validated = validate_formula(formula)
    cleaned = _strip_quoted_literals(validated)
    # Remove keyword parameter names (e.g. reference=...)
    cleaned = re.sub(r"\b[A-Za-z_]\w*\s*=", " ", cleaned)
    tokens = re.findall(r"\b[A-Za-z_]\w*\b", cleaned)
    return {
        token
        for token in tokens
        if token not in FORMULA_RESERVED_TOKENS
    }


DEFAULT_GENE_SETS = {
    "Hallmark": "MSigDB_Hallmark_2020",
    "KEGG": "KEGG_2026",
    "GO_BP": "GO_Biological_Process_2026",
    "Reactome": "Reactome_Pathways_2024",
    "Wiki": "WikiPathways_2024_Human",
}


def resolve_gene_sets(gene_sets_dir=None, gene_sets_json=None):
    """
    Resolve GSEA gene set collections from local GMT files, a JSON mapping,
    or the default Enrichr library names.
    """
    if gene_sets_dir is not None and gene_sets_json is not None:
        raise ValueError(
            "Specify at most one of --gene_sets_dir or --gene_sets_json."
        )
    if gene_sets_dir is not None:
        gs_path = Path(gene_sets_dir)
        if not gs_path.is_dir():
            raise FileNotFoundError(
                f"--gene_sets_dir directory not found: {gs_path}"
            )
        gmt_files = sorted(gs_path.glob("*.gmt"))
        if not gmt_files:
            raise ValueError(
                f"No .gmt files found in --gene_sets_dir: {gs_path}"
            )
        return {gmt.stem: str(gmt.resolve()) for gmt in gmt_files}
    if gene_sets_json is not None:
        json_path = Path(gene_sets_json)
        if not json_path.is_file():
            raise FileNotFoundError(
                f"--gene_sets_json file not found: {json_path}"
            )
        with open(json_path) as handle:
            loaded = json.load(handle)
        if not isinstance(loaded, dict) or not loaded:
            raise ValueError(
                f"--gene_sets_json must contain a non-empty JSON object: {json_path}"
            )
        return {str(k): str(v) for k, v in loaded.items()}
    return dict(DEFAULT_GENE_SETS)


# ------------------------------------------------------------------
# GSEA gene-set resolution, symbol-overlap checks, result coercion,
# and Benjamini-Hochberg global multiplicity adjustment
# ------------------------------------------------------------------

def parse_gmt_genes(gmt_path):
    """
    Extract the union of unique gene symbols across all pathways in a GMT file.

    Why:
        GMT format stores one pathway per tab-delimited line:
        `<pathway_name>\\t<description>\\t<gene_1>\\t<gene_2>...`.
        Collecting the full gene universe lets us measure identifier overlap
        against the DE ranking before trusting GSEA enrichment calls.
    """
    genes = set()
    with open(gmt_path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) >= 3:
                genes.update(g.strip() for g in parts[2:] if g.strip())
    return genes


def compute_gsea_gene_overlap(ranking_genes, gmt_genes):
    """
    Compute exact and case-insensitive gene-symbol overlap percentages between
    the DE ranking and a gene-set collection.

    Why:
        Enrichr human libraries expect uppercase HGNC symbols (e.g., `GAPDH`).
        If the input AnnData uses mouse symbols (`Gapdh`) or Ensembl IDs
        (`ENSG...`), GSEApy may silently drop most genes and produce misleading
        null results. Comparing exact vs. case-insensitive overlap distinguishes
        case/species mismatches from ID-namespace mismatches.
    """
    rank_set = {str(g).strip() for g in ranking_genes if pd.notna(g) and str(g).strip()}
    gmt_set = {str(g).strip() for g in gmt_genes if pd.notna(g) and str(g).strip()}
    if not rank_set or not gmt_set:
        return {
            "n_ranking_genes": len(rank_set),
            "n_geneset_genes": len(gmt_set),
            "n_exact_overlap": 0,
            "exact_overlap_pct": 0.0,
            "case_insensitive_overlap_pct": 0.0,
            "case_mismatch_suspected": False,
            "low_overlap_warning": True,
        }
    exact_overlap = len(rank_set & gmt_set)
    rank_upper = {g.upper() for g in rank_set}
    gmt_upper = {g.upper() for g in gmt_set}
    ci_overlap = len(rank_upper & gmt_upper)
    exact_pct = 100.0 * exact_overlap / len(rank_set)
    ci_pct = 100.0 * ci_overlap / len(rank_set)
    # A >=10 percentage-point jump under uppercasing strongly implies a case/species mismatch
    case_mismatch = (ci_pct - exact_pct) >= 10.0
    low_overlap = exact_pct < 10.0
    return {
        "n_ranking_genes": len(rank_set),
        "n_geneset_genes": len(gmt_set),
        "n_exact_overlap": exact_overlap,
        "exact_overlap_pct": exact_pct,
        "case_insensitive_overlap_pct": ci_pct,
        "case_mismatch_suspected": case_mismatch,
        "low_overlap_warning": low_overlap,
    }


def process_gsea_results(gsea_res, contrast_test, fdr_threshold=0.05):
    """
    Safely coerce GSEApy `res2d` numeric columns and partition pathways into
    all, FDR-significant up/down, and top-25 up/down inspection tables.

    Why:
        GSEApy can emit object-dtype sentinel strings such as `"---"` or `""`
        when a pathway has zero enrichment score or degenerate null tails.
        Direct `< 0.05` or `> 0` comparisons would raise `TypeError` and abort
        the entire pathway collection; coercing via `pd.to_numeric(..., errors="coerce")`
        turns unparseable entries into NaN safely.
    """
    df = gsea_res.copy()
    for col in ("ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    if "FDR q-val" not in df.columns or "NES" not in df.columns:
        raise ValueError(
            "GSEA result table is missing required columns 'FDR q-val' and/or 'NES'. "
            f"Available columns: {list(df.columns)}"
        )
    # Pathways surviving within-collection FDR threshold
    sig_pathways = df[df["FDR q-val"] < fdr_threshold].copy()
    # Positive NES: pathway members concentrated at top of ranking (TEST > REFERENCE)
    sig_up = (
        sig_pathways[sig_pathways["NES"] > 0]
        .sort_values(["FDR q-val", "NES"], ascending=[True, False], na_position="last")
        .copy()
    )
    # Negative NES: pathway members concentrated at bottom of ranking (TEST < REFERENCE)
    sig_down = (
        sig_pathways[sig_pathways["NES"] < 0]
        .sort_values(["FDR q-val", "NES"], ascending=[True, True], na_position="last")
        .copy()
    )
    # Top-25 inspection tables are drawn from ALL pathways so reviewers can inspect
    # leading trends even when zero pathways cross FDR < 0.05
    top_up = (
        df[df["NES"] > 0]
        .sort_values(["FDR q-val", "NES"], ascending=[True, False], na_position="last")
        .head(25)
        .copy()
    )
    top_down = (
        df[df["NES"] < 0]
        .sort_values(["FDR q-val", "NES"], ascending=[True, True], na_position="last")
        .head(25)
        .copy()
    )
    return {
        "all": df,
        "sig": sig_pathways,
        "sig_up": sig_up,
        "sig_down": sig_down,
        "top_up": top_up,
        "top_down": top_down,
        "contrast_test_safe": safe_filename(contrast_test),
    }


def benjamini_hochberg(pvalues):
    """
    Compute Benjamini-Hochberg (BH) step-up FDR q-values while preserving NaNs.

    Why:
        Testing DE independently across K cell types (and GSEA across K cell
        types x 5 collections) inflates the study-wide false discovery rate if
        only per-cell-type FDR is inspected. Computing global BH-FDR over the
        pooled p-values provides a study-wide multiplicity adjustment without
        dropping NaN-filtered hypotheses from the output alignment.
    """
    p = np.asarray(pvalues, dtype=float)
    q = np.full(p.shape, np.nan, dtype=float)
    valid = np.isfinite(p) & (p >= 0.0) & (p <= 1.0)
    m = int(valid.sum())
    if m == 0:
        return q
    p_valid = p[valid]
    # Stable mergesort preserves original ordering among tied p-values
    order = np.argsort(p_valid, kind="mergesort")
    ranked_p = p_valid[order]
    ranks = np.arange(1, m + 1, dtype=float)
    # BH step-up formula: q_(i) = min_{j >= i} (m / j * p_(j)), clipped to [0, 1]
    adj = ranked_p * (m / ranks)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out_valid = np.empty(m, dtype=float)
    out_valid[order] = adj
    q[valid] = out_valid
    return q


# ------------------------------------------------------------------
# Command-line interface definition
# ------------------------------------------------------------------

def build_parser():
    """
    Construct the CLI argument parser for DGE_v3.py.

    Why:
        Returning the parser cleanly from a function (instead of parsing at
        import time) allows `scripts/DGE_v3.py` to be imported by unit tests
        and downstream tools without triggering CLI execution.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Run sample-level pseudobulk differential expression (PyDESeq2 or "
            "edgeR quasi-likelihood) and pre-ranked GSEA with automated model "
            "and QC diagnostics for each annotated cell population."
        )
    )
    parser.add_argument(
        "--project_dir",
        type=str,
        required=True,
        help="Root Scribble project directory; outputs are written to <project_dir>/scribble/DGE/<analysis_name>/.",
    )
    parser.add_argument(
        "--input_file",
        type=str,
        required=True,
        help="Path to the annotated AnnData (.h5ad) file containing raw UMI counts and sample metadata.",
    )
    parser.add_argument(
        "--annotation",
        type=str,
        required=True,
        help="Column in adata.obs defining cell populations to analyse independently (e.g. 'cell_type_major').",
    )
    parser.add_argument(
        "--analysis_name",
        type=str,
        required=True,
        help="Label identifying this analysis run and its output subfolder (e.g. 'combined', 'organoid', 'ex_vivo').",
    )
    parser.add_argument(
        "--samples",
        nargs="+",
        default=None,
        help=(
            "Optional list of sample IDs (matching adata.obs['sample']) to retain. "
            "If omitted, all samples belonging to the requested contrast levels are included."
        ),
    )
    parser.add_argument(
        "--formula",
        type=str,
        required=True,
        help=(
            "Additive design formula for DE modelling, e.g. '~ donor + treatment' or '~ treatment'. "
            "Interaction terms ('*' or ':') are not supported."
        ),
    )
    parser.add_argument(
        "--contrast",
        nargs=3,
        required=True,
        metavar=("VARIABLE", "TEST_LEVEL", "REFERENCE_LEVEL"),
        help=(
            "Three-part categorical contrast (VARIABLE TEST_LEVEL REFERENCE_LEVEL). "
            "Positive log2FoldChange and positive test statistics indicate TEST_LEVEL > REFERENCE_LEVEL. "
            "Example: --contrast treatment IL17A veh"
        ),
    )
    parser.add_argument(
        "--method",
        choices=["pydeseq2", "edger"],
        default="pydeseq2",
        help="Differential expression modelling backend: 'pydeseq2' (NB Wald test) or 'edger' (robust QL F-test) (default: pydeseq2).",
    )
    parser.add_argument(
        "--min_gene_count",
        type=int,
        default=10,
        help=(
            "Minimum pseudobulk count at the median sample library size; converted to a "
            "library-size-aware CPM cutoff for gene prefiltering (default: 10)."
        ),
    )
    parser.add_argument(
        "--min_gene_samples",
        type=int,
        default=None,
        help=(
            "Minimum number of samples meeting the library-size-adjusted CPM threshold. "
            "Defaults to automatic group-size-aware selection (capped at the smaller contrast group size)."
        ),
    )
    parser.add_argument(
        "--min_total_count",
        type=int,
        default=15,
        help="Minimum summed pseudobulk count across all retained samples for a gene to be tested (default: 15).",
    )
    parser.add_argument(
        "--categorical_covariates",
        nargs="+",
        default=None,
        help=(
            "Optional list of model covariates to explicitly cast as categorical blocking factors "
            "(in addition to the contrast variable and standard blocking columns such as donor, batchInfo, sex)."
        ),
    )
    parser.add_argument(
        "--continuous_covariates",
        nargs="+",
        default=None,
        help="Optional list of model covariates to explicitly keep as continuous numeric predictors (e.g. age, weeks).",
    )
    parser.add_argument(
        "--min_cells_per_sample",
        type=int,
        default=20,
        help="Minimum number of cells/nuclei required in a sample for a cell population to form a pseudobulk profile (default: 20).",
    )
    parser.add_argument(
        "--min_samples_per_group",
        type=int,
        default=2,
        help="Minimum number of retained pseudobulk samples required in each contrast arm for DE testing (default: 2).",
    )
    parser.add_argument(
        "--min_informative_donors",
        type=int,
        default=3,
        help=(
            "Minimum number of donors represented in BOTH contrast levels required when "
            "--require_informative_donors is enabled (default: 3)."
        ),
    )
    parser.add_argument(
        "--require_informative_donors",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Require at least --min_informative_donors donors present in both contrast levels. "
            "Use --no-require_informative_donors for unblocked designs."
        ),
    )
    parser.add_argument(
        "--drop_singleton_unpaired_donors",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "When 'donor' is in --formula, drop unpaired donors with only a single sample "
            "(leverage h_ii = 1, zero residual df) before DE fitting. "
            "Use --no-drop_singleton_unpaired_donors to retain them."
        ),
    )
    parser.add_argument(
        "--collapse_donor_replicates",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "Sum replicate samples within each (donor, contrast_level) stratum to eliminate "
            "within-donor pseudoreplication under fixed-effect GLMs."
        ),
    )
    parser.add_argument(
        "--gene_sets_dir",
        type=str,
        default=None,
        help="Optional directory of local version-pinned .gmt files for offline reproducible GSEA (mutually exclusive with --gene_sets_json).",
    )
    parser.add_argument(
        "--gene_sets_json",
        type=str,
        default=None,
        help="Optional JSON file mapping gene-set collection names to local .gmt file paths or Enrichr library names.",
    )
    parser.add_argument(
        "--lfc_shrink",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "For PyDESeq2, also compute shrunken log2 fold changes (log2FoldChange_shrunk) "
            "and apply them to effect-size cutoff tables (*_significant_log2FC1.csv, *_nominal.csv) "
            "while preserving unshrunk MLE log2FoldChange and Wald stat for GSEA."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=0,
        help="Random seed applied across Python, NumPy, R, and GSEApy permutations for reproducibility (default: 0).",
    )
    parser.add_argument(
        "--gsea_permutations",
        type=int,
        default=10000,
        help="Number of gene-label permutations performed per pathway collection in GSEApy prerank (default: 10000).",
    )
    parser.add_argument(
        "--n_cpus",
        type=int,
        default=8,
        help="Number of CPU workers used for PyDESeq2 inference and GSEApy permutations (default: 8).",
    )
    return parser


def parse_args(argv=None):
    """Parse CLI arguments from `argv` (or `sys.argv[1:]` when `argv` is None)."""
    return build_parser().parse_args(argv)

# ------------------------------------------------------------------
# Model-input validation, covariate typing, and design-matrix checks
# ------------------------------------------------------------------

def resolve_categorical_model_columns(
    metadata,
    required_model_columns=None,
    contrast_variable=None,
    explicit_categoricals=None,
    continuous_covariates=None,
):
    """
    Identify which formula covariates must be treated as categorical factors.

    Why:
        If blocking variables such as `donor` or `batchInfo` are encoded as
        integers (e.g., `1, 2, 3`), both Formulaic (PyDESeq2) and R's
        `model.matrix()` silently fit a single linear continuous slope rather
        than categorical dummy indicators. Explicitly classifying blocking
        columns here protects both backends from mis-specified designs while
        allowing users to override via `--continuous_covariates` or
        `--categorical_covariates`.
    """
    if required_model_columns is None:
        required_model_columns = REQUIRED_MODEL_COLUMNS
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if explicit_categoricals is None:
        explicit_categoricals = (
            CATEGORICAL_COVARIATES | EXPLICIT_FORMULA_CATEGORICALS
        )
    if continuous_covariates is None:
        continuous_covariates = CONTINUOUS_COVARIATES

    categorical_cols = set()
    for col in sorted(required_model_columns):
        if col == contrast_variable:
            categorical_cols.add(col)
            continue
        if col in continuous_covariates:
            continue
        if (
            col in explicit_categoricals
            or col.lower() in DEFAULT_CATEGORICAL_COLUMNS
            or pd.api.types.is_bool_dtype(metadata[col])
            or not pd.api.types.is_numeric_dtype(metadata[col])
        ):
            categorical_cols.add(col)
    return categorical_cols


def validate_model_inputs(
    counts,
    metadata,
    contrast_variable=None,
    contrast_test=None,
    contrast_reference=None,
    required_model_columns=None,
    explicit_categoricals=None,
    continuous_covariates=None,
):
    """
    Validate count/metadata index alignment, required columns, non-missing
    values, distinct contrast levels, and standardize covariate dtypes prior
    to fitting either PyDESeq2 or edgeR.

    Why:
        Running one shared validation & dtype-coercion step guarantees that
        both DE backends see the exact same reference-level ordering
        `[contrast_reference, contrast_test]`, categorical blocking strings,
        and float64 continuous covariates, preventing silent sign flips or
        backend divergence.
    """
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if contrast_test is None:
        contrast_test = CONTRAST_TEST
    if contrast_reference is None:
        contrast_reference = CONTRAST_REFERENCE
    if required_model_columns is None:
        required_model_columns = REQUIRED_MODEL_COLUMNS
    if explicit_categoricals is None:
        explicit_categoricals = (
            CATEGORICAL_COVARIATES | EXPLICIT_FORMULA_CATEGORICALS
        )
    if continuous_covariates is None:
        continuous_covariates = CONTINUOUS_COVARIATES

    if contrast_test == contrast_reference:
        raise ValueError(
            "Contrast test and reference levels must be distinct; "
            f"got '{contrast_test}' for both."
        )
    if not counts.index.equals(
        metadata.index
    ):
        raise ValueError(
            "Counts and metadata "
            "are not aligned."
        )
    if (
        contrast_variable
        not in metadata.columns
    ):
        raise ValueError(
            f"Contrast variable "
            f"'{contrast_variable}' "
            "not present in metadata."
        )
    missing_model_columns = (
        set(required_model_columns)
        -
        set(metadata.columns)
    )
    if missing_model_columns:
        raise ValueError(
            "Required model metadata missing: "
            f"{sorted(missing_model_columns)}"
        )
    metadata = metadata.copy()
    missing_values = (
        metadata[
            sorted(required_model_columns)
        ]
        .isna()
        .any()
    )
    bad_columns = (
        missing_values[
            missing_values
        ]
        .index
        .tolist()
    )
    if bad_columns:
        raise ValueError(
            "Missing values in required "
            "metadata columns: "
            f"{bad_columns}"
        )
    metadata[contrast_variable] = (
        metadata[contrast_variable].astype(str)
    )
    contrast_levels = set(
        metadata[contrast_variable].astype(str)
    )
    required_levels = {
        contrast_test,
        contrast_reference,
    }
    missing_levels = (
        required_levels
        -
        contrast_levels
    )
    if missing_levels:
        raise ValueError(
            "Missing contrast levels: "
            f"{sorted(missing_levels)}"
        )

    categorical_cols = resolve_categorical_model_columns(
        metadata=metadata,
        required_model_columns=required_model_columns,
        contrast_variable=contrast_variable,
        explicit_categoricals=explicit_categoricals,
        continuous_covariates=continuous_covariates,
    )
    for col in sorted(required_model_columns):
        if col == contrast_variable:
            metadata[col] = pd.Categorical(
                metadata[col].astype(str),
                categories=[
                    contrast_reference,
                    contrast_test,
                ],
            )
        elif col in categorical_cols:
            metadata[col] = metadata[col].astype(str)
        elif col in continuous_covariates:
            metadata[col] = pd.to_numeric(
                metadata[col],
                errors="raise",
            ).astype(float)
        else:
            if pd.api.types.is_integer_dtype(metadata[col]):
                print(
                    f"[Design] Treating numeric covariate '{col}' as continuous; "
                    f"pass --categorical_covariates {col} if it is a categorical blocking factor."
                )
            metadata[col] = pd.to_numeric(
                metadata[col],
                errors="raise",
            ).astype(float)
    return metadata

def validate_design_matrix(
    design_matrix,
    formula=None,
):
    """
    Ensure the constructed GLM design matrix is finite, full column rank, and
    retains at least one residual degree of freedom (`n_samples > rank`).

    Why:
        - A rank-deficient design matrix (collinear covariates, e.g., batch
          confounded with treatment) makes the contrast unidentifiable.
        - A saturated design (`n_samples == rank`, 0 residual df) has no
          residual degrees of freedom to estimate negative-binomial dispersion,
          causing obscure optimizer failures or arbitrary fallback dispersions.
    """
    if formula is None and args is not None:
        formula = args.formula
    matrix = np.asarray(design_matrix, dtype=float)
    if matrix.ndim != 2 or matrix.shape[0] == 0 or matrix.shape[1] == 0:
        raise ValueError(
            f"Invalid design matrix shape: {matrix.shape}. Formula: {formula}"
        )
    if not np.all(np.isfinite(matrix)):
        raise ValueError(
            f"Non-finite values detected in design matrix. Formula: {formula}"
        )
    rank = int(np.linalg.matrix_rank(matrix))
    if rank < matrix.shape[1]:
        raise ValueError(
            "Design matrix is rank deficient: "
            f"rank={rank}, "
            f"columns={matrix.shape[1]}. "
            f"Formula: {formula}"
        )
    residual_df = matrix.shape[0] - rank
    if residual_df <= 0:
        raise ValueError(
            "Design matrix has zero residual degrees of freedom "
            f"(n_samples={matrix.shape[0]}, rank={rank}); cannot estimate dispersion. "
            f"Formula: {formula}"
        )


# ------------------------------------------------------------------
# Pseudobulk aggregation, donor-design hygiene, and gene prefiltering
# ------------------------------------------------------------------

def prepare_donor_blocked_pseudobulk(
    pb,
    meta_pb,
    contrast_variable=None,
    contrast_test=None,
    contrast_reference=None,
    donor_in_model=None,
    drop_singleton_unpaired_donors=True,
    collapse_donor_replicates=False,
):
    """
    Harden donor-blocked pseudobulk matrices before DE modeling:
      1. When 'donor' is in the design formula and drop_singleton_unpaired_donors=True,
         remove unpaired donors that have only 1 total sample (leverage h_ii = 1,
         0 residual df, contributing no information to the treatment contrast).
      2. When a donor has multiple replicate samples within the same contrast level,
         either collapse counts per (donor, contrast_level) when
         collapse_donor_replicates=True, or warn explicitly about within-donor
         pseudoreplication under fixed-effect GLMs.
    """
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if contrast_test is None:
        contrast_test = CONTRAST_TEST
    if contrast_reference is None:
        contrast_reference = CONTRAST_REFERENCE
    if donor_in_model is None:
        donor_in_model = DONOR_IN_MODEL

    audit = {
        "n_singleton_unpaired_donors_dropped": 0,
        "dropped_singleton_donors": "",
        "donor_replicates_collapsed": False,
        "has_replicated_donors": False,
        "design_warning": "",
    }
    if "donor" not in meta_pb.columns or contrast_variable not in meta_pb.columns:
        return pb, meta_pb, audit

    pb_out = pb.copy()
    meta_out = meta_pb.loc[pb.index].copy()
    groups = meta_out[contrast_variable].astype(str)
    donors = meta_out["donor"].astype(str)

    # 1. Drop leverage-1 singleton unpaired donors when donor is in the model
    if donor_in_model and drop_singleton_unpaired_donors:
        donor_totals = donors.value_counts()
        singleton_donors = sorted(
            donor_totals[donor_totals == 1].index.tolist()
        )
        if singleton_donors:
            keep_mask = ~donors.isin(singleton_donors)
            print(
                f"[Design] Dropping {len(singleton_donors)} singleton unpaired donor(s) "
                f"(leverage=1, 0 residual df under donor-blocked model): {singleton_donors}"
            )
            pb_out = pb_out.loc[keep_mask].copy()
            meta_out = meta_out.loc[keep_mask].copy()
            audit["n_singleton_unpaired_donors_dropped"] = len(singleton_donors)
            audit["dropped_singleton_donors"] = "|".join(singleton_donors)
            groups = meta_out[contrast_variable].astype(str)
            donors = meta_out["donor"].astype(str)

    if len(pb_out) == 0:
        return pb_out, meta_out, audit

    # 2. Detect and optionally collapse within-donor technical/replicate samples
    stratum_counts = (
        pd.DataFrame({"donor": donors, "level": groups})
        .groupby(["donor", "level"], observed=True)
        .size()
    )
    replicated_strata = stratum_counts[stratum_counts > 1]
    if len(replicated_strata) > 0:
        audit["has_replicated_donors"] = True
        if collapse_donor_replicates:
            collapsed_pb_rows = []
            collapsed_meta_rows = []
            collapsed_index = []
            group_keys = pd.DataFrame(
                {"donor": donors, "level": groups},
                index=pb_out.index,
            )
            for (donor_id, level_id), grp in group_keys.groupby(
                ["donor", "level"], sort=True, observed=True
            ):
                sample_ids = grp.index.tolist()
                summed_counts = pb_out.loc[sample_ids].sum(axis=0).astype(np.int64)
                collapsed_id = f"{donor_id}__{level_id}"
                collapsed_index.append(collapsed_id)
                collapsed_pb_rows.append(summed_counts.to_numpy(dtype=np.int64))

                sub_meta = meta_out.loc[sample_ids]
                row = {
                    "sample": collapsed_id,
                    "donor": donor_id,
                    contrast_variable: level_id,
                    "n_cells": int(sub_meta["n_cells"].sum()) if "n_cells" in sub_meta.columns else np.nan,
                    "library_size": int(summed_counts.sum()),
                    "n_collapsed_samples": len(sample_ids),
                    "collapsed_samples": "|".join(map(str, sample_ids)),
                }
                for col in sub_meta.columns:
                    if col in row:
                        continue
                    vals = sub_meta[col].dropna().unique()
                    if len(vals) == 1:
                        row[col] = vals[0]
                    elif len(vals) > 1 and pd.api.types.is_numeric_dtype(sub_meta[col]):
                        row[col] = float(sub_meta[col].mean())
                collapsed_meta_rows.append(row)

            pb_out = pd.DataFrame(
                collapsed_pb_rows,
                index=collapsed_index,
                columns=pb_out.columns,
            )
            meta_out = (
                pd.DataFrame(collapsed_meta_rows)
                .set_index("sample")
                .loc[pb_out.index]
            )
            audit["donor_replicates_collapsed"] = True
            print(
                f"[Design] Collapsed within-donor replicates from {len(pb)} to "
                f"{len(pb_out)} donor x {contrast_variable} pseudobulk profiles."
            )
        else:
            audit["design_warning"] = "REPLICATED_DONORS_PSEUDOREPLICATION"
            print(
                "[Design WARNING] Multiple replicate samples detected within the same "
                f"(donor, {contrast_variable}) stratum ({len(replicated_strata)} strata). "
                "Fixed-effect GLMs treat within-donor replicates as independent and may "
                "inflate Type I error; consider --collapse_donor_replicates or a mixed model."
            )

    return pb_out, meta_out, audit

def pseudobulk_celltype(
    adata,
    cell_type,
    annotation=None,
    min_cells_per_sample=None,
    required_model_columns=None,
):
    """
    Aggregate raw counts within each sample for one cell type using vectorized
    sparse indicator-matrix multiplication in float64 to avoid per-sample
    AnnData slicing loops and float32 precision loss on large counts.
    Returns
    -------
    pb : DataFrame
        samples x genes integer pseudobulk counts
    meta_pb : DataFrame
        sample-level metadata aligned exactly with pb
    """
    if annotation is None:
        annotation = args.annotation
    if min_cells_per_sample is None:
        min_cells_per_sample = args.min_cells_per_sample
    if required_model_columns is None:
        required_model_columns = REQUIRED_MODEL_COLUMNS

    obs = adata.obs
    cell_mask = (obs[annotation] == cell_type).to_numpy()
    if not cell_mask.any():
        return None

    obs_ct = obs.iloc[cell_mask]
    cell_counts = obs_ct["sample"].value_counts()
    keep_samples = sorted(
        cell_counts[cell_counts >= min_cells_per_sample].index.tolist()
    )
    if not keep_samples:
        return None

    sample_keep_mask = obs_ct["sample"].isin(keep_samples).to_numpy()
    kept_positions = np.flatnonzero(cell_mask)[sample_keep_mask]
    if kept_positions.size == 0:
        return None

    obs_sub = obs.iloc[kept_positions]
    sample_to_row = {s: i for i, s in enumerate(keep_samples)}
    row_codes = obs_sub["sample"].map(sample_to_row).to_numpy(dtype=np.int64)

    X_full = adata.layers["counts"] if "counts" in adata.layers else adata.X
    X_sub = X_full[kept_positions, :]
    n_samples = len(keep_samples)
    n_obs_sub = kept_positions.size

    indicator = sparse.csr_matrix(
        (np.ones(n_obs_sub, dtype=np.float64), (row_codes, np.arange(n_obs_sub))),
        shape=(n_samples, n_obs_sub),
    )
    if sparse.issparse(X_sub):
        summed_matrix = indicator.dot(X_sub.astype(np.float64)).toarray()
    else:
        summed_matrix = indicator.dot(np.asarray(X_sub, dtype=np.float64))

    pb = pd.DataFrame(
        np.rint(summed_matrix).astype(np.int64),
        columns=adata.var_names,
        index=keep_samples,
    )

    # Vectorized sample-level metadata aggregation and consistency validation
    metadata_to_retain = (
        set(required_model_columns)
        | {
            "donor",
            "cell_line",
            "weeks",
            "sex",
            "age",
            "batchInfo",
            "treatment",
        }
    ) - {"sample"}

    meta_pb = pd.DataFrame(
        {
            "n_cells": obs_sub["sample"].value_counts().reindex(keep_samples).astype(int),
            "library_size": pb.sum(axis=1).astype(np.int64),
        },
        index=pd.Index(keep_samples, name="sample"),
    )

    for col in sorted(metadata_to_retain):
        if col not in obs_sub.columns:
            continue
        grouped = obs_sub.groupby("sample", observed=True)[col]
        n_unique = grouped.nunique(dropna=True).reindex(keep_samples, fill_value=0)
        inconsistent = n_unique[n_unique > 1]
        if len(inconsistent) > 0:
            bad_sample = inconsistent.index[0]
            raise ValueError(
                f"{bad_sample}: inconsistent {col} within sample"
            )
        first_vals = grouped.first().reindex(keep_samples)
        if first_vals.notna().any():
            meta_pb[col] = first_vals

    return pb, meta_pb


def assess_design(meta_pb):
    """
    Assess whether sufficient biological replication remains after cell-count
    and donor-design filtering to fit the requested contrast.

    Why:
        In single-cell pseudobulk DE, rare cell types often drop below
        `--min_cells_per_sample` in a subset of samples, leaving imbalanced
        groups or fewer than `--min_informative_donors` paired donors. Checking
        eligibility upfront skips underpowered populations cleanly and records
        exact sample/donor structure (`n_informative_donors`, `paired_1to1`,
        `replicated_donors`) in the summary table for transparent auditing.
    """
    variable = CONTRAST_VARIABLE
    test_level = CONTRAST_TEST
    reference_level = CONTRAST_REFERENCE
    if variable not in meta_pb.columns:
        raise ValueError(
            f"Contrast variable '{variable}' "
            "is not present in pseudobulk metadata."
        )
    # ----------------------------------------------
    # Count retained pseudobulk samples in each contrast arm
    # ----------------------------------------------
    groups = meta_pb[variable].astype(str)
    n_test = int(groups.eq(test_level).sum())
    n_reference = int(groups.eq(reference_level).sum())
    result = {
        "n_samples": len(meta_pb),
        f"n_{reference_level}": n_reference,
        f"n_{test_level}": n_test,
    }
    # ----------------------------------------------
    # Donor-aware cross-tabulation (paired vs. replicated donors)
    # An "informative donor" appears in BOTH contrast levels and therefore
    # directly contributes within-donor contrast information under ~ donor + var.
    # ----------------------------------------------
    if "donor" in meta_pb.columns:
        donor_group = pd.crosstab(meta_pb["donor"], groups)
        reference_counts = (
            donor_group[reference_level]
            if reference_level in donor_group.columns
            else pd.Series(0, index=donor_group.index)
        )
        test_counts = (
            donor_group[test_level]
            if test_level in donor_group.columns
            else pd.Series(0, index=donor_group.index)
        )
        # Donors with >=1 sample in both REFERENCE and TEST
        informative = donor_group.index[
            (reference_counts > 0) & (test_counts > 0)
        ].tolist()
        n_informative = len(informative)
        # Clean 1:1 matched donor pairs (exactly 1 sample in each arm)
        paired_1to1 = int(((reference_counts == 1) & (test_counts == 1)).sum())
        # Informative donors with >1 sample in at least one arm (potential pseudoreplication)
        replicated = donor_group.index[
            ((reference_counts > 1) | (test_counts > 1))
            & (reference_counts > 0)
            & (test_counts > 0)
        ].tolist()
        result.update(
            {
                "n_donors": int(meta_pb["donor"].nunique()),
                "n_informative_donors": n_informative,
                "informative_donors": "|".join(map(str, informative)),
                "n_1to1_paired_donors": paired_1to1,
                "replicated_donors": "|".join(map(str, replicated)),
            }
        )
        # Guard against mismatched CLI settings (requiring informative donors
        # when `donor` is not actually included as a blocking term in --formula)
        if args.require_informative_donors:
            if not DONOR_IN_MODEL:
                raise ValueError(
                    "--require_informative_donors was enabled, "
                    "but 'donor' is not present in the model formula. "
                    "Either include donor in the formula or use "
                    "--no-require_informative_donors."
                )
            enough_design = n_informative >= args.min_informative_donors
        else:
            enough_design = True
    else:
        if args.require_informative_donors:
            raise ValueError(
                "--require_informative_donors was enabled, "
                "but donor metadata is unavailable."
            )
        enough_design = True
    # Final eligibility requires minimum sample count in BOTH arms plus donor overlap
    result["eligible"] = (
        (n_reference >= args.min_samples_per_group)
        and (n_test >= args.min_samples_per_group)
        and enough_design
    )
    return result


def filter_genes(
    pb,
    meta_pb=None,
    min_gene_count=None,
    min_gene_samples=None,
    min_total_count=None,
    contrast_variable=None,
    contrast_test=None,
    contrast_reference=None,
    large_n=10,
    min_prop=0.7,
):
    """
    Library-size- and group-size-aware pseudobulk gene prefilter (analogous
    to `edgeR::filterByExpr`).

    Why:
        1. Pseudobulk library sizes routinely vary 10-100x across samples
           because cell counts differ per sample. Translating `min_gene_count`
           into a CPM cutoff at the median library size evaluates all samples
           on a depth-normalized footing rather than penalizing shallow samples
           or letting trace noise pass in ultra-deep samples.
        2. Capping the required sample count (`n_required`) at the smaller
           contrast group size ensures condition-specific on/off genes (e.g.,
           induced in all 2 TEST samples and 0 in REFERENCE) are never silently
           discarded before DE testing.
        3. Requiring `min_total_count` prevents extremely sparse single-read
           artifacts from entering dispersion estimation.
    """
    if min_gene_count is None:
        min_gene_count = args.min_gene_count
    if min_gene_samples is None:
        min_gene_samples = args.min_gene_samples
    if min_total_count is None:
        min_total_count = args.min_total_count
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if contrast_test is None:
        contrast_test = CONTRAST_TEST
    if contrast_reference is None:
        contrast_reference = CONTRAST_REFERENCE

    if pb.shape[0] == 0 or pb.shape[1] == 0:
        return pb.iloc[:, 0:0]

    # Compute per-sample library sizes and derive CPM threshold at median depth
    lib_sizes = pb.sum(axis=1).astype(float)
    pos_libs = lib_sizes[lib_sizes > 0]
    if pos_libs.empty:
        return pb.iloc[:, 0:0]

    median_lib_size = float(np.median(pos_libs))
    cpm_threshold = (float(min_gene_count) / median_lib_size) * 1e6

    # Convert counts to CPM safely (zero-depth samples yield 0 CPM rather than inf/NaN)
    safe_libs = lib_sizes.replace(0.0, np.nan)
    cpm = pb.div(safe_libs, axis=0).fillna(0.0) * 1e6

    # Identify the smaller contrast group size so condition-exclusive genes remain testable
    min_group_size = pb.shape[0]
    if meta_pb is not None and contrast_variable in meta_pb.columns:
        groups = meta_pb.loc[pb.index, contrast_variable].astype(str)
        n_test = int(groups.eq(contrast_test).sum())
        n_ref = int(groups.eq(contrast_reference).sum())
        positive_group_sizes = [n for n in (n_test, n_ref) if n > 0]
        if positive_group_sizes:
            min_group_size = min(positive_group_sizes)

    # Apply filterByExpr's smooth large-cohort scaling (above large_n=10) when auto,
    # or clamp explicit user --min_gene_samples to min_group_size
    if min_gene_samples is None:
        if min_group_size > large_n:
            n_required = large_n + (min_group_size - large_n) * min_prop
        else:
            n_required = min_group_size
        n_required = max(1, int(np.floor(n_required + 1e-9)))
    else:
        if min_gene_samples > min_group_size:
            print(
                f"[Filter] Capping min_gene_samples from {min_gene_samples} "
                f"to smaller contrast group size ({min_group_size}) to preserve "
                "condition-specific genes."
            )
            n_required = max(1, int(min_group_size))
        else:
            n_required = max(1, int(min_gene_samples))

    keep = (
        ((cpm >= cpm_threshold).sum(axis=0) >= n_required)
        & (pb.sum(axis=0) >= min_total_count)
    )
    return pb.loc[:, keep]


# ------------------------------------------------------------------
# Differential expression backends: PyDESeq2 and edgeR (quasi-likelihood)
# ------------------------------------------------------------------

def run_pydeseq2(
    counts,
    metadata,
    formula=None,
    contrast_variable=None,
    contrast_test=None,
    contrast_reference=None,
    n_cpus=None,
    lfc_shrink=False,
):
    """
    Fit a negative-binomial GLM with empirical-Bayes dispersion shrinkage using
    PyDESeq2 and extract Wald test results for `TEST` vs. `REFERENCE`.

    Why:
        - `refit_cooks=True` replaces extreme single-sample outlier counts in
          designs with sufficient replicates rather than letting one outlier
          sample drive false-positive DE calls.
        - `DeseqStats(..., contrast=[var, test, ref])` guarantees that positive
          `log2FoldChange` and positive Wald `stat` always mean `TEST > REF`.
        - When `lfc_shrink=True`, shrunken LFCs are computed on a separate
          `DeseqStats` instance and attached as `log2FoldChange_shrunk` so the
          unshrunk Wald `stat` (required for unbiased GSEA ranking) is preserved.
    """
    if formula is None:
        formula = args.formula
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if contrast_test is None:
        contrast_test = CONTRAST_TEST
    if contrast_reference is None:
        contrast_reference = CONTRAST_REFERENCE
    if n_cpus is None:
        n_cpus = args.n_cpus

    DeseqDataSet, DeseqStats, DefaultInference = _load_pydeseq2()
    metadata = validate_model_inputs(
        counts,
        metadata,
        contrast_variable=contrast_variable,
        contrast_test=contrast_test,
        contrast_reference=contrast_reference,
    )
    design_formula = translate_formula_for_pydeseq2(formula)
    inference = DefaultInference(n_cpus=n_cpus)
    dds = DeseqDataSet(
        counts=counts,
        metadata=metadata,
        design=design_formula,
        refit_cooks=True,
        inference=inference,
        quiet=True,
    )
    # Fail fast before expensive dispersion fitting if the design matrix is
    # rank-deficient or saturated (0 residual degrees of freedom)
    validate_design_matrix(
        np.asarray(dds.obsm["design_matrix"]),
        formula=design_formula,
    )
    dds.deseq2()

    # Wald test for the explicit TEST vs REFERENCE contrast
    ds = DeseqStats(
        dds,
        contrast=[contrast_variable, contrast_test, contrast_reference],
        inference=inference,
        quiet=True,
    )
    ds.summary()
    de = format_pydeseq2_results(ds.results_df)

    # Optional empirical-Bayes LFC shrinkage for noisy low-count genes;
    # stored in a separate column so raw MLE LFC and Wald stat remain untouched
    if lfc_shrink:
        design_cols = (
            list(dds.obsm["design_matrix"].columns)
            if hasattr(dds.obsm["design_matrix"], "columns")
            else []
        )
        coeff_candidates = [
            c
            for c in design_cols
            if str(c) == f"{contrast_variable}[T.{contrast_test}]"
            or str(c) == f"{contrast_variable}_{contrast_test}_vs_{contrast_reference}"
        ]
        if coeff_candidates:
            ds_shrunk = DeseqStats(
                dds,
                contrast=[contrast_variable, contrast_test, contrast_reference],
                inference=inference,
                quiet=True,
            )
            ds_shrunk.summary()
            ds_shrunk.lfc_shrink(coeff=coeff_candidates[0])
            shrunk_map = ds_shrunk.results_df["log2FoldChange"].to_dict()
            de["log2FoldChange_shrunk"] = de["gene"].map(shrunk_map)
        else:
            print(
                "[PyDESeq2 WARNING] --lfc_shrink requested, but matching design "
                f"coefficient could not be identified in {design_cols}; skipping LFC shrinkage."
            )
    return de, dds, ds


def format_pydeseq2_results(
    results,
):
    """
    Standardize `DeseqStats.results_df` into the common pipeline DE schema
    (`gene`, `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pval`, `FDR`).

    Why:
        Setting `de.index.name = "gene"` prior to `reset_index()` ensures the
        gene identifier column is always named `"gene"` regardless of whether
        `adata.var.index.name` was `None` or a custom string.
    """
    de = results.copy()
    de.index.name = "gene"
    de = de.reset_index().rename(
        columns={
            "pvalue": "pval",
            "padj": "FDR",
            "stat": "stat",
        }
    )
    return de


def assess_edger_qc(
    diagnostics,
):
    """
    Triage edgeR fit quality into `OK` (0 flags), `CHECK` (1 flag), or
    `REVIEW` (>=2 flags) based on dispersion outliers, biological coefficient
    of variation (BCV), and low-expression fraction.

    Why:
        Guarding every comparison with `np.isfinite()` prevents missing/NaN
        diagnostics from silently misclassifying a cell type.
    """
    flags = []
    if (
        np.isfinite(diagnostics.get("pct_dispersion_outliers", np.nan))
        and diagnostics["pct_dispersion_outliers"] > 5
    ):
        flags.append("DISPERSION_OUTLIERS")
    if (
        np.isfinite(diagnostics.get("median_bcv", np.nan))
        and diagnostics["median_bcv"] > 0.3
    ):
        flags.append("HIGH_MEDIAN_BCV")
    if (
        np.isfinite(diagnostics.get("max_bcv", np.nan))
        and diagnostics["max_bcv"] > 1.25
    ):
        flags.append("EXTREME_BCV")
    if (
        np.isfinite(diagnostics.get("pct_AveLogCPM_lt0", np.nan))
        and diagnostics["pct_AveLogCPM_lt0"] > 25
    ):
        flags.append("LOW_EXPRESSION")
    if not flags:
        review_status = "OK"
    elif len(flags) == 1:
        review_status = "CHECK"
    else:
        review_status = "REVIEW"
    return (
        review_status,
        flags,
    )

def format_edger_results(
    de,
    counts,
    effective_lib_size=None,
):
    """
    Convert edgeR output to
    PyDESeq2-compatible schema.

    Computes baseMean from effective-library-size-normalized counts (matching
    DESeq2's geometric-mean-1 size-factor convention) when effective_lib_size
    is provided, and derives a signed two-sided normal z-equivalent from the
    exact gene-specific quasi-likelihood F p-value while preserving NaN for
    unestimable genes.
    """
    de = de.copy()
    if effective_lib_size is not None:
        eff = np.asarray(effective_lib_size, dtype=float)
        if eff.shape[0] == counts.shape[0] and np.all(np.isfinite(eff)) and np.all(eff > 0):
            geom_mean = float(np.exp(np.mean(np.log(eff))))
            rel_sf = eff / geom_mean
            norm_counts = counts.div(rel_sf, axis=0)
            gene_means = norm_counts.mean(axis=0)
        else:
            gene_means = counts.mean(axis=0)
    else:
        gene_means = counts.mean(axis=0)

    aligned_means = gene_means.reindex(de.index)
    if aligned_means.isna().all() and len(de) > 0:
        gene_means_str = gene_means.copy()
        gene_means_str.index = gene_means_str.index.astype(str)
        aligned_means = gene_means_str.reindex(de.index.astype(str))
    de["baseMean"] = aligned_means.to_numpy(dtype=float)
    de["lfcSE"] = np.nan
    if "PValue" not in de.columns or "logFC" not in de.columns:
        raise ValueError(
            "edgeR results must contain 'logFC' and 'PValue' columns. "
            f"Available columns: {list(de.columns)}"
        )
    logfc = pd.to_numeric(de["logFC"], errors="coerce")
    pval = pd.to_numeric(de["PValue"], errors="coerce")
    valid = (
        np.isfinite(logfc)
        & np.isfinite(pval)
        & (pval >= 0.0)
        & (pval <= 1.0)
    )
    z_abs = pd.Series(np.nan, index=de.index, dtype=float)
    if "z_abs" in de.columns:
        r_z_abs = pd.to_numeric(de["z_abs"], errors="coerce")
    else:
        r_z_abs = pd.Series(np.nan, index=de.index, dtype=float)

    pos_p = valid & (pval > 0.0)
    if pos_p.any():
        z_abs.loc[pos_p] = stats.norm.isf(pval.loc[pos_p].to_numpy(dtype=float) / 2.0)

    zero_p = valid & (pval == 0.0)
    if zero_p.any():
        # Prefer exact R log-space qnorm(log_p - log(2)) when available; otherwise clamp to tiny float
        fallback_z = float(stats.norm.isf(np.finfo(float).tiny / 2.0))
        use_r = zero_p & np.isfinite(r_z_abs) & (r_z_abs >= 0.0)
        if use_r.any():
            z_abs.loc[use_r] = r_z_abs.loc[use_r]
        use_fallback = zero_p & (~use_r)
        if use_fallback.any():
            z_abs.loc[use_fallback] = fallback_z

    stat = pd.Series(np.nan, index=de.index, dtype=float)
    stat.loc[valid] = np.sign(logfc.loc[valid]) * z_abs.loc[valid]
    de["stat"] = stat
    de.index.name = "gene"
    de = (
        de
        .reset_index()
        .rename(
            columns={
                "logFC": "log2FoldChange",
                "PValue": "pval",
            }
        )
    )
    return de[
        [
            "gene",
            "baseMean",
            "log2FoldChange",
            "lfcSE",
            "stat",
            "pval",
            "FDR",
        ]
    ]

def run_edger(
    pb,
    meta_pb,
    formula=None,
    contrast_variable=None,
    contrast_test=None,
    contrast_reference=None,
    seed=0,
):
    """
    Run edgeR quasi-likelihood differential expression inside an isolated R
    environment using the user-supplied design formula and contrast.
    Returns
    -------
    de
        Results table matching PyDESeq2 schema.

    dge
        edgeR DGEList object

    fit
        edgeR glmQLFit object
    """
    if formula is None:
        formula = args.formula
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if contrast_test is None:
        contrast_test = CONTRAST_TEST
    if contrast_reference is None:
        contrast_reference = CONTRAST_REFERENCE

    ro, localconverter, pandas2ri = _load_rpy2()
    metadata = validate_model_inputs(
        pb,
        meta_pb,
        contrast_variable=contrast_variable,
        contrast_test=contrast_test,
        contrast_reference=contrast_reference,
    )
    r_formula = translate_formula_for_r(formula)
    categorical_cols = sorted(
        resolve_categorical_model_columns(
            metadata=metadata,
            contrast_variable=contrast_variable,
        )
    )
    env_name = ".__scribble_edger_env__"
    with localconverter(
        ro.default_converter
        + pandas2ri.converter
    ):
        r_counts = ro.conversion.py2rpy(pb.T)
        r_metadata = ro.conversion.py2rpy(metadata)

    try:
        # Create a dedicated temporary R environment so no objects pollute
        # globalenv() across cell types; seed R RNG for reproducibility
        ro.r(f"{env_name} <- new.env(parent = baseenv())")
        ro.r(f"set.seed({int(seed)}L)")
        edger_env = ro.globalenv[env_name]
        edger_env["counts"] = r_counts
        edger_env["metadata"] = r_metadata
        edger_env["formula_str"] = r_formula
        edger_env["contrast_var"] = contrast_variable
        edger_env["contrast_ref"] = contrast_reference
        edger_env["contrast_test"] = contrast_test
        edger_env["cat_cols"] = ro.StrVector(categorical_cols)
        # Stage 1 in R: enforce explicit factor levels (REFERENCE first so
        # positive coefficients correspond to TEST - REFERENCE), compute TMM
        # library normalization factors, and build the design matrix via
        # stats::as.formula() (never raw string interpolation)
        ro.r(
            f"""
            local({{
                for (col in cat_cols) {{
                    if (col %in% colnames(metadata)) {{
                        if (col == contrast_var) {{
                            metadata[[col]] <- factor(
                                as.character(metadata[[col]]),
                                levels = c(contrast_ref, contrast_test)
                            )
                        }} else {{
                            metadata[[col]] <- factor(as.character(metadata[[col]]))
                        }}
                    }}
                }}
                dge <- edgeR::DGEList(counts)
                dge <- edgeR::normLibSizes(dge)
                design <- stats::model.matrix(
                    stats::as.formula(formula_str),
                    data = metadata
                )
            }}, envir = {env_name})
            """
        )
        # Validate rank and residual df on the exact R design matrix before fitting
        design = np.asarray(ro.r(f"as.matrix({env_name}$design)"))
        validate_design_matrix(design, formula=r_formula)
        design_cols = list(ro.r(f"colnames({env_name}$design)"))
        # Build exact contrast vector (+1 TEST, -1 REF for no-intercept designs)
        contrast_vec = build_edger_contrast_vector(
            design_cols=design_cols,
            contrast_variable=contrast_variable,
            contrast_test=contrast_test,
            contrast_reference=contrast_reference,
        )
        edger_env["contrast_vec"] = ro.FloatVector(contrast_vec.tolist())
        # Stage 2 in R: estimate NB dispersions, fit robust quasi-likelihood
        # GLM, test the exact contrast, and compute log-space normal quantiles
        # (`z_abs`) so even extreme PValue==0 underflows preserve ranking order
        ro.r(
            f"""
            local({{
                dge <- edgeR::estimateDisp(dge, design)
                fit <- edgeR::glmQLFit(dge, design, robust = TRUE)
                qlf <- edgeR::glmQLFTest(fit, contrast = contrast_vec)
                results <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
                idx <- match(rownames(results), rownames(qlf$table))
                df2 <- if (length(qlf$df.total) == 1L) qlf$df.total else qlf$df.total[idx]
                log_p <- stats::pf(
                    qlf$table$F[idx],
                    df1 = 1,
                    df2 = df2,
                    lower.tail = FALSE,
                    log.p = TRUE
                )
                results$z_abs <- stats::qnorm(
                    log_p - log(2),
                    lower.tail = FALSE,
                    log.p = TRUE
                )
            }}, envir = {env_name})
            """
        )
        with localconverter(
            ro.default_converter
            + pandas2ri.converter
        ):
            results_df = ro.conversion.rpy2py(
                ro.r(f"as.data.frame({env_name}$results)")
            )
        fit = ro.r(f"{env_name}$fit")
        dge = ro.r(f"{env_name}$dge")
        # Pass TMM effective library sizes so edgeR baseMean matches DESeq2's
        # geometric-mean-1 size-factor-normalized count scale
        lib_sizes = np.asarray(dge.rx2("samples").rx2("lib.size"), dtype=float)
        norm_factors = np.asarray(dge.rx2("samples").rx2("norm.factors"), dtype=float)
        effective_lib_size = lib_sizes * norm_factors
        de = format_edger_results(
            results_df,
            pb,
            effective_lib_size=effective_lib_size,
        )
        return (
            de,
            dge,
            fit,
        )
    finally:
        # Always clean up the temporary R environment even if model fitting fails
        ro.r(
            f"if (exists('{env_name}', envir = globalenv(), inherits = FALSE)) "
            f"rm(list = '{env_name}', envir = globalenv())"
        )


def make_gsea_ranking(de):
    """
    Construct a deterministic, finite, deduplicated pre-ranked gene list from
    signed DE test statistics (`stat`) and report the percentage of tied ranks.

    Why:
        - Pre-ranked GSEA requires every gene to have a finite numeric score
          ordered from most up-regulated (+ve) to most down-regulated (-ve).
        - Sorting by `["rank", "gene"]` breaks ties deterministically across
          runs and platforms.
        - Tracking `duplicate_rank_pct` surfaces degenerate fits where many
          genes collapse to identical statistics (which weakens GSEA power).
    """
    ranking = (
        de[["gene", "stat"]]
        .rename(columns={"stat": "rank"})
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
        .drop_duplicates(subset="gene")
        .sort_values(
            ["rank", "gene"],
            ascending=[False, True],
        )
    )
    duplicate_rank_pct = (
        ranking["rank"].duplicated(keep=False).mean() * 100
    )
    return ranking, duplicate_rank_pct


# ------------------------------------------------------------------
# Shared backend-agnostic QC and inspection data preparation
# ------------------------------------------------------------------

def prepare_deseq2_inspection_data(dds, meta_pb):
    """
    Extract linear-scale normalized counts, Cook's distances, and aligned
    sample metadata from a fitted PyDESeq2 `DeseqDataSet`.

    Why:
        Returning linear-scale `normed_counts` establishes a unified contract
        with `prepare_edger_inspection_data()` so `calculate_pca()` applies
        `log2(x + 1)` exactly once regardless of DE backend.
    """
    sample_names = list(dds.obs_names)
    gene_names = list(dds.var_names)
    normed = pd.DataFrame(
        np.asarray(dds.layers["normed_counts"]),
        index=sample_names,
        columns=gene_names,
    )
    cooks = pd.DataFrame(
        np.asarray(dds.layers["cooks"]),
        index=sample_names,
        columns=gene_names,
    )
    sample_info = meta_pb.loc[sample_names].copy()
    sample_info["size_factor"] = np.asarray(
        dds.obs["size_factors"],
        dtype=float,
    )
    if "library_size" not in sample_info.columns:
        sample_info["library_size"] = np.nan
    return sample_names, normed, cooks, sample_info


def prepare_edger_inspection_data(
    dge,
    counts,
    meta_pb,
):
    """
    Extract matrices and sample metadata
    required by the shared inspection
    framework.
    Returns objects matching the interface
    expected by generate_inspection().
    """
    sample_names = (
        counts.index
        .astype(str)
        .tolist()
    )
    gene_names = (
        counts.columns
        .astype(str)
        .tolist()
    )
    # ------------------------------------------
    # Normalised expression (linear scale)
    #
    # Return linear CPM derived from edgeR-
    # normalised library sizes so calculate_pca()
    # applies log2(x + 1) once, matching the
    # PyDESeq2 inspection contract.
    # ------------------------------------------
    norm_factors = np.asarray(
        dge.rx2("samples")
        .rx2("norm.factors"),
        dtype=float,
    )
    lib_sizes = np.asarray(
        dge.rx2("samples")
        .rx2("lib.size"),
        dtype=float,
    )
    effective_lib_size = (
        lib_sizes
        * norm_factors
    )
    safe_effective_lib_size = np.where(
        effective_lib_size > 0,
        effective_lib_size,
        np.nan,
    )
    cpm = (
        counts
        .div(
            safe_effective_lib_size,
            axis=0,
        )
        .fillna(0.0)
        * 1e6
    )
    normed = pd.DataFrame(
        cpm.to_numpy(dtype=float),
        index=sample_names,
        columns=gene_names,
    )
    # ------------------------------------------
    # No DESeq2-style Cook's distances
    # ------------------------------------------
    cooks = pd.DataFrame(
        np.nan,
        index=sample_names,
        columns=gene_names,
    )
    # ------------------------------------------
    # Sample metadata
    # Align using counts.index first so integer
    # sample IDs do not raise KeyError, then
    # normalize index to string sample_names.
    # ------------------------------------------
    if counts.index.isin(meta_pb.index).all():
        sample_info = meta_pb.loc[counts.index].copy()
    else:
        meta_str = meta_pb.copy()
        meta_str.index = meta_str.index.astype(str)
        sample_info = meta_str.loc[sample_names].copy()
    sample_info.index = sample_names
    sample_info.index.name = "sample"
    sample_info["library_size"] = (
        lib_sizes
    )
    sample_info["size_factor"] = (
        norm_factors
    )
    return (
        sample_names,
        normed,
        cooks,
        sample_info,
    )



def generate_edger_inspection(
    dge,
    counts,
    meta_pb,
    cell_type,
    method,
    fit=None,
    output_dir=None,
    contrast_variable=None,
    donor_audit=None,
):
    """
    Generate edgeR inspection outputs
    compatible with the DESeq2
    inspection workflow.
    """
    if output_dir is None:
        output_dir = INSPECTION_DIR
    (
        sample_names,
        normed,
        cooks,
        sample_info,
    ) = prepare_edger_inspection_data(
        dge=dge,
        counts=counts,
        meta_pb=meta_pb,
    )
    model_diagnostics = (
        calculate_edger_model_diagnostics(
            dge=dge,
            fit=fit,
        )
    )
    model_diagnostics = (
        add_model_percentages(
            model_diagnostics
        )
    )
    cell_dir = (
        Path(output_dir)
        / safe_filename(cell_type)
    )
    cell_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    plot_edger_dispersion(
        dge,
        cell_type,
        cell_dir,
    )
    save_edger_dispersion_data(
        dge,
        counts.columns.astype(str).tolist(),
        cell_dir,
        fit=fit,
    )
    return generate_inspection(
        sample_names=sample_names,
        normed=normed,
        cooks=cooks,
        sample_info=sample_info,
        model_diagnostics=model_diagnostics,
        cell_type=cell_type,
        method=method,
        output_dir=output_dir,
        contrast_variable=contrast_variable,
        donor_audit=donor_audit,
    )

def generate_inspection(
    sample_names,
    normed,
    cooks,
    sample_info,
    model_diagnostics,
    cell_type,
    method,
    output_dir=None,
    contrast_variable=None,
    donor_audit=None,
):
    """
    Generate QC/inspection outputs for one cell type.
    Backend-agnostic:
        PyDESeq2
        edgeR
    """
    if output_dir is None:
        output_dir = INSPECTION_DIR
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    cell_dir = (
        Path(output_dir)
        / safe_filename(cell_type)
    )
    cell_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    # --------------------------------------------------------------
    # Sample QC
    # --------------------------------------------------------------
    sample_info = calculate_sample_qc(
        sample_info,
        normed,
        cooks,
    )
    sample_info.to_csv(
        cell_dir / "sample_qc.csv"
    )
    # --------------------------------------------------------------
    # PCA
    # --------------------------------------------------------------
    pca_df, explained, pca_genes, log_normed = (
        calculate_pca(
            normed,
            sample_names,
            sample_info,
            contrast_variable=contrast_variable,
        )
    )
    save_pca_data(
        pca_df,
        cell_dir,
    )
    if contrast_variable in pca_df.columns:
        plot_pca(
            pca_df,
            explained,
            cell_type,
            cell_dir,
            group_by=contrast_variable,
            filename=(
                f"pca_{safe_filename(contrast_variable)}.png"
            ),
        )
    if "donor" in pca_df.columns:
        plot_pca(
            pca_df,
            explained,
            cell_type,
            cell_dir,
            group_by="donor",
            filename="pca_donor.png",
            legend_kwargs={
                "bbox_to_anchor": (1.02, 1),
                "loc": "upper left",
                "fontsize": 7,
            },
        )
    # --------------------------------------------------------------
    # Correlation
    # --------------------------------------------------------------
    plot_sample_correlation(
        log_normed,
        pca_genes,
        cell_type,
        cell_dir,
    )
    # --------------------------------------------------------------
    # Library metrics
    # --------------------------------------------------------------
    plot_size_factors(
        sample_info,
        cell_type,
        cell_dir,
        method
    )
    library_metrics = (
        calculate_library_metrics(
            sample_info,
            contrast_variable=contrast_variable,
            contrast_test=CONTRAST_TEST,
            contrast_reference=CONTRAST_REFERENCE,
        )
    )
    # --------------------------------------------------------------
    # Cook's metrics
    # --------------------------------------------------------------
    if method == "edger":
        cooks_metrics = (
            calculate_edger_cooks_metrics(
                sample_info
            )
        )
    else:
        plot_cooks(
            cooks,
            sample_names,
            cell_type,
            cell_dir,
        )
        save_cooks_summary(
            cooks,
            sample_names,
            cell_dir,
        )
        cooks_metrics = (
            calculate_cooks_metrics(
                sample_info
            )
        )
    # --------------------------------------------------------------
    # Automated triage
    # --------------------------------------------------------------
    if method == "edger":
        review_status, flags = (
            assess_edger_qc(
                model_diagnostics
            )
        )
    else:
        review_status, flags = (
            assess_qc(
                model_diagnostics,
            )
        )
    # --------------------------------------------------------------
    # Report
    # --------------------------------------------------------------
    if method == "edger":
        write_edger_diagnostics_report(
            cell_dir=cell_dir,
            cell_type=cell_type,
            n_samples=len(sample_names),
            library_metrics=library_metrics,
            model_diagnostics=model_diagnostics,
            review_status=review_status,
            flags=flags,
            donor_audit=donor_audit,
        )
    else:
        write_diagnostics_report(
            cell_dir=cell_dir,
            cell_type=cell_type,
            n_samples=len(sample_names),
            library_metrics=library_metrics,
            model_diagnostics=model_diagnostics,
            cooks_metrics=cooks_metrics,
            review_status=review_status,
            flags=flags,
            donor_audit=donor_audit,
        )
    # --------------------------------------------------------------
    # Summary row
    # --------------------------------------------------------------
    return build_inspection_summary(
        cell_type=cell_type,
        n_samples=len(sample_names),
        library_metrics=library_metrics,
        pca_explained=explained,
        model_diagnostics=model_diagnostics,
        cooks_metrics=cooks_metrics,
        review_status=review_status,
        flags=flags,
    )


def _format_donor_audit_lines(donor_audit):
    """Format donor-blocked design hygiene lines for diagnostics.txt."""
    if not isinstance(donor_audit, dict):
        return []
    warning = donor_audit.get("design_warning") or "None"
    return [
        "",
        "DESIGN HYGIENE",
        f"Has replicated donors: {bool(donor_audit.get('has_replicated_donors', False))}",
        f"Donor replicates collapsed: {bool(donor_audit.get('donor_replicates_collapsed', False))}",
        f"Singleton unpaired donors dropped: {int(donor_audit.get('n_singleton_unpaired_donors_dropped', 0) or 0)}",
        f"Design warning: {warning}",
    ]


def write_edger_diagnostics_report(
    cell_dir,
    cell_type,
    n_samples,
    library_metrics,
    model_diagnostics,
    review_status,
    flags,
    donor_audit=None,
):
    """
    Write a human-readable `diagnostics.txt` report summarizing sample depth
    balance, edgeR BCV/tagwise dispersion, quasi-likelihood prior df/outliers,
    automated triage status, and multiplicity/GSEA interpretation caveats.
    """
    diagnostics = [
        f"Cell type: {cell_type}",
        f"Samples: {n_samples}",
        f"Genes fitted: {model_diagnostics['n_genes']}",
        "",
        "DESCRIPTIVE SAMPLE METRICS",
        (
            "Library size max/min ratio: "
            f"{library_metrics['library_size_ratio']:.2f}"
        ),
        (
            "Normalisation factor max/min ratio: "
            f"{library_metrics['size_factor_ratio']:.2f}"
        ),
        (
            "log10(library size) vs "
            "log10(normalisation factor) correlation: "
            f"{library_metrics['size_factor_library_corr']:.3f}"
        ),

        (
            "log10(nuclei count) vs "
            "log10(library size) correlation: "
            f"{library_metrics['cell_count_library_corr']:.3f}"
        ),
        (
            "Contrast group median n_cells ratio (TEST/REF): "
            f"{library_metrics.get('n_cells_group_median_ratio', np.nan):.2f} "
            f"(Mann-Whitney p={library_metrics.get('n_cells_contrast_pval', np.nan):.3g})"
        ),
        (
            "Contrast group median library size ratio (TEST/REF): "
            f"{library_metrics.get('library_size_group_median_ratio', np.nan):.2f} "
            f"(Mann-Whitney p={library_metrics.get('library_size_contrast_pval', np.nan):.3g})"
        ),
        (
            "Contrast depth confounding flag: "
            f"{library_metrics.get('contrast_depth_confounded', False)}"
        ),
        "",
        "EDGER MODEL DIAGNOSTICS",
        (
            "Median tagwise dispersion: "
            f"{model_diagnostics['median_dispersion']:.4f}"
        ),
        (
            "Maximum tagwise dispersion: "
            f"{model_diagnostics['max_dispersion']:.4f}"
        ),
        (
            "Median BCV: "
            f"{model_diagnostics['median_bcv']:.4f}"
        ),
        (
            "Mean BCV: "
            f"{model_diagnostics['mean_bcv']:.4f}"
        ),
        (
            "Maximum BCV: "
            f"{model_diagnostics['max_bcv']:.4f}"
        ),
        (
            "Median AveLogCPM: "
            f"{model_diagnostics['median_AveLogCPM']:.3f}"
        ),
        (
            "Genes with AveLogCPM < 0: "
            f"{model_diagnostics['pct_AveLogCPM_lt0']:.2f}%"
        ),
        (
            "Median QL prior df: "
            f"{model_diagnostics.get('median_ql_df_prior', np.nan):.2f}"
        ),
        (
            "Minimum QL prior df: "
            f"{model_diagnostics.get('min_ql_df_prior', np.nan):.2f}"
        ),
        (
            "Median QL dispersion (s2.post): "
            f"{model_diagnostics.get('median_ql_dispersion', np.nan):.4f}"
        ),
        (
            "QL outlier genes (df.prior < 0.5 * median): "
            f"{model_diagnostics.get('n_ql_outlier_genes', np.nan)}"
        ),
        "",
        "AUTOMATED TRIAGE",
        (
            "Review status: "
            f"{review_status}"
        ),
        (
            "Flags: "
            f"{', '.join(flags) if flags else 'None'}"
        ),
        *_format_donor_audit_lines(donor_audit),
        "",
        (
            "NOTE: DE FDR is computed per cell type; see "
            "all_celltypes_global_fdr.csv / all_pathways_global_fdr.csv "
            "for cross-cell-type and cross-collection BH-FDR. Pre-ranked GSEA "
            "uses gene-label permutation, which can be anti-conservative under "
            "inter-gene correlation."
        ),
    ]
    with open(
        cell_dir / "diagnostics.txt",
        "w",
    ) as handle:
        handle.write(
            "\n".join(diagnostics)
        )

# ------------------------------------------------------------------
# Sample-level QC and pseudobulk PCA
# ------------------------------------------------------------------
def calculate_sample_qc(sample_info, normed, cooks):
    """
    Compute per-sample gene detection and Cook's distance influence quantiles,
    sorted by descending `cooks_q99` so the most influential samples appear at
    the top of `sample_qc.csv` for rapid visual triage.
    """
    sample_info["n_detected_genes"] = (normed > 0).sum(axis=1)
    sample_info["max_cooks"] = cooks.max(axis=1)
    sample_info["median_cooks"] = cooks.median(axis=1)
    sample_info["cooks_q95"] = cooks.quantile(0.95, axis=1)
    sample_info["cooks_q99"] = cooks.quantile(0.99, axis=1)
    sample_info["n_cooks_gt_1"] = (cooks > 1).sum(axis=1)
    sample_info["n_cooks_gt_5"] = (cooks > 5).sum(axis=1)
    return sample_info.sort_values(
        "cooks_q99",
        ascending=False,
    )


def calculate_pca(
    normed,
    sample_names,
    sample_info,
    n_genes=1000,
    contrast_variable=None,
):
    """
    Compute sample-level pseudobulk PCA via centered SVD on `log2(normed + 1)`
    across the top `n_genes` most variable genes.

    Why:
        - Selecting the top 1,000 variable genes focuses PCA on biological and
          major technical axes (donor, batch, treatment) rather than low-count
          Poisson noise.
        - Using `np.linalg.svd` directly avoids a scikit-learn dependency and
          lets us guard degenerate edge cases (1 gene, <2 samples, or 0 total
          variance) without IndexError or divide-by-zero crashes.
    """
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE

    log_normed = np.log2(normed.clip(lower=0) + 1)
    gene_variance = (
        log_normed
        .var(axis=0)
        .sort_values(ascending=False)
    )
    n_pca_genes = min(n_genes, len(gene_variance))
    pca_genes = gene_variance.head(n_pca_genes).index

    n_samples = len(sample_names)
    pc1 = np.full(n_samples, np.nan, dtype=float)
    pc2 = np.full(n_samples, np.nan, dtype=float)
    explained = np.array([np.nan, np.nan], dtype=float)

    if n_samples >= 2 and n_pca_genes >= 1:
        X = log_normed[pca_genes].to_numpy(dtype=float)
        # Centre each gene
        X = X - X.mean(axis=0)
        # SVD instead of sklearn
        U, S, _ = np.linalg.svd(
            X,
            full_matrices=False,
        )
        scores = U * S
        variance = S ** 2
        total_var = float(variance.sum())
        if np.isfinite(total_var) and total_var > 0.0:
            explained_all = variance / total_var
            if explained_all.size >= 1:
                explained[0] = float(explained_all[0])
            if explained_all.size >= 2:
                explained[1] = float(explained_all[1])
        if scores.shape[1] >= 1:
            pc1 = scores[:, 0]
        if scores.shape[1] >= 2:
            pc2 = scores[:, 1]

    pca_df = pd.DataFrame(
        {
            "PC1": pc1,
            "PC2": pc2,
        },
        index=sample_names,
    )
    pca_metadata_cols = {
        "donor",
        "treatment",
        "cell_line",
        "n_cells",
        "library_size",
    }
    if contrast_variable is not None:
        pca_metadata_cols.add(contrast_variable)
    for col in sorted(
        pca_metadata_cols
    ):
        if col in sample_info.columns:
            pca_df[col] = sample_info[col]
    return pca_df, explained, pca_genes, log_normed


def save_pca_data(pca_df, cell_dir):
    """Save PCA coordinates."""
    pca_df.to_csv(
        cell_dir / "pca.csv"
    )


def plot_pca(
    pca_df,
    explained,
    cell_type,
    cell_dir,
    group_by,
    filename,
    legend_kwargs=None,
):
    """
    Save a 2D pseudobulk PCA scatter plot colored by `group_by` (contrast
    variable or donor) with sample IDs annotated on each point.

    Why:
        Visualizing PC1 vs PC2 alongside donor and condition labels quickly
        reveals donor clustering, batch effects, sample swaps, or single
        outlier pseudobulk profiles before trusting DE p-values. When fewer
        than 2 finite PCs exist, a clear placeholder figure is written so the
        inspection bundle never fails.
    """
    fig, ax = plt.subplots(figsize=(8, 6))
    if not (np.isfinite(pca_df["PC1"]).any() and np.isfinite(pca_df["PC2"]).any()):
        ax.text(
            0.5,
            0.5,
            "Insufficient variance or dimensions for 2D PCA",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        ax.set_axis_off()
        ax.set_title(f"{cell_type}\nPseudobulk PCA by {group_by}")
        fig.tight_layout()
        fig.savefig(cell_dir / filename, dpi=200, bbox_inches="tight")
        plt.close(fig)
        return

    group_series = pca_df[group_by].fillna("NA").astype(str)
    group_values = sorted(group_series.unique())
    cmap = plt.get_cmap("tab20") if group_by == "donor" else None
    for idx_i, group in enumerate(group_values):
        idx = group_series == group
        scatter_kwargs = {
            "label": group,
            "s": 70,
        }
        if cmap is not None:
            scatter_kwargs["color"] = cmap(idx_i % 20)
        ax.scatter(
            pca_df.loc[idx, "PC1"],
            pca_df.loc[idx, "PC2"],
            **scatter_kwargs,
        )
    annotate_samples(ax, pca_df)
    pc1_pct = f"{explained[0] * 100:.1f}%" if len(explained) > 0 and np.isfinite(explained[0]) else "NA"
    pc2_pct = f"{explained[1] * 100:.1f}%" if len(explained) > 1 and np.isfinite(explained[1]) else "NA"
    ax.set_xlabel(f"PC1 ({pc1_pct})")
    ax.set_ylabel(f"PC2 ({pc2_pct})")
    ax.set_title(
        f"{cell_type}\n"
        f"Pseudobulk PCA by {group_by}"
    )
    if legend_kwargs is None:
        legend_kwargs = {}
    ax.legend(
        title=group_by.capitalize(),
        **legend_kwargs,
    )
    fig.tight_layout()
    fig.savefig(
        cell_dir / filename,
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)


def annotate_samples(ax, pca_df):
    """Annotate PCA points with sample names."""
    for sample, row in pca_df.iterrows():
        ax.annotate(
            sample,
            (
                row["PC1"],
                row["PC2"],
            ),
            fontsize=7,
            xytext=(3, 3),
            textcoords="offset points",
        )


# ------------------------------------------------------------------
# Sample correlation
# ------------------------------------------------------------------

def plot_sample_correlation(
    log_normed,
    pca_genes,
    cell_type,
    cell_dir,
):
    """
    Compute, save (`sample_correlation.csv`), and plot (`sample_correlation.png`)
    the pairwise sample Pearson correlation matrix across the top HVGs used
    for PCA.

    Why:
        Severely degraded or misannotated pseudobulk samples stand out as
        low-correlation stripes across the heatmap even when PCA axes are
        dominated by another factor.
    """
    corr = (
        log_normed[pca_genes]
        .T
        .corr()
    )
    corr.to_csv(
        cell_dir / "sample_correlation.csv"
    )
    fig, ax = plt.subplots(figsize=(9, 8))
    sns.heatmap(
        corr,
        cmap="vlag",
        center=0,
        vmin=-1,
        vmax=1,
        square=True,
        ax=ax,
    )
    ax.set_title(
        f"{cell_type}\n"
        "Pseudobulk sample correlation"
    )
    fig.tight_layout()
    fig.savefig(
        cell_dir / "sample_correlation.png",
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)
    return corr


# ------------------------------------------------------------------
# Library sizes / size factors
# ------------------------------------------------------------------

def plot_size_factors(
    sample_info,
    cell_type,
    cell_dir,
    method
):
    """
    Save a two-panel diagnostic bar chart comparing raw pseudobulk library
    sizes (top) against model size/normalization factors (bottom, dashed line
    at 1.0).

    Why:
        For DESeq2, size factors should track total library size closely; for
        edgeR TMM, normalization factors centered around 1.0 capture RNA
        composition bias. Extreme divergence signals composition shifts or
        low-complexity outlier libraries.
    """
    plot_df = (
        sample_info
        .reset_index()
        .rename(columns={"index": "sample"})
    )
    fig, axes = plt.subplots(
        2,
        1,
        figsize=(10, 8),
        sharex=True,
    )
    axes[0].bar(
        plot_df["sample"],
        plot_df["library_size"],
    )
    axes[0].set_ylabel("Raw library size")
    axes[0].set_title(
        f"{cell_type}\n"
        "Pseudobulk library sizes"
    )
    axes[1].bar(
        plot_df["sample"],
        plot_df["size_factor"],
    )
    axes[1].axhline(
        1,
        color="black",
        linestyle="--",
        linewidth=1,
    )
    if method == "edger":
        axes[1].set_ylabel("edgeR normalisation factor")
    else:
        axes[1].set_ylabel("DESeq2 size factor")
    axes[1].tick_params(
        axis="x",
        rotation=90,
    )
    fig.tight_layout()
    fig.savefig(
        cell_dir / "size_factors.png",
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)


def _safe_log10_corr(x, y):
    """
    Compute Pearson correlation between `log10(x)` and `log10(y)` on positive
    finite pairs, returning `np.nan` when <3 valid pairs exist or either vector
    is constant (preventing divide-by-zero RuntimeWarnings).
    """
    valid = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if valid.sum() < 3:
        return np.nan
    lx = np.log10(x[valid])
    ly = np.log10(y[valid])
    if np.std(lx) <= 0.0 or np.std(ly) <= 0.0:
        return np.nan
    return float(np.corrcoef(lx, ly)[0, 1])


def _contrast_group_balance(values, groups, test_level, reference_level):
    """
    Quantify imbalance of a sample-level depth/cell-count metric between
    TEST and REFERENCE groups using median fold ratio and Mann-Whitney U test.
    """
    vals = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    grp = groups.astype(str).to_numpy()
    v_test = vals[(grp == str(test_level)) & np.isfinite(vals) & (vals > 0)]
    v_ref = vals[(grp == str(reference_level)) & np.isfinite(vals) & (vals > 0)]
    if v_test.size == 0 or v_ref.size == 0:
        return np.nan, np.nan
    med_test = float(np.median(v_test))
    med_ref = float(np.median(v_ref))
    ratio = med_test / med_ref if med_ref > 0 else np.nan
    if v_test.size >= 2 and v_ref.size >= 2:
        try:
            pval = float(stats.mannwhitneyu(v_test, v_ref, alternative="two-sided").pvalue)
        except ValueError:
            pval = np.nan
    else:
        pval = np.nan
    return ratio, pval


def calculate_library_metrics(
    sample_info,
    contrast_variable=None,
    contrast_test=None,
    contrast_reference=None,
):
    """
    Calculate descriptive library-size, size-factor, nuclei-count, and
    contrast-group depth-confounding diagnostics safely without divide-by-zero
    or all-NaN warnings.
    """
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if contrast_test is None:
        contrast_test = CONTRAST_TEST
    if contrast_reference is None:
        contrast_reference = CONTRAST_REFERENCE

    # Size factors
    size_factors = np.asarray(sample_info["size_factor"], dtype=float)
    valid_sf = size_factors[np.isfinite(size_factors) & (size_factors > 0)]
    sf_ratio = float(valid_sf.max() / valid_sf.min()) if valid_sf.size > 0 else np.nan

    # Library sizes
    library_sizes = np.asarray(sample_info["library_size"], dtype=float)
    valid_lib = library_sizes[np.isfinite(library_sizes) & (library_sizes > 0)]
    library_ratio = float(valid_lib.max() / valid_lib.min()) if valid_lib.size > 0 else np.nan

    # Correlations (guarded against constant vectors)
    size_factor_library_corr = _safe_log10_corr(library_sizes, size_factors)
    n_cells = (
        np.asarray(sample_info["n_cells"], dtype=float)
        if "n_cells" in sample_info.columns
        else np.full(len(sample_info), np.nan, dtype=float)
    )
    cell_count_library_corr = _safe_log10_corr(n_cells, library_sizes)

    # Contrast-group confounding diagnostics for n_cells and library_size
    n_cells_ratio = np.nan
    n_cells_pval = np.nan
    lib_group_ratio = np.nan
    lib_group_pval = np.nan
    if (
        contrast_variable is not None
        and contrast_test is not None
        and contrast_reference is not None
        and contrast_variable in sample_info.columns
    ):
        groups = sample_info[contrast_variable]
        if "n_cells" in sample_info.columns:
            n_cells_ratio, n_cells_pval = _contrast_group_balance(
                sample_info["n_cells"], groups, contrast_test, contrast_reference
            )
        lib_group_ratio, lib_group_pval = _contrast_group_balance(
            sample_info["library_size"], groups, contrast_test, contrast_reference
        )

    def _is_confounded(ratio, pval):
        """Flag depth/cell-count confounding when >=2-fold median imbalance is significant (p < 0.05)."""
        if not (np.isfinite(ratio) and ratio > 0 and np.isfinite(pval)):
            return False
        fold = max(ratio, 1.0 / ratio)
        return (fold >= 2.0) and (pval < 0.05)

    depth_confounded = bool(
        _is_confounded(n_cells_ratio, n_cells_pval)
        or _is_confounded(lib_group_ratio, lib_group_pval)
    )

    return {
        "library_size_ratio": library_ratio,
        "size_factor_ratio": sf_ratio,
        "size_factor_library_corr": size_factor_library_corr,
        "cell_count_library_corr": cell_count_library_corr,
        "n_cells_group_median_ratio": n_cells_ratio,
        "n_cells_contrast_pval": n_cells_pval,
        "library_size_group_median_ratio": lib_group_ratio,
        "library_size_contrast_pval": lib_group_pval,
        "contrast_depth_confounded": depth_confounded,
    }


def _safe_r_extract(r_obj, key):
    """
    Safely extract a named slot from an rpy2 R list/object as a 1D float array,
    returning `None` if `r_obj` is absent or the slot cannot be coerced.
    """
    if r_obj is None:
        return None
    try:
        val = r_obj.rx2(key)
        if val is None:
            return None
        arr = np.asarray(val, dtype=float).ravel()
        return arr if arr.size > 0 else None
    except Exception:
        return None


def calculate_edger_model_diagnostics(
    dge,
    fit=None,
):
    """
    Collect edgeR model diagnostics (including quasi-likelihood fit diagnostics
    from glmQLFit when `fit` is provided). Guards against MAD == 0 and empty
    AveLogCPM arrays.
    """
    raw_dispersion = np.asarray(
        dge.rx2("tagwise.dispersion"),
        dtype=float,
    ).ravel()
    total_fitted_genes = int(raw_dispersion.size)
    dispersion = raw_dispersion[
        np.isfinite(raw_dispersion) & (raw_dispersion > 0)
    ]
    if dispersion.size == 0:
        raise ValueError(
            "No valid tagwise dispersions found in edgeR DGEList."
        )

    ave_log_cpm = np.asarray(
        dge.rx2("AveLogCPM"),
        dtype=float,
    ).ravel()
    ave_log_cpm = ave_log_cpm[np.isfinite(ave_log_cpm)]

    bcv = np.sqrt(dispersion)
    median_dispersion = float(np.median(dispersion))
    mad_dispersion = float(np.median(np.abs(dispersion - median_dispersion)))
    if mad_dispersion > 0.0:
        dispersion_outlier_threshold = median_dispersion + 5.0 * mad_dispersion
        n_dispersion_outliers = int(np.sum(dispersion > dispersion_outlier_threshold))
    else:
        q75, q25 = np.percentile(dispersion, [75, 25])
        iqr = float(q75 - q25)
        if iqr > 0.0:
            n_dispersion_outliers = int(np.sum(dispersion > (q75 + 3.0 * iqr)))
        else:
            n_dispersion_outliers = 0

    # Quasi-likelihood fit diagnostics from glmQLFit(..., robust=TRUE)
    ql_df_prior = _safe_r_extract(fit, "df.prior")
    ql_disp = _safe_r_extract(fit, "s2.post")
    if ql_disp is None:
        ql_disp = _safe_r_extract(fit, "var.post")

    if ql_df_prior is not None:
        valid_df = ql_df_prior[np.isfinite(ql_df_prior) & (ql_df_prior > 0)]
        if valid_df.size > 0:
            median_ql_df_prior = float(np.median(valid_df))
            min_ql_df_prior = float(np.min(valid_df))
            n_ql_outlier_genes = int(np.sum(valid_df < 0.5 * median_ql_df_prior))
        else:
            median_ql_df_prior = np.nan
            min_ql_df_prior = np.nan
            n_ql_outlier_genes = np.nan
    else:
        median_ql_df_prior = np.nan
        min_ql_df_prior = np.nan
        n_ql_outlier_genes = np.nan

    if ql_disp is not None:
        valid_ql_disp = ql_disp[np.isfinite(ql_disp) & (ql_disp > 0)]
        median_ql_dispersion = (
            float(np.median(valid_ql_disp)) if valid_ql_disp.size > 0 else np.nan
        )
    else:
        median_ql_dispersion = np.nan

    diagnostics = {
        "n_genes": total_fitted_genes,
        "n_dispersion_outliers": n_dispersion_outliers,
        "n_cooks_outlier_genes": np.nan,
        "n_lfc_not_converged": np.nan,
        "n_MAP_not_converged": np.nan,
        "n_genewise_not_converged": np.nan,
        "median_dispersion": median_dispersion,
        "mean_dispersion": float(np.mean(dispersion)),
        "max_dispersion": float(np.max(dispersion)),
        "median_bcv": float(np.median(bcv)),
        "mean_bcv": float(np.mean(bcv)),
        "max_bcv": float(np.max(bcv)),
        "median_AveLogCPM": (
            float(np.median(ave_log_cpm)) if ave_log_cpm.size > 0 else np.nan
        ),
        "pct_AveLogCPM_lt0": (
            float(100.0 * np.mean(ave_log_cpm < 0)) if ave_log_cpm.size > 0 else np.nan
        ),
        "median_ql_df_prior": median_ql_df_prior,
        "min_ql_df_prior": min_ql_df_prior,
        "median_ql_dispersion": median_ql_dispersion,
        "n_ql_outlier_genes": n_ql_outlier_genes,
    }
    return diagnostics


# ------------------------------------------------------------------
# Dispersion
# ------------------------------------------------------------------
def plot_dispersion(
    dds,
    cell_type,
    cell_dir,
):
    """Plot gene-wise, fitted trend, and final dispersion estimates (guarded for private fields)."""
    var = dds.var
    if "_normed_means" in var.columns:
        x = np.asarray(var["_normed_means"], dtype=float)
    elif "normed_counts" in dds.layers:
        x = np.asarray(dds.layers["normed_counts"], dtype=float).mean(axis=0)
    else:
        x = np.full(dds.n_vars, np.nan, dtype=float)

    y_genewise = (
        np.asarray(var["genewise_dispersions"], dtype=float)
        if "genewise_dispersions" in var.columns
        else np.full(dds.n_vars, np.nan, dtype=float)
    )
    y_fitted = (
        np.asarray(var["fitted_dispersions"], dtype=float)
        if "fitted_dispersions" in var.columns
        else np.full(dds.n_vars, np.nan, dtype=float)
    )
    y_final = (
        np.asarray(var["dispersions"], dtype=float)
        if "dispersions" in var.columns
        else np.full(dds.n_vars, np.nan, dtype=float)
    )
    valid_gene = (
        (x > 0)
        & np.isfinite(x)
        & np.isfinite(y_genewise)
        & (y_genewise > 0)
    )
    valid_fitted = (
        (x > 0)
        & np.isfinite(x)
        & np.isfinite(y_fitted)
        & (y_fitted > 0)
    )
    valid_final = (
        (x > 0)
        & np.isfinite(x)
        & np.isfinite(y_final)
        & (y_final > 0)
    )
    fig, ax = plt.subplots(figsize=(7, 6))
    if not (valid_gene.any() or valid_final.any() or valid_fitted.any()):
        ax.text(
            0.5,
            0.5,
            "No valid dispersion estimates available",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        ax.set_axis_off()
        ax.set_title(f"{cell_type}\nDispersion estimates")
        fig.tight_layout()
        fig.savefig(cell_dir / "dispersion.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        return
    if valid_gene.any():
        ax.scatter(
            x[valid_gene],
            y_genewise[valid_gene],
            s=5,
            alpha=0.25,
            color="#4d4d4d",
            label="Gene-wise",
            zorder=1,
        )
    if valid_final.any():
        ax.scatter(
            x[valid_final],
            y_final[valid_final],
            s=5,
            alpha=0.35,
            color="#1f77b4",
            label="Final",
            zorder=2,
        )
    if valid_fitted.any():
        x_fit = x[valid_fitted]
        y_fit = y_fitted[valid_fitted]
        order = np.argsort(x_fit)
        ax.plot(
            x_fit[order],
            y_fit[order],
            color="#d62728",
            linewidth=2.0,
            label="Fitted trend",
            zorder=3,
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Mean normalized count")
    ax.set_ylabel("Dispersion")
    ax.set_title(
        f"{cell_type}\n"
        "Dispersion estimates"
    )
    ax.legend(markerscale=2, frameon=True)
    fig.tight_layout()
    fig.savefig(
        cell_dir / "dispersion.png",
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)


def save_deseq2_dispersion_data(dds, cell_dir):
    """
    Export per-gene PyDESeq2 dispersion estimates to `dispersion.csv` so
    `DGE_comprehensive.py` can render interactive dispersion plots without
    embedding static PNGs.
    """
    var = dds.var
    genes = (
        [str(g) for g in dds.var_names]
        if hasattr(dds, "var_names")
        else [str(g) for g in var.index]
    )
    n_genes = len(genes)

    if "_normed_means" in var.columns:
        mean_count = np.asarray(var["_normed_means"], dtype=float)
    elif "normed_counts" in dds.layers:
        mean_count = np.asarray(dds.layers["normed_counts"], dtype=float).mean(axis=0)
    else:
        mean_count = np.full(n_genes, np.nan, dtype=float)

    genewise = (
        np.asarray(var["genewise_dispersions"], dtype=float)
        if "genewise_dispersions" in var.columns
        else np.full(n_genes, np.nan, dtype=float)
    )
    fitted = (
        np.asarray(var["fitted_dispersions"], dtype=float)
        if "fitted_dispersions" in var.columns
        else np.full(n_genes, np.nan, dtype=float)
    )
    final = (
        np.asarray(var["dispersions"], dtype=float)
        if "dispersions" in var.columns
        else np.full(n_genes, np.nan, dtype=float)
    )
    if "_outlier_genes" in var.columns:
        raw_out = pd.Series(np.asarray(var["_outlier_genes"]), dtype=object)
        is_outlier = raw_out.where(raw_out.notna(), False).astype(bool).to_numpy()
    else:
        is_outlier = np.zeros(n_genes, dtype=bool)

    data = {
        "gene": genes,
        "mean_count": mean_count,
        "genewise_dispersion": genewise,
        "fitted_dispersion": fitted,
        "final_dispersion": final,
        "is_outlier": is_outlier,
    }
    if "_MAP_converged" in var.columns:
        raw_conv = pd.Series(np.asarray(var["_MAP_converged"]), dtype=object)
        data["map_converged"] = [
            bool(v) if pd.notna(v) else np.nan for v in raw_conv
        ]

    pd.DataFrame(data).to_csv(cell_dir / "dispersion.csv", index=False)


def plot_edger_dispersion(
    dge,
    cell_type,
    cell_dir,
):
    """
    Plot edgeR tagwise BCV points, trended BCV curve, and common BCV
    reference line against average logCPM.
    """
    ave_log_cpm = _safe_r_extract(dge, "AveLogCPM")
    tagwise_dispersion = _safe_r_extract(dge, "tagwise.dispersion")
    trended_dispersion = _safe_r_extract(dge, "trended.dispersion")
    common_dispersion = _safe_r_extract(dge, "common.dispersion")

    if (
        ave_log_cpm is not None
        and tagwise_dispersion is not None
        and ave_log_cpm.size == tagwise_dispersion.size
    ):
        valid_tagwise = (
            np.isfinite(ave_log_cpm)
            & np.isfinite(tagwise_dispersion)
            & (tagwise_dispersion > 0)
        )
    else:
        valid_tagwise = np.array([], dtype=bool)

    if (
        ave_log_cpm is not None
        and trended_dispersion is not None
        and ave_log_cpm.size == trended_dispersion.size
    ):
        valid_trend = (
            np.isfinite(ave_log_cpm)
            & np.isfinite(trended_dispersion)
            & (trended_dispersion > 0)
        )
    else:
        valid_trend = np.array([], dtype=bool)

    common_bcv = None
    if common_dispersion is not None:
        valid_common = common_dispersion[
            np.isfinite(common_dispersion) & (common_dispersion > 0)
        ]
        if valid_common.size > 0:
            common_bcv = float(np.sqrt(valid_common[0]))

    fig, ax = plt.subplots(figsize=(7, 6))
    if not (valid_tagwise.any() or valid_trend.any() or common_bcv is not None):
        ax.text(
            0.5,
            0.5,
            "No valid edgeR BCV estimates available",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        ax.set_axis_off()
        ax.set_title(f"{cell_type}\nedgeR BCV estimates")
        fig.tight_layout()
        fig.savefig(cell_dir / "dispersion.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        return

    if valid_tagwise.any():
        ax.scatter(
            ave_log_cpm[valid_tagwise],
            np.sqrt(tagwise_dispersion[valid_tagwise]),
            s=5,
            alpha=0.3,
            color="#1f77b4",
            label="Tagwise BCV",
            zorder=2,
        )

    if valid_trend.any():
        x_trend = ave_log_cpm[valid_trend]
        y_trend = np.sqrt(trended_dispersion[valid_trend])
        order = np.argsort(x_trend)
        ax.plot(
            x_trend[order],
            y_trend[order],
            color="#d62728",
            linewidth=2.0,
            label="Trended BCV",
            zorder=4,
        )

    if common_bcv is not None:
        ax.axhline(
            common_bcv,
            color="#333333",
            linestyle="--",
            linewidth=1.5,
            label=f"Common BCV ({common_bcv:.3f})",
            zorder=3,
        )

    ax.set_yscale("log")
    ax.set_xlabel("Average logCPM")
    ax.set_ylabel("Biological coefficient of variation")
    ax.set_title(
        f"{cell_type}\n"
        "edgeR BCV estimates"
    )
    ax.legend(markerscale=2, frameon=True)
    fig.tight_layout()
    fig.savefig(
        cell_dir / "dispersion.png",
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)


def save_edger_dispersion_data(dge, gene_names, cell_dir, fit=None):
    """
    Export per-gene edgeR dispersion and optional quasi-likelihood diagnostics
    to `dispersion.csv` so `DGE_comprehensive.py` can render interactive BCV
    plots without embedding static PNGs.
    """
    ave_log_cpm = _safe_r_extract(dge, "AveLogCPM")
    tagwise_dispersion = _safe_r_extract(dge, "tagwise.dispersion")
    trended_dispersion = _safe_r_extract(dge, "trended.dispersion")
    common_dispersion = _safe_r_extract(dge, "common.dispersion")

    if tagwise_dispersion is not None and tagwise_dispersion.size > 0:
        n_genes = int(tagwise_dispersion.size)
    elif ave_log_cpm is not None and ave_log_cpm.size > 0:
        n_genes = int(ave_log_cpm.size)
    elif gene_names is not None and len(gene_names) > 0:
        n_genes = len(gene_names)
    else:
        return

    if gene_names is not None and len(gene_names) == n_genes:
        genes = [str(g) for g in gene_names]
    else:
        genes = [f"gene_{i}" for i in range(n_genes)]

    def _align(arr, allow_broadcast=False):
        if arr is None:
            return np.full(n_genes, np.nan, dtype=float)
        if arr.size == n_genes:
            return arr
        if allow_broadcast and arr.size == 1:
            return np.full(n_genes, float(arr[0]), dtype=float)
        return np.full(n_genes, np.nan, dtype=float)

    ave_arr = _align(ave_log_cpm)
    tag_arr = _align(tagwise_dispersion)
    trend_arr = _align(trended_dispersion)

    common_disp_val = np.nan
    if common_dispersion is not None:
        valid_common = common_dispersion[
            np.isfinite(common_dispersion) & (common_dispersion > 0)
        ]
        if valid_common.size > 0:
            common_disp_val = float(valid_common[0])

    # Match the MAD / IQR outlier rule used in calculate_edger_model_diagnostics()
    is_outlier = np.zeros(n_genes, dtype=bool)
    valid_tag_mask = np.isfinite(tag_arr) & (tag_arr > 0)
    if valid_tag_mask.any():
        valid_tag = tag_arr[valid_tag_mask]
        med_disp = float(np.median(valid_tag))
        mad_disp = float(np.median(np.abs(valid_tag - med_disp)))
        if mad_disp > 0.0:
            is_outlier = valid_tag_mask & (tag_arr > (med_disp + 5.0 * mad_disp))
        else:
            q75, q25 = np.percentile(valid_tag, [75, 25])
            iqr = float(q75 - q25)
            if iqr > 0.0:
                is_outlier = valid_tag_mask & (tag_arr > (q75 + 3.0 * iqr))

    data = {
        "gene": genes,
        "ave_log_cpm": ave_arr,
        "tagwise_dispersion": tag_arr,
        "trended_dispersion": trend_arr,
        "common_dispersion": np.full(n_genes, common_disp_val, dtype=float),
        "is_outlier": is_outlier,
    }

    ql_disp = _safe_r_extract(fit, "s2.post")
    if ql_disp is None:
        ql_disp = _safe_r_extract(fit, "var.post")
    if ql_disp is not None:
        data["ql_dispersion"] = _align(ql_disp)

    ql_df_prior = _safe_r_extract(fit, "df.prior")
    if ql_df_prior is not None:
        aligned_df = _align(ql_df_prior, allow_broadcast=True)
        data["ql_df_prior"] = aligned_df
        valid_df = aligned_df[np.isfinite(aligned_df) & (aligned_df > 0)]
        if valid_df.size > 0:
            med_df = float(np.median(valid_df))
            data["ql_outlier"] = (
                np.isfinite(aligned_df)
                & (aligned_df > 0)
                & (aligned_df < 0.5 * med_df)
            )
        else:
            data["ql_outlier"] = np.zeros(n_genes, dtype=bool)

    pd.DataFrame(data).to_csv(cell_dir / "dispersion.csv", index=False)


# ------------------------------------------------------------------
# Cook's distance
# ------------------------------------------------------------------
def _safe_idxmax(series):
    """
    Return the index label of the maximum finite numeric value, or `np.nan`
    when all entries are missing (avoiding pandas >= 2.1 ValueError on empty argmax).
    """
    valid = pd.to_numeric(series, errors="coerce").dropna()
    if valid.empty:
        return np.nan
    return valid.idxmax()


def _safe_max(series, as_int=False):
    """Return the maximum finite numeric value, or `np.nan` if all entries are NA."""
    valid = pd.to_numeric(series, errors="coerce").dropna()
    if valid.empty:
        return np.nan
    val = valid.max()
    return int(val) if as_int else float(val)


def plot_cooks(
    cooks,
    sample_names,
    cell_type,
    cell_dir,
):
    """
    Plot per-sample log-scale boxplots of PyDESeq2 Cook's distances to expose
    samples exerting disproportionate leverage on gene-level GLM fits.

    Why:
        Filters strictly positive finite values before log-scaling and writes a
        clean placeholder figure when Cook's distances are undefined (e.g.,
        low-df designs). Introspects `ax.boxplot`'s signature so both
        matplotlib < 3.9 (`labels=`) and >= 3.9 (`tick_labels=`) work cleanly.
    """
    cooks_plot = []
    for sample in sample_names:
        vals = (
            pd.to_numeric(cooks.loc[sample], errors="coerce")
            .replace([np.inf, -np.inf], np.nan)
            .dropna()
            .to_numpy(dtype=float)
        )
        cooks_plot.append(vals[vals > 0])

    fig, ax = plt.subplots(figsize=(10, 6))
    if not any(arr.size > 0 for arr in cooks_plot):
        ax.text(
            0.5,
            0.5,
            "No positive finite Cook's distances available for this design",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        ax.set_axis_off()
        ax.set_title(f"{cell_type}\nCook's distance by sample")
        fig.tight_layout()
        fig.savefig(cell_dir / "cooks_by_sample.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
        return

    boxplot_sig = inspect.signature(ax.boxplot).parameters
    label_kwarg = (
        {"tick_labels": sample_names}
        if "tick_labels" in boxplot_sig
        else {"labels": sample_names}
    )
    ax.boxplot(
        cooks_plot,
        showfliers=False,
        **label_kwarg,
    )
    ax.set_yscale("log")
    ax.set_ylabel("Cook's distance")
    ax.set_title(
        f"{cell_type}\n"
        "Cook's distance by sample"
    )
    ax.tick_params(
        axis="x",
        rotation=90,
    )
    fig.tight_layout()
    fig.savefig(
        cell_dir / "cooks_by_sample.png",
        dpi=200,
        bbox_inches="tight",
    )
    plt.close(fig)


def save_cooks_summary(cooks, sample_names, cell_dir):
    """
    Export per-sample Cook's distance boxplot statistics (quantiles, Tukey
    1.5xIQR whiskers, counts > 1 / > 5, and top influential genes) to
    `cooks_by_sample.csv` for interactive plotting in `DGE_comprehensive.py`.
    """
    rows = []
    for sample in sample_names:
        series = (
            pd.to_numeric(cooks.loc[sample], errors="coerce")
            .replace([np.inf, -np.inf], np.nan)
            .dropna()
        )
        pos = series[series > 0]
        if pos.empty:
            rows.append(
                {
                    "sample": str(sample),
                    "n_valid": 0,
                    "min": np.nan,
                    "whisker_low": np.nan,
                    "q05": np.nan,
                    "q25": np.nan,
                    "median": np.nan,
                    "q75": np.nan,
                    "q95": np.nan,
                    "q99": np.nan,
                    "whisker_high": np.nan,
                    "max": np.nan,
                    "max_gene": "",
                    "n_gt_1": 0,
                    "n_gt_5": 0,
                    "n_fliers": 0,
                    "top_genes": "",
                }
            )
            continue

        vals = pos.to_numpy(dtype=float)
        q05, q25, median, q75, q95, q99 = np.percentile(
            vals, [5, 25, 50, 75, 95, 99]
        )
        iqr = float(q75 - q25)
        low_candidates = vals[vals >= (q25 - 1.5 * iqr)]
        high_candidates = vals[vals <= (q75 + 1.5 * iqr)]
        whisker_low = float(low_candidates.min()) if low_candidates.size > 0 else float(q25)
        whisker_high = float(high_candidates.max()) if high_candidates.size > 0 else float(q75)
        n_gt_1 = int(np.sum(vals > 1.0))
        n_gt_5 = int(np.sum(vals > 5.0))
        n_fliers = int(np.sum(vals > whisker_high))
        top3 = pos.nlargest(3)
        max_gene = str(top3.index[0])
        top_genes = ", ".join(f"{g} ({float(v):.3g})" for g, v in top3.items())

        rows.append(
            {
                "sample": str(sample),
                "n_valid": int(vals.size),
                "min": float(vals.min()),
                "whisker_low": whisker_low,
                "q05": float(q05),
                "q25": float(q25),
                "median": float(median),
                "q75": float(q75),
                "q95": float(q95),
                "q99": float(q99),
                "whisker_high": whisker_high,
                "max": float(vals.max()),
                "max_gene": max_gene,
                "n_gt_1": n_gt_1,
                "n_gt_5": n_gt_5,
                "n_fliers": n_fliers,
                "top_genes": top_genes,
            }
        )

    out_df = pd.DataFrame(rows)
    if not out_df.empty:
        out_df = out_df.sort_values("q99", ascending=False, na_position="last")
    out_df.to_csv(cell_dir / "cooks_by_sample.csv", index=False)


def calculate_cooks_metrics(sample_info):
    """Calculate descriptive sample-level Cook's metrics safely even when all NaN."""
    return {
        "worst_cooks_sample": _safe_idxmax(sample_info["n_cooks_gt_1"]),
        "worst_sample_n_cooks_gt1": _safe_max(sample_info["n_cooks_gt_1"], as_int=True),
        "worst_cooks_q99_sample": _safe_idxmax(sample_info["cooks_q99"]),
        "max_cooks_q99": _safe_max(sample_info["cooks_q99"]),
        "max_cooks_sample": _safe_idxmax(sample_info["max_cooks"]),
        "max_cooks_value": _safe_max(sample_info["max_cooks"]),
    }

def calculate_edger_cooks_metrics(
    sample_info,
):
    """
    edgeR does not calculate DESeq2-style
    Cook's distances.
    Return schema-compatible placeholders.
    """
    return {
        "worst_cooks_sample": np.nan,
        "worst_sample_n_cooks_gt1": np.nan,
        "worst_cooks_q99_sample": np.nan,
        "max_cooks_q99": np.nan,
        "max_cooks_sample": np.nan,
        "max_cooks_value": np.nan,
    }


# ------------------------------------------------------------------
# Gene-level model diagnostics
# ------------------------------------------------------------------
def count_true(dds, column):
    """Count True values, treating missing values as False (without pandas downcasting warnings)."""
    if column not in dds.var.columns:
        return np.nan
    raw = pd.Series(np.asarray(dds.var[column]))
    valid = raw.notna()
    if not valid.any():
        return 0
    return int(raw[valid].astype(bool).sum())


def count_false(dds, column):
    """
    Count explicit `False` entries in a boolean diagnostic column of `dds.var`,
    ignoring `NaN` values (which denote untested/skipped genes rather than
    convergence failures).
    """
    if column not in dds.var.columns:
        return np.nan
    values = pd.Series(np.asarray(dds.var[column]))
    values = values[values.notna()]
    if len(values) == 0:
        return np.nan
    return int((~values.astype(bool)).sum())


def calculate_model_diagnostics(dds):
    """
    Collect PyDESeq2 gene-level fit diagnostics (dispersion outliers, Cook's
    filtered genes, and LFC / MAP / gene-wise optimizer non-convergence counts)
    from `dds.var`.

    Why:
        High non-convergence or outlier rates indicate an over-parameterized
        design, collinear covariates, or extreme count outliers that warrant
        manual review before biological interpretation.
    """
    n_genes = dds.n_vars
    diagnostics = {
        "n_genes": n_genes,
        "n_dispersion_outliers": count_true(dds, "_outlier_genes"),
        "n_cooks_outlier_genes": count_true(dds, "_pvalue_cooks_outlier"),
        "n_lfc_not_converged": count_false(dds, "_LFC_converged"),
        "n_MAP_not_converged": count_false(dds, "_MAP_converged"),
        "n_genewise_not_converged": count_false(dds, "_genewise_converged"),
    }
    return diagnostics


# ------------------------------------------------------------------
# Diagnostic percentages and automated PyDESeq2 QC triage
# ------------------------------------------------------------------
def percentage(value, denominator):
    """Compute `100 * value / denominator`, returning `np.nan` on NA or zero denominator."""
    if pd.isna(value) or denominator == 0:
        return np.nan
    return 100 * value / denominator


def add_model_percentages(diagnostics):
    """Augment gene-level diagnostic counts with percentages of `n_genes`."""
    n_genes = diagnostics["n_genes"]
    diagnostics["pct_dispersion_outliers"] = percentage(
        diagnostics["n_dispersion_outliers"], n_genes
    )
    diagnostics["pct_cooks_outliers"] = percentage(
        diagnostics["n_cooks_outlier_genes"], n_genes
    )
    diagnostics["pct_lfc_not_converged"] = percentage(
        diagnostics["n_lfc_not_converged"], n_genes
    )
    diagnostics["pct_map_not_converged"] = percentage(
        diagnostics["n_MAP_not_converged"], n_genes
    )
    diagnostics["pct_genewise_not_converged"] = percentage(
        diagnostics["n_genewise_not_converged"], n_genes
    )
    return diagnostics


def assess_qc(diagnostics):
    """
    Assign an automated PyDESeq2 review status (`OK`, `CHECK`, or `REVIEW`)
    strictly from model-fitting health metrics (dispersion outliers >5%,
    Cook's outliers >1%, LFC/MAP non-convergence >1%, gene-wise non-convergence >5%).

    Why:
        Descriptive sample depth ratios vary naturally across scRNA-seq cell
        types and therefore are reported separately rather than triggering
        automatic model-failure flags.
    """
    flags = []
    if (
        np.isfinite(diagnostics["pct_dispersion_outliers"])
        and diagnostics["pct_dispersion_outliers"] > 5
    ):
        flags.append("DISPERSION_OUTLIERS")
    if (
        np.isfinite(diagnostics["pct_cooks_outliers"])
        and diagnostics["pct_cooks_outliers"] > 1
    ):
        flags.append("COOKS_OUTLIERS")
    if (
        np.isfinite(diagnostics["pct_lfc_not_converged"])
        and diagnostics["pct_lfc_not_converged"] > 1
    ):
        flags.append("LFC_CONVERGENCE")
    if (
        np.isfinite(diagnostics["pct_map_not_converged"])
        and diagnostics["pct_map_not_converged"] > 1
    ):
        flags.append("MAP_CONVERGENCE")
    if (
        np.isfinite(diagnostics["pct_genewise_not_converged"])
        and diagnostics["pct_genewise_not_converged"] > 5
    ):
        flags.append("GENEWISE_CONVERGENCE")
    if not flags:
        review_status = "OK"
    elif len(flags) == 1:
        review_status = "CHECK"
    else:
        review_status = "REVIEW"
    return review_status, flags


# ------------------------------------------------------------------
# Diagnostics report
# ------------------------------------------------------------------
def write_diagnostics_report(
    cell_dir,
    cell_type,
    n_samples,
    library_metrics,
    model_diagnostics,
    cooks_metrics,
    review_status,
    flags,
    donor_audit=None,
):
    """Write human-readable diagnostics.txt."""
    diagnostics = [
        f"Cell type: {cell_type}",
        f"Samples: {n_samples}",
        f"Genes fitted: {model_diagnostics['n_genes']}",
        "",
        "DESCRIPTIVE SAMPLE METRICS",
        (
            "Library size max/min ratio: "
            f"{library_metrics['library_size_ratio']:.2f}"
        ),
        (
            "Size factor max/min ratio: "
            f"{library_metrics['size_factor_ratio']:.2f}"
        ),
        (
            "log10(library size) vs "
            "log10(size factor) correlation: "
            f"{library_metrics['size_factor_library_corr']:.3f}"
        ),
        (
            "log10(nuclei count) vs "
            "log10(library size) correlation: "
            f"{library_metrics['cell_count_library_corr']:.3f}"
        ),
        (
            "Contrast group median n_cells ratio (TEST/REF): "
            f"{library_metrics.get('n_cells_group_median_ratio', np.nan):.2f} "
            f"(Mann-Whitney p={library_metrics.get('n_cells_contrast_pval', np.nan):.3g})"
        ),
        (
            "Contrast group median library size ratio (TEST/REF): "
            f"{library_metrics.get('library_size_group_median_ratio', np.nan):.2f} "
            f"(Mann-Whitney p={library_metrics.get('library_size_contrast_pval', np.nan):.3g})"
        ),
        (
            "Contrast depth confounding flag: "
            f"{library_metrics.get('contrast_depth_confounded', False)}"
        ),
        "",
        "MODEL DIAGNOSTICS",
        (
            "Dispersion outlier genes: "
            f"{model_diagnostics['n_dispersion_outliers']} "
            f"({model_diagnostics['pct_dispersion_outliers']:.3f}%)"
        ),
        (
            "Cook's-filtered genes: "
            f"{model_diagnostics['n_cooks_outlier_genes']} "
            f"({model_diagnostics['pct_cooks_outliers']:.3f}%)"
        ),
        (
            "LFC non-converged genes: "
            f"{model_diagnostics['n_lfc_not_converged']} "
            f"({model_diagnostics['pct_lfc_not_converged']:.3f}%)"
        ),
        (
            "MAP dispersion non-converged genes: "
            f"{model_diagnostics['n_MAP_not_converged']} "
            f"({model_diagnostics['pct_map_not_converged']:.3f}%)"
        ),
        (
            "Gene-wise dispersion non-converged genes: "
            f"{model_diagnostics['n_genewise_not_converged']} "
            f"({model_diagnostics['pct_genewise_not_converged']:.3f}%)"
        ),
        "",
        "COOK'S DISTANCE CONTEXT",
        (
            "Sample with most Cook's >1 values: "
            f"{cooks_metrics['worst_cooks_sample']}"
        ),
        (
            "Genes with Cook's >1 in that sample: "
            f"{cooks_metrics['worst_sample_n_cooks_gt1']}"
        ),
        (
            "Sample containing maximum Cook's value: "
            f"{cooks_metrics['max_cooks_sample']}"
        ),
        (
            "Maximum Cook's distance: "
            f"{cooks_metrics['max_cooks_value']:.3f}"
        ),
        "",
        "AUTOMATED TRIAGE",
        (
            "Review status: "
            f"{review_status}"
        ),
        (
            "Flags: "
            f"{', '.join(flags) if flags else 'None'}"
        ),
        *_format_donor_audit_lines(donor_audit),
        "",
        (
            "NOTE: library-size ratio, size-factor ratio, "
            "and arbitrary Cook's >1 counts are descriptive "
            "and do not trigger QC failure. DE FDR is computed per cell type; "
            "see all_celltypes_global_fdr.csv / all_pathways_global_fdr.csv "
            "for cross-cell-type and cross-collection BH-FDR. Pre-ranked GSEA "
            "uses gene-label permutation, which can be anti-conservative under "
            "inter-gene correlation."
        ),
    ]
    with open(
        cell_dir / "diagnostics.txt",
        "w",
    ) as handle:
        handle.write(
            "\n".join(diagnostics)
        )


# ------------------------------------------------------------------
# Global summary
# ------------------------------------------------------------------
def build_inspection_summary(
    cell_type,
    n_samples,
    library_metrics,
    pca_explained,
    model_diagnostics,
    cooks_metrics,
    review_status,
    flags,
):
    """Build the row returned to the global inspection summary."""
    return {
        "cell_type": cell_type,
        # Automated triage
        "qc_status": review_status,
        "qc_flags": "|".join(flags) if flags else "",
        # General
        "n_samples_qc": n_samples,
        "n_genes_qc": model_diagnostics["n_genes"],
        # Descriptive library metrics
        "library_size_ratio": (
            library_metrics["library_size_ratio"]
        ),
        "size_factor_ratio": (
            library_metrics["size_factor_ratio"]
        ),
        "size_factor_library_corr": (
            library_metrics["size_factor_library_corr"]
        ),
        "cell_count_library_corr": (
            library_metrics["cell_count_library_corr"]
        ),
        "n_cells_group_median_ratio": (
            library_metrics.get("n_cells_group_median_ratio", np.nan)
        ),
        "n_cells_contrast_pval": (
            library_metrics.get("n_cells_contrast_pval", np.nan)
        ),
        "library_size_group_median_ratio": (
            library_metrics.get("library_size_group_median_ratio", np.nan)
        ),
        "library_size_contrast_pval": (
            library_metrics.get("library_size_contrast_pval", np.nan)
        ),
        "contrast_depth_confounded": (
            library_metrics.get("contrast_depth_confounded", False)
        ),
        # PCA
        "PC1_variance_pct": (
            pca_explained[0] * 100
        ),
        "PC2_variance_pct": (
            pca_explained[1] * 100
        ),
        # Dispersion
        "n_dispersion_outliers": (
            model_diagnostics["n_dispersion_outliers"]
        ),
        "pct_dispersion_outliers": (
            model_diagnostics["pct_dispersion_outliers"]
        ),
        # Cook's model-level result
        "n_cooks_outlier_genes": (
            model_diagnostics["n_cooks_outlier_genes"]
        ),
        "pct_cooks_outlier_genes": (
            model_diagnostics["pct_cooks_outliers"]
        ),
        # Convergence
        "n_lfc_not_converged": (
            model_diagnostics["n_lfc_not_converged"]
        ),
        "pct_lfc_not_converged": (
            model_diagnostics["pct_lfc_not_converged"]
        ),
        "n_MAP_not_converged": (
            model_diagnostics["n_MAP_not_converged"]
        ),
        "pct_MAP_not_converged": (
            model_diagnostics["pct_map_not_converged"]
        ),
        "n_genewise_not_converged": (
            model_diagnostics["n_genewise_not_converged"]
        ),
        "pct_genewise_not_converged": (
            model_diagnostics["pct_genewise_not_converged"]
        ),
        "median_dispersion":
            model_diagnostics.get(
                "median_dispersion",
                np.nan,
            ),
        "mean_dispersion":
            model_diagnostics.get(
                "mean_dispersion",
                np.nan,
            ),
        "max_dispersion":
            model_diagnostics.get(
                "max_dispersion",
                np.nan,
            ),
        "median_bcv":
            model_diagnostics.get(
                "median_bcv",
                np.nan,
            ),
        "mean_bcv":
            model_diagnostics.get(
                "mean_bcv",
                np.nan,
            ),
        "max_bcv":
            model_diagnostics.get(
                "max_bcv",
                np.nan,
            ),
        "median_AveLogCPM":
            model_diagnostics.get(
                "median_AveLogCPM",
                np.nan,
            ),
        "pct_AveLogCPM_lt0":
            model_diagnostics.get(
                "pct_AveLogCPM_lt0",
                np.nan,
            ),
        "median_ql_df_prior":
            model_diagnostics.get(
                "median_ql_df_prior",
                np.nan,
            ),
        "min_ql_df_prior":
            model_diagnostics.get(
                "min_ql_df_prior",
                np.nan,
            ),
        "median_ql_dispersion":
            model_diagnostics.get(
                "median_ql_dispersion",
                np.nan,
            ),
        "n_ql_outlier_genes":
            model_diagnostics.get(
                "n_ql_outlier_genes",
                np.nan,
            ),
        # Cook's descriptive context
        "worst_cooks_sample": (
            cooks_metrics["worst_cooks_sample"]
        ),
        "worst_sample_n_cooks_gt1": (
            cooks_metrics["worst_sample_n_cooks_gt1"]
        ),
        "worst_cooks_q99_sample": (
            cooks_metrics["worst_cooks_q99_sample"]
        ),
        "max_cooks_q99": (
            cooks_metrics["max_cooks_q99"]
        ),
        "max_cooks_sample": (
            cooks_metrics["max_cooks_sample"]
        ),
        "max_cooks_value": (
            cooks_metrics["max_cooks_value"]
        ),
    }




# ------------------------------------------------------------------
# Main function
# ------------------------------------------------------------------

def generate_deseq2_inspection(
    dds,
    meta_pb,
    cell_type,
    method,
    output_dir=None,
    contrast_variable=None,
    donor_audit=None,
):
    """
    Generate inspection outputs for a
    PyDESeq2 analysis.
    This wrapper extracts DESeq2-specific
    information and then passes it into the
    shared inspection framework.
    """
    if output_dir is None:
        output_dir = INSPECTION_DIR
    (
        sample_names,
        normed,
        cooks,
        sample_info,
    ) = prepare_deseq2_inspection_data(
        dds,
        meta_pb,
    )
    model_diagnostics = (
        calculate_model_diagnostics(
            dds
        )
    )
    model_diagnostics = (
        add_model_percentages(
            model_diagnostics
        )
    )
    cell_dir = (
        Path(output_dir)
        / safe_filename(cell_type)
    )
    cell_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    plot_dispersion(
        dds,
        cell_type,
        cell_dir,
    )
    save_deseq2_dispersion_data(
        dds,
        cell_dir,
    )
    return generate_inspection(
        sample_names=sample_names,
        normed=normed,
        cooks=cooks,
        sample_info=sample_info,
        model_diagnostics=model_diagnostics,
        cell_type=cell_type,
        method=method,
        output_dir=output_dir,
        contrast_variable=contrast_variable,
        donor_audit=donor_audit,
    )





# ------------------------------------------------------------------
# Memory-efficient AnnData loading, raw-count validation, and main CLI
# ------------------------------------------------------------------

def load_raw_counts_adata(
    adata,
    samples=None,
    contrast_variable=None,
    contrast_test=None,
    contrast_reference=None,
):
    """
    Filter cells on metadata FIRST, then restore/slice raw counts ONLY for
    retained observations to avoid holding multiple full-atlas copies in RAM.

    Why:
        Single-cell atlases commonly hold 100k-1M cells x 30k genes. Restoring
        counts before filtering duplicates the full sparse matrix 4-5x and
        triggers HPC OOM kills. Slicing on `adata.obs` first and referencing a
        single matrix in `adata_de.layers["counts"]` keeps peak memory near 1x
        and also supports standard Scanpy AnnData files that lack Scribble's
        `adata.uns["counts_full"]`.

    Supported count sources (checked in priority order):
      1. Scribble-processed AnnData (`adata.uns["counts_full"]`, `obs_full_names`, `var_full`)
      2. Standard AnnData `adata.layers["counts"]`
      3. Standard AnnData `adata.raw`
      4. Fallback to `adata.X` (validated downstream as integer-like raw counts)
    """
    if contrast_variable is None:
        contrast_variable = CONTRAST_VARIABLE
    if contrast_test is None:
        contrast_test = CONTRAST_TEST
    if contrast_reference is None:
        contrast_reference = CONTRAST_REFERENCE

    if "sample" not in adata.obs.columns:
        raise ValueError(
            "Required column 'sample' is not present in adata.obs."
        )
    if contrast_variable not in adata.obs.columns:
        raise ValueError(
            f"Contrast variable '{contrast_variable}' is not present in adata.obs."
        )

    keep_mask = pd.Series(True, index=adata.obs_names, dtype=bool)

    if samples is not None:
        requested_samples = {str(s) for s in samples}
        sample_series = adata.obs["sample"].astype(str)
        available_samples = set(sample_series.unique())
        missing_samples = requested_samples - available_samples
        if missing_samples:
            raise ValueError(
                "Requested samples not present in AnnData: "
                f"{sorted(missing_samples)}"
            )
        keep_mask &= sample_series.isin(requested_samples)

    contrast_series = adata.obs[contrast_variable]
    keep_mask &= contrast_series.notna() & contrast_series.astype(str).isin(
        [str(contrast_test), str(contrast_reference)]
    )

    if not keep_mask.any():
        raise ValueError(
            "No observations remain after sample and contrast filtering."
        )

    obs_kept = adata.obs.loc[keep_mask].copy()
    mask_arr = keep_mask.to_numpy()

    if (
        "counts_full" in adata.uns
        and "obs_full_names" in adata.uns
        and "var_full" in adata.uns
    ):
        full_obs_names = pd.Index(adata.uns["obs_full_names"])
        if not full_obs_names.is_unique:
            raise ValueError(
                "obs_full_names in adata.uns contains duplicate cell barcodes; "
                "cannot unambiguously restore raw counts."
            )
        cell_idx = full_obs_names.get_indexer(obs_kept.index)
        if (cell_idx < 0).any():
            raise ValueError("Some retained cells were not found in obs_full_names.")
        X_counts = adata.uns["counts_full"][cell_idx, :]
        var_df = adata.uns["var_full"].copy()
    elif "counts" in adata.layers:
        X_counts = adata.layers["counts"][mask_arr, :]
        var_df = adata.var.copy()
    elif adata.raw is not None:
        X_counts = adata.raw.X[mask_arr, :]
        var_df = adata.raw.var.copy()
    else:
        X_counts = adata.X[mask_arr, :]
        var_df = adata.var.copy()

    sc = _load_scanpy()
    adata_de = sc.AnnData(
        X=X_counts,
        obs=obs_kept,
        var=var_df,
    )
    if not adata_de.var_names.is_unique:
        dups = adata_de.var_names[adata_de.var_names.duplicated()].unique().tolist()
        raise ValueError(
            f"Duplicate gene identifiers found in AnnData var_names ({len(dups)} duplicated, "
            f"e.g. {dups[:10]}). Deduplicate or call var_names_make_unique() before running DE."
        )
    # Reference the same matrix object without deep-copying to avoid doubling RAM
    adata_de.layers["counts"] = adata_de.X
    return adata_de


def validate_raw_counts(counts):
    """
    Validate that the counts matrix contains finite, non-negative, integer-like
    raw UMI counts, handling empty sparse matrices safely.

    Why:
        Negative-binomial DE models (PyDESeq2 and edgeR) rely on raw integer
        counts to model mean-variance overdispersion. Accidentally passing
        log1p-normalized or scaled expression produces invalid dispersion fits
        and biased p-values; checking finiteness before `np.allclose` ensures
        NaN/Inf entries produce an accurate diagnostic message.
    """
    if sparse.issparse(counts):
        count_values = counts.data
    else:
        count_values = np.asarray(counts).ravel()

    if count_values.size == 0:
        print("Counts validated: empty matrix (0 non-zero entries)")
        return 0.0, 0.0

    if not np.all(np.isfinite(count_values)):
        raise ValueError(
            "NaN or infinite values detected in counts layer."
        )

    if np.any(count_values < 0):
        raise ValueError(
            "Negative values detected in counts layer."
        )

    if not np.allclose(
        count_values,
        np.round(count_values),
    ):
        raise ValueError(
            "The counts layer does not contain integer-like raw counts. "
            "Do not use normalized/log-transformed expression for pseudobulk DE."
        )

    c_min = float(count_values.min())
    c_max = float(count_values.max())
    print(
        "Counts validated:",
        f"min={c_min},",
        f"max={c_max}",
    )
    return c_min, c_max


def main(argv=None):
    """
    Main CLI orchestrator for pseudobulk DE and pre-ranked GSEA across all
    annotated cell populations.

    Pipeline stages:
      1. Parse & validate CLI arguments, contrast levels, covariate types, and seeds.
      2. Create output directory layout and annotation-scoped provenance files.
      3. Load AnnData, filter cells on metadata first, extract & validate raw counts,
         and release the full input object from RAM.
      4. Verify sample-level metadata consistency, non-missingness, and contrast arms.
      5. Check `safe_filename` uniqueness across cell types before entering the loop.
      6. For each cell type: aggregate pseudobulk counts -> apply donor-design
         hygiene -> assess replication eligibility -> apply library/group-aware
         gene filtering -> fit PyDESeq2 or edgeR -> generate QC/inspection
         diagnostics -> export DE tables & ranked statistics -> run GSEA across
         all configured gene-set libraries with overlap checks.
      7. Compute study-wide global BH-FDR across all cell types (DE) and all
         cell-type x library pairs (GSEA), write the consolidated summary CSV,
         and exit non-zero if all DE or all GSEA runs failed.
    """
    global args
    global CONTRAST_VARIABLE, CONTRAST_TEST, CONTRAST_REFERENCE
    global FORMULA_VARIABLES, EXPLICIT_FORMULA_CATEGORICALS
    global CATEGORICAL_COVARIATES, CONTINUOUS_COVARIATES
    global DONOR_IN_MODEL, REQUIRED_MODEL_COLUMNS
    global INSPECTION_DIR, CHECKPOINT_FILE

    # ------------------------------------------------------------------
    # Stage 1: Parse CLI parameters, seed RNGs, and validate design args
    # ------------------------------------------------------------------
    args = parse_args(argv)
    set_global_seeds(args.seed)

    CONTRAST_VARIABLE = args.contrast[0]
    CONTRAST_TEST = args.contrast[1]
    CONTRAST_REFERENCE = args.contrast[2]
    if CONTRAST_TEST == CONTRAST_REFERENCE:
        raise ValueError(
            "Contrast test and reference levels must be distinct; "
            f"got '{CONTRAST_TEST}' for both."
        )

    FORMULA_VARIABLES = get_formula_variables(args.formula)
    EXPLICIT_FORMULA_CATEGORICALS = get_explicit_categorical_formula_vars(args.formula)
    CATEGORICAL_COVARIATES = set(args.categorical_covariates or [])
    CONTINUOUS_COVARIATES = set(args.continuous_covariates or [])
    if CATEGORICAL_COVARIATES & CONTINUOUS_COVARIATES:
        raise ValueError(
            "Covariates cannot be both categorical and continuous: "
            f"{sorted(CATEGORICAL_COVARIATES & CONTINUOUS_COVARIATES)}"
        )
    if CONTRAST_VARIABLE in CONTINUOUS_COVARIATES:
        raise ValueError(
            f"Contrast variable '{CONTRAST_VARIABLE}' cannot be listed in "
            "--continuous_covariates."
        )
    DONOR_IN_MODEL = ("donor" in FORMULA_VARIABLES)
    REQUIRED_MODEL_COLUMNS = (FORMULA_VARIABLES | {CONTRAST_VARIABLE})
    if CONTRAST_VARIABLE not in FORMULA_VARIABLES:
        raise ValueError(
            f"Contrast variable '{CONTRAST_VARIABLE}' "
            f"is not present in design formula '{args.formula}'."
        )

    RUN_INFO = {
        "analysis_name": args.analysis_name,
        "method": args.method,
        "formula": args.formula,
        "contrast_variable": CONTRAST_VARIABLE,
        "contrast_test": CONTRAST_TEST,
        "contrast_reference": CONTRAST_REFERENCE,
    }

    # Create directory structure
    ANALYSIS_NAME = safe_filename(args.analysis_name)
    ANNOTATION_SAFE = safe_filename(args.annotation)
    OUTDIR = Path(args.project_dir) / "scribble" / "DGE" / ANALYSIS_NAME
    DE_DIR = OUTDIR / "DE" / args.annotation
    GSEA_DIR = OUTDIR / "GSEA" / args.annotation
    PB_DIR = OUTDIR / "pseudobulk" / args.annotation
    INSPECTION_DIR = OUTDIR / "inspection" / args.annotation
    DE_DIR.mkdir(exist_ok=True, parents=True)
    GSEA_DIR.mkdir(exist_ok=True, parents=True)
    PB_DIR.mkdir(exist_ok=True, parents=True)
    INSPECTION_DIR.mkdir(parents=True, exist_ok=True)

    # Scope provenance files by annotation so multiple annotation levels
    # under the same --analysis_name do not overwrite one another.
    CHECKPOINT_FILE = OUTDIR / f"{ANNOTATION_SAFE}_checkpoints.log"
    MANIFEST_FILE = OUTDIR / f"{ANNOTATION_SAFE}_run_manifest.json"
    SAMPLE_DESIGN_FILE = OUTDIR / f"{ANNOTATION_SAFE}_sample_design.csv"
    if CHECKPOINT_FILE.exists():
        CHECKPOINT_FILE.unlink()

    gene_sets = resolve_gene_sets(
        gene_sets_dir=args.gene_sets_dir,
        gene_sets_json=args.gene_sets_json,
    )

    run_manifest = {
        "analysis_name": args.analysis_name,
        "input_file": str(Path(args.input_file).resolve()),
        "annotation": args.annotation,
        "samples": args.samples,
        "formula": args.formula,
        "formula_variables": sorted(FORMULA_VARIABLES),
        "contrast_variable": CONTRAST_VARIABLE,
        "contrast_test": CONTRAST_TEST,
        "contrast_reference": CONTRAST_REFERENCE,
        "method": args.method,
        "require_informative_donors": args.require_informative_donors,
        "drop_singleton_unpaired_donors": args.drop_singleton_unpaired_donors,
        "collapse_donor_replicates": args.collapse_donor_replicates,
        "min_gene_count": args.min_gene_count,
        "min_gene_samples": args.min_gene_samples,
        "min_total_count": args.min_total_count,
        "categorical_covariates": sorted(CATEGORICAL_COVARIATES),
        "continuous_covariates": sorted(CONTINUOUS_COVARIATES),
        "min_cells_per_sample": args.min_cells_per_sample,
        "min_samples_per_group": args.min_samples_per_group,
        "min_informative_donors": args.min_informative_donors,
        "gsea_permutations": args.gsea_permutations,
        "lfc_shrink": args.lfc_shrink,
        "seed": args.seed,
        "n_cpus": args.n_cpus,
        "gene_sets": gene_sets,
        "environment": collect_environment_metadata(),
    }
    with open(MANIFEST_FILE, "w") as handle:
        json.dump(run_manifest, handle, indent=2)

    # Import adata and extract raw counts only for retained cells
    sc = _load_scanpy()
    adata = sc.read_h5ad(args.input_file)
    checkpoint("Data load complete")

    if args.annotation not in adata.obs.columns:
        raise ValueError(
            f"Annotation column '{args.annotation}' not found in adata.obs."
        )

    adata_de = load_raw_counts_adata(
        adata,
        samples=args.samples,
        contrast_variable=CONTRAST_VARIABLE,
        contrast_test=CONTRAST_TEST,
        contrast_reference=CONTRAST_REFERENCE,
    )
    del adata
    gc.collect()
    checkpoint("Sample and contrast filtering complete")

    # Get sample cell counts
    sample_counts = (
        adata_de.obs
        .groupby([args.annotation, "sample"], observed=True)
        .size()
        .unstack(fill_value=0)
    )
    counts_file = OUTDIR / f"{Path(args.input_file).stem}_{ANNOTATION_SAFE}_counts.csv"
    sample_counts.to_csv(counts_file)

    # Validate raw counts
    validate_raw_counts(adata_de.layers["counts"])
    checkpoint("Counts validation complete")

    # Verify metadata present for all samples
    sample_design_cols = ["sample"]
    for col in sorted(REQUIRED_MODEL_COLUMNS):
        if col in adata_de.obs.columns and col not in sample_design_cols:
            sample_design_cols.append(col)

    sample_design = (
        adata_de.obs[sample_design_cols]
        .drop_duplicates()
        .sort_values("sample")
    )
    print(sample_design.to_string(index=False))
    sample_design.to_csv(SAMPLE_DESIGN_FILE, index=False)

    # Validate sample-level metadata consistency
    metadata_cols = ["sample"] + sorted(REQUIRED_MODEL_COLUMNS - {"sample"})
    for col in metadata_cols:
        if col not in adata_de.obs.columns:
            continue
        n_values = (
            adata_de.obs
            .groupby("sample", observed=True)[col]
            .nunique(dropna=False)
        )
        bad = n_values[n_values != 1]
        if len(bad) > 0:
            raise ValueError(
                f"Inconsistent {col} metadata for samples: {bad.index.tolist()}"
            )

    # Check required model metadata is not missing
    for col in sorted(REQUIRED_MODEL_COLUMNS):
        if col not in adata_de.obs.columns:
            raise ValueError(
                f"Required model metadata column '{col}' is absent from adata.obs."
            )
        missing_mask = (
            adata_de.obs[col]
            .isna()
            .groupby(adata_de.obs["sample"], observed=True)
            .all()
        )
        missing_samples = missing_mask[missing_mask].index.tolist()
        if missing_samples:
            raise ValueError(
                f"Missing required model metadata '{col}' for samples: {missing_samples}"
            )

    checkpoint("Metadata validation complete")

    # Validate contrast levels
    observed_contrast_levels = set(
        adata_de.obs[CONTRAST_VARIABLE].astype(str)
    )
    expected_contrast_levels = {CONTRAST_TEST, CONTRAST_REFERENCE}
    unexpected_levels = observed_contrast_levels - expected_contrast_levels
    if unexpected_levels:
        raise ValueError(
            f"Unexpected {CONTRAST_VARIABLE} levels after contrast subsetting: "
            f"{sorted(unexpected_levels)}"
        )
    missing_levels = expected_contrast_levels - observed_contrast_levels
    if missing_levels:
        raise ValueError(
            f"Missing required {CONTRAST_VARIABLE} levels: {sorted(missing_levels)}"
        )
    checkpoint("Contrast level validation complete")

    # Update manifest
    selected_samples = sorted(
        adata_de.obs["sample"].astype(str).unique().tolist()
    )
    run_manifest["selected_samples"] = selected_samples
    run_manifest["n_selected_samples"] = len(selected_samples)
    with open(MANIFEST_FILE, "w") as handle:
        json.dump(run_manifest, handle, indent=2)
    checkpoint("Manifest generation complete")

    # --------------------------------------------------
    # Differential expression + GSEA
    # --------------------------------------------------
    all_summary = []
    inspection_summary = []
    all_de_tables = []
    all_gsea_tables = []

    n_de_succeeded = 0
    n_de_failed = 0
    n_gsea_attempted = 0
    n_gsea_failed = 0

    cell_types = sorted(
        adata_de.obs[args.annotation].dropna().unique()
    )
    cell_safe_map = build_safe_celltype_map(cell_types)
    contrast_test_safe = safe_filename(CONTRAST_TEST)

    for cell_type in cell_types:
        print()
        print("=" * 80)
        print(cell_type)
        print("=" * 80)
        cell_safe = cell_safe_map[cell_type]

        # Pseudobulk
        out = pseudobulk_celltype(adata_de, cell_type)
        if out is None:
            print(f"{cell_type}: no eligible pseudobulk samples")
            all_summary.append(
                {
                    **RUN_INFO,
                    "cell_type": cell_type,
                    "cell_type_safe": cell_safe,
                    "analysis_status": "NO_PSEUDOBULK",
                    "inspection_status": "NOT_RUN",
                    "n_samples": 0,
                    "n_genes_tested": 0,
                    "n_FDR_005": 0,
                    f"n_FDR_005_{contrast_test_safe}_up": 0,
                    f"n_FDR_005_{contrast_test_safe}_down": 0,
                    "n_FDR_005_log2FC1": 0,
                    "n_nominal": 0,
                }
            )
            continue

        pb, meta_pb = out

        # Donor-blocked design hygiene (singleton unpaired donors & within-donor replicates)
        pb, meta_pb, donor_audit = prepare_donor_blocked_pseudobulk(
            pb,
            meta_pb,
            contrast_variable=CONTRAST_VARIABLE,
            contrast_test=CONTRAST_TEST,
            contrast_reference=CONTRAST_REFERENCE,
            donor_in_model=DONOR_IN_MODEL,
            drop_singleton_unpaired_donors=args.drop_singleton_unpaired_donors,
            collapse_donor_replicates=args.collapse_donor_replicates,
        )
        if len(pb) == 0:
            print(f"{cell_type}: no pseudobulk samples remain after donor-design filtering")
            all_summary.append(
                {
                    **RUN_INFO,
                    "cell_type": cell_type,
                    "cell_type_safe": cell_safe,
                    **donor_audit,
                    "analysis_status": "NO_PSEUDOBULK",
                    "inspection_status": "NOT_RUN",
                    "n_samples": 0,
                    "n_genes_tested": 0,
                    "n_FDR_005": 0,
                    f"n_FDR_005_{contrast_test_safe}_up": 0,
                    f"n_FDR_005_{contrast_test_safe}_down": 0,
                    "n_FDR_005_log2FC1": 0,
                    "n_nominal": 0,
                }
            )
            continue

        # Save sample-level information
        meta_pb.to_csv(PB_DIR / f"{cell_safe}_samples.csv")

        # Assess experimental design
        design_info = assess_design(meta_pb)
        design_info.update(donor_audit)
        print(
            f"{cell_type}: "
            f"{design_info['n_samples']} samples; "
            f"{design_info[f'n_{CONTRAST_REFERENCE}']} {CONTRAST_REFERENCE}; "
            f"{design_info[f'n_{CONTRAST_TEST}']} {CONTRAST_TEST}; "
            f"{design_info.get('n_informative_donors', 'NA')} informative donors; "
            f"{design_info.get('n_1to1_paired_donors', 'NA')} 1:1 pairs"
        )
        if not design_info["eligible"]:
            print(
                f"{cell_type}: skipping DE due to insufficient replication "
                f"for {CONTRAST_TEST} vs {CONTRAST_REFERENCE}"
            )
            all_summary.append(
                {
                    **RUN_INFO,
                    "cell_type": cell_type,
                    "cell_type_safe": cell_safe,
                    **design_info,
                    "analysis_status": "INELIGIBLE",
                    "inspection_status": "NOT_RUN",
                    "n_genes_tested": 0,
                    "n_FDR_005": 0,
                    f"n_FDR_005_{contrast_test_safe}_up": 0,
                    f"n_FDR_005_{contrast_test_safe}_down": 0,
                    "n_FDR_005_log2FC1": 0,
                    "n_nominal": 0,
                }
            )
            continue

        # Gene filtering
        pb_filtered = filter_genes(pb, meta_pb=meta_pb)
        if pb_filtered.shape[1] == 0:
            print(f"{cell_type}: skipping DE; no genes passed expression filtering")
            all_summary.append(
                {
                    **RUN_INFO,
                    "cell_type": cell_type,
                    "cell_type_safe": cell_safe,
                    **design_info,
                    "analysis_status": "NO_GENES",
                    "inspection_status": "NOT_RUN",
                    "n_genes_tested": 0,
                    "n_FDR_005": 0,
                    f"n_FDR_005_{contrast_test_safe}_up": 0,
                    f"n_FDR_005_{contrast_test_safe}_down": 0,
                    "n_FDR_005_log2FC1": 0,
                    "n_nominal": 0,
                }
            )
            continue

        print(f"{cell_type}: {pb_filtered.shape[1]} genes retained")
        pb_filtered.to_csv(PB_DIR / f"{cell_safe}_counts.csv")

        # Differential expression
        inspection_status = "NOT_RUN"
        try:
            if args.method == "pydeseq2":
                de, dds, ds = run_pydeseq2(
                    pb_filtered,
                    meta_pb,
                    lfc_shrink=args.lfc_shrink,
                )
            elif args.method == "edger":
                de, dge, fit = run_edger(
                    pb_filtered,
                    meta_pb,
                    seed=args.seed,
                )
            else:
                raise ValueError(f"Unsupported method: {args.method}")

            n_de_succeeded += 1
            inspection_status = "SUCCESS"
            try:
                if args.method == "pydeseq2":
                    qc = generate_deseq2_inspection(
                        dds=dds,
                        meta_pb=meta_pb,
                        cell_type=cell_type,
                        method=args.method,
                        output_dir=INSPECTION_DIR,
                        contrast_variable=CONTRAST_VARIABLE,
                        donor_audit=donor_audit,
                    )
                elif args.method == "edger":
                    qc = generate_edger_inspection(
                        dge=dge,
                        counts=pb_filtered,
                        meta_pb=meta_pb,
                        cell_type=cell_type,
                        method=args.method,
                        fit=fit,
                        output_dir=INSPECTION_DIR,
                        contrast_variable=CONTRAST_VARIABLE,
                        donor_audit=donor_audit,
                    )
                else:
                    raise ValueError(f"Unknown method: {args.method}")
                inspection_summary.append(qc)
            except Exception:
                inspection_status = "FAILED"
                print(f"{cell_type}: inspection output failed")
                traceback.print_exc()

        except Exception:
            n_de_failed += 1
            print(f"{cell_type}: {args.method} failed")
            traceback.print_exc()
            all_summary.append(
                {
                    **RUN_INFO,
                    "cell_type": cell_type,
                    "cell_type_safe": cell_safe,
                    **design_info,
                    "inspection_status": inspection_status,
                    "analysis_status": "DE_FAILED",
                    "n_genes_tested": 0,
                    "n_FDR_005": np.nan,
                    f"n_FDR_005_{contrast_test_safe}_up": np.nan,
                    f"n_FDR_005_{contrast_test_safe}_down": np.nan,
                    "n_FDR_005_log2FC1": np.nan,
                    "n_nominal": np.nan,
                }
            )
            continue

        # --------------------------------------------------------------
        # Export DE tables (full, FDR<0.05, large-effect, exploratory nominal)
        # and stage p-values for cross-cell-type global BH-FDR adjustment.
        # --------------------------------------------------------------
        de = de.sort_values(["FDR", "pval"], na_position="last")
        de.to_csv(DE_DIR / f"{cell_safe}_all_genes.csv", index=False)

        de_global_slice = de[["gene", "log2FoldChange", "stat", "pval", "FDR"]].copy()
        de_global_slice.insert(0, "cell_type_safe", cell_safe)
        de_global_slice.insert(0, "cell_type", cell_type)
        all_de_tables.append(de_global_slice)

        sig = de[de["FDR"] < 0.05].copy()
        sig.to_csv(DE_DIR / f"{cell_safe}_significant.csv", index=False)

        # When --lfc_shrink is active for PyDESeq2, apply fold-change cutoffs
        # using shrunken LFCs to suppress noisy low-count fold-change spikes
        # while keeping unshrunk Wald statistics for GSEA ranking below
        lfc_col = (
            "log2FoldChange_shrunk"
            if (args.lfc_shrink and "log2FoldChange_shrunk" in de.columns)
            else "log2FoldChange"
        )
        n_sig_up = int(((de["FDR"] < 0.05) & (de[lfc_col] > 0)).sum())
        n_sig_down = int(((de["FDR"] < 0.05) & (de[lfc_col] < 0)).sum())

        sig_large = de[(de["FDR"] < 0.05) & (np.abs(de[lfc_col]) > 1)].copy()
        sig_large.to_csv(DE_DIR / f"{cell_safe}_significant_log2FC1.csv", index=False)

        nominal = de[(de["pval"] < 0.05) & (np.abs(de[lfc_col]) > 0.5)].copy()
        nominal.to_csv(DE_DIR / f"{cell_safe}_nominal.csv", index=False)

        # --------------------------------------------------------------
        # Build pre-ranked gene list from unfiltered signed test statistics
        # (never significance-filtered) and run GSEA across every collection.
        # --------------------------------------------------------------
        ranking, duplicate_rank_pct = make_gsea_ranking(de)
        print(
            f"{cell_type}: {duplicate_rank_pct:.2f}% duplicated GSEA ranking values"
        )
        ranking.to_csv(GSEA_DIR / f"{cell_safe}_ranking.csv", index=False)
        checkpoint(f"DE analysis of {cell_type} complete")

        # GSEA
        gsea_summary = {}
        if len(ranking) < 10:
            print(
                f"{cell_type}: skipping GSEA; only {len(ranking)} genes have usable statistics"
            )
            for gs_name in gene_sets:
                gsea_summary[f"{gs_name}_sig_pathways"] = np.nan
                gsea_summary[f"{gs_name}_sig_up"] = np.nan
                gsea_summary[f"{gs_name}_sig_down"] = np.nan
                gsea_summary[f"{gs_name}_gene_overlap_pct"] = np.nan
        else:
            gp = _load_gseapy()
            for gs_name, gs_db in gene_sets.items():
                print(f"{cell_type}: running {gs_name}")
                gs_dir = GSEA_DIR / cell_safe / gs_name
                gs_dir.mkdir(parents=True, exist_ok=True)
                n_gsea_attempted += 1

                # Pre-check overlap if gs_db is a local .gmt file
                local_gmt_path = Path(gs_db) if Path(str(gs_db)).is_file() else None
                overlap_info = None
                if local_gmt_path is not None:
                    overlap_info = compute_gsea_gene_overlap(
                        ranking["gene"], parse_gmt_genes(local_gmt_path)
                    )
                    if overlap_info["case_mismatch_suspected"]:
                        print(
                            f"[GSEA WARNING] {cell_type} / {gs_name}: possible gene-symbol "
                            f"case mismatch (exact overlap {overlap_info['exact_overlap_pct']:.1f}% "
                            f"vs case-insensitive {overlap_info['case_insensitive_overlap_pct']:.1f}%)."
                        )
                    elif overlap_info["low_overlap_warning"]:
                        print(
                            f"[GSEA WARNING] {cell_type} / {gs_name}: low gene overlap "
                            f"({overlap_info['exact_overlap_pct']:.1f}% of ranked genes matched GMT)."
                        )

                try:
                    pre_res = gp.prerank(
                        rnk=ranking,
                        gene_sets=gs_db,
                        min_size=10,
                        max_size=500,
                        permutation_num=args.gsea_permutations,
                        seed=args.seed,
                        threads=args.n_cpus,
                        outdir=str(gs_dir),
                        verbose=False,
                    )

                    # Post-check overlap from exported gene_sets.gmt for remote libraries
                    if overlap_info is None:
                        exported_gmt = gs_dir / "gene_sets.gmt"
                        if exported_gmt.is_file():
                            overlap_info = compute_gsea_gene_overlap(
                                ranking["gene"], parse_gmt_genes(exported_gmt)
                            )
                            if overlap_info["case_mismatch_suspected"]:
                                print(
                                    f"[GSEA WARNING] {cell_type} / {gs_name}: possible gene-symbol "
                                    f"case mismatch (exact overlap {overlap_info['exact_overlap_pct']:.1f}% "
                                    f"vs case-insensitive {overlap_info['case_insensitive_overlap_pct']:.1f}%)."
                                )
                            elif overlap_info["low_overlap_warning"]:
                                print(
                                    f"[GSEA WARNING] {cell_type} / {gs_name}: low gene overlap "
                                    f"({overlap_info['exact_overlap_pct']:.1f}% of ranked genes matched gene sets)."
                                )

                    processed = process_gsea_results(
                        pre_res.res2d,
                        contrast_test=CONTRAST_TEST,
                        fdr_threshold=0.05,
                    )
                    gsea_res = processed["all"]
                    sig_pathways = processed["sig"]
                    sig_up = processed["sig_up"]
                    sig_down = processed["sig_down"]
                    top_up = processed["top_up"]
                    top_down = processed["top_down"]

                    gsea_res.to_csv(gs_dir / "all_pathways.csv", index=False)
                    sig_pathways.to_csv(gs_dir / "significant_pathways.csv", index=False)
                    sig_up.to_csv(
                        gs_dir / f"significant_{contrast_test_safe}_up.csv",
                        index=False,
                    )
                    sig_down.to_csv(
                        gs_dir / f"significant_{contrast_test_safe}_down.csv",
                        index=False,
                    )
                    top_up.to_csv(
                        gs_dir / f"top25_{contrast_test_safe}_up.csv",
                        index=False,
                    )
                    top_down.to_csv(
                        gs_dir / f"top25_{contrast_test_safe}_down.csv",
                        index=False,
                    )

                    gsea_cols = [c for c in ("Term", "ES", "NES", "NOM p-val", "FDR q-val") if c in gsea_res.columns]
                    gsea_global_slice = gsea_res[gsea_cols].copy()
                    gsea_global_slice.insert(0, "gene_set", gs_name)
                    gsea_global_slice.insert(0, "cell_type_safe", cell_safe)
                    gsea_global_slice.insert(0, "cell_type", cell_type)
                    all_gsea_tables.append(gsea_global_slice)

                    gsea_summary[f"{gs_name}_sig_pathways"] = len(sig_pathways)
                    gsea_summary[f"{gs_name}_sig_up"] = len(sig_up)
                    gsea_summary[f"{gs_name}_sig_down"] = len(sig_down)
                    gsea_summary[f"{gs_name}_gene_overlap_pct"] = (
                        overlap_info["exact_overlap_pct"] if overlap_info is not None else np.nan
                    )
                    print(
                        f"{cell_type}: {len(sig_pathways)} significant {gs_name} pathways "
                        f"({len(sig_up)} {CONTRAST_TEST}-up, {len(sig_down)} {CONTRAST_TEST}-down)"
                    )

                except Exception:
                    n_gsea_failed += 1
                    print(f"{cell_type}: {gs_name} failed")
                    traceback.print_exc()
                    gsea_summary[f"{gs_name}_sig_pathways"] = np.nan
                    gsea_summary[f"{gs_name}_sig_up"] = np.nan
                    gsea_summary[f"{gs_name}_sig_down"] = np.nan
                    gsea_summary[f"{gs_name}_gene_overlap_pct"] = (
                        overlap_info["exact_overlap_pct"] if overlap_info is not None else np.nan
                    )

        checkpoint(f"GSEA analysis of {cell_type} complete")

        all_summary.append(
            {
                **RUN_INFO,
                "cell_type": cell_type,
                "cell_type_safe": cell_safe,
                **design_info,
                "analysis_status": "SUCCESS",
                "inspection_status": inspection_status,
                "n_genes_fitted": len(de),
                "n_genes_with_pval": int(de["pval"].notna().sum()),
                "n_genes_tested": int(de["FDR"].notna().sum()),
                "n_FDR_005": len(sig),
                f"n_FDR_005_{contrast_test_safe}_up": n_sig_up,
                f"n_FDR_005_{contrast_test_safe}_down": n_sig_down,
                "n_FDR_005_log2FC1": len(sig_large),
                "n_nominal": len(nominal),
                "gsea_duplicate_rank_pct": duplicate_rank_pct,
                **gsea_summary,
            }
        )

    # ------------------------------------------------------------------
    # Stage 7: Consolidate per-cell-type summary, compute study-wide global
    # BH-FDR across all cell types/collections, and enforce non-zero exit
    # status on total DE or total GSEA failure (important for HPC/Snakemake).
    # ------------------------------------------------------------------
    default_summary_cols = [
        *RUN_INFO.keys(),
        "cell_type",
        "cell_type_safe",
        "analysis_status",
        "inspection_status",
        "n_samples",
        "n_genes_tested",
        "n_FDR_005",
        f"n_FDR_005_{contrast_test_safe}_up",
        f"n_FDR_005_{contrast_test_safe}_down",
        "n_FDR_005_log2FC1",
        "n_nominal",
    ]
    summary = (
        pd.DataFrame(all_summary)
        if all_summary
        else pd.DataFrame(columns=default_summary_cols)
    )

    # Cross-cell-type global BH-FDR for DE
    if all_de_tables:
        global_de = pd.concat(all_de_tables, ignore_index=True)
        global_de["FDR_global"] = benjamini_hochberg(global_de["pval"])
        global_de.to_csv(DE_DIR / "all_celltypes_global_fdr.csv", index=False)
        global_de_counts = (
            global_de.assign(_sig=global_de["FDR_global"] < 0.05)
            .groupby("cell_type", observed=True)["_sig"]
            .sum()
            .rename("n_global_FDR_005")
            .reset_index()
        )
        summary = summary.merge(global_de_counts, on="cell_type", how="left")

    # Cross-cell-type & cross-collection global BH-FDR for GSEA
    if all_gsea_tables:
        global_gsea = pd.concat(all_gsea_tables, ignore_index=True)
        if "NOM p-val" in global_gsea.columns:
            global_gsea["FDR_global"] = benjamini_hochberg(global_gsea["NOM p-val"])
            global_gsea.to_csv(GSEA_DIR / "all_pathways_global_fdr.csv", index=False)
            global_gsea_counts = (
                global_gsea.assign(_sig=global_gsea["FDR_global"] < 0.05)
                .groupby("cell_type", observed=True)["_sig"]
                .sum()
                .rename("n_global_GSEA_FDR_005")
                .reset_index()
            )
            summary = summary.merge(global_gsea_counts, on="cell_type", how="left")

    inspection_df = pd.DataFrame(inspection_summary)
    if not inspection_df.empty:
        summary = summary.merge(
            inspection_df,
            on="cell_type",
            how="left",
        )

    summary.to_csv(
        OUTDIR / f"{args.annotation}_DE_GSEA_summary.csv",
        index=False,
    )

    checkpoint("Analysis complete")
    sys.stdout.flush()
    sys.stderr.flush()

    if n_de_failed > 0 and n_de_succeeded == 0:
        print(
            f"ERROR: All {n_de_failed} eligible DE run(s) failed; exiting with status 1.",
            file=sys.stderr,
        )
        raise SystemExit(1)
    if n_gsea_attempted > 0 and n_gsea_failed == n_gsea_attempted:
        print(
            f"ERROR: All {n_gsea_failed} attempted GSEA run(s) failed; exiting with status 1.",
            file=sys.stderr,
        )
        raise SystemExit(1)


if __name__ == "__main__":
    main()
