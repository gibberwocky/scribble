#!/usr/bin/env python3
"""
DA.py
=====

Description
-----------
Perform single-cell differential abundance (DA) analysis on an annotated `.h5ad`
dataset using the canonical Bioconductor R implementation of Milo (`miloR`,
Dann et al., *Nature Biotechnology* 2022) and generate both publication-ready
static summaries/plots and a self-contained interactive HTML5 exploration
report.

Canonical Bioconductor `miloR` Workflow Executed
------------------------------------------------
1. Filter `AnnData` in Python to requested samples and the two requested
   contrast levels (`TEST_LEVEL` vs. `REFERENCE_LEVEL`), validating sample-level
   metadata consistency, categorical/continuous covariate types, design-matrix
   column rank, and positive residual degrees of freedom upfront.
2. Transfer only cell metadata and the target latent embedding (`--embedding`,
   e.g. `X_pca_harmony` or `X_scVI`) to R (using a 1-row sparse placeholder
   assay so multi-gigabyte gene count matrices are never duplicated in RAM).
3. Run canonical Bioconductor `miloR` in R with a fixed random seed:
   - `miloR::Milo(SingleCellExperiment(...))`
   - `miloR::buildGraph(k = --neighbors, d = --npcs, reduced.dim = ...)`
   - `miloR::makeNhoods(prop = --nhood_prop, k = ..., d = ..., refined = TRUE)`
   - `miloR::countCells(samples = "sample")`
   - `miloR::calcNhoodDistance(d = ...)` (for canonical `k-distance` SpatialFDR)
   - `miloR::testNhoods(design = ..., design.df = ..., fdr.weighting = ..., norm.method = ...)`
     with `REFERENCE_LEVEL` explicitly pinned as factor level 1 and `TEST_LEVEL`
     as level 2 (and exact coefficient verification) so `logFC > 0` always
     means higher abundance in `TEST_LEVEL` relative to `REFERENCE_LEVEL`.
   - `miloR::annotateNhoods(coldata_col = --annotation)` (assigning `"Mixed"`
     when majority cell-type purity falls below `--min_annotation_frac`, while
     also retaining `nhood_annotation_majority`).
   - Extract the neighbourhood shared-cell overlap graph (`t(nhoods) %*% nhoods`)
     and align all outputs strictly by `Nhood` ID (`1..K`).
4. Export neighbourhood tables, cell-type summaries, static diagnostic PNGs,
   provenance manifest, and a self-contained offline interactive HTML5 report
   for exploring neighbourhood graphs, DA beeswarms, volcano/MA plots, sample
   cell counts, and Milo QC diagnostics.

Inputs
------
- `--input_file` : Annotated Scanpy `.h5ad` file containing:
    - `adata.obs["sample"]` : Biological replicate / sample identifier.
    - `adata.obs[<annotation>]` : Cell-type or cluster annotation column.
    - `adata.obs[<formula variables>]` : Sample-level covariates in `--formula`.
    - `adata.obsm[<embedding>]` : Integrated latent embedding for kNN graph
      construction (e.g. `X_pca_harmony`, `X_scVI`, `X_pca`).
    - `adata.obsm[<basis>]` : 2D layout coordinates for neighbourhood graph
      visualization (default `X_umap`; falls back to first 2 dims of
      `--embedding` if unavailable).

Outputs (under `<project_dir>/scribble/DA/<analysis_safe>/` or `--outdir`)
--------------------------------------------------------------------------
  <annotation_safe>_run_manifest.json              Full run parameters, R/miloR versions, and summary counts
  <annotation_safe>_checkpoints.log                Timestamped progress checkpoints
  <input_stem>_<annotation_safe>_counts.csv        Cell counts per annotation label x sample after initial filtering
  <analysis_safe>_<annotation_safe>_DA_report.html Self-contained interactive HTML5 Milo DA explorer
  neighbourhoods/<annotation_safe>/
      all_neighborhoods.csv                        Complete neighbourhood DA table (aligned by Nhood 1..K)
      annotated_neighborhoods.csv                  Neighbourhoods sorted by annotation then SpatialFDR
      significant_neighborhoods.csv                SpatialFDR < --fdr_threshold and |logFC| >= --min_abs_logFC
      significant_<TEST>_up.csv / _down.csv        Direction-split SpatialFDR-significant neighbourhoods
      nominal_neighborhoods.csv                    PValue < --nominal_p_threshold and |logFC| >= --min_abs_logFC
      nominal_<TEST>_up.csv / _down.csv            Direction-split nominally significant neighbourhoods
      nhood_counts.csv                             Neighbourhood x sample cell-count matrix from miloR::countCells
      nhood_overlap_edges.csv                      Shared-cell overlap edges between neighbourhoods
  cell_types/<annotation_safe>/
      cell_type_summary.csv                        Per-annotation counts (with and without |logFC| filter) & median logFC
      annotation_pvalue_summary.csv                Per-annotation nominal low-p enrichment summary
      <cell_type_safe>.csv                         Per-annotation neighbourhood slices
  inspection/<annotation_safe>/
      sample_design.csv                            Validated sample-level design table
      donor_design_summary.csv                     Per-donor contrast level coverage (when donor is in formula)
      diagnostics.txt                              Automated Milo QC checks (5*N_samples rule, purity, design balance)
  plots/<annotation_safe>/
      DA_volcano.png, DA_beeswarm.png, nhood_graph_fdr.png,
      nhood_graph_nominal.png, nhood_graph_signed_logp.png,
      nhood_graph_effect_size.png, celltype_summary_significant.png,
      celltype_summary_nominal.png, annotation_logFC.png,
      annotation_median_logFC.png, pvalue_histogram.png, pvalue_qq.png,
      annotation_pvalue_enrichment.png, nhood_size_histogram.png
"""

import os

# Respect user/SLURM thread overrides while defaulting BLAS/OpenMP to 1 thread
# to prevent oversubscription across Python and R subprocesses.
for _thread_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_thread_var, "1")

import argparse
import base64
from datetime import datetime, timezone
import html
import importlib.metadata
import json
import math
from pathlib import Path
import random
import re
import shutil
import subprocess
import sys
import tempfile
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np
import pandas as pd
import seaborn as sns


# ---------------------------------------------------------------------------
# Reproducibility, filesystem sanitization, and progress logging
# ---------------------------------------------------------------------------

def set_global_seeds(seed):
    """
    Seed Python's `random` and NumPy's RNGs (the same integer seed is also
    forwarded to R's `set.seed()` prior to `miloR::makeNhoods`).

    Why:
        `miloR::makeNhoods` randomly samples `prop` index cells before kNN
        refinement. Fixing seeds in both Python and R makes neighbourhood
        definitions and DA statistics reproducible across runs.
    """
    seed_int = int(seed)
    random.seed(seed_int)
    np.random.seed(seed_int)
    return seed_int


def safe_filename(value):
    """
    Convert an arbitrary label into the canonical filesystem-safe slug shared
    across `DGE_v3.py`, `DGE_compare.py`, and `DGE_comprehensive.py`.
    """
    text = str(value).strip()
    text = re.sub(r"[^\w.-]+", "_", text)
    text = re.sub(r"_+", "_", text)
    return text.strip("_.")


def make_checkpoint_logger(checkpoint_file):
    """
    Create a closure that prints timestamped progress messages and durably
    appends them to `checkpoint_file` without relying on module-level globals.
    """
    ckpt_path = Path(checkpoint_file)

    def _log(message):
        """Print a timestamped checkpoint message and fsync it to `checkpoint_file`."""
        timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        entry = f"[{timestamp}] {message}\n"
        print(entry.strip(), flush=True)
        ckpt_path.parent.mkdir(parents=True, exist_ok=True)
        with open(ckpt_path, "a", encoding="utf-8") as handle:
            handle.write(entry)
            handle.flush()
            os.fsync(handle.fileno())

    return _log


def _load_scanpy():
    """Lazily import Scanpy so lightweight helper/report tests stay fast."""
    import scanpy as sc
    return sc


def collect_python_environment():
    """Record Python version and key scientific package versions for provenance."""
    pkgs = ["numpy", "pandas", "scipy", "scanpy", "anndata", "matplotlib", "seaborn", "rpy2"]
    versions = {}
    for pkg in pkgs:
        try:
            versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            versions[pkg] = None
    return {
        "python_version": sys.version.split()[0],
        "packages": versions,
    }


# ---------------------------------------------------------------------------
# CLI argument parsing
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    """
    Parse and validate command-line options for canonical Bioconductor `miloR`
    differential abundance analysis and interactive HTML report generation.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Perform single-cell differential abundance (DA) analysis on an "
            "annotated .h5ad file using canonical Bioconductor miloR and "
            "generate static summaries/plots plus an interactive HTML report."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    # Input & output paths
    parser.add_argument(
        "--project_dir",
        type=str,
        default=None,
        help=(
            "Project root directory. Outputs are written under "
            "<project_dir>/scribble/DA/<analysis_name>/ unless --outdir is set."
        ),
    )
    parser.add_argument(
        "--outdir",
        type=str,
        default=None,
        help=(
            "Explicit output directory override. If omitted, defaults to "
            "<project_dir>/scribble/DA/<analysis_name>/."
        ),
    )
    parser.add_argument(
        "--input_file",
        type=str,
        default=None,
        help="Path to the input annotated Scanpy .h5ad file.",
    )
    parser.add_argument(
        "--annotation",
        type=str,
        required=True,
        help="Cell-type or cluster column in adata.obs used to annotate Milo neighbourhoods.",
    )
    parser.add_argument(
        "--analysis_name",
        type=str,
        required=True,
        help="Unique descriptive identifier for this Milo differential abundance run.",
    )
    parser.add_argument(
        "--html_output",
        type=str,
        default=None,
        help=(
            "Optional explicit path for the interactive HTML report. Defaults "
            "to <outdir>/<analysis_safe>_<annotation_safe>_DA_report.html."
        ),
    )
    parser.add_argument(
        "--report_only",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "Rebuild only the interactive HTML report from an existing DA.py "
            "output directory without re-running R/miloR."
        ),
    )

    # Experimental design & contrast
    parser.add_argument(
        "--samples",
        nargs="+",
        default=None,
        help=(
            "Optional space-separated subset of sample IDs (in adata.obs['sample']) "
            "to include. When omitted, all samples carrying the two contrast levels are used."
        ),
    )
    parser.add_argument(
        "--formula",
        type=str,
        default=None,
        help="R/Milo design formula over sample-level covariates, e.g. '~ donor + treatment' or '~ treatment'.",
    )
    parser.add_argument(
        "--contrast",
        nargs=3,
        default=None,
        metavar=("VARIABLE", "TEST_LEVEL", "REFERENCE_LEVEL"),
        help=(
            "Contrast specification: VARIABLE TEST_LEVEL REFERENCE_LEVEL "
            "(e.g. --contrast treatment IL17A veh). Positive logFC always "
            "indicates higher neighbourhood abundance in TEST_LEVEL vs REFERENCE_LEVEL."
        ),
    )
    parser.add_argument(
        "--categorical_covariates",
        nargs="+",
        default=None,
        help=(
            "Optional list of formula covariates to force as categorical factors "
            "(useful for integer-encoded batch or donor IDs)."
        ),
    )
    parser.add_argument(
        "--continuous_covariates",
        nargs="+",
        default=None,
        help="Optional list of numeric formula covariates to treat as continuous slopes.",
    )
    parser.add_argument(
        "--model_contrasts",
        type=str,
        default=None,
        help=(
            "Optional explicit limma::makeContrasts string forwarded to "
            "miloR::testNhoods for non-standard interaction models. Leave unset "
            "for standard additive designs (exact TEST vs REFERENCE is enforced automatically)."
        ),
    )

    # Milo graph & statistical parameters
    parser.add_argument(
        "--embedding",
        type=str,
        default=None,
        help=(
            "Latent representation key in adata.obsm used by miloR::buildGraph, "
            "makeNhoods, and calcNhoodDistance (e.g. X_pca_harmony, X_scVI, X_pca)."
        ),
    )
    parser.add_argument(
        "--basis",
        type=str,
        default="X_umap",
        help="2D embedding key in adata.obsm used to position neighbourhoods on graph plots.",
    )
    parser.add_argument(
        "--npcs",
        type=int,
        default=30,
        help=(
            "Number of reduced dimensions (d) used from --embedding. Automatically "
            "clamped if --embedding has fewer columns."
        ),
    )
    parser.add_argument(
        "--neighbors",
        type=int,
        default=30,
        help="Number of nearest neighbours (k) for miloR::buildGraph and makeNhoods.",
    )
    parser.add_argument(
        "--nhood_prop",
        type=float,
        default=0.1,
        help="Proportion of cells (0 < prop <= 1) sampled as initial neighbourhood index seeds in miloR::makeNhoods.",
    )
    parser.add_argument(
        "--refinement_scheme",
        choices=["reduced_dim", "graph"],
        default="reduced_dim",
        help=(
            "Index-cell refinement strategy in miloR::makeNhoods ('reduced_dim' "
            "is classic Milo refinement; 'graph' uses graph-only refinement in miloR >= 1.6)."
        ),
    )
    parser.add_argument(
        "--fdr_weighting",
        choices=["k-distance", "graph-overlap", "none"],
        default="k-distance",
        help="Spatial FDR weighting scheme passed to miloR::testNhoods.",
    )
    parser.add_argument(
        "--norm_method",
        choices=["TMM", "RLE", "logMS"],
        default="TMM",
        help="Sample count normalization method in miloR::testNhoods ('TMM', 'RLE', or 'logMS').",
    )
    parser.add_argument(
        "--min_annotation_frac",
        type=float,
        default=0.7,
        help=(
            "Minimum fraction of cells in a neighbourhood required to share the "
            "majority annotation label; neighbourhoods below this purity are labeled 'Mixed'."
        ),
    )

    # Reporting & export thresholds
    parser.add_argument(
        "--fdr_threshold",
        type=float,
        default=0.05,
        help="SpatialFDR threshold used for significant neighbourhood exports and initial HTML filters.",
    )
    parser.add_argument(
        "--nominal_p_threshold",
        type=float,
        default=0.05,
        help="Unadjusted PValue threshold used for exploratory/nominal neighbourhood summaries and plots.",
    )
    parser.add_argument(
        "--min_abs_logFC",
        type=float,
        default=0.5,
        help="Minimum absolute neighbourhood logFC required for significant/nominal exports and plots.",
    )
    parser.add_argument(
        "--random_seed",
        type=int,
        default=0,
        help="Integer random seed applied in both Python and R (prior to miloR::makeNhoods).",
    )

    # R execution & backward-compatibility options
    parser.add_argument(
        "--r_backend",
        choices=["auto", "rscript", "rpy2"],
        default="auto",
        help=(
            "How to invoke Bioconductor miloR: 'rscript' runs an isolated Rscript "
            "subprocess (avoiding embedded-R SLURM shutdown hangs), 'rpy2' uses "
            "in-process rpy2, and 'auto' prefers Rscript with rpy2 fallback."
        ),
    )
    parser.add_argument(
        "--rscript_bin",
        type=str,
        default=None,
        help="Optional explicit path to the Rscript executable when --r_backend uses rscript.",
    )
    parser.add_argument(
        "--save_rds",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Save the fitted Bioconductor Milo S4 object to <outdir>/<annotation_safe>_milo.rds.",
    )
    parser.add_argument(
        "--solver",
        choices=["edger", "milor", "pydeseq2"],
        default="edger",
        help=(
            "Deprecated compatibility flag retained for older SLURM scripts. "
            "Canonical Bioconductor miloR always fits an edgeR quasi-likelihood NB-GLM."
        ),
    )

    args = parser.parse_args(argv)

    if not args.outdir and not args.project_dir:
        parser.error("Provide either --project_dir or --outdir.")

    if not args.report_only:
        missing = [
            flag
            for flag, val in (
                ("--input_file", args.input_file),
                ("--formula", args.formula),
                ("--contrast", args.contrast),
                ("--embedding", args.embedding),
            )
            if not val
        ]
        if missing:
            parser.error(
                f"The following arguments are required unless --report_only is set: {', '.join(missing)}"
            )
        if not (0.0 < args.nhood_prop <= 1.0):
            parser.error("--nhood_prop must satisfy 0 < nhood_prop <= 1.")
        if args.neighbors < 2:
            parser.error("--neighbors (k) must be >= 2.")
        if args.npcs < 2:
            parser.error("--npcs (d) must be >= 2.")
        if not (0.0 <= args.min_annotation_frac <= 1.0):
            parser.error("--min_annotation_frac must be between 0 and 1.")

    if args.solver == "pydeseq2":
        warnings.warn(
            "--solver pydeseq2 is deprecated and ignored: DA.py now uses canonical "
            "Bioconductor miloR (edgeR quasi-likelihood negative-binomial GLM).",
            DeprecationWarning,
            stacklevel=2,
        )

    return args


# ---------------------------------------------------------------------------
# Formula parsing, contrast ordering, and full-rank design-matrix validation
# ---------------------------------------------------------------------------

_FORMULA_RESERVED_TOKENS = {
    "C",
    "I",
    "factor",
    "as",
    "numeric",
    "character",
    "scale",
    "log",
    "log1p",
    "poly",
    "ns",
    "bs",
}


def get_formula_variables(formula):
    """
    Extract model covariate names referenced in an R / Formulaic design formula.

    Why:
        Stripping wrapper function tokens (`C(...)`, `factor(...)`, `I(...)`)
        prevents formula helpers from being mistaken for missing `adata.obs`
        columns while ensuring every true covariate is validated at sample level.
    """
    cleaned = re.sub(r"\bas\.factor\b|\bas\.numeric\b|\bas\.character\b", " ", str(formula))
    tokens = re.findall(r"\b[A-Za-z_]\w*\b", cleaned)
    return {tok for tok in tokens if tok not in _FORMULA_RESERVED_TOKENS}


def normalize_formula_for_milor(formula, contrast_variable, has_custom_contrasts=False):
    """
    Translate Pythonic `C(col)` wrappers into R syntax and, for standard
    additive formulas, place `contrast_variable` last while ensuring an
    intercept form so `miloR::testNhoods` tests the exact `TEST vs REFERENCE`
    coefficient.

    Why:
        In `miloR::testNhoods` (when `model.contrasts = NULL`), Milo tests the
        final column (`ncol(model)`) of `stats::model.matrix(design, design.df)`.
        If a user writes `~ treatment + donor`, `treatment` would not be the
        last column and Milo would silently test a `donor` dummy instead!
        Reordering additive main-effect terms to `~ donor + treatment` preserves
        the exact same linear column space and GLM fit while placing the
        2-level `contrast_variable` (`levels = c(REF, TEST)`) in the final
        column, working even when `TEST` or `REF` contains hyphens or digits
        that break `limma::makeContrasts`.
    """
    raw = str(formula).strip()
    if not raw.startswith("~"):
        raw = "~ " + raw

    # Unwrap Pythonic C(var) -> var (R factor conversion is handled explicitly on design_df)
    rhs = re.sub(r"\bC\(\s*([A-Za-z_]\w*)\s*\)", r"\1", raw[1:].strip())

    if has_custom_contrasts:
        return "~ " + rhs

    # Check if RHS is a pure additive sum of simple variable names (optionally with 0 / 1)
    raw_terms = [t.strip() for t in rhs.split("+") if t.strip()]
    simple_ident = re.compile(r"^[A-Za-z_]\w*$")
    is_pure_additive = all(
        t in {"0", "1"} or simple_ident.match(t)
        for t in raw_terms
    )
    if not is_pure_additive:
        # Interaction or spline formula: keep user term order intact; R runner
        # will verify the final column or require --model_contrasts.
        return "~ " + rhs

    covar_terms = [t for t in raw_terms if t not in {"0", "1"}]
    other_terms = [t for t in covar_terms if t != contrast_variable]
    ordered = other_terms + ([contrast_variable] if contrast_variable in covar_terms else [])
    return "~ " + " + ".join(ordered)


def resolve_covariate_types(
    sample_design,
    formula_variables,
    contrast_variable,
    categorical_covariates=None,
    continuous_covariates=None,
):
    """
    Partition `formula_variables` into `(categorical_cols, continuous_cols)`
    with explicit protection against integer-encoded batch/donor covariates.

    Why:
        Donors, batches, and plates are frequently numbered `1, 2, 3` in CSV/h5ad
        metadata. Treating integer donor IDs as a 1-df continuous slope instead
        of a blocking factor invalidates paired variance estimation. Known
        grouping identifiers (`donor`, `sample`, `batch`, `patient`, `subject`,
        `sex`, plus `contrast_variable`) default to categorical unless the user
        explicitly lists them in `--continuous_covariates`.
    """
    cat_explicit = set(categorical_covariates or [])
    cont_explicit = set(continuous_covariates or [])
    overlap = cat_explicit & cont_explicit
    if overlap:
        raise ValueError(
            f"Covariates cannot be both categorical and continuous: {sorted(overlap)}"
        )
    if contrast_variable in cont_explicit:
        raise ValueError(
            f"Contrast variable '{contrast_variable}' cannot be listed in --continuous_covariates."
        )

    known_categorical_names = {
        "donor",
        "sample",
        "batch",
        "patient",
        "subject",
        "individual",
        "replicate",
        "sex",
        "gender",
        "plate",
        "lane",
        "pool",
        "site",
        "region",
    }

    categorical_cols = set()
    continuous_cols = set()

    for col in sorted(formula_variables):
        if col not in sample_design.columns:
            raise ValueError(f"Formula variable '{col}' is missing from sample_design.")
        series = sample_design[col]
        if col == contrast_variable or col in cat_explicit:
            categorical_cols.add(col)
        elif col in cont_explicit:
            if not pd.api.types.is_numeric_dtype(series):
                raise ValueError(
                    f"Covariate '{col}' was specified in --continuous_covariates "
                    f"but has non-numeric dtype '{series.dtype}'."
                )
            continuous_cols.add(col)
        elif (
            pd.api.types.is_numeric_dtype(series)
            and not pd.api.types.is_bool_dtype(series)
            and col.lower() not in known_categorical_names
        ):
            continuous_cols.add(col)
        else:
            categorical_cols.add(col)

    return sorted(categorical_cols), sorted(continuous_cols)


def build_python_validation_design_matrix(
    sample_design,
    ordered_covariates,
    contrast_variable,
    contrast_test,
    contrast_reference,
    categorical_cols,
    continuous_cols,
):
    """
    Construct a treatment-coded numeric design matrix in pure NumPy/Pandas to
    validate column rank and residual degrees of freedom before invoking R.

    Why:
        Validating full column rank AND `n_samples > n_params` (residual df >= 1)
        in Python fails fast before spending minutes building kNN graphs on
        large atlases, without requiring an external `patsy` dependency.
    """
    n = len(sample_design)
    cols = {"Intercept": np.ones(n, dtype=float)}
    cat_set = set(categorical_cols)

    for col in ordered_covariates:
        s = sample_design[col]
        if col == contrast_variable:
            vals = s.astype(str).to_numpy()
            cols[f"{col}[T.{contrast_test}]"] = (vals == str(contrast_test)).astype(float)
        elif col in cat_set:
            levels = sorted(s.astype(str).unique().tolist())
            if len(levels) < 2:
                raise ValueError(
                    f"Categorical formula variable '{col}' has only 1 unique level "
                    f"({levels}) across retained samples and is collinear with the intercept."
                )
            for lv in levels[1:]:
                cols[f"{col}[T.{lv}]"] = (s.astype(str).to_numpy() == lv).astype(float)
        elif col in continuous_cols:
            arr = pd.to_numeric(s, errors="coerce").to_numpy(dtype=float)
            if not np.all(np.isfinite(arr)):
                raise ValueError(f"Continuous covariate '{col}' contains non-finite values.")
            if np.nanstd(arr) == 0.0:
                raise ValueError(f"Continuous covariate '{col}' has zero variance across samples.")
            cols[col] = arr

    df_mat = pd.DataFrame(cols, index=sample_design["sample"].astype(str))
    rank = int(np.linalg.matrix_rank(df_mat.to_numpy(dtype=float)))
    n_samples, n_params = df_mat.shape

    if rank < n_params:
        raise ValueError(
            f"Design matrix is rank-deficient (rank {rank} < {n_params} parameters across "
            f"{n_samples} samples). Check for confounded covariates (e.g., donor nested "
            f"within {contrast_variable}). Columns: {list(df_mat.columns)}"
        )
    if n_samples <= n_params:
        raise ValueError(
            f"Design matrix leaves 0 residual degrees of freedom ({n_samples} samples for "
            f"{n_params} model parameters). edgeR dispersion estimation in miloR::testNhoods "
            "requires biological replication (n_samples > n_parameters)."
        )

    return df_mat


def resolve_obsm_key(adata, requested_key, role_label, fallback_key=None):
    """
    Resolve an `adata.obsm` key forgivingly (accepting both `'X_umap'` and
    `'umap'`) and verify finite numeric values upfront.
    """
    candidates = [requested_key]
    if not str(requested_key).startswith("X_"):
        candidates.append(f"X_{requested_key}")
    else:
        candidates.append(str(requested_key)[2:])

    for key in candidates:
        if key in adata.obsm:
            arr = np.asarray(adata.obsm[key], dtype=float)
            if arr.ndim != 2 or arr.shape[1] < 2:
                raise ValueError(
                    f"{role_label} '{key}' in adata.obsm must be a 2D array with >= 2 columns; "
                    f"got shape {arr.shape}."
                )
            if not np.all(np.isfinite(arr)):
                raise ValueError(f"{role_label} '{key}' in adata.obsm contains NaN or Inf values.")
            return key, arr

    if fallback_key is not None and fallback_key in adata.obsm:
        warnings.warn(
            f"{role_label} '{requested_key}' not found in adata.obsm "
            f"(available: {list(adata.obsm.keys())}); falling back to first 2 dims of '{fallback_key}'.",
            RuntimeWarning,
            stacklevel=2,
        )
        arr = np.asarray(adata.obsm[fallback_key][:, :2], dtype=float)
        return fallback_key, arr

    raise KeyError(
        f"{role_label} '{requested_key}' not found in adata.obsm. "
        f"Available obsm keys: {list(adata.obsm.keys())}"
    )


# ---------------------------------------------------------------------------
# Canonical Bioconductor `miloR` R script generator & execution backends
# ---------------------------------------------------------------------------

def _r_str(val):
    """Safely encode a Python string or None as a base-R literal."""
    if val is None:
        return "NULL"
    return json.dumps(str(val))


def _r_str_vec(items):
    """Encode a Python list of strings as a base-R `c(...)` character vector."""
    if not items:
        return "character(0)"
    return "c(" + ", ".join(_r_str(x) for x in items) + ")"


def build_milor_r_script(cfg):
    """
    Generate a self-contained, dependency-minimal R script that executes the
    canonical Bioconductor `miloR` differential abundance workflow.

    Why:
        - Uses a 1-row sparse placeholder assay in `SingleCellExperiment` so the
          full gene expression matrix is never duplicated in R memory.
        - Explicitly orders `contrast_var` factor levels as `c(REF, TEST)` and
          verifies the tested design-matrix column so `logFC` sign inversions or
          wrong-column tests are impossible.
        - Re-indexes `da_res`, `nhoodSizes`, and `nhoodIndex` strictly by
          `da_res$Nhood` (`1..K`) because `miloR::testNhoods` internally calls
          `edgeR::topTags()`, which returns rows sorted by p-value rather than
          `1..K` neighbourhood index order.
    """
    save_rds_line = (
        f"saveRDS(milo_obj, file = {_r_str(cfg['rds_path'])})"
        if cfg.get("rds_path")
        else "# RDS export disabled"
    )

    return f"""
# Auto-generated by scripts/DA.py — Canonical Bioconductor miloR workflow
options(stringsAsFactors = FALSE)

required_pkgs <- c("miloR", "SingleCellExperiment", "SummarizedExperiment", "S4Vectors", "Matrix", "igraph", "edgeR")
for (pkg in required_pkgs) {{
    if (!requireNamespace(pkg, quietly = TRUE)) {{
        stop(sprintf(
            "Required R/Bioconductor package '%s' is not installed in this R environment. Install via BiocManager::install('miloR').",
            pkg
        ), call. = FALSE)
    }}
}}

set.seed({int(cfg['random_seed'])}L)

n_cells <- {int(cfg['n_cells'])}L
d_eff <- {int(cfg['d_eff'])}L
k_val <- {int(cfg['neighbors'])}L
prop_val <- {float(cfg['nhood_prop'])}
refinement_scheme <- {_r_str(cfg['refinement_scheme'])}
fdr_weighting <- {_r_str(cfg['fdr_weighting'])}
norm_method <- {_r_str(cfg['norm_method'])}
formula_str <- {_r_str(cfg['r_formula'])}
contrast_var <- {_r_str(cfg['contrast_variable'])}
contrast_test <- {_r_str(cfg['contrast_test'])}
contrast_ref <- {_r_str(cfg['contrast_reference'])}
model_contrasts <- {_r_str(cfg['model_contrasts'])}
annotation_col <- {_r_str(cfg['annotation'])}
min_annot_frac <- {float(cfg['min_annotation_frac'])}
cat_cols <- {_r_str_vec(cfg['categorical_cols'])}
cont_cols <- {_r_str_vec(cfg['continuous_cols'])}

# 1. Load cell metadata, sample design, and column-major float64 embedding
obs_df <- utils::read.csv({_r_str(cfg['obs_csv'])}, check.names = FALSE, colClasses = "character")
cell_ids <- obs_df[["__cell_id__"]]
obs_df[["__cell_id__"]] <- NULL
rownames(obs_df) <- cell_ids

raw_vec <- readBin({_r_str(cfg['emb_bin'])}, what = "double", n = n_cells * d_eff, size = 8L, endian = "little")
if (length(raw_vec) != n_cells * d_eff) {{
    stop(sprintf("Embedding binary size mismatch: expected %d doubles, got %d", n_cells * d_eff, length(raw_vec)), call. = FALSE)
}}
emb_mat <- matrix(raw_vec, nrow = n_cells, ncol = d_eff)
rownames(emb_mat) <- cell_ids
colnames(emb_mat) <- paste0("DIM_", seq_len(d_eff))

# Helper to inspect concrete S4 method formals on Milo objects rather than the
# S4 generic stub (whose formals are often just `x, ...`)
milo_formals <- function(fn) {{
    m <- tryCatch(methods::selectMethod(fn, "Milo"), error = function(e) NULL)
    if (is.null(m)) return(names(formals(fn)))
    names(formals(m@.Data))
}}

# 2. Construct lightweight SingleCellExperiment -> Milo object
# Store the user's latent embedding (--embedding) under the canonical "PCA"
# reducedDim slot expected by default across all miloR S4 methods.
dummy_assay <- Matrix::sparseMatrix(
    i = integer(0), j = integer(0), x = numeric(0),
    dims = c(1L, n_cells),
    dimnames = list("placeholder_feature", cell_ids)
)
sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(logcounts = dummy_assay),
    colData = S4Vectors::DataFrame(obs_df, row.names = cell_ids),
    reducedDims = S4Vectors::SimpleList(PCA = emb_mat)
)
milo_obj <- miloR::Milo(sce)

# 3. Build kNN graph, sample & refine neighbourhoods, and count cells per sample
message(sprintf("[miloR] Building kNN graph (k=%d, d=%d)...", k_val, d_eff))
milo_obj <- miloR::buildGraph(milo_obj, k = k_val, d = d_eff, reduced.dim = "PCA")

message(sprintf("[miloR] Sampling & refining neighbourhoods (prop=%.3f, scheme=%s)...", prop_val, refinement_scheme))
set.seed({int(cfg['random_seed'])}L)
make_args <- list(
    x = milo_obj,
    prop = prop_val,
    k = k_val,
    d = d_eff,
    refined = TRUE,
    reduced_dims = "PCA"
)
if ("refinement_scheme" %in% milo_formals(miloR::makeNhoods)) {{
    make_args$refinement_scheme <- refinement_scheme
}}
milo_obj <- do.call(miloR::makeNhoods, make_args)

message("[miloR] Counting cells per neighbourhood x sample...")
milo_obj <- miloR::countCells(
    milo_obj,
    meta.data = as.data.frame(SummarizedExperiment::colData(milo_obj)),
    samples = "sample"
)

if (identical(fdr_weighting, "k-distance")) {{
    message("[miloR] Computing within/between-neighbourhood distances for k-distance SpatialFDR...")
    milo_obj <- miloR::calcNhoodDistance(milo_obj, d = d_eff, reduced.dim = "PCA")
}}

# 4. Prepare sample-level design table aligned to colnames(nhoodCounts(milo_obj))
design_df <- utils::read.csv({_r_str(cfg['design_csv'])}, check.names = FALSE, colClasses = "character")
rownames(design_df) <- design_df[["sample"]]
nh_counts <- miloR::nhoodCounts(milo_obj)
if (!all(colnames(nh_counts) %in% rownames(design_df))) {{
    missing_s <- setdiff(colnames(nh_counts), rownames(design_df))
    stop(sprintf("Sample(s) in nhoodCounts missing from sample_design: %s", paste(missing_s, collapse = ", ")), call. = FALSE)
}}
design_df <- design_df[colnames(nh_counts), , drop = FALSE]

for (col in cat_cols) {{
    if (col %in% colnames(design_df)) {{
        if (identical(col, contrast_var)) {{
            # Pin REFERENCE first and TEST second so coef > 0 always means TEST > REFERENCE
            design_df[[col]] <- factor(as.character(design_df[[col]]), levels = c(contrast_ref, contrast_test))
        }} else {{
            design_df[[col]] <- factor(as.character(design_df[[col]]))
        }}
    }}
}}
for (col in cont_cols) {{
    if (col %in% colnames(design_df)) {{
        design_df[[col]] <- as.numeric(design_df[[col]])
    }}
}}

design_formula <- stats::as.formula(formula_str)
design_mat <- stats::model.matrix(design_formula, data = design_df)
if (qr(design_mat)$rank < ncol(design_mat)) {{
    stop(sprintf("R design matrix is rank-deficient (rank %d < %d columns).", qr(design_mat)$rank, ncol(design_mat)), call. = FALSE)
}}
if (nrow(design_mat) <= ncol(design_mat)) {{
    stop(sprintf("R design matrix has 0 residual df (%d samples vs %d parameters).", nrow(design_mat), ncol(design_mat)), call. = FALSE)
}}

expected_coef <- paste0(contrast_var, contrast_test)
last_coef <- tail(colnames(design_mat), 1L)
if (is.null(model_contrasts) && !identical(last_coef, expected_coef)) {{
    stop(sprintf(
        "Final column of R design matrix is '%s' instead of expected contrast '%s' (all columns: %s). Supply --model_contrasts explicitly for interaction designs.",
        last_coef, expected_coef, paste(colnames(design_mat), collapse = ", ")
    ), call. = FALSE)
}}

# 5. Run quasi-likelihood NB-GLM differential abundance test
message(sprintf("[miloR] Running testNhoods (formula=%s, norm=%s, fdr.weighting=%s)...", formula_str, norm_method, fdr_weighting))
test_args <- list(
    x = milo_obj,
    design = design_formula,
    design.df = design_df,
    fdr.weighting = fdr_weighting,
    norm.method = norm_method
)
if ("reduced.dim" %in% milo_formals(miloR::testNhoods)) {{
    test_args$reduced.dim <- "PCA"
}}
if (!is.null(model_contrasts)) {{
    test_args$model.contrasts <- model_contrasts
}}
da_res <- do.call(miloR::testNhoods, test_args)

# 6. Annotate neighbourhoods (canonical miloR::annotateNhoods + custom purity cutoff)
da_res <- miloR::annotateNhoods(milo_obj, da_res, coldata_col = annotation_col)

# Re-order strictly by Nhood (1..K) so sizes, index cells, counts, and edges align 1:1
da_res <- da_res[order(as.integer(da_res$Nhood)), , drop = FALSE]
nh_mat <- miloR::nhoods(milo_obj)
n_nhoods <- ncol(nh_mat)
nh_ids <- as.integer(da_res$Nhood)

# Compute exact majority label and purity fraction directly from nhoods(milo_obj)
# so custom --min_annotation_frac is respected and plurality label is always preserved
anno_vec <- as.character(SummarizedExperiment::colData(milo_obj)[[annotation_col]])
anno_levels <- sort(unique(anno_vec))
anno_ind <- Matrix::sparseMatrix(
    i = seq_len(n_cells),
    j = match(anno_vec, anno_levels),
    x = 1.0,
    dims = c(n_cells, length(anno_levels))
)
# (n_nhoods x n_levels) count table of cell annotations per neighbourhood
nh_anno_counts <- as.matrix(Matrix::crossprod(nh_mat, anno_ind))
nh_totals <- rowSums(nh_anno_counts)
max_idx <- max.col(nh_anno_counts, ties.method = "first")
majority_label <- anno_levels[max_idx]
majority_frac <- ifelse(nh_totals > 0, nh_anno_counts[cbind(seq_len(n_nhoods), max_idx)] / nh_totals, 0.0)
assigned_label <- ifelse(majority_frac >= min_annot_frac, majority_label, "Mixed")

idx_raw <- unlist(miloR::nhoodIndex(milo_obj), use.names = FALSE)
nh_sizes <- as.integer(Matrix::colSums(nh_mat))

out_df <- data.frame(
    Nhood = nh_ids,
    index_cell_idx = as.integer(idx_raw[nh_ids]),
    index_cell = cell_ids[as.integer(idx_raw[nh_ids])],
    Nhood_size = nh_sizes[nh_ids],
    logFC = as.numeric(da_res$logFC),
    logCPM = as.numeric(da_res$logCPM),
    F = if ("F" %in% colnames(da_res)) as.numeric(da_res$F) else NA_real_,
    PValue = as.numeric(da_res$PValue),
    FDR = if ("FDR" %in% colnames(da_res)) as.numeric(da_res$FDR) else stats::p.adjust(da_res$PValue, method = "BH"),
    SpatialFDR = as.numeric(da_res$SpatialFDR),
    nhood_annotation = assigned_label[nh_ids],
    nhood_annotation_majority = majority_label[nh_ids],
    nhood_annotation_frac = as.numeric(majority_frac[nh_ids]),
    stringsAsFactors = FALSE
)
utils::write.csv(out_df, file = {_r_str(cfg['out_results_csv'])}, row.names = FALSE)

# 7. Export neighbourhood x sample count matrix (rows ordered 1..K)
nh_counts_mat <- as.matrix(nh_counts)
nh_counts_df <- data.frame(Nhood = seq_len(nrow(nh_counts_mat)), nh_counts_mat, check.names = FALSE)
utils::write.csv(nh_counts_df, file = {_r_str(cfg['out_counts_csv'])}, row.names = FALSE)

# 8. Export shared-cell overlap graph edges (upper triangle i < j with overlap >= 1)
overlap_mat <- Matrix::crossprod(nh_mat)
ov_summary <- Matrix::summary(overlap_mat)
ov_edges <- ov_summary[ov_summary$i < ov_summary$j & ov_summary$x >= 1, , drop = FALSE]
edges_df <- data.frame(
    from_nhood = as.integer(ov_edges$i),
    to_nhood = as.integer(ov_edges$j),
    overlap = as.integer(ov_edges$x)
)
utils::write.csv(edges_df, file = {_r_str(cfg['out_edges_csv'])}, row.names = FALSE)

# 9. Record R & Bioconductor package versions (and optionally save Milo RDS)
ver_df <- data.frame(
    component = c("R", "miloR", "edgeR", "SingleCellExperiment"),
    version = c(
        paste(R.version$major, R.version$minor, sep = "."),
        as.character(utils::packageVersion("miloR")),
        as.character(utils::packageVersion("edgeR")),
        as.character(utils::packageVersion("SingleCellExperiment"))
    ),
    stringsAsFactors = FALSE
)
utils::write.csv(ver_df, file = {_r_str(cfg['out_versions_csv'])}, row.names = FALSE)
{save_rds_line}
message("[miloR] Completed successfully.")
"""


def resolve_rscript_binary(explicit_rscript=None):
    """
    Locate a working `Rscript` binary, checking `--rscript_bin`, the active
    Python/conda prefix (`<sys.exec_prefix>/bin/Rscript`), `$R_HOME/bin/Rscript`,
    and `$PATH` without clobbering `os.environ['R_HOME']` globally.
    """
    if explicit_rscript:
        p = Path(explicit_rscript)
        if p.is_file():
            return str(p)
        found = shutil.which(explicit_rscript)
        if found:
            return found
        raise FileNotFoundError(f"--rscript_bin '{explicit_rscript}' not found.")

    candidates = [Path(sys.exec_prefix) / "bin" / "Rscript"]
    if os.environ.get("R_HOME"):
        candidates.append(Path(os.environ["R_HOME"]) / "bin" / "Rscript")

    for cand in candidates:
        if cand.is_file():
            return str(cand)

    which_r = shutil.which("Rscript")
    return which_r


def _load_rpy2():
    """
    Lazily configure `R_HOME` (only when unset and `<sys.exec_prefix>/lib/R`
    exists) and import `rpy2.robjects` for `--r_backend rpy2` execution.
    """
    if "R_HOME" not in os.environ:
        cand = Path(sys.exec_prefix) / "lib" / "R"
        if cand.is_dir():
            os.environ["R_HOME"] = str(cand)
    try:
        import rpy2.robjects as ro
    except ImportError as exc:
        raise ImportError(
            "Could not locate Rscript or import rpy2 to run Bioconductor miloR. "
            "Ensure R with Bioconductor 'miloR' is installed (and on PATH or via --rscript_bin / rpy2)."
        ) from exc
    return ro


def run_milor_backend(
    obs_df,
    sample_design,
    emb_array,
    basis_array,
    r_formula,
    contrast_variable,
    contrast_test,
    contrast_reference,
    categorical_cols,
    continuous_cols,
    annotation_col,
    neighbors=30,
    nhood_prop=0.1,
    refinement_scheme="reduced_dim",
    fdr_weighting="k-distance",
    norm_method="TMM",
    min_annotation_frac=0.7,
    model_contrasts=None,
    random_seed=0,
    r_backend="auto",
    rscript_bin=None,
    rds_path=None,
):
    """
    Execute the canonical Bioconductor `miloR` pipeline on `(obs_df, emb_array)`
    using either an isolated `Rscript` subprocess (preferred, prevents SLURM
    embedded-R shutdown hangs) or `rpy2`, returning harmonized pandas DataFrames.
    """
    n_cells, d_eff = emb_array.shape

    with tempfile.TemporaryDirectory(prefix="scribble_milor_") as tmp_str:
        tmp = Path(tmp_str)
        obs_csv = tmp / "obs.csv"
        design_csv = tmp / "sample_design.csv"
        emb_bin = tmp / "embedding.bin"
        out_results_csv = tmp / "nhood_results.csv"
        out_counts_csv = tmp / "nhood_counts.csv"
        out_edges_csv = tmp / "nhood_edges.csv"
        out_versions_csv = tmp / "r_versions.csv"
        r_script_file = tmp / "run_milor.R"

        # Serialize minimal cell metadata & Fortran-ordered float64 embedding
        obs_export = obs_df.copy()
        obs_export.insert(0, "__cell_id__", obs_df.index.astype(str))
        obs_export.to_csv(obs_csv, index=False)
        sample_design.to_csv(design_csv, index=False)
        # IMPORTANT: ndarray.tobytes() defaults to order="C" even on F-contiguous
        # arrays; pass order="F" explicitly so R's column-major matrix() matches bit-for-bit.
        emb_bin.write_bytes(np.asarray(emb_array, dtype="<f8").tobytes(order="F"))

        cfg = {
            "random_seed": int(random_seed),
            "n_cells": int(n_cells),
            "d_eff": int(d_eff),
            "neighbors": int(neighbors),
            "nhood_prop": float(nhood_prop),
            "refinement_scheme": refinement_scheme,
            "fdr_weighting": fdr_weighting,
            "norm_method": norm_method,
            "r_formula": r_formula,
            "contrast_variable": contrast_variable,
            "contrast_test": contrast_test,
            "contrast_reference": contrast_reference,
            "model_contrasts": model_contrasts,
            "annotation": annotation_col,
            "min_annotation_frac": float(min_annotation_frac),
            "categorical_cols": list(categorical_cols),
            "continuous_cols": list(continuous_cols),
            "obs_csv": str(obs_csv),
            "design_csv": str(design_csv),
            "emb_bin": str(emb_bin),
            "out_results_csv": str(out_results_csv),
            "out_counts_csv": str(out_counts_csv),
            "out_edges_csv": str(out_edges_csv),
            "out_versions_csv": str(out_versions_csv),
            "rds_path": str(rds_path) if rds_path else None,
        }
        r_code = build_milor_r_script(cfg)
        r_script_file.write_text(r_code, encoding="utf-8")

        resolved_rscript = None
        if r_backend in ("auto", "rscript"):
            try:
                resolved_rscript = resolve_rscript_binary(rscript_bin)
            except FileNotFoundError:
                if r_backend == "rscript":
                    raise

        if resolved_rscript and r_backend in ("auto", "rscript"):
            env = os.environ.copy()
            # Ensure conda R_HOME doesn't conflict with chosen Rscript if unset
            proc = subprocess.run(
                [resolved_rscript, "--vanilla", str(r_script_file)],
                env=env,
                capture_output=True,
                text=True,
            )
            if proc.stdout:
                print(proc.stdout.rstrip(), flush=True)
            if proc.stderr:
                print(proc.stderr.rstrip(), flush=True)
            if proc.returncode != 0:
                raise RuntimeError(
                    f"Bioconductor miloR Rscript failed (exit code {proc.returncode}).\n"
                    f"STDERR:\n{proc.stderr}"
                )
            backend_used = f"rscript ({resolved_rscript})"
        else:
            ro = _load_rpy2()
            env_name = ".__scribble_milor_env__"
            try:
                ro.r(f"{env_name} <- new.env(parent = globalenv())")
                ro.r(f"sys.source({_r_str(str(r_script_file))}, envir = {env_name})")
            finally:
                ro.r(
                    f"if (exists('{env_name}', envir = globalenv(), inherits = FALSE)) "
                    f"rm(list = '{env_name}', envir = globalenv())"
                )
            backend_used = "rpy2"

        milo_results = pd.read_csv(out_results_csv)
        nhood_counts = pd.read_csv(out_counts_csv)
        nhood_edges = pd.read_csv(out_edges_csv)
        ver_df = pd.read_csv(out_versions_csv)
        r_versions = dict(zip(ver_df["component"].astype(str), ver_df["version"].astype(str)))

    # Attach 2D visualization coordinates (`x_coord`, `y_coord`) from index_cell_idx (1-based in R)
    idx0 = np.clip(milo_results["index_cell_idx"].to_numpy(dtype=int) - 1, 0, basis_array.shape[0] - 1)
    milo_results["x_coord"] = basis_array[idx0, 0]
    milo_results["y_coord"] = basis_array[idx0, 1]

    return {
        "milo_results": milo_results,
        "nhood_counts": nhood_counts,
        "nhood_edges": nhood_edges,
        "r_versions": r_versions,
        "backend_used": backend_used,
    }


# ---------------------------------------------------------------------------
# Consistent DA result summarization & automated QC diagnostics
# ---------------------------------------------------------------------------

def summarize_da_by_cell_type(
    milo_results,
    fdr_threshold=0.05,
    nominal_p_threshold=0.05,
    min_abs_logFC=0.5,
):
    """
    Build consistent per-annotation DA summary tables (`cell_type_summary` and
    `annotation_pvalue_summary`).

    Why:
        In the previous PertPy version, `significant_neighborhoods.csv` required
        `|logFC| >= min_abs_logFC` while `cell_type_summary.csv` silently omitted
        that filter, causing summary barplots and exported tables to disagree.
        Here `n_significant`, `n_significant_positive`, and
        `n_significant_negative` apply BOTH `SpatialFDR < fdr_threshold` AND
        `|logFC| >= min_abs_logFC`, while `n_spatial_fdr_only` reports the
        unfiltered `SpatialFDR < fdr_threshold` count explicitly.
    """
    if milo_results.empty:
        return pd.DataFrame(), pd.DataFrame()

    df = milo_results.copy()
    lfc = pd.to_numeric(df["logFC"], errors="coerce")
    sfdr = pd.to_numeric(df["SpatialFDR"], errors="coerce")
    pval = pd.to_numeric(df["PValue"], errors="coerce")
    frac = pd.to_numeric(df["nhood_annotation_frac"], errors="coerce")

    df["_sig_fdr_only"] = sfdr < fdr_threshold
    df["_sig"] = (sfdr < fdr_threshold) & (lfc.abs() >= min_abs_logFC)
    df["_sig_pos"] = df["_sig"] & (lfc > 0)
    df["_sig_neg"] = df["_sig"] & (lfc < 0)
    df["_nom"] = (pval < nominal_p_threshold) & (lfc.abs() >= min_abs_logFC)
    df["_nom_pos"] = df["_nom"] & (lfc > 0)
    df["_nom_neg"] = df["_nom"] & (lfc < 0)
    df["_p005"] = pval < 0.05
    df["_p010"] = pval < 0.10

    grouped = df.groupby("nhood_annotation", observed=True)

    cell_type_summary = (
        grouped.agg(
            n_neighborhoods=("Nhood", "size"),
            n_significant=("_sig", "sum"),
            n_significant_positive=("_sig_pos", "sum"),
            n_significant_negative=("_sig_neg", "sum"),
            n_spatial_fdr_only=("_sig_fdr_only", "sum"),
            n_nominal=("_nom", "sum"),
            n_nominal_positive=("_nom_pos", "sum"),
            n_nominal_negative=("_nom_neg", "sum"),
            median_logFC=("logFC", "median"),
            mean_logFC=("logFC", "mean"),
            median_SpatialFDR=("SpatialFDR", "median"),
            mean_annotation_fraction=("nhood_annotation_frac", "mean"),
            median_nhood_size=("Nhood_size", "median"),
        )
        .reset_index()
        .sort_values(["n_significant", "n_neighborhoods"], ascending=[False, False])
    )

    annotation_p_summary = (
        grouped.agg(
            n_neighbourhoods=("PValue", "size"),
            n_p_lt_005=("_p005", "sum"),
            n_p_lt_010=("_p010", "sum"),
            median_pvalue=("PValue", "median"),
            median_logFC=("logFC", "median"),
            mean_logFC=("logFC", "mean"),
        )
        .reset_index()
    )
    annotation_p_summary["pct_p_lt_005"] = (
        100.0 * annotation_p_summary["n_p_lt_005"] / annotation_p_summary["n_neighbourhoods"]
    )
    annotation_p_summary["pct_p_lt_010"] = (
        100.0 * annotation_p_summary["n_p_lt_010"] / annotation_p_summary["n_neighbourhoods"]
    )
    annotation_p_summary = annotation_p_summary.sort_values(
        ["pct_p_lt_005", "n_p_lt_005"], ascending=False
    )

    return cell_type_summary, annotation_p_summary


def build_milo_diagnostics_report(
    milo_results,
    sample_design,
    contrast_variable,
    contrast_test,
    contrast_reference,
    min_annotation_frac,
    fdr_threshold,
    min_abs_logFC,
):
    """
    Generate human-readable QC checks evaluating Milo's `5 * N_samples`
    neighbourhood-size rule of thumb, `"Mixed"` neighbourhood rate, sample
    balance, and size-vs-p-value stratification (using `duplicates='drop'` so
    tied quantiles never crash).
    """
    n_samples = len(sample_design)
    recommended_size = 5 * n_samples
    sizes = pd.to_numeric(milo_results["Nhood_size"], errors="coerce").dropna()
    med_size = float(sizes.median()) if not sizes.empty else 0.0
    min_size = int(sizes.min()) if not sizes.empty else 0
    max_size = int(sizes.max()) if not sizes.empty else 0

    n_nhoods = len(milo_results)
    n_mixed = int((milo_results["nhood_annotation"] == "Mixed").sum()) if n_nhoods else 0
    pct_mixed = (100.0 * n_mixed / n_nhoods) if n_nhoods else 0.0

    sig_mask = (
        (pd.to_numeric(milo_results["SpatialFDR"], errors="coerce") < fdr_threshold)
        & (pd.to_numeric(milo_results["logFC"], errors="coerce").abs() >= min_abs_logFC)
    )
    n_sig = int(sig_mask.sum())

    flags = []
    if med_size < 3 * n_samples:
        flags.append(
            f"LOW_NHOOD_SIZE (median {med_size:.1f} < 3*N_samples={3 * n_samples}; consider increasing --neighbors k)"
        )
    elif med_size < recommended_size:
        flags.append(
            f"MODERATE_NHOOD_SIZE (median {med_size:.1f} slightly below Milo 5*N_samples={recommended_size} rule of thumb)"
        )
    if pct_mixed > 25.0:
        flags.append(
            f"HIGH_MIXED_FRACTION ({pct_mixed:.1f}% neighbourhoods < {min_annotation_frac:.2f} purity)"
        )

    qc_status = "OK" if not flags else ("CHECK" if len(flags) == 1 else "REVIEW")

    grp_counts = sample_design[contrast_variable].astype(str).value_counts().to_dict()
    lines = [
        "MILO DIFFERENTIAL ABUNDANCE — AUTOMATED QC DIAGNOSTICS",
        "=" * 58,
        f"QC Triage Status: {qc_status}",
        f"QC Flags: {'; '.join(flags) if flags else 'None'}",
        "",
        "SAMPLE & CONTRAST DESIGN",
        f"Total retained samples: {n_samples}",
        f"  {contrast_variable} = {contrast_test} (TEST): {grp_counts.get(str(contrast_test), 0)} samples",
        f"  {contrast_variable} = {contrast_reference} (REFERENCE): {grp_counts.get(str(contrast_reference), 0)} samples",
        "",
        "NEIGHBOURHOOD COVERAGE & SCALING",
        f"Total neighbourhoods: {n_nhoods}",
        f"Neighbourhood size (cells): median = {med_size:.1f}, min = {min_size}, max = {max_size}",
        f"Milo 5 * N_samples target median size: >= {recommended_size} cells",
        f"Mixed neighbourhoods (purity < {min_annotation_frac:.2f}): {n_mixed} ({pct_mixed:.1f}%)",
        f"Significant DA neighbourhoods (SpatialFDR < {fdr_threshold}, |logFC| >= {min_abs_logFC}): {n_sig}",
        "",
        "MEDIAN P-VALUE BY NEIGHBOURHOOD SIZE QUANTILE",
    ]

    if n_nhoods >= 4 and sizes.nunique() >= 2:
        qbins = pd.qcut(milo_results["Nhood_size"], q=min(10, sizes.nunique()), duplicates="drop")
        qmed = milo_results.groupby(qbins, observed=True)["PValue"].median()
        for interval, val in qmed.items():
            lines.append(f"  {interval}: median PValue = {val:.4f}")
    else:
        lines.append("  Insufficient distinct neighbourhood sizes for quantile stratification.")

    lines.extend(
        [
            "",
            "INTERPRETATION CAVEATS",
            "- logFC > 0 indicates higher cell abundance in TEST relative to REFERENCE.",
            "- SpatialFDR weights neighbourhood p-values by inverse kNN density/overlap to account for overlapping neighbourhoods.",
            "- TMM normalization adjusts for total cells captured per sample; extreme expansion of a major population can still induce mild compositional shifts elsewhere.",
        ]
    )

    return {
        "qc_status": qc_status,
        "qc_flags": flags,
        "recommended_nhood_size": recommended_size,
        "median_nhood_size": round(med_size, 2),
        "pct_mixed": round(pct_mixed, 2),
        "text": "\n".join(lines),
    }


# ---------------------------------------------------------------------------
# Static publication/diagnostic matplotlib plots (zero module-level globals)
# ---------------------------------------------------------------------------

def plot_da_volcano(
    milo_results,
    outpath,
    fdr_threshold=0.05,
    nominal_p_threshold=0.05,
    min_abs_logFC=0.5,
):
    """
    Save the neighbourhood volcano plot (`logFC` vs `-log10(PValue)`).

    Why:
        Fixes a critical bug in the old script where `-log10(fdr_threshold)`
        was drawn directly on the raw `-log10(PValue)` axis. Instead, when at
        least one neighbourhood passes `SpatialFDR < fdr_threshold`, we draw
        the empirical raw p-value boundary (`max(PValue)` among SpatialFDR-
        passing neighbourhoods), plus the nominal `PValue` guide line.
    """
    df = milo_results.copy()
    pvals = np.clip(pd.to_numeric(df["PValue"], errors="coerce").to_numpy(dtype=float), 1e-300, 1.0)
    lfc = pd.to_numeric(df["logFC"], errors="coerce").to_numpy(dtype=float)
    sfdr = pd.to_numeric(df["SpatialFDR"], errors="coerce").to_numpy(dtype=float)
    neg_log_p = -np.log10(pvals)

    fdr_pass = sfdr < fdr_threshold
    significant = fdr_pass & (np.abs(lfc) >= min_abs_logFC)
    nominal = (pvals < nominal_p_threshold) & (np.abs(lfc) >= min_abs_logFC) & (~significant)
    background = ~(significant | nominal)

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(
        lfc[background],
        neg_log_p[background],
        s=10,
        alpha=0.35,
        color="#cbd5e1",
        label="Not passing",
        rasterized=True,
    )
    ax.scatter(
        lfc[nominal],
        neg_log_p[nominal],
        s=16,
        alpha=0.8,
        color="#E69F00",
        label=f"Nominal (P < {nominal_p_threshold}, |logFC| ≥ {min_abs_logFC})",
        rasterized=True,
    )
    sig_up = significant & (lfc > 0)
    sig_dn = significant & (lfc < 0)
    ax.scatter(
        lfc[sig_up],
        neg_log_p[sig_up],
        s=22,
        alpha=0.9,
        color="#D55E00",
        label=f"Significant Up (SpatialFDR < {fdr_threshold})",
        rasterized=True,
    )
    ax.scatter(
        lfc[sig_dn],
        neg_log_p[sig_dn],
        s=22,
        alpha=0.9,
        color="#0072B2",
        label=f"Significant Down (SpatialFDR < {fdr_threshold})",
        rasterized=True,
    )

    if min_abs_logFC > 0:
        ax.axvline(min_abs_logFC, linestyle="--", color="#475569", linewidth=1)
        ax.axvline(-min_abs_logFC, linestyle="--", color="#475569", linewidth=1)

    if np.any(fdr_pass & np.isfinite(pvals)):
        emp_p = float(np.nanmax(pvals[fdr_pass]))
        ax.axhline(
            -np.log10(max(emp_p, 1e-300)),
            linestyle="--",
            color="#D55E00",
            linewidth=1,
            label=f"Empirical SpatialFDR < {fdr_threshold} boundary",
        )
    if 0 < nominal_p_threshold < 1:
        ax.axhline(
            -np.log10(nominal_p_threshold),
            linestyle=":",
            color="#E69F00",
            linewidth=1,
        )

    ax.set_xlabel("Neighbourhood logFC (TEST vs REFERENCE)")
    ax.set_ylabel("-log10(PValue)")
    ax.set_title("Milo Differential Abundance Volcano")
    ax.legend(fontsize=8.5, loc="best")
    fig.tight_layout()
    fig.savefig(outpath, dpi=300)
    plt.close(fig)


def plot_da_beeswarm(
    milo_results,
    outpath,
    contrast_test,
    contrast_reference,
    fdr_threshold=0.05,
):
    """
    Generate Milo's signature `plotDAbeeswarm`-style visualization showing
    per-neighbourhood `logFC` distributions across cell-type annotations, with
    `SpatialFDR < fdr_threshold` neighbourhoods highlighted by direction.
    """
    if milo_results.empty:
        return
    df = milo_results.copy()
    order = (
        df.groupby("nhood_annotation", observed=True)["logFC"]
        .median()
        .sort_values(ascending=True)
        .index.tolist()
    )
    y_map = {name: idx for idx, name in enumerate(order)}
    rng = np.random.default_rng(42)
    y_base = np.array([y_map[a] for a in df["nhood_annotation"]], dtype=float)
    jitter = rng.uniform(-0.26, 0.26, size=len(df))
    y_pos = y_base + jitter

    lfc = pd.to_numeric(df["logFC"], errors="coerce").to_numpy(dtype=float)
    sfdr = pd.to_numeric(df["SpatialFDR"], errors="coerce").to_numpy(dtype=float)
    sig_up = (sfdr < fdr_threshold) & (lfc > 0)
    sig_dn = (sfdr < fdr_threshold) & (lfc < 0)
    ns = ~(sig_up | sig_dn)

    fig_h = max(4.5, 0.42 * len(order) + 1.2)
    fig, ax = plt.subplots(figsize=(9, fig_h))
    ax.scatter(lfc[ns], y_pos[ns], s=14, alpha=0.45, color="#cbd5e1", label=f"SpatialFDR ≥ {fdr_threshold}")
    ax.scatter(lfc[sig_dn], y_pos[sig_dn], s=24, alpha=0.9, color="#0072B2", label=f"{contrast_reference}-enriched (SpatialFDR < {fdr_threshold})")
    ax.scatter(lfc[sig_up], y_pos[sig_up], s=24, alpha=0.9, color="#D55E00", label=f"{contrast_test}-enriched (SpatialFDR < {fdr_threshold})")

    # Median diamond markers per annotation
    medians = [df.loc[df["nhood_annotation"] == name, "logFC"].median() for name in order]
    ax.scatter(medians, np.arange(len(order)), marker="|", s=140, color="#0f172a", linewidths=2, zorder=5, label="Annotation median")

    ax.axvline(0.0, linestyle="--", color="#334155", linewidth=1)
    ax.set_yticks(np.arange(len(order)))
    ax.set_yticklabels(order)
    ax.set_xlabel(f"Neighbourhood logFC ({contrast_test} vs {contrast_reference})")
    ax.set_title("Milo DA Beeswarm by Annotation")
    ax.legend(fontsize=8.5, loc="best")
    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


def _draw_nhood_edges(ax, milo_results, nhood_edges, min_overlap=3):
    """Draw thin grey shared-cell overlap edges behind neighbourhood nodes."""
    if nhood_edges is None or nhood_edges.empty:
        return
    coord_map = {
        int(r.Nhood): (float(r.x_coord), float(r.y_coord))
        for r in milo_results.itertuples(index=False)
        if np.isfinite(r.x_coord) and np.isfinite(r.y_coord)
    }
    sub = nhood_edges[nhood_edges["overlap"] >= min_overlap]
    if sub.empty and not nhood_edges.empty:
        sub = nhood_edges
    segments = []
    for r in sub.itertuples(index=False):
        p1 = coord_map.get(int(r.from_nhood))
        p2 = coord_map.get(int(r.to_nhood))
        if p1 and p2:
            segments.append([p1, p2])
    if segments:
        lc = LineCollection(segments, colors="#cbd5e1", linewidths=0.45, alpha=0.35, zorder=1)
        ax.add_collection(lc)


def plot_all_nhood_graphs(
    milo_results,
    nhood_edges,
    outdir,
    fdr_threshold=0.05,
    nominal_threshold=0.05,
    min_abs_logFC=0.0,
):
    """
    Save the four complementary 2D neighbourhood graph views (`nhood_graph_fdr`,
    `nhood_graph_nominal`, `nhood_graph_signed_logp`, and
    `nhood_graph_effect_size`) into `outdir` without touching global variables.
    """
    out = Path(outdir)
    x = milo_results["x_coord"].to_numpy(dtype=float)
    y = milo_results["y_coord"].to_numpy(dtype=float)
    lfc = pd.to_numeric(milo_results["logFC"], errors="coerce").to_numpy(dtype=float)
    pvals = np.clip(pd.to_numeric(milo_results["PValue"], errors="coerce").to_numpy(dtype=float), 1e-300, 1.0)
    sfdr = pd.to_numeric(milo_results["SpatialFDR"], errors="coerce").to_numpy(dtype=float)
    sizes_raw = pd.to_numeric(milo_results["Nhood_size"], errors="coerce").fillna(20).to_numpy(dtype=float)
    node_sizes = 18.0 + 70.0 * (sizes_raw / max(float(np.nanmax(sizes_raw)), 1.0))

    # 1. SpatialFDR neighbourhood graph (canonical plotNhoodGraphDA equivalent)
    fdr_mask = (sfdr < fdr_threshold) & (np.abs(lfc) >= min_abs_logFC)
    fig, ax = plt.subplots(figsize=(8, 6.5))
    _draw_nhood_edges(ax, milo_results, nhood_edges)
    ax.scatter(x[~fdr_mask], y[~fdr_mask], color="#e2e8f0", s=node_sizes[~fdr_mask] * 0.65, alpha=0.65, linewidth=0, zorder=2)
    vmax_fdr = float(np.nanpercentile(np.abs(lfc[fdr_mask]), 98)) if np.any(fdr_mask) else 1.0
    vmax_fdr = max(vmax_fdr, 0.5)
    sc_h = ax.scatter(
        x[fdr_mask], y[fdr_mask], c=lfc[fdr_mask], cmap="RdBu_r",
        vmin=-vmax_fdr, vmax=vmax_fdr, s=node_sizes[fdr_mask],
        edgecolors="#1e293b", linewidths=0.4, zorder=3,
    )
    plt.colorbar(sc_h, ax=ax, label="logFC")
    ax.set_title(f"Milo Neighbourhood Graph (SpatialFDR < {fdr_threshold}, |logFC| ≥ {min_abs_logFC})")
    ax.axis("off")
    fig.savefig(out / "nhood_graph_fdr.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 2. Nominal PValue neighbourhood graph
    nom_mask = (pvals < nominal_threshold) & (np.abs(lfc) >= min_abs_logFC)
    fig, ax = plt.subplots(figsize=(8, 6.5))
    _draw_nhood_edges(ax, milo_results, nhood_edges)
    ax.scatter(x[~nom_mask], y[~nom_mask], color="#e2e8f0", s=node_sizes[~nom_mask] * 0.65, alpha=0.65, linewidth=0, zorder=2)
    vmax_nom = float(np.nanpercentile(np.abs(lfc[nom_mask]), 98)) if np.any(nom_mask) else 1.0
    vmax_nom = max(vmax_nom, 0.5)
    sc_n = ax.scatter(
        x[nom_mask], y[nom_mask], c=lfc[nom_mask], cmap="RdBu_r",
        vmin=-vmax_nom, vmax=vmax_nom, s=node_sizes[nom_mask],
        edgecolors="#1e293b", linewidths=0.35, zorder=3,
    )
    plt.colorbar(sc_n, ax=ax, label="logFC")
    ax.set_title(f"Milo Neighbourhood Graph (Nominal P < {nominal_threshold})")
    ax.axis("off")
    fig.savefig(out / "nhood_graph_nominal.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 3. Continuous signed -log10(PValue) evidence map
    score = np.sign(lfc) * (-np.log10(pvals))
    vmax_s = max(float(np.nanpercentile(np.abs(score), 99)) if len(score) else 1.0, 0.5)
    fig, ax = plt.subplots(figsize=(8, 6.5))
    _draw_nhood_edges(ax, milo_results, nhood_edges)
    sc_s = ax.scatter(x, y, c=score, cmap="RdBu_r", vmin=-vmax_s, vmax=vmax_s, s=36, linewidth=0, zorder=2)
    plt.colorbar(sc_s, ax=ax, label="sign(logFC) × -log10(PValue)")
    ax.set_title("Continuous DA Statistical Evidence")
    ax.axis("off")
    fig.savefig(out / "nhood_graph_signed_logp.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 4. Effect size (colour) + evidence (size)
    evid = -np.log10(pvals)
    max_ev = float(np.nanmax(evid)) if len(evid) else 0.0
    ev_sizes = 12.0 + (evid / max_ev) * 210.0 if max_ev > 0 else np.full(len(evid), 18.0)
    vmax_e = max(float(np.nanpercentile(np.abs(lfc), 99)) if len(lfc) else 1.0, 0.5)
    fig, ax = plt.subplots(figsize=(8, 6.5))
    _draw_nhood_edges(ax, milo_results, nhood_edges)
    sc_e = ax.scatter(x, y, c=lfc, s=ev_sizes, cmap="RdBu_r", vmin=-vmax_e, vmax=vmax_e, alpha=0.82, linewidth=0, zorder=2)
    plt.colorbar(sc_e, ax=ax, label="logFC")
    ax.set_title("DA Effect Size (colour) and -log10(P) Evidence (size)")
    ax.axis("off")
    fig.savefig(out / "nhood_graph_effect_size.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_celltype_summary(
    cell_type_summary,
    outpath,
    positive_col,
    negative_col,
    contrast_test,
    contrast_reference,
    title,
    xlabel,
):
    """Diverging horizontal bar chart of enriched vs. depleted DA neighbourhoods."""
    plot_df = cell_type_summary.copy()
    plot_df["total"] = plot_df[positive_col] + plot_df[negative_col]
    plot_df = plot_df[plot_df["total"] > 0]

    if plot_df.empty:
        fig, ax = plt.subplots(figsize=(6.5, 2.2))
        ax.text(0.5, 0.5, "No neighbourhoods detected meeting significance criteria", ha="center", va="center", fontsize=11)
        ax.axis("off")
        fig.savefig(outpath, dpi=300, bbox_inches="tight")
        plt.close(fig)
        return

    plot_df = plot_df.sort_values("total", ascending=False).drop(columns="total")
    fig_h = max(3.8, 0.38 * len(plot_df) + 1.0)
    fig, ax = plt.subplots(figsize=(8.5, fig_h))
    y = plot_df.iloc[::-1]
    ax.barh(y["nhood_annotation"].astype(str), y[positive_col], label=f"{contrast_test}-higher", color="#D55E00")
    ax.barh(y["nhood_annotation"].astype(str), -y[negative_col], label=f"{contrast_reference}-higher", color="#0072B2")
    ax.axvline(0, color="#1e293b", linewidth=1)
    max_count = max(1, int(max(plot_df[positive_col].max(), plot_df[negative_col].max())))
    ax.set_xlim(-max_count * 1.18 - 0.5, max_count * 1.18 + 0.5)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    for container in ax.containers:
        labels = [f"{abs(int(round(bar.get_width())))}" for bar in container]
        ax.bar_label(container, labels=labels, padding=3, fontsize=9)
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.legend()
    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_annotation_logFC(milo_results, outpath):
    """Boxplot of neighbourhood `logFC` distributions grouped by annotation."""
    if milo_results.empty:
        return
    plot_df = milo_results.copy()
    order = plot_df["nhood_annotation"].value_counts().index.tolist()
    fig_h = max(4.5, 0.36 * len(order) + 1.0)
    fig, ax = plt.subplots(figsize=(9.5, fig_h))
    sns.boxplot(data=plot_df, x="logFC", y="nhood_annotation", order=order, fliersize=0, color="#93c5fd", ax=ax)
    ax.axvline(0, linestyle="--", color="#1e293b", linewidth=1)
    ax.set_xlabel("Neighbourhood logFC")
    ax.set_ylabel("")
    ax.set_title("Neighbourhood Abundance Shifts by Annotation")
    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_annotation_median_logFC(cell_type_summary, outpath, contrast_test, contrast_reference):
    """Horizontal barplot of median neighbourhood `logFC` per annotation."""
    if cell_type_summary.empty:
        return
    plot_df = cell_type_summary.sort_values("median_logFC", ascending=True).copy()
    labels = [
        f"{ann} (n={n})"
        for ann, n in zip(plot_df["nhood_annotation"].astype(str), plot_df["n_neighborhoods"])
    ]
    colors = np.where(plot_df["median_logFC"] > 0, "#D55E00", "#0072B2")
    fig_h = max(4.0, 0.36 * len(plot_df) + 1.0)
    fig, ax = plt.subplots(figsize=(8.5, fig_h))
    ax.barh(labels, plot_df["median_logFC"], color=colors)
    ax.axvline(0, color="#1e293b", linestyle="--", linewidth=1)
    ax.set_xlabel(f"Median neighbourhood logFC ({contrast_test} vs {contrast_reference})")
    ax.set_title("Median Neighbourhood Abundance Shift by Annotation")
    fig.tight_layout()
    fig.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_pvalue_diagnostics(milo_results, annotation_summary, plots_dir, n_samples):
    """
    Save p-value histogram, guarded QQ plot, low-p annotation enrichment barplot,
    and neighbourhood size histogram (with Milo's `5 * N_samples` target line).
    """
    out = Path(plots_dir)
    pvals = pd.to_numeric(milo_results["PValue"], errors="coerce").dropna().to_numpy(dtype=float)

    # 1. P-value histogram
    fig, ax = plt.subplots(figsize=(6, 4.8))
    if len(pvals):
        ax.hist(pvals, bins=40, color="#3b82f6", edgecolor="#1e293b", alpha=0.85)
    ax.set_xlabel("Neighbourhood PValue")
    ax.set_ylabel("Count")
    ax.set_title("Milo Neighbourhood P-value Distribution")
    fig.tight_layout()
    fig.savefig(out / "pvalue_histogram.png", dpi=300)
    plt.close(fig)

    # 2. P-value QQ plot (guarded against empty arrays and PValue == 0 underflow)
    fig, ax = plt.subplots(figsize=(5.8, 5.8))
    if len(pvals):
        observed = np.sort(np.clip(pvals, 1e-300, 1.0))
        expected = np.arange(1, len(observed) + 1, dtype=float) / (len(observed) + 1.0)
        exp_log = -np.log10(expected)
        obs_log = -np.log10(observed)
        max_val = max(float(exp_log.max()), float(obs_log.max()), 1.0)
        ax.scatter(exp_log, obs_log, s=10, alpha=0.65, color="#0072B2")
        ax.plot([0, max_val], [0, max_val], linestyle="--", color="#1e293b")
    ax.set_xlabel("Expected -log10(P)")
    ax.set_ylabel("Observed -log10(P)")
    ax.set_title("Milo Neighbourhood P-value QQ Plot")
    fig.tight_layout()
    fig.savefig(out / "pvalue_qq.png", dpi=300)
    plt.close(fig)

    # 3. Low-p enrichment by annotation
    plot_df = annotation_summary[annotation_summary["n_p_lt_005"] > 0].sort_values("pct_p_lt_005", ascending=True)
    fig_h = max(3.6, 0.36 * max(1, len(plot_df)) + 1.0)
    fig, ax = plt.subplots(figsize=(8.2, fig_h))
    if plot_df.empty:
        ax.text(0.5, 0.5, "No neighbourhoods with PValue < 0.05", ha="center", va="center")
        ax.axis("off")
    else:
        bars = ax.barh(plot_df["nhood_annotation"].astype(str), plot_df["pct_p_lt_005"], color="#009E73")
        ax.xaxis.set_major_formatter(PercentFormatter(xmax=100))
        labels = [
            f"{pct:.1f}% ({sig}/{tot})"
            for pct, sig, tot in zip(plot_df["pct_p_lt_005"], plot_df["n_p_lt_005"], plot_df["n_neighbourhoods"])
        ]
        ax.bar_label(bars, labels=labels, padding=3, fontsize=9)
        ax.set_xlim(0, min(115, max(15.0, float(plot_df["pct_p_lt_005"].max()) * 1.25)))
        ax.set_xlabel("Neighbourhoods with P < 0.05 (%)")
        ax.set_title("Low-P Neighbourhood Enrichment by Annotation")
    fig.tight_layout()
    fig.savefig(out / "annotation_pvalue_enrichment.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # 4. Neighbourhood size distribution vs 5 * N_samples target
    sizes = pd.to_numeric(milo_results["Nhood_size"], errors="coerce").dropna().to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(6.5, 4.8))
    if len(sizes):
        ax.hist(sizes, bins=min(35, max(10, len(sizes) // 4)), color="#6366f1", edgecolor="#1e293b", alpha=0.82)
        ax.axvline(5 * n_samples, color="#D55E00", linestyle="--", linewidth=1.4, label=f"5 × N_samples target ({5 * n_samples})")
        ax.axvline(float(np.median(sizes)), color="#0f172a", linestyle="-", linewidth=1.4, label=f"Observed median ({np.median(sizes):.0f})")
        ax.legend(fontsize=9)
    ax.set_xlabel("Neighbourhood Size (cells)")
    ax.set_ylabel("Neighbourhood Count")
    ax.set_title("Milo Neighbourhood Size Distribution")
    fig.tight_layout()
    fig.savefig(out / "nhood_size_histogram.png", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Self-contained Interactive HTML5 Milo Differential Abundance Explorer
# ---------------------------------------------------------------------------

_HIGH_PREC_DA_COLS = {"PValue", "FDR", "SpatialFDR"}


def _clean_json_val(value, col_name=None):
    """Convert a scalar into a strict JSON-safe primitive with compact rounding."""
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
        if col_name in _HIGH_PREC_DA_COLS:
            return float(f"{fval:.5g}")
        return round(fval, 4)
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        pass
    return str(value)


def _df_to_compact_table(df, columns=None):
    """Pack a DataFrame into `{columns: [...], rows: [[...]]}` for compact inline JSON."""
    if df is None or df.empty:
        return {"columns": list(columns) if columns else [], "rows": []}
    cols = [c for c in columns if c in df.columns] if columns else [str(c) for c in df.columns]
    rows = [
        [_clean_json_val(v, c) for v, c in zip(tup, cols)]
        for tup in df[cols].itertuples(index=False, name=None)
    ]
    return {"columns": cols, "rows": rows}


def _safe_script_json(payload):
    """Serialize `payload` to inline-script-safe JSON (`<`, `>`, `&` Unicode-escaped)."""
    raw = json.dumps(payload, allow_nan=False, separators=(",", ":"))
    return (
        raw.replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def build_da_html_payload(
    run_manifest,
    milo_results,
    nhood_counts,
    nhood_edges,
    sample_design,
    sample_cell_counts_df,
    diagnostics_info,
    fdr_threshold=0.05,
    nominal_p_threshold=0.05,
    min_abs_logFC=0.5,
    min_annotation_frac=0.7,
):
    """
    Assemble the JSON payload powering the 5-tab interactive Milo DA HTML report.
    """
    nhood_cols = [
        "Nhood",
        "index_cell",
        "Nhood_size",
        "logFC",
        "logCPM",
        "F",
        "PValue",
        "FDR",
        "SpatialFDR",
        "nhood_annotation",
        "nhood_annotation_majority",
        "nhood_annotation_frac",
        "x_coord",
        "y_coord",
    ]
    # Ensure backwards compatibility if rebuilding from a CSV lacking majority/coords
    df_res = milo_results.copy()
    if "nhood_annotation_majority" not in df_res.columns and "nhood_annotation" in df_res.columns:
        df_res["nhood_annotation_majority"] = df_res["nhood_annotation"]
    for coord_col in ("x_coord", "y_coord"):
        if coord_col not in df_res.columns:
            df_res[coord_col] = 0.0

    # Cap embedded overlap edges to top 25,000 strongest edges if a huge atlas has >25k edges
    edges_df = nhood_edges.copy() if nhood_edges is not None else pd.DataFrame(columns=["from_nhood", "to_nhood", "overlap"])
    edge_cap_note = None
    if len(edges_df) > 25000:
        total_e = len(edges_df)
        edges_df = edges_df.sort_values("overlap", ascending=False).head(25000)
        edge_cap_note = f"Retained top 25,000 of {total_e:,} shared-cell edges (ordered by overlap)."

    cell_counts_bundle = None
    if sample_cell_counts_df is not None and not sample_cell_counts_df.empty:
        num_cc = sample_cell_counts_df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
        cell_counts_bundle = {
            "cell_types": [str(i) for i in num_cc.index],
            "samples": [str(c) for c in num_cc.columns],
            "matrix": np.rint(np.clip(num_cc.to_numpy(dtype=float), 0.0, None)).astype(int).tolist(),
        }

    nhood_counts_bundle = None
    if nhood_counts is not None and not nhood_counts.empty:
        nc_df = nhood_counts.copy()
        sample_cols = [c for c in nc_df.columns if c != "Nhood"]
        nhood_ids = nc_df["Nhood"].astype(int).tolist() if "Nhood" in nc_df.columns else list(range(1, len(nc_df) + 1))
        mat = np.rint(nc_df[sample_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0).to_numpy(dtype=float)).astype(int).tolist()
        nhood_counts_bundle = {
            "nhoods": nhood_ids,
            "samples": [str(c) for c in sample_cols],
            "matrix": mat,
        }

    return {
        "meta": {
            "title": f"Milo Differential Abundance Explorer — {run_manifest.get('analysis_name', 'DA')}",
            "analysis_name": str(run_manifest.get("analysis_name", "DA")),
            "annotation": str(run_manifest.get("annotation", "")),
            "formula": str(run_manifest.get("formula", "")),
            "r_formula": str(run_manifest.get("r_formula", run_manifest.get("formula", ""))),
            "contrast_variable": str(run_manifest.get("contrast_variable", "")),
            "contrast_test": str(run_manifest.get("contrast_test", "TEST")),
            "contrast_reference": str(run_manifest.get("contrast_reference", "REF")),
            "embedding": str(run_manifest.get("embedding", "")),
            "basis": str(run_manifest.get("basis", "X_umap")),
            "norm_method": str(run_manifest.get("norm_method", "TMM")),
            "fdr_weighting": str(run_manifest.get("fdr_weighting", "k-distance")),
            "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
            "n_cells": int(run_manifest.get("n_cells", 0)),
            "n_samples": int(len(sample_design)) if sample_design is not None else 0,
            "edge_cap_note": edge_cap_note,
            "defaults": {
                "fdr": float(fdr_threshold),
                "nominal_p": float(nominal_p_threshold),
                "min_logfc": float(min_abs_logFC),
                "min_purity": float(min_annotation_frac),
            },
        },
        "manifest": {str(k): _clean_json_val(v) if not isinstance(v, (dict, list)) else v for k, v in run_manifest.items()},
        "diagnostics": diagnostics_info,
        "sample_design": _df_to_compact_table(sample_design),
        "nhoods": _df_to_compact_table(df_res, columns=nhood_cols),
        "edges": _df_to_compact_table(edges_df, columns=["from_nhood", "to_nhood", "overlap"]),
        "nhood_counts": nhood_counts_bundle,
        "cell_counts": cell_counts_bundle,
    }


def build_da_report_css():
    """Return the self-contained stylesheet for the Milo DA HTML explorer."""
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
  --shadow: 0 1px 3px rgba(20,33,61,0.06), 0 4px 14px rgba(20,33,61,0.04);
  --radius: 10px;
  --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
  --sans: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Arial, sans-serif;
}
* { box-sizing: border-box; }
body { margin: 0; font-family: var(--sans); background: var(--bg); color: var(--text); line-height: 1.5; font-size: 14px; }
.topbar { background: linear-gradient(135deg, #0f2942 0%, #1b4366 60%, #135474 100%); color: #fff; padding: 18px 28px 14px; }
.topbar-row { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: flex-start; gap: 12px; }
.topbar h1 { margin: 0; font-size: 21px; font-weight: 700; }
.topbar-meta { margin-top: 5px; font-size: 12.5px; color: rgba(255,255,255,0.85); display: flex; flex-wrap: wrap; gap: 8px; align-items: center; }
.meta-pill { display: inline-flex; align-items: center; padding: 2px 9px; border-radius: 999px; background: rgba(255,255,255,0.15); font-size: 11.5px; font-weight: 600; color: #fff; }
.tabbar { position: sticky; top: 0; z-index: 50; background: var(--surface); border-bottom: 1px solid var(--border); padding: 0 24px; display: flex; gap: 4px; overflow-x: auto; box-shadow: 0 2px 6px rgba(20,33,61,0.04); }
.tab-btn { appearance: none; border: none; background: transparent; padding: 13px 16px; font-size: 13.5px; font-weight: 600; color: var(--text-muted); cursor: pointer; border-bottom: 3px solid transparent; white-space: nowrap; display: inline-flex; align-items: center; gap: 7px; }
.tab-btn:hover { color: var(--text); background: var(--surface-alt); }
.tab-btn.active { color: var(--accent); border-bottom-color: var(--accent); }
.tab-badge { font-size: 11px; padding: 1px 7px; border-radius: 999px; background: var(--surface-alt); border: 1px solid var(--border); color: var(--text-muted); font-weight: 600; }
.tab-btn.active .tab-badge { background: var(--accent-soft); border-color: #b7daf0; color: var(--accent); }
.main { max-width: 1520px; margin: 0 auto; padding: 20px 24px 48px; }
.tab-panel { display: none; }
.tab-panel.active { display: block; }
.glossary-box { background: #fff; border: 1px solid var(--border); border-left: 4px solid var(--accent); border-radius: var(--radius); padding: 14px 18px; margin-bottom: 16px; box-shadow: var(--shadow); }
.glossary-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 10px 18px; margin-top: 10px; font-size: 12.5px; color: var(--text-muted); }
.glossary-grid strong { color: var(--text); }
.kpi-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(200px, 1fr)); gap: 14px; margin-bottom: 18px; }
.kpi-card { background: var(--surface); border: 1px solid var(--border); border-radius: var(--radius); padding: 14px 16px; box-shadow: var(--shadow); }
.kpi-label { font-size: 11.5px; font-weight: 600; text-transform: uppercase; letter-spacing: 0.04em; color: var(--text-muted); }
.kpi-value { font-size: 24px; font-weight: 700; margin-top: 4px; color: var(--text); line-height: 1.15; }
.kpi-sub { font-size: 12px; color: var(--text-muted); margin-top: 4px; }
.card { background: var(--surface); border: 1px solid var(--border); border-radius: var(--radius); padding: 16px 18px; margin-bottom: 18px; box-shadow: var(--shadow); }
.card-header { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; margin-bottom: 12px; }
.card-title { margin: 0; font-size: 16px; font-weight: 700; }
.card-subtitle { margin: 2px 0 0; font-size: 12.5px; color: var(--text-muted); }
.grid-2 { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 18px; margin-bottom: 18px; }
@media (max-width: 1100px) { .grid-2 { grid-template-columns: 1fr; } }
.filter-panel { background: var(--surface); border: 1px solid var(--border); border-radius: var(--radius); padding: 15px 18px; margin-bottom: 18px; box-shadow: var(--shadow); }
.filter-header { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; margin-bottom: 10px; }
.filter-title { font-size: 14.5px; font-weight: 700; margin: 0; }
.filter-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(185px, 1fr)); gap: 12px 14px; align-items: end; }
.field { display: flex; flex-direction: column; gap: 4px; }
.field label { font-size: 11.5px; font-weight: 600; color: var(--text-muted); display: flex; justify-content: space-between; }
.field input[type="number"], .field input[type="text"], .field select { width: 100%; padding: 6px 9px; border: 1px solid var(--border-strong); border-radius: 6px; font-size: 13px; color: var(--text); background: #fff; }
.preset-row { display: flex; flex-wrap: wrap; gap: 4px; margin-top: 2px; }
.preset-btn { appearance: none; border: 1px solid var(--border); background: var(--surface-alt); color: var(--text-muted); font-size: 10.5px; font-weight: 600; padding: 1px 6px; border-radius: 4px; cursor: pointer; }
.preset-btn:hover { background: var(--accent-soft); color: var(--accent); border-color: #b7daf0; }
.check-row { display: flex; align-items: center; gap: 7px; padding: 5px 0; font-size: 12.5px; cursor: pointer; }
.guide-box { background: var(--surface-alt); border: 1px solid var(--border); border-left: 3px solid var(--accent); border-radius: 7px; padding: 9px 13px; margin-top: 12px; font-size: 12.5px; color: var(--text-muted); }
.guide-box summary { cursor: pointer; font-weight: 600; color: var(--text); list-style: none; }
.guide-box summary::-webkit-details-marker { display: none; }
.guide-box summary::before { content: "▸ "; color: var(--accent); }
.guide-box[open] summary::before { content: "▾ "; }
.guide-box ul { margin: 7px 0 2px; padding-left: 18px; }
.interp-box { background: #f8fafd; border: 1px solid #dde6f2; border-left: 3px solid #009E73; border-radius: 7px; padding: 9px 12px; margin-top: 10px; font-size: 12.5px; color: #36475e; }
.interp-box strong { color: var(--text); }
.btn { appearance: none; border: 1px solid var(--border-strong); background: #fff; color: var(--text); padding: 6px 11px; border-radius: 6px; font-size: 12.5px; font-weight: 600; cursor: pointer; display: inline-flex; align-items: center; gap: 5px; }
.btn:hover { background: var(--surface-alt); border-color: var(--accent); color: var(--accent); }
.btn-primary { background: var(--accent); border-color: var(--accent); color: #fff; }
.btn-primary:hover { background: #005b8f; color: #fff; }
.btn-ghost { background: rgba(255,255,255,0.14); border-color: rgba(255,255,255,0.28); color: #fff; }
.btn-ghost:hover { background: rgba(255,255,255,0.24); color: #fff; }
.btn-sm { padding: 4px 8px; font-size: 11.5px; }
.status-pill { display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11.5px; font-weight: 700; white-space: nowrap; }
.pill-ok { background: var(--ok-soft); color: #006b4e; border: 1px solid #a8e6d2; }
.pill-check { background: var(--warn-soft); color: #8c5300; border: 1px solid #f2d399; }
.pill-review { background: var(--danger-soft); color: #96281b; border: 1px solid #f5b7b1; }
.pill-neutral { background: var(--surface-alt); color: var(--text-muted); border: 1px solid var(--border); }
.plot-wrap { position: relative; width: 100%; background: #fff; border: 1px solid var(--border); border-radius: 8px; padding: 6px; overflow: hidden; }
.plot-canvas { display: block; width: 100%; height: 430px; cursor: crosshair; }
.svg-container { width: 100%; overflow-x: auto; }
.svg-container svg { display: block; max-width: 100%; height: auto; }
.legend-bar { display: flex; flex-wrap: wrap; gap: 12px 18px; align-items: center; padding: 7px 10px; margin-top: 6px; background: var(--surface-alt); border: 1px solid var(--border); border-radius: 6px; font-size: 12px; }
.legend-item { display: inline-flex; align-items: center; gap: 6px; }
.legend-swatch { width: 11px; height: 11px; border-radius: 50%; display: inline-block; flex-shrink: 0; }
.legend-swatch.square { border-radius: 2px; }
.legend-swatch.ring { background: transparent; border: 2.5px solid var(--gold); }
#tooltip { position: fixed; z-index: 9999; pointer-events: none; display: none; max-width: 340px; background: rgba(16,42,67,0.96); color: #fff; padding: 9px 12px; border-radius: 7px; font-size: 12px; line-height: 1.45; box-shadow: 0 8px 24px rgba(0,0,0,0.25); }
#tooltip .tt-title { font-weight: 700; font-size: 13px; margin-bottom: 4px; color: #ffe08a; }
#tooltip .tt-row { display: flex; justify-content: space-between; gap: 14px; }
#tooltip .tt-k { color: rgba(255,255,255,0.72); }
#tooltip .tt-v { font-family: var(--mono); font-weight: 600; }
.table-toolbar { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; margin-bottom: 10px; }
.table-scroll { overflow-x: auto; border: 1px solid var(--border); border-radius: 8px; }
table.data-table { width: 100%; border-collapse: collapse; font-size: 12.5px; }
table.data-table th { background: #f1f5f9; color: var(--text); font-weight: 700; text-align: left; padding: 8px 10px; border-bottom: 1px solid var(--border-strong); white-space: nowrap; cursor: pointer; user-select: none; }
table.data-table th:hover { background: #e6edf5; }
table.data-table th .sort-ind { margin-left: 4px; color: var(--accent); font-size: 10.5px; }
table.data-table td { padding: 7px 10px; border-bottom: 1px solid #edf1f7; vertical-align: middle; }
table.data-table tbody tr:hover { background: #f5f9ff; }
table.data-table td.num, table.data-table th.num { font-family: var(--mono); text-align: right; white-space: nowrap; }
.pager { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 10px; margin-top: 10px; font-size: 12.5px; color: var(--text-muted); }
pre.diag-text { background: #0f172a; color: #e2e8f0; padding: 14px 16px; border-radius: 8px; font-family: var(--mono); font-size: 12px; line-height: 1.5; overflow-x: auto; max-height: 420px; margin: 0; }
.empty-state { padding: 26px 18px; text-align: center; color: var(--text-muted); background: var(--surface-alt); border: 1px dashed var(--border-strong); border-radius: 8px; }
"""


def build_da_report_body(meta):
    """Build the semantic 5-tab HTML body for the Milo DA explorer."""
    t_esc = html.escape(meta["title"])
    ann_esc = html.escape(meta["annotation"])
    contrast_esc = html.escape(
        f"{meta['contrast_variable']}: {meta['contrast_test']} vs {meta['contrast_reference']}"
    )
    formula_esc = html.escape(meta["r_formula"])
    gen_esc = html.escape(meta["generated_at"])

    return f"""
<header class="topbar">
  <div class="topbar-row">
    <div>
      <h1>{t_esc}</h1>
      <div class="topbar-meta">
        <span class="meta-pill">Bioconductor miloR</span>
        <span class="meta-pill">Annotation: {ann_esc}</span>
        <span class="meta-pill">Contrast: {contrast_esc}</span>
        <span class="meta-pill">Design: {formula_esc}</span>
        <span>Generated {gen_esc}</span>
      </div>
    </div>
    <div>
      <button type="button" class="btn btn-ghost" id="btn-toggle-glossary">How to Read Milo DA</button>
    </div>
  </div>
</header>

<nav class="tabbar" role="tablist">
  <button type="button" class="tab-btn active" data-tab="overview" role="tab">
    1. Overview &amp; DA Beeswarm <span class="tab-badge" id="badge-overview">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="graph" role="tab">
    2. Neighbourhood Graph <span class="tab-badge" id="badge-graph">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="volcano" role="tab">
    3. Volcano, MA &amp; Table <span class="tab-badge" id="badge-volcano">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="counts" role="tab">
    4. Sample &amp; Cell Counts <span class="tab-badge" id="badge-counts">0</span>
  </button>
  <button type="button" class="tab-btn" data-tab="qc" role="tab">
    5. Milo QC &amp; Diagnostics <span class="tab-badge" id="badge-qc">OK</span>
  </button>
</nav>

<main class="main">
  <section id="glossary-drawer" class="glossary-box" style="display:none;">
    <div style="display:flex;justify-content:space-between;align-items:center;">
      <strong>Milo Differential Abundance — Statistical &amp; Interpretation Guide</strong>
      <button type="button" class="btn btn-sm" id="btn-close-glossary">Hide</button>
    </div>
    <div class="glossary-grid">
      <div><strong>Neighbourhoods vs. Clusters:</strong> Milo tests overlapping kNN neighbourhoods rather than rigid discrete clusters, enabling detection of sub-cluster state shifts and continuous abundance gradients that cluster-level proportion tests miss.</div>
      <div><strong>logFC Direction:</strong> <code>logFC &gt; 0</code> always means higher cell abundance in <strong>{html.escape(meta['contrast_test'])}</strong> relative to <strong>{html.escape(meta['contrast_reference'])}</strong> (<code>+1.0</code> = 2-fold enrichment, <code>-1.0</code> = 2-fold depletion).</div>
      <div><strong>SpatialFDR vs. BH-FDR:</strong> Because kNN neighbourhoods overlap and share cells, standard BH-FDR is inappropriate. <code>SpatialFDR</code> weights each neighbourhood p-value by inverse k-distance / graph overlap (Dann et al., 2022) to control false discoveries across space.</div>
      <div><strong>"Mixed" Neighbourhoods:</strong> Neighbourhoods spanning a transition boundary between annotations have lower majority purity (<code>nhood_annotation_frac</code>). Below the active purity threshold (default <code>0.70</code>), Milo labels them <code>Mixed</code> while recording their plurality cell type.</div>
      <div><strong>5 &times; N_samples Rule of Thumb:</strong> Milo recommends a median neighbourhood size of roughly <code>5 &times; N_samples</code> so most samples have non-zero counts for negative-binomial GLM dispersion estimation.</div>
      <div><strong>Compositional Caveat:</strong> Single-cell captures measure relative proportions per library; TMM normalization mitigates compositional bias, but extreme expansion of one major lineage can still induce subtle apparent shifts elsewhere.</div>
    </div>
  </section>

  <!-- TAB 1: OVERVIEW & DA BEESWARM -->
  <section id="tab-overview" class="tab-panel active">
    <div class="kpi-grid" id="ov-kpis"></div>

    <div class="filter-panel">
      <div class="filter-header">
        <h2 class="filter-title">Live Overview &amp; Beeswarm Thresholds</h2>
        <button type="button" class="btn btn-sm" id="ov-reset">Reset Thresholds</button>
      </div>
      <div class="filter-grid">
        <div class="field">
          <label for="ov-fdr">Max SpatialFDR</label>
          <input type="number" id="ov-fdr" step="0.01" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.01">0.01</button>
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.1">0.10</button>
            <button type="button" class="preset-btn" data-target="ov-fdr" data-val="0.2">0.20</button>
          </div>
        </div>
        <div class="field">
          <label for="ov-lfc">Min |logFC|</label>
          <input type="number" id="ov-lfc" step="0.1" min="0" max="20">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="ov-lfc" data-val="0">0</button>
            <button type="button" class="preset-btn" data-target="ov-lfc" data-val="0.5">0.5</button>
            <button type="button" class="preset-btn" data-target="ov-lfc" data-val="1">1.0</button>
          </div>
        </div>
        <div class="field">
          <label for="ov-purity">Min Purity (else "Mixed")</label>
          <input type="number" id="ov-purity" step="0.05" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="ov-purity" data-val="0.5">0.50</button>
            <button type="button" class="preset-btn" data-target="ov-purity" data-val="0.7">0.70</button>
            <button type="button" class="preset-btn" data-target="ov-purity" data-val="0.85">0.85</button>
          </div>
        </div>
        <div class="field">
          <label for="ov-search">Filter Annotations</label>
          <input type="text" id="ov-search" placeholder="e.g. Microglia, T cell...">
        </div>
        <div class="field">
          <label>Mixed Neighbourhoods</label>
          <label class="check-row"><input type="checkbox" id="ov-hide-mixed"> Hide "Mixed" neighbourhoods</label>
        </div>
      </div>
      <details class="guide-box">
        <summary>How to use Overview &amp; Beeswarm filters</summary>
        <ul>
          <li><strong>Max SpatialFDR &amp; Min |logFC|:</strong> Dynamically re-classify enriched and depleted neighbourhoods across every plot and table on this tab. Exploratory Milo analyses often compare <code>SpatialFDR &lt; 0.05</code> and <code>0.10</code>.</li>
          <li><strong>Min Purity (else "Mixed"):</strong> Re-computes neighbourhood annotations live from each neighbourhood's majority cell-type fraction (<code>0.70</code> is canonical <code>miloR::annotateNhoods</code>).</li>
        </ul>
      </details>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Significant DA Neighbourhoods by Annotation</h3>
            <p class="card-subtitle" id="ov-bar-sub"></p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-ov-bar">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="ov-bar-svg" class="svg-container"></div>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch square" style="background:var(--down);"></span>Enriched in {html.escape(meta['contrast_reference'])} (logFC &lt; 0)</span>
            <span class="legend-item"><span class="legend-swatch square" style="background:var(--up);"></span>Enriched in {html.escape(meta['contrast_test'])} (logFC &gt; 0)</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Counts how many neighbourhoods within each cell-type annotation pass your active <code>SpatialFDR</code> and <code>|logFC|</code> cutoffs. If an annotation shows both positive and negative bars simultaneously, distinct sub-states within that coarse label are shifting in opposite directions — inspect Tab 2 (Neighbourhood Graph) and the Beeswarm plot to see the split.
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Milo DA Beeswarm by Annotation (<code>plotDAbeeswarm</code>)</h3>
            <p class="card-subtitle" id="ov-bee-sub"></p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-beeswarm">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="ov-beeswarm-canvas" class="plot-canvas"></canvas>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>Significant ({html.escape(meta['contrast_test'])}-higher)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>Significant ({html.escape(meta['contrast_reference'])}-higher)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--slate);"></span>Below cutoff</span>
            <span class="legend-item"><span class="legend-swatch square" style="background:#0f172a;width:3px;height:12px;"></span>Annotation median logFC</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Milo's signature plot displays every individual neighbourhood horizontally by its <code>logFC</code> within its assigned annotation. A uniform shift of the entire cloud (and dark median tick) indicates whole-population expansion/depletion, whereas a bimodal or tail-heavy cloud indicates sub-state remodelling within that cell type.
        </div>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <div>
          <h3 class="card-title">Per-Annotation Differential Abundance Summary</h3>
          <p class="card-subtitle">Click column headers to sort; click an annotation name to filter Tab 3 to those neighbourhoods.</p>
        </div>
        <button type="button" class="btn btn-sm" id="btn-export-ov-csv">Export CSV</button>
      </div>
      <div class="table-scroll">
        <table class="data-table" id="ov-table"></table>
      </div>
    </div>

    <div class="card">
      <details>
        <summary style="cursor:pointer;font-weight:700;font-size:14.5px;">Run Manifest &amp; Bioconductor miloR Provenance</summary>
        <pre id="ov-manifest-pre" class="diag-text" style="margin-top:10px;"></pre>
      </details>
    </div>
  </section>

  <!-- TAB 2: NEIGHBOURHOOD GRAPH -->
  <section id="tab-graph" class="tab-panel">
    <div class="filter-panel">
      <div class="filter-header">
        <h2 class="filter-title">Neighbourhood Graph Controls ({html.escape(meta['basis'])})</h2>
        <button type="button" class="btn btn-sm" id="gr-reset">Reset Graph View</button>
      </div>
      <div class="filter-grid">
        <div class="field">
          <label for="gr-mode">DA Graph Colour Mode</label>
          <select id="gr-mode">
            <option value="fdr" selected>SpatialFDR Significant logFC</option>
            <option value="nominal">Nominal PValue Significant logFC</option>
            <option value="signed_p">Continuous: sign(logFC) &times; &minus;log10(P)</option>
            <option value="all_lfc">All Neighbourhoods logFC</option>
          </select>
        </div>
        <div class="field">
          <label for="gr-fdr">Max SpatialFDR</label>
          <input type="number" id="gr-fdr" step="0.01" min="0" max="1">
        </div>
        <div class="field">
          <label for="gr-pval">Max Nominal PValue</label>
          <input type="number" id="gr-pval" step="0.01" min="0" max="1">
        </div>
        <div class="field">
          <label for="gr-lfc">Min |logFC|</label>
          <input type="number" id="gr-lfc" step="0.1" min="0" max="20">
        </div>
        <div class="field">
          <label for="gr-annot">Highlight Annotation</label>
          <select id="gr-annot"></select>
        </div>
        <div class="field">
          <label for="gr-overlap">Min Shared-Cell Edge Overlap <span id="gr-overlap-val">5</span></label>
          <input type="range" id="gr-overlap" min="1" max="50" step="1" value="5">
        </div>
        <div class="field">
          <label>Node Sizing</label>
          <label class="check-row"><input type="checkbox" id="gr-scale-size" checked> Scale node radius by Nhood_size</label>
        </div>
      </div>
      <details class="guide-box">
        <summary>How to use the Neighbourhood Graph explorer</summary>
        <ul>
          <li><strong>Left vs. Right Graph:</strong> The left panel colours neighbourhoods by differential abundance (<code>logFC</code> or signed evidence) while the right panel shows cell-type annotation territories at the exact same <code>{html.escape(meta['basis'])}</code> coordinates.</li>
          <li><strong>Min Shared-Cell Edge Overlap:</strong> Controls the minimum number of cells two neighbourhoods must share before a connecting graph edge is drawn. Raise the slider to declutter dense graphs.</li>
          <li><strong>Click any neighbourhood node</strong> on either graph to highlight it across both panels and inspect its per-sample counts in Tab 3.</li>
        </ul>
      </details>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Milo Differential Abundance Graph</h3>
            <p class="card-subtitle" id="gr-da-sub"></p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-gr-da">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="gr-da-canvas" class="plot-canvas" style="height:470px;"></canvas>
          <div class="legend-bar" id="gr-da-legend"></div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Each circle is a kNN neighbourhood positioned at its representative index cell in <code>{html.escape(meta['basis'])}</code>; circle area reflects cell count (<code>Nhood_size</code>) and connecting lines reflect shared cells between overlapping neighbourhoods. Contiguous clusters of vermilion or blue nodes pinpoint transcriptional territories expanding in <strong>{html.escape(meta['contrast_test'])}</strong> or <strong>{html.escape(meta['contrast_reference'])}</strong>.
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Annotation Territory Reference Graph</h3>
            <p class="card-subtitle">Same neighbourhoods coloured by assigned annotation</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-gr-ann">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="gr-ann-canvas" class="plot-canvas" style="height:470px;"></canvas>
          <div class="legend-bar" id="gr-ann-legend"></div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Compare directly with the left graph to verify whether DA neighbourhoods fall cleanly inside a well-defined cell population or sit along boundary zones labeled <code>Mixed</code> (which can reflect trajectory transitions or doublet/ambient boundaries).
        </div>
      </div>
    </div>
  </section>

  <!-- TAB 3: VOLCANO, MA & NEIGHBOURHOOD TABLE -->
  <section id="tab-volcano" class="tab-panel">
    <div class="filter-panel">
      <div class="filter-header">
        <h2 class="filter-title">Neighbourhood Statistical Filters</h2>
        <div style="display:flex;gap:8px;align-items:center;">
          <span class="status-pill pill-neutral" id="vol-status">0 neighbourhoods</span>
          <button type="button" class="btn btn-sm" id="vol-reset">Reset Filters</button>
        </div>
      </div>
      <div class="filter-grid">
        <div class="field">
          <label for="vol-annot">Annotation</label>
          <select id="vol-annot"></select>
        </div>
        <div class="field">
          <label for="vol-sfdr">Max SpatialFDR</label>
          <input type="number" id="vol-sfdr" step="0.01" min="0" max="1">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="vol-sfdr" data-val="0.05">0.05</button>
            <button type="button" class="preset-btn" data-target="vol-sfdr" data-val="0.1">0.10</button>
            <button type="button" class="preset-btn" data-target="vol-sfdr" data-val="1">All (1)</button>
          </div>
        </div>
        <div class="field">
          <label for="vol-pval">Max Nominal PValue</label>
          <input type="number" id="vol-pval" step="0.01" min="0" max="1" value="1">
        </div>
        <div class="field">
          <label for="vol-lfc">Min |logFC|</label>
          <input type="number" id="vol-lfc" step="0.1" min="0" max="20">
          <div class="preset-row">
            <button type="button" class="preset-btn" data-target="vol-lfc" data-val="0">0</button>
            <button type="button" class="preset-btn" data-target="vol-lfc" data-val="0.5">0.5</button>
            <button type="button" class="preset-btn" data-target="vol-lfc" data-val="1">1.0</button>
          </div>
        </div>
        <div class="field">
          <label for="vol-min-size">Min Nhood_size</label>
          <input type="number" id="vol-min-size" step="5" min="0" value="0">
        </div>
        <div class="field">
          <label for="vol-dir">Direction</label>
          <select id="vol-dir">
            <option value="ALL">All (Up &amp; Down)</option>
            <option value="UP">Enriched in {html.escape(meta['contrast_test'])} (logFC &gt; 0)</option>
            <option value="DOWN">Enriched in {html.escape(meta['contrast_reference'])} (logFC &lt; 0)</option>
          </select>
        </div>
        <div class="field">
          <label for="vol-search">Search Nhood ID / Index Cell</label>
          <input type="text" id="vol-search" placeholder="e.g. 42 or AAACCTG...">
        </div>
      </div>
      <details class="guide-box">
        <summary>Filter Guide — Neighbourhood Volcano, MA &amp; Per-Sample Drilldown</summary>
        <ul>
          <li><strong>Max SpatialFDR:</strong> Filters the table and highlights neighbourhoods passing Milo's spatially weighted FDR. Set to <code>1</code> to browse all tested neighbourhoods.</li>
          <li><strong>Click any point or table row</strong> to inspect that neighbourhood's exact cell counts across every individual sample in the drilldown bar chart below the table.</li>
        </ul>
      </details>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Neighbourhood Volcano Plot</h3>
            <p class="card-subtitle">logFC vs. &minus;log10(PValue) with empirical SpatialFDR boundary</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-volcano">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="vol-canvas" class="plot-canvas"></canvas>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>Passing ({html.escape(meta['contrast_test'])}-higher)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>Passing ({html.escape(meta['contrast_reference'])}-higher)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--purple);"></span>Passes SpatialFDR only</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--slate);"></span>Not passing</span>
            <span class="legend-item"><span class="legend-swatch ring"></span>Selected Nhood</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Upper-right (vermilion) and upper-left (blue) wings mark neighbourhoods with both strong fold changes and low p-values. The horizontal dashed line indicates the empirical raw <code>PValue</code> corresponding to your active <code>SpatialFDR</code> threshold (rather than misplotting <code>&minus;log10(FDR)</code> on a raw p-value axis).
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Neighbourhood MA Plot (Abundance vs. logFC)</h3>
            <p class="card-subtitle">Average normalized abundance (logCPM) vs. logFC</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-ma">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="ma-canvas" class="plot-canvas"></canvas>
          <div class="legend-bar">
            <span class="legend-item"><span class="legend-swatch" style="background:var(--up);"></span>Passing (Up)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--down);"></span>Passing (Down)</span>
            <span class="legend-item"><span class="legend-swatch" style="background:var(--slate);"></span>Not passing</span>
            <span class="legend-item"><span class="legend-swatch ring"></span>Selected Nhood</span>
          </div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Checks whether DA signals come from well-populated neighbourhoods (higher <code>logCPM</code>) or tiny sparse neighbourhoods. Background points should centre symmetrically around <code>logFC = 0</code> across the abundance spectrum when TMM/RLE normalization is well behaved.
        </div>
      </div>
    </div>

    <div class="card" id="nhood-drilldown-card" style="display:none;">
      <div class="card-header">
        <div>
          <h3 class="card-title" id="drill-title">Selected Neighbourhood Per-Sample Cell Counts</h3>
          <p class="card-subtitle" id="drill-sub"></p>
        </div>
        <button type="button" class="btn btn-sm" id="btn-export-drill-svg">Download SVG</button>
      </div>
      <div class="plot-wrap">
        <div id="drill-svg" class="svg-container"></div>
        <div class="legend-bar" id="drill-legend"></div>
      </div>
      <div class="interp-box">
        <strong>Interpretation:</strong> Shows raw cell counts contributing to this single kNN neighbourhood across every sample, coloured by contrast group. Reproducible DA hits exhibit consistent elevation across multiple biological replicates rather than a single outlier donor/sample.
      </div>
    </div>

    <div class="card">
      <div class="table-toolbar">
        <div>
          <h3 class="card-title">Filtered Neighbourhood Results Table</h3>
          <p class="card-subtitle">Click any row to inspect per-sample counts for that neighbourhood.</p>
        </div>
        <div style="display:flex;gap:8px;align-items:center;">
          <label style="font-size:12px;color:var(--text-muted);">Rows/page
            <select id="vol-page-size" style="margin-left:4px;padding:3px 6px;border:1px solid var(--border-strong);border-radius:4px;">
              <option value="25" selected>25</option>
              <option value="50">50</option>
              <option value="100">100</option>
            </select>
          </label>
          <button type="button" class="btn btn-sm btn-primary" id="btn-export-vol-csv">Export Filtered CSV</button>
        </div>
      </div>
      <div class="table-scroll">
        <table class="data-table" id="vol-table"></table>
      </div>
      <div class="pager" id="vol-pager"></div>
    </div>
  </section>

  <!-- TAB 4: SAMPLE & CELL COUNTS -->
  <section id="tab-counts" class="tab-panel">
    <div id="cnt-empty" class="card empty-state" style="display:none;">
      No post-filtering cell-type &times; sample count table was available.
    </div>
    <div id="cnt-wrap">
      <div class="filter-panel">
        <div class="filter-header">
          <h2 class="filter-title">Annotation &times; Sample Cell Counts Controls</h2>
        </div>
        <div class="filter-grid">
          <div class="field">
            <label for="cnt-scale">Heatmap Scale</label>
            <select id="cnt-scale">
              <option value="log10" selected>log10(Cells + 1)</option>
              <option value="raw">Raw Cell Counts</option>
              <option value="pct">% of Sample Composition</option>
            </select>
          </div>
          <div class="field">
            <label for="cnt-group">Group / Colour Samples By</label>
            <select id="cnt-group"></select>
          </div>
          <div class="field">
            <label for="cnt-mode">Sample Bar Mode</label>
            <select id="cnt-mode">
              <option value="prop" selected>100% Proportional Composition</option>
              <option value="abs">Absolute Cell Counts</option>
            </select>
          </div>
        </div>
      </div>

      <div class="grid-2">
        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Total Cells per Annotation</h3>
              <p class="card-subtitle">Stacked by experimental group</p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-cnt-ct">Download SVG</button>
          </div>
          <div class="plot-wrap">
            <div id="cnt-ct-svg" class="svg-container"></div>
            <div class="legend-bar" id="cnt-ct-leg"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Compares coarse annotation cell totals across groups before kNN neighbourhood decomposition. Even when coarse totals look balanced, Tab 2 &amp; Tab 3 can reveal localized sub-state shifts inside an annotation.
          </div>
        </div>

        <div class="card">
          <div class="card-header">
            <div>
              <h3 class="card-title">Per-Sample Cell Yield &amp; Composition</h3>
              <p class="card-subtitle">Inspect total cell capture balance across replicates</p>
            </div>
            <button type="button" class="btn btn-sm" id="btn-export-cnt-samp">Download SVG</button>
          </div>
          <div class="plot-wrap">
            <div id="cnt-samp-svg" class="svg-container"></div>
            <div class="legend-bar" id="cnt-samp-leg"></div>
          </div>
          <div class="interp-box">
            <strong>Interpretation:</strong> Large sample-to-sample differences in total captured cells are normalized via <code>{html.escape(meta['norm_method'])}</code> in <code>miloR::testNhoods</code>, but severely depleted samples (&lt; 200 cells) contribute high sampling noise.
          </div>
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Annotation &times; Sample Cell Counts Heatmap</h3>
            <p class="card-subtitle" id="cnt-hm-sub"></p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-cnt-hm">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="cnt-hm-svg" class="svg-container"></div>
          <div class="legend-bar" id="cnt-hm-leg"></div>
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <h3 class="card-title">Cell Counts Matrix</h3>
          <button type="button" class="btn btn-sm btn-primary" id="btn-export-cnt-csv">Export Counts CSV</button>
        </div>
        <div class="table-scroll">
          <table class="data-table" id="cnt-table"></table>
        </div>
      </div>
    </div>
  </section>

  <!-- TAB 5: MILO QC & DIAGNOSTICS -->
  <section id="tab-qc" class="tab-panel">
    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Neighbourhood Size Distribution</h3>
            <p class="card-subtitle">Compared against Milo's 5 &times; N_samples target</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-qc-size">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="qc-size-svg" class="svg-container"></div>
          <div class="legend-bar" id="qc-size-leg"></div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> If the observed median neighbourhood size sits well below <code>5 &times; N_samples</code> (vermilion dashed line), many sample counts per neighbourhood will be zero, reducing NB-GLM power; increase <code>--neighbors</code> (<code>k</code>). If neighbourhoods are overly huge, local sub-state resolution blurs; decrease <code>--neighbors</code>.
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Neighbourhood Annotation Purity Distribution</h3>
            <p class="card-subtitle">Fraction of cells sharing each neighbourhood's majority label</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-qc-pur">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="qc-pur-svg" class="svg-container"></div>
          <div class="legend-bar" id="qc-pur-leg"></div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> A strong peak near <code>1.0</code> means neighbourhoods sit cleanly within discrete annotations. Neighbourhoods left of the dashed purity threshold are assigned <code>Mixed</code>.
        </div>
      </div>
    </div>

    <div class="grid-2">
      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Unadjusted P-value Histogram</h3>
            <p class="card-subtitle">Calibration &amp; global signal diagnostic</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-qc-phist">Download SVG</button>
        </div>
        <div class="plot-wrap">
          <div id="qc-phist-svg" class="svg-container"></div>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Under no abundance change, p-values are roughly flat/uniform across <code>[0, 1]</code>. A sharp spike near <code>0</code> above a flat baseline indicates genuine differential abundance; a strong U-shape or right-skew suggests over-dispersion or unmodeled batch structure.
        </div>
      </div>

      <div class="card">
        <div class="card-header">
          <div>
            <h3 class="card-title">Neighbourhood P-value QQ Plot</h3>
            <p class="card-subtitle">Expected vs. observed &minus;log10(PValue)</p>
          </div>
          <button type="button" class="btn btn-sm" id="btn-export-qc-qq">Download PNG</button>
        </div>
        <div class="plot-wrap">
          <canvas id="qc-qq-canvas" class="plot-canvas" style="height:340px;"></canvas>
        </div>
        <div class="interp-box">
          <strong>Interpretation:</strong> Points tracking the diagonal <code>y = x</code> dashed line match the uniform null expectation; upward deflection in the right tail reflects enrichment of differentially abundant neighbourhoods.
        </div>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <h3 class="card-title">Validated Sample Design Table</h3>
        <button type="button" class="btn btn-sm" id="btn-export-design-csv">Export CSV</button>
      </div>
      <div class="table-scroll">
        <table class="data-table" id="qc-design-table"></table>
      </div>
    </div>

    <div class="card">
      <div class="card-header">
        <h3 class="card-title">Automated Milo QC Diagnostics Log</h3>
        <button type="button" class="btn btn-sm" id="btn-copy-qc">Copy Text</button>
      </div>
      <pre id="qc-diag-pre" class="diag-text"></pre>
    </div>
  </section>
</main>
<div id="tooltip"></div>
"""


def build_da_report_javascript():
    """Return the self-contained vanilla ES6 JavaScript engine for the Milo DA HTML explorer."""
    return r"""
(function() {
  "use strict";

  const DATA = JSON.parse(document.getElementById("da-data").textContent);
  const META = DATA.meta;
  const DEFAULTS = META.defaults || {};

  const PALETTE = [
    "#0072B2", "#D55E00", "#009E73", "#CC79A7",
    "#E69F00", "#56B4E9", "#332288", "#117733",
    "#882255", "#44AA99", "#8c564b", "#000000"
  ];
  const COLORS = {
    up: "#D55E00", down: "#0072B2", ok: "#009E73",
    purple: "#9b4d96", gold: "#E69F00", slate: "#cbd5e1",
    text: "#14213d", muted: "#52627a", grid: "#e6ecf3", axis: "#94a3b8"
  };

  function unpack(tbl) {
    if (!tbl || !Array.isArray(tbl.columns) || !Array.isArray(tbl.rows)) return [];
    const cols = tbl.columns;
    return tbl.rows.map(r => {
      const o = {};
      for (let i = 0; i < cols.length; i++) o[cols[i]] = r[i];
      return o;
    });
  }

  const NHOODS = unpack(DATA.nhoods);
  const EDGES = unpack(DATA.edges);
  const DESIGN = unpack(DATA.sample_design);

  // Map Nhood ID -> row index in nhood_counts
  const NHOOD_COUNTS_MAP = {};
  if (DATA.nhood_counts && Array.isArray(DATA.nhood_counts.nhoods)) {
    DATA.nhood_counts.nhoods.forEach((nhId, idx) => {
      NHOOD_COUNTS_MAP[nhId] = DATA.nhood_counts.matrix[idx];
    });
  }

  const STATE = {
    activeTab: "overview",
    selectedNhood: NHOODS.length ? NHOODS[0].Nhood : null,
    ovSort: { col: "n_sig", asc: false },
    volSort: { col: "SpatialFDR", asc: true },
    volPage: 1,
    volPageSize: 25
  };

  function escHtml(s) {
    if (s === null || s === undefined) return "";
    return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }
  function isFin(v) { return typeof v === "number" && Number.isFinite(v); }
  function numOr(v, fb) {
    if (v === null || v === undefined || v === "") return fb;
    const n = Number(v);
    return Number.isFinite(n) ? n : fb;
  }
  function fmtNum(v, d = 3) { return isFin(v) ? v.toFixed(d) : "—"; }
  function fmtInt(v) { return isFin(v) ? Math.round(v).toLocaleString() : "—"; }
  function fmtP(v) {
    if (!isFin(v)) return "—";
    if (v === 0) return "< 1e-300";
    return v < 0.001 ? v.toExponential(2) : v.toFixed(4);
  }

  function liveLabel(nh, minPurity) {
    const frac = isFin(nh.nhood_annotation_frac) ? nh.nhood_annotation_frac : 1.0;
    const maj = nh.nhood_annotation_majority || nh.nhood_annotation || "Unknown";
    return frac >= minPurity ? maj : "Mixed";
  }

  function sortRows(rows, col, asc) {
    const dir = asc ? 1 : -1;
    return rows.slice().sort((a, b) => {
      const va = a[col], vb = b[col];
      if (va == null && vb == null) return 0;
      if (va == null) return 1;
      if (vb == null) return -1;
      if (isFin(va) && isFin(vb)) return va === vb ? 0 : (va < vb ? -dir : dir);
      return String(va).localeCompare(String(vb)) * dir;
    });
  }

  function niceTicks(lo, hi, count = 5) {
    if (!Number.isFinite(lo) || !Number.isFinite(hi)) return [0];
    if (lo === hi) return [lo];
    const step0 = (hi - lo) / Math.max(1, count);
    const mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const norm = step0 / mag;
    const step = norm >= 5 ? 5 * mag : (norm >= 2 ? 2 * mag : mag);
    const start = Math.ceil(lo / step) * step;
    const out = [];
    for (let v = start; v <= hi + step * 1e-6; v += step) {
      out.push(Math.abs(v) < step * 1e-9 ? 0 : Number(v.toPrecision(6)));
      if (out.length > 20) break;
    }
    return out.length ? out : [lo, hi];
  }

  const tooltipEl = document.getElementById("tooltip");
  function showTooltip(evt, title, pairs) {
    let h = `<div class="tt-title">${escHtml(title)}</div>`;
    for (const [k, v] of pairs) h += `<div class="tt-row"><span class="tt-k">${escHtml(k)}</span><span class="tt-v">${escHtml(v)}</span></div>`;
    tooltipEl.innerHTML = h;
    tooltipEl.style.display = "block";
    const pad = 14, w = tooltipEl.offsetWidth || 240, th = tooltipEl.offsetHeight || 120;
    let l = evt.clientX + pad, t = evt.clientY + pad;
    if (l + w > window.innerWidth - 10) l = evt.clientX - w - pad;
    if (t + th > window.innerHeight - 10) t = evt.clientY - th - pad;
    tooltipEl.style.left = Math.max(8, l) + "px";
    tooltipEl.style.top = Math.max(8, t) + "px";
  }
  function hideTooltip() { tooltipEl.style.display = "none"; }

  function downloadBlob(blob, name) {
    const u = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = u; a.download = name;
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(u), 1000);
  }
  function exportCsv(rows, cols, filename) {
    const esc = v => {
      if (v === null || v === undefined) return "";
      const s = String(v);
      return /[",\n\r]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
    };
    const lines = [cols.map(esc).join(",")];
    for (const r of rows) lines.push(cols.map(c => esc(r[c])).join(","));
    downloadBlob(new Blob([lines.join("\n")], { type: "text/csv;charset=utf-8;" }), filename);
  }
  function exportCanvasPng(id, filename) {
    const c = document.getElementById(id);
    if (c) c.toBlob(b => { if (b) downloadBlob(b, filename); }, "image/png");
  }
  function exportSvg(containerId, filename) {
    const svg = document.querySelector("#" + containerId + " svg");
    if (!svg) return;
    downloadBlob(new Blob([new XMLSerializer().serializeToString(svg)], { type: "image/svg+xml;charset=utf-8;" }), filename);
  }

  function fillSelect(el, opts, sel) {
    el.innerHTML = "";
    for (const o of opts) {
      const opt = document.createElement("option");
      opt.value = o.value; opt.textContent = o.label;
      el.appendChild(opt);
    }
    if (sel !== undefined && Array.from(el.options).some(x => x.value === sel)) el.value = sel;
  }

  function divergingColor(val, vmax) {
    if (!isFin(val)) return "#e2e8f0";
    const t = Math.max(-1, Math.min(1, val / (vmax || 1)));
    if (t >= 0) {
      const r = Math.round(248 - t * (248 - 213));
      const g = Math.round(250 - t * (250 - 94));
      const b = Math.round(252 - t * (252 - 0));
      return `rgb(${r},${g},${b})`;
    } else {
      const a = -t;
      const r = Math.round(248 - a * (248 - 0));
      const g = Math.round(250 - a * (250 - 114));
      const b = Math.round(252 - a * (252 - 178));
      return `rgb(${r},${g},${b})`;
    }
  }

  // Reusable HiDPI Canvas scatter / beeswarm / graph hit-test registry
  const canvasReg = {};
  function bindCanvasHover(canvasId) {
    const canvas = document.getElementById(canvasId);
    if (!canvas || canvas.dataset.bound) return;
    canvas.dataset.bound = "1";
    canvas.addEventListener("mousemove", evt => {
      const reg = canvasReg[canvasId];
      if (!reg || !reg.pts || !reg.pts.length) { hideTooltip(); return; }
      const rect = canvas.getBoundingClientRect();
      const mx = evt.clientX - rect.left, my = evt.clientY - rect.top;
      let best = null, bestD2 = 169;
      for (let i = reg.pts.length - 1; i >= 0; i--) {
        const p = reg.pts[i];
        const dx = p.px - mx, dy = p.py - my;
        const d2 = dx * dx + dy * dy;
        if (d2 < bestD2) { bestD2 = d2; best = p; }
      }
      if (best && reg.tooltipFn) {
        const tt = reg.tooltipFn(best.raw);
        showTooltip(evt, tt.title, tt.rows);
      } else hideTooltip();
    });
    canvas.addEventListener("mouseleave", hideTooltip);
    canvas.addEventListener("click", evt => {
      const reg = canvasReg[canvasId];
      if (!reg || !reg.pts || !reg.onClick) return;
      const rect = canvas.getBoundingClientRect();
      const mx = evt.clientX - rect.left, my = evt.clientY - rect.top;
      let best = null, bestD2 = 169;
      for (let i = reg.pts.length - 1; i >= 0; i--) {
        const p = reg.pts[i];
        const dx = p.px - mx, dy = p.py - my;
        const d2 = dx * dx + dy * dy;
        if (d2 < bestD2) { bestD2 = d2; best = p; }
      }
      if (best) reg.onClick(best.raw);
    });
  }

  function renderScatter(canvasId, cfg) {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const rect = canvas.getBoundingClientRect();
    const W = Math.max(320, rect.width || 600);
    const H = Math.max(260, rect.height || 420);
    canvas.width = Math.round(W * dpr);
    canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#fff";
    ctx.fillRect(0, 0, W, H);

    const pad = cfg.pad || { top: 20, right: 22, bottom: 46, left: 62 };
    const pw = W - pad.left - pad.right, ph = H - pad.top - pad.bottom;
    const pts = cfg.points || [];
    if (!pts.length) {
      ctx.fillStyle = COLORS.muted;
      ctx.font = "13px -apple-system, sans-serif";
      ctx.textAlign = "center";
      ctx.fillText("No neighbourhoods match active filters.", W / 2, H / 2);
      canvasReg[canvasId] = { pts: [] };
      return;
    }

    let xMin = Infinity, xMax = -Infinity, yMin = Infinity, yMax = -Infinity;
    for (const p of pts) {
      if (p.x < xMin) xMin = p.x; if (p.x > xMax) xMax = p.x;
      if (p.y < yMin) yMin = p.y; if (p.y > yMax) yMax = p.y;
    }
    if (cfg.symX) { const m = Math.max(Math.abs(xMin), Math.abs(xMax), 0.8); xMin = -m; xMax = m; }
    if (cfg.yDomain) { yMin = cfg.yDomain[0]; yMax = cfg.yDomain[1]; }
    else {
      if (cfg.yFloor !== undefined) yMin = Math.min(yMin, cfg.yFloor);
      const ys = (yMax - yMin) || 1;
      yMin -= ys * 0.03; yMax += ys * 0.07;
    }
    const xs = (xMax - xMin) || 1;
    xMin -= xs * 0.05; xMax += xs * 0.05;

    const sx = x => pad.left + ((x - xMin) / (xMax - xMin)) * pw;
    const sy = y => pad.top + ph - ((y - yMin) / (yMax - yMin)) * ph;

    const xTicks = niceTicks(xMin, xMax, 6);
    const yTicks = cfg.yCategories ? cfg.yCategories.map((_, i) => i) : niceTicks(yMin, yMax, 5);

    ctx.strokeStyle = COLORS.grid;
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (const xt of xTicks) { const px = sx(xt); ctx.moveTo(px, pad.top); ctx.lineTo(px, pad.top + ph); }
    for (const yt of yTicks) { const py = sy(yt); ctx.moveTo(pad.left, py); ctx.lineTo(pad.left + pw, py); }
    ctx.stroke();

    ctx.save();
    ctx.beginPath(); ctx.rect(pad.left, pad.top, pw, ph); ctx.clip();
    if (cfg.vLines) {
      for (const vl of cfg.vLines) {
        if (!isFin(vl.val)) continue;
        ctx.save();
        ctx.strokeStyle = vl.color || "#475569";
        ctx.lineWidth = vl.width || 1.1;
        if (vl.dash) ctx.setLineDash(vl.dash);
        ctx.beginPath(); ctx.moveTo(sx(vl.val), pad.top); ctx.lineTo(sx(vl.val), pad.top + ph); ctx.stroke();
        ctx.restore();
      }
    }
    if (cfg.hLines) {
      for (const hl of cfg.hLines) {
        if (!isFin(hl.val)) continue;
        ctx.save();
        ctx.strokeStyle = hl.color || "#475569";
        ctx.lineWidth = hl.width || 1.1;
        if (hl.dash) ctx.setLineDash(hl.dash);
        ctx.beginPath(); ctx.moveTo(pad.left, sy(hl.val)); ctx.lineTo(pad.left + pw, sy(hl.val)); ctx.stroke();
        ctx.restore();
      }
    }
    if (cfg.diagonal) {
      const lo = Math.max(xMin, yMin), hi = Math.min(xMax, yMax);
      ctx.save(); ctx.strokeStyle = "#334155"; ctx.setLineDash([5, 4]);
      ctx.beginPath(); ctx.moveTo(sx(lo), sy(lo)); ctx.lineTo(sx(hi), sy(hi)); ctx.stroke();
      ctx.restore();
    }

    const ordered = pts.slice().sort((a, b) => (a.z || 0) - (b.z || 0));
    const projected = [];
    for (const p of ordered) {
      const px = sx(p.x), py = sy(p.y), r = p.r || 3.2;
      ctx.globalAlpha = p.alpha !== undefined ? p.alpha : 0.82;
      ctx.fillStyle = p.color || COLORS.slate;
      ctx.beginPath(); ctx.arc(px, py, r, 0, Math.PI * 2); ctx.fill();
      if (p.selected) {
        ctx.globalAlpha = 1; ctx.strokeStyle = COLORS.gold; ctx.lineWidth = 2.4;
        ctx.beginPath(); ctx.arc(px, py, r + 2.6, 0, Math.PI * 2); ctx.stroke();
      }
      projected.push({ px, py, r, raw: p.raw });
    }
    ctx.globalAlpha = 1;

    if (cfg.medians) {
      ctx.strokeStyle = "#0f172a"; ctx.lineWidth = 2.6;
      for (const m of cfg.medians) {
        if (!isFin(m.x)) continue;
        const px = sx(m.x), py = sy(m.y);
        ctx.beginPath(); ctx.moveTo(px, py - 8); ctx.lineTo(px, py + 8); ctx.stroke();
      }
    }
    ctx.restore();

    ctx.strokeStyle = COLORS.axis; ctx.strokeRect(pad.left, pad.top, pw, ph);
    ctx.fillStyle = COLORS.muted; ctx.font = "11px -apple-system, sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    for (const xt of xTicks) {
      const px = sx(xt);
      if (px >= pad.left - 2 && px <= pad.left + pw + 2) ctx.fillText(String(xt), px, pad.top + ph + 6);
    }
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    if (cfg.yCategories) {
      cfg.yCategories.forEach((lbl, i) => {
        const s = lbl.length > 22 ? lbl.slice(0, 20) + "…" : lbl;
        ctx.fillText(s, pad.left - 7, sy(i));
      });
    } else {
      for (const yt of yTicks) {
        const py = sy(yt);
        if (py >= pad.top - 2 && py <= pad.top + ph + 2) ctx.fillText(String(yt), pad.left - 7, py);
      }
    }

    ctx.fillStyle = COLORS.text; ctx.font = "600 12px -apple-system, sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText(cfg.xLabel || "", pad.left + pw / 2, H - 5);
    if (cfg.yLabel) {
      ctx.save(); ctx.translate(15, pad.top + ph / 2); ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center"; ctx.textBaseline = "top"; ctx.fillText(cfg.yLabel, 0, 0); ctx.restore();
    }

    canvasReg[canvasId] = { pts: projected, tooltipFn: cfg.tooltipFn, onClick: cfg.onClick };
    bindCanvasHover(canvasId);
  }

  function nhoodTooltip(nh, purity) {
    return {
      title: `Neighbourhood #${nh.Nhood} (${liveLabel(nh, purity)})`,
      rows: [
        ["logFC", fmtNum(nh.logFC, 3)],
        ["SpatialFDR", fmtP(nh.SpatialFDR)],
        ["Nominal PValue", fmtP(nh.PValue)],
        ["BH-FDR", fmtP(nh.FDR)],
        ["Nhood_size (cells)", fmtInt(nh.Nhood_size)],
        ["logCPM", fmtNum(nh.logCPM, 2)],
        ["Majority label", `${nh.nhood_annotation_majority} (${fmtNum((nh.nhood_annotation_frac || 0) * 100, 1)}%)`],
        ["Index cell", String(nh.index_cell || "—")]
      ]
    };
  }

  // -------------------------------------------------------------------------
  // TAB 1: Overview & DA Beeswarm
  // -------------------------------------------------------------------------
  // Deterministic jitter per neighbourhood for beeswarm stability
  const JITTER = NHOODS.map((_, i) => (((i * 2654435761) % 1000) / 1000 - 0.5) * 0.54);

  function initOverview() {
    document.getElementById("ov-fdr").value = DEFAULTS.fdr ?? 0.05;
    document.getElementById("ov-lfc").value = DEFAULTS.min_logfc ?? 0.5;
    document.getElementById("ov-purity").value = DEFAULTS.min_purity ?? 0.70;
    document.getElementById("ov-manifest-pre").textContent = JSON.stringify(DATA.manifest || {}, null, 2);

    for (const id of ["ov-fdr", "ov-lfc", "ov-purity", "ov-search", "ov-hide-mixed"]) {
      document.getElementById(id).addEventListener("input", renderOverview);
      document.getElementById(id).addEventListener("change", renderOverview);
    }
    document.getElementById("ov-reset").addEventListener("click", () => {
      document.getElementById("ov-fdr").value = DEFAULTS.fdr ?? 0.05;
      document.getElementById("ov-lfc").value = DEFAULTS.min_logfc ?? 0.5;
      document.getElementById("ov-purity").value = DEFAULTS.min_purity ?? 0.70;
      document.getElementById("ov-search").value = "";
      document.getElementById("ov-hide-mixed").checked = false;
      renderOverview();
    });
    document.getElementById("btn-export-ov-bar").addEventListener("click", () => exportSvg("ov-bar-svg", "DA_significant_by_annotation.svg"));
    document.getElementById("btn-export-beeswarm").addEventListener("click", () => exportCanvasPng("ov-beeswarm-canvas", "DA_beeswarm.png"));
    renderOverview();
  }

  function renderOverview() {
    const maxFdr = Math.max(0, Math.min(1, numOr(document.getElementById("ov-fdr").value, 0.05)));
    const minLfc = Math.max(0, numOr(document.getElementById("ov-lfc").value, 0.5));
    const minPurity = Math.max(0, Math.min(1, numOr(document.getElementById("ov-purity").value, 0.7)));
    const search = document.getElementById("ov-search").value.trim().toLowerCase();
    const hideMixed = document.getElementById("ov-hide-mixed").checked;

    const groups = new Map();
    const activeNhoods = [];
    NHOODS.forEach((nh, idx) => {
      const ann = liveLabel(nh, minPurity);
      if (hideMixed && ann === "Mixed") return;
      if (search && !ann.toLowerCase().includes(search)) return;
      const sig = isFin(nh.SpatialFDR) && nh.SpatialFDR < maxFdr && isFin(nh.logFC) && Math.abs(nh.logFC) >= minLfc;
      activeNhoods.push({ nh, ann, sig, jitter: JITTER[idx] });
      if (!groups.has(ann)) groups.set(ann, { annotation: ann, n_nhoods: 0, n_sig: 0, n_up: 0, n_down: 0, lfcs: [], p005: 0, fracs: [] });
      const g = groups.get(ann);
      g.n_nhoods++;
      if (isFin(nh.logFC)) g.lfcs.push(nh.logFC);
      if (isFin(nh.PValue) && nh.PValue < 0.05) g.p005++;
      if (isFin(nh.nhood_annotation_frac)) g.fracs.push(nh.nhood_annotation_frac);
      if (sig) {
        g.n_sig++;
        if (nh.logFC > 0) g.n_up++; else if (nh.logFC < 0) g.n_down++;
      }
    });

    const summaryRows = Array.from(groups.values()).map(g => {
      const sLfc = g.lfcs.slice().sort((a, b) => a - b);
      const mid = Math.floor(sLfc.length / 2);
      const med = sLfc.length ? (sLfc.length % 2 ? sLfc[mid] : (sLfc[mid - 1] + sLfc[mid]) / 2) : 0;
      const meanPurity = g.fracs.length ? g.fracs.reduce((a, b) => a + b, 0) / g.fracs.length : 0;
      return {
        annotation: g.annotation,
        n_nhoods: g.n_nhoods,
        n_sig: g.n_sig,
        n_up: g.n_up,
        n_down: g.n_down,
        median_logFC: med,
        pct_p005: g.n_nhoods ? (100 * g.p005) / g.n_nhoods : 0,
        mean_purity: 100 * meanPurity
      };
    });

    document.getElementById("badge-overview").textContent = String(summaryRows.length);
    const totSig = summaryRows.reduce((s, r) => s + r.n_sig, 0);
    const totUp = summaryRows.reduce((s, r) => s + r.n_up, 0);
    const totDn = summaryRows.reduce((s, r) => s + r.n_down, 0);
    const diag = DATA.diagnostics || {};
    const qcStatus = diag.qc_status || "OK";
    const qcClass = qcStatus === "OK" ? "pill-ok" : (qcStatus === "CHECK" ? "pill-check" : "pill-review");

    document.getElementById("ov-kpis").innerHTML = `
      <div class="kpi-card">
        <div class="kpi-label">Cells &amp; Replicates</div>
        <div class="kpi-value">${(META.n_cells || 0).toLocaleString()}</div>
        <div class="kpi-sub">${META.n_samples} samples (${escHtml(META.contrast_test)} vs ${escHtml(META.contrast_reference)})</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Milo Neighbourhoods</div>
        <div class="kpi-value">${NHOODS.length.toLocaleString()}</div>
        <div class="kpi-sub">Median size: ${diag.median_nhood_size ?? "—"} cells (5&times;N target: ${diag.recommended_nhood_size ?? "—"})</div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Active DA Neighbourhoods</div>
        <div class="kpi-value">${totSig.toLocaleString()}</div>
        <div class="kpi-sub"><span style="color:var(--up);font-weight:600;">▲ ${totUp} ${escHtml(META.contrast_test)}</span> · <span style="color:var(--down);font-weight:600;">▼ ${totDn} ${escHtml(META.contrast_reference)}</span></div>
      </div>
      <div class="kpi-card">
        <div class="kpi-label">Milo QC Triage</div>
        <div class="kpi-value"><span class="status-pill ${qcClass}">${escHtml(qcStatus)}</span></div>
        <div class="kpi-sub">Mixed (&lt;${Math.round(minPurity * 100)}% purity): ${NHOODS.filter(n => liveLabel(n, minPurity) === "Mixed").length} nhoods</div>
      </div>
    `;

    document.getElementById("ov-bar-sub").textContent = `SpatialFDR < ${maxFdr}, |logFC| ≥ ${minLfc}`;
    document.getElementById("ov-bee-sub").textContent = `${activeNhoods.length.toLocaleString()} neighbourhoods ordered by median logFC`;

    // 1A. Diverging bar chart SVG
    const barEl = document.getElementById("ov-bar-svg");
    const byTotal = summaryRows.slice().sort((a, b) => b.n_sig - a.n_sig || Math.abs(b.median_logFC) - Math.abs(a.median_logFC));
    if (!byTotal.length) {
      barEl.innerHTML = `<div class="empty-state">No annotations match active filters.</div>`;
    } else {
      const rowH = 27, padL = 170, padR = 28, padT = 18, padB = 32, w = 620;
      const h = Math.max(170, padT + padB + byTotal.length * rowH);
      const maxSide = Math.max(1, ...byTotal.map(r => Math.max(r.n_up, r.n_down)));
      const midX = padL + (w - padL - padR) / 2;
      const halfW = (w - padL - padR) / 2 - 24;
      let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,sans-serif;">`;
      svg += `<rect width="${w}" height="${h}" fill="#fff"/>`;
      svg += `<line x1="${midX}" y1="${padT - 4}" x2="${midX}" y2="${h - padB}" stroke="#64748b" stroke-width="1.2"/>`;
      byTotal.forEach((r, i) => {
        const y = padT + i * rowH;
        const dw = (r.n_down / maxSide) * halfW, uw = (r.n_up / maxSide) * halfW;
        const lbl = r.annotation.length > 23 ? r.annotation.slice(0, 21) + "…" : r.annotation;
        svg += `<g class="ov-bar-g" data-ann="${escHtml(r.annotation)}" style="cursor:pointer;">`;
        svg += `<text x="${padL - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="11.5" fill="#14213d">${escHtml(lbl)}</text>`;
        if (r.n_down > 0) {
          svg += `<rect x="${midX - dw}" y="${y + 5}" width="${dw}" height="${rowH - 10}" rx="2" fill="${COLORS.down}"/>`;
          svg += `<text x="${midX - dw - 4}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="10.5" fill="#00507d">${r.n_down}</text>`;
        }
        if (r.n_up > 0) {
          svg += `<rect x="${midX}" y="${y + 5}" width="${uw}" height="${rowH - 10}" rx="2" fill="${COLORS.up}"/>`;
          svg += `<text x="${midX + uw + 4}" y="${y + rowH / 2 + 4}" text-anchor="start" font-size="10.5" fill="#9c4200">${r.n_up}</text>`;
        }
        svg += `</g>`;
      });
      svg += `</svg>`;
      barEl.innerHTML = svg;
      barEl.querySelectorAll(".ov-bar-g").forEach(g => {
        g.addEventListener("click", () => jumpToVolcano(g.dataset.ann));
      });
    }

    // 1B. DA Beeswarm Canvas
    const byMed = summaryRows.slice().sort((a, b) => a.median_logFC - b.median_logFC);
    const catNames = byMed.map(r => r.annotation);
    const catIdx = {};
    catNames.forEach((c, i) => { catIdx[c] = i; });
    const beePts = activeNhoods
      .filter(item => isFin(item.nh.logFC) && catIdx[item.ann] !== undefined)
      .map(item => ({
        x: item.nh.logFC,
        y: catIdx[item.ann] + item.jitter,
        color: item.sig ? (item.nh.logFC >= 0 ? COLORS.up : COLORS.down) : COLORS.slate,
        z: item.sig ? 2 : 0,
        r: item.sig ? 3.8 : 2.5,
        alpha: item.sig ? 0.9 : 0.45,
        selected: item.nh.Nhood === STATE.selectedNhood,
        raw: item.nh
      }));
    const vLines = [{ val: 0, color: "#334155", width: 1.2 }];
    if (minLfc > 0) {
      vLines.push({ val: minLfc, color: COLORS.up, dash: [4, 4] });
      vLines.push({ val: -minLfc, color: COLORS.down, dash: [4, 4] });
    }
    renderScatter("ov-beeswarm-canvas", {
      points: beePts,
      pad: { top: 18, right: 20, bottom: 44, left: 155 },
      xLabel: `Neighbourhood logFC (${META.contrast_test} vs ${META.contrast_reference})`,
      symX: true,
      yDomain: [-0.6, Math.max(0.6, catNames.length - 0.4)],
      yCategories: catNames,
      vLines,
      medians: byMed.map((r, i) => ({ x: r.median_logFC, y: i })),
      tooltipFn: nh => nhoodTooltip(nh, minPurity),
      onClick: nh => { STATE.selectedNhood = nh.Nhood; jumpToVolcano("ALL", nh.Nhood); }
    });

    // Summary Table
    const cols = [
      { key: "annotation", label: "Annotation", num: false },
      { key: "n_nhoods", label: "Neighbourhoods", num: true },
      { key: "n_sig", label: "Active Sig DA", num: true },
      { key: "n_up", label: `${META.contrast_test}-Higher`, num: true },
      { key: "n_down", label: `${META.contrast_reference}-Higher`, num: true },
      { key: "median_logFC", label: "Median logFC", num: true },
      { key: "pct_p005", label: "% Nominal P<0.05", num: true },
      { key: "mean_purity", label: "Mean Purity %", num: true }
    ];
    const sorted = sortRows(summaryRows, STATE.ovSort.col, STATE.ovSort.asc);
    const tbl = document.getElementById("ov-table");
    let h = "<thead><tr>" + cols.map(c =>
      `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${escHtml(c.label)}<span class="sort-ind">${STATE.ovSort.col === c.key ? (STATE.ovSort.asc ? "▲" : "▼") : ""}</span></th>`
    ).join("") + "</tr></thead><tbody>";
    for (const r of sorted) {
      h += `<tr>
        <td><a href="#" class="ov-ann-link" data-ann="${escHtml(r.annotation)}"><strong>${escHtml(r.annotation)}</strong></a></td>
        <td class="num">${fmtInt(r.n_nhoods)}</td>
        <td class="num"><strong>${fmtInt(r.n_sig)}</strong></td>
        <td class="num" style="color:var(--up);">${fmtInt(r.n_up)}</td>
        <td class="num" style="color:var(--down);">${fmtInt(r.n_down)}</td>
        <td class="num">${fmtNum(r.median_logFC, 3)}</td>
        <td class="num">${fmtNum(r.pct_p005, 1)}%</td>
        <td class="num">${fmtNum(r.mean_purity, 1)}%</td>
      </tr>`;
    }
    h += "</tbody>";
    tbl.innerHTML = h;
    tbl.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const c = th.dataset.col;
        if (STATE.ovSort.col === c) STATE.ovSort.asc = !STATE.ovSort.asc;
        else { STATE.ovSort.col = c; STATE.ovSort.asc = c === "annotation"; }
        renderOverview();
      });
    });
    tbl.querySelectorAll(".ov-ann-link").forEach(a => {
      a.addEventListener("click", e => { e.preventDefault(); jumpToVolcano(a.dataset.ann); });
    });
    document.getElementById("btn-export-ov-csv").onclick = () => exportCsv(sorted, cols.map(c => c.key), "DA_annotation_summary.csv");
  }

  // -------------------------------------------------------------------------
  // TAB 2: Neighbourhood Graph Explorer
  // -------------------------------------------------------------------------
  function initGraphTab() {
    document.getElementById("badge-graph").textContent = String(NHOODS.length);
    document.getElementById("gr-fdr").value = DEFAULTS.fdr ?? 0.05;
    document.getElementById("gr-pval").value = DEFAULTS.nominal_p ?? 0.05;
    document.getElementById("gr-lfc").value = DEFAULTS.min_logfc ?? 0.5;

    const anns = Array.from(new Set(NHOODS.map(n => n.nhood_annotation))).sort();
    fillSelect(document.getElementById("gr-annot"), [{ value: "ALL", label: "All Annotations" }].concat(anns.map(a => ({ value: a, label: a }))), "ALL");

    for (const id of ["gr-mode", "gr-fdr", "gr-pval", "gr-lfc", "gr-annot", "gr-scale-size"]) {
      document.getElementById(id).addEventListener("input", renderGraphTab);
      document.getElementById(id).addEventListener("change", renderGraphTab);
    }
    document.getElementById("gr-overlap").addEventListener("input", e => {
      document.getElementById("gr-overlap-val").textContent = e.target.value;
      renderGraphTab();
    });
    document.getElementById("gr-reset").addEventListener("click", () => {
      document.getElementById("gr-mode").value = "fdr";
      document.getElementById("gr-fdr").value = DEFAULTS.fdr ?? 0.05;
      document.getElementById("gr-pval").value = DEFAULTS.nominal_p ?? 0.05;
      document.getElementById("gr-lfc").value = DEFAULTS.min_logfc ?? 0.5;
      document.getElementById("gr-annot").value = "ALL";
      document.getElementById("gr-overlap").value = 5;
      document.getElementById("gr-overlap-val").textContent = "5";
      document.getElementById("gr-scale-size").checked = true;
      renderGraphTab();
    });
    document.getElementById("btn-export-gr-da").addEventListener("click", () => exportCanvasPng("gr-da-canvas", "nhood_graph_DA.png"));
    document.getElementById("btn-export-gr-ann").addEventListener("click", () => exportCanvasPng("gr-ann-canvas", "nhood_graph_annotations.png"));
  }

  function drawGraphCanvas(canvasId, nodeStyleFn, minOverlap, scaleSize) {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const rect = canvas.getBoundingClientRect();
    const W = Math.max(320, rect.width || 600), H = Math.max(320, rect.height || 470);
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#fff"; ctx.fillRect(0, 0, W, H);
    if (!NHOODS.length) return;

    const pad = 26;
    let xMin = Infinity, xMax = -Infinity, yMin = Infinity, yMax = -Infinity, maxSize = 1;
    for (const n of NHOODS) {
      if (isFin(n.x_coord)) { if (n.x_coord < xMin) xMin = n.x_coord; if (n.x_coord > xMax) xMax = n.x_coord; }
      if (isFin(n.y_coord)) { if (n.y_coord < yMin) yMin = n.y_coord; if (n.y_coord > yMax) yMax = n.y_coord; }
      if (isFin(n.Nhood_size) && n.Nhood_size > maxSize) maxSize = n.Nhood_size;
    }
    const xs = (xMax - xMin) || 1, ys = (yMax - yMin) || 1;
    const sx = x => pad + ((x - xMin) / xs) * (W - 2 * pad);
    const sy = y => H - pad - ((y - yMin) / ys) * (H - 2 * pad);

    const posByNhood = {};
    for (const n of NHOODS) posByNhood[n.Nhood] = [sx(n.x_coord || 0), sy(n.y_coord || 0)];

    // Draw overlap edges
    ctx.strokeStyle = "rgba(148, 163, 184, 0.28)";
    ctx.lineWidth = 0.7;
    ctx.beginPath();
    for (const e of EDGES) {
      if ((e.overlap || 0) < minOverlap) continue;
      const p1 = posByNhood[e.from_nhood], p2 = posByNhood[e.to_nhood];
      if (p1 && p2) { ctx.moveTo(p1[0], p1[1]); ctx.lineTo(p2[0], p2[1]); }
    }
    ctx.stroke();

    const styled = NHOODS.map(n => {
      const st = nodeStyleFn(n);
      const r = scaleSize ? (3.0 + 6.5 * Math.sqrt((n.Nhood_size || 10) / maxSize)) : 4.6;
      return { n, st, r, px: posByNhood[n.Nhood][0], py: posByNhood[n.Nhood][1] };
    }).sort((a, b) => (a.st.z || 0) - (b.st.z || 0));

    const projected = [];
    for (const item of styled) {
      ctx.globalAlpha = item.st.alpha ?? 0.88;
      ctx.fillStyle = item.st.color;
      ctx.beginPath(); ctx.arc(item.px, item.py, item.r, 0, Math.PI * 2); ctx.fill();
      if (item.st.stroke) {
        ctx.strokeStyle = item.st.stroke; ctx.lineWidth = 0.7; ctx.stroke();
      }
      if (item.n.Nhood === STATE.selectedNhood) {
        ctx.globalAlpha = 1; ctx.strokeStyle = COLORS.gold; ctx.lineWidth = 2.6;
        ctx.beginPath(); ctx.arc(item.px, item.py, item.r + 2.8, 0, Math.PI * 2); ctx.stroke();
      }
      projected.push({ px: item.px, py: item.py, r: item.r, raw: item.n });
    }
    ctx.globalAlpha = 1;

    canvasReg[canvasId] = {
      pts: projected,
      tooltipFn: nh => nhoodTooltip(nh, DEFAULTS.min_purity ?? 0.7),
      onClick: nh => { STATE.selectedNhood = nh.Nhood; renderGraphTab(); }
    };
    bindCanvasHover(canvasId);
  }

  function renderGraphTab() {
    const mode = document.getElementById("gr-mode").value;
    const maxFdr = numOr(document.getElementById("gr-fdr").value, 0.05);
    const maxP = numOr(document.getElementById("gr-pval").value, 0.05);
    const minLfc = Math.max(0, numOr(document.getElementById("gr-lfc").value, 0));
    const annFilter = document.getElementById("gr-annot").value;
    const minOverlap = Number(document.getElementById("gr-overlap").value) || 5;
    const scaleSize = document.getElementById("gr-scale-size").checked;

    const maxAbsLfc = Math.max(0.5, ...NHOODS.map(n => Math.abs(n.logFC || 0)));
    const maxEv = Math.max(1.0, ...NHOODS.map(n => -Math.log10(Math.max(n.PValue || 1, 1e-300))));

    document.getElementById("gr-da-sub").textContent =
      `Layout: ${META.basis} · Edges with ≥ ${minOverlap} shared cells`;

    drawGraphCanvas("gr-da-canvas", n => {
      const inAnn = annFilter === "ALL" || n.nhood_annotation === annFilter;
      if (!inAnn) return { color: "#f1f5f9", alpha: 0.25, z: 0 };
      if (mode === "fdr") {
        const ok = isFin(n.SpatialFDR) && n.SpatialFDR < maxFdr && Math.abs(n.logFC || 0) >= minLfc;
        return ok
          ? { color: divergingColor(n.logFC, maxAbsLfc), alpha: 0.94, z: 3, stroke: "#1e293b" }
          : { color: "#e2e8f0", alpha: 0.55, z: 1 };
      }
      if (mode === "nominal") {
        const ok = isFin(n.PValue) && n.PValue < maxP && Math.abs(n.logFC || 0) >= minLfc;
        return ok
          ? { color: divergingColor(n.logFC, maxAbsLfc), alpha: 0.94, z: 3, stroke: "#1e293b" }
          : { color: "#e2e8f0", alpha: 0.55, z: 1 };
      }
      if (mode === "signed_p") {
        const s = Math.sign(n.logFC || 0) * (-Math.log10(Math.max(n.PValue || 1, 1e-300)));
        return { color: divergingColor(s, maxEv), alpha: 0.88, z: 2, stroke: "#475569" };
      }
      return { color: divergingColor(n.logFC, maxAbsLfc), alpha: 0.88, z: 2, stroke: "#475569" };
    }, minOverlap, scaleSize);

    document.getElementById("gr-da-legend").innerHTML = `
      <span class="legend-item"><strong>${escHtml(META.contrast_reference)}-higher</strong> <span style="display:inline-block;width:100px;height:10px;border-radius:3px;background:linear-gradient(90deg,#0072B2,#f8fafc,#D55E00);vertical-align:middle;margin:0 5px;"></span> <strong>${escHtml(META.contrast_test)}-higher</strong></span>
      <span class="legend-item"><span class="legend-swatch" style="background:#e2e8f0;"></span>Below cutoff</span>
      <span class="legend-item"><span class="legend-swatch ring"></span>Selected Nhood</span>
    `;

    // Right panel: annotation territories
    const anns = Array.from(new Set(NHOODS.map(n => n.nhood_annotation))).sort();
    const annColors = {};
    anns.forEach((a, i) => { annColors[a] = a === "Mixed" ? "#94a3b8" : PALETTE[i % PALETTE.length]; });
    drawGraphCanvas("gr-ann-canvas", n => {
      const active = annFilter === "ALL" || n.nhood_annotation === annFilter;
      return {
        color: annColors[n.nhood_annotation] || COLORS.slate,
        alpha: active ? 0.88 : 0.18,
        z: active ? 2 : 0,
        stroke: "#ffffff"
      };
    }, minOverlap, scaleSize);

    document.getElementById("gr-ann-legend").innerHTML = anns.map(a =>
      `<span class="legend-item"><span class="legend-swatch" style="background:${annColors[a]};"></span>${escHtml(a)}</span>`
    ).join("");
  }

  // -------------------------------------------------------------------------
  // TAB 3: Volcano, MA, Per-Sample Drilldown & Neighbourhood Table
  // -------------------------------------------------------------------------
  function initVolcanoTab() {
    const anns = Array.from(new Set(NHOODS.map(n => n.nhood_annotation))).sort();
    fillSelect(
      document.getElementById("vol-annot"),
      [{ value: "ALL", label: "All Annotations" }, { value: "__NO_MIXED__", label: "All Non-Mixed" }].concat(anns.map(a => ({ value: a, label: a }))),
      "ALL"
    );
    document.getElementById("vol-sfdr").value = DEFAULTS.fdr ?? 0.05;
    document.getElementById("vol-pval").value = 1;
    document.getElementById("vol-lfc").value = DEFAULTS.min_logfc ?? 0.5;

    const rerender = () => { STATE.volPage = 1; renderVolcanoTab(); };
    for (const id of ["vol-annot", "vol-sfdr", "vol-pval", "vol-lfc", "vol-min-size", "vol-dir", "vol-search"]) {
      document.getElementById(id).addEventListener("input", rerender);
      document.getElementById(id).addEventListener("change", rerender);
    }
    document.getElementById("vol-page-size").addEventListener("change", e => {
      STATE.volPageSize = Number(e.target.value) || 25;
      STATE.volPage = 1;
      renderVolcanoTab();
    });
    document.getElementById("vol-reset").addEventListener("click", () => {
      document.getElementById("vol-annot").value = "ALL";
      document.getElementById("vol-sfdr").value = DEFAULTS.fdr ?? 0.05;
      document.getElementById("vol-pval").value = 1;
      document.getElementById("vol-lfc").value = DEFAULTS.min_logfc ?? 0.5;
      document.getElementById("vol-min-size").value = 0;
      document.getElementById("vol-dir").value = "ALL";
      document.getElementById("vol-search").value = "";
      STATE.volPage = 1;
      renderVolcanoTab();
    });
    document.getElementById("btn-export-volcano").addEventListener("click", () => exportCanvasPng("vol-canvas", "DA_volcano.png"));
    document.getElementById("btn-export-ma").addEventListener("click", () => exportCanvasPng("ma-canvas", "DA_MA.png"));
    document.getElementById("btn-export-drill-svg").addEventListener("click", () => exportSvg("drill-svg", `nhood_${STATE.selectedNhood}_sample_counts.svg`));
    renderVolcanoTab();
  }

  function renderVolcanoTab() {
    const annF = document.getElementById("vol-annot").value;
    const maxSfdr = numOr(document.getElementById("vol-sfdr").value, 1);
    const maxP = numOr(document.getElementById("vol-pval").value, 1);
    const minLfc = Math.max(0, numOr(document.getElementById("vol-lfc").value, 0));
    const minSize = Math.max(0, numOr(document.getElementById("vol-min-size").value, 0));
    const dir = document.getElementById("vol-dir").value;
    const search = document.getElementById("vol-search").value.trim().toLowerCase();

    let maxEmpP = 0;
    for (const n of NHOODS) {
      if (isFin(n.SpatialFDR) && n.SpatialFDR <= maxSfdr && isFin(n.PValue) && n.PValue > maxEmpP) maxEmpP = n.PValue;
    }

    const passing = [];
    const volPts = [], maPts = [];
    for (const n of NHOODS) {
      if (annF === "__NO_MIXED__" && n.nhood_annotation === "Mixed") continue;
      if (annF !== "ALL" && annF !== "__NO_MIXED__" && n.nhood_annotation !== annF) continue;
      if ((n.Nhood_size || 0) < minSize) continue;
      if (search && !String(n.Nhood).includes(search) && !String(n.index_cell || "").toLowerCase().includes(search)) continue;

      const fdrOk = maxSfdr >= 1 || (isFin(n.SpatialFDR) && n.SpatialFDR <= maxSfdr);
      const pOk = maxP >= 1 || (isFin(n.PValue) && n.PValue <= maxP);
      const lfcOk = isFin(n.logFC) && Math.abs(n.logFC) >= minLfc;
      const dirOk = dir === "ALL" || (dir === "UP" ? n.logFC > 0 : n.logFC < 0);
      const sigOnly = fdrOk && pOk && dirOk;
      const ok = sigOnly && lfcOk;
      if (ok) passing.push(n);

      const sel = n.Nhood === STATE.selectedNhood;
      const color = ok ? (n.logFC >= 0 ? COLORS.up : COLORS.down) : (sigOnly && minLfc > 0 ? COLORS.purple : COLORS.slate);
      const z = sel ? 5 : (ok ? 2 : (sigOnly ? 1 : 0));
      const r = sel ? 4.8 : (ok ? 3.5 : 2.5);

      if (isFin(n.logFC) && isFin(n.PValue)) {
        volPts.push({ x: n.logFC, y: -Math.log10(Math.max(n.PValue, 1e-300)), color, z, r, selected: sel, raw: n });
      }
      if (isFin(n.logFC) && isFin(n.logCPM)) {
        maPts.push({ x: n.logCPM, y: n.logFC, color, z, r, selected: sel, raw: n });
      }
    }

    document.getElementById("vol-status").textContent = `${passing.length.toLocaleString()} of ${NHOODS.length.toLocaleString()} neighbourhoods passing`;
    document.getElementById("badge-volcano").textContent = String(passing.length);

    const vLines = [{ val: 0, color: "#94a3b8" }];
    if (minLfc > 0) {
      vLines.push({ val: minLfc, color: COLORS.up, dash: [4, 4] });
      vLines.push({ val: -minLfc, color: COLORS.down, dash: [4, 4] });
    }
    const hLines = maxSfdr < 1 && maxEmpP > 0 ? [{ val: -Math.log10(maxEmpP), color: "#475569", dash: [4, 4] }] : [];

    const onSelect = nh => { STATE.selectedNhood = nh.Nhood; renderVolcanoTab(); };
    renderScatter("vol-canvas", {
      points: volPts, xLabel: "Neighbourhood logFC", yLabel: "-log10(PValue)",
      symX: true, yFloor: 0, vLines, hLines,
      tooltipFn: nh => nhoodTooltip(nh, DEFAULTS.min_purity ?? 0.7), onClick: onSelect
    });
    renderScatter("ma-canvas", {
      points: maPts, xLabel: "Average Abundance (logCPM)", yLabel: "Neighbourhood logFC",
      hLines: [{ val: 0, color: "#475569" }].concat(minLfc > 0 ? [{ val: minLfc, color: COLORS.up, dash: [4, 4] }, { val: -minLfc, color: COLORS.down, dash: [4, 4] }] : []),
      tooltipFn: nh => nhoodTooltip(nh, DEFAULTS.min_purity ?? 0.7), onClick: onSelect
    });

    renderNhoodDrilldown();
    renderVolcanoTable(passing);
  }

  function renderNhoodDrilldown() {
    const card = document.getElementById("nhood-drilldown-card");
    const nh = NHOODS.find(n => n.Nhood === STATE.selectedNhood);
    const counts = STATE.selectedNhood != null ? NHOOD_COUNTS_MAP[STATE.selectedNhood] : null;
    if (!nh || !counts || !DATA.nhood_counts) {
      card.style.display = "none";
      return;
    }
    card.style.display = "block";
    document.getElementById("drill-title").textContent =
      `Neighbourhood #${nh.Nhood} (${nh.nhood_annotation}) — Per-Sample Cell Counts`;
    document.getElementById("drill-sub").textContent =
      `logFC = ${fmtNum(nh.logFC, 3)} · SpatialFDR = ${fmtP(nh.SpatialFDR)} · Nhood_size = ${nh.Nhood_size} cells`;

    const cVar = META.contrast_variable;
    const grpBySample = {};
    for (const r of DESIGN) grpBySample[String(r.sample)] = cVar && r[cVar] != null ? String(r[cVar]) : "Sample";

    const samples = DATA.nhood_counts.samples;
    const items = samples.map((s, i) => ({ sample: s, count: counts[i] || 0, grp: grpBySample[s] || "Sample" }))
      .sort((a, b) => a.grp.localeCompare(b.grp) || b.count - a.count);

    const levels = Array.from(new Set(items.map(x => x.grp)));
    const colMap = {};
    levels.forEach((lv, i) => {
      colMap[lv] = lv === META.contrast_test ? COLORS.up : (lv === META.contrast_reference ? COLORS.down : PALETTE[i % PALETTE.length]);
    });
    document.getElementById("drill-legend").innerHTML = levels.map(lv =>
      `<span class="legend-item"><span class="legend-swatch square" style="background:${colMap[lv]};"></span>${escHtml(cVar || "Group")}: ${escHtml(lv)}</span>`
    ).join("");

    const barW = Math.max(22, Math.min(48, Math.floor(820 / Math.max(1, items.length))));
    const padL = 48, padR = 20, padT = 18, padB = 72;
    const w = padL + items.length * barW + padR, h = 230;
    const maxC = Math.max(1, ...items.map(x => x.count));
    const plotH = h - padT - padB;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,sans-serif;">`;
    svg += `<rect width="${w}" height="${h}" fill="#fff"/>`;
    for (const t of niceTicks(0, maxC, 4)) {
      const py = padT + plotH - (t / maxC) * plotH;
      svg += `<line x1="${padL}" y1="${py}" x2="${w - padR}" y2="${py}" stroke="#edf1f7"/>`;
      svg += `<text x="${padL - 6}" y="${py + 3.5}" text-anchor="end" font-size="10" fill="#52627a">${t}</text>`;
    }
    items.forEach((it, i) => {
      const x = padL + i * barW;
      const bh = (it.count / maxC) * plotH;
      const y = padT + plotH - bh;
      svg += `<rect x="${x + 3}" y="${y}" width="${barW - 6}" height="${bh}" rx="2" fill="${colMap[it.grp]}"/>`;
      svg += `<text x="${x + barW / 2}" y="${y - 3}" text-anchor="middle" font-size="9.5" fill="#334155">${it.count}</text>`;
      svg += `<text x="${x + barW / 2}" y="${padT + plotH + 10}" transform="rotate(40 ${x + barW / 2} ${padT + plotH + 10})" text-anchor="start" font-size="10" fill="#14213d">${escHtml(it.sample)}</text>`;
    });
    svg += `</svg>`;
    document.getElementById("drill-svg").innerHTML = svg;
  }

  function renderVolcanoTable(rows) {
    const cols = [
      { key: "Nhood", label: "Nhood", num: true },
      { key: "nhood_annotation", label: "Annotation", num: false },
      { key: "nhood_annotation_frac", label: "Purity", num: true },
      { key: "Nhood_size", label: "Cells", num: true },
      { key: "logFC", label: "logFC", num: true },
      { key: "logCPM", label: "logCPM", num: true },
      { key: "PValue", label: "PValue", num: true },
      { key: "SpatialFDR", label: "SpatialFDR", num: true },
      { key: "FDR", label: "BH-FDR", num: true },
      { key: "index_cell", label: "Index Cell", num: false }
    ];
    const sorted = sortRows(rows, STATE.volSort.col, STATE.volSort.asc);
    const totalPages = Math.max(1, Math.ceil(sorted.length / STATE.volPageSize));
    STATE.volPage = Math.min(STATE.volPage, totalPages);
    const start = (STATE.volPage - 1) * STATE.volPageSize;
    const slice = sorted.slice(start, start + STATE.volPageSize);

    const tbl = document.getElementById("vol-table");
    let h = "<thead><tr>" + cols.map(c =>
      `<th class="${c.num ? "num" : ""}" data-col="${c.key}">${escHtml(c.label)}<span class="sort-ind">${STATE.volSort.col === c.key ? (STATE.volSort.asc ? "▲" : "▼") : ""}</span></th>`
    ).join("") + "</tr></thead><tbody>";

    if (!slice.length) {
      h += `<tr><td colspan="${cols.length}" style="text-align:center;color:var(--text-muted);padding:18px;">No neighbourhoods pass active filters.</td></tr>`;
    } else {
      for (const r of slice) {
        const sel = r.Nhood === STATE.selectedNhood ? "background:#fffbeb;" : "";
        const lfcCol = isFin(r.logFC) ? (r.logFC >= 0 ? "var(--up)" : "var(--down)") : "inherit";
        h += `<tr class="vol-row" data-nh="${r.Nhood}" style="cursor:pointer;${sel}">
          <td class="num"><strong>#${r.Nhood}</strong></td>
          <td><strong>${escHtml(r.nhood_annotation)}</strong>${r.nhood_annotation === "Mixed" ? ` <span style="font-size:11px;color:var(--text-muted);">(${escHtml(r.nhood_annotation_majority)})</span>` : ""}</td>
          <td class="num">${fmtNum((r.nhood_annotation_frac || 0) * 100, 1)}%</td>
          <td class="num">${fmtInt(r.Nhood_size)}</td>
          <td class="num" style="color:${lfcCol};font-weight:700;">${fmtNum(r.logFC, 3)}</td>
          <td class="num">${fmtNum(r.logCPM, 2)}</td>
          <td class="num">${fmtP(r.PValue)}</td>
          <td class="num">${fmtP(r.SpatialFDR)}</td>
          <td class="num">${fmtP(r.FDR)}</td>
          <td style="font-family:var(--mono);font-size:11px;color:var(--text-muted);">${escHtml(r.index_cell || "—")}</td>
        </tr>`;
      }
    }
    h += "</tbody>";
    tbl.innerHTML = h;

    tbl.querySelectorAll("th[data-col]").forEach(th => {
      th.addEventListener("click", () => {
        const c = th.dataset.col;
        if (STATE.volSort.col === c) STATE.volSort.asc = !STATE.volSort.asc;
        else { STATE.volSort.col = c; STATE.volSort.asc = ["SpatialFDR", "PValue", "FDR", "Nhood", "nhood_annotation"].includes(c); }
        renderVolcanoTab();
      });
    });
    tbl.querySelectorAll(".vol-row").forEach(tr => {
      tr.addEventListener("click", () => {
        STATE.selectedNhood = Number(tr.dataset.nh);
        renderVolcanoTab();
      });
    });

    const pEl = document.getElementById("vol-pager");
    const sIdx = sorted.length ? start + 1 : 0, eIdx = Math.min(sorted.length, start + STATE.volPageSize);
    pEl.innerHTML = `
      <div>Showing <strong>${sIdx}–${eIdx}</strong> of <strong>${sorted.length}</strong> neighbourhoods</div>
      <div style="display:flex;gap:6px;align-items:center;">
        <button type="button" class="btn btn-sm" id="vol-prev" ${STATE.volPage <= 1 ? "disabled" : ""}>← Prev</button>
        <span>Page ${STATE.volPage} / ${totalPages}</span>
        <button type="button" class="btn btn-sm" id="vol-next" ${STATE.volPage >= totalPages ? "disabled" : ""}>Next →</button>
      </div>
    `;
    document.getElementById("vol-prev").onclick = () => { if (STATE.volPage > 1) { STATE.volPage--; renderVolcanoTab(); } };
    document.getElementById("vol-next").onclick = () => { if (STATE.volPage < totalPages) { STATE.volPage++; renderVolcanoTab(); } };
    document.getElementById("btn-export-vol-csv").onclick = () => exportCsv(sorted, cols.map(c => c.key), "milo_neighborhoods_filtered.csv");
  }

  // -------------------------------------------------------------------------
  // TAB 4: Sample & Cell Counts
  // -------------------------------------------------------------------------
  function initCountsTab() {
    const cc = DATA.cell_counts;
    if (!cc || !cc.cell_types || !cc.cell_types.length) {
      document.getElementById("badge-counts").textContent = "0";
      document.getElementById("cnt-empty").style.display = "block";
      document.getElementById("cnt-wrap").style.display = "none";
      return;
    }
    document.getElementById("badge-counts").textContent = String(cc.cell_types.length);
    const metaCols = ((DATA.sample_design && DATA.sample_design.columns) || []).filter(c => c !== "sample");
    fillSelect(
      document.getElementById("cnt-group"),
      [{ value: "", label: "None" }].concat(metaCols.map(c => ({ value: c, label: c }))),
      metaCols.includes(META.contrast_variable) ? META.contrast_variable : (metaCols[0] || "")
    );
    for (const id of ["cnt-scale", "cnt-group", "cnt-mode"]) {
      document.getElementById(id).addEventListener("change", renderCountsTab);
    }
    document.getElementById("btn-export-cnt-ct").addEventListener("click", () => exportSvg("cnt-ct-svg", "DA_cells_by_annotation.svg"));
    document.getElementById("btn-export-cnt-samp").addEventListener("click", () => exportSvg("cnt-samp-svg", "DA_sample_composition.svg"));
    document.getElementById("btn-export-cnt-hm").addEventListener("click", () => exportSvg("cnt-hm-svg", "DA_cell_counts_heatmap.svg"));
    renderCountsTab();
  }

  function seqBlue(t) {
    const c = Math.max(0, Math.min(1, t));
    return `rgb(${Math.round(240 - c * 224)},${Math.round(249 - c * 171)},${Math.round(255 - c * 116)})`;
  }

  function renderCountsTab() {
    const cc = DATA.cell_counts;
    if (!cc) return;
    const scale = document.getElementById("cnt-scale").value;
    const grpCol = document.getElementById("cnt-group").value;
    const mode = document.getElementById("cnt-mode").value;

    const metaByS = {};
    for (const r of DESIGN) metaByS[String(r.sample)] = r;

    const sList = cc.samples.map((s, idx) => ({
      idx, sample: s, grp: grpCol && metaByS[s] ? String(metaByS[s][grpCol] ?? "NA") : ""
    }));
    if (grpCol) sList.sort((a, b) => a.grp.localeCompare(b.grp) || a.sample.localeCompare(b.sample));
    const grpLevels = grpCol ? Array.from(new Set(sList.map(x => x.grp))) : [];
    const grpColors = {};
    grpLevels.forEach((lv, i) => { grpColors[lv] = PALETTE[i % PALETTE.length]; });

    const ctRows = cc.cell_types.map((ct, i) => {
      const vals = sList.map(s => cc.matrix[i][s.idx] || 0);
      const tot = vals.reduce((a, b) => a + b, 0);
      const byGrp = {};
      grpLevels.forEach(lv => { byGrp[lv] = 0; });
      sList.forEach((s, k) => { if (grpCol) byGrp[s.grp] += vals[k]; });
      return { ct, vals, tot, byGrp };
    }).sort((a, b) => b.tot - a.tot);

    // Left bar chart: cells per annotation
    const maxTot = Math.max(1, ...ctRows.map(r => r.tot));
    const rowH = 25, padL = 170, padR = 65, padT = 16, padB = 26, w = 600;
    const h = Math.max(160, padT + padB + ctRows.length * rowH);
    const pw = w - padL - padR;
    let svg1 = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,sans-serif;"><rect width="${w}" height="${h}" fill="#fff"/>`;
    ctRows.forEach((r, i) => {
      const y = padT + i * rowH;
      const lbl = r.ct.length > 23 ? r.ct.slice(0, 21) + "…" : r.ct;
      svg1 += `<text x="${padL - 8}" y="${y + rowH / 2 + 4}" text-anchor="end" font-size="11" fill="#14213d">${escHtml(lbl)}</text>`;
      let cx = padL;
      if (grpCol && grpLevels.length) {
        for (const lv of grpLevels) {
          const bw = ((r.byGrp[lv] || 0) / maxTot) * pw;
          if (bw > 0) { svg1 += `<rect x="${cx}" y="${y + 4}" width="${bw}" height="${rowH - 8}" fill="${grpColors[lv]}"/>`; cx += bw; }
        }
      } else {
        const bw = (r.tot / maxTot) * pw;
        svg1 += `<rect x="${padL}" y="${y + 4}" width="${bw}" height="${rowH - 8}" fill="${COLORS.down}"/>`; cx += bw;
      }
      svg1 += `<text x="${cx + 5}" y="${y + rowH / 2 + 3.5}" font-size="10" fill="#52627a">${r.tot.toLocaleString()}</text>`;
    });
    svg1 += `</svg>`;
    document.getElementById("cnt-ct-svg").innerHTML = svg1;
    document.getElementById("cnt-ct-leg").innerHTML = grpLevels.map(lv =>
      `<span class="legend-item"><span class="legend-swatch square" style="background:${grpColors[lv]};"></span>${escHtml(lv)}</span>`
    ).join("");

    // Right bar chart: per-sample stacked composition
    const sTotals = sList.map((_, k) => ctRows.reduce((a, r) => a + r.vals[k], 0));
    const maxSTot = Math.max(1, ...sTotals);
    const topCts = ctRows.slice(0, 10);
    const ctCol = {};
    topCts.forEach((r, i) => { ctCol[r.ct] = PALETTE[i % PALETTE.length]; });
    const h2 = Math.max(160, padT + padB + sList.length * 22);
    let svg2 = `<svg viewBox="0 0 ${w} ${h2}" width="${w}" height="${h2}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,sans-serif;"><rect width="${w}" height="${h2}" fill="#fff"/>`;
    sList.forEach((s, k) => {
      const y = padT + k * 22;
      const denom = mode === "prop" ? (sTotals[k] || 1) : maxSTot;
      svg2 += `<text x="130" y="${y + 14}" text-anchor="end" font-size="10.5" fill="#14213d">${escHtml(s.sample)}</text>`;
      let cx = 138;
      for (const r of topCts) {
        const bw = (r.vals[k] / denom) * (w - 195);
        if (bw > 0) { svg2 += `<rect x="${cx}" y="${y + 3}" width="${bw}" height="16" fill="${ctCol[r.ct]}"/>`; cx += bw; }
      }
      svg2 += `<text x="${cx + 4}" y="${y + 14}" font-size="9.5" fill="#52627a">${sTotals[k].toLocaleString()}</text>`;
    });
    svg2 += `</svg>`;
    document.getElementById("cnt-samp-svg").innerHTML = svg2;
    document.getElementById("cnt-samp-leg").innerHTML = topCts.map(r =>
      `<span class="legend-item"><span class="legend-swatch square" style="background:${ctCol[r.ct]};"></span>${escHtml(r.ct)}</span>`
    ).join("");

    // Heatmap
    let maxVal = 0;
    const matScaled = ctRows.map(r => r.vals.map((c, k) => {
      const v = scale === "log10" ? Math.log10(c + 1) : (scale === "pct" ? (100 * c) / (sTotals[k] || 1) : c);
      if (v > maxVal) maxVal = v;
      return v;
    }));
    maxVal = maxVal || 1;
    const cW = Math.max(26, Math.min(56, Math.floor(1050 / Math.max(1, sList.length))));
    const cH = 25, hmW = 180 + sList.length * cW + 24, hmH = 95 + ctRows.length * cH + 20;
    let svg3 = `<svg viewBox="0 0 ${hmW} ${hmH}" width="${hmW}" height="${hmH}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,sans-serif;"><rect width="${hmW}" height="${hmH}" fill="#fff"/>`;
    sList.forEach((s, j) => {
      const x = 180 + j * cW;
      svg3 += `<text x="${x + cW / 2}" y="76" transform="rotate(-45 ${x + cW / 2} 76)" text-anchor="start" font-size="10" fill="#14213d">${escHtml(s.sample)}</text>`;
      if (grpCol) svg3 += `<rect x="${x + 1}" y="80" width="${cW - 2}" height="9" rx="2" fill="${grpColors[s.grp] || COLORS.slate}"/>`;
    });
    ctRows.forEach((r, i) => {
      const y = 94 + i * cH;
      svg3 += `<text x="172" y="${y + 16}" text-anchor="end" font-size="11" fill="#14213d">${escHtml(r.ct)}</text>`;
      r.vals.forEach((c, j) => {
        const x = 180 + j * cW;
        const frac = matScaled[i][j] / maxVal;
        const bg = c === 0 ? "#f1f5f9" : seqBlue(frac);
        svg3 += `<rect x="${x + 1}" y="${y + 1}" width="${cW - 2}" height="${cH - 2}" rx="2" fill="${bg}"/>`;
        if (cW >= 32) {
          const txt = scale === "pct" ? Math.round((100 * c) / (sTotals[j] || 1)) + "%" : String(c);
          svg3 += `<text x="${x + cW / 2}" y="${y + 16}" text-anchor="middle" font-size="9.5" fill="${frac > 0.55 ? "#fff" : "#14213d"}">${txt}</text>`;
        }
      });
    });
    svg3 += `</svg>`;
    document.getElementById("cnt-hm-svg").innerHTML = svg3;
    document.getElementById("cnt-hm-leg").innerHTML = `<span class="legend-item">0 <span style="display:inline-block;width:90px;height:10px;border-radius:3px;background:linear-gradient(90deg,rgb(240,249,255),rgb(16,78,139));margin:0 5px;"></span> Max</span>`;

    // Table
    let th = "<thead><tr><th>Annotation</th><th class='num'>Total</th>" + sList.map(s => `<th class="num">${escHtml(s.sample)}</th>`).join("") + "</tr></thead><tbody>";
    for (const r of ctRows) {
      th += `<tr><td><strong>${escHtml(r.ct)}</strong></td><td class="num"><strong>${r.tot.toLocaleString()}</strong></td>` +
        r.vals.map(c => `<td class="num">${c.toLocaleString()}</td>`).join("") + `</tr>`;
    }
    th += "</tbody>";
    document.getElementById("cnt-table").innerHTML = th;
    document.getElementById("btn-export-cnt-csv").onclick = () => {
      const cols = ["annotation", "total_cells", ...sList.map(s => s.sample)];
      const exp = ctRows.map(r => {
        const o = { annotation: r.ct, total_cells: r.tot };
        sList.forEach((s, j) => { o[s.sample] = r.vals[j]; });
        return o;
      });
      exportCsv(exp, cols, "DA_annotation_sample_counts.csv");
    };
  }

  // -------------------------------------------------------------------------
  // TAB 5: Milo QC & Diagnostics
  // -------------------------------------------------------------------------
  function renderHistogramSvg(containerId, values, binsCount, xLabel, refLines) {
    const el = document.getElementById(containerId);
    const clean = values.filter(isFin);
    if (!clean.length) { el.innerHTML = `<div class="empty-state">No numeric values available.</div>`; return; }
    let lo = Math.min(...clean), hi = Math.max(...clean);
    if (lo === hi) { lo -= 0.5; hi += 0.5; }
    const bins = new Array(binsCount).fill(0);
    for (const v of clean) {
      const idx = Math.min(binsCount - 1, Math.max(0, Math.floor(((v - lo) / (hi - lo)) * binsCount)));
      bins[idx]++;
    }
    const maxB = Math.max(1, ...bins);
    const w = 580, h = 290, pad = { l: 48, r: 22, t: 18, b: 42 };
    const pw = w - pad.l - pad.r, ph = h - pad.t - pad.b;
    const sx = v => pad.l + ((v - lo) / (hi - lo)) * pw;
    let svg = `<svg viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" xmlns="http://www.w3.org/2000/svg" style="font-family:-apple-system,sans-serif;"><rect width="${w}" height="${h}" fill="#fff"/>`;
    const bw = pw / binsCount;
    bins.forEach((c, i) => {
      const bh = (c / maxB) * ph;
      svg += `<rect x="${pad.l + i * bw + 1}" y="${pad.t + ph - bh}" width="${Math.max(1, bw - 2)}" height="${bh}" fill="#3b82f6" opacity="0.82"/>`;
    });
    for (const xt of niceTicks(lo, hi, 5)) {
      const px = sx(xt);
      svg += `<text x="${px}" y="${pad.t + ph + 14}" text-anchor="middle" font-size="10.5" fill="#52627a">${xt}</text>`;
    }
    for (const yt of niceTicks(0, maxB, 4)) {
      const py = pad.t + ph - (yt / maxB) * ph;
      svg += `<text x="${pad.l - 6}" y="${py + 3.5}" text-anchor="end" font-size="10.5" fill="#52627a">${yt}</text>`;
    }
    for (const rl of (refLines || [])) {
      if (rl.val >= lo && rl.val <= hi) {
        const px = sx(rl.val);
        svg += `<line x1="${px}" y1="${pad.t}" x2="${px}" y2="${pad.t + ph}" stroke="${rl.color}" stroke-width="1.8" ${rl.dash ? 'stroke-dasharray="5 3"' : ""}/>`;
      }
    }
    svg += `<rect x="${pad.l}" y="${pad.t}" width="${pw}" height="${ph}" fill="none" stroke="#94a3b8"/>`;
    svg += `<text x="${pad.l + pw / 2}" y="${h - 6}" text-anchor="middle" font-size="12" font-weight="600" fill="#14213d">${escHtml(xLabel)}</text>`;
    svg += `</svg>`;
    el.innerHTML = svg;
  }

  function initQcTab() {
    const diag = DATA.diagnostics || {};
    document.getElementById("badge-qc").textContent = diag.qc_status || "OK";
    document.getElementById("qc-diag-pre").textContent = diag.text || "No diagnostics text recorded.";

    // Design table
    const dCols = (DATA.sample_design && DATA.sample_design.columns) || [];
    let dh = "<thead><tr>" + dCols.map(c => `<th>${escHtml(c)}</th>`).join("") + "</tr></thead><tbody>";
    for (const r of DESIGN) dh += "<tr>" + dCols.map(c => `<td>${escHtml(r[c] ?? "—")}</td>`).join("") + "</tr>";
    dh += "</tbody>";
    document.getElementById("qc-design-table").innerHTML = dh;
    document.getElementById("btn-export-design-csv").onclick = () => exportCsv(DESIGN, dCols, "sample_design.csv");
    document.getElementById("btn-copy-qc").onclick = () => {
      if (navigator.clipboard) navigator.clipboard.writeText(diag.text || "");
    };
    document.getElementById("btn-export-qc-size").onclick = () => exportSvg("qc-size-svg", "nhood_size_histogram.svg");
    document.getElementById("btn-export-qc-pur").onclick = () => exportSvg("qc-pur-svg", "nhood_purity_histogram.svg");
    document.getElementById("btn-export-qc-phist").onclick = () => exportSvg("qc-phist-svg", "pvalue_histogram.svg");
    document.getElementById("btn-export-qc-qq").onclick = () => exportCanvasPng("qc-qq-canvas", "pvalue_qq.png");
    renderQcPlots();
  }

  function renderQcPlots() {
    const diag = DATA.diagnostics || {};
    const sizes = NHOODS.map(n => n.Nhood_size).filter(isFin);
    const target = diag.recommended_nhood_size || (5 * (META.n_samples || 1));
    const med = diag.median_nhood_size || 0;
    renderHistogramSvg("qc-size-svg", sizes, 24, "Neighbourhood Size (cells)", [
      { val: target, color: COLORS.up, dash: true },
      { val: med, color: "#0f172a", dash: false }
    ]);
    document.getElementById("qc-size-leg").innerHTML = `
      <span class="legend-item"><span class="legend-swatch square" style="background:var(--up);"></span>5 &times; N_samples target (${target})</span>
      <span class="legend-item"><span class="legend-swatch square" style="background:#0f172a;"></span>Observed median (${med})</span>
    `;

    const pur = NHOODS.map(n => n.nhood_annotation_frac).filter(isFin);
    const pCut = DEFAULTS.min_purity ?? 0.7;
    renderHistogramSvg("qc-pur-svg", pur, 20, "Majority Annotation Fraction (Purity)", [
      { val: pCut, color: COLORS.up, dash: true }
    ]);
    document.getElementById("qc-pur-leg").innerHTML = `
      <span class="legend-item"><span class="legend-swatch square" style="background:var(--up);"></span>Mixed cutoff (${pCut})</span>
    `;

    const pvals = NHOODS.map(n => n.PValue).filter(isFin);
    renderHistogramSvg("qc-phist-svg", pvals, 25, "Unadjusted Neighbourhood PValue", []);

    const sortedP = pvals.slice().sort((a, b) => a - b);
    const qqPts = sortedP.map((p, i) => ({
      x: -Math.log10((i + 1) / (sortedP.length + 1)),
      y: -Math.log10(Math.max(p, 1e-300)),
      color: COLORS.down,
      r: 3.0,
      raw: { exp: ((i + 1) / (sortedP.length + 1)), obs: p }
    }));
    renderScatter("qc-qq-canvas", {
      points: qqPts, xLabel: "Expected -log10(P)", yLabel: "Observed -log10(P)",
      yFloor: 0, diagonal: true,
      tooltipFn: r => ({ title: "QQ Quantile", rows: [["Expected P", fmtP(r.exp)], ["Observed P", fmtP(r.obs)]] })
    });
  }

  // -------------------------------------------------------------------------
  // Navigation & Boot
  // -------------------------------------------------------------------------
  function switchTab(name) {
    STATE.activeTab = name;
    document.querySelectorAll(".tab-btn").forEach(b => b.classList.toggle("active", b.dataset.tab === name));
    document.querySelectorAll(".tab-panel").forEach(p => p.classList.toggle("active", p.id === "tab-" + name));
    hideTooltip();
    requestAnimationFrame(() => {
      if (name === "overview") renderOverview();
      else if (name === "graph") renderGraphTab();
      else if (name === "volcano") renderVolcanoTab();
      else if (name === "counts") renderCountsTab();
      else if (name === "qc") renderQcPlots();
    });
  }

  function jumpToVolcano(ann, nhId) {
    if (ann) document.getElementById("vol-annot").value = ann;
    if (nhId != null) STATE.selectedNhood = nhId;
    STATE.volPage = 1;
    switchTab("volcano");
  }

  function boot() {
    document.querySelectorAll(".tab-btn").forEach(b => b.addEventListener("click", () => switchTab(b.dataset.tab)));
    const drawer = document.getElementById("glossary-drawer");
    document.getElementById("btn-toggle-glossary").onclick = () => {
      drawer.style.display = drawer.style.display === "none" ? "block" : "none";
    };
    document.getElementById("btn-close-glossary").onclick = () => { drawer.style.display = "none"; };
    document.querySelectorAll(".preset-btn").forEach(btn => {
      btn.addEventListener("click", () => {
        const t = document.getElementById(btn.dataset.target);
        if (t) { t.value = btn.dataset.val; t.dispatchEvent(new Event("input", { bubbles: true })); }
      });
    });
    window.addEventListener("resize", () => {
      if (STATE.activeTab === "overview") renderOverview();
      else if (STATE.activeTab === "graph") renderGraphTab();
      else if (STATE.activeTab === "volcano") renderVolcanoTab();
      else if (STATE.activeTab === "qc") renderQcPlots();
    });

    initOverview();
    initGraphTab();
    initVolcanoTab();
    initCountsTab();
    initQcTab();
  }

  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot);
  else boot();
})();
"""


def render_da_html_report(payload, output_path):
    """Write the complete self-contained HTML5 Milo DA report to `output_path`."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc = (
        "<!DOCTYPE html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '  <meta charset="UTF-8">\n'
        '  <meta name="viewport" content="width=device-width, initial-scale=1.0">\n'
        f"  <title>{html.escape(payload['meta']['title'])}</title>\n"
        f"  <style>{build_da_report_css()}</style>\n"
        "</head>\n"
        "<body>\n"
        f"{build_da_report_body(payload['meta'])}\n"
        f'<script id="da-data" type="application/json">{_safe_script_json(payload)}</script>\n'
        f"<script>{build_da_report_javascript()}</script>\n"
        "</body>\n"
        "</html>\n"
    )
    out.write_text(doc, encoding="utf-8")
    return out


def rebuild_da_report_from_outdir(outdir, annotation, html_output=None, args=None):
    """
    Rebuild the interactive HTML report directly from an existing `DA.py`
    output directory (`--report_only`) without re-running R / `miloR`.
    """
    root = Path(outdir).resolve()
    ann_safe = safe_filename(annotation)

    manifest = {}
    for mp in (
        root / f"{ann_safe}_run_manifest.json",
        root / "run_manifest.json",
    ):
        if mp.is_file():
            manifest = json.loads(mp.read_text(encoding="utf-8"))
            break

    nhood_dir = root / "neighbourhoods" / ann_safe
    if not nhood_dir.is_dir():
        nhood_dir = root / "neighbourhoods" / annotation
    insp_dir = root / "inspection" / ann_safe
    if not insp_dir.is_dir():
        insp_dir = root / "inspection" / annotation

    milo_results = pd.read_csv(nhood_dir / "all_neighborhoods.csv")
    nhood_counts = (
        pd.read_csv(nhood_dir / "nhood_counts.csv")
        if (nhood_dir / "nhood_counts.csv").is_file()
        else pd.DataFrame()
    )
    nhood_edges = (
        pd.read_csv(nhood_dir / "nhood_overlap_edges.csv")
        if (nhood_dir / "nhood_overlap_edges.csv").is_file()
        else pd.DataFrame(columns=["from_nhood", "to_nhood", "overlap"])
    )
    sample_design = (
        pd.read_csv(insp_dir / "sample_design.csv")
        if (insp_dir / "sample_design.csv").is_file()
        else pd.DataFrame()
    )

    counts_matches = sorted(root.glob(f"*_{ann_safe}_counts.csv")) or sorted(root.glob(f"*_{annotation}_counts.csv"))
    sample_cell_counts = pd.read_csv(counts_matches[0], index_col=0) if counts_matches else pd.DataFrame()

    c_var = manifest.get("contrast_variable") or (args.contrast[0] if args and args.contrast else "group")
    c_test = manifest.get("contrast_test") or (args.contrast[1] if args and args.contrast else "TEST")
    c_ref = manifest.get("contrast_reference") or (args.contrast[2] if args and args.contrast else "REF")
    fdr_t = args.fdr_threshold if args else float(manifest.get("fdr_threshold", 0.05))
    nom_t = args.nominal_p_threshold if args else float(manifest.get("nominal_p_threshold", 0.05))
    lfc_t = args.min_abs_logFC if args else float(manifest.get("min_abs_logFC", 0.5))
    pur_t = args.min_annotation_frac if args else float(manifest.get("min_annotation_frac", 0.7))

    diag_info = build_milo_diagnostics_report(
        milo_results=milo_results,
        sample_design=sample_design if not sample_design.empty else pd.DataFrame({c_var: [c_test, c_ref]}),
        contrast_variable=c_var,
        contrast_test=c_test,
        contrast_reference=c_ref,
        min_annotation_frac=pur_t,
        fdr_threshold=fdr_t,
        min_abs_logFC=lfc_t,
    )
    payload = build_da_html_payload(
        run_manifest=manifest,
        milo_results=milo_results,
        nhood_counts=nhood_counts,
        nhood_edges=nhood_edges,
        sample_design=sample_design,
        sample_cell_counts_df=sample_cell_counts,
        diagnostics_info=diag_info,
        fdr_threshold=fdr_t,
        nominal_p_threshold=nom_t,
        min_abs_logFC=lfc_t,
        min_annotation_frac=pur_t,
    )
    analysis_safe = safe_filename(manifest.get("analysis_name", root.name))
    out_html = Path(html_output) if html_output else (root / f"{analysis_safe}_{ann_safe}_DA_report.html")
    return render_da_html_report(payload, out_html)


# ---------------------------------------------------------------------------
# End-to-end Milo DA pipeline orchestration
# ---------------------------------------------------------------------------

def main(argv=None):
    """
    Execute the complete Milo differential abundance workflow: input & design
    validation, canonical Bioconductor `miloR` execution, consistent CSV &
    static plot exports, and interactive HTML report generation.
    """
    args = parse_args(argv)
    set_global_seeds(args.random_seed)

    analysis_safe = safe_filename(args.analysis_name)
    annotation_safe = safe_filename(args.annotation)
    outdir = (
        Path(args.outdir).resolve()
        if args.outdir
        else (Path(args.project_dir).resolve() / "scribble" / "DA" / analysis_safe)
    )

    if args.report_only:
        html_path = rebuild_da_report_from_outdir(
            outdir=outdir,
            annotation=args.annotation,
            html_output=args.html_output,
            args=args,
        )
        print(f"Rebuilt Milo DA interactive HTML report: {html_path}")
        return html_path

    # 1. Validate formula and contrast specification upfront
    contrast_variable, contrast_test, contrast_reference = args.contrast
    if contrast_test == contrast_reference:
        raise ValueError("Contrast TEST_LEVEL and REFERENCE_LEVEL must differ.")

    formula_variables = get_formula_variables(args.formula)
    if contrast_variable not in formula_variables:
        raise ValueError(
            f"Contrast variable '{contrast_variable}' is not present in design formula '{args.formula}'."
        )

    r_formula = normalize_formula_for_milor(
        args.formula,
        contrast_variable=contrast_variable,
        has_custom_contrasts=bool(args.model_contrasts),
    )
    donor_in_model = "donor" in formula_variables
    required_model_columns = formula_variables | {contrast_variable, "sample"}

    # 2. Prepare annotation-scoped output directories
    nhood_dir = outdir / "neighbourhoods" / annotation_safe
    celltype_dir = outdir / "cell_types" / annotation_safe
    plots_dir = outdir / "plots" / annotation_safe
    inspection_dir = outdir / "inspection" / annotation_safe
    for d in (outdir, nhood_dir, celltype_dir, plots_dir, inspection_dir):
        d.mkdir(parents=True, exist_ok=True)

    checkpoint_file = outdir / f"{annotation_safe}_checkpoints.log"
    if checkpoint_file.exists():
        checkpoint_file.unlink()
    checkpoint = make_checkpoint_logger(checkpoint_file)
    manifest_file = outdir / f"{annotation_safe}_run_manifest.json"

    run_manifest = {
        "analysis_name": args.analysis_name,
        "input_file": str(Path(args.input_file).resolve()),
        "annotation": args.annotation,
        "annotation_safe": annotation_safe,
        "samples": args.samples,
        "formula": args.formula,
        "r_formula": r_formula,
        "formula_variables": sorted(formula_variables),
        "donor_in_model": donor_in_model,
        "contrast_variable": contrast_variable,
        "contrast_test": contrast_test,
        "contrast_reference": contrast_reference,
        "model_contrasts": args.model_contrasts,
        "engine": "Bioconductor miloR (edgeR QL NB-GLM)",
        "embedding": args.embedding,
        "basis": args.basis,
        "neighbors": args.neighbors,
        "npcs_requested": args.npcs,
        "nhood_prop": args.nhood_prop,
        "refinement_scheme": args.refinement_scheme,
        "fdr_weighting": args.fdr_weighting,
        "norm_method": args.norm_method,
        "min_annotation_frac": args.min_annotation_frac,
        "fdr_threshold": args.fdr_threshold,
        "nominal_p_threshold": args.nominal_p_threshold,
        "min_abs_logFC": args.min_abs_logFC,
        "random_seed": args.random_seed,
        "python_environment": collect_python_environment(),
    }
    manifest_file.write_text(json.dumps(run_manifest, indent=2), encoding="utf-8")

    # 3. Load AnnData & subset to requested samples and contrast levels
    sc = _load_scanpy()
    adata = sc.read_h5ad(args.input_file)
    checkpoint(f"Loaded AnnData: {adata.n_obs:,} cells x {adata.n_vars:,} features")

    missing_cols = sorted((required_model_columns | {args.annotation}) - set(adata.obs.columns))
    if missing_cols:
        raise ValueError(f"Missing required columns in adata.obs: {missing_cols}")

    obs_mask = pd.Series(True, index=adata.obs.index)
    if args.samples is not None:
        requested_samples = {str(s) for s in args.samples}
        avail_samples = set(adata.obs["sample"].astype(str).unique())
        missing_samples = sorted(requested_samples - avail_samples)
        if missing_samples:
            raise ValueError(f"Requested samples not present in adata.obs['sample']: {missing_samples}")
        obs_mask &= adata.obs["sample"].astype(str).isin(requested_samples)

    obs_mask &= adata.obs[contrast_variable].astype(str).isin([str(contrast_test), str(contrast_reference)])
    if int(obs_mask.sum()) == 0:
        raise ValueError("No cells remain after sample and contrast filtering.")

    adata_da = adata[obs_mask].copy()
    del adata
    checkpoint(f"Filtered to {adata_da.n_obs:,} cells across target samples/contrast")

    # Verify both contrast levels exist and annotation has no missing values
    observed_levels = set(adata_da.obs[contrast_variable].astype(str).unique())
    missing_levels = {str(contrast_test), str(contrast_reference)} - observed_levels
    if missing_levels:
        raise ValueError(f"Missing required '{contrast_variable}' levels after filtering: {sorted(missing_levels)}")

    if adata_da.obs[args.annotation].isna().any():
        n_na_ann = int(adata_da.obs[args.annotation].isna().sum())
        warnings.warn(
            f"Dropping {n_na_ann} cell(s) with NA values in annotation column '{args.annotation}'.",
            RuntimeWarning,
            stacklevel=2,
        )
        adata_da = adata_da[~adata_da.obs[args.annotation].isna()].copy()

    # 4. Validate latent embedding & visualization basis upfront
    emb_key, emb_full = resolve_obsm_key(adata_da, args.embedding, "Latent embedding (--embedding)")
    d_eff = min(int(args.npcs), int(emb_full.shape[1]))
    if d_eff < int(args.npcs):
        warnings.warn(
            f"--npcs={args.npcs} exceeds '{emb_key}' width ({emb_full.shape[1]}); clamping d={d_eff}.",
            RuntimeWarning,
            stacklevel=2,
        )
    emb_array = np.asarray(emb_full[:, :d_eff], dtype=np.float64)

    basis_key, basis_full = resolve_obsm_key(
        adata_da, args.basis, "Visualization basis (--basis)", fallback_key=emb_key
    )
    basis_array = np.asarray(basis_full[:, :2], dtype=np.float64)

    if adata_da.n_obs <= args.neighbors:
        raise ValueError(
            f"Retained cell count ({adata_da.n_obs}) must exceed --neighbors ({args.neighbors})."
        )

    # 5. Export post-filtering annotation x sample cell counts matrix
    sample_cell_counts = (
        adata_da.obs.groupby([args.annotation, "sample"], observed=True)
        .size()
        .unstack(fill_value=0)
    )
    counts_csv_path = outdir / f"{Path(args.input_file).stem}_{annotation_safe}_counts.csv"
    sample_cell_counts.to_csv(counts_csv_path)

    # 6. Validate sample-level metadata consistency, covariate types, rank & residual df
    for col in sorted(required_model_columns):
        s_col = adata_da.obs[col]
        bad_missing = (
            adata_da.obs.groupby("sample", observed=True)[col]
            .apply(lambda x: x.isna().all() or x.astype(str).str.strip().eq("").all())
        )
        bad_missing_list = bad_missing[bad_missing].index.astype(str).tolist()
        if bad_missing_list:
            raise ValueError(f"Missing required model metadata '{col}' for samples: {bad_missing_list}")

        n_uniq = adata_da.obs.groupby("sample", observed=True)[col].nunique(dropna=False)
        inconsistent = n_uniq[n_uniq != 1].index.astype(str).tolist()
        if inconsistent:
            raise ValueError(f"Inconsistent within-sample '{col}' metadata for samples: {inconsistent}")

    sample_design_cols = ["sample"] + sorted(required_model_columns - {"sample"})
    sample_design = (
        adata_da.obs[sample_design_cols]
        .drop_duplicates()
        .sort_values("sample")
        .reset_index(drop=True)
    )
    sample_design["sample"] = sample_design["sample"].astype(str)
    if sample_design["sample"].duplicated().any():
        raise ValueError("Duplicate sample rows found in sample_design.")

    sample_design.to_csv(inspection_dir / "sample_design.csv", index=False)

    if donor_in_model:
        donor_summary = (
            sample_design.groupby("donor", observed=True)[contrast_variable]
            .agg(lambda x: "|".join(sorted(x.astype(str).unique())))
            .reset_index()
        )
        donor_summary.to_csv(inspection_dir / "donor_design_summary.csv", index=False)

    categorical_cols, continuous_cols = resolve_covariate_types(
        sample_design=sample_design,
        formula_variables=formula_variables,
        contrast_variable=contrast_variable,
        categorical_covariates=args.categorical_covariates,
        continuous_covariates=args.continuous_covariates,
    )
    ordered_covars = [v for v in sorted(formula_variables) if v != contrast_variable] + [contrast_variable]
    build_python_validation_design_matrix(
        sample_design=sample_design,
        ordered_covariates=ordered_covars,
        contrast_variable=contrast_variable,
        contrast_test=contrast_test,
        contrast_reference=contrast_reference,
        categorical_cols=categorical_cols,
        continuous_cols=continuous_cols,
    )
    checkpoint(
        f"Validated full-rank sample design ({len(sample_design)} samples; "
        f"categorical={categorical_cols}, continuous={continuous_cols})"
    )

    # 7. Run canonical Bioconductor miloR
    obs_cols_for_r = list(dict.fromkeys(["sample", args.annotation] + sample_design_cols))
    obs_for_r = adata_da.obs[obs_cols_for_r].copy()
    for c in obs_for_r.columns:
        obs_for_r[c] = obs_for_r[c].astype(str)

    rds_path = (outdir / f"{annotation_safe}_milo.rds") if args.save_rds else None
    checkpoint(f"Launching canonical Bioconductor miloR (k={args.neighbors}, d={d_eff}, prop={args.nhood_prop})...")
    r_out = run_milor_backend(
        obs_df=obs_for_r,
        sample_design=sample_design,
        emb_array=emb_array,
        basis_array=basis_array,
        r_formula=r_formula,
        contrast_variable=contrast_variable,
        contrast_test=str(contrast_test),
        contrast_reference=str(contrast_reference),
        categorical_cols=categorical_cols,
        continuous_cols=continuous_cols,
        annotation_col=args.annotation,
        neighbors=args.neighbors,
        nhood_prop=args.nhood_prop,
        refinement_scheme=args.refinement_scheme,
        fdr_weighting=args.fdr_weighting,
        norm_method=args.norm_method,
        min_annotation_frac=args.min_annotation_frac,
        model_contrasts=args.model_contrasts,
        random_seed=args.random_seed,
        r_backend=args.r_backend,
        rscript_bin=args.rscript_bin,
        rds_path=rds_path,
    )
    milo_results = r_out["milo_results"]
    nhood_counts = r_out["nhood_counts"]
    nhood_edges = r_out["nhood_edges"]
    checkpoint(f"Bioconductor miloR finished ({len(milo_results):,} neighbourhoods tested)")

    # 8. Export neighbourhood tables & consistent cell-type summaries
    milo_results.to_csv(nhood_dir / "all_neighborhoods.csv", index=False)
    nhood_counts.to_csv(nhood_dir / "nhood_counts.csv", index=False)
    nhood_edges.to_csv(nhood_dir / "nhood_overlap_edges.csv", index=False)
    milo_results.sort_values(["nhood_annotation", "SpatialFDR"]).to_csv(
        nhood_dir / "annotated_neighborhoods.csv", index=False
    )

    sig_mask = (milo_results["SpatialFDR"] < args.fdr_threshold) & (
        milo_results["logFC"].abs() >= args.min_abs_logFC
    )
    nom_mask = (milo_results["PValue"] < args.nominal_p_threshold) & (
        milo_results["logFC"].abs() >= args.min_abs_logFC
    )
    significant_nhoods = milo_results[sig_mask].copy()
    nominal_nhoods = milo_results[nom_mask].copy()
    test_safe = safe_filename(contrast_test)

    significant_nhoods.to_csv(nhood_dir / "significant_neighborhoods.csv", index=False)
    nominal_nhoods.to_csv(nhood_dir / "nominal_neighborhoods.csv", index=False)
    significant_nhoods[significant_nhoods["logFC"] > 0].to_csv(
        nhood_dir / f"significant_{test_safe}_up.csv", index=False
    )
    significant_nhoods[significant_nhoods["logFC"] < 0].to_csv(
        nhood_dir / f"significant_{test_safe}_down.csv", index=False
    )
    nominal_nhoods[nominal_nhoods["logFC"] > 0].to_csv(
        nhood_dir / f"nominal_{test_safe}_up.csv", index=False
    )
    nominal_nhoods[nominal_nhoods["logFC"] < 0].to_csv(
        nhood_dir / f"nominal_{test_safe}_down.csv", index=False
    )

    cell_type_summary, annotation_p_summary = summarize_da_by_cell_type(
        milo_results=milo_results,
        fdr_threshold=args.fdr_threshold,
        nominal_p_threshold=args.nominal_p_threshold,
        min_abs_logFC=args.min_abs_logFC,
    )
    cell_type_summary.to_csv(celltype_dir / "cell_type_summary.csv", index=False)
    annotation_p_summary.to_csv(celltype_dir / "annotation_pvalue_summary.csv", index=False)

    for ann_label, sub in milo_results.groupby("nhood_annotation", observed=True, sort=True):
        sub.sort_values("SpatialFDR").to_csv(
            celltype_dir / f"{safe_filename(ann_label)}.csv", index=False
        )

    diagnostics_info = build_milo_diagnostics_report(
        milo_results=milo_results,
        sample_design=sample_design,
        contrast_variable=contrast_variable,
        contrast_test=str(contrast_test),
        contrast_reference=str(contrast_reference),
        min_annotation_frac=args.min_annotation_frac,
        fdr_threshold=args.fdr_threshold,
        min_abs_logFC=args.min_abs_logFC,
    )
    (inspection_dir / "diagnostics.txt").write_text(diagnostics_info["text"], encoding="utf-8")
    checkpoint("Neighbourhood & cell-type summary tables exported")

    # 9. Generate static publication/diagnostic PNGs
    plot_da_volcano(
        milo_results=milo_results,
        outpath=plots_dir / "DA_volcano.png",
        fdr_threshold=args.fdr_threshold,
        nominal_p_threshold=args.nominal_p_threshold,
        min_abs_logFC=args.min_abs_logFC,
    )
    plot_da_beeswarm(
        milo_results=milo_results,
        outpath=plots_dir / "DA_beeswarm.png",
        contrast_test=str(contrast_test),
        contrast_reference=str(contrast_reference),
        fdr_threshold=args.fdr_threshold,
    )
    plot_all_nhood_graphs(
        milo_results=milo_results,
        nhood_edges=nhood_edges,
        outdir=plots_dir,
        fdr_threshold=args.fdr_threshold,
        nominal_threshold=args.nominal_p_threshold,
        min_abs_logFC=args.min_abs_logFC,
    )
    plot_celltype_summary(
        cell_type_summary=cell_type_summary,
        outpath=plots_dir / "celltype_summary_significant.png",
        positive_col="n_significant_positive",
        negative_col="n_significant_negative",
        contrast_test=str(contrast_test),
        contrast_reference=str(contrast_reference),
        title="Significant Differential Abundance by Annotation",
        xlabel=f"SpatialFDR < {args.fdr_threshold} & |logFC| ≥ {args.min_abs_logFC} neighbourhoods",
    )
    plot_celltype_summary(
        cell_type_summary=cell_type_summary,
        outpath=plots_dir / "celltype_summary_nominal.png",
        positive_col="n_nominal_positive",
        negative_col="n_nominal_negative",
        contrast_test=str(contrast_test),
        contrast_reference=str(contrast_reference),
        title="Nominal Differential Abundance by Annotation",
        xlabel=f"PValue < {args.nominal_p_threshold} & |logFC| ≥ {args.min_abs_logFC} neighbourhoods",
    )
    plot_annotation_logFC(milo_results=milo_results, outpath=plots_dir / "annotation_logFC.png")
    plot_annotation_median_logFC(
        cell_type_summary=cell_type_summary,
        outpath=plots_dir / "annotation_median_logFC.png",
        contrast_test=str(contrast_test),
        contrast_reference=str(contrast_reference),
    )
    plot_pvalue_diagnostics(
        milo_results=milo_results,
        annotation_summary=annotation_p_summary,
        plots_dir=plots_dir,
        n_samples=len(sample_design),
    )
    checkpoint("Static diagnostic plots generated")

    # 10. Finalize manifest & write self-contained interactive HTML5 explorer
    run_manifest.update(
        {
            "embedding_resolved": emb_key,
            "basis_resolved": basis_key,
            "npcs_effective": d_eff,
            "categorical_covariates": categorical_cols,
            "continuous_covariates": continuous_cols,
            "selected_samples": sample_design["sample"].tolist(),
            "n_selected_samples": int(len(sample_design)),
            "n_cells": int(adata_da.n_obs),
            "n_genes": int(adata_da.n_vars),
            "n_neighborhoods": int(len(milo_results)),
            "n_significant_neighborhoods": int(len(significant_nhoods)),
            "n_annotations": int(len(cell_type_summary)),
            "qc_status": diagnostics_info["qc_status"],
            "qc_flags": diagnostics_info["qc_flags"],
            "r_backend_used": r_out["backend_used"],
            "r_versions": r_out["r_versions"],
        }
    )
    manifest_file.write_text(json.dumps(run_manifest, indent=2), encoding="utf-8")

    html_out_path = (
        Path(args.html_output).resolve()
        if args.html_output
        else (outdir / f"{analysis_safe}_{annotation_safe}_DA_report.html")
    )
    html_payload = build_da_html_payload(
        run_manifest=run_manifest,
        milo_results=milo_results,
        nhood_counts=nhood_counts,
        nhood_edges=nhood_edges,
        sample_design=sample_design,
        sample_cell_counts_df=sample_cell_counts,
        diagnostics_info=diagnostics_info,
        fdr_threshold=args.fdr_threshold,
        nominal_p_threshold=args.nominal_p_threshold,
        min_abs_logFC=args.min_abs_logFC,
        min_annotation_frac=args.min_annotation_frac,
    )
    render_da_html_report(html_payload, html_out_path)
    checkpoint(f"Interactive HTML report written: {html_out_path}")
    checkpoint("Milo differential abundance analysis complete")
    return html_out_path


if __name__ == "__main__":
    main()
