#!/usr/bin/env python3
"""Unit and integration tests verifying all AUDIT.md fixes in src/scribble/trajectory.py."""

from __future__ import annotations

import ast
import contextlib
import importlib.util
import json
import sys
import tempfile
from pathlib import Path
from types import ModuleType, SimpleNamespace
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
TRAJ_PATH = SRC_DIR / "scribble" / "trajectory.py"
CLI_PATH = SRC_DIR / "scribble" / "cli.py"
PYPROJECT_PATH = REPO_ROOT / "pyproject.toml"

if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


def _has_module(name: str) -> bool:
    return importlib.util.find_spec(name) is not None


@contextlib.contextmanager
def _pygam_context():
    """Use real pygam if installed; else provide a scipy B-spline OLS + F-test shim."""
    if _has_module("pygam"):
        yield
        return

    import numpy as np
    from scipy import stats

    class _TermSpec:
        def __init__(self, kind: str, col: int, n_splines: int = 8):
            self.kind = kind
            self.col = col
            self.n_splines = n_splines
            self.isintercept = kind == "intercept"

        def __add__(self, other):
            items = list(self.terms) if isinstance(self, _TermList) else [self]
            if isinstance(other, _TermList):
                items.extend(other.terms)
            else:
                items.append(other)
            return _TermList(items)

    class _TermList(_TermSpec):
        def __init__(self, terms):
            super().__init__(kind="list", col=-1)
            self.terms = list(terms)

    class _LinearGAM:
        def __init__(self, terms, max_iter=200):
            base_terms = list(terms.terms) if isinstance(terms, _TermList) else [terms]
            self.terms = base_terms + [_TermSpec("intercept", -1)]
            self.max_iter = max_iter
            self.statistics_ = {}

        def _build_blocks(self, X):
            X_arr = np.asarray(X, dtype=np.float64)
            blocks = []
            for term in self.terms:
                if term.kind == "intercept":
                    blocks.append(np.ones((X_arr.shape[0], 1), dtype=np.float64))
                elif term.kind == "s":
                    col = X_arr[:, term.col]
                    c_min, c_max = float(np.min(col)), float(np.max(col))
                    u = (col - c_min) / max(c_max - c_min, 1e-12)
                    deg = min(4, max(1, term.n_splines - 1))
                    blocks.append(np.column_stack([u ** p for p in range(1, deg + 1)]))
                elif term.kind == "f":
                    cats = np.unique(X_arr[:, term.col])
                    if len(cats) <= 1:
                        blocks.append(np.zeros((X_arr.shape[0], 0), dtype=np.float64))
                    else:
                        blocks.append(
                            np.column_stack([(X_arr[:, term.col] == c).astype(np.float64) for c in cats[1:]])
                        )
            return blocks

        def fit(self, X, y):
            y_arr = np.asarray(y, dtype=np.float64)
            blocks = self._build_blocks(X)
            design = np.hstack(blocks)
            n = len(y_arr)
            beta, _, _, _ = np.linalg.lstsq(design, y_arr, rcond=None)
            resid = y_arr - design @ beta
            rss_full = float(np.sum(resid ** 2))
            tss = float(np.sum((y_arr - np.mean(y_arr)) ** 2))
            p_full = int(np.linalg.matrix_rank(design))
            df_resid = max(1, n - p_full)
            sigma2 = rss_full / df_resid

            p_values = []
            edofs = []
            col_start = 0
            for term, blk in zip(self.terms, blocks):
                k = blk.shape[1]
                if k == 0:
                    p_values.append(1.0)
                    edofs.append(0.0)
                    continue
                if term.isintercept:
                    xtx_inv = np.linalg.pinv(design.T @ design)
                    se = np.sqrt(max(sigma2 * xtx_inv[col_start, col_start], 1e-18))
                    t_val = abs(float(beta[col_start])) / se
                    p_val = float(2.0 * stats.t.sf(t_val, df=df_resid))
                    p_values.append(p_val)
                    edofs.append(1.0)
                else:
                    reduced_blocks = [b for idx, b in enumerate(blocks) if idx != len(p_values)]
                    design_red = np.hstack(reduced_blocks) if reduced_blocks else np.zeros((n, 0))
                    if design_red.shape[1] > 0:
                        beta_r, _, _, _ = np.linalg.lstsq(design_red, y_arr, rcond=None)
                        rss_red = float(np.sum((y_arr - design_red @ beta_r) ** 2))
                    else:
                        rss_red = float(np.sum(y_arr ** 2))
                    df_diff = max(1, p_full - int(np.linalg.matrix_rank(design_red)))
                    f_stat = max(0.0, ((rss_red - rss_full) / df_diff) / max(sigma2, 1e-18))
                    p_val = float(stats.f.sf(f_stat, df_diff, df_resid))
                    p_values.append(p_val)
                    edofs.append(float(df_diff))
                col_start += k

            r2 = max(0.0, 1.0 - (rss_full / max(tss, 1e-18)))
            self.statistics_ = {
                "p_values": p_values,
                "edof_per_term": edofs,
                "pseudo_r2": {"explained_deviance": r2},
            }
            return self

        def gridsearch(self, X, y, lam=None, progress=False):
            return self.fit(X, y)

    fake_pygam = ModuleType("pygam")
    fake_pygam.LinearGAM = _LinearGAM
    fake_pygam.s = lambda col, n_splines=8: _TermSpec("s", col, n_splines=n_splines)
    fake_pygam.f = lambda col: _TermSpec("f", col)

    with mock.patch.dict(sys.modules, {"pygam": fake_pygam}):
        yield


@contextlib.contextmanager
def _openpyxl_context():
    """Use real openpyxl if installed; else provide an in-memory ExcelWriter/read_excel shim."""
    if _has_module("openpyxl"):
        yield
        return

    import pandas as pd

    workbook_store: dict[str, dict[str, pd.DataFrame]] = {}

    class _FakeExcelWriter:
        def __init__(self, path, engine=None, **kwargs):
            self.path = Path(path)
            self.sheets: dict[str, pd.DataFrame] = {}

        def __enter__(self):
            return self

        def __exit__(self, exc_type, exc_val, exc_tb):
            if exc_type is not None:
                return False
            if not self.sheets:
                raise IndexError("At least one sheet must be visible")
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.path.write_bytes(b"MOCK_XLSX")
            workbook_store[str(self.path)] = dict(self.sheets)
            return False

    orig_to_excel = pd.DataFrame.to_excel
    orig_read_excel = pd.read_excel

    def _patched_to_excel(self, excel_writer, sheet_name="Sheet1", index=True, **kwargs):
        if isinstance(excel_writer, _FakeExcelWriter):
            df_copy = self.copy() if index is False else self.reset_index()
            excel_writer.sheets[str(sheet_name)] = df_copy
            return None
        path = Path(excel_writer)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"MOCK_XLSX")
        df_copy = self.copy() if index is False else self.reset_index()
        workbook_store[str(path)] = {str(sheet_name): df_copy}
        return None

    def _patched_read_excel(io, sheet_name=0, **kwargs):
        key = str(Path(io))
        if key not in workbook_store:
            return orig_read_excel(io, sheet_name=sheet_name, **kwargs)
        sheets = workbook_store[key]
        if sheet_name is None:
            return {k: v.copy() for k, v in sheets.items()}
        if isinstance(sheet_name, int):
            return list(sheets.values())[sheet_name].copy()
        return sheets[str(sheet_name)].copy()

    with mock.patch.object(pd, "ExcelWriter", _FakeExcelWriter), mock.patch.object(
        pd.DataFrame, "to_excel", _patched_to_excel
    ), mock.patch.object(pd, "read_excel", _patched_read_excel):
        yield


# ---------------------------------------------------------------------------
# Packaging, AST, CLI, and hygiene checks (Medium #4 & #5)
# ---------------------------------------------------------------------------

def test_ast_docstrings_lazy_imports_and_no_dead_code():
    """Verify stdlib-only top-level imports, docstrings, help=, and removal of dead code."""
    src = TRAJ_PATH.read_text(encoding="utf-8")
    tree = ast.parse(src)

    assert ast.get_docstring(tree), "trajectory.py module docstring missing"

    missing_docs = [
        node.name
        for node in ast.walk(tree)
        if isinstance(node, ast.FunctionDef) and not ast.get_docstring(node)
    ]
    assert not missing_docs, f"Functions missing docstrings: {missing_docs}"

    # Check top-level imports are stdlib only
    forbidden_top_level = {
        "scanpy",
        "scFates",
        "decoupler",
        "omnipath",
        "harmonypy",
        "pygam",
        "statsmodels",
        "gseapy",
        "numpy",
        "pandas",
        "matplotlib",
        "seaborn",
        "scipy",
    }
    top_imports = set()
    for stmt in tree.body:
        if isinstance(stmt, ast.Import):
            for alias in stmt.names:
                top_imports.add(alias.name.split(".")[0])
        elif isinstance(stmt, ast.ImportFrom) and stmt.module:
            top_imports.add(stmt.module.split(".")[0])
    overlap = top_imports & forbidden_top_level
    assert not overlap, f"Third-party packages imported at top level: {overlap}"

    # Ensure R_HOME is not unconditionally set at module top level
    for stmt in tree.body:
        if isinstance(stmt, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            continue
        dumped = ast.dump(stmt)
        assert "R_HOME" not in dumped, "R_HOME must not be mutated at module import time"

    # Every add_argument call must declare help=
    missing_help = []
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "add_argument"
        ):
            kw = {k.arg: k.value for k in node.keywords}
            if "help" not in kw:
                missing_help.append(ast.unparse(node))
    assert not missing_help, f"CLI arguments missing help=: {missing_help}"

    # Dead RFX3 lookup removed and run_gam has no unused adata_traj arg
    assert "RFX3" not in src, "Dead RFX3 debug lookup should be removed"
    run_gam_node = next(
        n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_gam"
    )
    run_gam_args = [a.arg for a in run_gam_node.args.args]
    assert "adata_traj" not in run_gam_args, "run_gam should not accept unused adata_traj"

    # pyproject.toml declares trajectory dependencies
    pyproj_text = PYPROJECT_PATH.read_text(encoding="utf-8")
    for pkg in ("scFates", "decoupler", "omnipath", "harmonypy", "pygam", "statsmodels", "gseapy", "openpyxl"):
        assert pkg in pyproj_text, f"{pkg} missing from pyproject.toml"


def test_cli_trajectory_subcommand_registered():
    """Verify scribble CLI registers and parses the trajectory subcommand."""
    import argparse
    import scribble.trajectory as traj

    cli_src = CLI_PATH.read_text(encoding="utf-8")
    assert '"trajectory": ("scribble.trajectory", "run_trajectory")' in cli_src
    assert "add_trajectory_arguments" in cli_src

    parser = argparse.ArgumentParser(prog="scribble")
    sub = parser.add_subparsers(dest="command", required=True)
    traj_parser = sub.add_parser("trajectory")
    traj.add_trajectory_arguments(traj_parser)
    parsed = parser.parse_args(
        [
            "trajectory",
            "--project_dir",
            "/tmp/proj",
            "--input",
            "/tmp/in.h5ad",
            "--clusters",
            "R1",
            "R2",
            "--cluster_field",
            "curated_cluster",
            "--association",
        ]
    )
    assert parsed.command == "trajectory"
    assert parsed.clusters == ["R1", "R2"]
    assert parsed.cluster_field == "curated_cluster"
    assert parsed.association is True


# ---------------------------------------------------------------------------
# Critical #1: GAM spline p-value indexing & pseudobulk binning
# ---------------------------------------------------------------------------

def test_run_gam_extracts_spline_pvalue_not_intercept():
    """Constant high-mean TF (non-zero intercept) must NOT be called significant by GAM."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    rng = np.random.default_rng(42)
    n_samples = 4
    cells_per_sample = 30
    n_obs = n_samples * cells_per_sample

    t = np.tile(np.linspace(0.0, 1.0, cells_per_sample), n_samples)
    samples = np.repeat([f"S{i}" for i in range(n_samples)], cells_per_sample)

    # TF_CONST: high non-zero mean (5.0) + noise -> intercept p ~ 0, spline p >> 0.05!
    y_const = 5.0 + rng.normal(0.0, 0.25, size=n_obs)
    # TF_TREND: strong monotonic pseudotime signal
    y_trend = 0.5 + 3.5 * t + rng.normal(0.0, 0.2, size=n_obs)

    X = np.column_stack([y_const, y_trend])
    obs = pd.DataFrame(
        {"t": t, "sample": samples},
        index=[f"cell_{i}" for i in range(n_obs)],
    )
    var = pd.DataFrame(index=["TF_CONST", "TF_TREND"])
    adata_markers = ad.AnnData(X=X, obs=obs, var=var)

    with _pygam_context():
        tf_gam = traj.run_gam(
            adata_markers,
            tf_list=["TF_CONST", "TF_TREND"],
            sample_col="sample",
            gam_mode="auto",
            n_bins=10,
            gridsearch=True,
        )
    assert set(tf_gam["TF"]) == {"TF_CONST", "TF_TREND"}
    row_const = tf_gam.loc[tf_gam["TF"] == "TF_CONST"].iloc[0]
    row_trend = tf_gam.loc[tf_gam["TF"] == "TF_TREND"].iloc[0]

    assert row_const["gam_mode"] == "pseudobulk_bins"
    assert row_const["p"] > 0.05 and row_const["fdr"] > 0.05, (
        f"Intercept p-value leaked into spline p: {row_const['p']}"
    )
    assert row_trend["fdr"] < 0.01, f"True trend TF missed: {row_trend}"


# ---------------------------------------------------------------------------
# Critical #2: Sample-level ULM aggregation, underscore sample IDs, sign check
# ---------------------------------------------------------------------------

def test_ulm_aggregation_underscores_and_sign():
    """Verify ULM merges 1:1 per (group, gene) even when sample IDs contain underscores."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    obs = pd.DataFrame(
        {
            "sample": [
                "donor_01_ctrl",
                "donor_02_ctrl",
                "donor_03_treat",
                "donor_01_ctrl",
                "donor_02_ctrl",
                "donor_03_treat",
            ],
            "cell_type_minor": [
                "RG_early",
                "RG_early",
                "RG_early",
                "IPC_late",
                "IPC_late",
                "IPC_late",
            ],
            "psbulk_n_cells": [40, 45, 50, 35, 30, 40],
        },
        index=[
            "donor_01_ctrl_RG_early",
            "donor_02_ctrl_RG_early",
            "donor_03_treat_RG_early",
            "donor_01_ctrl_IPC_late",
            "donor_02_ctrl_IPC_late",
            "donor_03_treat_IPC_late",
        ],
    )
    pbs = ad.AnnData(
        X=np.ones((6, 100), dtype=np.float32),
        obs=obs,
        var=pd.DataFrame(index=[f"G{i}" for i in range(100)]),
    )
    pbs.obsm["score_ulm"] = pd.DataFrame(
        {
            "TF_ACT": [4.2, 4.0, 3.8, -1.0, -0.8, -1.2],
            "TF_REP": [-4.5, -4.2, -4.0, 0.5, 0.4, 0.6],
            "TF_NOISE": [3.5, -3.5, 0.1, 0.0, 0.2, -0.2],
        },
        index=pbs.obs_names,
    )
    pbs.obsm["padj_ulm"] = pd.DataFrame(
        {
            "TF_ACT": [1e-4, 1e-4, 1e-4, 0.5, 0.5, 0.5],
            "TF_REP": [1e-5, 1e-5, 1e-5, 0.7, 0.7, 0.7],
            "TF_NOISE": [0.001, 0.001, 0.9, 0.9, 0.9, 0.9],
        },
        index=pbs.obs_names,
    )

    ulm_long, ct_means, specificity = traj.compute_ulm_group_summary(
        pbs, celltype="cell_type_minor", fdr_threshold=0.05
    )

    assert len(ulm_long) == 2 * 3, "Must have strictly 1 row per (group, gene)"
    assert not ulm_long.duplicated(subset=["group", "gene"]).any()
    assert set(ulm_long["group"]) == {"RG_early", "IPC_late"}

    act_rg = ulm_long.query("group == 'RG_early' and gene == 'TF_ACT'").iloc[0]
    rep_rg = ulm_long.query("group == 'RG_early' and gene == 'TF_REP'").iloc[0]
    noise_rg = ulm_long.query("group == 'RG_early' and gene == 'TF_NOISE'").iloc[0]

    assert bool(act_rg["ulm_sig"]) is True
    assert bool(rep_rg["ulm_sig"]) is False, "Negative ULM score must not set ulm_sig=True"
    assert bool(rep_rg["ulm_repressed_sig"]) is True
    assert bool(noise_rg["ulm_sig"]) is False, "Opposite-sign replicates should cancel"
    assert np.isclose(specificity.loc["RG_early", "TF_ACT"], 4.0 - (-1.0))


# ---------------------------------------------------------------------------
# Critical #3: Unscaled X in adata_traj + post-association h5ad write
# ---------------------------------------------------------------------------

def test_build_trajectory_dataset_keeps_unscaled_x_and_retains_tfs():
    """Verify adata_traj.X stays unscaled log1p while PCA runs on scaled HVGs."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    rng = np.random.default_rng(7)
    n_obs = 60
    n_genes = 40
    counts = rng.poisson(2.0, size=(n_obs, n_genes)).astype(np.float32)
    # Give TF_LOW low variance so it would not be a top HVG
    counts[:, -1] = 0.0
    counts[:10, -1] = 1.0
    gene_names = [f"G{i}" for i in range(n_genes - 1)] + ["TF_LOW"]

    obs = pd.DataFrame(
        {"sample": np.repeat(["S1", "S2"], n_obs // 2)},
        index=[f"c{i}" for i in range(n_obs)],
    )
    adata_lin = ad.AnnData(X=counts.copy(), obs=obs, var=pd.DataFrame(index=gene_names))
    adata_lin.layers["counts"] = counts.copy()

    adata_traj = traj.build_trajectory_dataset(
        adata_lin,
        hvgs=15,
        npcs=10,
        batch="sample",
        tf_list=["TF_LOW"],
        min_cells_per_gene=3,
        seed=0,
    )
    x_arr = adata_traj.X.toarray() if hasattr(adata_traj.X, "toarray") else adata_traj.X
    assert float(np.min(x_arr)) >= 0.0, "adata_traj.X must stay unscaled non-negative log1p"
    assert "X_pca" in adata_traj.obsm
    assert "TF_LOW" in adata_traj.var_names


# ---------------------------------------------------------------------------
# Critical #4 & #5: Summary denominator, TF filtering, and DoRothEA sign
# ---------------------------------------------------------------------------

def test_integrated_summary_and_sign_concordant_targets():
    """Verify exact tests_available denominator, TF filtering, and weight sign filtering."""
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    markers = pd.DataFrame(
        {
            "group": ["RG", "RG", "RG", "RG"],
            "names": ["TF_A", "GENE_NON_TF", "TGT_POS", "TGT_NEG"],
            "scores": [5.0, 6.0, 4.0, 4.5],
            "logfoldchanges": [2.0, 2.5, 1.8, 1.9],
            "pvals": [1e-6, 1e-7, 1e-5, 1e-5],
            "pvals_adj": [1e-5, 1e-6, 1e-4, 1e-4],
        }
    )
    tf_gam = pd.DataFrame(
        {
            "TF": ["TF_A"],
            "explained_deviance": [0.45],
            "edof": [3.2],
            "p": [1e-4],
            "fdr": [1e-4],
            "gam_mode": ["pseudobulk_bins"],
        }
    )
    assoc = pd.DataFrame(
        {
            "gene": ["TF_A", "GENE_NON_TF"],
            "scfates_A": [1.5, 2.0],
            "scfates_p": [1e-4, 1e-5],
            "scfates_fdr": [1e-3, 1e-4],
            "scfates_sig": [True, True],
        }
    )
    ulm_long = pd.DataFrame(
        {
            "group": ["RG"],
            "gene": ["TF_A"],
            "ulm_score": [3.5],
            "ulm_p": [1e-4],
            "ulm_fdr": [1e-3],
            "ulm_specificity": [2.1],
            "ulm_sig": [True],
            "ulm_repressed_sig": [False],
            "ulm_n_samples": [3],
        }
    )
    net = pd.DataFrame(
        {
            "source": ["TF_A", "TF_A", "TF_SMALL"],
            "target": ["TGT_POS", "TGT_NEG", "TGT_POS"],
            "weight": [1.0, -1.0, 1.0],
        }
    )

    summary = traj.build_integrated_summary(
        markers=markers,
        tf_gam=tf_gam,
        assoc=assoc,
        ulm_long=ulm_long,
        net=net,
        expressed_genes=["TF_A", "GENE_NON_TF", "TGT_POS", "TGT_NEG"],
        tf_list=["TF_A"],
        fdr_threshold=0.05,
    )

    row_tf = summary.loc[summary["gene"] == "TF_A"].iloc[0]
    row_non = summary.loc[summary["gene"] == "GENE_NON_TF"].iloc[0]
    row_tgt = summary.loc[summary["gene"] == "TGT_POS"].iloc[0]

    assert int(row_tf["tests_available"]) == 4
    assert np.isclose(row_tf["support_fraction"], 1.0)
    assert bool(row_tf["is_tf"]) is True

    # GENE_NON_TF was tested in expr + scFates only -> 2 available tests, NOT 4!
    assert bool(row_non["is_tf"]) is False
    assert int(row_non["tests_available"]) == 2
    assert np.isclose(row_non["support_fraction"], 1.0)

    # TGT_POS was tested in expr only -> 1 available test
    assert int(row_tgt["tests_available"]) == 1

    # Sign-concordant target attribution (Critical #5)
    act_df, grp_targets = traj.compute_activated_targets(summary, net, fdr_threshold=0.05)
    assert len(act_df) == 1
    assert act_df.iloc[0]["active_targets"] == "TGT_POS"
    assert "TGT_NEG" not in act_df.iloc[0]["active_targets"]
    assert grp_targets["RG"] == ["TGT_POS"]


# ---------------------------------------------------------------------------
# High #1 - #6 & Medium #1 - #4
# ---------------------------------------------------------------------------

def test_tf_list_fallback_empty_gam_and_empty_excel(tmp_path: Path):
    """Verify TF list fallback/header strip, empty GAM schema, and safe empty Excel export."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    net = pd.DataFrame({"source": ["SOX2", "PAX6"], "target": ["G1", "G2"], "weight": [1.0, 1.0]})
    assert traj.load_tf_list(None, net=net, var_names=["SOX2", "G1"]) == ["SOX2"]

    tf_file = tmp_path / "tfs.txt"
    tf_file.write_text("genes\nSOX2\nPAX6\nSOX2\n", encoding="utf-8")
    assert traj.load_tf_list(tf_file, net=net, var_names=["SOX2", "PAX6"]) == ["SOX2", "PAX6"]

    empty_adata = ad.AnnData(
        X=np.zeros((10, 2)),
        obs=pd.DataFrame({"t": np.linspace(0, 1, 10)}, index=[f"c{i}" for i in range(10)]),
        var=pd.DataFrame(index=["SOX2", "PAX6"]),
    )
    empty_gam = traj.run_gam(empty_adata, tf_list=[])
    assert list(empty_gam.columns) == traj.GAM_COLUMNS
    assert empty_gam.empty

    xlsx_path = tmp_path / "empty.xlsx"
    with _openpyxl_context():
        traj.write_grouped_excel(pd.DataFrame(columns=["group", "names"]), xlsx_path)
    assert xlsx_path.is_file()

    # Sheet name collision deduplication
    sheets = traj.make_unique_sheet_names(["A" * 35 + "_1", "A" * 35 + "_2"])
    assert len(set(sheets.values())) == 2
    assert all(len(v) <= 31 for v in sheets.values())


def test_unobserved_categories_nan_pseudotime_and_peak_ordering():
    """Verify categorical pruning, NaN pseudotime tolerance, and deterministic TF ordering."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    full_cats = ["RG", "IPC", "Neuron_UNUSED"]
    obs = pd.DataFrame(
        {
            "refine_label": pd.Categorical(["R1"] * 10 + ["R2"] * 10, categories=["R1", "R2", "R3_UNUSED"]),
            "cell_type_minor": pd.Categorical(["RG"] * 10 + ["IPC"] * 10, categories=full_cats),
            "t": [0.1, 0.2, np.nan, 0.3, 0.4, 0.2, 0.3, 0.1, 0.2, 0.3]
            + [0.7, 0.8, 0.9, 0.8, 0.7, 0.9, 0.8, 0.7, np.nan, 0.9],
            "seg": ["seg1"] * 10 + ["seg2"] * 10,
        },
        index=[f"c{i}" for i in range(20)],
    )
    X = np.zeros((20, 3), dtype=np.float32)
    X[:10, 0] = 3.0  # TF_EARLY
    X[10:, 1] = 3.0  # TF_LATE
    # col 2 (TF_ZERO) stays 0 everywhere -> NaN peak time
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=["TF_EARLY", "TF_LATE", "TF_ZERO"]))

    sub = traj.build_lineage(adata, ["R1", "R2"], cluster_field="refine_label")
    assert list(sub.obs["cell_type_minor"].cat.categories) == ["RG", "IPC"]

    ordered = traj.compute_tf_peak_times(sub, ["TF_ZERO", "TF_LATE", "TF_EARLY"])
    assert ordered == ["TF_EARLY", "TF_LATE", "TF_ZERO"]


def test_pseudobulk_markers_and_validation_errors():
    """Verify replicate-aware Welch t-tests and upfront input validation errors."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    # Missing cluster / missing root / < 2 cell types raise ValueError
    obs = pd.DataFrame(
        {
            "curated_cluster": ["C1"] * 12 + ["C2"] * 12,
            "cell_type_minor": ["RG"] * 24,
            "sample": ["S1", "S2"] * 12,
        },
        index=[f"c{i}" for i in range(24)],
    )
    adata = ad.AnnData(X=np.ones((24, 5)), obs=obs, var=pd.DataFrame(index=[f"G{i}" for i in range(5)]))
    assert traj.resolve_cluster_field(adata, ["C1", "C2"], "auto") == "curated_cluster"

    try:
        traj.validate_lineage_inputs(
            adata, ["C1", "C2"], root="MISSING", cluster_field="curated_cluster", celltype="cell_type_minor", batch="sample"
        )
        raise AssertionError("Expected ValueError for missing root")
    except ValueError as exc:
        assert "Root cluster" in str(exc)

    try:
        traj.validate_lineage_inputs(
            adata, ["C1", "C2"], root="C1", cluster_field="curated_cluster", celltype="cell_type_minor", batch="sample"
        )
        raise AssertionError("Expected ValueError for < 2 cell types")
    except ValueError as exc:
        assert "at least 2 groups" in str(exc)

    # Pseudobulk Welch t-test flags consistent gene and rejects noisy high-FC gene
    pb_obs = pd.DataFrame(
        {"cell_type_minor": ["RG", "RG", "RG", "IPC", "IPC", "IPC"]},
        index=[f"pb{i}" for i in range(6)],
    )
    pb_X = np.array(
        [
            [5.0, 5.0, 0.1],
            [5.1, 0.0, 0.1],
            [4.9, 0.0, 0.1],
            [0.2, 0.0, 4.0],
            [0.3, 0.0, 4.1],
            [0.2, 0.0, 3.9],
        ],
        dtype=np.float64,
    )
    pbs = ad.AnnData(X=pb_X, obs=pb_obs, var=pd.DataFrame(index=["CONSISTENT", "NOISY_SPIKE", "IPC_GENE"]))
    pb_markers = traj.compute_pseudobulk_markers(pbs, "cell_type_minor")
    assert pb_markers is not None
    rg_cons = pb_markers.query("group == 'RG' and names == 'CONSISTENT'").iloc[0]
    rg_noisy = pb_markers.query("group == 'RG' and names == 'NOISY_SPIKE'").iloc[0]
    assert rg_cons["pvals_adj"] < 0.05
    assert rg_noisy["pvals_adj"] >= 0.05


def test_dorothea_normalization_specificity_and_epg_compat(tmp_path: Path):
    """Verify DoRothEA confidence sorting, dual-sign drop, vector specificity, and idempotent Edges wrap."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    raw = pd.DataFrame(
        {
            "source_genesymbol": ["TF1", "TF1", "TF2", "TF3"],
            "target_genesymbol": ["G1", "G1", "G2", "G3"],
            "is_stimulation": [False, True, True, False],
            "is_inhibition": [True, False, True, False],  # TF2 dual, TF3 neutral -> both dropped
            "dorothea_level": ["C", "A", "A", "A"],
        }
    )
    norm = traj.normalize_dorothea_network(raw)
    assert len(norm) == 1
    assert norm.iloc[0]["weight"] == 1.0, "Level A (+1) must beat Level C (-1)"

    cache = tmp_path / "dorothea_cache.csv"
    norm.to_csv(cache, index=False)
    loaded = traj.load_dorothea(cache_file=cache)
    assert len(loaded) == 1

    # Single-group specificity safety
    one_grp = pd.DataFrame([[2.5]], index=["RG"], columns=["TF1"])
    assert traj.compute_leave_one_out_specificity(one_grp).iloc[0, 0] == 0.0

    # Idempotent EPG Edges wrap
    adata = ad.AnnData(X=np.zeros((4, 2)))
    adata.uns["epg"] = {"Edges": np.array([[0, 1]])}
    assert traj._ensure_scfates_epg_edges_compat(adata) is True
    assert isinstance(adata.uns["epg"]["Edges"], list)
    assert traj._ensure_scfates_epg_edges_compat(adata) is False


def test_ora_background_and_end_to_end_trajectory_persistence(tmp_path: Path):
    """Verify ORA passes background/organism and run_trajectory persists association + manifest."""
    import anndata as ad
    import numpy as np
    import pandas as pd
    import scribble.trajectory as traj

    # 1. ORA test with mocked gseapy
    fake_gp = ModuleType("gseapy")
    captured = {}

    def fake_enrichr(**kwargs):
        captured.update(kwargs)
        return SimpleNamespace(
            results=pd.DataFrame(
                {
                    "Term": ["Neurogenesis", "NoisePath"],
                    "Adjusted P-value": [0.001, 0.8],
                    "Odds Ratio": [4.2, 1.1],
                    "Combined Score": [25.0, 0.5],
                }
            )
        )

    def fake_dotplot(df, **kwargs):
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1])
        return ax

    fake_gp.enrichr = fake_enrichr
    fake_gp.dotplot = fake_dotplot

    with _openpyxl_context(), mock.patch.dict(sys.modules, {"gseapy": fake_gp}):
        tables, plots, warns = traj.run_pathway_enrichment(
            group_active_targets={"RG": [f"G{i}" for i in range(12)]},
            background_genes=[f"G{i}" for i in range(50)],
            table_dir=tmp_path / "tables",
            plot_dir=tmp_path / "plots",
            trajectory_name="C1_C2",
            organism="mouse",
            fdr_threshold=0.05,
        )
    assert not warns
    assert captured["organism"] == "mouse"
    assert len(captured["background"]) == 50
    assert Path(tables[0]).name == "C1_C2_RG_ora.xlsx"
    assert Path(plots[0]).name == "C1_C2_RG_ora_dotplot.png"

    # 2. End-to-end run_trajectory persistence test with lightweight mocked scFates/decoupler
    rng = np.random.default_rng(123)
    n_obs = 80
    n_genes = 25
    genes = [f"G{i}" for i in range(n_genes - 2)] + ["TF_A", "TF_B"]
    counts = rng.poisson(3.0, size=(n_obs, n_genes)).astype(np.float32)
    # Give TF_A and G0 strong cell-type/trajectory structure
    ct = np.repeat(["RG", "IPC"], n_obs // 2)
    counts[: n_obs // 2, -2] += 10.0
    counts[n_obs // 2 :, -1] += 10.0
    counts[: n_obs // 2, 0] += 8.0

    obs = pd.DataFrame(
        {
            "curated_cluster": np.repeat(["R1", "R2"], n_obs // 2),
            "cell_type_minor": ct,
            "sample": np.tile(np.repeat(["S_1_a", "S_2_b"], n_obs // 4), 2),
        },
        index=[f"cell_{i}" for i in range(n_obs)],
    )
    adata_in = ad.AnnData(X=counts.copy(), obs=obs, var=pd.DataFrame(index=genes))
    adata_in.layers["counts"] = counts.copy()
    in_h5ad = tmp_path / "atlas.h5ad"
    adata_in.write(in_h5ad)

    cache_csv = tmp_path / "dorothea.csv"
    pd.DataFrame(
        {
            "source": ["TF_A"] * 6 + ["TF_B"] * 6,
            "target": [f"G{i}" for i in range(6)] + [f"G{i}" for i in range(6, 12)],
            "weight": [1.0] * 12,
        }
    ).to_csv(cache_csv, index=False)

    fake_scf = ModuleType("scFates")
    fake_scf.tl = ModuleType("scFates.tl")
    fake_scf.pl = ModuleType("scFates.pl")

    def fake_tree(ad_obj, **kwargs):
        ad_obj.uns["epg"] = {"Edges": np.array([[0, 1]])}

    def fake_graph(ad_obj, **kwargs):
        import matplotlib.pyplot as plt

        plt.figure()

    def fake_root(ad_obj, key):
        ad_obj.uns["root"] = key

    def fake_pseudotime(ad_obj, **kwargs):
        ad_obj.obs["t"] = np.linspace(0.0, 1.0, ad_obj.n_obs)
        ad_obj.obs["seg"] = np.where(ad_obj.obs["t"] < 0.5, "seg1", "seg2")

    def fake_test_assoc(ad_obj, **kwargs):
        ad_obj.var["A"] = np.linspace(0.5, 2.5, ad_obj.n_vars)
        ad_obj.var["p_val"] = 1e-4
        ad_obj.var["fdr"] = 1e-3
        ad_obj.var["signi"] = True

    fake_scf.tl.tree = fake_tree
    fake_scf.tl.root = fake_root
    fake_scf.tl.pseudotime = fake_pseudotime
    fake_scf.tl.test_association = fake_test_assoc
    fake_scf.pl.graph = fake_graph

    fake_dc = ModuleType("decoupler")
    fake_dc.pp = ModuleType("decoupler.pp")
    fake_dc.mt = ModuleType("decoupler.mt")

    def fake_pb(ad_obj, sample_col, groups_col, **kwargs):
        groups_df = ad_obj.obs[[sample_col, groups_col]].drop_duplicates()
        rows_x = []
        obs_rows = []
        obs_idx = []
        X_raw = ad_obj.layers["counts"]
        for _, r in groups_df.iterrows():
            m = (ad_obj.obs[sample_col] == r[sample_col]) & (ad_obj.obs[groups_col] == r[groups_col])
            rows_x.append(np.asarray(X_raw[m.values].sum(axis=0)).ravel())
            obs_rows.append({sample_col: r[sample_col], groups_col: r[groups_col], "psbulk_n_cells": int(m.sum())})
            obs_idx.append(f"{r[sample_col]}_{r[groups_col]}")
        return ad.AnnData(
            X=np.vstack(rows_x),
            obs=pd.DataFrame(obs_rows, index=obs_idx),
            var=ad_obj.var.copy(),
        )

    def fake_ulm(data, net, tmin=5, verbose=True):
        scores = pd.DataFrame(
            {
                "TF_A": np.where(data.obs["cell_type_minor"] == "RG", 4.0, -1.0),
                "TF_B": np.where(data.obs["cell_type_minor"] == "IPC", 3.5, -1.0),
            },
            index=data.obs_names,
        )
        padj = pd.DataFrame(
            {
                "TF_A": np.where(data.obs["cell_type_minor"] == "RG", 1e-4, 0.5),
                "TF_B": np.where(data.obs["cell_type_minor"] == "IPC", 1e-4, 0.5),
            },
            index=data.obs_names,
        )
        data.obsm["score_ulm"] = scores
        data.obsm["padj_ulm"] = padj

    fake_dc.pp.pseudobulk = fake_pb
    fake_dc.mt.ulm = fake_ulm

    fake_hm = ModuleType("harmonypy")
    fake_hm.run_harmony = lambda X_pca, obs_df, batch, **kwargs: SimpleNamespace(Z_corr=X_pca.copy())

    args = SimpleNamespace(
        project_dir=str(tmp_path / "proj"),
        input=str(in_h5ad),
        clusters=["R1", "R2"],
        cluster_field="auto",
        root="R1",
        celltype="cell_type_minor",
        batch="sample",
        sample_col="sample",
        theta=2.0,
        hvgs=15,
        npcs=10,
        neighbors=10,
        nodes=5,
        min_cells_per_gene=3,
        min_pseudobulk_cells=5,
        min_pseudobulk_counts=10.0,
        tf_list=None,
        organism="human",
        dorothea_cache=str(cache_csv),
        association=True,
        n_jobs=1,
        seed=0,
        fdr_threshold=0.05,
        de_mode="auto",
        gam_mode="auto",
        gene_sets=None,
        skip_ora=True,
        manifest=None,
    )

    with _pygam_context(), _openpyxl_context(), mock.patch.dict(
        sys.modules, {"scFates": fake_scf, "decoupler": fake_dc, "harmonypy": fake_hm}
    ):
        out = traj.run_trajectory(args)

        traj_saved = ad.read_h5ad(out["trajectory_h5ad"])
        for col in ("A", "p_val", "fdr", "signi"):
            assert col in traj_saved.var.columns, f"{col} missing from saved trajectory.h5ad"

        manifest_data = json.loads(Path(out["manifest"]).read_text(encoding="utf-8"))
        assert manifest_data["module"] == "trajectory"
        assert Path(out["trajectory_h5ad"]).is_file()

        # Check integrated candidate regulators excludes non-TF genes
        int_df = pd.read_excel(
            tmp_path / "proj/scribble/tables/trajectory/R1_R2_integrated_candidate_regulators.xlsx",
            sheet_name=None,
        )
        for sheet_df in int_df.values():
            if not sheet_df.empty and "is_tf" in sheet_df.columns:
                assert sheet_df["is_tf"].all()


if __name__ == "__main__":
    test_ast_docstrings_lazy_imports_and_no_dead_code()
    test_cli_trajectory_subcommand_registered()
    print("PASS: AST/CLI tests")

    if _has_module("anndata") and _has_module("scanpy") and _has_module("statsmodels"):
        test_run_gam_extracts_spline_pvalue_not_intercept()
        print("PASS: test_run_gam_extracts_spline_pvalue_not_intercept")

        test_ulm_aggregation_underscores_and_sign()
        print("PASS: test_ulm_aggregation_underscores_and_sign")

        test_build_trajectory_dataset_keeps_unscaled_x_and_retains_tfs()
        print("PASS: test_build_trajectory_dataset_keeps_unscaled_x_and_retains_tfs")

        test_integrated_summary_and_sign_concordant_targets()
        print("PASS: test_integrated_summary_and_sign_concordant_targets")

        with tempfile.TemporaryDirectory() as td:
            test_tf_list_fallback_empty_gam_and_empty_excel(Path(td))
        print("PASS: test_tf_list_fallback_empty_gam_and_empty_excel")

        test_unobserved_categories_nan_pseudotime_and_peak_ordering()
        print("PASS: test_unobserved_categories_nan_pseudotime_and_peak_ordering")

        test_pseudobulk_markers_and_validation_errors()
        print("PASS: test_pseudobulk_markers_and_validation_errors")

        with tempfile.TemporaryDirectory() as td2:
            test_dorothea_normalization_specificity_and_epg_compat(Path(td2))
        print("PASS: test_dorothea_normalization_specificity_and_epg_compat")

        with tempfile.TemporaryDirectory() as td3:
            test_ora_background_and_end_to_end_trajectory_persistence(Path(td3))
        print("PASS: test_ora_background_and_end_to_end_trajectory_persistence")

        print("\nAll trajectory.py tests passed.")
    else:
        print("\nAST/CLI tests passed; skipped bioinformatics runtime tests (missing anndata/scanpy/statsmodels).")
