"""Unit tests verifying all 6 Medium fixes from AUDIT.md."""

import importlib.util
import json
import os
import random
import tempfile
import warnings
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


REPO_ROOT = Path(__file__).resolve().parents[1]
DGE_V3_PATH = REPO_ROOT / "scripts" / "DGE_v3.py"
DGE_COMPARE_PATH = REPO_ROOT / "scripts" / "DGE_compare.py"


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class _FakeRList:
    def __init__(self, mapping):
        self._mapping = mapping

    def rx2(self, key):
        return self._mapping[key]


# ---------------------------------------------------------------------------
# Medium 1: Vectorized pseudobulk (float64 precision) & DGE_compare direction
# ---------------------------------------------------------------------------

def test_vectorized_pseudobulk_precision_and_consistency():
    dge = load_module("DGE_v3_med1", DGE_V3_PATH)

    # 3 cells in S1 with float32 counts summing to 20,000,001 (exceeds float32 2^24 precision!)
    # float32 accumulation would round 16_777_216 + 3_222_785 inaccurately; float64 stays exact.
    counts = sparse.csr_matrix(
        np.array(
            [
                [16_000_000.0, 1.0],
                [4_000_000.0, 2.0],
                [1.0, 3.0],
                [10.0, 20.0],
                [30.0, 40.0],
            ],
            dtype=np.float32,
        )
    )
    obs = pd.DataFrame(
        {
            "sample": ["S1", "S1", "S1", "S2", "S2"],
            "cell_type": ["Neuron", "Neuron", "Neuron", "Neuron", "Neuron"],
            "treatment": ["veh", "veh", "veh", "IL17A", "IL17A"],
            "donor": ["D1", "D1", "D1", "D1", "D1"],
        },
        index=[f"c{i}" for i in range(5)],
    )
    adata = sc.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=["G1", "G2"]))
    adata.layers["counts"] = counts

    pb, meta_pb = dge.pseudobulk_celltype(
        adata,
        "Neuron",
        annotation="cell_type",
        min_cells_per_sample=2,
        required_model_columns={"donor", "treatment"},
    )
    assert pb.loc["S1", "G1"] == 20_000_001
    assert pb.loc["S1", "G2"] == 6
    assert pb.loc["S2", "G1"] == 40
    assert pb.loc["S2", "G2"] == 60
    assert meta_pb.loc["S1", "n_cells"] == 3
    assert meta_pb.loc["S1", "library_size"] == 20_000_007

    # Inconsistent metadata within a sample must still raise ValueError
    adata.obs.loc["c1", "donor"] = "D_other"
    try:
        dge.pseudobulk_celltype(
            adata,
            "Neuron",
            annotation="cell_type",
            min_cells_per_sample=2,
            required_model_columns={"donor", "treatment"},
        )
        raise AssertionError("Expected ValueError for inconsistent within-sample metadata")
    except ValueError as exc:
        assert "inconsistent" in str(exc).lower()


def test_vectorized_classify_direction_matches_scalar():
    compare = load_module("DGE_compare_med1", DGE_COMPARE_PATH)
    df = pd.DataFrame(
        {
            "a": [np.nan, 0.0, 1.5, -2.0, 1.0, 0.0],
            "b": [np.nan, 0.0, 0.2, -0.5, -1.0, 2.0],
        },
        index=["r0", "r1", "r2", "r3", "r4", "r5"],
    )
    vec = compare.classify_direction_matrix(df)
    scalar = df.apply(compare.classify_direction, axis=1)
    pd.testing.assert_series_equal(vec, scalar)
    assert list(vec) == [
        "NOT_TESTED",
        "ZERO_ONLY",
        "CONSISTENT_POSITIVE",
        "CONSISTENT_NEGATIVE",
        "MIXED_DIRECTION",
        "CONSISTENT_POSITIVE",
    ]


# ---------------------------------------------------------------------------
# Medium 2: Reproducibility controls (thread caps, seeds, environment manifest)
# ---------------------------------------------------------------------------

def test_reproducibility_controls_and_environment_metadata():
    dge = load_module("DGE_v3_med2", DGE_V3_PATH)
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        assert os.environ.get(var) is not None

    dge.set_global_seeds(123)
    r1, n1 = random.random(), float(np.random.rand())
    dge.set_global_seeds(123)
    r2, n2 = random.random(), float(np.random.rand())
    assert r1 == r2 and n1 == n2

    env = dge.collect_environment_metadata()
    assert "timestamp_utc" in env and "T" in env["timestamp_utc"]
    assert "python_version" in env
    assert env["packages"]["numpy"] is not None
    assert env["packages"]["pandas"] is not None


# ---------------------------------------------------------------------------
# Medium 3: Duplicate var_names check & n_genes_fitted vs n_genes_tested
# ---------------------------------------------------------------------------

def test_duplicate_gene_rejection_and_tested_gene_counts():
    dge = load_module("DGE_v3_med3", DGE_V3_PATH)

    # Duplicate gene identifiers must fail upfront in load_raw_counts_adata
    obs = pd.DataFrame(
        {"sample": ["S1", "S2"], "treatment": ["veh", "IL17A"]},
        index=["c1", "c2"],
    )
    X = sparse.csr_matrix([[5, 10], [15, 20]], dtype=np.int32)
    adata_dup = sc.AnnData(X=X, obs=obs, var=pd.DataFrame(index=["DUP", "DUP"]))
    adata_dup.layers["counts"] = X
    try:
        dge.load_raw_counts_adata(
            adata_dup,
            contrast_variable="treatment",
            contrast_test="IL17A",
            contrast_reference="veh",
        )
        raise AssertionError("Expected ValueError for duplicate gene names")
    except ValueError as exc:
        assert "duplicate gene" in str(exc).lower()

    # End-to-end main() recording n_genes_fitted vs n_genes_with_pval vs n_genes_tested
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        h5ad_path = tmp_path / "toy_med3.h5ad"
        obs_rows = []
        for s_name, trt in [("S1", "veh"), ("S2", "veh"), ("S3", "IL17A"), ("S4", "IL17A")]:
            for _ in range(25):
                obs_rows.append({"sample": s_name, "treatment": trt, "major": "Neuron"})
        obs_full = pd.DataFrame(obs_rows, index=[f"c{i}" for i in range(len(obs_rows))])
        X_full = sparse.csr_matrix(np.full((len(obs_full), 3), 5, dtype=np.int32))
        ad = sc.AnnData(X=X_full, obs=obs_full, var=pd.DataFrame(index=["G1", "G2", "G3"]))
        ad.layers["counts"] = X_full
        ad.write_h5ad(h5ad_path)

        fake_de = pd.DataFrame(
            {
                "gene": ["G1", "G2", "G3"],
                "baseMean": [100.0, 20.0, 5.0],
                "log2FoldChange": [2.0, -1.5, 0.2],
                "log2FoldChange_shrunk": [1.8, -0.4, 0.1],
                "lfcSE": [0.3, 0.4, 0.5],
                "stat": [4.5, -2.5, np.nan],
                "pval": [1e-5, 0.01, np.nan],
                "FDR": [1e-4, np.nan, np.nan],  # only G1 survived independent filtering
            }
        )
        fake_qc = {"cell_type": "Neuron", "qc_status": "OK"}

        with mock.patch.object(dge, "run_pydeseq2", return_value=(fake_de, None, None)), \
             mock.patch.object(dge, "generate_deseq2_inspection", return_value=fake_qc):
            dge.main(
                [
                    "--project_dir", str(tmp_path),
                    "--input_file", str(h5ad_path),
                    "--annotation", "major",
                    "--analysis_name", "med3_test",
                    "--formula", "~ treatment",
                    "--contrast", "treatment", "IL17A", "veh",
                    "--no-require_informative_donors",
                    "--lfc_shrink",
                    "--seed", "42",
                ]
            )

        outdir = tmp_path / "scribble" / "DGE" / "med3_test"
        summary = pd.read_csv(outdir / "major_DE_GSEA_summary.csv")
        assert int(summary.loc[0, "n_genes_fitted"]) == 3
        assert int(summary.loc[0, "n_genes_with_pval"]) == 2
        assert int(summary.loc[0, "n_genes_tested"]) == 1
        assert int(summary.loc[0, "n_FDR_005"]) == 1
        # With --lfc_shrink, G2 has |log2FoldChange_shrunk|=0.4 <= 0.5 so excluded from nominal
        nominal = pd.read_csv(outdir / "DE" / "major" / "Neuron_nominal.csv")
        assert list(nominal["gene"]) == ["G1"]
        manifest = json.loads((outdir / "major_run_manifest.json").read_text())
        assert manifest["seed"] == 42
        assert manifest["lfc_shrink"] is True
        assert "environment" in manifest and "timestamp_utc" in manifest["environment"]


# ---------------------------------------------------------------------------
# Medium 4: Contrast depth confounding & warning-free library metrics
# ---------------------------------------------------------------------------

def test_library_metrics_depth_confounding_and_no_warnings():
    dge = load_module("DGE_v3_med4", DGE_V3_PATH)

    # Constant arrays must produce NaN correlations with ZERO RuntimeWarnings
    info_const = pd.DataFrame(
        {
            "size_factor": [1.0, 1.0, 1.0, 1.0],
            "library_size": [1000.0, 1000.0, 1000.0, 1000.0],
            "n_cells": [50, 50, 50, 50],
            "treatment": ["veh", "veh", "IL17A", "IL17A"],
        },
        index=["S1", "S2", "S3", "S4"],
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        m_const = dge.calculate_library_metrics(
            info_const,
            contrast_variable="treatment",
            contrast_test="IL17A",
            contrast_reference="veh",
        )
    runtime_warns = [w for w in caught if issubclass(w.category, RuntimeWarning)]
    assert not runtime_warns, f"Unexpected RuntimeWarnings: {runtime_warns}"
    assert np.isnan(m_const["size_factor_library_corr"])
    assert np.isnan(m_const["cell_count_library_corr"])
    assert m_const["contrast_depth_confounded"] is False

    # Strongly depth-confounded design (10x more cells and reads in IL17A vs veh)
    info_conf = pd.DataFrame(
        {
            "size_factor": [0.2, 0.25, 0.22, 0.24, 2.0, 2.2, 2.1, 2.4],
            "library_size": [1e4, 1.2e4, 1.1e4, 1.3e4, 1e5, 1.2e5, 1.1e5, 1.3e5],
            "n_cells": [50, 60, 55, 65, 500, 600, 550, 650],
            "treatment": ["veh", "veh", "veh", "veh", "IL17A", "IL17A", "IL17A", "IL17A"],
        },
        index=[f"S{i}" for i in range(8)],
    )
    m_conf = dge.calculate_library_metrics(
        info_conf,
        contrast_variable="treatment",
        contrast_test="IL17A",
        contrast_reference="veh",
    )
    assert m_conf["n_cells_group_median_ratio"] >= 9.0
    assert m_conf["n_cells_contrast_pval"] < 0.05
    assert m_conf["contrast_depth_confounded"] is True


# ---------------------------------------------------------------------------
# Medium 5: edgeR QL diagnostics, MAD==0 fix, guarded plot_dispersion & count_true
# ---------------------------------------------------------------------------

def test_edger_ql_diagnostics_mad0_and_deseq_guards():
    dge = load_module("DGE_v3_med5", DGE_V3_PATH)

    # All-identical dispersions -> MAD == 0 must yield 0 outliers (NOT ~50%)
    fake_dge = _FakeRList(
        {
            "tagwise.dispersion": np.array([0.04, 0.04, 0.04, 0.04, 0.04]),
            "AveLogCPM": np.array([1.0, 2.0, 3.0, 4.0, 5.0]),
        }
    )
    fake_fit = _FakeRList(
        {
            "df.prior": np.array([10.0, 10.0, 10.0, 10.0, 2.0]),
            "s2.post": np.array([1.0, 1.1, 0.9, 1.0, 4.5]),
        }
    )
    diag = dge.calculate_edger_model_diagnostics(fake_dge, fit=fake_fit)
    assert diag["n_dispersion_outliers"] == 0
    assert diag["n_genes"] == 5
    assert diag["median_ql_df_prior"] == 10.0
    assert diag["min_ql_df_prior"] == 2.0
    assert diag["n_ql_outlier_genes"] == 1
    assert np.isfinite(diag["median_ql_dispersion"])

    # assess_edger_qc handles NaNs cleanly
    status, flags = dge.assess_edger_qc(
        {
            "pct_dispersion_outliers": np.nan,
            "median_bcv": np.nan,
            "max_bcv": np.nan,
            "pct_AveLogCPM_lt0": np.nan,
        }
    )
    assert status == "OK" and flags == []

    # plot_dispersion falls back to layers["normed_counts"] when _normed_means is absent
    fake_dds = SimpleNamespace(
        n_vars=3,
        var=pd.DataFrame(
            {
                "genewise_dispersions": [0.1, 0.2, 0.3],
                "dispersions": [0.12, 0.18, 0.25],
            },
            index=["G1", "G2", "G3"],
        ),
        layers={"normed_counts": np.array([[10.0, 20.0, 30.0], [12.0, 24.0, 36.0]])},
    )
    with tempfile.TemporaryDirectory() as tmp:
        dge.plot_dispersion(fake_dds, "Neuron", Path(tmp))
        assert (Path(tmp) / "dispersion.png").is_file()

    # count_true with object-dtype None/bool emits no FutureWarning
    fake_dds_bool = SimpleNamespace(
        var=pd.DataFrame({"_outlier_genes": pd.Series([True, False, None, True], dtype=object)})
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        n_true = dge.count_true(fake_dds_bool, "_outlier_genes")
    assert n_true == 2
    future_warns = [w for w in caught if issubclass(w.category, FutureWarning)]
    assert not future_warns, f"Unexpected FutureWarnings: {future_warns}"


# ---------------------------------------------------------------------------
# Medium 6: DGE_compare zero-sign fix, pyproject extras, legacy deprecation
# ---------------------------------------------------------------------------

def test_dge_compare_zero_sign_and_packaging():
    compare = load_module("DGE_compare_med6", DGE_COMPARE_PATH)
    de_cell = pd.DataFrame(
        {
            "analysis": ["A", "A", "B", "B"],
            "cell_type": ["Neuron"] * 4,
            "gene": ["G_zero", "G_pos", "G_zero", "G_pos"],
            "baseMean": [10.0] * 4,
            "log2FoldChange": [0.0, 1.5, 0.0, 1.2],
            "lfcSE": [0.1] * 4,
            "stat": [0.0, 4.0, 0.0, 3.5],
            "pval": [0.01, 0.001, 0.01, 0.001],
            "FDR": [0.02, 0.005, 0.02, 0.005],
        }
    )
    wide = compare.make_de_wide_for_cell(de_cell, ["A", "B"], "A", 0.05, 0.5).set_index("gene")
    # 0.0 vs 0.0 must NOT be classified as same direction
    assert bool(wide.loc["G_zero", "A_B_shared_sig_same_direction"]) is False
    assert bool(wide.loc["G_zero", "B_same_direction_as_A"]) is False
    assert bool(wide.loc["G_pos", "A_B_shared_sig_same_direction"]) is True

    conc = compare.de_concordance(de_cell, ["A", "B"], "A", 0.05, 0.5, 0.05)
    assert int(conc.loc[0, "n_sig_shared"]) == 2
    assert int(conc.loc[0, "n_sig_same_direction"]) == 1

    pyproject_text = (REPO_ROOT / "pyproject.toml").read_text()
    for dep in ("pydeseq2", "gseapy", "rpy2", "seaborn", "pytest"):
        assert dep in pyproject_text

    legacy_text = (REPO_ROOT / "scripts" / "DGE.py").read_text()
    assert "DeprecationWarning" in legacy_text


if __name__ == "__main__":
    tests = [
        test_vectorized_pseudobulk_precision_and_consistency,
        test_vectorized_classify_direction_matches_scalar,
        test_reproducibility_controls_and_environment_metadata,
        test_duplicate_gene_rejection_and_tested_gene_counts,
        test_library_metrics_depth_confounding_and_no_warnings,
        test_edger_ql_diagnostics_mad0_and_deseq_guards,
        test_dge_compare_zero_sign_and_packaging,
    ]
    for fn in tests:
        fn()
        print(f"PASS: {fn.__name__}")
    print(f"\nAll {len(tests)} Medium-fix tests passed.")
