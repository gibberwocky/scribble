"""Unit tests verifying all 11 High fixes from AUDIT.md."""

import importlib.util
import json
import os
import sys
import tempfile
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, stats


REPO_ROOT = Path(__file__).resolve().parents[1]
DGE_V3_PATH = REPO_ROOT / "scripts" / "DGE_v3.py"
DGE_COMPARE_PATH = REPO_ROOT / "scripts" / "DGE_compare.py"
sys.path.insert(0, str(REPO_ROOT / "src"))

from scribble.refine import restore_counts  # noqa: E402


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
# High 3 & 10: Direct import without rpy2/pydeseq2/gseapy & no R_HOME mutation
# ---------------------------------------------------------------------------

def test_clean_import_no_side_effects_and_lazy_rpy2():
    orig_r_home = os.environ.get("R_HOME")
    os.environ["R_HOME"] = "/custom/user/R"
    try:
        dge = load_module("DGE_v3_test_import", DGE_V3_PATH)
        # Importing DGE_v3 must NOT overwrite user's R_HOME or run CLI parsing
        assert os.environ["R_HOME"] == "/custom/user/R"
        assert hasattr(dge, "main")
        assert hasattr(dge, "parse_args")

        # _load_rpy2() should raise a helpful ImportError when rpy2 is absent
        with mock.patch.dict(sys.modules, {"rpy2": None, "rpy2.robjects": None}):
            try:
                dge._load_rpy2()
                raise AssertionError("Expected ImportError when rpy2 is missing")
            except ImportError as exc:
                assert "--method pydeseq2" in str(exc)
    finally:
        if orig_r_home is None:
            os.environ.pop("R_HOME", None)
        else:
            os.environ["R_HOME"] = orig_r_home


# ---------------------------------------------------------------------------
# High 1: Singleton unpaired donor removal & within-donor replicate handling
# ---------------------------------------------------------------------------

def test_donor_blocked_pseudobulk_singletons_and_replicates():
    dge = load_module("DGE_v3_high1", DGE_V3_PATH)
    pb = pd.DataFrame(
        {
            "G1": [10, 20, 30, 40, 50, 60, 70],
            "G2": [1, 2, 3, 4, 5, 6, 7],
        },
        index=["S1", "S2", "S3", "S4", "S5", "S6", "S7"],
    )
    meta = pd.DataFrame(
        {
            # D1 has 2 veh replicates + 1 IL17A; D2 is 1:1; D3 is 1:1; D_single is singleton unpaired
            "donor": ["D1", "D1", "D1", "D2", "D2", "D3", "D_single"],
            "treatment": ["veh", "veh", "IL17A", "veh", "IL17A", "veh", "IL17A"],
            "n_cells": [50, 60, 55, 40, 45, 30, 25],
            "library_size": [11, 22, 33, 44, 55, 66, 77],
            "sex": ["F", "F", "F", "M", "M", "F", "M"],
        },
        index=pb.index,
    )

    # Default: drops singleton unpaired donors (D3 and D_single each have 1 sample), warns on replicated D1
    pb_clean, meta_clean, audit = dge.prepare_donor_blocked_pseudobulk(
        pb,
        meta,
        contrast_variable="treatment",
        contrast_test="IL17A",
        contrast_reference="veh",
        donor_in_model=True,
        drop_singleton_unpaired_donors=True,
        collapse_donor_replicates=False,
    )
    assert audit["n_singleton_unpaired_donors_dropped"] == 2
    assert set(audit["dropped_singleton_donors"].split("|")) == {"D3", "D_single"}
    assert "D_single" not in set(meta_clean["donor"])
    assert "D3" not in set(meta_clean["donor"])
    assert audit["has_replicated_donors"] is True
    assert audit["design_warning"] == "REPLICATED_DONORS_PSEUDOREPLICATION"

    # With collapse_donor_replicates=True: sums D1 veh replicates (S1 + S2) into 1 profile
    pb_col, meta_col, audit_col = dge.prepare_donor_blocked_pseudobulk(
        pb,
        meta,
        contrast_variable="treatment",
        contrast_test="IL17A",
        contrast_reference="veh",
        donor_in_model=True,
        drop_singleton_unpaired_donors=True,
        collapse_donor_replicates=True,
    )
    assert audit_col["donor_replicates_collapsed"] is True
    assert len(pb_col) == 4  # D1_veh, D1_IL17A, D2_veh, D2_IL17A
    assert pb_col.loc["D1__veh", "G1"] == 30  # 10 + 20
    assert meta_col.loc["D1__veh", "n_cells"] == 110  # 50 + 60
    assert meta_col.loc["D1__veh", "n_collapsed_samples"] == 2


# ---------------------------------------------------------------------------
# High 2: Local GMT gene sets, overlap/case mismatch check, global BH-FDR
# ---------------------------------------------------------------------------

def test_local_gmt_overlap_and_global_bh_fdr():
    dge = load_module("DGE_v3_high2", DGE_V3_PATH)
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        gmt_file = tmp_path / "Hallmark.gmt"
        gmt_file.write_text(
            "PATHWAY_A\tdesc\tGENE1\tGENE2\tGENE3\tGENE4\n"
            "PATHWAY_B\tdesc\tGENE5\tGENE6\tGENE7\tGENE8\n"
        )
        gs = dge.resolve_gene_sets(gene_sets_dir=tmp_path)
        assert gs == {"Hallmark": str(gmt_file.resolve())}

        gmt_genes = dge.parse_gmt_genes(gmt_file)
        assert gmt_genes == {f"GENE{i}" for i in range(1, 9)}

        # Case-mismatch detection (mouse-like Title case vs UPPERCASE GMT)
        overlap_mouse = dge.compute_gsea_gene_overlap(
            [f"Gene{i}" for i in range(1, 9)], gmt_genes
        )
        assert overlap_mouse["exact_overlap_pct"] == 0.0
        assert overlap_mouse["case_insensitive_overlap_pct"] == 100.0
        assert overlap_mouse["case_mismatch_suspected"] is True
        assert overlap_mouse["low_overlap_warning"] is True

        # Exact match
        overlap_ok = dge.compute_gsea_gene_overlap(
            [f"GENE{i}" for i in range(1, 9)], gmt_genes
        )
        assert overlap_ok["exact_overlap_pct"] == 100.0
        assert overlap_ok["case_mismatch_suspected"] is False
        assert overlap_ok["low_overlap_warning"] is False

    # Global Benjamini-Hochberg FDR
    pvals = np.array([0.001, 0.02, np.nan, 0.5, 0.04])
    qvals = dge.benjamini_hochberg(pvals)
    assert np.isnan(qvals[2])
    expected_valid = stats.false_discovery_control(
        np.array([0.001, 0.02, 0.5, 0.04]), method="bh"
    )
    np.testing.assert_allclose(qvals[[0, 1, 3, 4]], expected_valid)


# ---------------------------------------------------------------------------
# High 4: Residual degrees of freedom & identical contrast guard
# ---------------------------------------------------------------------------

def test_residual_df_and_identical_contrast_guards():
    dge = load_module("DGE_v3_high4", DGE_V3_PATH)

    # Saturated 2x2 design (rank=2, n_samples=2 -> residual_df=0) must fail
    saturated = np.array([[1.0, 0.0], [1.0, 1.0]])
    try:
        dge.validate_design_matrix(saturated, formula="~ treatment")
        raise AssertionError("Expected ValueError for zero residual df")
    except ValueError as exc:
        assert "residual degrees of freedom" in str(exc)

    # Valid 4x2 design (residual_df=2) passes
    valid_design = np.array([[1.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.0, 1.0]])
    dge.validate_design_matrix(valid_design, formula="~ treatment")

    # Identical test and reference levels must raise ValueError
    counts = pd.DataFrame({"G1": [10, 20]}, index=["S1", "S2"])
    meta = pd.DataFrame({"treatment": ["veh", "veh"]}, index=["S1", "S2"])
    try:
        dge.validate_model_inputs(
            counts,
            meta,
            contrast_variable="treatment",
            contrast_test="veh",
            contrast_reference="veh",
            required_model_columns={"treatment"},
        )
        raise AssertionError("Expected ValueError for identical contrast levels")
    except ValueError as exc:
        assert "distinct" in str(exc)


# ---------------------------------------------------------------------------
# High 5: Non-numeric GSEApy res2d columns handled safely
# ---------------------------------------------------------------------------

def test_process_gsea_results_coerces_string_columns():
    dge = load_module("DGE_v3_high5", DGE_V3_PATH)
    res2d = pd.DataFrame(
        {
            "Term": ["P1", "P2", "P3", "P4"],
            "ES": ["0.7", "-0.6", "---", ""],
            "NES": ["2.1", "-1.9", "---", ""],
            "NOM p-val": ["0.001", "0.002", "---", ""],
            "FDR q-val": ["0.01", "0.03", "---", ""],
            "FWER p-val": ["0.02", "0.05", "---", ""],
        }
    )
    out = dge.process_gsea_results(res2d, contrast_test="IL17A", fdr_threshold=0.05)
    assert len(out["sig"]) == 2
    assert list(out["sig_up"]["Term"]) == ["P1"]
    assert list(out["sig_down"]["Term"]) == ["P2"]
    assert np.isnan(out["all"].loc[2, "NES"])
    assert np.isnan(out["all"].loc[3, "FDR q-val"])


# ---------------------------------------------------------------------------
# High 6: PCA & Cook's edge-case crashes prevented
# ---------------------------------------------------------------------------

def test_pca_and_cooks_edge_cases():
    dge = load_module("DGE_v3_high6", DGE_V3_PATH)
    with tempfile.TemporaryDirectory() as tmp:
        cell_dir = Path(tmp)

        # 1) Single gene -> scores has only 1 column; must not raise IndexError
        normed_1g = pd.DataFrame({"G1": [10.0, 20.0, 30.0]}, index=["S1", "S2", "S3"])
        info_1g = pd.DataFrame(
            {"treatment": ["veh", "IL17A", np.nan], "donor": ["D1", "D2", np.nan]},
            index=["S1", "S2", "S3"],
        )
        pca_df, explained, _, _ = dge.calculate_pca(
            normed_1g, ["S1", "S2", "S3"], info_1g, contrast_variable="treatment"
        )
        assert np.isfinite(pca_df["PC1"]).all()
        assert np.isnan(pca_df["PC2"]).all()
        dge.plot_pca(pca_df, explained, "CT1", cell_dir, "donor", "pca_1g.png")
        assert (cell_dir / "pca_1g.png").is_file()

        # 2) Zero-variance constant matrix -> must not divide by zero
        normed_const = pd.DataFrame(
            {"G1": [5.0, 5.0, 5.0], "G2": [5.0, 5.0, 5.0]},
            index=["S1", "S2", "S3"],
        )
        pca_c, exp_c, _, _ = dge.calculate_pca(
            normed_const, ["S1", "S2", "S3"], info_1g, contrast_variable="treatment"
        )
        assert np.isnan(exp_c).all()

        # 3) Normal PCA with NaN in donor metadata -> plot_pca must not raise TypeError
        normed_ok = pd.DataFrame(
            {"G1": [1.0, 10.0, 50.0], "G2": [50.0, 2.0, 30.0]},
            index=["S1", "S2", "S3"],
        )
        pca_ok, exp_ok, _, _ = dge.calculate_pca(
            normed_ok, ["S1", "S2", "S3"], info_1g, contrast_variable="treatment"
        )
        dge.plot_pca(pca_ok, exp_ok, "CT1", cell_dir, "donor", "pca_nan_donor.png")
        assert (cell_dir / "pca_nan_donor.png").is_file()

        # 4) All-NaN Cook's distances -> calculate_cooks_metrics & plot_cooks must not crash
        cooks_nan = pd.DataFrame(
            np.nan, index=["S1", "S2", "S3"], columns=["G1", "G2"]
        )
        sample_qc = dge.calculate_sample_qc(info_1g.copy(), normed_ok, cooks_nan)
        cm = dge.calculate_cooks_metrics(sample_qc)
        assert np.isnan(cm["max_cooks_q99"])
        assert np.isnan(cm["max_cooks_value"])
        dge.plot_cooks(cooks_nan, ["S1", "S2", "S3"], "CT1", cell_dir)
        assert (cell_dir / "cooks_by_sample.png").is_file()


# ---------------------------------------------------------------------------
# High 7: Integer sample IDs & normalized edgeR baseMean
# ---------------------------------------------------------------------------

def test_integer_sample_ids_and_edger_normalized_basemean():
    dge = load_module("DGE_v3_high7", DGE_V3_PATH)
    counts = pd.DataFrame(
        {"G1": [100, 200, 400, 800], "G2": [10, 20, 40, 80]},
        index=[101, 102, 103, 104],  # integer sample IDs
    )
    meta = pd.DataFrame(
        {"treatment": ["veh", "veh", "IL17A", "IL17A"], "n_cells": [50, 50, 50, 50]},
        index=[101, 102, 103, 104],
    )
    lib_sizes = np.array([1000.0, 2000.0, 4000.0, 8000.0])
    norm_factors = np.array([1.0, 1.0, 1.0, 1.0])
    fake_dge = _FakeRList(
        {"samples": _FakeRList({"lib.size": lib_sizes, "norm.factors": norm_factors})}
    )

    sample_names, normed, _, sample_info = dge.prepare_edger_inspection_data(
        fake_dge, counts, meta
    )
    assert sample_names == ["101", "102", "103", "104"]
    assert list(sample_info.index) == ["101", "102", "103", "104"]

    # Relative size-factor normalized baseMean: G1 scales proportionally to lib_size,
    # so every sample has identical normalized count = 100 * geom_mean(1,2,4,8) = 100 * sqrt(8)
    edger_tbl = pd.DataFrame(
        {"logFC": [0.0, 0.0], "PValue": [1.0, 1.0], "FDR": [1.0, 1.0]},
        index=["G1", "G2"],
    )
    formatted = dge.format_edger_results(
        edger_tbl, counts, effective_lib_size=lib_sizes * norm_factors
    ).set_index("gene")
    expected_g1_basemean = 100.0 * np.exp(np.mean(np.log([1.0, 2.0, 4.0, 8.0])))
    np.testing.assert_allclose(formatted.loc["G1", "baseMean"], expected_g1_basemean)
    # Raw mean would be 375.0, normalized baseMean is ~282.84
    assert abs(formatted.loc["G1", "baseMean"] - 375.0) > 50.0


# ---------------------------------------------------------------------------
# High 8: Formula functions parsing & interaction blocking
# ---------------------------------------------------------------------------

def test_formula_functions_and_interaction_blocking():
    dge = load_module("DGE_v3_high8", DGE_V3_PATH)
    f = "~ C(donor, Treatment(reference='D1')) + scale(age) + log1p(n_cells) + treatment"
    assert dge.get_formula_variables(f) == {"donor", "age", "n_cells", "treatment"}
    assert dge.get_explicit_categorical_formula_vars(f) == {"donor"}
    assert dge.translate_formula_for_r(f) == "~ donor + scale(age) + log1p(n_cells) + treatment"

    for bad in [
        "~ donor + treatment * sex",
        "~ donor + treatment:sex",
        "~ donor + eval(treatment)",
    ]:
        try:
            dge.validate_formula(bad)
            raise AssertionError(f"Expected ValueError for formula: {bad}")
        except ValueError:
            pass


# ---------------------------------------------------------------------------
# High 9: Standard AnnData layers["counts"], duplicate obs_full_names, empty/NaN counts
# ---------------------------------------------------------------------------

def test_raw_counts_loading_and_validation():
    dge = load_module("DGE_v3_high9", DGE_V3_PATH)

    # Standard AnnData with counts in layers["counts"] (NO adata.uns["counts_full"])
    X_log = np.array([[0.5, 1.2], [0.7, 0.3], [0.1, 0.9], [0.2, 0.8]], dtype=np.float32)
    X_raw = sparse.csr_matrix([[10, 20], [30, 40], [50, 60], [70, 80]], dtype=np.int32)
    obs = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "treatment": ["veh", "IL17A", "other", "IL17A"],
            "cell_type": ["Neuron", "Neuron", "Neuron", "Neuron"],
        },
        index=["c1", "c2", "c3", "c4"],
    )
    adata_std = sc.AnnData(X=X_log, obs=obs, var=pd.DataFrame(index=["G1", "G2"]))
    adata_std.layers["counts"] = X_raw

    adata_de = dge.load_raw_counts_adata(
        adata_std,
        samples=["S1", "S2", "S4"],
        contrast_variable="treatment",
        contrast_test="IL17A",
        contrast_reference="veh",
    )
    assert adata_de.n_obs == 3
    assert adata_de.layers["counts"] is adata_de.X  # shared reference, no extra copy
    np.testing.assert_array_equal(
        adata_de.layers["counts"].toarray(), [[10, 20], [30, 40], [70, 80]]
    )

    # Duplicate obs_full_names in restore_counts() must raise ValueError
    adata_dup = sc.AnnData(X=X_log[:2], obs=obs.iloc[:2].copy(), var=pd.DataFrame(index=["G1", "G2"]))
    adata_dup.uns["counts_full"] = X_raw[:2]
    adata_dup.uns["obs_full_names"] = ["c1", "c1"]
    adata_dup.uns["var_full"] = adata_dup.var.copy()
    try:
        restore_counts(adata_dup)
        raise AssertionError("Expected ValueError for duplicate obs_full_names")
    except ValueError as exc:
        assert "duplicate" in str(exc).lower()

    # Empty sparse matrix must NOT crash validate_raw_counts
    c_min, c_max = dge.validate_raw_counts(sparse.csr_matrix((3, 4), dtype=np.float32))
    assert (c_min, c_max) == (0.0, 0.0)

    # NaN in counts must raise explicit NaN/infinite error
    try:
        dge.validate_raw_counts(np.array([[1.0, np.nan]]))
        raise AssertionError("Expected ValueError for NaN counts")
    except ValueError as exc:
        assert "nan or infinite" in str(exc).lower()


# ---------------------------------------------------------------------------
# High 10 & 11: Collisions, annotation-scoped manifests, DGE_compare alignment,
#               and non-zero exit code on total DE failure
# ---------------------------------------------------------------------------

def test_safe_filename_collisions_and_dge_compare_alignment():
    dge = load_module("DGE_v3_high11", DGE_V3_PATH)
    compare = load_module("DGE_compare_high11", DGE_COMPARE_PATH)

    # Collision must be rejected
    try:
        dge.build_safe_celltype_map(["CD4+ T", "CD4/T"])
        raise AssertionError("Expected ValueError for safe_filename collision")
    except ValueError as exc:
        assert "collision" in str(exc).lower()

    # DGE_compare aligns summary via cell_type_safe to match DE/GSEA filenames
    with tempfile.TemporaryDirectory() as tmp:
        adir = Path(tmp) / "runA"
        adir.mkdir()
        summary_df = pd.DataFrame(
            {
                "analysis_name": ["runA"],
                "cell_type": ["Excitatory Neurons"],
                "cell_type_safe": ["Excitatory_Neurons"],
                "n_FDR_005": [12],
            }
        )
        summary_df.to_csv(adir / "major_DE_GSEA_summary.csv", index=False)
        long_df = compare.collect_summaries([adir], ["runA"], "major")
        wide_df = compare.make_summary_wide(long_df, ["runA"])
        assert list(wide_df["cell_type"]) == ["Excitatory_Neurons"]
        assert list(wide_df["cell_type_label"]) == ["Excitatory Neurons"]


def test_main_annotation_scoped_manifests_and_nonzero_exit_on_total_failure():
    dge = load_module("DGE_v3_high10_11", DGE_V3_PATH)
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        h5ad_path = tmp_path / "toy.h5ad"

        # 4 samples x 25 cells each = 100 cells, 2 annotations
        obs_rows = []
        for s_idx, (s_name, trt) in enumerate(
            [("S1", "veh"), ("S2", "veh"), ("S3", "IL17A"), ("S4", "IL17A")]
        ):
            for c_idx in range(25):
                obs_rows.append(
                    {
                        "sample": s_name,
                        "treatment": trt,
                        "major": "Excitatory Neurons",
                        "minor": "L2_3_ExN",
                    }
                )
        obs = pd.DataFrame(obs_rows, index=[f"cell_{i}" for i in range(len(obs_rows))])
        X = sparse.csr_matrix(np.full((len(obs), 3), 5, dtype=np.int32))
        adata = sc.AnnData(X=X, obs=obs, var=pd.DataFrame(index=["G1", "G2", "G3"]))
        adata.layers["counts"] = X
        adata.write_h5ad(h5ad_path)

        # Force run_pydeseq2 to raise RuntimeError -> total failure must exit(1)
        with mock.patch.object(dge, "run_pydeseq2", side_effect=RuntimeError("boom")):
            for ann in ("major", "minor"):
                try:
                    dge.main(
                        [
                            "--project_dir", str(tmp_path),
                            "--input_file", str(h5ad_path),
                            "--annotation", ann,
                            "--analysis_name", "shared_run",
                            "--formula", "~ treatment",
                            "--contrast", "treatment", "IL17A", "veh",
                            "--no-require_informative_donors",
                        ]
                    )
                    raise AssertionError("Expected SystemExit(1) when all DE runs fail")
                except SystemExit as exc:
                    assert exc.code == 1

        outdir = tmp_path / "scribble" / "DGE" / "shared_run"
        # Both annotation-scoped manifests & checkpoints must coexist without overwriting
        assert (outdir / "major_run_manifest.json").is_file()
        assert (outdir / "minor_run_manifest.json").is_file()
        assert (outdir / "major_checkpoints.log").is_file()
        assert (outdir / "minor_checkpoints.log").is_file()
        assert (outdir / "major_sample_design.csv").is_file()
        assert (outdir / "minor_sample_design.csv").is_file()
        # Summary CSV has both cell_type and cell_type_safe
        major_sum = pd.read_csv(outdir / "major_DE_GSEA_summary.csv")
        assert list(major_sum["cell_type"]) == ["Excitatory Neurons"]
        assert list(major_sum["cell_type_safe"]) == ["Excitatory_Neurons"]
        assert list(major_sum["analysis_status"]) == ["DE_FAILED"]


if __name__ == "__main__":
    tests = [
        test_clean_import_no_side_effects_and_lazy_rpy2,
        test_donor_blocked_pseudobulk_singletons_and_replicates,
        test_local_gmt_overlap_and_global_bh_fdr,
        test_residual_df_and_identical_contrast_guards,
        test_process_gsea_results_coerces_string_columns,
        test_pca_and_cooks_edge_cases,
        test_integer_sample_ids_and_edger_normalized_basemean,
        test_formula_functions_and_interaction_blocking,
        test_raw_counts_loading_and_validation,
        test_safe_filename_collisions_and_dge_compare_alignment,
        test_main_annotation_scoped_manifests_and_nonzero_exit_on_total_failure,
    ]
    for fn in tests:
        fn()
        print(f"PASS: {fn.__name__}")
    print(f"\nAll {len(tests)} High-fix tests passed.")
