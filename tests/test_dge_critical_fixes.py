"""Unit tests verifying all Critical fixes from AUDIT.md."""

import ast
import importlib.util
import re
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy import stats


REPO_ROOT = Path(__file__).resolve().parents[1]
DGE_V3_PATH = REPO_ROOT / "scripts" / "DGE_v3.py"
DGE_REPORT_PATH = REPO_ROOT / "scripts" / "DGE_report.py"


def load_dge_v3_helpers():
    """Import scripts/DGE_v3.py directly and return its module namespace."""
    spec = importlib.util.spec_from_file_location("DGE_v3_critical", DGE_V3_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.CONTRAST_VARIABLE = "treatment"
    module.CONTRAST_TEST = "IL17A"
    module.CONTRAST_REFERENCE = "veh"
    module.REQUIRED_MODEL_COLUMNS = {"donor", "treatment"}
    module.CATEGORICAL_COVARIATES = set()
    module.EXPLICIT_FORMULA_CATEGORICALS = set()
    module.CONTINUOUS_COVARIATES = set()
    module.args = SimpleNamespace(
        min_gene_count=10,
        min_gene_samples=None,
        min_total_count=15,
    )
    return module.__dict__


def load_dge_report_module():
    spec = importlib.util.spec_from_file_location("DGE_report", DGE_REPORT_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# ---------------------------------------------------------------------------
# Critical 1: Double log2 transformation in edgeR inspection pipeline
# ---------------------------------------------------------------------------

class _FakeRList:
    def __init__(self, mapping):
        self._mapping = mapping

    def rx2(self, key):
        return self._mapping[key]


def test_edger_inspection_no_double_log2():
    ns = load_dge_v3_helpers()
    counts = pd.DataFrame(
        {
            "G1": [100, 200, 400, 800],
            "G2": [50, 100, 150, 200],
            "G3": [0, 10, 20, 30],
        },
        index=["S1", "S2", "S3", "S4"],
    )
    meta = pd.DataFrame(
        {
            "treatment": ["veh", "veh", "IL17A", "IL17A"],
            "donor": ["D1", "D2", "D1", "D2"],
            "n_cells": [50, 50, 50, 50],
        },
        index=["S1", "S2", "S3", "S4"],
    )
    lib_sizes = np.array([1000.0, 2000.0, 4000.0, 8000.0])
    norm_factors = np.array([1.0, 1.0, 1.0, 1.0])
    dge = _FakeRList(
        {
            "samples": _FakeRList(
                {
                    "lib.size": lib_sizes,
                    "norm.factors": norm_factors,
                }
            )
        }
    )

    sample_names, normed, cooks, sample_info = ns["prepare_edger_inspection_data"](
        dge=dge,
        counts=counts,
        meta_pb=meta,
    )
    expected_cpm = counts.div(lib_sizes * norm_factors, axis=0) * 1e6
    np.testing.assert_allclose(normed.to_numpy(), expected_cpm.to_numpy())

    _, _, _, log_normed = ns["calculate_pca"](normed, sample_names, sample_info)
    expected_log_cpm = np.log2(expected_cpm + 1.0)
    np.testing.assert_allclose(log_normed.to_numpy(), expected_log_cpm.to_numpy())


# ---------------------------------------------------------------------------
# Critical 2: Numeric-coded blocking covariates coerced to categorical
# ---------------------------------------------------------------------------

def test_numeric_blocking_covariates_coerced_to_categorical():
    ns = load_dge_v3_helpers()
    counts = pd.DataFrame(
        {"G1": [10, 20, 30, 40]},
        index=["S1", "S2", "S3", "S4"],
    )
    meta = pd.DataFrame(
        {
            "donor": [101, 101, 102, 102],
            "batchInfo": [1, 2, 1, 2],
            "age": [40, 40, 65, 65],
            "pool_num": [7, 8, 7, 8],
            "treatment": ["veh", "IL17A", "veh", "IL17A"],
        },
        index=["S1", "S2", "S3", "S4"],
    )

    validated = ns["validate_model_inputs"](
        counts,
        meta,
        contrast_variable="treatment",
        contrast_test="IL17A",
        contrast_reference="veh",
        required_model_columns={"donor", "batchInfo", "age", "pool_num", "treatment"},
        explicit_categoricals={"pool_num"},
        continuous_covariates={"age"},
    )
    assert isinstance(validated["treatment"].dtype, pd.CategoricalDtype)
    assert list(validated["treatment"].cat.categories) == ["veh", "IL17A"]
    assert pd.api.types.is_string_dtype(validated["donor"]) or validated["donor"].dtype == object
    assert pd.api.types.is_string_dtype(validated["batchInfo"]) or validated["batchInfo"].dtype == object
    assert pd.api.types.is_string_dtype(validated["pool_num"]) or validated["pool_num"].dtype == object
    assert pd.api.types.is_float_dtype(validated["age"])


# ---------------------------------------------------------------------------
# Critical 3: Exact edgeR contrast vector & safe R formula translation
# ---------------------------------------------------------------------------

def test_edger_contrast_vector_exact_and_no_intercept():
    ns = load_dge_v3_helpers()
    # Substring collision guard: "treatmentIL17" must NOT match "treatmentIL17A"
    cols_collision = ["(Intercept)", "treatmentIL17A", "treatmentIL17", "donorD2"]
    vec = ns["build_edger_contrast_vector"](cols_collision, "treatment", "IL17", "veh")
    np.testing.assert_array_equal(vec, [0.0, 0.0, 1.0, 0.0])

    # No-intercept model with both reference and test indicators -> +1 TEST, -1 REF
    cols_no_intercept = ["treatmentveh", "treatmentIL17A", "donorD2"]
    vec_no_int = ns["build_edger_contrast_vector"](
        cols_no_intercept, "treatment", "IL17A", "veh"
    )
    np.testing.assert_array_equal(vec_no_int, [-1.0, 1.0, 0.0])

    # Missing exact column must raise ValueError even if a longer substring exists
    try:
        ns["build_edger_contrast_vector"](
            ["(Intercept)", "treatmentIL17A"], "treatment", "IL17", "veh"
        )
        raise AssertionError("Expected ValueError for missing exact contrast column")
    except ValueError:
        pass


def test_formula_validation_and_r_translation():
    ns = load_dge_v3_helpers()
    assert ns["translate_formula_for_r"]("~ C(donor) + treatment") == "~ donor + treatment"
    assert ns["translate_formula_for_r"]("~ factor(donor) + treatment") == "~ donor + treatment"
    assert ns["get_explicit_categorical_formula_vars"]("~ C(donor) + factor(pool) + treatment") == {
        "donor",
        "pool",
    }
    assert ns["get_formula_variables"]("~ C(donor) + treatment") == {"donor", "treatment"}

    # Interactions must be rejected
    for bad in [
        "~ donor + treatment * sex",
        "~ donor + treatment:sex",
        "~ donor + treatment; system('echo pwned')",
        "donor + treatment",
    ]:
        try:
            ns["translate_formula_for_r"](bad)
            raise AssertionError(f"Expected ValueError for formula: {bad}")
        except ValueError:
            pass


# ---------------------------------------------------------------------------
# Critical 4: edgeR signed z-equivalent stat monotonic with PValue & preserves NaN
# ---------------------------------------------------------------------------

def test_edger_stat_monotonic_with_pvalue_and_preserves_nan():
    ns = load_dge_v3_helpers()
    # Gene A has larger F than Gene B, but smaller prior df -> HIGHER PValue (less significant)
    # Gene C has PValue=0 underflow with exact R log-space z_abs
    # Gene D is unestimable (NaN) -> must remain NaN (not 0!)
    edger_table = pd.DataFrame(
        {
            "logFC": [2.0, 1.5, -3.0, np.nan, 0.0, 2.5],
            "logCPM": [5.0, 5.0, 6.0, 1.0, 2.0, 6.0],
            "F": [20.0, 12.0, 500.0, np.nan, 0.0, 400.0],
            "PValue": [0.02, 0.001, 0.0, np.nan, 1.0, 0.0],
            "FDR": [0.04, 0.005, 0.0, np.nan, 1.0, 0.0],
            "z_abs": [np.nan, np.nan, 42.5, np.nan, 0.0, np.nan],
        },
        index=pd.Index(["G_A", "G_B", "G_C", "G_D", "G_E", "G_F"], name="symbol"),
    )
    counts = pd.DataFrame(
        np.ones((4, 6), dtype=int) * 10,
        columns=["G_A", "G_B", "G_C", "G_D", "G_E", "G_F"],
    )

    formatted = ns["format_edger_results"](edger_table, counts).set_index("gene")

    # Named index must still produce 'gene' column cleanly
    assert list(formatted.index) == ["G_A", "G_B", "G_C", "G_D", "G_E", "G_F"]

    # G_B (p=0.001) must have strictly larger |stat| than G_A (p=0.02) despite smaller F
    assert abs(formatted.loc["G_B", "stat"]) > abs(formatted.loc["G_A", "stat"])
    np.testing.assert_allclose(
        formatted.loc["G_A", "stat"], stats.norm.isf(0.02 / 2.0)
    )
    np.testing.assert_allclose(
        formatted.loc["G_B", "stat"], stats.norm.isf(0.001 / 2.0)
    )
    # Exact R z_abs used for underflowed G_C with negative sign
    np.testing.assert_allclose(formatted.loc["G_C", "stat"], -42.5)
    # Finite fallback for underflowed G_F without z_abs
    assert np.isfinite(formatted.loc["G_F", "stat"]) and formatted.loc["G_F", "stat"] > 30.0
    # Zero logFC / PValue=1 -> 0.0
    assert formatted.loc["G_E", "stat"] == 0.0
    # Unestimable gene retains NaN (NOT 0) and is excluded from GSEA ranking
    assert np.isnan(formatted.loc["G_D", "stat"])

    ranking, _ = ns["make_gsea_ranking"](formatted.reset_index())
    assert "G_D" not in set(ranking["gene"])


# ---------------------------------------------------------------------------
# Critical 5: Group-size- and library-size-aware gene prefiltering
# ---------------------------------------------------------------------------

def test_filter_genes_group_and_library_aware():
    ns = load_dge_v3_helpers()
    # 2 vs 2 contrast: G_on_off is strongly expressed ONLY in the 2 IL17A samples
    # G_shallow_true has 200 CPM in shallow samples (raw count < 10)
    # G_deep_noise has 12 raw counts in a 10x deeper sample (low CPM) and 0 elsewhere
    pb = pd.DataFrame(
        {
            "G_bg": [100000, 100000, 100000, 1000000],
            "G_on_off": [0, 0, 500, 500],
            "G_deep_noise": [0, 0, 0, 12],
            "G_low_total": [5, 5, 0, 0],
        },
        index=["S1", "S2", "S3", "S4"],
    )
    meta_pb = pd.DataFrame(
        {"treatment": ["veh", "veh", "IL17A", "IL17A"]},
        index=["S1", "S2", "S3", "S4"],
    )

    # Automatic group-size-aware filtering (min_gene_samples=None -> 2)
    filtered = ns["filter_genes"](
        pb,
        meta_pb=meta_pb,
        min_gene_count=10,
        min_gene_samples=None,
        min_total_count=15,
    )
    assert "G_on_off" in filtered.columns
    assert "G_bg" in filtered.columns
    assert "G_deep_noise" not in filtered.columns
    assert "G_low_total" not in filtered.columns

    # Even if user specifies min_gene_samples=3, cap at min_group_size=2 to keep G_on_off
    filtered_capped = ns["filter_genes"](
        pb,
        meta_pb=meta_pb,
        min_gene_count=10,
        min_gene_samples=3,
        min_total_count=15,
    )
    assert "G_on_off" in filtered_capped.columns


# ---------------------------------------------------------------------------
# Critical 6: DGE_report.py reference FDR threshold & MEANINGFUL_DISCORDANCE
# ---------------------------------------------------------------------------

def test_dge_report_reference_fdr_and_discordance_precedence():
    report = load_dge_report_module()
    args = SimpleNamespace(
        fdr=0.05,
        nominal_p=0.05,
        min_abs_log2fc=0.5,
        min_abs_stat=2.0,
        min_delta_log2fc=0.5,
        min_abs_nes=1.5,
        min_delta_nes=0.5,
        min_supporting_analyses=1,
        concordance_fdr=0.20,
    )

    # Gene 1: ref FDR=0.15 (< concordance_fdr=0.20, > fdr=0.05) -> MUST NOT be REFERENCE_HIT_CONCORDANT
    # Gene 2: ref FDR=0.01 (< fdr=0.05), concordant -> REFERENCE_HIT_CONCORDANT
    # Gene 3: non-ref-significant (ref FDR=0.30, p=0.01, lfc=+1.0) vs sec (FDR=0.01, lfc=-1.0)
    #         -> MUST be MEANINGFUL_DISCORDANCE (not clobbered by POTENTIAL_SUBSET_SPECIFIC)
    gene_df = pd.DataFrame(
        {
            "gene": ["G_borderline", "G_true_ref", "G_discordant"],
            "ref_log2FoldChange": [1.2, 1.5, 1.0],
            "ref_lfcSE": [0.2, 0.2, 0.2],
            "ref_stat": [3.0, 5.0, 2.5],
            "ref_pval": [0.01, 1e-5, 0.01],
            "ref_FDR": [0.15, 0.01, 0.30],
            "ref_significant": [True, True, False],  # as written by DGE_compare at concordance_fdr=0.20
            "sec_log2FoldChange": [1.1, 1.4, -1.0],
            "sec_lfcSE": [0.2, 0.2, 0.2],
            "sec_stat": [3.0, 4.5, -3.5],
            "sec_pval": [0.01, 1e-4, 0.001],
            "sec_FDR": [0.04, 0.01, 0.01],
            "sec_significant": [True, True, True],
        }
    )
    out_genes = report.classify_gene_table(gene_df, ["ref", "sec"], "ref", args).set_index("gene")
    assert not bool(out_genes.loc["G_borderline", "reference_significant"])
    assert out_genes.loc["G_borderline", "report_category"] != "REFERENCE_HIT_CONCORDANT"
    assert bool(out_genes.loc["G_true_ref", "reference_significant"])
    assert out_genes.loc["G_true_ref", "report_category"] == "REFERENCE_HIT_CONCORDANT"
    assert out_genes.loc["G_discordant", "report_category"] == "MEANINGFUL_DISCORDANCE"

    # Same checks for pathways
    pathway_df = pd.DataFrame(
        {
            "Term": ["P_borderline", "P_true_ref", "P_discordant"],
            "ref_NES": [2.0, 2.2, 1.8],
            "ref_FDR q-val": [0.15, 0.01, 0.30],
            "ref_significant": [True, True, False],
            "sec_NES": [1.9, 2.1, -1.9],
            "sec_FDR q-val": [0.02, 0.01, 0.01],
            "sec_significant": [True, True, True],
        }
    )
    out_pw = report.classify_pathway_table(pathway_df, ["ref", "sec"], "ref", args).set_index("Term")
    assert not bool(out_pw.loc["P_borderline", "reference_significant"])
    assert out_pw.loc["P_borderline", "report_category"] != "REFERENCE_HIT_CONCORDANT"
    assert bool(out_pw.loc["P_true_ref", "reference_significant"])
    assert out_pw.loc["P_true_ref", "report_category"] == "REFERENCE_HIT_CONCORDANT"
    assert out_pw.loc["P_discordant", "report_category"] == "MEANINGFUL_DISCORDANCE"


if __name__ == "__main__":
    tests = [
        test_edger_inspection_no_double_log2,
        test_numeric_blocking_covariates_coerced_to_categorical,
        test_edger_contrast_vector_exact_and_no_intercept,
        test_formula_validation_and_r_translation,
        test_edger_stat_monotonic_with_pvalue_and_preserves_nan,
        test_filter_genes_group_and_library_aware,
        test_dge_report_reference_fdr_and_discordance_precedence,
    ]
    for fn in tests:
        fn()
        print(f"PASS: {fn.__name__}")
    print(f"\nAll {len(tests)} tests passed.")
