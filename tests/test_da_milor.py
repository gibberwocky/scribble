#!/usr/bin/env python3
"""
Unit and end-to-end integration tests for `scripts/DA.py` (Bioconductor miloR
differential abundance pipeline + self-contained interactive HTML5 explorer).
"""

import ast
import json
import os
from pathlib import Path
import re
import stat
import sys
import tempfile
import warnings

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import DA as da_mod  # noqa: E402


def extract_da_json(html_text):
    """Extract and parse `<script id="da-data" type="application/json">`."""
    m = re.search(
        r'<script id="da-data" type="application/json">(.*?)</script>',
        html_text,
        flags=re.DOTALL,
    )
    assert m is not None, "Embedded DA JSON payload not found in HTML"
    return json.loads(m.group(1))


def test_formula_normalization_and_contrast_safety():
    """Verify additive formulas place contrast_variable last and unwrap C(...)."""
    assert (
        da_mod.normalize_formula_for_milor("~ treatment + donor", "treatment")
        == "~ donor + treatment"
    )
    assert (
        da_mod.normalize_formula_for_milor("~ 0 + C(treatment) + C(donor)", "treatment")
        == "~ donor + treatment"
    )
    assert (
        da_mod.normalize_formula_for_milor("treatment", "treatment")
        == "~ treatment"
    )
    vars_found = da_mod.get_formula_variables("~ C(donor) + as.factor(batch) + treatment")
    assert vars_found == {"donor", "batch", "treatment"}
    print("PASS: test_formula_normalization_and_contrast_safety")


def test_design_validation_integer_donors_and_zero_residual_df():
    """Verify integer donors become factors, rank deficiency fails, and 0 residual df fails."""
    # 1. Integer donor IDs (1, 2, 3) paired across veh & IL17A -> 6 samples, 4 params (2 residual df)
    design_ok = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4", "S5", "S6"],
            "donor": [1, 1, 2, 2, 3, 3],
            "age": [45.0, 45.0, 52.0, 52.0, 60.0, 60.0],
            "treatment": ["veh", "IL17A", "veh", "IL17A", "veh", "IL17A"],
        }
    )
    cat_cols, cont_cols = da_mod.resolve_covariate_types(
        design_ok,
        formula_variables={"donor", "treatment"},
        contrast_variable="treatment",
    )
    assert cat_cols == ["donor", "treatment"], f"Integer donor must be categorical, got {cat_cols}"
    assert cont_cols == []

    mat = da_mod.build_python_validation_design_matrix(
        sample_design=design_ok,
        ordered_covariates=["donor", "treatment"],
        contrast_variable="treatment",
        contrast_test="IL17A",
        contrast_reference="veh",
        categorical_cols=cat_cols,
        continuous_cols=cont_cols,
    )
    assert mat.shape == (6, 4)  # Intercept + 2 donor dummies + 1 treatment dummy
    # Verify IL17A indicator is 1 for IL17A and 0 for veh (even though 'IL17A' < 'veh' alphabetically!)
    assert mat.loc["S2", "treatment[T.IL17A]"] == 1.0
    assert mat.loc["S1", "treatment[T.IL17A]"] == 0.0

    # 2. Zero residual degrees of freedom (3 samples, 2 donors + treatment = 3 params, full rank!)
    design_zero_df = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3"],
            "donor": ["D1", "D1", "D2"],
            "treatment": ["veh", "IL17A", "veh"],
        }
    )
    try:
        da_mod.build_python_validation_design_matrix(
            sample_design=design_zero_df,
            ordered_covariates=["donor", "treatment"],
            contrast_variable="treatment",
            contrast_test="IL17A",
            contrast_reference="veh",
            categorical_cols=["donor", "treatment"],
            continuous_cols=[],
        )
        raise AssertionError("Expected ValueError for 0 residual degrees of freedom")
    except ValueError as exc:
        assert "0 residual degrees of freedom" in str(exc)

    # 3. Confounded / rank-deficient design (each donor only in 1 treatment)
    design_conf = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "donor": ["D1", "D2", "D3", "D4"],
            "treatment": ["veh", "veh", "IL17A", "IL17A"],
        }
    )
    try:
        da_mod.build_python_validation_design_matrix(
            sample_design=design_conf,
            ordered_covariates=["donor", "treatment"],
            contrast_variable="treatment",
            contrast_test="IL17A",
            contrast_reference="veh",
            categorical_cols=["donor", "treatment"],
            continuous_cols=[],
        )
        raise AssertionError("Expected ValueError for rank-deficient design")
    except ValueError as exc:
        assert "rank-deficient" in str(exc)

    print("PASS: test_design_validation_integer_donors_and_zero_residual_df")


def test_consistent_summaries_and_edge_case_diagnostics():
    """Verify cell_type_summary honours min_abs_logFC and diagnostics survive tied sizes & P==0."""
    milo_results = pd.DataFrame(
        {
            "Nhood": [1, 2, 3, 4, 5],
            "index_cell": ["c1", "c2", "c3", "c4", "c5"],
            "Nhood_size": [30, 30, 30, 30, 35],  # heavily tied sizes!
            "logFC": [1.2, 0.2, -0.9, -0.1, 1.5],
            "logCPM": [8.1, 7.5, 8.4, 6.9, 9.0],
            "F": [25.0, 6.0, 18.0, 0.4, 30.0],
            "PValue": [0.0, 0.002, 0.0005, 0.60, 0.0001],  # includes exact 0.0!
            "FDR": [0.001, 0.02, 0.005, 0.75, 0.001],
            "SpatialFDR": [0.001, 0.02, 0.004, 0.70, 0.001],
            "nhood_annotation": ["Microglia", "Microglia", "Microglia", "T cells", "Mixed"],
            "nhood_annotation_majority": ["Microglia", "Microglia", "Microglia", "T cells", "T cells"],
            "nhood_annotation_frac": [0.95, 0.88, 0.91, 0.82, 0.55],
            "x_coord": [0.0, 0.5, -0.4, 3.1, 2.2],
            "y_coord": [1.0, 1.2, 0.8, -1.5, -0.5],
        }
    )
    ct_sum, p_sum = da_mod.summarize_da_by_cell_type(
        milo_results, fdr_threshold=0.05, nominal_p_threshold=0.05, min_abs_logFC=0.5
    )
    mg = ct_sum[ct_sum["nhood_annotation"] == "Microglia"].iloc[0]
    # Nhood 2 has SpatialFDR=0.02 < 0.05, BUT |logFC|=0.2 < 0.5!
    assert mg["n_spatial_fdr_only"] == 3
    assert mg["n_significant"] == 2
    assert mg["n_significant_positive"] == 1
    assert mg["n_significant_negative"] == 1

    sample_design = pd.DataFrame(
        {
            "sample": [f"S{i}" for i in range(1, 7)],
            "treatment": ["veh", "veh", "veh", "IL17A", "IL17A", "IL17A"],
        }
    )
    diag = da_mod.build_milo_diagnostics_report(
        milo_results=milo_results,
        sample_design=sample_design,
        contrast_variable="treatment",
        contrast_test="IL17A",
        contrast_reference="veh",
        min_annotation_frac=0.7,
        fdr_threshold=0.05,
        min_abs_logFC=0.5,
    )
    assert diag["recommended_nhood_size"] == 30
    assert "MEDIAN P-VALUE BY NEIGHBOURHOOD SIZE QUANTILE" in diag["text"]
    print("PASS: test_consistent_summaries_and_edge_case_diagnostics")


def _write_mock_rscript(script_path, expected_emb_for_assertion_npy):
    """
    Create an executable mock `Rscript` that validates the R script generated
    by `DA.py` (canonical miloR calls, seed, explicit reference-first factor
    ordering, binary Fortran float64 embedding round-trip) and writes realistic
    miloR CSV outputs.
    """
    code = f'''#!{sys.executable}
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd

r_file = Path(sys.argv[-1])
r_src = r_file.read_text(encoding="utf-8")

# 1. Verify canonical Bioconductor miloR pipeline calls and contrast safety
for required_snippet in [
    "S4Vectors::SimpleList(PCA = emb_mat)",
    "miloR::Milo(",
    "miloR::buildGraph(",
    "miloR::makeNhoods",
    "miloR::countCells(",
    "miloR::calcNhoodDistance(",
    "miloR::testNhoods",
    'test_args$reduced.dim <- "PCA"',
    "miloR::annotateNhoods(",
    "set.seed(42L)",
    "levels = c(contrast_ref, contrast_test)",
]:
    assert required_snippet in r_src, f"Missing {{required_snippet}} in generated R script"

assert 'formula_str <- "~ donor + treatment"' in r_src
assert 'contrast_test <- "IL17A"' in r_src
assert 'contrast_ref <- "veh"' in r_src

# 2. Extract file paths from R script & verify exact column-major binary embedding
def grab(pattern):
    m = re.search(pattern, r_src)
    assert m, f"Pattern not found: {{pattern}}"
    return m.group(1)

n_cells = int(grab(r"n_cells <- (\\d+)L"))
d_eff = int(grab(r"d_eff <- (\\d+)L"))
emb_bin = Path(grab(r'readBin\\("([^"]+)"'))
obs_csv = Path(grab(r'obs_df <- utils::read\\.csv\\("([^"]+)"'))
out_res = Path(grab(r'utils::write\\.csv\\(out_df, file = "([^"]+)"'))
out_cnt = Path(grab(r'utils::write\\.csv\\(nh_counts_df, file = "([^"]+)"'))
out_edg = Path(grab(r'utils::write\\.csv\\(edges_df, file = "([^"]+)"'))
out_ver = Path(grab(r'utils::write\\.csv\\(ver_df, file = "([^"]+)"'))

raw = np.frombuffer(emb_bin.read_bytes(), dtype="<f8")
reconstructed = raw.reshape((n_cells, d_eff), order="F")
expected = np.load({str(expected_emb_for_assertion_npy)!r})
assert np.allclose(reconstructed, expected, atol=1e-15), "Fortran float64 binary mismatch!"

obs_df = pd.read_csv(obs_csv)
samples = sorted(obs_df["sample"].unique().tolist())

# 3. Emit realistic miloR outputs (8 neighbourhoods across 2 cell types + 1 Mixed)
out_df = pd.DataFrame({{
    "Nhood": [1, 2, 3, 4, 5, 6, 7, 8],
    "index_cell_idx": [1, 12, 25, 40, 55, 70, 85, 100],
    "index_cell": [obs_df["__cell_id__"].iloc[i - 1] for i in [1, 12, 25, 40, 55, 70, 85, 100]],
    "Nhood_size": [32, 36, 28, 34, 31, 29, 35, 30],
    "logFC": [1.45, 1.18, 0.35, -1.32, -1.05, 0.12, 0.88, -0.25],
    "logCPM": [8.5, 8.3, 7.9, 8.6, 8.1, 7.4, 8.0, 7.7],
    "F": [28.4, 21.0, 2.4, 24.1, 19.3, 0.3, 12.2, 0.9],
    "PValue": [1.5e-5, 8.0e-5, 0.14, 3.0e-5, 1.2e-4, 0.58, 0.0012, 0.35],
    "FDR": [1.2e-4, 3.2e-4, 0.22, 1.2e-4, 3.2e-4, 0.66, 0.0024, 0.46],
    "SpatialFDR": [2.0e-4, 5.0e-4, 0.25, 2.5e-4, 6.0e-4, 0.68, 0.0040, 0.49],
    "nhood_annotation": [
        "CD4+ T</script>", "CD4+ T</script>", "CD4+ T</script>",
        "Microglia", "Microglia", "Microglia", "Mixed", "Mixed"
    ],
    "nhood_annotation_majority": [
        "CD4+ T</script>", "CD4+ T</script>", "CD4+ T</script>",
        "Microglia", "Microglia", "Microglia", "CD4+ T</script>", "Microglia"
    ],
    "nhood_annotation_frac": [0.94, 0.89, 0.82, 0.91, 0.86, 0.78, 0.58, 0.62],
}})
out_df.to_csv(out_res, index=False)

cnt_data = {{"Nhood": list(range(1, 9))}}
for s_i, s in enumerate(samples):
    cnt_data[s] = [8 + s_i, 7 + s_i, 5, 6, 5, 4, 6, 5]
pd.DataFrame(cnt_data).to_csv(out_cnt, index=False)

pd.DataFrame({{
    "from_nhood": [1, 2, 4, 5, 3],
    "to_nhood": [2, 3, 5, 6, 7],
    "overlap": [14, 9, 12, 8, 6],
}}).to_csv(out_edg, index=False)

pd.DataFrame({{
    "component": ["R", "miloR", "edgeR", "SingleCellExperiment"],
    "version": ["4.4.1", "2.0.0", "4.2.0", "1.26.0"],
}}).to_csv(out_ver, index=False)
'''
    script_path.write_text(code, encoding="utf-8")
    script_path.chmod(script_path.stat().st_mode | stat.S_IEXEC)


def test_end_to_end_pipeline_and_html_report():
    """Run complete DA.py pipeline on synthetic h5ad + mock Rscript and verify outputs & --report_only."""
    with tempfile.TemporaryDirectory() as tmp_str:
        tmp = Path(tmp_str)
        rng = np.random.default_rng(123)
        n_cells = 120
        samples = np.repeat(["S1_v", "S2_v", "S3_v", "S4_t", "S5_t", "S6_t"], 20)
        donors = np.repeat([1, 2, 3, 1, 2, 3], 20)  # integer donors!
        treatments = np.repeat(["veh", "veh", "veh", "IL17A", "IL17A", "IL17A"], 20)
        annotations = np.where(np.arange(n_cells) % 2 == 0, "CD4+ T</script>", "Microglia")

        obs = pd.DataFrame(
            {
                "sample": samples,
                "donor": donors,
                "treatment": treatments,
                "cell_type": annotations,
            },
            index=[f"cell_{i}" for i in range(n_cells)],
        )
        # 8-dim embedding (< default --npcs 30, testing automatic d clamping!)
        emb = rng.normal(size=(n_cells, 8)).astype(np.float64)
        umap = rng.normal(size=(n_cells, 2)).astype(np.float64)
        adata = ad.AnnData(
            X=rng.poisson(2, size=(n_cells, 15)).astype(np.float32),
            obs=obs,
            obsm={"X_scVI": emb, "X_umap": umap},
        )
        h5ad_path = tmp / "input_atlas.h5ad"
        adata.write_h5ad(h5ad_path)

        expected_npy = tmp / "expected_emb.npy"
        np.save(expected_npy, emb)
        mock_rscript = tmp / "mock_Rscript"
        _write_mock_rscript(mock_rscript, expected_npy)

        outdir = tmp / "da_out"
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            html_path = da_mod.main(
                [
                    "--outdir", str(outdir),
                    "--input_file", str(h5ad_path),
                    "--annotation", "cell_type",
                    "--analysis_name", "IL17A_DA",
                    # Put treatment BEFORE donor to prove formula normalization places treatment last!
                    "--formula", "~ treatment + donor",
                    "--contrast", "treatment", "IL17A", "veh",
                    "--embedding", "X_scVI",
                    "--basis", "X_umap",
                    "--npcs", "30",
                    "--neighbors", "15",
                    "--nhood_prop", "0.15",
                    "--random_seed", "42",
                    "--solver", "pydeseq2",  # deprecated flag compatibility check
                    "--r_backend", "rscript",
                    "--rscript_bin", str(mock_rscript),
                ]
            )
        assert any("deprecated" in str(w.message).lower() for w in caught)
        assert any("clamping d=8" in str(w.message) for w in caught)

        # Verify directory outputs, static plots, and manifest
        assert html_path.is_file()
        assert (outdir / "cell_type_run_manifest.json").is_file()
        assert (outdir / "input_atlas_cell_type_counts.csv").is_file()
        assert (outdir / "neighbourhoods" / "cell_type" / "all_neighborhoods.csv").is_file()
        assert (outdir / "neighbourhoods" / "cell_type" / "significant_IL17A_up.csv").is_file()
        assert (outdir / "neighbourhoods" / "cell_type" / "significant_IL17A_down.csv").is_file()
        assert (outdir / "cell_types" / "cell_type" / "cell_type_summary.csv").is_file()
        assert (outdir / "inspection" / "cell_type" / "diagnostics.txt").is_file()

        expected_plots = [
            "DA_volcano.png",
            "DA_beeswarm.png",
            "nhood_graph_fdr.png",
            "nhood_graph_nominal.png",
            "nhood_graph_signed_logp.png",
            "nhood_graph_effect_size.png",
            "celltype_summary_significant.png",
            "celltype_summary_nominal.png",
            "annotation_logFC.png",
            "annotation_median_logFC.png",
            "pvalue_histogram.png",
            "pvalue_qq.png",
            "annotation_pvalue_enrichment.png",
            "nhood_size_histogram.png",
        ]
        for pname in expected_plots:
            assert (outdir / "plots" / "cell_type" / pname).is_file(), f"Missing plot: {pname}"

        # Verify HTML report safety & payload integrity
        html_text = html_path.read_text(encoding="utf-8")
        assert "CD4+ T</script>" not in html_text
        assert "CD4+ T\\u003c/script\\u003e" in html_text
        assert "cdn.jsdelivr" not in html_text and "unpkg.com" not in html_text

        payload = extract_da_json(html_text)
        assert payload["meta"]["contrast_test"] == "IL17A"
        assert payload["meta"]["contrast_reference"] == "veh"
        assert payload["meta"]["r_formula"] == "~ donor + treatment"
        assert len(payload["nhoods"]["rows"]) == 8
        assert len(payload["edges"]["rows"]) == 5
        assert payload["nhood_counts"] is not None
        assert payload["cell_counts"] is not None
        assert payload["manifest"]["r_versions"]["miloR"] == "2.0.0"

        # Verify --report_only rebuilds HTML cleanly without invoking R
        rebuilt_html = tmp / "rebuilt_DA.html"
        da_mod.main(
            [
                "--outdir", str(outdir),
                "--annotation", "cell_type",
                "--analysis_name", "IL17A_DA",
                "--report_only",
                "--html_output", str(rebuilt_html),
            ]
        )
        assert rebuilt_html.is_file()
        rebuilt_payload = extract_da_json(rebuilt_html.read_text(encoding="utf-8"))
        assert len(rebuilt_payload["nhoods"]["rows"]) == 8

    print("PASS: test_end_to_end_pipeline_and_html_report")


def test_docstrings_and_cli_help_coverage():
    """Ensure every function in DA.py has a docstring and every CLI argument has help=."""
    src = (SCRIPTS_DIR / "DA.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    assert ast.get_docstring(tree), "DA.py module docstring missing"

    missing_docs = [
        node.name
        for node in ast.walk(tree)
        if isinstance(node, ast.FunctionDef) and not ast.get_docstring(node)
    ]
    assert not missing_docs, f"Functions missing docstrings in DA.py: {missing_docs}"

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
    assert not missing_help, f"CLI args missing help= in DA.py: {missing_help}"
    assert "import pertpy" not in src and "import patsy" not in src, "PertPy/patsy imports should be removed"
    assert "os._exit" not in src, "Unsafe os._exit(0) should be removed"
    print("PASS: test_docstrings_and_cli_help_coverage")


if __name__ == "__main__":
    test_formula_normalization_and_contrast_safety()
    test_design_validation_integer_donors_and_zero_residual_df()
    test_consistent_summaries_and_edge_case_diagnostics()
    test_end_to_end_pipeline_and_html_report()
    test_docstrings_and_cli_help_coverage()
    print("\nAll DA.py (miloR + HTML report) tests passed.")
