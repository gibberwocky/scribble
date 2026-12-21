#!/usr/bin/env python3
"""
Unit and integration tests for `scripts/DGE_comprehensive.py`.

Verifies:
1. Single-analysis (`--dge_dir`) end-to-end HTML generation with DE, global
   BH-FDR, shrunken LFC, GSEA, and full `inspection/` diagnostics + interactive
   `dispersion.csv` / `cooks_by_sample.csv` tables (both PyDESeq2 and edgeR).
2. Multi-analysis (`--comparison_dir`) end-to-end HTML generation with
   auto-discovered source `DGE_v3.py` diagnostics, relocated-directory graceful
   degradation, and `--dge_dirs` / `--dge_names` re-attachment.
3. Safety & edge cases: `</script>` JSON escaping, `NaN`/`Inf` sanitization,
   `--max_genes_per_celltype` / `--max_pathways_per_set` prioritization,
   deprecated `--no-embed_pngs` compatibility, zero embedded PNGs, and zero
   external CDN dependencies.
4. Code hygiene: 100% function docstring coverage and 100% CLI `help=` coverage.
"""

import ast
import json
from pathlib import Path
import re
import shutil
import sys
import tempfile
from unittest.mock import patch

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import DGE_compare as dge_compare  # noqa: E402
import DGE_comprehensive as dge_comp  # noqa: E402


def extract_embedded_json(html_text):
    """Extract and parse the inline `<script id="dge-data" type="application/json">` payload."""
    m = re.search(
        r'<script id="dge-data" type="application/json">(.*?)</script>',
        html_text,
        flags=re.DOTALL,
    )
    assert m is not None, "Embedded JSON script tag not found in HTML output"
    return json.loads(m.group(1))


def make_synthetic_dge_dir(
    base_dir,
    analysis_name="cohort_full",
    annotation="cell_type_coarse",
    shift=0.0,
    include_inspection=True,
    method="pydeseq2",
):
    """Create a realistic synthetic DGE_v3.py output directory for testing."""
    root = Path(base_dir) / analysis_name
    root.mkdir(parents=True, exist_ok=True)
    ann_safe = dge_comp.safe_filename(annotation)

    # 1. Run manifest + sample design + post-filtering cell counts matrix
    manifest = {
        "analysis_name": analysis_name,
        "input_file": f"/data/projects/study_{analysis_name}.h5ad",
        "annotation": annotation,
        "method": method,
        "formula": "~ donor + treatment",
        "contrast_variable": "treatment",
        "contrast_test": "Drug",
        "contrast_reference": "Vehicle",
        "min_cells_per_sample": 20,
        "min_samples_per_group": 2,
    }
    (root / f"{ann_safe}_run_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )

    samples = ["S1_Veh", "S2_Veh", "S3_Veh", "S4_Drug", "S5_Drug", "S6_Drug"]
    pd.DataFrame(
        {
            "sample": samples,
            "donor": ["D1", "D2", "D3", "D1", "D2", "D3"],
            "treatment": ["Vehicle", "Vehicle", "Vehicle", "Drug", "Drug", "Drug"],
        }
    ).to_csv(root / f"{ann_safe}_sample_design.csv", index=False)

    # Includes a 3rd sparse population ("Rare B cells") below min_cells_per_sample=20
    counts_df = pd.DataFrame(
        [
            [120, 140, 110, 130, 150, 125],
            [85, 92, 18, 110, 95, 88],
            [4, 2, 0, 5, 3, 1],
        ],
        index=pd.Index(["CD4+ T / Memory", "Microglia", "Rare B cells"], name=annotation),
        columns=samples,
    )
    counts_df.to_csv(root / f"study_{analysis_name}_{ann_safe}_counts.csv")

    # 2. Summary CSV with a special-character cell type name
    cell_specs = [
        ("CD4+ T / Memory", "CD4_T_Memory", "OK", False, ""),
        ("Microglia", "Microglia", "REVIEW", True, "contrast_depth_confounded; high_cooks"),
    ]
    summary_rows = []
    for raw_ct, safe_ct, qc, depth_conf, flags in cell_specs:
        summary_rows.append(
            {
                "analysis_name": analysis_name,
                "method": method,
                "formula": "~ donor + treatment",
                "contrast_variable": "treatment",
                "contrast_test": "Drug",
                "contrast_reference": "Vehicle",
                "cell_type": raw_ct,
                "cell_type_safe": safe_ct,
                "analysis_status": "OK",
                "n_samples": 6,
                "n_genes_tested": 6,
                "n_FDR_005": 3,
                "n_global_FDR_005": 2,
                "qc_status": qc,
                "qc_flags": flags,
                "library_size_ratio": 1.8 if qc == "OK" else 4.9,
                "contrast_depth_confounded": depth_conf,
                "PC1_variance_pct": 41.2,
                "PC2_variance_pct": 19.7,
            }
        )
    pd.DataFrame(summary_rows).to_csv(
        root / f"{annotation}_DE_GSEA_summary.csv", index=False
    )

    # 3. DE per-cell-type tables + global BH-FDR
    de_dir = root / "DE" / annotation
    de_dir.mkdir(parents=True, exist_ok=True)
    global_de_rows = []
    for _, safe_ct, _, _, _ in cell_specs:
        de_df = pd.DataFrame(
            {
                "gene": ["APOE", "TREM2", "SPP1", "RPL13", "MALAT1", "BAD</script>GENE"],
                "baseMean": [1250.5, 420.2, 880.0, 5000.0, 3200.0, 15.0],
                "log2FoldChange": [
                    1.85 + shift,
                    -1.40 + shift,
                    0.75 + shift,
                    0.95,
                    0.05,
                    np.inf,  # intentional Inf to test JSON sanitization
                ],
                "log2FoldChange_shrunk": [
                    1.62 + shift,
                    -1.22 + shift,
                    0.61 + shift,
                    0.80,
                    0.02,
                    np.nan,
                ],
                "lfcSE": [0.22, 0.25, 0.19, 0.15, 0.11, np.nan],
                "stat": [8.4 + shift, -5.6 + shift, 3.9 + shift, 6.3, 0.45, np.nan],
                "pval": [0.0, 1.2e-7, 1.1e-4, 2.5e-6, 0.65, np.nan],
                "FDR": [1e-12, 3.6e-7, 2.2e-4, 7.5e-6, 0.81, np.nan],
            }
        )
        de_df.to_csv(de_dir / f"{safe_ct}_all_genes.csv", index=False)
        for g, fdr_g in zip(de_df["gene"], [2e-12, 7e-7, 5e-4, 1.5e-5, 0.90, np.nan]):
            global_de_rows.append(
                {
                    "cell_type": safe_ct,
                    "cell_type_safe": safe_ct,
                    "gene": g,
                    "FDR_global": fdr_g,
                }
            )
    pd.DataFrame(global_de_rows).to_csv(
        de_dir / "all_celltypes_global_fdr.csv", index=False
    )

    # 4. GSEA per-(cell_type, gene_set) tables + global GSEA FDR
    gsea_global_rows = []
    for _, safe_ct, _, _, _ in cell_specs:
        for gs in ("MSigDB_Hallmark_2020", "Reactome_2022"):
            gdir = root / "GSEA" / annotation / safe_ct / gs
            gdir.mkdir(parents=True, exist_ok=True)
            gdf = pd.DataFrame(
                {
                    "Term": [
                        f"{gs}_INTERFERON_ALPHA_RESPONSE",
                        f"{gs}_OXIDATIVE_PHOSPHORYLATION",
                        f"{gs}_MYC_TARGETS",
                    ],
                    "ES": [0.68, -0.54, 0.22],
                    "NES": [2.25 + shift * 0.2, -1.92 + shift * 0.2, 0.85],
                    "NOM p-val": [0.0001, 0.002, 0.41],
                    "FDR q-val": [0.001, 0.018, 0.62],
                    "FWER p-val": [0.002, 0.04, 0.99],
                    "Tag %": ["48.0%", "35.5%", "12.0%"],
                    "Gene %": ["15.2%", "11.0%", "8.5%"],
                    "Lead_genes": [
                        "APOE;SPP1;RPL13",
                        "TREM2;MALAT1;RPL13",
                        "MALAT1",
                    ],
                }
            )
            gdf.to_csv(gdir / "all_pathways.csv", index=False)
            for term, qg in zip(gdf["Term"], [0.003, 0.045, 0.85]):
                gsea_global_rows.append(
                    {
                        "cell_type": safe_ct,
                        "cell_type_safe": safe_ct,
                        "gene_set": gs,
                        "Term": term,
                        "FDR_global": qg,
                    }
                )
    pd.DataFrame(gsea_global_rows).to_csv(
        root / "GSEA" / annotation / "all_pathways_global_fdr.csv", index=False
    )

    # 5. Optional inspection/ diagnostics directory
    if include_inspection:
        for raw_ct, safe_ct, _, _, _ in cell_specs:
            idir = root / "inspection" / annotation / safe_ct
            idir.mkdir(parents=True, exist_ok=True)
            samples = ["S1_Veh", "S2_Veh", "S3_Veh", "S4_Drug", "S5_Drug", "S6_Drug"]
            pca_df = pd.DataFrame(
                {
                    "PC1": [-2.1, -1.8, -1.5, 1.7, 2.0, 1.7],
                    "PC2": [0.5, -0.4, 0.1, 0.6, -0.3, -0.5],
                    "donor": ["D1", "D2", "D3", "D1", "D2", "D3"],
                    "treatment": ["Vehicle", "Vehicle", "Vehicle", "Drug", "Drug", "Drug"],
                    "n_cells": [120, 140, 110, 130, 150, 125],
                    "library_size": [52000, 61000, 48000, 59000, 64000, 55000],
                },
                index=samples,
            )
            pca_df.to_csv(idir / "pca.csv")

            corr_mat = np.full((6, 6), 0.91)
            np.fill_diagonal(corr_mat, 1.0)
            pd.DataFrame(corr_mat, index=samples, columns=samples).to_csv(
                idir / "sample_correlation.csv"
            )

            sqc_df = pd.DataFrame(
                {
                    "donor": ["D1", "D2", "D3", "D1", "D2", "D3"],
                    "treatment": ["Vehicle", "Vehicle", "Vehicle", "Drug", "Drug", "Drug"],
                    "n_cells": [120, 140, 110, 130, 150, 125],
                    "library_size": [52000, 61000, 48000, 59000, 64000, 55000],
                    "size_factor": [0.95, 1.08, 0.89, 1.04, 1.12, 0.96],
                    "n_detected_genes": [4200, 4350, 4100, 4300, 4420, 4250],
                    "cooks_q99": [0.42, 0.38, 0.51, 0.44, 0.39, 0.47],
                },
                index=samples,
            )
            sqc_df.to_csv(idir / "sample_qc.csv")

            (idir / "diagnostics.txt").write_text(
                f"Cell type: {raw_ct}\nSamples: 6\nQC status: OK\n",
                encoding="utf-8",
            )
            if method == "edger":
                pd.DataFrame(
                    {
                        "gene": ["APOE", "TREM2", "SPP1", "RPL13", "MALAT1"],
                        "ave_log_cpm": [5.2, 1.1, 4.0, 6.8, 2.5],
                        "tagwise_dispersion": [0.04, 0.25, 0.06, 2.5e-5, 0.09],
                        "trended_dispersion": [0.05, 0.20, 0.07, 0.03, 0.11],
                        "common_dispersion": [0.09] * 5,
                        "is_outlier": [False, True, False, False, False],
                        "ql_dispersion": [1.0, 1.8, 0.95, 0.85, 1.1],
                        "ql_df_prior": [10.0, 3.0, 10.0, 10.0, 10.0],
                        "ql_outlier": [False, True, False, False, False],
                    }
                ).to_csv(idir / "dispersion.csv", index=False)
            else:
                pd.DataFrame(
                    {
                        "gene": ["APOE", "TREM2", "SPP1", "RPL13", "MALAT1"],
                        "mean_count": [1250.5, 420.2, 880.0, 5000.0, 3200.0],
                        "genewise_dispersion": [0.08, 0.22, 0.14, 2.5e-5, 0.09],
                        "fitted_dispersion": [0.07, 0.18, 0.11, 0.04, 0.06],
                        "final_dispersion": [0.075, 0.21, 0.12, 2.8e-5, 0.065],
                        "is_outlier": [False, True, False, False, False],
                        "map_converged": [True, True, True, True, True],
                    }
                ).to_csv(idir / "dispersion.csv", index=False)
                pd.DataFrame(
                    {
                        "sample": samples,
                        "n_valid": [500] * 6,
                        "min": [1e-5] * 6,
                        "whisker_low": [2e-5] * 6,
                        "q05": [5e-5] * 6,
                        "q25": [0.01, 0.012, 0.009, 0.011, 0.013, 0.01],
                        "median": [0.04, 0.05, 0.035, 0.045, 0.048, 0.042],
                        "q75": [0.12, 0.14, 0.11, 0.13, 0.15, 0.12],
                        "q95": [0.35, 0.39, 0.31, 0.37, 0.42, 0.34],
                        "q99": [0.42, 0.38, 0.51, 0.44, 0.39, 0.47],
                        "whisker_high": [0.28, 0.31, 0.25, 0.29, 0.33, 0.27],
                        "max": [1.8, 0.9, 6.2, 1.4, 0.8, 1.1],
                        "max_gene": ["APOE", "TREM2", "SPP1", "APOE", "RPL13", "MALAT1"],
                        "n_gt_1": [1, 0, 2, 1, 0, 1],
                        "n_gt_5": [0, 0, 1, 0, 0, 0],
                        "n_fliers": [4, 2, 6, 3, 1, 2],
                        "top_genes": ["APOE (1.8), SPP1 (0.9)"] * 6,
                    }
                ).to_csv(idir / "cooks_by_sample.csv", index=False)

    return root


def make_synthetic_comparison_dir(base_dir, src_dirs, analysis_names, annotation="cell_type_coarse"):
    """Create a synthetic DGE_compare.py directory referencing `src_dirs`."""
    comp_dir = Path(base_dir) / "comparison_out"
    (comp_dir / "DE").mkdir(parents=True, exist_ok=True)
    (comp_dir / "GSEA").mkdir(parents=True, exist_ok=True)

    manifest = {
        "comparison_name": "Full vs Subset",
        "comparison_name_safe": "Full_vs_Subset",
        "annotation": annotation,
        "reference_analysis": analysis_names[0],
        "analysis_names": analysis_names,
        "analysis_dirs": [str(p) for p in src_dirs],
        "outdir": str(comp_dir),
    }
    (comp_dir / "comparison_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )

    # Collate summary, DE long, and GSEA long
    sum_frames, de_frames, gsea_frames = [], [], []
    for name, sdir in zip(analysis_names, src_dirs):
        sdf = pd.read_csv(sdir / f"{annotation}_DE_GSEA_summary.csv")
        sdf["analysis"] = name
        sum_frames.append(sdf)

        for p in sorted((sdir / "DE" / annotation).glob("*_all_genes.csv")):
            ct_safe = p.name[: -len("_all_genes.csv")]
            df = pd.read_csv(p)
            df.insert(0, "cell_type", ct_safe)
            df.insert(0, "analysis", name)
            de_frames.append(df[["analysis", "cell_type", "gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pval", "FDR"]])

        for p in sorted((sdir / "GSEA" / annotation).glob("*/*/all_pathways.csv")):
            ct_safe, gs, _ = p.relative_to(sdir / "GSEA" / annotation).parts
            gdf = pd.read_csv(p)
            gdf.insert(0, "gene_set", gs)
            gdf.insert(0, "cell_type", ct_safe)
            gdf.insert(0, "analysis", name)
            gsea_frames.append(gdf)

    pd.concat(sum_frames, ignore_index=True).to_csv(
        comp_dir / "analysis_summary_long.csv", index=False
    )
    pd.concat(de_frames, ignore_index=True).to_csv(
        comp_dir / "DE" / "all_DE_long.csv", index=False
    )
    pd.concat(gsea_frames, ignore_index=True).to_csv(
        comp_dir / "GSEA" / "all_GSEA_long.csv", index=False
    )

    # Pairwise concordance CSVs
    a, b = analysis_names[0], analysis_names[1]
    pd.DataFrame(
        [
            {"cell_type": "CD4_T_Memory", "analysis_a": a, "analysis_b": b, "n_common": 5, "pearson": 0.94, "spearman": 0.90, "fraction_sig_same_direction": 1.0, "fraction_effect_same_direction": 1.0},
            {"cell_type": "Microglia", "analysis_a": a, "analysis_b": b, "n_common": 5, "pearson": 0.88, "spearman": 0.85, "fraction_sig_same_direction": 0.75, "fraction_effect_same_direction": 0.80},
        ]
    ).to_csv(comp_dir / "DE" / "pairwise_log2FC_concordance.csv", index=False)
    pd.DataFrame(
        [
            {"cell_type": "CD4_T_Memory", "analysis_a": a, "analysis_b": b, "n_common": 5, "pearson": 0.96, "spearman": 0.95},
            {"cell_type": "Microglia", "analysis_a": a, "analysis_b": b, "n_common": 5, "pearson": 0.91, "spearman": 0.89},
        ]
    ).to_csv(comp_dir / "DE" / "pairwise_stat_concordance.csv", index=False)
    pd.DataFrame(
        [
            {"cell_type": "CD4_T_Memory", "gene_set": "MSigDB_Hallmark_2020", "analysis_a": a, "analysis_b": b, "n_common": 3, "pearson": 0.98, "spearman": 1.0, "fraction_pathways_same_direction": 1.0},
        ]
    ).to_csv(comp_dir / "GSEA" / "pairwise_NES_concordance.csv", index=False)

    return comp_dir


def test_single_analysis_end_to_end():
    """Verify full HTML generation from a single DGE_v3.py directory."""
    with tempfile.TemporaryDirectory() as tmp:
        dge_dir = make_synthetic_dge_dir(tmp, analysis_name="run_primary")
        out_html = Path(tmp) / "single_report.html"

        dge_comp.main(["--dge_dir", str(dge_dir), "--output", str(out_html)])
        assert out_html.is_file(), "Output HTML was not created"

        text = out_html.read_text(encoding="utf-8")
        # Ensure zero external CDN references
        assert "cdn.jsdelivr" not in text and "unpkg.com" not in text and "cdnjs." not in text
        # Ensure malicious </script> inside gene name was escaped cleanly
        assert "BAD</script>GENE" not in text
        assert "BAD\\u003c/script\\u003eGENE" in text

        payload = extract_embedded_json(text)
        meta = payload["meta"]
        assert meta["mode"] == "single"
        assert meta["annotation"] == "cell_type_coarse"
        assert meta["has_global_de_fdr"] is True
        assert meta["has_global_gsea_fdr"] is True
        assert meta["has_shrunk_lfc"] is True
        assert meta["has_cell_counts"] is True
        assert meta["has_inspection"] is True
        assert meta["has_comparison"] is False
        assert meta["cell_type_labels"]["CD4_T_Memory"] == "CD4+ T / Memory"

        # Verify auto-discovered post-filtering cell counts matrix (including rare skipped CT)
        cc = payload["cell_counts"]["run_primary"]
        assert cc["source_file"] == "study_run_primary_cell_type_coarse_counts.csv"
        assert cc["cell_types"] == ["CD4+ T / Memory", "Microglia", "Rare B cells"]
        assert len(cc["samples"]) == 6
        assert cc["min_cells_default"] == 20
        assert cc["contrast_variable"] == "treatment"
        assert len(cc["sample_design"]["rows"]) == 6

        # Verify Inf was converted to None (JSON null) cleanly
        de_tbl = payload["de"]["run_primary"]["CD4_T_Memory"]
        lfc_idx = de_tbl["columns"].index("log2FoldChange")
        gene_idx = de_tbl["columns"].index("gene")
        bad_row = [r for r in de_tbl["rows"] if r[gene_idx] == "BAD</script>GENE"][0]
        assert bad_row[lfc_idx] is None

        # Verify zero static PNGs are embedded in the HTML report
        assert "data:image/png;base64," not in text

        # Verify interactive dispersion & Cook's CSV tables embedded with high precision
        insp = payload["inspection"]["run_primary"]["CD4_T_Memory"]
        assert "images" not in insp
        assert insp["dispersion"]["method"] == "pydeseq2"
        d_cols = insp["dispersion"]["columns"]
        g_idx = d_cols.index("gene")
        gw_idx = d_cols.index("genewise_dispersion")
        rpl_row = [r for r in insp["dispersion"]["rows"] if r[g_idx] == "RPL13"][0]
        assert rpl_row[gw_idx] == 2.5e-5
        assert len(insp["cooks"]["rows"]) == 6
        c_cols = insp["cooks"]["columns"]
        assert insp["cooks"]["rows"][0][c_cols.index("min")] == 1e-5
        assert insp["pca"]["pc1_var"] == 41.2

        # Also verify edgeR single-analysis interactive BCV data without Cook's or PNGs
        edger_dir = make_synthetic_dge_dir(tmp, analysis_name="run_edger", method="edger")
        edger_html = Path(tmp) / "edger_report.html"
        dge_comp.main(["--dge_dir", str(edger_dir), "--output", str(edger_html)])
        edger_text = edger_html.read_text(encoding="utf-8")
        assert "data:image/png;base64," not in edger_text
        edger_payload = extract_embedded_json(edger_text)
        edger_insp = edger_payload["inspection"]["run_edger"]["CD4_T_Memory"]
        assert "images" not in edger_insp
        assert "cooks" not in edger_insp
        assert edger_insp["dispersion"]["method"] == "edger"
        assert edger_insp["dispersion"]["common_bcv"] == 0.3
    print("PASS: test_single_analysis_end_to_end")


def test_comparison_mode_and_source_enrichment():
    """Verify comparison mode auto-discovers diagnostics and handles relocated dirs."""
    with tempfile.TemporaryDirectory() as tmp:
        d1 = make_synthetic_dge_dir(tmp, analysis_name="full_cohort", shift=0.0)
        d2 = make_synthetic_dge_dir(tmp, analysis_name="subset_a", shift=-0.6)
        comp_dir = make_synthetic_comparison_dir(tmp, [d1, d2], ["full_cohort", "subset_a"])
        out_html = Path(tmp) / "comp_report.html"

        dge_comp.main(["--comparison_dir", str(comp_dir), "--output", str(out_html)])
        comp_html_text = out_html.read_text(encoding="utf-8")
        assert "DIRECTIONAL_DISCORDANCE" in comp_html_text
        assert "MAGNITUDE_SHIFT" in comp_html_text
        assert "MEANINGFUL_DISCORDANCE" not in comp_html_text
        payload = extract_embedded_json(comp_html_text)

        meta = payload["meta"]
        assert meta["mode"] == "comparison"
        assert meta["has_comparison"] is True
        assert meta["analyses"] == ["full_cohort", "subset_a"]
        assert meta["reference_analysis"] == "full_cohort"
        # Auto-discovered from comparison_manifest.json analysis_dirs
        assert meta["has_inspection"] is True
        assert meta["has_global_de_fdr"] is True
        assert meta["has_shrunk_lfc"] is True
        assert len(payload["comparison"]["pairwise_lfc"]["rows"]) == 2
        assert "full_cohort" in payload["inspection"]
        assert "subset_a" in payload["inspection"]

        # Now simulate relocated comparison_dir whose manifest paths do not exist
        manifest_path = comp_dir / "comparison_manifest.json"
        m = json.loads(manifest_path.read_text(encoding="utf-8"))
        m["analysis_dirs"] = ["/nonexistent/path/a", "/nonexistent/path/b"]
        manifest_path.write_text(json.dumps(m), encoding="utf-8")

        out_relocated = Path(tmp) / "comp_relocated.html"
        dge_comp.main(["--comparison_dir", str(comp_dir), "--output", str(out_relocated)])
        p_rel = extract_embedded_json(out_relocated.read_text(encoding="utf-8"))
        assert p_rel["meta"]["has_comparison"] is True
        assert p_rel["meta"]["has_inspection"] is False  # gracefully skipped

        # Now re-attach source dirs explicitly via --dge_dirs and --dge_names
        out_reattached = Path(tmp) / "comp_reattached.html"
        dge_comp.main(
            [
                "--comparison_dir", str(comp_dir),
                "--dge_dirs", str(d1), str(d2),
                "--dge_names", "full_cohort", "subset_a",
                "--output", str(out_reattached),
            ]
        )
        p_att = extract_embedded_json(out_reattached.read_text(encoding="utf-8"))
        assert p_att["meta"]["has_inspection"] is True
        assert p_att["meta"]["has_global_de_fdr"] is True
    print("PASS: test_comparison_mode_and_source_enrichment")


def test_capping_and_no_embed_pngs():
    """Verify --max_genes_per_celltype, --max_pathways_per_set, and --no-embed_pngs."""
    with tempfile.TemporaryDirectory() as tmp:
        dge_dir = make_synthetic_dge_dir(tmp, analysis_name="capped_run")
        out_html = Path(tmp) / "capped.html"

        dge_comp.main(
            [
                "--dge_dir", str(dge_dir),
                "--max_genes_per_celltype", "3",
                "--max_pathways_per_set", "2",
                "--no-embed_pngs",
                "--output", str(out_html),
            ]
        )
        payload = extract_embedded_json(out_html.read_text(encoding="utf-8"))
        de_rows = payload["de"]["capped_run"]["CD4_T_Memory"]["rows"]
        assert len(de_rows) == 3
        # Top 3 by smallest pval should be APOE (0.0), TREM2 (1.2e-7), RPL13 (2.5e-6)
        gene_idx = payload["de"]["capped_run"]["CD4_T_Memory"]["columns"].index("gene")
        retained_genes = {r[gene_idx] for r in de_rows}
        assert retained_genes == {"APOE", "TREM2", "RPL13"}

        gsea_rows = payload["gsea"]["capped_run"]["CD4_T_Memory"]["MSigDB_Hallmark_2020"]["rows"]
        assert len(gsea_rows) == 2
        assert len(payload["meta"]["truncation_notes"]) > 0
        # Dispersion rows are also capped (retaining outlier gene) and no static PNG images exist
        disp_tbl = payload["inspection"]["capped_run"]["CD4_T_Memory"]["dispersion"]
        assert len(disp_tbl["rows"]) == 3
        dg_idx = disp_tbl["columns"].index("gene")
        assert "TREM2" in {r[dg_idx] for r in disp_tbl["rows"]}
        assert "images" not in payload["inspection"]["capped_run"]["CD4_T_Memory"]
        assert "data:image/png;base64," not in out_html.read_text(encoding="utf-8")
    print("PASS: test_capping_and_no_embed_pngs")


def test_dge_compare_copies_cell_counts_and_renders_offline():
    """Verify DGE_compare.py copies counts CSVs so DGE_comprehensive.py works after source deletion."""
    with tempfile.TemporaryDirectory() as tmp:
        d1 = make_synthetic_dge_dir(tmp, analysis_name="full_cohort", shift=0.0)
        d2 = make_synthetic_dge_dir(tmp, analysis_name="subset_a", shift=-0.4)
        comp_out = Path(tmp) / "real_compare_out"

        argv = [
            "DGE_compare.py",
            "--analysis_dirs", str(d1), str(d2),
            "--analysis_names", "full_cohort", "subset_a",
            "--annotation", "cell_type_coarse",
            "--reference_analysis", "full_cohort",
            "--comparison_name", "Cohort Compare",
            "--outdir", str(comp_out),
        ]
        with patch.object(sys, "argv", argv):
            dge_compare.main()

        # Verify DGE_compare.py copied counts and sample_design files into <outdir>/cell_counts/
        assert (comp_out / "cell_counts" / "full_cohort_counts.csv").is_file()
        assert (comp_out / "cell_counts" / "subset_a_counts.csv").is_file()
        assert (comp_out / "cell_counts" / "full_cohort_sample_design.csv").is_file()
        comp_manifest = json.loads((comp_out / "comparison_manifest.json").read_text(encoding="utf-8"))
        assert comp_manifest["cell_counts_files"]["full_cohort"] == "cell_counts/full_cohort_counts.csv"

        # Delete source DGE_v3.py directories completely to simulate offline/relocated comparison folder
        shutil.rmtree(d1)
        shutil.rmtree(d2)

        out_html = Path(tmp) / "offline_compare_report.html"
        dge_comp.main(["--comparison_dir", str(comp_out), "--output", str(out_html)])
        html_text = out_html.read_text(encoding="utf-8")
        assert 'data-tab="counts"' in html_text

        payload = extract_embedded_json(html_text)
        assert payload["meta"]["has_cell_counts"] is True
        assert set(payload["cell_counts"].keys()) == {"full_cohort", "subset_a"}
        assert payload["cell_counts"]["subset_a"]["cell_types"] == [
            "CD4+ T / Memory",
            "Microglia",
            "Rare B cells",
        ]
        assert payload["cell_counts"]["subset_a"]["min_cells_default"] == 20
        assert len(payload["cell_counts"]["subset_a"]["sample_design"]["rows"]) == 6
    print("PASS: test_dge_compare_copies_cell_counts_and_renders_offline")


def test_docstrings_and_cli_help_coverage():
    """Ensure every function has a docstring and every CLI arg has a clear help string."""
    for script_name in ("DGE_comprehensive.py", "DGE_compare.py"):
        src = (SCRIPTS_DIR / script_name).read_text(encoding="utf-8")
        tree = ast.parse(src)
        assert ast.get_docstring(tree), f"{script_name}: Module docstring missing"

        missing_docs = [
            node.name
            for node in ast.walk(tree)
            if isinstance(node, ast.FunctionDef) and not ast.get_docstring(node)
        ]
        assert not missing_docs, f"{script_name}: Functions missing docstrings: {missing_docs}"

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
        assert not missing_help, f"{script_name}: CLI arguments missing help=: {missing_help}"
    print("PASS: test_docstrings_and_cli_help_coverage")


def test_donor_replicate_collapse_summary():
    """Verify per-stratum before/after counts and commentary for --collapse_donor_replicates."""
    design_rep = pd.DataFrame(
        [
            {"sample": "S1_ctrl_a", "donor": "D1", "treatment": "Control"},
            {"sample": "S1_ctrl_b", "donor": "D1", "treatment": "Control"},
            {"sample": "S1_trt_a", "donor": "D1", "treatment": "Drug"},
            {"sample": "S2_ctrl", "donor": "D2", "treatment": "Control"},
            {"sample": "S2_trt", "donor": "D2", "treatment": "Drug"},
            {"sample": "S3_ctrl", "donor": "D3", "treatment": "Control"},
            {"sample": "S3_trt_a", "donor": "D3", "treatment": "Drug"},
            {"sample": "S3_trt_b", "donor": "D3", "treatment": "Drug"},
            {"sample": "S3_trt_c", "donor": "D3", "treatment": "Drug"},
        ]
    )
    base_manifest = {
        "formula": "~ donor + treatment",
        "contrast_variable": "treatment",
        "contrast_test": "Drug",
        "contrast_reference": "Control",
        "min_samples_per_group": 2,
        "min_informative_donors": 3,
        "drop_singleton_unpaired_donors": True,
    }

    # Case 1: Replicates present, option NOT applied -> likely problematic (REVIEW)
    s_uncollapsed = dge_comp.summarize_donor_replicate_collapse(
        design_rep,
        manifest={**base_manifest, "collapse_donor_replicates": False},
    )
    assert s_uncollapsed["collapse_applied"] is False
    assert s_uncollapsed["n_strata"] == 6
    assert s_uncollapsed["n_replicated_strata"] == 2
    assert s_uncollapsed["n_samples_before"] == 9
    assert s_uncollapsed["n_samples_after"] == 6
    assert s_uncollapsed["n_samples_effective"] == 9
    assert s_uncollapsed["max_replicates_per_stratum"] == 3
    assert s_uncollapsed["assessment"]["status"] == "REVIEW"
    assert "NOT applied" in s_uncollapsed["assessment"]["headline"]
    assert any("pseudoreplication" in c.lower() for c in s_uncollapsed["assessment"]["comments"])

    # Case 2: Replicates present, option APPLIED -> pseudoreplication eliminated (CHECK due to uneven/small strata)
    s_collapsed = dge_comp.summarize_donor_replicate_collapse(
        design_rep,
        manifest={**base_manifest, "collapse_donor_replicates": True},
    )
    assert s_collapsed["collapse_applied"] is True
    assert s_collapsed["n_samples_before"] == 9
    assert s_collapsed["n_samples_after"] == 6
    assert s_collapsed["n_samples_effective"] == 6
    assert s_collapsed["assessment"]["status"] == "CHECK"
    assert "eliminated" in s_collapsed["assessment"]["headline"].lower()
    assert all(r["n_effective"] == 1 for r in s_collapsed["strata"])

    # Case 3: No replicated strata -> no-op (OK)
    design_norep = pd.DataFrame(
        [
            {"sample": "S1_ctrl", "donor": "D1", "treatment": "Control"},
            {"sample": "S1_trt", "donor": "D1", "treatment": "Drug"},
            {"sample": "S2_ctrl", "donor": "D2", "treatment": "Control"},
            {"sample": "S2_trt", "donor": "D2", "treatment": "Drug"},
            {"sample": "S3_ctrl", "donor": "D3", "treatment": "Control"},
            {"sample": "S3_trt", "donor": "D3", "treatment": "Drug"},
        ]
    )
    s_norep = dge_comp.summarize_donor_replicate_collapse(
        design_norep,
        manifest={**base_manifest, "collapse_donor_replicates": False},
    )
    assert s_norep["n_replicated_strata"] == 0
    assert s_norep["n_samples_before"] == 6
    assert s_norep["n_samples_after"] == 6
    assert s_norep["assessment"]["status"] == "OK"

    # Case 4: Missing donor column -> graceful fallback
    s_nodonor = dge_comp.summarize_donor_replicate_collapse(
        design_norep.drop(columns=["donor"]),
        manifest={
            **base_manifest,
            "formula": "~ treatment",
            "collapse_donor_replicates": False,
        },
    )
    assert s_nodonor["has_donor_column"] is False
    assert s_nodonor["assessment"]["status"] == "OK"

    # Case 5: End-to-end HTML embeds donor_collapse and renders section
    with tempfile.TemporaryDirectory() as tmp:
        dge_dir = make_synthetic_dge_dir(tmp, analysis_name="dc_test")
        out_html = Path(tmp) / "dc_report.html"
        dge_comp.main(["--dge_dir", str(dge_dir), "--output", str(out_html)])
        html_text = out_html.read_text(encoding="utf-8")
        assert 'id="ov-donor-collapse-card"' in html_text
        assert "renderDonorCollapseSummary" in html_text
        payload = extract_embedded_json(html_text)
        assert "dc_test" in payload["donor_collapse"]
        assert "strata" in payload["donor_collapse"]["dc_test"]
    print("PASS: test_donor_replicate_collapse_summary")


if __name__ == "__main__":
    test_single_analysis_end_to_end()
    test_comparison_mode_and_source_enrichment()
    test_dge_compare_copies_cell_counts_and_renders_offline()
    test_capping_and_no_embed_pngs()
    test_donor_replicate_collapse_summary()
    test_docstrings_and_cli_help_coverage()
    print("\nAll DGE_comprehensive tests passed.")
