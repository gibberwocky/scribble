#!/usr/bin/env python

__author__ = "David Wragg"
__license__ = "GNU GPL v3.0"

import argparse
import sys
from scribble.trajectory import add_trajectory_arguments
from scribble.utils import apply_manifest

#from pandas.core.arrays.base import InterpolateOptions

def main():
    parser = argparse.ArgumentParser(prog="scribble",
        description=f"""
\033[34m
╭─╮╭─╴╭─╮╷╭╮ ╭╮ ╷  ╭─╴
╰─╮│  ├┬╯│├┴╮├┴╮│  ├╴
╰─╯╰─╴╵╰╴╵╰─╯╰─╯╰─╴╰─╴
\033[32m
A single-cell RNA-seq workflow CLI built on Scanpy.

Expected project structure:
- cellranger outputs:
    <project>/cellranger/<sample>/outs/filtered_feature_bc_matrix
- velocyto outputs:
    <project>/velocyto/<sample>/*.loom
- metadata Excel file:
    must include sheet 'meta' with column 'sample'

\033[0m
GitHub: https://github.com/gibberwocky/scribble
""",
    formatter_class=argparse.RawTextHelpFormatter,
)
    subparsers = parser.add_subparsers(
        dest="command",
        required=True,
        title="Commands",
        description="Available processing steps"
    )

    # ---------- IMPORT COMMAND ----------
    import_parser = subparsers.add_parser("import")
    import_parser.add_argument("--project_dir", required=True,
        help='Root project directory')
    import_parser.add_argument("--cellranger_dir", default=None,
        help='Directory containing cellranger/ sample subdirectories, required if cellbender_dir not provided')
    import_parser.add_argument("--cellbender_dir", default=None,
        help='Directory containing cellbender/ sample subdirectories, required if cellranger_dir not provided')
    import_parser.add_argument("--velocyto_dir", required=True,
        help='Directory containing velocyto/ sample subdirectories')
    import_parser.add_argument("--samples", nargs="+",
        help="Samples to process")
    import_parser.add_argument("--samples-file",
        help="One sample per line")
    import_parser.add_argument("--metadata_file", required=True,
        help="Excel metadata file with sheet 'meta' containing a 'sample' column matching input folder names")
    import_parser.add_argument("--inflection_lower", type=int, default=100,
        help="Lower bound for total cell UMIs when calculation inflection point")
    import_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -------------- MT QC ---------------
    mt_parser = subparsers.add_parser("mt")
    mt_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    mt_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    mt_parser.add_argument("--nmads", type=int, default=3,
        help="Number of median absolute deviations used to threshold mitochondrial content")
    mt_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # ------------ Doublet QC ------------
    dbl_parser = subparsers.add_parser("dbl")
    dbl_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    dbl_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    dbl_parser.add_argument("--scrublet_expected", type=float, default=0.07,
        help="Expected doublet rate (used for Scrublet only)")
    dbl_parser.add_argument("--scrublet", action="store_true", help="Apply Scrublet")
    dbl_parser.add_argument("--scdblfinder", action="store_true", help="Apply scDblFinder")
    dbl_parser.add_argument("--normalize", action="store_true",
        help="Apply normalization before doublet detection")
    dbl_parser.add_argument("--min_cells", type=int, default=200,
        help="Warn if sample has fewer cells than this prior to doublet detection")
    dbl_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -------------- PCA QC --------------
    pca_parser = subparsers.add_parser("pca")
    pca_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    pca_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    pca_parser.add_argument("--mingenes", type=int, default=200,
        help="Minimum number of detected genes required for a cell")
    pca_parser.add_argument("--maxgenes", type=int, default=6000,
        help="Maximum number of detected genes allowed for a cell")
    pca_parser.add_argument("--hvgs", type=int, default=3000,
        help="Number of highly variable genes used for PCA")
    pca_parser.add_argument("--vmax", type=float, default=0.99,
        help="Upper limit for PCA variance ratio plot scaling")
    pca_parser.add_argument("--doublets", default="doublet_outlier",
        help=(
            "Column used to identify cells for removal. "
            "Examples: doublet_outlier, "
            "scrublet_doublet, scdblfinder_doublet"
        )
    )
    pca_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -------------- Filter --------------
    filter_parser = subparsers.add_parser("filter")
    filter_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    filter_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    filter_parser.add_argument("--mingenes", type=int, default=200,
        help="Minimum number of genes with non-zero counts in a given cell")
    filter_parser.add_argument("--maxgenes", type=int, default=6000,
        help="Maximum number of genes with non-zero counts in a given cell")
    filter_parser.add_argument("--doublets", default="doublet_outlier",
        help=(
            "Column used to identify cells for removal. "
            "Examples: doublet_outlier, scrublet_doublet, scdblfinder_doublet"
        )
    )
    filter_parser.add_argument("--filter_xlsx",
        help="Optional Excel file with per-sample filtering thresholds (sheet 'filters', must include 'sample' column)")
    filter_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # ---------- Preintegration ----------
    preintegration_parser = subparsers.add_parser("preintegration")
    preintegration_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    preintegration_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    preintegration_parser.add_argument("--hvgs", type=int, default=3000,
        help="Number of highly variable genes")
    preintegration_parser.add_argument("--npcs", type=int, default=30,
        help="Number of principal components to compute")
    preintegration_parser.add_argument("--neighbors", type=int, default=15,
        help="Number of nearest neighbours used to build the kNN graph")
    preintegration_parser.add_argument("--batch", type=str, default="sample",
        help="Column in adata.obs used to define batches for HVG selection")
    preintegration_parser.add_argument("--vars", nargs="+", default=["sample"],
        help="Observation columns to colour PCA/UMAP plots")
    preintegration_parser.add_argument("--no-scale", action="store_true",
        help="Disable data scaling prior to PCA (enabled by default)")
    preintegration_parser.add_argument("--regress", nargs="+", default=None,
        help="Variables to regress out (e.g. total_counts pct_counts_mt)")
    preintegration_parser.add_argument("--min_cells_per_gene", "--min_cells", dest="min_cells_per_gene", type=int, default=3,
        help="Minimum number of cells a gene must be expressed in")
    preintegration_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -------------- Harmony -------------
    harmony_parser = subparsers.add_parser("harmony")
    harmony_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    harmony_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    harmony_parser.add_argument("--npcs", type=int, default=30,
        help="Number of principal components used for Harmony integration")
    harmony_parser.add_argument("--neighbors", type=int, default=15,
        help="Number of nearest neighbours used to build the integrated graph")
    harmony_parser.add_argument("--batch", type=str, default="sample",
        help="Batch key in adata.obs (e.g. 'sample')")
    harmony_parser.add_argument("--theta", type=int, default=2,
        help="Harmony diversity penalty (higher values increase batch mixing but risk overcorrection)")
    harmony_parser.add_argument("--vars", nargs="+", default=["sample"],
        help="Observation columns to colour UMAP plots")
    harmony_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -------------- Cluster -------------
    cluster_parser = subparsers.add_parser("cluster",
        help="Cluster cells and compute stability + marker genes")
    cluster_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    cluster_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    cluster_parser.add_argument("--output_prefix", required=True,
        help="Prefix for output files (defaults to args.input.stem)")
    cluster_parser.add_argument("--embedding", default="X_pca",
        help="Embedding to use for clustering ('X_pca' or 'X_pca_harmony')")
    cluster_parser.add_argument("--resolution", type=float, default=1.0,
        help="Leiden resolution parameter controlling cluster granularity")
    cluster_parser.add_argument("--neighbors", type=int, default=15,
        help="Number of nearest neighbours used to build the clustering graph")
    cluster_parser.add_argument("--vars", nargs="+", default=["sample"],
        help="Observation columns to colour UMAP plots alongside cluster labels")
    cluster_parser.add_argument("--n_repeats", type=int, default=10,
        help="Number of repeated clustering runs used to estimate cluster stability")
    cluster_parser.add_argument("--auto_resolution", action="store_true",
        help="Automatically select optimal Leiden resolution based on silhouette score")
    cluster_parser.add_argument("--res_min", type=float, default=0.2,
        help="Lower bound for automatic resolution scan")
    cluster_parser.add_argument("--res_max", type=float, default=2.0,
        help="Upper bound for automatic resolution scan")
    cluster_parser.add_argument("--res_steps", type=int, default=10,
        help="Number of resolution values tested")
    cluster_parser.add_argument("--fine_width", type=float, default=0.1,
        help="Width of fine search window around best coarse resolution")
    cluster_parser.add_argument("--nmarkers", type=int, default=100,
        help="Number of top marker genes exported per cluster")
    cluster_parser.add_argument("--max_cells", type=int, default=20000,
        help="Maximum number or cells for calculating silhouette score")
    cluster_parser.add_argument("--max_dims", type=int, default=50,
        help="Maximum number of PCA dimensions when running resolution optimisation")
    cluster_parser.add_argument("--min_cluster_size", type=int, default=50,
        help="Minimum number of cells for a cluster, below which cells assigned to nearest cluster in graph")
    cluster_parser.add_argument("--dominant_reassignment_threshold", type=float, default=0.05,
        help="Minimum reassignment proportion required before a dominant reassignment is reported")
    cluster_parser.add_argument("--reassignment_display_threshold", type=float, default=0.01,
        help="Minimum reassignment proportion displayed in reassignment summaries")
    cluster_parser.add_argument("--high_reassignment", type=float, default=0.30,
        help="Threshold above which a cluster is considered unstably partitioned and recommended for merging")
    cluster_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -------------- Evaluate ------------
    evaluate_parser = subparsers.add_parser("evaluate",
        help="Evaluate clusters and generate refinement decisions (subset / merge / keep)")
    evaluate_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble output folder")
    evaluate_parser.add_argument("--input", required=True, nargs="+",
        help="One or more cluster_summary.tsv files generated by scribble cluster")
    evaluate_parser.add_argument("--min_cells", type=int, default=200,
        help="Minimum cluster size below which clusters are ignored for refinement")
    evaluate_parser.add_argument("--large_cluster_fraction", type=float, default=0.15,
        help="Fraction of all cells above which a cluster is considered large enough to warrant subsetting inspection")
    evaluate_parser.add_argument("--low_stability", type=float, default=0.75,
        help="Threshold below which clusters are considered unstable, used for trajectory/continuum detection")
    evaluate_parser.add_argument("--high_stability", type=float, default=0.95,
        help="Threshold above which clusters are considered highly stable")
    evaluate_parser.add_argument("--low_entropy", type=float, default=0.5,
        help="Threshold below which clusters are considered poorly mixed across samples")
    evaluate_parser.add_argument("--merge_percentile", type=float, default=90,
        help="Percentile of graph connectivity scores used when identifying merge candidates among subset or unstable clusters")
    evaluate_parser.add_argument("--high_reassignment", type=float, default=0.30,
        help="Threshold above which a cluster is considered unstably partitioned and recommended for merging")
    evaluate_parser.add_argument("--ignore_saved_params", action="store_true",
        help="Ignore parameters from cluster step stored in the AnnData and use CLI arguments instead")
    evaluate_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -------------- Refine ------------
    refine_parser = subparsers.add_parser("refine",
        description="""
        Refine selected clusters by:
        - subsetting cells using cluster decision file
        - re-running HVG selection, PCA, and Harmony integration
        - optimising clustering resolution
        - computing refined clusters and stability
        - identifying marker genes

        Outputs:
        - updated AnnData with hierarchical labels (leiden_L2)
        - marker gene Excel files
        """)
    refine_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble/ subfolders")
    refine_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble)")
    refine_parser.add_argument("--decisions", required=True,
        help="Cluster decisions TSV file")
    refine_parser.add_argument("--batch", type=str, default="sample",
        help="Column in adata.obs used as batch key for Harmony integration")
    refine_parser.add_argument("--hvgs", type=int, default=3000,
        help="Number of highly variable genes selected during reprocessing")
    refine_parser.add_argument("--no_scale", action="store_true",
        help="Disable scaling prior to PCA (enabled by default)")
    refine_parser.add_argument("--npcs", type=int, default=50,
        help="Number of principal components used for refinement")
    refine_parser.add_argument("--neighbors", type=int, default=15,
        help="Number of nearest neighbours used to build the graph")
    refine_parser.add_argument("--theta", type=float, default=1,
        help="Harmony theta parameter (use lower values for subsets to avoid overcorrection)")
    refine_parser.add_argument("--resolution", type=float, default=0.5,
        help="Fixed Leiden resolution for refined clustering")
    refine_parser.add_argument("--auto_resolution", action="store_true",
        help="Automatically determine optimal Leiden resolution")
    refine_parser.add_argument("--res_min", type=float, default=0.2,
        help="Lower bound for automatic resolution scan")
    refine_parser.add_argument("--res_max", type=float, default=2.0,
        help="Upper bound for automatic resolution scan")
    refine_parser.add_argument("--res_steps", type=int, default=10,
        help="Number of resolution values tested")
    refine_parser.add_argument("--fine_width", type=float, default=0.2,
        help="Width of fine search window around best coarse resolution")
    refine_parser.add_argument("--nmarkers", type=int, default=100,
        help="Number of top marker genes exported per cluster")
    refine_parser.add_argument("--n_repeats", type=int, default=10,
        help="Number of repeated clustering runs used to estimate cluster stability")
    refine_parser.add_argument("--min_cells_per_group", type=int, default=200,
        help="Minimum number of cells required to refine a cluster group")
    refine_parser.add_argument("--min_cells_per_gene", "--min_cells", dest="min_cells_per_gene", type=int, default=10,
        help="Minimum number of cells a gene must be expressed in")
    refine_parser.add_argument("--max_refine_depth", type=int, default=2,
        help="Maximum recusrive refinement depth")
    refine_parser.add_argument("--stability_threshold", type=float, default=0.95,
        help="Threshold for unstable clusters")
    refine_parser.add_argument("--min_cells_per_cluster", type=int, default=50,
        help="Minimum number of cells permitted per cluster")
    refine_parser.add_argument("--marker_strength_threshold", type=float, default=1.0,
        help="logFC threshold")
    refine_parser.add_argument("--skip-integration", action="store_true",
        help="Skip Harmony and use PCA directly.")
    refine_parser.add_argument("--dominant_reassignment_threshold", type=float, default=0.05,
        help="Minimum reassignment proportion required before a dominant reassignment is reported")
    refine_parser.add_argument("--reassignment_display_threshold", type=float, default=0.01,
        help="Minimum reassignment proportion displayed in reassignment summaries")
    refine_parser.add_argument("--high_reassignment", type=float, default=0.30,
        help="Threshold above which a cluster is considered unstably partitioned and recommended for merging")
    refine_parser.add_argument("--ignore_saved_params", action="store_true",
        help="Ignore parameters from cluster step stored in the AnnData and use CLI arguments instead")
    refine_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")


    # -------------- Curate ------------
    curate_parser = subparsers.add_parser("curate",
        description="""
        Curate selected clusters
        """)
    curate_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble/ subfolders")
    curate_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble refine)")
    curate_parser.add_argument("--merge", default="",
        help="Comma-separated merge groups. Examples: R7+R6,R11+R12")
    curate_parser.add_argument("--refine", default="",
        help="Comma-separated clusters to refine. Examples: R8,R10")
    curate_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")
    curate_parser.add_argument("--ignore_saved_params", action="store_true")
    curate_parser.add_argument("--batch", default="sample")
    curate_parser.add_argument("--hvgs", type=int, default=3000)
    curate_parser.add_argument("--no_scale", action="store_true")
    curate_parser.add_argument("--npcs", type=int, default=50)
    curate_parser.add_argument("--neighbors", type=int, default=15)
    curate_parser.add_argument("--theta", type=float, default=1)
    curate_parser.add_argument("--resolution", type=float, default=0.5)
    curate_parser.add_argument("--auto_resolution", action="store_true")
    curate_parser.add_argument("--res_min", type=float, default=0.2)
    curate_parser.add_argument("--res_max", type=float, default=2.0)
    curate_parser.add_argument("--res_steps", type=int, default=10)
    curate_parser.add_argument("--fine_width", type=float, default=0.2)
    curate_parser.add_argument("--nmarkers", type=int, default=100)
    curate_parser.add_argument("--n_repeats", type=int, default=10)
    curate_parser.add_argument("--min_cells_per_group", type=int, default=500)
    curate_parser.add_argument("--min_cells_per_gene", type=int, default=10)
    curate_parser.add_argument("--max_refine_depth", type=int, default=2)
    curate_parser.add_argument("--stability_threshold", type=float, default=0.9)
    curate_parser.add_argument("--min_cells_per_cluster", type=int, default=50)
    curate_parser.add_argument("--marker_strength_threshold", type=float, default=1.0)
    curate_parser.add_argument("--skip-integration", action="store_true")
    curate_parser.add_argument("--dominant_reassignment_threshold", type=float, default=0.05)
    curate_parser.add_argument("--reassignment_display_threshold", type=float, default=0.01)
    curate_parser.add_argument("--high_reassignment", type=float, default=0.30)


    # -------------- Isolate ------------
    isolate_parser = subparsers.add_parser("isolate",
        description="""
        [WIP] Isolate cells from selected clusters, re-process and cluster.
        """)
    isolate_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble/ subfolders")
    isolate_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble refine or curate)")
    isolate_parser.add_argument("--clusters", nargs="+", required=True,
        help="List of clusters whose cells are to be isolated")
    isolate_parser.add_argument("--samples", nargs="+", default=None)
    isolate_parser.add_argument("--cluster_field", default="curated_cluster",
        help=("Field in AnnData containing clusters to isolate cells from"))
    isolate_parser.add_argument("--output_prefix", required=True)
    isolate_parser.add_argument("--batch", default="sample")
    isolate_parser.add_argument("--skip_integration", action="store_true")
    isolate_parser.add_argument("--hvgs", type=int, default=3000)
    isolate_parser.add_argument("--npcs", type=int, default=50)
    isolate_parser.add_argument("--neighbors", type=int, default=15)
    isolate_parser.add_argument("--theta", type=float, default=1)
    isolate_parser.add_argument("--nmarkers", type=int, default=100)
    isolate_parser.add_argument("--ignore_saved_params", action="store_true",
        help="Ignore parameters from cluster step stored in the AnnData and use CLI arguments instead")
    isolate_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")



    # -------------- Metadata ------------
    metadata_parser = subparsers.add_parser("metadata", help="Update AnnData metadata")
    metadata_parser.add_argument("--project_dir", required=True,
        help="Project directory containing scribble/ subfolders")
    metadata_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file (generated with scribble, will be overwritten)")
    metadata_parser.add_argument("--metadata_file", required=True,
        help="Excel metadata file with sheet 'meta' containing a 'sample' column matching input folder names")
    metadata_parser.add_argument("--fields", nargs="+", required=True,
        help="Metadata fields to update")

    # ------------- Map to atlas ---------
    map_parser = subparsers.add_parser("map",
        description="""
        [WIP] Map query (e.g. organoid) data onto a reference atlas using scANVI.

        This command performs:
          - gene space harmonisation between reference and query
          - semi-supervised label transfer using scANVI
          - confidence estimation (max probability and entropy)
          - rejection of low-confidence predictions
          - graph-based label smoothing
          - propagation of lineage annotations
          - generation of diagnostic plots (UMAP + confidence)

        Outputs:
          - mapped AnnData object with:
              * raw, smoothed and final predicted labels
              * prediction confidence and entropy scores
              * mapped lineage annotations
          - diagnostic plots in scribble/plots/:
              * predicted label UMAP
              * confidence UMAP
              * entropy (uncertainty) UMAP
              * raw prediction UMAP
          - summary tables in scribble/tables/
        """
    )
    map_parser.add_argument("--project_dir", required=True,
        help="Project directory to output mapped data")
    map_parser.add_argument("--reference", required=True,
        help="Reference atlas AnnData (.h5ad), annotated using Scribble")
    map_parser.add_argument("--query", required=True,
        help="Query AnnData (.h5ad), e.g. organoid data processed with Scribble")
    map_parser.add_argument("--label_key", type=str, default="cell_type_major",
        help="Reference annotation key to transfer (default: 'cell_type_major')")
    map_parser.add_argument("--lineage_key", type=str, default="lineage",
        help="Reference lineage key to propagate (default: 'lineage')")
    map_parser.add_argument("--confidence_threshold", type=float, default=0.5,
        help=("Minimum prediction confidence for label assignment. "
            "Cells below this threshold are labelled as 'Unassigned' "))
    map_parser.add_argument("--neighbors", type=int, default=15,
        help="Number of nearest neighbours used to smoothing labels")
    map_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # -----------Add annotations ---------
    annotate_parser = subparsers.add_parser(
        "annotate",
        description="""
    Annotate a refined Scribble atlas using a worksheet called
    'annotations' from an Excel workbook.

    The worksheet must contain a 'refine_cluster' column matching
    the cluster labels stored in adata.obs['refine_label'].

    All additional columns are imported automatically and appended
    to adata.obs.

    An annotated AnnData file is written with the suffix
    '_annotated.h5ad'.

    A UMAP coloured by 'cell_type_major' is generated if that
    annotation column is present.

    Optional marker visualisation can be generated by specifying
    an annotation column containing semicolon-separated marker
    genes (e.g. 'key_markers' or 'canonical_markers').
    """
    )
    annotate_parser.add_argument("--project_dir", required=True,
        help="Project directory containing the Scribble output folders")
    annotate_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file generated by Scribble")
    annotate_parser.add_argument("--annotations", required=True,
        help=("Excel workbook containing an 'annotations' worksheet "
            "with a required 'refine_cluster' column"))
    annotate_parser.add_argument("--plot_markers", default=None,
        help=("Optional annotation column containing semicolon-separated "
            "marker genes. Generates dot plots grouped by "
            "'cell_type_major' and UMAP expression plots for each marker "
            "(e.g. key_markers or canonical_markers)."))
    annotate_parser.add_argument("--cluster_field", default="curated_cluster",
        help=("Field in AnnData of matching cluster label on worksheet, e.g. curated_cluster or refine_cluster"))
    annotate_parser.add_argument("--cluster_destination", default="cluster",
        help=("Field in AnnData for to assign new incremental cluster label to"))
    annotate_parser.add_argument("--label", default="cell_type_major",
        help=("Field from 'annotations' to plot as cluster colour / label"))
    annotate_parser.add_argument("--combined_label", action="store_true",
        help="Combine cluster number with annotation label")
    annotate_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")
    annotate_parser.add_argument("--plot_samples", nargs="+", default=None,
        help="Restrict UMAP, dotplot and marker UMAP generation to the specified samples.")
    annotate_parser.add_argument("--plot_prefix", default="",
        help="Optional prefix added to all plot filenames.")
    annotate_parser.add_argument("--cluster_hex", default=None,
        help="Column in the annotations worksheet containing hex colour codes to use for plotting.")
    annotate_parser.add_argument("--skip-write", action="store_true",
        help="Skip writing h5ad file")
    annotate_parser.add_argument("--add_outline", action="store_true",
        help="Add cluster outline to UMAP")
    annotate_parser.add_argument("--legend_loc", default="right margin",
        help="Location of legend on UMAP (e.g. 'on data', 'right margin'), default = 'right margin'")
    annotate_parser.add_argument("--legend_fontsize", default=8,
        help="Legend font size, default 8")
    annotate_parser.add_argument("--legend_fontoutline", default=1,
        help="Legend font outline, default 1")


    # -----------Dot plot ---------
    dotplot_parser = subparsers.add_parser("dotplot", help="Generate dotplot from selected genes")
    dotplot_parser.add_argument("--project_dir", required=True)
    dotplot_parser.add_argument("--input", required=True)
    dotplot_parser.add_argument("--output", required=True, help="Output PNG filename")
    dotplot_parser.add_argument("--annotation", required=True, help="Column in adata.obs used for grouping")
    dotplot_parser.add_argument("--samples", nargs="+", default=None, help="Optional samples to retain")
    dotplot_parser.add_argument("--genes", nargs="+", required=True, help="Genes to include in the dotplot")


    # -----------Pariwse similarity ---------
    similarity_parser = subparsers.add_parser(
        "similarity",
        description="""
    [WIP] Perform a pairwise similarity analysis of pseudobulked samples
    across input h5ad files.

    Implements Pearson and Spearman correlation metrics, returning
    a clustered heatmap for each.
    """
    )
    similarity_parser.add_argument("--project_dir", required=True,
        help="Project directory containing the Scribble output folders")
    similarity_parser.add_argument("--inputs", nargs="+", required=True,
        help="Input AnnData (.h5ad) file generated by Scribble")
    similarity_parser.add_argument("--datasets", nargs="+", required=True,
        help="Dataset names corresponding to each input file")
    similarity_parser.add_argument("--hvgs", type=int, default=None)
    similarity_parser.add_argument("--min_cells_per_sample", type=int, default=20)
    similarity_parser.add_argument("--sample_col", default="sample",
        help="Sample column name")


    # -----------Proteins expression ---------
    proteins_parser = subparsers.add_parser(
        "proteins",
        description="""
    [WIP] enerate expression summaries for a list of proteins.
    """
    )
    proteins_parser.add_argument("--project_dir", required=True,
        help="Project directory containing the Scribble output folders")
    proteins_parser.add_argument("--input_file", required=True,
        help="Input AnnData (.h5ad) file generated by Scribble")
    proteins_parser.add_argument("--output_prefix", type=str, default="protein",
        help="Output file prefix, default 'protein'")
    proteins_parser.add_argument("--samples", nargs="+", default=None, help="Optional samples to retain")
    proteins_parser.add_argument("--proteins", required=True,
        help="List of proteins to process, header 'genes', CSV format")
    proteins_parser.add_argument("--annotation", type=str, default="cell_type_major",
        help="Column in adata.obs used for grouping, default cell_type_major")
    proteins_parser.add_argument("--expression_threshold", type=float, default=0.1,
        help="Minimum gene expression threshold, default 0.1")
    proteins_parser.add_argument("--fraction_threshold", type=float, default=0.1,
        help="Minimum fraction of cells expressing the gene, default 0.1")


    # ------------- Pseudotime -------------
    pseudotime_parser = subparsers.add_parser("pseudotime",
        help="Infer lineage pseudotime using scFates")

    pseudotime_parser.add_argument("--project_dir", required=True)
    pseudotime_parser.add_argument("--input", required=True,
        help="Annotated refined atlas")
    pseudotime_parser.add_argument("--clusters", nargs="+", required=True,
        help="Ordered lineage clusters")
    pseudotime_parser.add_argument("--root", default=None,
        help="Root cluster (defaults to first cluster)")
    pseudotime_parser.add_argument("--celltype", default="cell_type_minor")
    pseudotime_parser.add_argument("--batch", default="sample",
        help="Batch column used for Harmony if >1 sample")
    pseudotime_parser.add_argument("--hvgs", type=int, default=3000)
    pseudotime_parser.add_argument("--npcs", type=int, default=50)
    pseudotime_parser.add_argument("--neighbors", type=int, default=20)
    pseudotime_parser.add_argument("--nodes", type=int, default=10,
        help="Number of principal graph nodes (epigraph)")
    pseudotime_parser.add_argument("--tf_list", default=None)
    pseudotime_parser.add_argument("--association", action="store_true")
    pseudotime_parser.add_argument("--n_jobs", type=int, default=1)
    pseudotime_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")

    # ------------- Trajectory -------------
    trajectory_parser = subparsers.add_parser(
        "trajectory",
        help="Infer lineage trajectories, pseudotime, and TF regulator programmes",
    )
    add_trajectory_arguments(trajectory_parser)


    # ------------- Monod prep -------------
    premonod_parser = subparsers.add_parser(
        "premonod",
        description="""
    [WIP] Prepare data for analysis with monod.

    An annotated AnnData file is written with the suffix
    '_monod.h5ad'.
    """
    )
    premonod_parser.add_argument("--project_dir", required=True,
        help="Project directory containing the Scribble output folders")
    premonod_parser.add_argument("--velocyto_dir", required=True,
        help="Directory containing the velocyto files for the samples")
    premonod_parser.add_argument("--input", required=True,
        help="Input AnnData (.h5ad) file generated by Scribble")
    premonod_parser.add_argument("--samples", nargs="+", required=True,
        help="Sample names matching velocyto and loom subdirectories and sample names in AnnData")
    premonod_parser.add_argument("--clusters", nargs="+", required=True,
        help="Clusters to be retained for Monod analysis")
    premonod_parser.add_argument("--min_shared_counts", type=int, default=20,
        help="Minimum shared spliced/unspliced counts per gene")
    premonod_parser.add_argument("--manifest",
        help="Load parameters from a previous Scribble JSON manifest")


    # ------------- cellxgene compatible file -------------
    cellxgene_parser = subparsers.add_parser(
        "cellxgene",
        description="""
    Reformat scribble h5ad file to be compatible with cellxgene browser.
    """
    )
    cellxgene_parser.add_argument("--input", required=True,
        help="A .h5ad file returned by scribble")
    cellxgene_parser.add_argument("--output", required=True,
        help="The .h5ad file to be returned")



    args = parser.parse_args()
    args = apply_manifest(parser, args)
    args.cli_overrides = [
        token.lstrip("-").replace("-", "_")
        for token in sys.argv[1:]
        if token.startswith("--")
    ]

    # ---------- ROUTING ----------
    COMMANDS = {
        "import": ("scribble.import_data", "run_import"),
        "mt": ("scribble.mt_qc", "run_mt_qc"),
        "dbl": ("scribble.dbl_qc", "run_dbl_qc"),
        "pca": ("scribble.pca_qc", "run_pca_qc"),
        "filter": ("scribble.filter", "run_filter"),
        "preintegration": ("scribble.preintegration", "run_preintegration"),
        "harmony": ("scribble.harmony", "run_harmony"),
        "cluster": ("scribble.cluster", "run_cluster"),
        "evaluate": ("scribble.evaluate", "run_evaluate"),
        "refine": ("scribble.refine", "run_refine"),
        "isolate": ("scribble.isolate", "run_isolate"),
        "curate": ("scribble.curate", "run_curate"),
        "metadata": ("scribble.metadata", "run_metadata"),
        "map": ("scribble.map", "run_map"),
        "annotate": ("scribble.annotate", "run_annotate"),
        "dotplot": ("scribble.dotplot", "run_dotplot"),
        "proteins": ("scribble.protein_expr", "run_protein_expr"),
        "similarity": ("scribble.similarity", "run_similarity"),
        "pseudotime": ("scribble.pseudotime", "run_pseudotime"),
        "trajectory": ("scribble.trajectory", "run_trajectory"),
        "cellxgene": ("scribble.cellxgene", "run_cellxgene")
    }
    module_path, func_name = COMMANDS[args.command]

    module = __import__(module_path, fromlist=[func_name])
    func = getattr(module, func_name)
    func(args)

if __name__ == "__main__":
    main()
