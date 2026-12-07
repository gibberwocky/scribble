#!/usr/bin/env python

from pathlib import Path

def run_isolate(args):
    import scanpy as sc
    import pandas as pd
    import numpy as np
    from scipy import sparse
    import random
    import harmonypy as hm
    from pathlib import Path
    import matplotlib.pyplot as plt

    from scribble.import_data import setup_environment
    from scipy.stats import entropy
    from scribble.refine import (
        run_clustering,
        restore_counts,
        compute_markers,
    )
    from scribble.utils import (
        serializable_args,
        write_run_manifest,
        compute_cluster_summary,
    )

    PROJECT_DIR = Path(args.project_dir)
    MANIFEST_DIR = PROJECT_DIR / "scribble/manifests"
    ADATA_DIR = PROJECT_DIR / "scribble/adata"
    PLOT_DIR = PROJECT_DIR / "scribble/plots"
    TABLE_DIR = PROJECT_DIR / "scribble/tables"

    setup_environment(sc, np, random, PLOT_DIR)

    input_file = Path(args.input)
    manifest_file = (MANIFEST_DIR / f"{input_file.stem}_isolate_manifest.json")
    umap_file = (PLOT_DIR / f"{args.output_prefix}_umap.svg")
    adata_file = (ADATA_DIR / f"{args.output_prefix}_isolate.h5ad")
    markers_file = (TABLE_DIR / f"{args.output_prefix}_isolate_markers.xlsx")


    print(f"Loading AnnData → {input_file}")
    adata = sc.read(input_file)


    if (
        not args.ignore_saved_params and
        "scribble_refine_params" in adata.uns
    ):
        saved = adata.uns["scribble_refine_params"]
        print("\nUsing clustering parameters stored in AnnData:")
        mapping = [
            "resolution",
            "auto_resolution",
            "batch",
            "hvgs",
            "npcs",
            "neighbors",
            "n_repeats",
            "nmarkers",
            "min_cluster_size",
            "min_cells_per_gene",
            "min_cells_per_cluster",
            "res_min",
            "res_max",
            "res_steps",
            "fine_width",
            "dominant_reassignment_threshold",
            "reassignment_display_threshold",
            "high_reassignment",
            "theta",
            "no_scale",
            "skip_integration",
        ]
        cli_overrides = set(
            getattr(
                args,
                "cli_overrides",
                [],
            )
        )
        for param in mapping:
            if param not in saved:
                continue
            # Explicit CLI value wins
            if param in cli_overrides:
                continue
            setattr(args, param, saved[param])
            print(f"  {param} = {saved[param]}")


    # Restore raw counts
    adata_sub = restore_counts(adata)
    adata_sub.obs = (adata.obs.copy())

    # Subset samples if required
    if args.samples is not None:
        adata_sub = adata_sub[
            adata_sub.obs["sample"]
            .isin(args.samples)
        ].copy()

    # Subset cells from clusters
    adata_sub = adata_sub[
        adata_sub.obs[args.cluster_field]
        .astype(str)
        .isin(args.clusters)
    ].copy()

    # Preserve raw counts
    adata_sub.uns["counts_full"] = (adata.uns["counts_full"])
    adata_sub.uns["var_full"] = (adata.uns["var_full"])
    adata_sub.uns["obs_full_names"] = (adata.uns["obs_full_names"])

    # Re-normalise, log transform integrate, PCA, graph, cluster
    adata_sub = run_clustering(hm, np, sc, pd, adata_sub, args)

    adata_sub.obs["isolated_cluster"] = (
        adata_sub.obs["leiden_refined"]
        .astype(str)
    )

    # Identify all significant markers, not just top n
    markers = compute_markers(
        sc, pd, np, adata_sub, args,
        groupby = "isolated_cluster"
    )

    print(f"Writing markers → {markers_file}")
    with pd.ExcelWriter(markers_file) as writer:
        for cl, df in markers.items():
            # Workbook storage
            markers[str(cl)] = df.copy()
            df.to_excel(
                writer,
                sheet_name=str(cl),
                index=False
            )


    # UMAP for combined samples
    sc.tl.umap(adata_sub)
    sc.pl.umap(
        adata_sub,
        color=args.annotation,
        legend_loc="right margin",
        legend_fontsize=6,
        legend_fontoutline=1,
        add_outline=True,
        frameon=False,
        show=False
    )

    # Get Scanpy-generated legend
    ax = plt.gca()
    leg = ax.get_legend()
    if leg is not None:
        handles = leg.legend_handles
        labels = [t.get_text() for t in leg.get_texts()]
        leg.remove()
        ax.legend(
            handles,
            labels,
            loc="center left",
            bbox_to_anchor=(1.01, 0.5),
            ncol=1,
            fontsize=4,
            frameon=False,
            markerscale=0.25,
            handletextpad=0.3,
            labelspacing=0.2
        )

    for txt in ax.texts:
        txt.set_fontweight("normal")
        txt.set_alpha(1.0)

    plt.savefig(
        umap_file,
        dpi=300,
        bbox_inches="tight"
    )
    plt.close()


    # Common plotting space
    x = adata_sub.obsm["X_umap"][:, 0]
    y = adata_sub.obsm["X_umap"][:, 1]
    xpad = (x.max() - x.min()) * 0.05
    ypad = (y.max() - y.min()) * 0.05
    xlim = (x.min() - xpad, x.max() + xpad)
    ylim = (y.min() - ypad, y.max() + ypad)

    # UMAP per sample resume from here
    for sample in args.samples:
        plot_adata = adata_sub[
            adata_sub.obs["sample"] == sample
        ].copy()
        sc.pl.umap(
            plot_adata,
            color="cell_type_minor",
            legend_loc="right margin",
            legend_fontsize=6,
            legend_fontoutline=1,
            add_outline=True,
            frameon=False,
            show=False
        )
        ax = plt.gca()
        # Force common UMAP coordinate system
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        # Force 1:1 aspect ratio
        ax.set_aspect("equal", adjustable="box")
        # Get Scanpy-generated legend
        leg = ax.get_legend()
        if leg is not None:
            handles = leg.legend_handles
            labels = [t.get_text() for t in leg.get_texts()]
            leg.remove()
            ax.legend(
                handles,
                labels,
                loc="center left",
                bbox_to_anchor=(1.01, 0.5),
                ncol=1,
                fontsize=4,
                frameon=False,
                markerscale=0.25,
                handletextpad=0.3,
                labelspacing=0.2
            )
        for txt in ax.texts:
            txt.set_fontweight("normal")
            txt.set_alpha(1.0)
        umap_sample_file = (PLOT_DIR / f"{args.output_prefix}_{sample}_umap.svg")
        plt.savefig(
            umap_sample_file,
            dpi=300,
            bbox_inches="tight"
        )
        plt.close()


    # --------------------------------------------------
    # Save
    # --------------------------------------------------
    adata_sub.uns["scribble_manifest"] = str(manifest_file)
    adata_sub.uns["scribble_refine_params"] = serializable_args(args)

    print(f"Saving → {adata_file}")
    adata_sub.write(adata_file)

    print(f"Writing run manifest to {manifest_file}")
    write_run_manifest(
        manifest_file=manifest_file,
        module="refine",
        args=args,
        inputs={
            "input_file": str(input_file),
        },
        outputs={
            "adata": str(adata_file),
            "UMAP png": str(umap_file),
            "markers xlsx": str(markers_file),
        },
    )
