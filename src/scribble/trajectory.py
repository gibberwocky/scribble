#!/usr/bin/env python
"""Lineage trajectory inference, pseudotime modeling, and TF regulator integration."""

from __future__ import annotations

import argparse
import inspect
import os
import random
import re
import sys
import warnings
from pathlib import Path


GAM_COLUMNS = [
    "TF",
    "explained_deviance",
    "edof",
    "p",
    "fdr",
    "gam_mode",
]

DEFAULT_GENE_SETS = [
    "GO_Biological_Process_2026",
    "Reactome_Pathways_2024",
]

_COMMON_TF_HEADERS = {
    "gene",
    "genes",
    "tf",
    "tfs",
    "symbol",
    "symbols",
    "gene_symbol",
    "gene_symbols",
    "names",
    "source",
}

_DOROTHEA_LEVEL_RANK = {
    "A": 0,
    "B": 1,
    "C": 2,
    "D": 3,
    "E": 4,
}


def _configure_r_home_if_needed() -> None:
    """Set R_HOME only when unset and a bundled R directory exists."""
    if "R_HOME" in os.environ:
        return
    candidate = Path(sys.exec_prefix) / "lib" / "R"
    if candidate.is_dir():
        os.environ["R_HOME"] = str(candidate)


def _supports_kwarg(func, kwarg: str) -> bool:
    """Return True if a callable accepts the given keyword argument."""
    try:
        sig = inspect.signature(func)
    except (TypeError, ValueError):
        return False
    if kwarg in sig.parameters:
        return True
    return any(
        p.kind == inspect.Parameter.VAR_KEYWORD
        for p in sig.parameters.values()
    )


def safe_sheet_name(name: str) -> str:
    """Sanitize a string into an Excel-safe worksheet name (<= 31 chars)."""
    cleaned = re.sub(r'[\\/*?:\[\]]', "_", str(name))
    cleaned = cleaned.strip().strip("'")
    if not cleaned:
        cleaned = "Sheet"
    return cleaned[:31]


def make_unique_sheet_names(names) -> dict[str, str]:
    """Map arbitrary group labels to collision-free <= 31-char Excel sheet names."""
    mapping: dict[str, str] = {}
    used: set[str] = set()
    for raw_name in names:
        key = str(raw_name)
        if key in mapping:
            continue
        base = safe_sheet_name(key)
        candidate = base
        counter = 1
        while candidate in used:
            suffix = f"_{counter}"
            candidate = f"{base[: 31 - len(suffix)]}{suffix}"
            counter += 1
        used.add(candidate)
        mapping[key] = candidate
    return mapping


def safe_filename(name: str) -> str:
    """Sanitize an arbitrary label into a filesystem-safe filename component."""
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(name)).strip("_")
    return cleaned or "group"


def write_grouped_excel(
    df,
    outfile: Path,
    group_col: str = "group",
    sort_cols: list[str] | None = None,
    ascending: list[bool] | bool | None = None,
) -> Path:
    """Write a grouped DataFrame to an Excel workbook, handling empty inputs safely."""
    import pandas as pd

    outfile = Path(outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    with pd.ExcelWriter(outfile, engine="openpyxl") as writer:
        if df is None or df.empty or group_col not in df.columns:
            empty_df = (
                df.iloc[0:0].copy()
                if df is not None and len(df.columns) > 0
                else pd.DataFrame({"info": ["No significant hits"]})
            )
            empty_df.to_excel(
                writer,
                sheet_name="No_Significant_Hits",
                index=False,
            )
            return outfile

        grouped = [
            (grp, sub_df)
            for grp, sub_df in df.groupby(group_col, observed=True)
            if not sub_df.empty
        ]
        if not grouped:
            df.iloc[0:0].to_excel(
                writer,
                sheet_name="No_Significant_Hits",
                index=False,
            )
            return outfile

        sheet_map = make_unique_sheet_names([grp for grp, _ in grouped])
        for grp, sub_df in grouped:
            out_df = sub_df.copy()
            if sort_cols:
                valid_cols = [c for c in sort_cols if c in out_df.columns]
                if valid_cols:
                    if isinstance(ascending, list) and len(ascending) == len(sort_cols):
                        asc_vals = [
                            ascending[i]
                            for i, c in enumerate(sort_cols)
                            if c in out_df.columns
                        ]
                    elif ascending is not None:
                        asc_vals = ascending
                    else:
                        asc_vals = True
                    out_df = out_df.sort_values(valid_cols, ascending=asc_vals)
            out_df.to_excel(
                writer,
                sheet_name=sheet_map[str(grp)],
                index=False,
            )

    return outfile


def _coerce_bool_series(series) -> "pd.Series":
    """Convert boolean, numeric, or string flag columns reliably to bool."""
    import pandas as pd

    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    if pd.api.types.is_numeric_dtype(series):
        return series.fillna(0).astype(float) != 0.0
    lowered = series.astype(str).str.strip().str.lower()
    return lowered.isin({"true", "1", "yes", "t"})


def normalize_dorothea_network(raw_net) -> "pd.DataFrame":
    """Normalize a DoRothEA table, resolve signs unambiguously, and sort by confidence."""
    import numpy as np
    import pandas as pd

    if raw_net is None or len(raw_net) == 0:
        return pd.DataFrame(columns=["source", "target", "weight"])

    net = raw_net.copy()

    if "source_genesymbol" in net.columns:
        net["source"] = net["source_genesymbol"]
    elif "source" not in net.columns:
        raise ValueError("DoRothEA table must contain 'source_genesymbol' or 'source'.")

    if "target_genesymbol" in net.columns:
        net["target"] = net["target_genesymbol"]
    elif "target" not in net.columns:
        raise ValueError("DoRothEA table must contain 'target_genesymbol' or 'target'.")

    if "is_stimulation" in net.columns or "consensus_stimulation" in net.columns:
        stim_col = (
            "consensus_stimulation"
            if "consensus_stimulation" in net.columns
            and "is_stimulation" not in net.columns
            else "is_stimulation"
        )
        inh_col = (
            "consensus_inhibition"
            if "consensus_inhibition" in net.columns
            and "is_inhibition" not in net.columns
            else "is_inhibition"
        )
        stim = _coerce_bool_series(net[stim_col])
        inh = (
            _coerce_bool_series(net[inh_col])
            if inh_col in net.columns
            else pd.Series(False, index=net.index)
        )
        unambiguous = stim ^ inh
        net = net.loc[unambiguous].copy()
        net["weight"] = np.where(inh.loc[unambiguous], -1.0, 1.0)
    elif "is_inhibition" in net.columns:
        inh = _coerce_bool_series(net["is_inhibition"])
        net["weight"] = np.where(inh, -1.0, 1.0)
    elif "weight" in net.columns or "mor" in net.columns:
        w_col = "weight" if "weight" in net.columns else "mor"
        net["weight"] = pd.to_numeric(net[w_col], errors="coerce")
        net = net.loc[net["weight"].notna() & (net["weight"] != 0)].copy()
        net["weight"] = np.sign(net["weight"].to_numpy(dtype=float))
    else:
        raise ValueError(
            "DoRothEA table must contain stimulation/inhibition flags or weight/mor."
        )

    net["source"] = net["source"].astype("string").str.strip()
    net["target"] = net["target"].astype("string").str.strip()
    net = net.loc[
        net["source"].notna()
        & net["target"].notna()
        & (net["source"] != "")
        & (net["target"] != "")
        & (net["source"].str.lower() != "nan")
        & (net["target"].str.lower() != "nan")
    ].copy()

    level_col = next(
        (c for c in ("dorothea_level", "confidence") if c in net.columns),
        None,
    )
    if level_col is not None:
        net["_level_rank"] = (
            net[level_col]
            .astype(str)
            .str.strip()
            .str.upper()
            .map(_DOROTHEA_LEVEL_RANK)
            .fillna(99)
            .astype(int)
        )
        net = net.sort_values(
            ["_level_rank", "source", "target"],
            ascending=[True, True, True],
        )
    else:
        net = net.sort_values(["source", "target"], ascending=[True, True])

    net = net.drop_duplicates(subset=["source", "target"], keep="first")
    return net[["source", "target", "weight"]].reset_index(drop=True)


def load_dorothea(
    organism: str = "human",
    levels: tuple[str, ...] | list[str] = ("A", "B", "C"),
    cache_file: str | Path | None = None,
) -> "pd.DataFrame":
    """Load DoRothEA TF-target regulons from cache or OmniPath with deterministic deduplication."""
    import pandas as pd

    cache_path = Path(cache_file) if cache_file else None
    if cache_path is not None and cache_path.is_file():
        sep = "\t" if cache_path.suffix.lower() in {".tsv", ".txt"} else ","
        raw_net = pd.read_csv(cache_path, sep=sep)
        return normalize_dorothea_network(raw_net)

    import omnipath as op

    raw_net = op.interactions.Dorothea.get(
        organism=organism,
        dorothea_level=list(levels),
        genesymbols=True,
    )
    net = normalize_dorothea_network(raw_net)

    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        sep = "\t" if cache_path.suffix.lower() in {".tsv", ".txt"} else ","
        net.to_csv(cache_path, sep=sep, index=False)

    return net


def load_tf_list(
    tf_list_path: str | Path | None,
    net=None,
    var_names=None,
) -> list[str]:
    """Load TF symbols from file or fall back to DoRothEA sources when omitted."""
    import pandas as pd

    var_set = set(map(str, var_names)) if var_names is not None else None

    if tf_list_path:
        raw = pd.read_csv(tf_list_path, header=None, dtype=str)
        if raw.empty:
            tokens: list[str] = []
        else:
            tokens = [
                str(val).strip()
                for val in raw.iloc[:, 0].tolist()
                if pd.notna(val)
                and str(val).strip() != ""
                and str(val).strip().lower() != "nan"
            ]
        if tokens and tokens[0].lower() in _COMMON_TF_HEADERS:
            if var_set is None or tokens[0] not in var_set:
                tokens = tokens[1:]
        return list(dict.fromkeys(tokens))

    if net is not None and len(net) > 0:
        sources = sorted(set(net["source"].dropna().astype(str)))
        if var_set is not None:
            sources = [s for s in sources if s in var_set]
        print(
            f"No --tf_list provided; falling back to {len(sources)} "
            "DoRothEA source transcription factors."
        )
        return sources

    return []


def resolve_cluster_field(
    adata,
    clusters: list[str],
    cluster_field: str | None = None,
) -> str:
    """Resolve and validate the obs column containing the requested lineage clusters."""
    requested = {str(c) for c in clusters}
    if not requested:
        raise ValueError("At least one cluster must be specified via --clusters.")

    if cluster_field and cluster_field != "auto":
        if cluster_field not in adata.obs:
            raise ValueError(
                f"Cluster column '{cluster_field}' not found in adata.obs. "
                f"Available columns: {list(adata.obs.columns)}"
            )
        observed = set(adata.obs[cluster_field].astype(str).unique())
        missing = sorted(requested - observed)
        if missing:
            raise ValueError(
                f"Clusters {missing} not found in adata.obs['{cluster_field}']."
            )
        return cluster_field

    candidates = ["curated_cluster", "refine_label", "cluster", "leiden"]
    present = [col for col in candidates if col in adata.obs]
    for col in present:
        observed = set(adata.obs[col].astype(str).unique())
        if requested.issubset(observed):
            print(f"Auto-resolved cluster column: '{col}'")
            return col

    raise ValueError(
        f"Could not find a cluster column containing all requested clusters {sorted(requested)}. "
        f"Checked candidate columns {present}."
    )


def build_lineage(adata, clusters: list[str], cluster_field: str = "refine_label"):
    """Subset AnnData to requested clusters and prune unused categorical levels."""
    import pandas as pd

    cluster_strs = [str(x) for x in clusters]
    mask = adata.obs[cluster_field].astype(str).isin(cluster_strs)
    adata_lineage = adata[mask].copy()

    for col in adata_lineage.obs.columns:
        if isinstance(adata_lineage.obs[col].dtype, pd.CategoricalDtype):
            adata_lineage.obs[col] = (
                adata_lineage.obs[col].cat.remove_unused_categories()
            )

    return adata_lineage


def validate_lineage_inputs(
    adata_lineage,
    clusters: list[str],
    root: str,
    cluster_field: str,
    celltype: str,
    batch: str | None,
    sample_col: str = "sample",
    neighbours: int = 20,
    nodes: int = 10,
) -> None:
    """Validate cell counts, root cells, celltype groups, batch, and sample columns."""
    if adata_lineage.n_obs == 0:
        raise ValueError(
            f"No cells matched clusters {clusters} in adata.obs['{cluster_field}']."
        )

    min_required = max(10, neighbours + 1, nodes + 1)
    if adata_lineage.n_obs < min_required:
        raise ValueError(
            f"Lineage has only {adata_lineage.n_obs} cells, which is below the minimum "
            f"{min_required} required for neighbours={neighbours} and nodes={nodes}."
        )

    observed_clusters = set(adata_lineage.obs[cluster_field].astype(str).unique())
    if str(root) not in observed_clusters:
        raise ValueError(
            f"Root cluster '{root}' has 0 cells in lineage "
            f"(available in '{cluster_field}': {sorted(observed_clusters)})."
        )

    if celltype not in adata_lineage.obs:
        raise ValueError(f"Cell type column '{celltype}' not found in adata.obs.")
    if adata_lineage.obs[celltype].dropna().nunique() < 2:
        raise ValueError(
            f"Cell type column '{celltype}' must contain at least 2 groups in the lineage."
        )

    if sample_col not in adata_lineage.obs:
        raise ValueError(f"Sample column '{sample_col}' not found in adata.obs.")

    if batch and batch not in adata_lineage.obs:
        raise ValueError(f"Batch column '{batch}' not found in adata.obs.")


def _restore_lineage_counts(adata_lineage):
    """Restore raw integer counts via scribble.refine.restore_counts or layers['counts']."""
    import scanpy as sc
    from scribble.refine import restore_counts

    if "counts_full" in adata_lineage.uns and "obs_full_names" in adata_lineage.uns:
        return restore_counts(adata_lineage)
    if "counts" in adata_lineage.layers:
        return sc.AnnData(
            X=adata_lineage.layers["counts"].copy(),
            obs=adata_lineage.obs.copy(),
            var=adata_lineage.var.copy(),
        )
    return restore_counts(adata_lineage)


def build_pseudobulk(
    adata_lineage,
    groupby: str,
    sample_col: str = "sample",
    min_cells: int = 10,
    min_counts: float = 1000.0,
):
    """Aggregate counts per (sample, group), filter low-coverage pseudobulks, and log-normalize."""
    import decoupler as dc
    import numpy as np
    import pandas as pd
    import scanpy as sc

    pb_kwargs = {"sample_col": sample_col, "groups_col": groupby}
    if _supports_kwarg(dc.pp.pseudobulk, "mode"):
        pb_kwargs["mode"] = "sum"
    pbs = dc.pp.pseudobulk(adata_lineage, **pb_kwargs)

    if "psbulk_n_cells" in pbs.obs.columns:
        n_cells = pd.to_numeric(pbs.obs["psbulk_n_cells"], errors="coerce").fillna(0)
    else:
        cell_counts = (
            adata_lineage.obs.groupby([sample_col, groupby], observed=True)
            .size()
        )
        idx_pairs = list(
            zip(
                pbs.obs[sample_col].astype(str),
                pbs.obs[groupby].astype(str),
            )
        )
        count_map = {
            (str(s), str(g)): int(v) for (s, g), v in cell_counts.items()
        }
        n_cells = pd.Series(
            [count_map.get(pair, 0) for pair in idx_pairs],
            index=pbs.obs_names,
        )
        pbs.obs["psbulk_n_cells"] = n_cells.values

    total_counts = np.asarray(pbs.X.sum(axis=1)).ravel()
    keep_mask = (n_cells.to_numpy() >= min_cells) & (total_counts >= min_counts) & (total_counts > 0)
    pbs = pbs[keep_mask].copy()

    if pbs.n_obs == 0:
        raise ValueError(
            f"No pseudobulk profiles remain after filtering (min_cells={min_cells}, "
            f"min_counts={min_counts}). Consider lowering --min_pseudobulk_cells or "
            "--min_pseudobulk_counts."
        )

    for col in pbs.obs.columns:
        if isinstance(pbs.obs[col].dtype, pd.CategoricalDtype):
            pbs.obs[col] = pbs.obs[col].cat.remove_unused_categories()

    pbs.layers["counts"] = pbs.X.copy()
    pbs.uns.pop("log1p", None)
    sc.pp.normalize_total(pbs, target_sum=1e4)
    sc.pp.log1p(pbs)
    return pbs


def compute_pseudobulk_markers(pbs, groupby: str) -> "pd.DataFrame | None":
    """Run sample-replicate Welch t-tests on pseudobulk profiles when >= 2 replicates exist."""
    import numpy as np
    import pandas as pd
    from scipy import stats
    from statsmodels.stats.multitest import multipletests

    if pbs is None or pbs.n_obs < 4 or groupby not in pbs.obs:
        return None

    group_labels = pbs.obs[groupby].astype(str).to_numpy()
    unique_groups, counts = np.unique(group_labels, return_counts=True)
    if len(unique_groups) < 2:
        return None

    eligible = [
        grp
        for grp, cnt in zip(unique_groups, counts)
        if cnt >= 2 and (pbs.n_obs - cnt) >= 2
    ]
    if len(eligible) < 2:
        return None

    X_pb = pbs.X.toarray() if hasattr(pbs.X, "toarray") else np.asarray(pbs.X)
    X_pb = np.asarray(X_pb, dtype=np.float64)
    var_names = pbs.var_names.astype(str).to_numpy()

    frames = []
    for grp in eligible:
        in_mask = group_labels == grp
        out_mask = ~in_mask
        X_in = X_pb[in_mask]
        X_out = X_pb[out_mask]

        t_stat, p_vals = stats.ttest_ind(
            X_in,
            X_out,
            axis=0,
            equal_var=False,
            nan_policy="omit",
        )
        t_stat = np.nan_to_num(np.asarray(t_stat, dtype=np.float64), nan=0.0)
        p_vals = np.nan_to_num(np.asarray(p_vals, dtype=np.float64), nan=1.0)
        p_vals = np.clip(p_vals, 0.0, 1.0)
        p_adj = multipletests(p_vals, method="fdr_bh")[1]

        mean_in = np.expm1(np.maximum(X_in, 0.0)).mean(axis=0)
        mean_out = np.expm1(np.maximum(X_out, 0.0)).mean(axis=0)
        log2fc = np.log2(mean_in + 1e-9) - np.log2(mean_out + 1e-9)

        frames.append(
            pd.DataFrame(
                {
                    "group": grp,
                    "names": var_names,
                    "scores": t_stat,
                    "logfoldchanges": log2fc,
                    "pvals": p_vals,
                    "pvals_adj": p_adj,
                    "de_method": "pseudobulk_welch_t",
                }
            )
        )

    return pd.concat(frames, ignore_index=True)


def build_marker_dataset(
    adata_lineage,
    celltype: str,
    tf_list: list[str],
    pbs=None,
    de_mode: str = "auto",
):
    """Normalize lineage expression and compute replicate-aware (or fallback) group markers."""
    import pandas as pd
    import scanpy as sc

    adata_markers = adata_lineage.copy()
    adata_markers.uns.pop("log1p", None)
    if isinstance(adata_markers.obs[celltype].dtype, pd.CategoricalDtype):
        adata_markers.obs[celltype] = (
            adata_markers.obs[celltype].cat.remove_unused_categories()
        )

    sc.pp.normalize_total(adata_markers)
    sc.pp.log1p(adata_markers)

    sc.tl.rank_genes_groups(
        adata_markers,
        groupby=celltype,
        method="wilcoxon",
    )

    sc_markers = sc.get.rank_genes_groups_df(adata_markers, group=None)
    sc_markers["group"] = sc_markers["group"].astype(str)
    sc_markers["de_method"] = "single_cell_wilcoxon"

    markers = sc_markers
    if de_mode in ("auto", "pseudobulk") and pbs is not None:
        pb_markers = compute_pseudobulk_markers(pbs, celltype)
        if pb_markers is not None and not pb_markers.empty:
            pb_groups = set(pb_markers["group"].astype(str).unique())
            fallback_sc = sc_markers.loc[
                ~sc_markers["group"].isin(pb_groups)
            ].copy()
            if not fallback_sc.empty:
                missing_groups = sorted(fallback_sc["group"].unique())
                warnings.warn(
                    f"Groups {missing_groups} lack >= 2 pseudobulk replicates; "
                    "falling back to single-cell Wilcoxon for those groups "
                    "(subject to pseudoreplication).",
                    RuntimeWarning,
                    stacklevel=2,
                )
                markers = pd.concat([pb_markers, fallback_sc], ignore_index=True)
            else:
                markers = pb_markers
        elif de_mode == "pseudobulk":
            warnings.warn(
                "Pseudobulk DE requested, but fewer than 2 groups had >= 2 replicate "
                "samples; falling back to single-cell Wilcoxon (pseudoreplication caveat).",
                RuntimeWarning,
                stacklevel=2,
            )
    else:
        warnings.warn(
            "Using single-cell Wilcoxon DE without sample-level aggregation; "
            "p-values may be anti-conservative due to cell pseudoreplication.",
            RuntimeWarning,
            stacklevel=2,
        )

    adata_markers.uns["markers_df"] = markers
    adata_markers.uns["marker_tfs"] = markers.loc[
        markers["names"].isin(tf_list)
    ].copy()
    return adata_markers


def build_trajectory_dataset(
    adata_lineage,
    hvgs: int,
    npcs: int,
    batch: str | None = None,
    tf_list: list[str] | None = None,
    min_cells_per_gene: int = 3,
    seed: int = 0,
):
    """Prepare trajectory AnnData with PCA on scaled HVGs and unscaled log1p X for scFates."""
    import scanpy as sc

    adata_traj = adata_lineage.copy()
    adata_traj.uns.pop("log1p", None)
    if "counts" not in adata_traj.layers:
        adata_traj.layers["counts"] = adata_traj.X.copy()

    effective_min_cells = min(int(min_cells_per_gene), max(1, adata_traj.n_obs - 1))
    sc.pp.filter_genes(adata_traj, min_cells=effective_min_cells)
    if adata_traj.n_vars < 3:
        raise ValueError(
            f"Only {adata_traj.n_vars} genes remain after filtering (min_cells={effective_min_cells})."
        )

    sc.pp.normalize_total(adata_traj)
    sc.pp.log1p(adata_traj)
    adata_traj.layers["lognorm"] = adata_traj.X.copy()
    adata_traj.raw = adata_traj.copy()

    n_top = min(int(hvgs), adata_traj.n_vars)
    use_batch = (
        batch
        and batch in adata_traj.obs
        and adata_traj.obs[batch].astype(str).nunique() >= 2
    )
    hvg_kwargs = {
        "n_top_genes": n_top,
        "flavor": "seurat_v3",
        "layer": "counts",
    }
    try:
        if use_batch:
            try:
                sc.pp.highly_variable_genes(adata_traj, batch_key=batch, **hvg_kwargs)
            except ImportError:
                raise
            except Exception as exc:
                warnings.warn(
                    f"Batch-aware Seurat v3 HVG selection failed ({exc}); "
                    "retrying without batch_key.",
                    RuntimeWarning,
                    stacklevel=2,
                )
                sc.pp.highly_variable_genes(adata_traj, **hvg_kwargs)
        else:
            sc.pp.highly_variable_genes(adata_traj, **hvg_kwargs)
    except ImportError as exc:
        warnings.warn(
            f"Seurat v3 HVG selection unavailable ({exc}); "
            "falling back to flavor='seurat' on log-normalized expression.",
            RuntimeWarning,
            stacklevel=2,
        )
        seurat_kwargs = {"n_top_genes": n_top, "flavor": "seurat"}
        if use_batch:
            try:
                sc.pp.highly_variable_genes(adata_traj, batch_key=batch, **seurat_kwargs)
            except Exception:
                sc.pp.highly_variable_genes(adata_traj, **seurat_kwargs)
        else:
            sc.pp.highly_variable_genes(adata_traj, **seurat_kwargs)

    adata_hvg = adata_traj[:, adata_traj.var["highly_variable"]].copy()
    sc.pp.scale(adata_hvg, max_value=10)
    n_comps = max(2, min(int(npcs), adata_hvg.n_obs - 1, adata_hvg.n_vars - 1))
    sc.tl.pca(adata_hvg, n_comps=n_comps, random_state=seed)

    tf_set = set(tf_list or [])
    keep_mask = adata_traj.var["highly_variable"] | adata_traj.var_names.isin(tf_set)
    adata_traj = adata_traj[:, keep_mask].copy()
    adata_traj.obsm["X_pca"] = adata_hvg.obsm["X_pca"]
    adata_traj.uns["pca"] = adata_hvg.uns["pca"]
    return adata_traj


def run_harmony_if_required(
    adata,
    batch: str | None,
    theta: float = 2.0,
    seed: int = 0,
) -> str:
    """Run Harmony integration when multiple batches exist and verify embedding shape."""
    if not batch or batch not in adata.obs:
        print("No batch column supplied/present. Using PCA embedding.")
        return "X_pca"

    nbatches = adata.obs[batch].astype(str).nunique()
    if nbatches < 2:
        print("Single batch detected. Using PCA embedding.")
        return "X_pca"

    import harmonypy as hm

    print(f"Running Harmony on {nbatches} batches using '{batch}' (theta={theta}).")
    hm_kwargs = {"theta": theta}
    if _supports_kwarg(hm.run_harmony, "random_state"):
        hm_kwargs["random_state"] = seed

    ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs, batch, **hm_kwargs)
    z_corr = ho.Z_corr
    if z_corr.shape[0] != adata.n_obs and z_corr.shape[1] == adata.n_obs:
        z_corr = z_corr.T
    if z_corr.shape[0] != adata.n_obs:
        raise ValueError(
            f"Harmony embedding shape {z_corr.shape} does not match n_obs={adata.n_obs}."
        )
    adata.obsm["X_pca_harmony"] = z_corr
    return "X_pca_harmony"


def _ensure_scfates_epg_edges_compat(adata_traj) -> bool:
    """Idempotently wrap adata_traj.uns['epg']['Edges'] in a 1-element list if needed."""
    epg = adata_traj.uns.get("epg")
    if not isinstance(epg, dict) or "Edges" not in epg:
        return False
    edges = epg["Edges"]
    if not isinstance(edges, (list, tuple)):
        epg["Edges"] = [edges]
        return True
    return False


def _write_h5ad_safe(adata, path: Path) -> None:
    """Write an AnnData object, unwrapping list-wrapped epg['Edges'] if HDF5 rejects it."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        adata.write(path)
    except (TypeError, ValueError):
        epg = adata.uns.get("epg")
        if (
            isinstance(epg, dict)
            and isinstance(epg.get("Edges"), list)
            and len(epg["Edges"]) == 1
        ):
            orig = epg["Edges"]
            epg["Edges"] = orig[0]
            try:
                adata.write(path)
            finally:
                epg["Edges"] = orig
        else:
            raise


def infer_trajectory(
    adata_traj,
    representation: str,
    root: str,
    neighbours: int,
    nodes: int,
    celltype: str,
    plotdir: Path,
    trajectory_name: str,
    cluster_field: str = "refine_label",
    seed: int = 0,
):
    """Build kNN graph, UMAP, ElPiGraph principal tree, and scFates pseudotime."""
    import matplotlib.pyplot as plt
    import scanpy as sc
    import scFates as scf

    plotdir = Path(plotdir)
    plotdir.mkdir(parents=True, exist_ok=True)

    sc.pp.neighbors(
        adata_traj,
        n_neighbors=neighbours,
        use_rep=representation,
        random_state=seed,
    )
    sc.tl.umap(adata_traj, min_dist=0.3, random_state=seed)

    tree_kwargs = {
        "method": "epg",
        "Nodes": nodes,
        "use_rep": representation,
    }
    if _supports_kwarg(scf.tl.tree, "seed"):
        tree_kwargs["seed"] = seed
    elif _supports_kwarg(scf.tl.tree, "random_state"):
        tree_kwargs["random_state"] = seed
    scf.tl.tree(adata_traj, **tree_kwargs)

    sc.pl.umap(
        adata_traj,
        color=celltype,
        legend_loc="right margin",
        frameon=False,
        show=False,
    )
    plt.savefig(
        plotdir / f"umap_{trajectory_name}.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()

    sc.pl.umap(
        adata_traj,
        color=cluster_field,
        legend_loc="right margin",
        frameon=False,
        show=False,
    )
    plt.savefig(
        plotdir / f"umap_{trajectory_name}_cluster.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()

    graph_kwargs = {"basis": "umap"}
    if _supports_kwarg(scf.pl.graph, "show"):
        graph_kwargs["show"] = False
    scf.pl.graph(adata_traj, **graph_kwargs)
    plt.savefig(
        plotdir / f"umap_{trajectory_name}_tree.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()

    adata_traj.obs["root_cells"] = (
        adata_traj.obs[cluster_field].astype(str).isin([str(root)])
    )
    if int(adata_traj.obs["root_cells"].sum()) == 0:
        raise ValueError(
            f"Root cluster '{root}' matched 0 cells in '{cluster_field}'."
        )

    scf.tl.root(adata_traj, "root_cells")
    _ensure_scfates_epg_edges_compat(adata_traj)

    pt_kwargs = {}
    if _supports_kwarg(scf.tl.pseudotime, "seed"):
        pt_kwargs["seed"] = seed
    elif _supports_kwarg(scf.tl.pseudotime, "random_state"):
        pt_kwargs["random_state"] = seed
    scf.tl.pseudotime(adata_traj, **pt_kwargs)

    sc.pl.umap(
        adata_traj,
        color="t",
        cmap="viridis",
        show=False,
    )
    plt.savefig(
        plotdir / f"umap_{trajectory_name}_pseudo.png",
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()
    return adata_traj


def synchronise_objects(adata_markers, adata_traj) -> None:
    """Copy UMAP embedding, pseudotime, and branch assignments from adata_traj to adata_markers."""
    adata_markers.obsm["X_umap"] = adata_traj.obsm["X_umap"]
    adata_markers.obs["t"] = adata_traj.obs["t"]
    adata_markers.obs["seg"] = adata_traj.obs["seg"]
    for optional_col in ("edge", "milestones"):
        if optional_col in adata_traj.obs:
            adata_markers.obs[optional_col] = adata_traj.obs[optional_col]


def run_gam(
    adata_markers,
    tf_list: list[str] | None = None,
    sample_col: str = "sample",
    gam_mode: str = "auto",
    n_bins: int = 20,
    gridsearch: bool = True,
) -> "pd.DataFrame":
    """Fit penalized spline GAMs over pseudotime and extract the spline term p-value."""
    import numpy as np
    import pandas as pd
    from statsmodels.stats.multitest import multipletests

    if tf_list is not None:
        tf_candidates = list(dict.fromkeys(str(t) for t in tf_list))
    elif "marker_tfs" in adata_markers.uns:
        tf_candidates = (
            adata_markers.uns["marker_tfs"]["names"]
            .dropna()
            .astype(str)
            .drop_duplicates()
            .tolist()
        )
    else:
        tf_candidates = []

    present_tfs = [tf for tf in tf_candidates if tf in adata_markers.var_names]
    if not present_tfs or "t" not in adata_markers.obs:
        return pd.DataFrame(columns=GAM_COLUMNS)

    t_all = pd.to_numeric(adata_markers.obs["t"], errors="coerce").to_numpy(dtype=float)
    valid_mask = np.isfinite(t_all)
    if int(valid_mask.sum()) < 8:
        warnings.warn(
            f"Only {int(valid_mask.sum())} cells have finite pseudotime; skipping GAM.",
            RuntimeWarning,
            stacklevel=2,
        )
        return pd.DataFrame(columns=GAM_COLUMNS)

    t_valid = t_all[valid_mask]
    X_sub = adata_markers[valid_mask, present_tfs].X
    X_mat = X_sub.toarray() if hasattr(X_sub, "toarray") else np.asarray(X_sub)
    X_mat = np.asarray(X_mat, dtype=np.float64)

    has_samples = sample_col in adata_markers.obs
    samples_valid = (
        adata_markers.obs.loc[valid_mask, sample_col].astype(str).to_numpy()
        if has_samples
        else None
    )
    n_samples = int(np.unique(samples_valid).size) if samples_valid is not None else 0

    mode_used = "single_cell"
    use_bins = False
    if gam_mode in ("auto", "pseudobulk_bins") and has_samples and n_samples >= 2:
        actual_bins = min(int(n_bins), max(5, int(valid_mask.sum() // max(5, n_samples))))
        try:
            bins = pd.qcut(t_valid, q=actual_bins, labels=False, duplicates="drop")
        except ValueError:
            bins = None
        if bins is not None and pd.Series(bins).nunique() >= 5:
            pb_grouper = [samples_valid, bins]
            t_pb = pd.Series(t_valid).groupby(pb_grouper).mean().to_numpy(dtype=float)
            y_pb_df = (
                pd.DataFrame(X_mat, columns=present_tfs)
                .groupby(pb_grouper)
                .mean()
            )
            pb_samples = y_pb_df.index.get_level_values(0).to_numpy()
            if len(t_pb) >= max(10, n_samples + 5) and np.unique(t_pb).size >= 5:
                sample_codes = pd.Categorical(pb_samples).codes
                X_design = np.column_stack([t_pb, sample_codes])
                Y_fit = y_pb_df.to_numpy(dtype=np.float64)
                mode_used = "pseudobulk_bins"
                use_bins = True

    if not use_bins:
        if has_samples and n_samples >= 2:
            sample_codes = pd.Categorical(samples_valid).codes
            X_design = np.column_stack([t_valid, sample_codes])
            mode_used = "single_cell_sample_adjusted"
        else:
            X_design = t_valid.reshape(-1, 1)
            mode_used = "single_cell"
        Y_fit = X_mat

    n_unique_t = int(np.unique(X_design[:, 0]).size)
    if n_unique_t < 4:
        return pd.DataFrame(columns=GAM_COLUMNS)
    n_splines = int(min(10, max(4, n_unique_t - 1)))
    has_sample_term = X_design.shape[1] == 2

    from pygam import LinearGAM, f, s

    results = []
    failed_tfs = []
    lam_grid = np.logspace(-2, 3, 9)
    lams = [lam_grid, np.array([1e-2])] if has_sample_term else lam_grid

    for j, tf in enumerate(present_tfs):
        y_vec = Y_fit[:, j]
        if not np.all(np.isfinite(y_vec)) or float(np.var(y_vec)) < 1e-6:
            continue
        terms = s(0, n_splines=n_splines) + f(1) if has_sample_term else s(0, n_splines=n_splines)
        gam = LinearGAM(terms, max_iter=200)
        try:
            if gridsearch:
                try:
                    gam.gridsearch(X_design, y_vec, lam=lams, progress=False)
                except Exception:
                    gam = LinearGAM(terms, max_iter=200).fit(X_design, y_vec)
            else:
                gam.fit(X_design, y_vec)

            spline_idx = next(
                i
                for i, term in enumerate(gam.terms)
                if not getattr(term, "isintercept", False)
            )
            p_val = float(np.clip(gam.statistics_["p_values"][spline_idx], 0.0, 1.0))
            edof_terms = gam.statistics_.get("edof_per_term")
            edof = (
                float(edof_terms[spline_idx])
                if edof_terms is not None and len(edof_terms) > spline_idx
                else float(gam.statistics_.get("edof", np.nan))
            )
            explained_dev = float(
                gam.statistics_.get("pseudo_r2", {}).get("explained_deviance", np.nan)
            )
            results.append(
                {
                    "TF": tf,
                    "explained_deviance": explained_dev,
                    "edof": edof,
                    "p": p_val,
                    "gam_mode": mode_used,
                }
            )
        except Exception as exc:
            failed_tfs.append((tf, str(exc)))

    if failed_tfs:
        warnings.warn(
            f"GAM fitting failed for {len(failed_tfs)} TF(s) (first: {failed_tfs[0][0]}: {failed_tfs[0][1]}).",
            RuntimeWarning,
            stacklevel=2,
        )

    if not results:
        return pd.DataFrame(columns=GAM_COLUMNS)

    tf_gam = pd.DataFrame(results)
    tf_gam["fdr"] = multipletests(tf_gam["p"].to_numpy(dtype=float), method="fdr_bh")[1]
    tf_gam = tf_gam[GAM_COLUMNS].sort_values(
        ["fdr", "explained_deviance"],
        ascending=[True, False],
    )
    return tf_gam.reset_index(drop=True)


def compute_leave_one_out_specificity(ct_means: "pd.DataFrame") -> "pd.DataFrame":
    """Compute vectorized leave-one-out cell-type specificity scores."""
    import pandas as pd

    means = ct_means.astype(float)
    n_groups = len(means)
    if n_groups <= 1:
        return pd.DataFrame(0.0, index=means.index, columns=means.columns, dtype=float)
    return (n_groups * means - means.sum(axis=0)) / float(n_groups - 1)


def compute_ulm_group_summary(
    pbs,
    celltype: str,
    fdr_threshold: float = 0.05,
) -> tuple["pd.DataFrame", "pd.DataFrame", "pd.DataFrame"]:
    """Aggregate sample-level ULM TF activities per cell type via Stouffer's Z-method."""
    import numpy as np
    import pandas as pd
    from scipy import stats
    from statsmodels.stats.multitest import multipletests

    score_df = pbs.obsm["score_ulm"].astype(float).copy()
    group_series = pd.Series(
        pbs.obs[celltype].astype(str).to_numpy(),
        index=pbs.obs_names,
        name="group",
    )

    if "pval_ulm" in pbs.obsm:
        pval_df = pbs.obsm["pval_ulm"].astype(float).copy()
    elif pbs.n_vars > 2:
        t_vals = score_df.to_numpy(dtype=np.float64)
        p_arr = 2.0 * stats.t.sf(np.abs(t_vals), df=max(1, pbs.n_vars - 2))
        pval_df = pd.DataFrame(p_arr, index=score_df.index, columns=score_df.columns)
    elif "padj_ulm" in pbs.obsm:
        pval_df = pbs.obsm["padj_ulm"].astype(float).copy()
    else:
        pval_df = pd.DataFrame(1.0, index=score_df.index, columns=score_df.columns)

    padj_df = (
        pbs.obsm["padj_ulm"].astype(float).copy()
        if "padj_ulm" in pbs.obsm
        else None
    )

    ct_means = score_df.groupby(group_series, observed=True).mean().astype(float)
    specificity = compute_leave_one_out_specificity(ct_means)

    weights_all = (
        np.sqrt(
            np.maximum(
                pd.to_numeric(pbs.obs["psbulk_n_cells"], errors="coerce")
                .fillna(1.0)
                .to_numpy(dtype=np.float64),
                1.0,
            )
        )
        if "psbulk_n_cells" in pbs.obs.columns
        else np.ones(pbs.n_obs, dtype=np.float64)
    )

    tfs = score_df.columns.astype(str).to_numpy()
    frames = []
    for grp in ct_means.index.astype(str):
        mask = group_series.to_numpy() == grp
        n_rep = int(mask.sum())
        sub_scores = score_df.iloc[mask].to_numpy(dtype=np.float64)
        sub_pvals = np.clip(pval_df.iloc[mask].to_numpy(dtype=np.float64), 1e-300, 1.0)
        mean_scores = sub_scores.mean(axis=0)

        if n_rep == 1 and padj_df is not None:
            p_grp = sub_pvals[0]
            fdr_grp = padj_df.iloc[mask].to_numpy(dtype=np.float64)[0]
        else:
            w = weights_all[mask].reshape(-1, 1)
            z_sub = np.sign(sub_scores) * stats.norm.isf(sub_pvals / 2.0)
            denom = np.sqrt(np.sum(w ** 2))
            z_comb = (w * z_sub).sum(axis=0) / denom if denom > 0 else z_sub.mean(axis=0)
            p_grp = np.clip(2.0 * stats.norm.sf(np.abs(z_comb)), 0.0, 1.0)
            fdr_grp = multipletests(p_grp, method="fdr_bh")[1]

        spec_vals = specificity.loc[grp].to_numpy(dtype=np.float64)
        frames.append(
            pd.DataFrame(
                {
                    "group": grp,
                    "gene": tfs,
                    "ulm_score": mean_scores,
                    "ulm_p": p_grp,
                    "ulm_fdr": fdr_grp,
                    "ulm_specificity": spec_vals,
                    "ulm_sig": (fdr_grp < fdr_threshold) & (mean_scores > 0.0),
                    "ulm_repressed_sig": (fdr_grp < fdr_threshold) & (mean_scores < 0.0),
                    "ulm_n_samples": n_rep,
                }
            )
        )

    ulm_long = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=[
            "group",
            "gene",
            "ulm_score",
            "ulm_p",
            "ulm_fdr",
            "ulm_specificity",
            "ulm_sig",
            "ulm_repressed_sig",
            "ulm_n_samples",
        ]
    )
    return ulm_long, ct_means, specificity


def build_integrated_summary(
    markers: "pd.DataFrame",
    tf_gam: "pd.DataFrame",
    assoc: "pd.DataFrame",
    ulm_long: "pd.DataFrame",
    net: "pd.DataFrame",
    expressed_genes: set[str] | list[str],
    tf_list: list[str],
    fdr_threshold: float = 0.05,
) -> "pd.DataFrame":
    """Integrate marker DE, GAM, scFates association, and sample-aggregated ULM evidence."""
    import numpy as np
    import pandas as pd

    markers_renamed = markers.rename(
        columns={
            "names": "gene",
            "scores": "marker_score",
            "logfoldchanges": "marker_logFC",
            "pvals": "marker_p",
            "pvals_adj": "marker_fdr",
        }
    ).copy()
    markers_renamed["group"] = markers_renamed["group"].astype(str)

    if tf_gam is not None and not tf_gam.empty:
        gam_df = tf_gam.rename(
            columns={
                "TF": "gene",
                "explained_deviance": "gam_explained_deviance",
                "edof": "gam_edof",
                "p": "gam_p",
                "fdr": "gam_fdr",
            }
        ).copy()
    else:
        gam_df = pd.DataFrame(
            columns=["gene", "gam_explained_deviance", "gam_edof", "gam_p", "gam_fdr", "gam_mode"]
        )

    if ulm_long is not None and not ulm_long.empty:
        if ulm_long.duplicated(subset=["group", "gene"]).any():
            raise ValueError("ulm_long must have at most one row per (group, gene).")

    summary = (
        markers_renamed
        .merge(gam_df, on="gene", how="left")
        .merge(assoc, on="gene", how="left")
        .merge(ulm_long, on=["group", "gene"], how="left")
    )

    expressed_set = set(map(str, expressed_genes))
    reg_total = (
        net.groupby("source")
        .size()
        .rename("regulon_size_total")
        .reset_index()
        .rename(columns={"source": "gene"})
    )
    reg_expr = (
        net.loc[net["target"].isin(expressed_set)]
        .groupby("source")
        .size()
        .rename("regulon_size")
        .reset_index()
        .rename(columns={"source": "gene"})
    )

    summary = summary.merge(reg_total, on="gene", how="left").merge(
        reg_expr, on="gene", how="left"
    )
    summary["regulon_size_total"] = summary["regulon_size_total"].fillna(0).astype(int)
    summary["regulon_size"] = summary["regulon_size"].fillna(0).astype(int)

    tf_universe = set(map(str, tf_list)) | set(net["source"].astype(str).unique())
    summary["is_tf"] = summary["gene"].astype(str).isin(tf_universe)

    summary["expr_tested"] = summary["marker_fdr"].notna()
    summary["gam_tested"] = summary["gam_fdr"].notna()
    summary["scfates_tested"] = summary["scfates_fdr"].notna()
    summary["ulm_tested"] = summary["ulm_fdr"].notna()

    summary["expr_sig"] = (
        summary["expr_tested"]
        & (summary["marker_fdr"] < fdr_threshold)
        & (summary["marker_logFC"] > 0)
    )
    summary["gam_sig"] = summary["gam_tested"] & (summary["gam_fdr"] < fdr_threshold)
    scf_sig_arr = (
        summary["scfates_sig"].astype("boolean").fillna(False).to_numpy(dtype=bool)
    )
    ulm_sig_arr = (
        summary["ulm_sig"].astype("boolean").fillna(False).to_numpy(dtype=bool)
    )
    summary["scfates_sig"] = summary["scfates_tested"] & scf_sig_arr
    summary["ulm_sig"] = (
        summary["ulm_tested"]
        & ulm_sig_arr
        & (summary["ulm_score"].astype(float).fillna(0.0) > 0.0)
    )

    summary["tests_available"] = (
        summary["expr_tested"].astype(int)
        + summary["gam_tested"].astype(int)
        + summary["scfates_tested"].astype(int)
        + summary["ulm_tested"].astype(int)
    )
    summary["tests_significant"] = (
        summary["expr_sig"].astype(int)
        + summary["gam_sig"].astype(int)
        + summary["scfates_sig"].astype(int)
        + summary["ulm_sig"].astype(int)
    )

    denom = summary["tests_available"].replace(0, np.nan)
    summary["support_fraction"] = (summary["tests_significant"] / denom).fillna(0.0)

    summary["evidence_level"] = np.select(
        [
            summary["support_fraction"] >= 1.0,
            summary["support_fraction"] >= 0.75,
            summary["support_fraction"] >= 0.5,
        ],
        ["Very High", "High", "Moderate"],
        default="Low",
    )

    e_code = np.where(summary["expr_sig"], "E", np.where(summary["expr_tested"], "-", "."))
    g_code = np.where(summary["gam_sig"], "G", np.where(summary["gam_tested"], "-", "."))
    s_code = np.where(summary["scfates_sig"], "S", np.where(summary["scfates_tested"], "-", "."))
    u_code = np.where(summary["ulm_sig"], "U", np.where(summary["ulm_tested"], "-", "."))
    summary["evidence_pattern"] = (
        pd.Series(e_code, index=summary.index)
        + pd.Series(g_code, index=summary.index)
        + pd.Series(s_code, index=summary.index)
        + pd.Series(u_code, index=summary.index)
    )
    return summary


def compute_activated_targets(
    summary: "pd.DataFrame",
    net: "pd.DataFrame",
    fdr_threshold: float = 0.05,
) -> tuple["pd.DataFrame", dict[str, list[str]]]:
    """Identify sign-concordant activated (weight > 0) and repressed (weight < 0) TF targets."""
    import numpy as np
    import pandas as pd

    pos_targets_by_tf = {
        tf: set(df["target"].astype(str))
        for tf, df in net.loc[net["weight"] > 0].groupby("source")
    }
    neg_targets_by_tf = {
        tf: set(df["target"].astype(str))
        for tf, df in net.loc[net["weight"] < 0].groupby("source")
    }

    up_markers = {
        str(grp): set(
            df.loc[
                (df["marker_logFC"] > 0) & (df["marker_fdr"] < fdr_threshold),
                "gene",
            ].astype(str)
        )
        for grp, df in summary.groupby("group", observed=True)
    }
    down_markers = {
        str(grp): set(
            df.loc[
                (df["marker_logFC"] < 0) & (df["marker_fdr"] < fdr_threshold),
                "gene",
            ].astype(str)
        )
        for grp, df in summary.groupby("group", observed=True)
    }

    activated_tfs = summary.loc[
        summary["ulm_tested"]
        & summary["ulm_sig"]
        & (summary["ulm_specificity"].fillna(0.0) > 0.0)
    ].copy()

    rows = []
    group_active_targets: dict[str, set[str]] = {}
    for _, row in activated_tfs.iterrows():
        grp = str(row["group"])
        tf = str(row["gene"])
        pos_targets = pos_targets_by_tf.get(tf, set())
        neg_targets = neg_targets_by_tf.get(tf, set())

        active_targets = sorted(pos_targets & up_markers.get(grp, set()))
        repressed_targets = sorted(neg_targets & down_markers.get(grp, set()))

        n_activating = len(pos_targets)
        target_fraction = (
            len(active_targets) / float(n_activating) if n_activating > 0 else np.nan
        )
        target_score = (
            len(active_targets) * (len(active_targets) / float(n_activating))
            if n_activating > 0
            else 0.0
        )

        group_active_targets.setdefault(grp, set()).update(active_targets)

        rec = row.to_dict()
        rec.update(
            {
                "n_dorothea_activating_targets": n_activating,
                "n_dorothea_inhibitory_targets": len(neg_targets),
                "n_active_targets": len(active_targets),
                "active_targets": "; ".join(active_targets),
                "n_repressed_targets": len(repressed_targets),
                "repressed_targets": "; ".join(repressed_targets),
                "target_fraction": target_fraction,
                "target_score": target_score,
            }
        )
        rows.append(rec)

    extra_cols = [
        "n_dorothea_activating_targets",
        "n_dorothea_inhibitory_targets",
        "n_active_targets",
        "active_targets",
        "n_repressed_targets",
        "repressed_targets",
        "target_fraction",
        "target_score",
    ]
    if not rows:
        empty_cols = list(summary.columns) + extra_cols
        return pd.DataFrame(columns=empty_cols), {}

    activated_tf_summary = pd.DataFrame(rows)
    sorted_targets = {grp: sorted(tgs) for grp, tgs in group_active_targets.items()}
    return activated_tf_summary, sorted_targets


def compute_tf_peak_times(adata_markers, genes: list[str]) -> list[str]:
    """Order TFs by branch-aware weighted peak pseudotime with NaN-safe deterministic sorting."""
    import numpy as np
    import pandas as pd

    present = [g for g in genes if g in adata_markers.var_names]
    if not present or "t" not in adata_markers.obs:
        return present

    t_all = pd.to_numeric(adata_markers.obs["t"], errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(t_all)
    if not valid.any():
        return present

    t_valid = t_all[valid]
    X_sub = adata_markers[valid, present].X
    X_dense = X_sub.toarray() if hasattr(X_sub, "toarray") else np.asarray(X_sub)
    X_pos = np.maximum(np.asarray(X_dense, dtype=np.float64), 0.0)

    has_seg = (
        "seg" in adata_markers.obs
        and adata_markers.obs.loc[valid, "seg"].dropna().nunique() > 1
    )
    segs = (
        adata_markers.obs.loc[valid, "seg"].astype(str).to_numpy()
        if has_seg
        else None
    )
    unique_segs = np.unique(segs) if segs is not None else None

    tf_peak_time: dict[str, float] = {}
    if not has_seg:
        sums = X_pos.sum(axis=0)
        weighted = X_pos.T @ t_valid
        for j, tf in enumerate(present):
            tf_peak_time[tf] = (
                float(weighted[j] / sums[j]) if sums[j] > 0 else float("nan")
            )
    else:
        for j, tf in enumerate(present):
            expr = X_pos[:, j]
            if expr.sum() <= 0:
                tf_peak_time[tf] = float("nan")
                continue
            seg_means = [
                float(expr[segs == sg].mean()) if (segs == sg).any() else -1.0
                for sg in unique_segs
            ]
            best_seg = unique_segs[int(np.argmax(seg_means))]
            seg_mask = segs == best_seg
            seg_expr = expr[seg_mask]
            if seg_expr.sum() > 0:
                tf_peak_time[tf] = float(np.average(t_valid[seg_mask], weights=seg_expr))
            else:
                tf_peak_time[tf] = float(np.average(t_valid, weights=expr))

    ordered = sorted(
        tf_peak_time.items(),
        key=lambda kv: (np.isnan(kv[1]), 0.0 if np.isnan(kv[1]) else kv[1], kv[0]),
    )
    return [tf for tf, _ in ordered]


def _save_ulm_clustermap(
    ct_means: "pd.DataFrame",
    ordered_celltypes: list[str],
    top_genes: list[str],
    outpath: Path,
) -> bool:
    """Plot and save a ULM TF-activity clustermap while guarding small/constant inputs."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    rows = [ct for ct in ordered_celltypes if ct in ct_means.index]
    cols = [g for g in top_genes if g in ct_means.columns]
    if len(rows) < 2 or len(cols) < 1:
        print(f"Skipping ULM clustermap ({len(rows)} cell types, {len(cols)} TFs).")
        return False

    mat = ct_means.loc[rows, cols].astype(float)
    z_score = 1 if (len(cols) >= 2 and (mat.std(axis=1) > 1e-12).all()) else None
    grid = sns.clustermap(
        mat,
        cmap="RdBu_r",
        center=0,
        z_score=z_score,
        row_cluster=False,
        col_cluster=len(cols) >= 2,
    )
    grid.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(grid.fig)
    return True


def run_pathway_enrichment(
    group_active_targets: dict[str, list[str]],
    background_genes: list[str] | set[str],
    table_dir: Path,
    plot_dir: Path,
    trajectory_name: str,
    organism: str = "human",
    gene_sets: list[str] | None = None,
    fdr_threshold: float = 0.05,
    min_targets: int = 10,
) -> tuple[list[str], list[str], list[str]]:
    """Run background-adjusted Over-Representation Analysis (ORA) via gseapy.enrichr."""
    import gseapy as gp
    import matplotlib.pyplot as plt
    import pandas as pd

    table_dir = Path(table_dir)
    plot_dir = Path(plot_dir)
    table_dir.mkdir(parents=True, exist_ok=True)
    plot_dir.mkdir(parents=True, exist_ok=True)

    libraries = list(gene_sets or DEFAULT_GENE_SETS)
    background_list = sorted(set(map(str, background_genes)))

    saved_tables: list[str] = []
    saved_plots: list[str] = []
    warnings_list: list[str] = []

    for group, targets in group_active_targets.items():
        active_targets = sorted(set(map(str, targets)))
        if len(active_targets) < min_targets:
            print(
                f"Skipping ORA for {group}: only {len(active_targets)} "
                f"sign-concordant targets (min={min_targets})."
            )
            continue

        print(f"Running ORA for {group}: {len(active_targets)} active targets")
        try:
            enr_kwargs = {
                "gene_list": active_targets,
                "gene_sets": libraries,
                "organism": organism,
                "outdir": None,
            }
            if _supports_kwarg(gp.enrichr, "background"):
                enr_kwargs["background"] = background_list
            enr = gp.enrichr(**enr_kwargs)
            results = enr.results.sort_values("Adjusted P-value").copy()
            sig_results = results.loc[
                results["Adjusted P-value"] < fdr_threshold
            ].copy()

            grp_tag = safe_filename(group)
            excel_path = table_dir / f"{trajectory_name}_{grp_tag}_ora.xlsx"
            with pd.ExcelWriter(excel_path, engine="openpyxl") as writer:
                sig_results.to_excel(writer, sheet_name="significant", index=False)
                results.to_excel(writer, sheet_name="all_terms", index=False)
            saved_tables.append(str(excel_path))

            if not sig_results.empty:
                dot_kwargs = {
                    "column": "Adjusted P-value",
                    "top_term": 15,
                    "title": f"Activated programmes in {group}",
                }
                if _supports_kwarg(gp.dotplot, "show_ring"):
                    dot_kwargs["show_ring"] = False
                ax = gp.dotplot(sig_results, **dot_kwargs)
                fig = ax.figure if hasattr(ax, "figure") else plt.gcf()
                plot_path = plot_dir / f"{trajectory_name}_{grp_tag}_ora_dotplot.png"
                fig.savefig(plot_path, dpi=300, bbox_inches="tight")
                plt.close(fig)
                saved_plots.append(str(plot_path))
        except Exception as exc:
            msg = f"ORA enrichment failed for {group}: {exc}"
            print(msg)
            warnings_list.append(msg)

    return saved_tables, saved_plots, warnings_list


def add_trajectory_arguments(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    """Register CLI arguments for the trajectory/pseudotime analysis subcommand."""
    parser.add_argument(
        "--project_dir",
        required=True,
        help="Root Scribble project directory",
    )
    parser.add_argument(
        "--input",
        required=True,
        help="Annotated refined atlas AnnData (.h5ad) file",
    )
    parser.add_argument(
        "--clusters",
        nargs="+",
        required=True,
        help="Ordered cluster labels defining the lineage",
    )
    parser.add_argument(
        "--cluster_field",
        default="auto",
        help="Column in adata.obs containing --clusters (default: auto-detect)",
    )
    parser.add_argument(
        "--root",
        default=None,
        help="Root cluster label (defaults to first entry in --clusters)",
    )
    parser.add_argument(
        "--celltype",
        default="cell_type_minor",
        help="Column in adata.obs containing cell-type labels",
    )
    parser.add_argument(
        "--batch",
        default="sample",
        help="Batch column used for Harmony integration when > 1 batch exists",
    )
    parser.add_argument(
        "--sample_col",
        default="sample",
        help="Sample/donor column used for pseudobulk replicate aggregation",
    )
    parser.add_argument(
        "--theta",
        type=float,
        default=2.0,
        help="Harmony diversity clustering penalty (default: 2.0)",
    )
    parser.add_argument(
        "--hvgs",
        type=int,
        default=3000,
        help="Number of highly variable genes for PCA (default: 3000)",
    )
    parser.add_argument(
        "--npcs",
        type=int,
        default=50,
        help="Number of principal components to compute (default: 50)",
    )
    parser.add_argument(
        "--neighbours",
        type=int,
        default=20,
        help="Number of nearest neighbours for graph/UMAP construction (default: 20)",
    )
    parser.add_argument(
        "--nodes",
        type=int,
        default=10,
        help="Number of principal graph nodes for ElPiGraph (default: 10)",
    )
    parser.add_argument(
        "--min_cells_per_gene",
        type=int,
        default=3,
        help="Minimum expressing cells in lineage to retain a gene (default: 3)",
    )
    parser.add_argument(
        "--min_pseudobulk_cells",
        type=int,
        default=10,
        help="Minimum cells required to retain a (sample, celltype) pseudobulk (default: 10)",
    )
    parser.add_argument(
        "--min_pseudobulk_counts",
        type=float,
        default=1000.0,
        help="Minimum total counts required to retain a pseudobulk profile (default: 1000)",
    )
    parser.add_argument(
        "--tf_list",
        default=None,
        help="Optional single-column TF gene list file (defaults to DoRothEA sources)",
    )
    parser.add_argument(
        "--organism",
        default="human",
        help="Organism for DoRothEA regulons and ORA enrichment (default: human)",
    )
    parser.add_argument(
        "--dorothea_cache",
        default=None,
        help="Optional local CSV/TSV cache path for DoRothEA interactions",
    )
    parser.add_argument(
        "--association",
        action="store_true",
        help="Run scFates association, GAM spline fitting, ULM integration, and ORA",
    )
    parser.add_argument(
        "--n_jobs",
        type=int,
        default=1,
        help="Number of parallel jobs for scFates test_association (default: 1)",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=0,
        help="Random seed for PCA, Harmony, UMAP, and scFates tree inference (default: 0)",
    )
    parser.add_argument(
        "--fdr_threshold",
        type=float,
        default=0.05,
        help="Benjamini-Hochberg FDR significance threshold (default: 0.05)",
    )
    parser.add_argument(
        "--de_mode",
        choices=["auto", "pseudobulk", "single_cell"],
        default="auto",
        help="Marker DE strategy: pseudobulk replicates when available or single-cell fallback",
    )
    parser.add_argument(
        "--gam_mode",
        choices=["auto", "pseudobulk_bins", "single_cell"],
        default="auto",
        help="GAM modeling unit: sample-binned pseudotime profiles or cell-level with sample term",
    )
    parser.add_argument(
        "--gene_sets",
        nargs="+",
        default=None,
        help="Enrichr gene-set libraries for ORA (default: GO_Biological_Process_2026 Reactome_Pathways_2024)",
    )
    parser.add_argument(
        "--skip_ora",
        action="store_true",
        help="Skip online Enrichr Over-Representation Analysis",
    )
    parser.add_argument(
        "--manifest",
        default=None,
        help="Load parameters from a previous Scribble JSON manifest",
    )
    return parser


def build_parser() -> argparse.ArgumentParser:
    """Create a standalone CLI parser for direct module invocation."""
    parser = argparse.ArgumentParser(
        prog="scribble-trajectory",
        description="Infer lineage trajectories, pseudotime, and TF regulator programmes.",
    )
    return add_trajectory_arguments(parser)


def run_trajectory(args) -> dict[str, object]:
    """Execute the full trajectory inference and regulator integration pipeline."""
    _configure_r_home_if_needed()

    import decoupler as dc
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import scFates as scf
    from scribble.import_data import setup_environment
    from scribble.utils import write_run_manifest

    seed = int(getattr(args, "seed", 0))
    theta = float(getattr(args, "theta", 2.0))
    sample_col = getattr(args, "sample_col", "sample")
    cluster_field_arg = getattr(args, "cluster_field", "auto")
    organism = getattr(args, "organism", "human")
    dorothea_cache = getattr(args, "dorothea_cache", None)
    min_cells_per_gene = int(getattr(args, "min_cells_per_gene", 3))
    min_pb_cells = int(getattr(args, "min_pseudobulk_cells", 10))
    min_pb_counts = float(getattr(args, "min_pseudobulk_counts", 1000.0))
    fdr_threshold = float(getattr(args, "fdr_threshold", 0.05))
    de_mode = getattr(args, "de_mode", "auto")
    gam_mode = getattr(args, "gam_mode", "auto")
    gene_sets = getattr(args, "gene_sets", None)
    skip_ora = bool(getattr(args, "skip_ora", False))

    project_dir = Path(args.project_dir)
    adata_dir = project_dir / "scribble/adata"
    table_dir = project_dir / "scribble/tables/trajectory"
    plot_dir = project_dir / "scribble/plots/trajectory"
    manifest_dir = project_dir / "scribble/manifests"

    for directory in (adata_dir, table_dir, plot_dir, manifest_dir):
        directory.mkdir(parents=True, exist_ok=True)

    setup_environment(sc, np, random, plot_dir)
    np.random.seed(seed)
    random.seed(seed)

    clusters = [str(x) for x in args.clusters]
    trajectory_name = safe_filename("_".join(clusters))
    root = str(args.root) if args.root is not None else clusters[0]

    print("Loading AnnData")
    input_file = Path(args.input)
    adata = sc.read(input_file)

    cluster_field = resolve_cluster_field(adata, clusters, cluster_field_arg)
    print(f"Building lineage: {trajectory_name} (field='{cluster_field}')")

    adata_lineage = build_lineage(adata, clusters, cluster_field=cluster_field)
    validate_lineage_inputs(
        adata_lineage=adata_lineage,
        clusters=clusters,
        root=root,
        cluster_field=cluster_field,
        celltype=args.celltype,
        batch=args.batch,
        sample_col=sample_col,
        neighbours=args.neighbours,
        nodes=args.nodes,
    )

    adata_lineage = _restore_lineage_counts(adata_lineage)
    adata_lineage.layers["counts"] = adata_lineage.X.copy()

    print("Loading DoRothEA regulons and TF list")
    net = load_dorothea(organism=organism, cache_file=dorothea_cache)
    tf_list = load_tf_list(args.tf_list, net=net, var_names=adata_lineage.var_names)

    print("Building pseudobulk dataset")
    pbs = build_pseudobulk(
        adata_lineage,
        groupby=args.celltype,
        sample_col=sample_col,
        min_cells=min_pb_cells,
        min_counts=min_pb_counts,
    )

    print("Building marker dataset")
    adata_markers = build_marker_dataset(
        adata_lineage,
        celltype=args.celltype,
        tf_list=tf_list,
        pbs=pbs,
        de_mode=de_mode,
    )

    print("Inferring TF activity via ULM")
    dc.mt.ulm(data=pbs, net=net, tmin=5, verbose=True)

    adata_traj = build_trajectory_dataset(
        adata_lineage,
        hvgs=args.hvgs,
        npcs=args.npcs,
        batch=args.batch,
        tf_list=tf_list,
        min_cells_per_gene=min_cells_per_gene,
        seed=seed,
    )

    representation = run_harmony_if_required(
        adata_traj,
        batch=args.batch,
        theta=theta,
        seed=seed,
    )

    print("Inferring trajectory")
    adata_traj = infer_trajectory(
        adata_traj=adata_traj,
        representation=representation,
        root=root,
        neighbours=args.neighbours,
        nodes=args.nodes,
        celltype=args.celltype,
        plotdir=plot_dir,
        trajectory_name=trajectory_name,
        cluster_field=cluster_field,
        seed=seed,
    )

    synchronise_objects(adata_markers, adata_traj)

    markers_h5ad = adata_dir / f"{trajectory_name}_markers.h5ad"
    traj_h5ad = adata_dir / f"{trajectory_name}_trajectory.h5ad"
    pbs_h5ad = adata_dir / f"{trajectory_name}_pseudobulk.h5ad"

    print("Writing initial AnnData outputs")
    _write_h5ad_safe(adata_markers, markers_h5ad)
    _write_h5ad_safe(adata_traj, traj_h5ad)
    _write_h5ad_safe(pbs, pbs_h5ad)

    outputs: dict[str, object] = {
        "markers_h5ad": str(markers_h5ad),
        "trajectory_h5ad": str(traj_h5ad),
        "pseudobulk_h5ad": str(pbs_h5ad),
        "tables": [],
        "plots": [
            str(plot_dir / f"umap_{trajectory_name}.png"),
            str(plot_dir / f"umap_{trajectory_name}_cluster.png"),
            str(plot_dir / f"umap_{trajectory_name}_tree.png"),
            str(plot_dir / f"umap_{trajectory_name}_pseudo.png"),
        ],
        "warnings": [],
    }

    if args.association:
        print("Running trajectory association analysis on unscaled log-normalized counts")
        scf.tl.test_association(adata_traj, n_jobs=args.n_jobs)
        _write_h5ad_safe(adata_traj, traj_h5ad)

        print("Running GAM analysis: TF expression ~ spline(t)")
        tf_gam = run_gam(
            adata_markers=adata_markers,
            tf_list=tf_list,
            sample_col=sample_col,
            gam_mode=gam_mode,
        )
        adata_markers.uns["tf_gam"] = tf_gam
        _write_h5ad_safe(adata_markers, markers_h5ad)

        markers_df = adata_markers.uns["markers_df"]
        marker_tfs = adata_markers.uns["marker_tfs"]

        tf_summary = marker_tfs[
            ["group", "names", "scores", "logfoldchanges", "pvals", "pvals_adj"]
        ].merge(
            tf_gam,
            left_on="names",
            right_on="TF",
            how="left",
        )

        # 1. Deduplicated lineage-wide trajectory TFs
        traj_tfs_path = table_dir / f"{trajectory_name}_trajectory_tfs.xlsx"
        traj_tfs_df = (
            tf_gam.loc[tf_gam["fdr"] < fdr_threshold]
            .sort_values(["fdr", "explained_deviance"], ascending=[True, False])
            .copy()
        )
        traj_tfs_df.to_excel(traj_tfs_path, index=False)
        outputs["tables"].append(str(traj_tfs_path))

        # 2. Significant upregulated branch marker TFs per group
        branch_tfs = tf_summary.loc[
            (tf_summary["logfoldchanges"] > 0)
            & (tf_summary["pvals_adj"] < fdr_threshold)
        ].copy()
        branch_tfs_path = table_dir / f"{trajectory_name}_branch_tfs.xlsx"
        write_grouped_excel(
            branch_tfs,
            branch_tfs_path,
            group_col="group",
            sort_cols=["scores"],
            ascending=[False],
        )
        outputs["tables"].append(str(branch_tfs_path))

        # 3. TFs that are significant branch markers AND trajectory-associated
        candidate_regulators = tf_summary.loc[
            (tf_summary["logfoldchanges"] > 0)
            & (tf_summary["pvals_adj"] < fdr_threshold)
            & (tf_summary["fdr"] < fdr_threshold)
        ].copy()
        cand_reg_path = table_dir / f"{trajectory_name}_candidate_regulators.xlsx"
        write_grouped_excel(
            candidate_regulators,
            cand_reg_path,
            group_col="group",
            sort_cols=["scores", "explained_deviance"],
            ascending=[False, False],
        )
        outputs["tables"].append(str(cand_reg_path))

        # Visualisation
        ordered_celltypes = (
            adata_markers.obs.groupby(args.celltype, observed=True)["t"]
            .median()
            .sort_values()
            .index.astype(str)
            .tolist()
        )

        top_markers = (
            markers_df.loc[
                (markers_df["logfoldchanges"] > 0)
                & (markers_df["pvals_adj"] < fdr_threshold)
            ]
            .sort_values(["group", "scores"], ascending=[True, False])
            .groupby("group", observed=True)
            .head(3)
        )
        genes = top_markers["names"].dropna().drop_duplicates().tolist()
        if genes:
            sc.pl.dotplot(
                adata_markers,
                var_names=genes,
                groupby=args.celltype,
                standard_scale="var",
                show=False,
            )
            p_path = plot_dir / f"dotp_{trajectory_name}_genes.png"
            plt.savefig(p_path, dpi=300, bbox_inches="tight")
            plt.close()
            outputs["plots"].append(str(p_path))

        top_tfs_plot = (
            marker_tfs.loc[
                (marker_tfs["logfoldchanges"] > 0)
                & (marker_tfs["pvals_adj"] < fdr_threshold)
            ]
            .sort_values(["group", "scores"], ascending=[True, False])
            .groupby("group", observed=True)
            .head(3)
        )
        tf_genes = top_tfs_plot["names"].dropna().drop_duplicates().tolist()
        if tf_genes:
            sc.pl.dotplot(
                adata_markers,
                var_names=tf_genes,
                groupby=args.celltype,
                standard_scale="var",
                show=False,
            )
            p_path = plot_dir / f"dotp_{trajectory_name}_TF_genes.png"
            plt.savefig(p_path, dpi=300, bbox_inches="tight")
            plt.close()
            outputs["plots"].append(str(p_path))

        # ULM aggregation & specificity
        ulm_long, ct_means, specificity = compute_ulm_group_summary(
            pbs,
            celltype=args.celltype,
            fdr_threshold=fdr_threshold,
        )

        top_activity_tfs = specificity.apply(
            lambda row: row.sort_values(ascending=False).head(3).index.tolist(),
            axis=1,
        )
        top_ulm_genes = sorted({tf for tfs in top_activity_tfs for tf in tfs})
        ulm_cpath = plot_dir / f"ulm_{trajectory_name}_TF_ct_means.png"
        if _save_ulm_clustermap(ct_means, ordered_celltypes, top_ulm_genes, ulm_cpath):
            outputs["plots"].append(str(ulm_cpath))

        # Branch-aware TF ordering & heatmaps
        top_cand_tfs = (
            candidate_regulators.sort_values("scores", ascending=False)
            .groupby("group", observed=True)
            .head(3)
        )
        cand_genes = top_cand_tfs["names"].dropna().unique().tolist()
        ordered_genes = compute_tf_peak_times(adata_markers, cand_genes)

        adata_markers.obs[args.celltype] = pd.Categorical(
            adata_markers.obs[args.celltype].astype(str),
            categories=ordered_celltypes,
            ordered=True,
        )

        if ordered_genes:
            sc.pl.matrixplot(
                adata_markers,
                var_names=ordered_genes,
                groupby=args.celltype,
                standard_scale="var",
                cmap="viridis",
                show=False,
            )
            h_path = plot_dir / f"hmap_{trajectory_name}_TFs.png"
            plt.savefig(h_path, dpi=300, bbox_inches="tight")
            plt.close()
            outputs["plots"].append(str(h_path))

            sc.pl.dotplot(
                adata_markers,
                var_names=ordered_genes,
                groupby=args.celltype,
                standard_scale="var",
                show=False,
            )
            d_path = plot_dir / f"dotp_{trajectory_name}_TFs.png"
            plt.savefig(d_path, dpi=300, bbox_inches="tight")
            plt.close()
            outputs["plots"].append(str(d_path))

        for group, df in top_cand_tfs.groupby("group", observed=True):
            grp_genes = df["names"].dropna().drop_duplicates().tolist()
            if not grp_genes:
                continue
            sc.pl.umap(
                adata_markers,
                color=grp_genes,
                cmap="Reds",
                colorbar_loc=None,
                ncols=3,
                title=grp_genes,
                show=False,
            )
            u_path = (
                plot_dir / f"umap_{trajectory_name}_{safe_filename(group)}_TFs.png"
            )
            plt.savefig(u_path, dpi=300, bbox_inches="tight")
            plt.close()
            outputs["plots"].append(str(u_path))

        # Integrated evidence summary
        assoc_cols = [c for c in ("A", "p_val", "fdr", "signi") if c in adata_traj.var]
        assoc = adata_traj.var[assoc_cols].copy() if assoc_cols else pd.DataFrame(
            index=adata_traj.var_names
        )
        assoc["gene"] = assoc.index.astype(str)
        assoc = assoc.rename(
            columns={
                "A": "scfates_A",
                "p_val": "scfates_p",
                "fdr": "scfates_fdr",
                "signi": "scfates_sig",
            }
        )
        for req_col, default_val in (
            ("scfates_A", np.nan),
            ("scfates_p", np.nan),
            ("scfates_fdr", np.nan),
            ("scfates_sig", False),
        ):
            if req_col not in assoc.columns:
                assoc[req_col] = default_val

        summary = build_integrated_summary(
            markers=markers_df,
            tf_gam=tf_gam,
            assoc=assoc,
            ulm_long=ulm_long,
            net=net,
            expressed_genes=adata_markers.var_names.tolist(),
            tf_list=tf_list,
            fdr_threshold=fdr_threshold,
        )

        top_scfates_tfs = (
            summary.loc[
                summary["scfates_tested"]
                & summary["scfates_sig"]
                & summary["is_tf"]
            ]
            .sort_values("scfates_A", ascending=False)
            .drop_duplicates("gene")
            .head(12)
        )
        scf_genes = top_scfates_tfs["gene"].tolist()
        if scf_genes:
            sc.pl.dotplot(
                adata_markers,
                var_names=scf_genes,
                groupby=args.celltype,
                standard_scale="var",
                show=False,
            )
            s_path = plot_dir / f"dotp_{trajectory_name}_scFates-genes.png"
            plt.savefig(s_path, dpi=300, bbox_inches="tight")
            plt.close()
            outputs["plots"].append(str(s_path))

        int_cand_path = table_dir / f"{trajectory_name}_integrated_candidate_regulators.xlsx"
        int_cand_df = summary.loc[
            summary["is_tf"]
            & (summary["marker_logFC"] > 0)
            & (summary["marker_fdr"] < fdr_threshold)
        ].copy()
        write_grouped_excel(
            int_cand_df,
            int_cand_path,
            group_col="group",
            sort_cols=["support_fraction", "gam_explained_deviance", "marker_score"],
            ascending=[False, False, False],
        )
        outputs["tables"].append(str(int_cand_path))

        act_reg_path = (
            table_dir / f"{trajectory_name}_integrated_ulm_activated_regulators.xlsx"
        )
        act_reg_df = summary.loc[
            summary["ulm_tested"]
            & summary["ulm_sig"]
            & (summary["gam_sig"] | summary["expr_sig"])
            & (summary["ulm_specificity"].fillna(0.0) > 0.0)
        ].copy()
        write_grouped_excel(
            act_reg_df,
            act_reg_path,
            group_col="group",
            sort_cols=["support_fraction", "ulm_fdr", "gam_fdr"],
            ascending=[False, True, True],
        )
        outputs["tables"].append(str(act_reg_path))

        activated_tf_summary, group_active_targets = compute_activated_targets(
            summary,
            net=net,
            fdr_threshold=fdr_threshold,
        )
        act_tgt_path = (
            table_dir / f"{trajectory_name}_integrated_ulm_activated_targets.xlsx"
        )
        write_grouped_excel(
            activated_tf_summary,
            act_tgt_path,
            group_col="group",
            sort_cols=["target_score", "n_active_targets", "ulm_specificity"],
            ascending=[False, False, False],
        )
        outputs["tables"].append(str(act_tgt_path))

        if not skip_ora:
            ora_tables, ora_plots, ora_warnings = run_pathway_enrichment(
                group_active_targets=group_active_targets,
                background_genes=adata_markers.var_names.tolist(),
                table_dir=table_dir,
                plot_dir=plot_dir,
                trajectory_name=trajectory_name,
                organism=organism,
                gene_sets=gene_sets,
                fdr_threshold=fdr_threshold,
            )
            outputs["tables"].extend(ora_tables)
            outputs["plots"].extend(ora_plots)
            outputs["warnings"].extend(ora_warnings)

    manifest_file = manifest_dir / f"{trajectory_name}_trajectory_manifest.json"
    write_run_manifest(
        manifest_file=manifest_file,
        module="trajectory",
        args=args,
        inputs={"input_file": str(input_file)},
        outputs=outputs,
    )
    outputs["manifest"] = str(manifest_file)
    return outputs


run_pseudotime = run_trajectory


def main() -> None:
    """CLI entry point for standalone scribble trajectory execution."""
    parser = build_parser()
    args = parser.parse_args()
    run_trajectory(args)
    print("Trajectory analysis complete")


if __name__ == "__main__":
    main()
