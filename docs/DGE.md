# DGE

## Purpose

The `DGE` script (`scripts/DGE_v3.py`) performs pseudobulk differential expression (DE) analysis and gene set enrichment analysis (GSEA) for annotated cell populations.

Cells are aggregated to the sample level, statistical testing is performed using either PyDESeq2 or edgeR, and pathway enrichment is assessed using pre-ranked GSEA with gseapy (from local GMT files or Enrichr libraries). The module also generates model diagnostics, QC reports, sample-level PCA analyses, contrast depth-confounding checks, and cross-cell-type global BH-FDR summaries.

This module is intended for downstream biological interpretation of annotated cell populations rather than routine preprocessing.

## Workflow Position

```text
import
  ↓
mt
  ↓
dbl
  ↓
filter
  ↓
preintegration
  ↓
harmony
  ↓
cluster
  ↓
evaluate
  ↓
refine
  ↓
curate
  ↓
annotate
  ↓
DGE
```

## Inputs

- Annotated AnnData object
- Cell-type annotation column
- Experimental design formula
- Contrast definition
- Sample metadata
- Raw counts layer

## Outputs

- Differential expression tables
- Significant and nominal gene lists
- GSEA pathway enrichment results
- Cell-type ranking files
- Sample-level pseudobulk count matrices
- QC and model diagnostics
- PCA plots
- Sample correlation plots
- Inspection reports
- Analysis summary table
- Run manifest

## Main Functions

- Build pseudobulk count matrices for each annotated cell population
- Validate experimental design and replication structure
- Run differential expression with PyDESeq2 or edgeR
- Generate ranked gene lists
- Perform pathway enrichment analysis using GSEA
- Calculate sample-level QC metrics
- Assess model convergence and fit quality
- Generate pseudobulk PCA diagnostics
- Generate sample correlation diagnostics
- Produce cell-type specific summary statistics
- Compile a global DE/GSEA summary report

## Parameters

### Required Parameters

| Parameter | Description |
|------------|-------------|
| `--project_dir` | Root Scribble project directory. |
| `--input_file` | Annotated AnnData object containing raw counts and sample metadata. |
| `--annotation` | Annotation column used to define cell populations for pseudobulk analysis. |
| `--analysis_name` | Name used to label analysis outputs and directories. |
| `--formula` | Design formula used for differential expression modelling (e.g. `~ donor + treatment`). |
| `--contrast` | Differential expression contrast specified as `VARIABLE TEST_LEVEL REFERENCE_LEVEL`. |

### Differential Expression Method

| Parameter | Default | Description |
|------------|----------|-------------|
| `--method` | pydeseq2 | Differential expression method. Available options: `pydeseq2`, `edger`. |

### Sample Selection

| Parameter | Default | Description |
|------------|----------|-------------|
| `--samples` | None | Restrict analysis to specific samples (by default all samples are analysed). |

### Gene Filtering

| Parameter | Default | Description |
|------------|----------|-------------|
| `--min_gene_count` | 10 | Minimum pseudobulk count at median library size (converted to a library-size-aware CPM threshold). |
| `--min_gene_samples` | None (auto) | Minimum number of samples meeting the CPM threshold (defaults to automatic group-size-aware selection, capped at the smaller contrast group size). |
| `--min_total_count` | 15 | Minimum total pseudobulk count across retained samples for a gene. |

### Covariate Typing & Shrinkage

| Parameter | Default | Description |
|------------|----------|-------------|
| `--categorical_covariates` | None | Model covariates to explicitly treat as categorical blocking factors (in addition to contrast variable and standard blocking columns such as `donor`, `batchInfo`, `sex`). |
| `--continuous_covariates` | None | Model covariates to explicitly keep as continuous numeric predictors. |
| `--lfc_shrink` | False | For PyDESeq2, also compute shrunken log2 fold changes (`log2FoldChange_shrunk`) for effect-size cutoff tables while preserving unshrunk MLE statistics for GSEA. |

### Pseudobulk Inclusion

| Parameter | Default | Description |
|------------|----------|-------------|
| `--min_cells_per_sample` | 20 | Minimum cells required in a sample for a given cell type before pseudobulk generation. |
| `--min_samples_per_group` | 2 | Minimum samples required in each contrast group for DE testing. |

### Donor-Aware Design Assessment

| Parameter | Default | Description |
|------------|----------|-------------|
| `--min_informative_donors` | 3 | Minimum donors represented in both contrast groups. |
| `--require_informative_donors` | True | Require sufficient donor overlap before DE analysis proceeds. Use `--no-require_informative_donors` to disable. |
| `--drop_singleton_unpaired_donors` | True | Drop leverage-1 single-sample unpaired donors when `donor` is in the model formula. |
| `--collapse_donor_replicates` | False | Collapse within-donor replicate samples per contrast level to avoid fixed-effect pseudoreplication. |

### Gene Set Enrichment Analysis & Reproducibility

| Parameter | Default | Description |
|------------|----------|-------------|
| `--gene_sets_dir` | None | Directory of local version-pinned `.gmt` files for offline reproducible GSEA. |
| `--gene_sets_json` | None | JSON file mapping gene-set collection names to local `.gmt` paths or Enrichr library names. |
| `--gsea_permutations` | 10000 | Number of permutations used by GSEA. |
| `--seed` | 0 | Random seed applied across Python, NumPy, R, and GSEApy. |

### Parallelisation

| Parameter | Default | Description |
|------------|----------|-------------|
| `--n_cpus` | 8 | Number of CPUs used for DE and GSEA calculations. |

### Supported Gene Sets

The following pathway collections are analysed automatically:

| Collection |
|------------|
| Hallmark |
| KEGG |
| GO Biological Process |
| Reactome |
| WikiPathways |

### Notes

- Differential expression is performed independently for each annotated cell population.
- Pseudobulk counts are generated at the sample level.
- Raw counts are required and are restored automatically before analysis.
- PyDESeq2 uses Wald statistics for gene ranking during GSEA.
- Significant genes are reported using:
  - FDR < 0.05
  - optional effect-size thresholds (`|log2FC| > 1`)
- GSEA is performed using pre-ranked statistics rather than significance-filtered genes.
- Extensive QC diagnostics are generated automatically for every analysed cell type.
- Cell types that fail replication or donor-design requirements are skipped and reported in the summary output.
