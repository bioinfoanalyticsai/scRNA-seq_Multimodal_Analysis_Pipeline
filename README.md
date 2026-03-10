# scRNA-seq & Multimodal Analysis Pipeline

**Nextflow + Seurat v5 pipeline** for single-cell RNA-seq and multimodal (RNA+ATAC) analysis, with built-in unit testing.

---

## Pipeline Overview

```
Input Data (10x Multiome / PBMC3k / Custom)
    │
    ▼
[1] DOWNLOAD_DATA       → Stage RNA matrix + ATAC fragments
    │
    ▼
[2] QC_AND_FILTER       → MT%, nFeature, nCount thresholds + DoubletFinder
    │
    ├──────────────────────────────────────┐
    ▼                                      ▼
[3] NORMALIZE_CLUSTER               [4] MULTIMODAL_WNN
    SCTransform / LogNorm                 TF-IDF + LSI (ATAC)
    PCA, UMAP, t-SNE                      WNN Graph (RNA + ATAC)
    Louvain Clustering                    WNN UMAP
    │                                      │
    └──────────────────────────────────────┘
                    │
                    ▼
          [5] DIFFERENTIAL_EXPR
               FindAllMarkers (Wilcoxon)
               Volcano, Heatmap, DotPlot
                    │
                    ▼
          [6] CELL_ANNOTATION
               SingleR (HumanPrimaryCell)
               + Canonical Marker Scoring
                    │
                    ▼
          [7] TRAJECTORY_ANALYSIS
               Monocle3 / destiny fallback
                    │
                    ▼
          [8] GENERATE_REPORT
               Interactive HTML report
```

---

## Quick Start

### Prerequisites

```bash
# Install Nextflow
https://nf-co.re/docs/usage/getting_started/installation
curl -s https://get.nextflow.io | bash


# Install Docker, if not installed, following link has the steps of installation on AWS ec2
https://docs.aws.amazon.com/serverless-application-model/latest/developerguide/install-docker.html

# Pull Docker container (recommended)
docker pull satijalab/seurat:5.0.0

# Or install R packages manually:
Rscript -e "
  install.packages(c('Seurat','testthat','ggplot2','dplyr','Matrix',
                      'patchwork','ggrepel','base64enc'), repos='https://cloud.r-project.org')
  BiocManager::install(c('SingleR','celldex','Signac','monocle3',
                          'DoubletFinder','destiny'))
"
```

### Run the Pipeline

```bash
# 1. Clone / download the pipeline
cd seurat_pipeline

# 2. Run with example PBMC Multiome dataset
nextflow run main.nf -profile test

# 3. Run with Docker
nextflow run main.nf -profile docker --dataset pbmc_multiome

# 4. Full run with custom data
nextflow run main.nf \
  --dataset custom \
  --custom_rna /path/to/10x_matrix_dir/ \
  --custom_atac /path/to/fragments.tsv.gz \
  --outdir ./results \
  -profile docker

#5. Full run with custom data Multimodal analysis (RNA, SCT)
nextflow run main.nf \
  --dataset custom \
  --custom_rna /Users/shankar/Documents/Bioinformatics/spatial_transcriptomics/Seurat/GSE100866_CBMC_8K_13AB_10X-RNA_umi.csv \
  --custom_metadata /Users/shankar/Documents/Bioinformatics/spatial_transcriptomics/Seurat/GSE100866_CBMC_8K_13AB_10X-ADT_umi.csv \
  --outdir ./cbmc_multimodal_results \
  --run_multimodal false \
  --run_trajectory false \
  -profile local \
  -resume

# 6. HPC with SLURM + Singularity
nextflow run main.nf -profile slurm --outdir ./results
```

### Run Unit Tests Standalone

```bash
# Run all 40+ unit tests directly in R
Rscript tests/run_tests.R

# Or via testthat
Rscript -e "testthat::test_file('tests/run_tests.R')"
```

---

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--dataset` | `pbmc_multiome` | `pbmc_multiome`, `pbmc3k`, or `custom` |
| `--custom_rna` | `null` | Path to 10x RNA matrix directory |
| `--custom_atac` | `null` | Path to ATAC fragments dir |
| `--outdir` | `./results` | Output directory |
| `--min_features` | `200` | Min genes per cell |
| `--max_features` | `6000` | Max genes per cell |
| `--max_mt_percent` | `20` | Max mitochondrial % |
| `--min_count` | `500` | Min UMI count per cell |
| `--n_pcs` | `30` | Number of PCs |
| `--resolution` | `0.8` | Clustering resolution |
| `--n_variable_feat` | `2000` | Variable features for PCA |
| `--run_multimodal` | `true` | Enable WNN multimodal |
| `--run_trajectory` | `true` | Enable trajectory analysis |
| `--run_tests` | `true` | Run unit tests |

---

## Output Structure

```
results/
├── data/                    # Downloaded / staged input data
├── qc/
│   ├── seurat_rna_filtered.rds
│   ├── qc_metrics.csv
│   ├── qc_summary.txt
│   └── plots/               # QC violin, scatter, histograms
├── clustering/
│   ├── seurat_clustered.rds
│   ├── cluster_summary.txt
│   └── plots/               # UMAP, t-SNE, elbow plot
├── multimodal/
│   ├── seurat_wnn.rds        # WNN-integrated object
│   └── plots/               # WNN UMAP, modality weights
├── differential_expression/
│   ├── all_markers.csv
│   ├── top_markers_per_cluster.csv
│   └── plots/               # Heatmap, dotplot, volcano
├── annotation/
│   ├── seurat_annotated.rds
│   ├── cell_type_annotations.csv
│   └── plots/               # Annotated UMAP, canonical markers
├── trajectory/
│   ├── trajectory_pseudotime.csv
│   └── plots/               # Monocle3 / diffusion map
├── report/
│   └── scRNA_pipeline_report.html   ← Main interactive report
├── tests/
│   ├── test_results.xml      # JUnit XML (CI compatible)
│   └── test_log.txt
└── pipeline_info/
    ├── timeline.html
    ├── report.html
    ├── trace.txt
    └── dag.svg
```

---

## Unit Tests

The pipeline includes **40+ unit tests** across 9 test suites:

| Suite | Tests | Coverage |
|-------|-------|----------|
| S1: Object Creation | 7 | Seurat object validity, matrix integrity |
| S2: QC Metrics | 5 | MT%, nFeature, filtering thresholds |
| S3: Normalization | 6 | LogNorm scale, variance, CLR |
| S4: Dim Reduction | 4 | PCA dims, UMAP, t-SNE, variance ordering |
| S5: Clustering | 4 | Assignment completeness, resolution scaling |
| S6: Diff. Expression | 5 | Required columns, p-values, marker ranking |
| S7: Module Scores | 3 | Score computation, missing genes |
| S8: Multimodal | 3 | Multi-assay, DefaultAssay, merge |
| S9: Edge Cases | 4 | Min cells, subset integrity, sparsity |

Tests are run as the **first step** in the pipeline and also independently via `Rscript tests/run_tests.R`.

---

## Container

The default Docker container is `satijalab/seurat:5.0.0` which includes:
- Seurat v5, Signac, Monocle3
- SingleR, celldex, DoubletFinder
- Bioconductor core packages
- ggplot2, patchwork, ggrepel

---

## Execution Profiles

| Profile | Executor | Container |
|---------|----------|-----------|
| `local` | Local | None (use system R) |
| `docker` | Local | Docker |
| `singularity` | Local | Singularity |
| `slurm` | SLURM HPC | Singularity |
| `awsbatch` | AWS Batch | Docker |
| `test` | Local | None |

---

## References

- [Seurat v5](https://satijalab.org/seurat/) — Single-cell analysis
- [Signac](https://stuartlab.org/signac/) — scATAC-seq
- [Monocle3](https://cole-trapnell-lab.github.io/monocle3/) — Trajectory
- [SingleR](https://bioconductor.org/packages/SingleR/) — Reference annotation
- [Nextflow](https://www.nextflow.io/) — Workflow engine
