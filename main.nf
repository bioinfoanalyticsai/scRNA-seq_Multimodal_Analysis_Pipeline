#!/usr/bin/env nextflow

/*
================================================================================
  scRNA-seq & Multimodal Analysis Pipeline using Seurat
================================================================================
  Author  : scRNA-Pipeline
  Version : 1.0.0
  Docs    : https://satijalab.org/seurat/
--------------------------------------------------------------------------------
  Workflow:
    1. Download example dataset (PBMC 10x Multiome: RNA + ATAC)
    2. QC & Filtering
    3. Normalization & Feature Selection
    4. Dimensionality Reduction (PCA, UMAP)
    5. Clustering
    6. Multimodal Integration (WNN)
    7. Differential Expression
    8. Cell Type Annotation
    9. Trajectory Analysis (Monocle3)
   10. Generate Reports
================================================================================
*/

nextflow.enable.dsl = 2

// ─── Parameters ──────────────────────────────────────────────────────────────
params.outdir          = "${launchDir}/results"
params.dataset         = "pbmc_multiome"   // pbmc_multiome | pbmc3k | custom
params.custom_rna      = null              // path to 10x RNA matrix dir
params.custom_atac     = null              // path to 10x ATAC fragments.tsv.gz
params.custom_metadata = null             // CSV with barcodes + metadata

// QC thresholds
params.min_cells       = 3
params.min_features    = 200
params.max_features    = 6000
params.max_mt_percent  = 20
params.min_count       = 500

// Analysis params
params.n_pcs           = 30
params.n_neighbors     = 20
params.resolution      = 0.8
params.n_variable_feat = 2000

// Multimodal
params.run_multimodal  = true
params.run_trajectory  = true

// Testing
params.run_tests       = true

// Resources
params.max_cpus        = 8
params.max_memory      = "32.GB"

// ─── Include Modules ─────────────────────────────────────────────────────────
include { DOWNLOAD_DATA        } from './modules/download_data.nf'
include { QC_AND_FILTER        } from './modules/qc_filter.nf'
include { NORMALIZE_CLUSTER    } from './modules/normalize_cluster.nf'
include { MULTIMODAL_WNN       } from './modules/multimodal_wnn.nf'
include { DIFFERENTIAL_EXPR    } from './modules/differential_expression.nf'
include { CELL_ANNOTATION      } from './modules/cell_annotation.nf'
include { TRAJECTORY_ANALYSIS  } from './modules/trajectory.nf'
include { GENERATE_REPORT      } from './modules/generate_report.nf'
include { RUN_UNIT_TESTS       } from './modules/unit_tests.nf'

// ─── Main Workflow ────────────────────────────────────────────────────────────
workflow {

    log.info """
    ╔══════════════════════════════════════════════════════╗
    ║       scRNA-seq + Multimodal Seurat Pipeline         ║
    ╠══════════════════════════════════════════════════════╣
    ║  Dataset       : ${params.dataset}
    ║  Output dir    : ${params.outdir}
    ║  Multimodal    : ${params.run_multimodal}
    ║  Trajectory    : ${params.run_trajectory}
    ║  Unit Tests    : ${params.run_tests}
    ╚══════════════════════════════════════════════════════╝
    """.stripIndent()

    // Step 0: Unit Tests
    if (params.run_tests) {
        RUN_UNIT_TESTS()
    }

    // Step 1: Download / stage input data
    DOWNLOAD_DATA(
        params.dataset,
        params.custom_rna  ?: 'NONE',
        params.custom_atac ?: 'NONE',
        params.custom_metadata ?: 'NONE'
    )

    // Step 2: QC & Filtering
    QC_AND_FILTER(
        DOWNLOAD_DATA.out.rna_matrix,
        DOWNLOAD_DATA.out.atac_fragments,
        params.min_cells,
        params.min_features,
        params.max_features,
        params.max_mt_percent,
        params.min_count
    )

    // Step 3: Normalize, Cluster, Reduce Dimensions
    NORMALIZE_CLUSTER(
        QC_AND_FILTER.out.seurat_rna,
        params.n_variable_feat,
        params.n_pcs,
        params.n_neighbors,
        params.resolution
    )

    // Step 4: Multimodal WNN (RNA + ATAC)
    if (params.run_multimodal) {
        MULTIMODAL_WNN(
            QC_AND_FILTER.out.seurat_rna,
            QC_AND_FILTER.out.seurat_atac,
            params.n_pcs
        )
        wnn_seurat = MULTIMODAL_WNN.out.wnn_seurat
    } else {
        wnn_seurat = NORMALIZE_CLUSTER.out.clustered_seurat
    }

    // Step 5: Differential Expression
    DIFFERENTIAL_EXPR(
        wnn_seurat
    )

    // Step 6: Cell Type Annotation
    CELL_ANNOTATION(
        wnn_seurat,
        DIFFERENTIAL_EXPR.out.markers
    )

    // Step 7: Trajectory Analysis
    if (params.run_trajectory) {
        TRAJECTORY_ANALYSIS(
            CELL_ANNOTATION.out.annotated_seurat
        )
    }

    // Step 8: HTML Report
    GENERATE_REPORT(
        CELL_ANNOTATION.out.annotated_seurat,
        DIFFERENTIAL_EXPR.out.markers,
        QC_AND_FILTER.out.qc_metrics
    )

    emit:
    report = GENERATE_REPORT.out.html_report
}

// ─── On Complete ─────────────────────────────────────────────────────────────
workflow.onComplete {
    log.info ( workflow.success ?
        "\n✅ Pipeline completed successfully!\n   Results: ${params.outdir}" :
        "\n❌ Pipeline FAILED. Check logs above." )
}
