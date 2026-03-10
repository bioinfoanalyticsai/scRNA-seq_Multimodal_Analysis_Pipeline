/*
================================================================================
  Module: MULTIMODAL_WNN
  Weighted Nearest Neighbor (WNN) integration of RNA + ATAC modalities.
  - Normalizes ATAC with TF-IDF + SVD (LSI)
  - Runs WNN graph on RNA PCA + ATAC LSI
  - Computes WNN UMAP
  - Compares RNA-only vs WNN clustering
================================================================================
*/

process MULTIMODAL_WNN {
    tag "WNN_multimodal"
    label 'process_high'

    publishDir "${params.outdir}/multimodal", mode: 'copy', overwrite: true

    input:
    path seurat_rna_rds
    path seurat_atac_rds
    val  n_pcs

    output:
    path "seurat_wnn.rds",        emit: wnn_seurat
    path "plots/",                emit: wnn_plots
    path "wnn_summary.txt",       emit: wnn_summary

    script:
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages({
        library(Seurat)
        library(ggplot2)
        library(patchwork)
        library(dplyr)
    })

    set.seed(42)
    dir.create("plots", showWarnings = FALSE)
    cat("=== MULTIMODAL WNN INTEGRATION ===\\n")

    # ── Load objects ──────────────────────────────────────────────────────────
    seurat_rna <- readRDS("${seurat_rna_rds}")
    seurat_atac_obj <- readRDS("${seurat_atac_rds}")

    # Check if ATAC object is valid
    has_atac <- !is.null(seurat_atac_obj) &&
                inherits(seurat_atac_obj, "Seurat") &&
                requireNamespace("Signac", quietly=TRUE)

    if (has_atac) {
        cat("  ATAC data available. Running full WNN integration...\\n")
        suppressPackageStartupMessages(library(Signac))

        # ── Normalize RNA (if not already done) ──────────────────────────────
        if (!"pca" %in% names(seurat_rna@reductions)) {
            n_pcs_rna  <- min(${n_pcs}, ncol(seurat_rna) - 1L, 50L)
            seurat_rna <- NormalizeData(seurat_rna, verbose=FALSE)
            seurat_rna <- FindVariableFeatures(seurat_rna, nfeatures=2000, verbose=FALSE)
            seurat_rna <- ScaleData(seurat_rna, verbose=FALSE)
            seurat_rna <- RunPCA(seurat_rna, npcs=n_pcs_rna, verbose=FALSE)
        }

        # ── Find shared barcodes ──────────────────────────────────────────────
        shared_barcodes <- intersect(
            colnames(seurat_rna),
            colnames(seurat_atac_obj)
        )
        cat(sprintf("  Shared barcodes: %d\\n", length(shared_barcodes)))

        if (length(shared_barcodes) < 50) {
            cat("  Too few shared barcodes; falling back to RNA-only analysis.\\n")
            has_atac <- FALSE
        }
    }

    if (has_atac) {
        # Subset to shared barcodes
        seurat_rna  <- seurat_rna[,  shared_barcodes]
        seurat_atac_obj <- seurat_atac_obj[, shared_barcodes]

        # ── ATAC: TF-IDF normalization + LSI ─────────────────────────────────
        cat("  Running TF-IDF + LSI on ATAC...\\n")
        seurat_atac_obj <- RunTFIDF(seurat_atac_obj, verbose=FALSE)
        seurat_atac_obj <- FindTopFeatures(seurat_atac_obj,
                                            min.cutoff="q5", verbose=FALSE)
        seurat_atac_obj <- RunSVD(seurat_atac_obj,
                                   n = min(50, ${n_pcs}),
                                   verbose=FALSE)

        # Check LSI correlation with depth (skip LSI 1 if correlated)
        lsi_depth_cor <- cor(
            Embeddings(seurat_atac_obj, "lsi")[,1],
            log10(seurat_atac_obj\$nCount_ATAC + 1)
        )
        lsi_dims <- if (abs(lsi_depth_cor) > 0.9) 2:30 else 1:30
        lsi_dims <- lsi_dims[lsi_dims <= ncol(Embeddings(seurat_atac_obj,"lsi"))]
        cat(sprintf("  LSI-depth correlation: %.3f; using dims %d-%d\\n",
                    lsi_depth_cor, min(lsi_dims), max(lsi_dims)))

        # ── Add ATAC assay to RNA Seurat object ───────────────────────────────
        seurat_wnn <- seurat_rna
        seurat_wnn[["ATAC"]] <- seurat_atac_obj[["ATAC"]]
        seurat_wnn[["lsi"]]  <- seurat_atac_obj[["lsi"]]
        seurat_wnn <- AddMetaData(seurat_wnn,
                                   metadata = seurat_atac_obj@meta.data)

        # ── WNN graph ─────────────────────────────────────────────────────────
        cat("  Building WNN graph...\\n")
        rna_dims <- seq_len(min(20L, ${n_pcs}, ncol(Embeddings(seurat_wnn, "pca"))))
        seurat_wnn <- FindMultiModalNeighbors(
            seurat_wnn,
            reduction.list = list("pca", "lsi"),
            dims.list      = list(rna_dims, lsi_dims),
            verbose        = FALSE
        )

        # WNN UMAP
        seurat_wnn <- RunUMAP(
            seurat_wnn,
            nn.name  = "weighted.nn",
            reduction.name = "wnn.umap",
            reduction.key  = "wnnUMAP_",
            verbose = FALSE
        )

        # WNN clustering
        seurat_wnn <- FindClusters(
            seurat_wnn,
            graph.name = "wsnn",
            resolution = 0.8,
            verbose    = FALSE
        )

        # ── Modality weight visualization ─────────────────────────────────────
        tryCatch({
            # FindMultiModalNeighbors stores RNA weights in meta.data
            if ("RNA.weight" %in% colnames(seurat_wnn@meta.data)) {
                p_wt <- VlnPlot(seurat_wnn, features="RNA.weight",
                                group.by="seurat_clusters", pt.size=0) +
                        labs(title="RNA Modality Weight per Cluster")
                ggsave("plots/12_wnn_modality_weights.png", p_wt,
                       width=12, height=5, dpi=150)
            } else {
                cat("  RNA.weight not in metadata; skipping weight plot.\\n")
            }
        }, error=function(e) cat("  Weight plot skipped:", e\$message, "\\n"))

        # ── WNN UMAP plot ─────────────────────────────────────────────────────
        p1 <- DimPlot(seurat_wnn, reduction="pca",
                      group.by="seurat_clusters", label=TRUE) +
              ggtitle("RNA PCA")
        p2 <- DimPlot(seurat_wnn, reduction="lsi",
                      group.by="seurat_clusters", label=TRUE) +
              ggtitle("ATAC LSI")
        p3 <- DimPlot(seurat_wnn, reduction="wnn.umap",
                      group.by="seurat_clusters", label=TRUE) +
              ggtitle("WNN UMAP (RNA+ATAC)")

        ggsave("plots/13_wnn_umap_comparison.png",
               p1 + p2 + p3, width=18, height=6, dpi=150)

        # Coverage plot for a marker gene (if Signac)
        tryCatch({
            CoveragePlot(
                seurat_wnn,
                region   = "chr1-1-100000",
                assay    = "ATAC",
                group.by = "seurat_clusters"
            )
        }, error=function(e) cat("  CoveragePlot skipped:", e\$message, "\\n"))

        n_clusters <- length(unique(Idents(seurat_wnn)))
        cat(sprintf("  WNN clusters: %d\\n", n_clusters))

        summary_lines <- c(
            "=== WNN MULTIMODAL SUMMARY ===",
            "Mode             : RNA + ATAC (WNN)",
            sprintf("Shared barcodes  : %d", length(shared_barcodes)),
            sprintf("LSI dims used    : %d-%d", min(lsi_dims), max(lsi_dims)),
            sprintf("RNA dims used    : %d-%d", min(rna_dims), max(rna_dims)),
            sprintf("WNN clusters     : %d", n_clusters)
        )

    } else {
        # RNA-only fallback
        cat("  No ATAC; using RNA-only Seurat object as WNN output.\\n")
        seurat_wnn <- seurat_rna

        if (!"umap" %in% names(seurat_wnn@reductions)) {
            # Cap dims to what was actually computed
            n_pcs_avail <- min(${n_pcs}, ncol(seurat_wnn) - 1L, 50L)
            seurat_wnn  <- NormalizeData(seurat_wnn, verbose=FALSE)
            seurat_wnn  <- FindVariableFeatures(seurat_wnn, nfeatures=2000, verbose=FALSE)
            seurat_wnn  <- ScaleData(seurat_wnn, verbose=FALSE)
            seurat_wnn  <- RunPCA(seurat_wnn, npcs=n_pcs_avail, verbose=FALSE)
            dims_use    <- seq_len(min(20L, n_pcs_avail))
            seurat_wnn  <- FindNeighbors(seurat_wnn, dims=dims_use, verbose=FALSE)
            seurat_wnn  <- FindClusters(seurat_wnn, resolution=0.8, verbose=FALSE)
            seurat_wnn  <- RunUMAP(seurat_wnn, dims=dims_use, verbose=FALSE)
        }

        p_umap <- DimPlot(seurat_wnn, reduction="umap", label=TRUE) +
            ggtitle("UMAP (RNA-only)")
        ggsave("plots/12_umap_rna_only.png", p_umap, width=8, height=6, dpi=150)

        summary_lines <- c(
            "=== WNN MULTIMODAL SUMMARY ===",
            "Mode             : RNA-only (ATAC unavailable)"
        )
    }

    # ── Save ──────────────────────────────────────────────────────────────────
    saveRDS(seurat_wnn, "seurat_wnn.rds")
    writeLines(summary_lines, "wnn_summary.txt")
    cat(paste(summary_lines, collapse="\\n"), "\\n")
    cat("=== WNN COMPLETE ===\\n")
    """
}
