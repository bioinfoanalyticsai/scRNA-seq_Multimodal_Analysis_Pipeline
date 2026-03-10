/*
================================================================================
  Module: NORMALIZE_CLUSTER
  - SCTransform normalization (variance-stabilizing)
  - Highly variable feature selection
  - PCA, UMAP, t-SNE
  - Nearest-neighbor graph + Louvain/Leiden clustering
================================================================================
*/

process NORMALIZE_CLUSTER {
    tag "normalize_cluster"
    label 'process_high'

    publishDir "${params.outdir}/clustering", mode: 'copy', overwrite: true

    input:
    path seurat_rds
    val  n_variable_feat
    val  n_pcs
    val  n_neighbors
    val  resolution

    output:
    path "seurat_clustered.rds",   emit: clustered_seurat
    path "plots/",                 emit: cluster_plots
    path "cluster_summary.txt",    emit: cluster_summary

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
    cat("=== NORMALIZATION & CLUSTERING ===\\n")

    seurat_obj <- readRDS("${seurat_rds}")
    cat(sprintf("Loaded Seurat object: %d cells x %d genes\\n",
                ncol(seurat_obj), nrow(seurat_obj)))

    # ── 1. Normalization ──────────────────────────────────────────────────────
    # Use SCTransform if sctransform package available, else log-normalize
    use_sct <- requireNamespace("sctransform", quietly=TRUE)
    if (use_sct) {
        cat("  Using SCTransform normalization...\\n")
        seurat_obj <- SCTransform(
            seurat_obj,
            vars.to.regress  = "percent.mt",
            variable.features.n = ${n_variable_feat},
            verbose          = FALSE
        )
    } else {
        cat("  Using standard log-normalization...\\n")
        seurat_obj <- NormalizeData(
            seurat_obj,
            normalization.method = "LogNormalize",
            scale.factor         = 10000,
            verbose              = FALSE
        )
        seurat_obj <- FindVariableFeatures(
            seurat_obj,
            selection.method = "vst",
            nfeatures        = ${n_variable_feat},
            verbose          = FALSE
        )
        seurat_obj <- ScaleData(
            seurat_obj,
            vars.to.regress = "percent.mt",
            verbose         = FALSE
        )
    }

    # ── 2. Top variable features plot ────────────────────────────────────────
    top20 <- head(VariableFeatures(seurat_obj), 20)
    p_var <- VariableFeaturePlot(seurat_obj)
    p_var <- LabelPoints(plot=p_var, points=top20, repel=TRUE, xnudge=0, ynudge=0)
    ggsave("plots/05_variable_features.png", p_var, width=10, height=6, dpi=150)

    # ── 3. PCA ────────────────────────────────────────────────────────────────
    cat("  Running PCA...\\n")
    assay_use <- if (use_sct) "SCT" else "RNA"
    seurat_obj <- RunPCA(
        seurat_obj,
        assay  = assay_use,
        npcs   = ${n_pcs},
        verbose = FALSE
    )

    # Elbow plot
    p_elbow <- ElbowPlot(seurat_obj, ndims = ${n_pcs}) +
        geom_vline(xintercept = 20, color="red", linetype=2) +
        ggtitle("PCA Elbow Plot")
    ggsave("plots/06_elbow_plot.png", p_elbow, width=8, height=5, dpi=150)

    # PCA dimension loadings
    p_dim_load <- VizDimLoadings(seurat_obj, dims=1:4, reduction="pca")
    ggsave("plots/07_pca_loadings.png", p_dim_load, width=12, height=8, dpi=150)

    # ── 4. Nearest Neighbor Graph & Clustering ────────────────────────────────
    cat("  Building nearest-neighbor graph...\\n")
    dims_use <- 1:min(20, ${n_pcs})

    seurat_obj <- FindNeighbors(
        seurat_obj,
        dims     = dims_use,
        k.param  = ${n_neighbors},
        verbose  = FALSE
    )
    seurat_obj <- FindClusters(
        seurat_obj,
        resolution = ${resolution},
        verbose    = FALSE
    )

    n_clusters <- length(unique(Idents(seurat_obj)))
    cat(sprintf("  Found %d clusters at resolution %.2f\\n",
                n_clusters, ${resolution}))

    # ── 5. UMAP ───────────────────────────────────────────────────────────────
    cat("  Running UMAP...\\n")
    seurat_obj <- RunUMAP(
        seurat_obj,
        dims    = dims_use,
        verbose = FALSE
    )

    # ── 6. t-SNE (optional, for comparison) ──────────────────────────────────
    cat("  Running t-SNE...\\n")
    seurat_obj <- RunTSNE(
        seurat_obj,
        dims    = dims_use,
        verbose = FALSE
    )

    # ── 7. UMAP Plots ─────────────────────────────────────────────────────────
    p_umap_cl <- DimPlot(seurat_obj, reduction="umap", label=TRUE, pt.size=0.5) +
        ggtitle(sprintf("UMAP — %d clusters (res=%.2f)", n_clusters, ${resolution}))
    p_tsne_cl <- DimPlot(seurat_obj, reduction="tsne", label=TRUE, pt.size=0.5) +
        ggtitle("t-SNE — Clusters")

    ggsave("plots/08_umap_clusters.png", p_umap_cl, width=8, height=6, dpi=150)
    ggsave("plots/09_tsne_clusters.png", p_tsne_cl, width=8, height=6, dpi=150)

    # Feature plots for QC metrics on UMAP
    p_feat <- FeaturePlot(
        seurat_obj,
        features = c("nCount_RNA","nFeature_RNA","percent.mt","percent.rb"),
        ncol = 2
    )
    ggsave("plots/10_umap_qc_features.png", p_feat, width=12, height=10, dpi=150)

    # Cluster size bar chart
    cl_sizes <- as.data.frame(table(Cluster=Idents(seurat_obj)))
    p_bar <- ggplot(cl_sizes, aes(x=Cluster, y=Freq, fill=Cluster)) +
        geom_bar(stat="identity") +
        geom_text(aes(label=Freq), vjust=-0.3, size=3) +
        theme_bw() + theme(legend.position="none") +
        labs(title="Cells per Cluster", y="Cell Count")
    ggsave("plots/11_cluster_sizes.png", p_bar, width=10, height=5, dpi=150)

    # ── 8. Save & Summary ─────────────────────────────────────────────────────
    saveRDS(seurat_obj, "seurat_clustered.rds")

    summary_txt <- c(
        "=== CLUSTERING SUMMARY ===",
        sprintf("Normalization    : %s", if(use_sct) "SCTransform" else "LogNormalize"),
        sprintf("Variable features: %d", ${n_variable_feat}),
        sprintf("PCs used         : %d", length(dims_use)),
        sprintf("Resolution       : %.2f", ${resolution}),
        sprintf("Clusters found   : %d", n_clusters),
        sprintf("Cells total      : %d", ncol(seurat_obj)),
        "",
        "Cluster sizes:",
        paste(capture.output(print(table(Idents(seurat_obj)))), collapse="\\n")
    )
    writeLines(summary_txt, "cluster_summary.txt")
    cat(paste(summary_txt, collapse="\\n"), "\\n")
    cat("=== CLUSTERING COMPLETE ===\\n")
    """
}
