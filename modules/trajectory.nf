/*
================================================================================
  Module: TRAJECTORY_ANALYSIS
  - Pseudotime trajectory with Monocle3
  - RNA velocity preparation (for scVelo)
  - Diffusion maps with destiny (fallback)
================================================================================
*/

process TRAJECTORY_ANALYSIS {
    tag "trajectory"
    label 'process_medium'

    publishDir "${params.outdir}/trajectory", mode: 'copy', overwrite: true

    input:
    path seurat_rds

    output:
    path "trajectory_pseudotime.csv",  emit: pseudotime
    path "plots/",                     emit: trajectory_plots
    path "trajectory_summary.txt",     emit: trajectory_summary

    script:
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages({
        library(Seurat)
        library(ggplot2)
        library(dplyr)
    })

    set.seed(42)
    dir.create("plots", showWarnings = FALSE)
    cat("=== TRAJECTORY ANALYSIS ===\\n")

    seurat_obj <- readRDS("${seurat_rds}")
    method_used <- "none"

    # ── Method 1: Monocle3 ────────────────────────────────────────────────────
    monocle3_available <- requireNamespace("monocle3", quietly=TRUE)

    if (monocle3_available) {
        cat("  Running Monocle3 trajectory analysis...\\n")
        suppressPackageStartupMessages(library(monocle3))

        tryCatch({
            # Convert Seurat -> CellDataSet
            gene_ann  <- data.frame(
                gene_short_name = rownames(seurat_obj),
                row.names = rownames(seurat_obj)
            )
            cell_meta <- seurat_obj@meta.data

            cds <- new_cell_data_set(
                expression_data = GetAssayData(seurat_obj, layer="counts",
                                                assay="RNA"),
                cell_metadata   = cell_meta,
                gene_metadata   = gene_ann
            )

            # Pre-process
            cds <- preprocess_cds(cds, num_dim=30, verbose=FALSE)
            cds <- align_cds(cds, verbose=FALSE)
            cds <- reduce_dimension(cds, verbose=FALSE)

            # Use Seurat UMAP embeddings for consistency
            if ("umap" %in% names(seurat_obj@reductions)) {
                umap_coords <- Embeddings(seurat_obj, "umap")
                shared_cells <- intersect(rownames(umap_coords),
                                          rownames(reducedDims(cds)\$UMAP))
                if (length(shared_cells) > 100) {
                    reducedDims(cds)\$UMAP <- umap_coords[
                        rownames(reducedDims(cds)\$UMAP), ]
                }
            }

            # Cluster & learn trajectory graph
            cds <- cluster_cells(cds, verbose=FALSE)
            cds <- learn_graph(cds, verbose=FALSE)

            # Order cells (root = cluster with highest ribosomal %)
            # Use progenitor-like cells as root
            root_cells <- rownames(seurat_obj@meta.data)[
                which.max(seurat_obj\$percent.rb)]
            cds <- order_cells(cds, root_cells=root_cells)

            # Extract pseudotime
            pseudotime_vals <- pseudotime(cds)
            seurat_obj[["monocle3_pseudotime"]] <- pseudotime_vals[colnames(seurat_obj)]

            method_used <- "monocle3"

            # Trajectory plots
            p_pseudo <- plot_cells(
                cds,
                color_cells_by  = "pseudotime",
                label_groups_by_cluster = FALSE,
                label_leaves    = FALSE,
                label_branch_points = FALSE
            ) + ggtitle("Monocle3 Pseudotime")
            ggsave("plots/22_monocle3_pseudotime.png", p_pseudo,
                   width=8, height=6, dpi=150)

            p_cell_type <- plot_cells(
                cds,
                color_cells_by  = "cell_type",
                label_groups_by_cluster = FALSE
            ) + ggtitle("Monocle3 Trajectory by Cell Type")
            ggsave("plots/23_monocle3_trajectory_celltypes.png", p_cell_type,
                   width=8, height=6, dpi=150)

            # Pseudotime on Seurat UMAP
            red_use <- if("umap" %in% names(seurat_obj@reductions)) "umap" else "pca"
            p_seurat_pseudo <- FeaturePlot(
                seurat_obj, features="monocle3_pseudotime",
                reduction=red_use
            ) + scale_color_viridis_c() +
                ggtitle("Pseudotime on Seurat UMAP")
            ggsave("plots/24_seurat_umap_pseudotime.png", p_seurat_pseudo,
                   width=8, height=6, dpi=150)

            cat("  Monocle3 trajectory complete.\\n")

        }, error=function(e) {
            cat(sprintf("  Monocle3 failed: %s\\n", e\$message))
            monocle3_available <<- FALSE
        })
    }

    # ── Method 2: Diffusion Maps (destiny) ────────────────────────────────────
    if (!monocle3_available && requireNamespace("destiny", quietly=TRUE)) {
        cat("  Running diffusion map trajectory (destiny)...\\n")
        suppressPackageStartupMessages(library(destiny))

        tryCatch({
            expr_mat <- t(as.matrix(GetAssayData(seurat_obj, layer="data",
                                                  assay="RNA")))
            # Use top variable features
            var_genes <- head(VariableFeatures(seurat_obj), 500)
            expr_mat  <- expr_mat[, intersect(var_genes, colnames(expr_mat))]

            dm <- DiffusionMap(expr_mat, n_pcs=20, verbose=FALSE)
            dpt <- DPT(dm)

            seurat_obj[["DC1"]]       <- dm\$DC1
            seurat_obj[["DC2"]]       <- dm\$DC2
            seurat_obj[["dpt_pseudo"]] <- rank(dpt\$DPT1) / ncol(seurat_obj)

            method_used <- "destiny"

            p_dm <- ggplot(data.frame(DC1=dm\$DC1, DC2=dm\$DC2,
                                       pseudo=rank(dpt\$DPT1)),
                           aes(DC1, DC2, color=pseudo)) +
                geom_point(size=0.5, alpha=0.7) +
                scale_color_viridis_c() +
                theme_bw() +
                labs(title="Diffusion Map Trajectory", color="Pseudotime")
            ggsave("plots/22_diffusion_map.png", p_dm, width=8, height=6, dpi=150)

            cat("  Diffusion map complete.\\n")
        }, error=function(e) cat(sprintf("  destiny failed: %s\\n", e\$message)))
    }

    # ── Fallback: Simple DPT on PCA ───────────────────────────────────────────
    if (method_used == "none") {
        cat("  Computing simple PCA-based pseudotime...\\n")
        pca_embed <- Embeddings(seurat_obj, "pca")[, 1]
        seurat_obj[["pca_pseudotime"]] <- rank(pca_embed) / ncol(seurat_obj)
        method_used <- "pca_simple"

        red_use <- if("umap" %in% names(seurat_obj@reductions)) "umap" else "pca"
        p_pca_pseudo <- FeaturePlot(
            seurat_obj, features="pca_pseudotime", reduction=red_use
        ) + scale_color_viridis_c() +
            ggtitle("PC1-based Pseudotime (fallback)")
        ggsave("plots/22_pca_pseudotime.png", p_pca_pseudo, width=8, height=6, dpi=150)
    }

    # ── Export pseudotime ─────────────────────────────────────────────────────
    pseudo_col <- grep("pseudotime|dpt_pseudo", colnames(seurat_obj@meta.data),
                       value=TRUE)
    if (length(pseudo_col) > 0) {
        pseudo_df <- seurat_obj@meta.data[, c(pseudo_col, "cell_type"),
                                           drop=FALSE]
    } else {
        pseudo_df <- data.frame(cell=colnames(seurat_obj))
    }
    write.csv(pseudo_df, "trajectory_pseudotime.csv", row.names=TRUE)

    summary_txt <- c(
        "=== TRAJECTORY SUMMARY ===",
        sprintf("Method used          : %s", method_used),
        sprintf("Cells with pseudotime: %d", ncol(seurat_obj))
    )
    writeLines(summary_txt, "trajectory_summary.txt")
    cat(paste(summary_txt, collapse="\\n"), "\\n")
    cat("=== TRAJECTORY COMPLETE ===\\n")
    """
}
