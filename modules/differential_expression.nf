/*
================================================================================
  Module: DIFFERENTIAL_EXPR
  - FindAllMarkers (one-vs-all per cluster)
  - FindMarkers (pairwise, top clusters)
  - Volcano plots, heatmaps, dot plots
================================================================================
*/

process DIFFERENTIAL_EXPR {
    tag "DE"
    label 'process_high'

    publishDir "${params.outdir}/differential_expression", mode: 'copy', overwrite: true

    input:
    path seurat_rds

    output:
    path "all_markers.csv",           emit: markers
    path "top_markers_per_cluster.csv", emit: top_markers
    path "plots/",                    emit: de_plots
    path "de_summary.txt",            emit: de_summary

    script:
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages({
        library(Seurat)
        library(ggplot2)
        library(dplyr)
        library(patchwork)
    })

    set.seed(42)
    dir.create("plots", showWarnings = FALSE)
    cat("=== DIFFERENTIAL EXPRESSION ===\\n")

    seurat_obj <- readRDS("${seurat_rds}")

    # Ensure RNA assay is active and normalized
    DefaultAssay(seurat_obj) <- "RNA"
    has_data <- tryCatch({
        d <- GetAssayData(seurat_obj, layer="data")
        nrow(d) > 0 && sum(d) > 0
    }, error=function(e) FALSE)
    if (!has_data) seurat_obj <- NormalizeData(seurat_obj, verbose=FALSE)


    # ── 1. Find all markers ───────────────────────────────────────────────────
    cat("  Running FindAllMarkers (Wilcoxon)...\\n")
    all_markers <- FindAllMarkers(
        seurat_obj,
        only.pos          = TRUE,
        min.pct           = 0.25,
        logfc.threshold   = 0.25,
        test.use          = "wilcox",
        verbose           = FALSE
    )

    write.csv(all_markers, "all_markers.csv", row.names=TRUE)
    cat(sprintf("  Total significant markers: %d\\n", nrow(all_markers)))

    # Top 10 per cluster
    top_markers <- all_markers %>%
        group_by(cluster) %>%
        filter(p_val_adj < 0.05) %>%
        slice_max(order_by = avg_log2FC, n = 10) %>%
        ungroup()
    write.csv(top_markers, "top_markers_per_cluster.csv", row.names=FALSE)

    # ── 2. Heatmap of top markers ─────────────────────────────────────────────
    top5 <- all_markers %>%
        group_by(cluster) %>%
        filter(p_val_adj < 0.05) %>%
        slice_max(order_by = avg_log2FC, n = 5) %>%
        ungroup() %>%
        pull(gene) %>%
        unique()

    if (length(top5) > 0) {
        # DoHeatmap requires scale.data for the plotted genes.
        # Re-scale just the marker genes to guarantee they are present.
        top5_present <- intersect(top5, rownames(seurat_obj))
        if (length(top5_present) > 0) {
            tryCatch({
                seurat_obj <- ScaleData(seurat_obj,
                                        features = top5_present,
                                        verbose  = FALSE)
            }, error=function(e) cat("  ScaleData warning:", e\$message, "\\n"))
        }

        # Downsample for heatmap performance
        n_cells_per_cl <- min(50, floor(500 / max(1, length(unique(Idents(seurat_obj))))))
        cells_use <- WhichCells(seurat_obj, downsample = n_cells_per_cl)
        obj_sub   <- subset(seurat_obj, cells = cells_use)

        # Only keep genes that made it into scale.data after ScaleData
        scaled_genes <- tryCatch(
            rownames(GetAssayData(obj_sub, layer="scale.data")),
            error=function(e) character(0)
        )
        features_plot <- intersect(top5_present, scaled_genes)

        if (length(features_plot) > 0) {
            p_heatmap <- DoHeatmap(
                obj_sub,
                features = features_plot,
                size     = 3
            ) + theme(axis.text.y = element_text(size=6))
            ggsave("plots/14_marker_heatmap.png", p_heatmap,
                   width=14, height=10, dpi=150)
        } else {
            cat("  Heatmap skipped: no marker genes in scale.data\\n")
        }
    }

    # ── 3. Dot plot of top 3 markers per cluster ──────────────────────────────
    top3 <- all_markers %>%
        group_by(cluster) %>%
        filter(p_val_adj < 0.05) %>%
        slice_max(order_by = avg_log2FC, n = 3) %>%
        pull(gene) %>%
        unique()

    if (length(top3) > 0 && length(top3) <= 80) {
        p_dot <- DotPlot(seurat_obj, features=top3) +
            RotatedAxis() +
            theme(axis.text.x = element_text(size=7, angle=45, hjust=1)) +
            labs(title="Top 3 Markers per Cluster")
        ggsave("plots/15_marker_dotplot.png", p_dot,
               width=max(12, length(top3)*0.3), height=8, dpi=150)
    }

    # ── 4. Volcano plot (cluster 0 vs rest) ───────────────────────────────────
    tryCatch({
        cluster0_markers <- FindMarkers(
            seurat_obj,
            ident.1    = levels(Idents(seurat_obj))[1],
            min.pct    = 0.1,
            logfc.threshold = 0,
            verbose    = FALSE
        )
        cluster0_markers\$gene <- rownames(cluster0_markers)
        cluster0_markers\$significant <- cluster0_markers\$p_val_adj < 0.05 &
                                          abs(cluster0_markers\$avg_log2FC) > 0.5

        p_volcano <- ggplot(cluster0_markers,
               aes(x=avg_log2FC, y=-log10(p_val_adj+1e-300),
                   color=significant, label=gene)) +
            geom_point(alpha=0.6, size=1) +
            scale_color_manual(values=c("grey60","firebrick")) +
            geom_vline(xintercept=c(-0.5, 0.5), linetype=2, color="navy") +
            geom_hline(yintercept=-log10(0.05), linetype=2, color="navy") +
            labs(title=paste("Volcano: Cluster",
                             levels(Idents(seurat_obj))[1], "vs Rest"),
                 x="avg log2FC", y="-log10(adj p-value)") +
            theme_bw() + theme(legend.position="none")

        # Label top genes
        top_up   <- head(cluster0_markers[cluster0_markers\$avg_log2FC > 0.5 &
                                           cluster0_markers\$p_val_adj  < 0.05, ], 10)
        top_down <- head(cluster0_markers[cluster0_markers\$avg_log2FC < -0.5 &
                                           cluster0_markers\$p_val_adj  < 0.05, ], 10)
        label_df <- rbind(top_up, top_down)
        if (nrow(label_df) > 0 && requireNamespace("ggrepel", quietly=TRUE)) {
            library(ggrepel)
            p_volcano <- p_volcano +
                geom_text_repel(data=label_df, aes(label=gene), size=2.5,
                                max.overlaps=20)
        }
        ggsave("plots/16_volcano_cluster0.png", p_volcano, width=9, height=7, dpi=150)
    }, error=function(e) cat("  Volcano plot skipped:", e\$message, "\\n"))

    # ── 5. Feature plots of top markers on UMAP ───────────────────────────────
    if ("umap" %in% names(seurat_obj@reductions) ||
        "wnn.umap" %in% names(seurat_obj@reductions)) {

        top1_each <- all_markers %>%
            group_by(cluster) %>%
            filter(p_val_adj < 0.05) %>%
            slice_max(order_by = avg_log2FC, n=1) %>%
            pull(gene) %>%
            unique() %>%
            head(9)

        red_use <- if("wnn.umap" %in% names(seurat_obj@reductions)) "wnn.umap" else "umap"

        if (length(top1_each) > 0) {
            p_feat <- FeaturePlot(seurat_obj, features=top1_each,
                                   reduction=red_use, ncol=3)
            ggsave("plots/17_top_marker_umap.png", p_feat,
                   width=15, height=ceiling(length(top1_each)/3)*5, dpi=150)
        }
    }

    # ── 6. Summary ────────────────────────────────────────────────────────────
    n_sig <- sum(all_markers\$p_val_adj < 0.05)
    summary_txt <- c(
        "=== DE SUMMARY ===",
        sprintf("Total markers tested  : %d", nrow(all_markers)),
        sprintf("Significant (padj<.05): %d", n_sig),
        sprintf("Clusters analyzed     : %d", length(unique(all_markers\$cluster))),
        "",
        "Top marker per cluster:",
        capture.output({
            all_markers %>%
                group_by(cluster) %>%
                filter(p_val_adj < 0.05) %>%
                slice_max(avg_log2FC, n=1) %>%
                select(cluster, gene, avg_log2FC, p_val_adj) %>%
                print(n=Inf)
        })
    )
    writeLines(summary_txt, "de_summary.txt")
    cat(paste(summary_txt, collapse="\\n"), "\\n")
    cat("=== DE COMPLETE ===\\n")
    """
}
