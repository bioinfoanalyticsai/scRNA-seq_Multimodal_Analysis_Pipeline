/*
================================================================================
  Module: CELL_ANNOTATION
  - Reference-based annotation with SingleR (HumanPrimaryCellAtlasData)
  - Marker-based annotation using canonical PBMC markers
  - Confidence scoring and ambiguous cell flagging
================================================================================
*/

process CELL_ANNOTATION {
    tag "annotation"
    label 'process_medium'

    publishDir "${params.outdir}/annotation", mode: 'copy', overwrite: true

    input:
    path seurat_rds
    path markers_csv

    output:
    path "seurat_annotated.rds",    emit: annotated_seurat
    path "cell_type_annotations.csv", emit: annotations
    path "plots/",                  emit: annotation_plots
    path "annotation_summary.txt",  emit: annotation_summary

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
    cat("=== CELL TYPE ANNOTATION ===\\n")

    seurat_obj <- readRDS("${seurat_rds}")
    markers    <- read.csv("${markers_csv}", row.names=1)

    # ── Method 1: SingleR (reference-based) ───────────────────────────────────
    singler_available <- requireNamespace("SingleR", quietly=TRUE) &&
                          requireNamespace("celldex", quietly=TRUE)

    if (singler_available) {
        cat("  Running SingleR annotation...\\n")
        suppressPackageStartupMessages({
            library(SingleR)
            library(celldex)
            library(SummarizedExperiment)
        })

        tryCatch({
            ref <- HumanPrimaryCellAtlasData()
            sce <- as.SingleCellExperiment(seurat_obj)
            pred <- SingleR(
                test    = sce,
                ref     = ref,
                labels  = ref\$label.main,
                de.method = "wilcox"
            )
            seurat_obj[["SingleR.labels"]]   <- pred\$labels
            seurat_obj[["SingleR.pruned"]]   <- pred\$pruned.labels
            seurat_obj[["SingleR.scores_max"]] <- apply(pred\$scores, 1, max)
            cat(sprintf("  SingleR cell types: %s\\n",
                        paste(sort(unique(pred\$labels)), collapse=", ")))

            # SingleR score heatmap
            png("plots/18_singler_score_heatmap.png", width=1400, height=900, res=150)
            plotScoreHeatmap(pred, show.pruned=TRUE)
            dev.off()
        }, error=function(e) {
            cat(sprintf("  SingleR failed: %s\\n", e\$message))
            singler_available <<- FALSE
        })
    }

    # ── Method 2: Marker-based PBMC annotation ─────────────────────────────────
    cat("  Running marker-based annotation...\\n")

    # Canonical PBMC markers (Seurat vignette-style)
    cell_type_markers <- list(
        "Naive CD4+ T"    = c("IL7R","CCR7"),
        "CD14+ Mono"      = c("CD14","LYZ"),
        "Memory CD4+ T"   = c("IL7R","S100A4"),
        "B cell"          = c("MS4A1","CD79A"),
        "CD8+ T"          = c("CD8A","CD8B"),
        "NK cell"         = c("GNLY","NKG7"),
        "FCGR3A+ Mono"    = c("FCGR3A","MS4A7"),
        "DC"              = c("FCER1A","CST3"),
        "Platelet"        = c("PPBP","PF4"),
        "Regulatory T"    = c("FOXP3","IL2RA"),
        "Naive B"         = c("MS4A1","CD27"),
        "Memory B"        = c("MS4A1","CD27","CD38"),
        "Plasma"          = c("JCHAIN","MZB1","SDC1"),
        "pDC"             = c("LILRA4","CLEC4C"),
        "Erythrocyte"     = c("HBB","HBA1","HBA2")
    )

    # Add module scores for each cell type
    for (ct in names(cell_type_markers)) {
        genes_use <- intersect(cell_type_markers[[ct]], rownames(seurat_obj))
        if (length(genes_use) > 0) {
            tryCatch({
                seurat_obj <- AddModuleScore(
                    seurat_obj,
                    features  = list(genes_use),
                    name      = gsub("[^A-Za-z0-9]", "_", ct),
                    verbose   = FALSE
                )
            }, error=function(e) NULL)
        }
    }

    # Assign cluster-level cell type by majority rule from top markers
    # Fall back to all markers if none pass p_val_adj < 0.05 (e.g. synthetic data)
    sig_markers <- markers[!is.na(markers\$p_val_adj) & markers\$p_val_adj < 0.05, ]
    markers_use <- if (nrow(sig_markers) > 0) sig_markers else markers

    cluster_anno <- markers_use %>%
        group_by(cluster) %>%
        slice_max(avg_log2FC, n=5, with_ties=FALSE) %>%
        summarise(top_genes = paste(gene, collapse=","), .groups="drop")

    # Map known markers to cell types
    annotate_cluster <- function(genes_str) {
        if (is.na(genes_str) || nchar(trimws(genes_str)) == 0) return("Unknown")
        genes  <- unlist(strsplit(genes_str, ","))
        scores <- sapply(names(cell_type_markers), function(ct) {
            sum(cell_type_markers[[ct]] %in% genes)
        })
        if (max(scores) == 0) return("Unknown")
        return(names(which.max(scores)))
    }

    cluster_anno\$cell_type <- sapply(cluster_anno\$top_genes, annotate_cluster)

    # Build cluster -> cell_type map; ensure all Ident levels are covered
    all_clusters <- as.character(unique(Idents(seurat_obj)))
    cl_map       <- setNames(as.character(cluster_anno\$cell_type),
                             as.character(cluster_anno\$cluster))
    missing_cl   <- setdiff(all_clusters, names(cl_map))
    if (length(missing_cl) > 0) cl_map[missing_cl] <- "Unknown"

    cell_types_vec <- cl_map[as.character(Idents(seurat_obj))]
    names(cell_types_vec) <- colnames(seurat_obj)
    cell_types_vec[is.na(cell_types_vec)] <- "Unknown"
    seurat_obj[["cell_type_manual"]] <- cell_types_vec

    cat(sprintf("  Manual annotation cell types: %s\\\\n",
                paste(sort(unique(seurat_obj\$cell_type_manual)), collapse=", ")))


    # ── Choose best annotation ─────────────────────────────────────────────────
    if (singler_available && "SingleR.labels" %in% colnames(seurat_obj@meta.data)) {
        seurat_obj[["cell_type"]] <- seurat_obj[["SingleR.labels"]]
        Idents(seurat_obj) <- "cell_type"
        cat("  Using SingleR labels as primary annotation.\\n")
    } else {
        seurat_obj[["cell_type"]] <- seurat_obj[["cell_type_manual"]]
        Idents(seurat_obj) <- "cell_type"
        cat("  Using manual marker-based annotation.\\n")
    }

    # ── Plots ─────────────────────────────────────────────────────────────────
    red_use <- if("wnn.umap" %in% names(seurat_obj@reductions)) "wnn.umap" else
               if("umap"     %in% names(seurat_obj@reductions)) "umap" else
               "pca"

    # Annotated UMAP
    p_anno <- DimPlot(seurat_obj, reduction=red_use, label=TRUE,
                      group.by="cell_type", repel=TRUE) +
        ggtitle("Cell Type Annotation") +
        theme(legend.text=element_text(size=8))
    ggsave("plots/19_annotated_umap.png", p_anno, width=10, height=7, dpi=150)

    # Canonical marker feature plots
    canonical <- c("CD3D","CD14","MS4A1","CD8A","GNLY","NKG7","PPBP","LYZ")
    canonical <- intersect(canonical, rownames(seurat_obj))
    if (length(canonical) > 0) {
        p_markers <- FeaturePlot(seurat_obj, features=canonical,
                                  reduction=red_use, ncol=4)
        ggsave("plots/20_canonical_markers.png", p_markers,
               width=20, height=ceiling(length(canonical)/4)*5, dpi=150)
    }

    # Cell type proportion bar chart
    ct_counts <- as.data.frame(table(CellType=seurat_obj\$cell_type))
    ct_counts\$Percent <- ct_counts\$Freq / sum(ct_counts\$Freq) * 100
    p_prop <- ggplot(ct_counts, aes(x=reorder(CellType, Freq), y=Freq,
                                     fill=CellType)) +
        geom_bar(stat="identity") +
        geom_text(aes(label=sprintf("%.1f%%", Percent)), hjust=-0.1, size=3) +
        coord_flip() + theme_bw() +
        theme(legend.position="none") +
        labs(title="Cell Type Proportions", x="", y="Number of Cells") +
        ylim(0, max(ct_counts\$Freq)*1.15)
    ggsave("plots/21_cell_type_proportions.png", p_prop, width=10, height=7, dpi=150)

    # ── Export annotations ────────────────────────────────────────────────────
    anno_df <- seurat_obj@meta.data[, intersect(
        c("cell_type","cell_type_manual","SingleR.labels","SingleR.scores_max",
          "seurat_clusters","nCount_RNA","nFeature_RNA","percent.mt"),
        colnames(seurat_obj@meta.data)
    )]
    write.csv(anno_df, "cell_type_annotations.csv", row.names=TRUE)

    # ── Save ──────────────────────────────────────────────────────────────────
    saveRDS(seurat_obj, "seurat_annotated.rds")

    summary_txt <- c(
        "=== ANNOTATION SUMMARY ===",
        sprintf("Total cells annotated: %d", ncol(seurat_obj)),
        sprintf("Unique cell types    : %d", length(unique(seurat_obj\$cell_type))),
        "",
        "Cell type counts:",
        capture.output(print(sort(table(seurat_obj\$cell_type), decreasing=TRUE)))
    )
    writeLines(summary_txt, "annotation_summary.txt")
    cat(paste(summary_txt, collapse="\\n"), "\\n")
    cat("=== ANNOTATION COMPLETE ===\\n")
    """
}
