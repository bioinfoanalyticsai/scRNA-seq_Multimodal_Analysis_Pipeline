/*
================================================================================
  Module: QC_AND_FILTER
  Performs quality control and filtering on scRNA-seq data using Seurat.
  - Calculates mitochondrial/ribosomal gene percentages
  - Filters cells by nFeature, nCount, and %MT thresholds
  - Detects doublets with DoubletFinder
  - Outputs QC plots and filtered Seurat objects
================================================================================
*/

process QC_AND_FILTER {
    tag "QC"
    label 'process_medium'

    publishDir "${params.outdir}/qc", mode: 'copy', overwrite: true

    input:
    path rna_matrix
    path atac_fragments
    val  min_cells
    val  min_features
    val  max_features
    val  max_mt_percent
    val  min_count

    output:
    path "seurat_rna_filtered.rds",   emit: seurat_rna
    path "seurat_atac_filtered.rds",  emit: seurat_atac,    optional: true
    path "qc_metrics.csv",            emit: qc_metrics
    path "plots/",                    emit: qc_plots
    path "qc_summary.txt",            emit: qc_summary

    script:
    """
    #!/usr/bin/env Rscript
    # ── Libraries ────────────────────────────────────────────────────────────
    suppressPackageStartupMessages({
        library(Seurat)
        library(ggplot2)
        library(dplyr)
        library(Matrix)
        library(patchwork)
    })

    set.seed(42)
    dir.create("plots", showWarnings = FALSE)

    cat("=== QC AND FILTERING ===\\n")

    # ── 1. Load RNA data ──────────────────────────────────────────────────────
    cat(sprintf("Loading RNA matrix from: %s\\n", "${rna_matrix}"))
    cat(paste("Files:", paste(list.files("${rna_matrix}"), collapse=", "), "\\n"))
    # Ensure files are gzipped (Read10X requires .gz in Seurat v5)
    rna_dir <- "${rna_matrix}"
    for (plain_f in c("matrix.mtx","barcodes.tsv","features.tsv")) {
        fp <- file.path(rna_dir, plain_f)
        if (file.exists(fp) && !file.exists(paste0(fp, ".gz"))) {
            system(paste("gzip -f", fp))
        }
    }
    counts <- Read10X(data.dir = rna_dir)

    # Handle multi-modal 10X output
    if (is.list(counts)) {
        rna_counts <- counts[["Gene Expression"]]
        cat("  Multi-modal 10X detected. Using Gene Expression matrix.\\n")
    } else {
        rna_counts <- counts
    }

    # Create Seurat object
    seurat_obj <- CreateSeuratObject(
        counts    = rna_counts,
        min.cells = ${min_cells},
        min.features = ${min_features},
        project   = "scRNA_pipeline"
    )
    cat(sprintf("  Cells after min.cells/min.features filter: %d\\n", ncol(seurat_obj)))

    # ── 2. Calculate QC metrics ───────────────────────────────────────────────
    # Mitochondrial genes
    mt_pattern <- "^MT-|^mt-"
    seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = mt_pattern)

    # Ribosomal genes
    rb_pattern <- "^RPS|^RPL|^Rps|^Rpl"
    seurat_obj[["percent.rb"]] <- PercentageFeatureSet(seurat_obj, pattern = rb_pattern)

    # Log10 genes per UMI (complexity)
    seurat_obj[["log10GenesPerUMI"]] <- log10(seurat_obj\$nFeature_RNA) /
                                         log10(seurat_obj\$nCount_RNA)

    # ── 3. Save pre-filter QC metrics ─────────────────────────────────────────
    qc_df <- seurat_obj@meta.data[, c("nCount_RNA","nFeature_RNA",
                                       "percent.mt","percent.rb",
                                       "log10GenesPerUMI")]
    write.csv(qc_df, "qc_metrics.csv", row.names = TRUE)

    # ── 4. QC Plots (pre-filter) ──────────────────────────────────────────────
    # Violin plots
    p_vln <- VlnPlot(
        seurat_obj,
        features = c("nFeature_RNA","nCount_RNA","percent.mt","percent.rb"),
        ncol = 4, pt.size = 0.1
    ) + plot_annotation(title = "QC Metrics (Pre-filter)")

    ggsave("plots/01_qc_violin_prefilter.png", p_vln,
           width = 16, height = 5, dpi = 150)

    # Scatter: nCount vs percent.mt
    p_scatter1 <- FeatureScatter(seurat_obj, "nCount_RNA", "percent.mt") +
                  geom_hline(yintercept = ${max_mt_percent}, color="red", linetype=2)
    p_scatter2 <- FeatureScatter(seurat_obj, "nCount_RNA", "nFeature_RNA") +
                  geom_hline(yintercept = c(${min_features}, ${max_features}),
                             color="red", linetype=2)

    ggsave("plots/02_qc_scatter.png",
           p_scatter1 + p_scatter2, width = 12, height = 5, dpi = 150)

    # nFeature histogram
    p_hist <- ggplot(seurat_obj@meta.data, aes(x = nFeature_RNA)) +
        geom_histogram(bins = 100, fill = "steelblue", color = "white") +
        geom_vline(xintercept = c(${min_features}, ${max_features}),
                   color = "red", linetype = 2) +
        labs(title = "nFeature_RNA Distribution",
             x = "Number of Genes", y = "Cell Count") +
        theme_bw()
    ggsave("plots/03_nfeature_hist.png", p_hist, width = 8, height = 5, dpi = 150)

    # ── 5. Filter Cells ───────────────────────────────────────────────────────
    cells_before <- ncol(seurat_obj)
    seurat_obj <- subset(
        seurat_obj,
        subset = nFeature_RNA >= ${min_features} &
                 nFeature_RNA <= ${max_features} &
                 nCount_RNA   >= ${min_count}    &
                 percent.mt   <  ${max_mt_percent}
    )
    cells_after <- ncol(seurat_obj)
    cat(sprintf("  Cells removed by QC filter: %d -> %d (removed: %d)\\n",
                cells_before, cells_after, cells_before - cells_after))

    # ── 6. Doublet Detection (DoubletFinder) ─────────────────────────────────
    # Quick pre-processing for doublet detection
    seurat_obj_tmp <- seurat_obj %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
        ScaleData(verbose = FALSE) %>%
        RunPCA(npcs = 20, verbose = FALSE)

    tryCatch({
        if (requireNamespace("DoubletFinder", quietly=TRUE)) {
            library(DoubletFinder)
            sweep_res <- paramSweep(seurat_obj_tmp, PCs = 1:20, sct = FALSE)
            sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
            bcmvn <- find.pK(sweep_stats)
            pK_val <- as.numeric(as.character(bcmvn\$pK[which.max(bcmvn\$BCmetric)]))
            nExp_poi <- round(0.075 * nrow(seurat_obj@meta.data))

            seurat_obj <- doubletFinder(
                seurat_obj_tmp,
                PCs = 1:20, pN = 0.25, pK = pK_val,
                nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE
            )
            df_col <- grep("DF.classifications", colnames(seurat_obj@meta.data), value=TRUE)
            cat(sprintf("  DoubletFinder identified %d doublets\\n",
                        sum(seurat_obj@meta.data[[df_col]] == "Doublet")))
            seurat_obj <- subset(seurat_obj,
                                 subset = .data[[df_col]] == "Singlet")
        } else {
            cat("  DoubletFinder not available; skipping doublet removal\\n")
        }
    }, error = function(e) {
        cat(sprintf("  DoubletFinder warning: %s\\n", e\$message))
    })

    # ── 7. Post-filter QC plot ────────────────────────────────────────────────
    p_vln_post <- VlnPlot(
        seurat_obj,
        features = c("nFeature_RNA","nCount_RNA","percent.mt","percent.rb"),
        ncol = 4, pt.size = 0.1
    ) + plot_annotation(title = "QC Metrics (Post-filter)")
    ggsave("plots/04_qc_violin_postfilter.png", p_vln_post,
           width = 16, height = 5, dpi = 150)

    # ── 8. Save Seurat RNA object ─────────────────────────────────────────────
    saveRDS(seurat_obj, "seurat_rna_filtered.rds")
    cat(sprintf("  Final RNA Seurat object: %d cells x %d genes\\n",
                ncol(seurat_obj), nrow(seurat_obj)))

    # ── 9. Process ATAC (if available) ───────────────────────────────────────
    atac_dir <- "${atac_fragments}"
    frag_file <- file.path(atac_dir, "fragments.tsv.gz")

    if (file.exists(frag_file) && requireNamespace("Signac", quietly=TRUE)) {
        cat("Processing ATAC data with Signac...\\n")
        suppressPackageStartupMessages(library(Signac))

        tryCatch({
            chrom_assay <- CreateChromatinAssay(
                fragments = frag_file,
                sep       = c(":", "-"),
                min.cells = 10,
                min.features = 200
            )
            seurat_atac <- CreateSeuratObject(
                counts  = chrom_assay,
                assay   = "ATAC",
                project = "scATAC_pipeline"
            )
            # QC metrics for ATAC
            seurat_atac <- NucleosomeSignal(seurat_atac)
            seurat_atac <- TSSEnrichment(seurat_atac)
            seurat_atac[["pct_reads_in_peaks"]] <-
                seurat_atac\$peak_region_fragments / seurat_atac\$passed_filters * 100

            # Filter ATAC
            seurat_atac <- subset(
                seurat_atac,
                subset = nucleosome_signal < 4 &
                         TSS.enrichment     > 2 &
                         pct_reads_in_peaks > 15
            )
            saveRDS(seurat_atac, "seurat_atac_filtered.rds")
            cat(sprintf("  ATAC Seurat object: %d cells\\n", ncol(seurat_atac)))
        }, error = function(e) {
            cat(sprintf("  ATAC processing failed: %s\\n", e\$message))
            saveRDS(NULL, "seurat_atac_filtered.rds")
        })
    } else {
        cat("  No ATAC fragments found or Signac not available; skipping ATAC.\\n")
        # Create placeholder
        saveRDS(NULL, "seurat_atac_filtered.rds")
    }

    # ── 10. Summary ───────────────────────────────────────────────────────────
    summary_txt <- c(
        "=== QC SUMMARY ===",
        sprintf("Cells before filter : %d", cells_before),
        sprintf("Cells after filter  : %d", ncol(seurat_obj)),
        sprintf("Genes retained      : %d", nrow(seurat_obj)),
        sprintf("Median nFeature_RNA : %.0f", median(seurat_obj\$nFeature_RNA)),
        sprintf("Median nCount_RNA   : %.0f", median(seurat_obj\$nCount_RNA)),
        sprintf("Median %%MT          : %.2f", median(seurat_obj\$percent.mt))
    )
    writeLines(summary_txt, "qc_summary.txt")
    cat(paste(summary_txt, collapse="\\n"), "\\n")
    cat("=== QC COMPLETE ===\\n")
    """
}
