/*
================================================================================
  Module: GENERATE_REPORT
  Generates an interactive HTML report using R Markdown / knitr
================================================================================
*/

process GENERATE_REPORT {
    tag "report"
    label 'process_medium'

    publishDir "${params.outdir}/report", mode: 'copy', overwrite: true

    input:
    path seurat_rds
    path markers_csv
    path qc_metrics_csv

    output:
    path "scRNA_pipeline_report.html",  emit: html_report
    path "pipeline_summary.txt",        emit: summary

    script:
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages({
        library(Seurat)
        library(ggplot2)
        library(dplyr)
        library(patchwork)
    })

    cat("=== GENERATING REPORT ===\\n")
    seurat_obj <- readRDS("${seurat_rds}")
    markers    <- tryCatch(read.csv("${markers_csv}", row.names=1),
                           error=function(e) data.frame())
    qc_metrics <- tryCatch(read.csv("${qc_metrics_csv}", row.names=1),
                           error=function(e) data.frame())

    # ── Collect stats ─────────────────────────────────────────────────────────
    n_cells       <- ncol(seurat_obj)
    n_genes       <- nrow(seurat_obj)
    n_clusters    <- length(unique(Idents(seurat_obj)))
    med_nfeat     <- round(median(seurat_obj\$nFeature_RNA))
    med_ncount    <- round(median(seurat_obj\$nCount_RNA))
    med_mt        <- round(median(seurat_obj\$percent.mt), 2)
    # Use cell_type if annotated, else fall back to seurat_clusters
    ct_col   <- if ("cell_type" %in% colnames(seurat_obj@meta.data))
                    "cell_type" else "seurat_clusters"
    ct_table <- sort(table(seurat_obj@meta.data[[ct_col]]), decreasing=TRUE)
    n_cell_types  <- length(ct_table)
    n_markers     <- nrow(markers)
    reductions    <- names(seurat_obj@reductions)
    assays        <- names(seurat_obj@assays)

    # ── Create summary figures for report ─────────────────────────────────────
    dir.create("report_figs", showWarnings=FALSE)

    red_use <- if("wnn.umap" %in% reductions) "wnn.umap" else
               if("umap"     %in% reductions) "umap" else "pca"

    p1 <- tryCatch(
        DimPlot(seurat_obj, reduction=red_use, group.by=ct_col,
                label=TRUE, repel=TRUE, pt.size=0.4) +
        ggtitle("Cell Type Annotation") +
        theme(legend.text=element_text(size=7)),
        error=function(e) DimPlot(seurat_obj, reduction=red_use,
                                  label=TRUE, pt.size=0.4) +
                          ggtitle("Clusters")
    )

    p2 <- DimPlot(seurat_obj, reduction=red_use, group.by="seurat_clusters",
                  label=TRUE, pt.size=0.4) +
          ggtitle("Unsupervised Clusters")

    ggsave("report_figs/summary_umap.png", p1 + p2, width=16, height=6, dpi=150)

    # Cell type proportions
    ct_df <- as.data.frame(ct_table, stringsAsFactors=FALSE)
    # as.data.frame(table()) always gives Var1+Freq; rename safely
    if (ncol(ct_df) == 2) colnames(ct_df) <- c("CellType","Count")
    if (ncol(ct_df) == 1) { ct_df\$CellType <- rownames(ct_df); colnames(ct_df)[1] <- "Count" }
    ct_df\$Pct <- round(ct_df\$Count/sum(ct_df\$Count)*100, 1)

    p3 <- ggplot(ct_df, aes(x="", y=Count, fill=CellType)) +
        geom_bar(stat="identity", width=1) +
        coord_polar("y") +
        theme_void() +
        labs(title="Cell Type Composition")
    ggsave("report_figs/pie_chart.png", p3, width=8, height=6, dpi=150)

    # QC violin
    p4 <- VlnPlot(seurat_obj,
                   features=c("nFeature_RNA","nCount_RNA","percent.mt"),
                   ncol=3, pt.size=0, group.by="cell_type") &
          theme(axis.text.x=element_text(angle=45, hjust=1, size=7))
    ggsave("report_figs/qc_by_celltype.png", p4, width=14, height=5, dpi=150)

    # Top markers dotplot
    if (nrow(markers) > 0) {
        top2 <- markers %>%
            filter(p_val_adj < 0.05) %>%
            group_by(cluster) %>%
            slice_max(avg_log2FC, n=2) %>%
            pull(gene) %>% unique() %>% head(40)
        if (length(top2) > 0) {
            p5 <- DotPlot(seurat_obj, features=top2) +
                RotatedAxis() +
                theme(axis.text.x=element_text(size=7, angle=45, hjust=1))
            ggsave("report_figs/top_markers_dot.png", p5,
                   width=max(12, length(top2)*0.35), height=8, dpi=150)
        }
    }

    # ── Write HTML report ─────────────────────────────────────────────────────
    encode_img <- function(path) {
        if (!file.exists(path)) return("")
        b64 <- base64enc::base64encode(path)
        sprintf('<img src="data:image/png;base64,%s" style="max-width:100%%;border-radius:8px;"/>', b64)
    }

    img_umap    <- encode_img("report_figs/summary_umap.png")
    img_pie     <- encode_img("report_figs/pie_chart.png")
    img_qc      <- encode_img("report_figs/qc_by_celltype.png")
    img_markers <- encode_img("report_figs/top_markers_dot.png")

    ct_rows <- paste(
        sapply(seq_len(nrow(ct_df)), function(i) {
            sprintf("<tr><td>%s</td><td>%d</td><td>%.1f%%</td></tr>",
                    ct_df\$CellType[i], ct_df\$Count[i], ct_df\$Pct[i])
        }), collapse="\\n")

    html <- sprintf('<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>scRNA-seq Pipeline Report</title>
<style>
  * { box-sizing: border-box; margin: 0; padding: 0; }
  body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
         background: #f8f9fa; color: #333; }
  .header { background: linear-gradient(135deg, #1a3a5c, #2e86ab);
            color: white; padding: 40px; text-align: center; }
  .header h1 { font-size: 2.2em; margin-bottom: 8px; }
  .header p  { opacity: 0.85; font-size: 1.05em; }
  .container { max-width: 1200px; margin: 30px auto; padding: 0 20px; }
  .stats-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
                gap: 16px; margin: 24px 0; }
  .stat-card { background: white; border-radius: 12px; padding: 20px;
               text-align: center; box-shadow: 0 2px 8px rgba(0,0,0,0.08);
               border-top: 4px solid #2e86ab; }
  .stat-card .value { font-size: 2.2em; font-weight: 700; color: #2e86ab; }
  .stat-card .label { font-size: 0.85em; color: #666; margin-top: 4px; }
  .section { background: white; border-radius: 12px; padding: 28px;
             margin: 20px 0; box-shadow: 0 2px 8px rgba(0,0,0,0.08); }
  .section h2 { color: #1a3a5c; font-size: 1.4em; margin-bottom: 16px;
                padding-bottom: 10px; border-bottom: 2px solid #e9ecef; }
  .section h3 { color: #2e86ab; font-size: 1.1em; margin: 16px 0 10px; }
  .figure   { text-align: center; margin: 20px 0; }
  .figure img { max-width: 100%%; border-radius: 8px;
                box-shadow: 0 2px 10px rgba(0,0,0,0.1); }
  table { width: 100%%; border-collapse: collapse; margin: 12px 0; font-size: 0.9em; }
  th { background: #1a3a5c; color: white; padding: 10px 14px; text-align: left; }
  td { padding: 9px 14px; border-bottom: 1px solid #eee; }
  tr:hover td { background: #f0f7ff; }
  .badge { display: inline-block; padding: 3px 10px; border-radius: 20px;
           font-size: 0.8em; font-weight: 600; background: #e3f2fd; color: #1565c0; }
  .footer { text-align: center; padding: 30px; color: #888; font-size: 0.85em; }
  .pipeline-steps { display: flex; flex-wrap: wrap; gap: 8px; margin: 12px 0; }
  .step { background: #e8f5e9; color: #2e7d32; padding: 5px 14px;
          border-radius: 20px; font-size: 0.85em; font-weight: 500; }
</style>
</head>
<body>

<div class="header">
  <h1>🔬 scRNA-seq &amp; Multimodal Analysis Report</h1>
  <p>Generated: %s &nbsp;|&nbsp; Pipeline: Nextflow + Seurat v5</p>
</div>

<div class="container">

  <!-- Key Statistics -->
  <div class="stats-grid">
    <div class="stat-card"><div class="value">%s</div><div class="label">Cells Analyzed</div></div>
    <div class="stat-card"><div class="value">%s</div><div class="label">Genes Detected</div></div>
    <div class="stat-card"><div class="value">%d</div><div class="label">Clusters</div></div>
    <div class="stat-card"><div class="value">%d</div><div class="label">Cell Types</div></div>
    <div class="stat-card"><div class="value">%d</div><div class="label">Assays</div></div>
    <div class="stat-card"><div class="value">%s</div><div class="label">Median Genes/Cell</div></div>
    <div class="stat-card"><div class="value">%.1f%%</div><div class="label">Median %%MT</div></div>
    <div class="stat-card"><div class="value">%d</div><div class="label">DE Markers</div></div>
  </div>

  <!-- Pipeline -->
  <div class="section">
    <h2>📋 Pipeline Overview</h2>
    <div class="pipeline-steps">
      <span class="step">✅ 1. Data Download</span>
      <span class="step">✅ 2. QC &amp; Filter</span>
      <span class="step">✅ 3. Normalization</span>
      <span class="step">✅ 4. PCA + UMAP</span>
      <span class="step">✅ 5. Clustering</span>
      <span class="step">✅ 6. Multimodal WNN</span>
      <span class="step">✅ 7. Diff. Expression</span>
      <span class="step">✅ 8. Cell Annotation</span>
      <span class="step">✅ 9. Trajectory</span>
    </div>
    <h3>Assays Processed</h3>
    <p>%s</p>
    <h3>Reductions Computed</h3>
    <p>%s</p>
  </div>

  <!-- UMAP Visualization -->
  <div class="section">
    <h2>🗺️ Dimensionality Reduction &amp; Clustering</h2>
    <div class="figure">%s</div>
  </div>

  <!-- Cell Types -->
  <div class="section">
    <h2>🏷️ Cell Type Annotation</h2>
    <div style="display:grid; grid-template-columns:1fr 1fr; gap:20px; align-items:start;">
      <div>
        <h3>Cell Type Composition</h3>
        <div class="figure">%s</div>
      </div>
      <div>
        <h3>Cell Type Counts</h3>
        <table>
          <tr><th>Cell Type</th><th>Count</th><th>Percent</th></tr>
          %s
        </table>
      </div>
    </div>
  </div>

  <!-- QC -->
  <div class="section">
    <h2>📊 Quality Metrics by Cell Type</h2>
    <p>Median Features: <span class="badge">%s genes</span>
       &nbsp; Median UMIs: <span class="badge">%s counts</span>
       &nbsp; Median %%MT: <span class="badge">%.2f%%</span></p>
    <div class="figure">%s</div>
  </div>

  <!-- Markers -->
  <div class="section">
    <h2>🧬 Differentially Expressed Markers</h2>
    <div class="figure">%s</div>
  </div>

</div>
<div class="footer">
  <p>scRNA-seq &amp; Multimodal Analysis Pipeline | Seurat | Nextflow</p>
</div>
</body>
</html>',
        format(Sys.time(), "%Y-%m-%d %H:%M"),
        format(n_cells, big.mark=","),
        format(n_genes, big.mark=","),
        n_clusters,
        n_cell_types,
        length(assays),
        format(med_nfeat, big.mark=","),
        med_mt,
        n_markers,
        paste(assays, collapse=", "),
        paste(reductions, collapse=", "),
        img_umap,
        img_pie,
        ct_rows,
        format(med_nfeat, big.mark=","),
        format(med_ncount, big.mark=","),
        med_mt,
        img_qc,
        img_markers
    )

    writeLines(html, "scRNA_pipeline_report.html")

    # Plain-text summary
    summary_txt <- c(
        "=== PIPELINE SUMMARY ===",
        sprintf("Run date         : %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
        sprintf("Cells analyzed   : %d", n_cells),
        sprintf("Genes detected   : %d", n_genes),
        sprintf("Assays           : %s", paste(assays, collapse=", ")),
        sprintf("Reductions       : %s", paste(reductions, collapse=", ")),
        sprintf("Clusters         : %d", n_clusters),
        sprintf("Cell types       : %d", n_cell_types),
        sprintf("DE markers       : %d", n_markers),
        sprintf("Median nFeature  : %d", med_nfeat),
        sprintf("Median nCount    : %d", med_ncount),
        sprintf("Median %%MT       : %.2f%%", med_mt)
    )
    writeLines(summary_txt, "pipeline_summary.txt")
    cat(paste(summary_txt, collapse="\\n"), "\\n")
    cat("=== REPORT COMPLETE ===\\n")
    cat("  Output: scRNA_pipeline_report.html\\n")
    """
}
