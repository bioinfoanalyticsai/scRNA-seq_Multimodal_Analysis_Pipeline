#!/usr/bin/env Rscript
# =============================================================================
# Standalone Unit Test Suite for Seurat scRNA-seq Pipeline
# Run with: Rscript tests/run_tests.R
# Or with testthat: testthat::test_file("tests/run_tests.R")
# =============================================================================

suppressPackageStartupMessages({
    library(testthat)
    library(Seurat)
    library(Matrix)
    library(dplyr)
})

cat("╔══════════════════════════════════════════════════╗\n")
cat("║     Seurat Pipeline Unit Tests                   ║\n")
cat("╚══════════════════════════════════════════════════╝\n\n")

# =============================================================================
# TEST FIXTURES
# =============================================================================

#' Create a synthetic Seurat object for testing
#' @param n_cells Number of cells
#' @param n_genes Number of genes
#' @param n_clusters Number of simulated clusters
#' @param add_mt Add mitochondrial genes
#' @param seed Random seed
make_test_seurat <- function(n_cells = 200, n_genes = 500, n_clusters = 4,
                              add_mt = TRUE, seed = 42) {
    set.seed(seed)
    gene_names <- paste0("Gene", seq_len(n_genes))
    barcodes   <- paste0("CELL", seq_len(n_cells), "-1")

    if (add_mt) {
        gene_names[1:10] <- paste0("MT-", c("CO1","CO2","CO3","ND1","ND2",
                                             "ND3","ND4","ND5","ND6","ATP6"))
    }

    counts <- matrix(rpois(n_genes * n_cells, lambda = 0.5),
                     nrow = n_genes, ncol = n_cells)
    for (cl in seq_len(n_clusters)) {
        cl_cells <- seq((cl - 1) * floor(n_cells / n_clusters) + 1,
                         cl * floor(n_cells / n_clusters))
        m_genes  <- seq((cl - 1) * 20 + 11, min(cl * 20 + 10, n_genes))
        counts[m_genes, cl_cells] <-
            counts[m_genes, cl_cells] +
            rpois(length(m_genes) * length(cl_cells), lambda = 8)
    }

    counts_sp <- Matrix(counts, sparse = TRUE)
    rownames(counts_sp) <- gene_names
    colnames(counts_sp) <- barcodes

    so <- CreateSeuratObject(counts = counts_sp, min.cells = 1,
                              min.features = 10, project = "TestProject")
    so[["percent.mt"]] <- PercentageFeatureSet(so, pattern = "^MT-")
    so
}

#' Full pipeline shortcut
run_pipeline <- function(so, n_pcs = 10, res = 0.5) {
    so %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(nfeatures = 200, verbose = FALSE) %>%
        ScaleData(verbose = FALSE) %>%
        RunPCA(npcs = n_pcs, verbose = FALSE) %>%
        FindNeighbors(dims = 1:n_pcs, verbose = FALSE) %>%
        FindClusters(resolution = res, verbose = FALSE) %>%
        RunUMAP(dims = 1:n_pcs, verbose = FALSE)
}

# =============================================================================
# SUITE 1 — Object Creation & Data Integrity
# =============================================================================

try_test("[S1.1] CreateSeuratObject returns valid Seurat object", {
    so <- make_test_seurat(n_cells = 100, n_genes = 200)
    expect_s4_class(so, "Seurat")
    expect_gt(ncol(so), 0)
    expect_gt(nrow(so), 0)
    expect_true("RNA" %in% names(so@assays))
})

try_test("[S1.2] min.cells filters out rare genes", {
    set.seed(99)
    n_g <- 100; n_c <- 80
    m <- matrix(0, n_g, n_c)
    m[1, 1:2] <- 5          # gene 1: only 2 cells
    m[2:n_g,] <- rpois((n_g - 1) * n_c, 1)
    sp <- Matrix(m, sparse = TRUE)
    rownames(sp) <- paste0("G", seq_len(n_g))
    colnames(sp) <- paste0("C", seq_len(n_c))
    so <- CreateSeuratObject(sp, min.cells = 5)
    expect_false("G1" %in% rownames(so))
    expect_true("G2"  %in% rownames(so))
})

try_test("[S1.3] Count matrix is non-negative integer sparse matrix", {
    so <- make_test_seurat()
    m  <- GetAssayData(so, slot = "counts")
    expect_true(is(m, "sparseMatrix"))
    expect_true(all(m >= 0))
    expect_true(all(m == floor(m)))
})

try_test("[S1.4] Cell barcodes are unique", {
    so <- make_test_seurat(n_cells = 300)
    expect_equal(length(unique(colnames(so))), ncol(so))
})

try_test("[S1.5] Gene names are unique", {
    so <- make_test_seurat(n_cells = 100, n_genes = 400)
    expect_equal(length(unique(rownames(so))), nrow(so))
})

try_test("[S1.6] nCount_RNA equals column sums of count matrix", {
    so <- make_test_seurat(n_cells = 50)
    m  <- GetAssayData(so, slot = "counts")
    expect_equal(as.integer(so$nCount_RNA),
                 as.integer(Matrix::colSums(m)[colnames(so)]))
})

try_test("[S1.7] nFeature_RNA equals number of non-zero genes per cell", {
    so <- make_test_seurat(n_cells = 50, n_genes = 100)
    m  <- GetAssayData(so, slot = "counts")
    expected <- Matrix::colSums(m > 0)
    actual   <- so$nFeature_RNA
    shared   <- intersect(names(expected), names(actual))
    expect_equal(as.integer(expected[shared]), as.integer(actual[shared]))
})

# =============================================================================
# SUITE 2 — QC Metrics
# =============================================================================

try_test("[S2.1] percent.mt is in [0, 100]", {
    so <- make_test_seurat(add_mt = TRUE)
    expect_true(all(so$percent.mt >= 0))
    expect_true(all(so$percent.mt <= 100))
})

try_test("[S2.2] percent.mt is 0 when no MT genes present", {
    so <- make_test_seurat(add_mt = FALSE)
    so[["percent.mt"]] <- PercentageFeatureSet(so, pattern = "^MT-")
    expect_true(all(so$percent.mt == 0))
})

try_test("[S2.3] Subset correctly removes low-quality cells", {
    so <- make_test_seurat(n_cells = 200)
    so@meta.data[1:20, "percent.mt"] <- 80
    n_before <- ncol(so)
    so_f     <- subset(so, subset = percent.mt < 25)
    expect_lt(ncol(so_f), n_before)
    expect_true(all(so_f$percent.mt < 25))
})

try_test("[S2.4] log10(genes/UMI) complexity score is in (0, 1]", {
    so <- make_test_seurat(n_cells = 150)
    so[["complexity"]] <- log10(so$nFeature_RNA) / log10(so$nCount_RNA)
    valid <- so$nCount_RNA > 1
    expect_true(all(so$complexity[valid] > 0))
    expect_true(all(so$complexity[valid] <= 1.001))  # allow float tolerance
})

try_test("[S2.5] Filtering by nFeature removes correct cells", {
    so <- make_test_seurat(n_cells = 200, n_genes = 300)
    thr_lo <- quantile(so$nFeature_RNA, 0.1)
    thr_hi <- quantile(so$nFeature_RNA, 0.9)
    so_f   <- subset(so, subset = nFeature_RNA >= thr_lo & nFeature_RNA <= thr_hi)
    expect_true(all(so_f$nFeature_RNA >= thr_lo))
    expect_true(all(so_f$nFeature_RNA <= thr_hi))
})

# =============================================================================
# SUITE 3 — Normalization
# =============================================================================

try_test("[S3.1] LogNormalize: cell totals equal scale.factor", {
    so <- make_test_seurat(n_cells = 100)
    so <- NormalizeData(so, normalization.method = "LogNormalize",
                        scale.factor = 10000, verbose = FALSE)
    norm_lin <- expm1(GetAssayData(so, slot = "data"))
    col_tots <- Matrix::colSums(norm_lin)
    expect_true(all(abs(col_tots - 10000) < 1e-6))
})

try_test("[S3.2] Normalized data is non-negative", {
    so <- make_test_seurat() %>% NormalizeData(verbose = FALSE)
    expect_true(all(GetAssayData(so, slot = "data") >= 0))
})

try_test("[S3.3] FindVariableFeatures returns exact n features", {
    so <- make_test_seurat(n_cells = 200, n_genes = 800) %>%
        NormalizeData(verbose = FALSE)
    for (n in c(100, 300, 500)) {
        so2 <- FindVariableFeatures(so, nfeatures = n, verbose = FALSE)
        expect_equal(length(VariableFeatures(so2)), n,
                     info = sprintf("nfeatures = %d", n))
    }
})

try_test("[S3.4] ScaleData: features have ~zero mean", {
    so <- make_test_seurat(n_cells = 200, n_genes = 300) %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(nfeatures = 100, verbose = FALSE) %>%
        ScaleData(verbose = FALSE)
    scaled     <- GetAssayData(so, slot = "scale.data")
    gene_means <- rowMeans(scaled)
    expect_true(all(abs(gene_means) < 0.15))
})

try_test("[S3.5] ScaleData: features have ~unit variance", {
    so <- make_test_seurat(n_cells = 200, n_genes = 300) %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(nfeatures = 100, verbose = FALSE) %>%
        ScaleData(verbose = FALSE)
    scaled   <- GetAssayData(so, slot = "scale.data")
    gene_sds <- apply(scaled, 1, sd)
    expect_true(all(abs(gene_sds - 1) < 0.15))
})

try_test("[S3.6] CLR normalization is valid for ADT", {
    so <- make_test_seurat(n_cells = 100)
    set.seed(5)
    adt <- Matrix(matrix(rpois(20 * 100, 10), 20, 100), sparse = TRUE)
    rownames(adt) <- paste0("Prot", 1:20)
    colnames(adt) <- colnames(so)
    so[["ADT"]] <- CreateAssayObject(counts = adt)
    DefaultAssay(so) <- "ADT"
    so <- NormalizeData(so, normalization.method = "CLR", margin = 2,
                        verbose = FALSE)
    clr_data <- GetAssayData(so, slot = "data", assay = "ADT")
    expect_false(any(is.nan(clr_data)))
    expect_false(any(is.infinite(clr_data)))
})

# =============================================================================
# SUITE 4 — Dimensionality Reduction
# =============================================================================

try_test("[S4.1] RunPCA produces correct embedding dimensions", {
    so <- make_test_seurat(n_cells = 200, n_genes = 500) %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(nfeatures = 200, verbose = FALSE) %>%
        ScaleData(verbose = FALSE) %>%
        RunPCA(npcs = 20, verbose = FALSE)
    emb <- Embeddings(so, "pca")
    expect_equal(nrow(emb), ncol(so))
    expect_equal(ncol(emb), 20)
})

try_test("[S4.2] UMAP produces 2D embedding without NAs", {
    so <- make_test_seurat(n_cells = 200) %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(verbose = FALSE) %>%
        ScaleData(verbose = FALSE) %>%
        RunPCA(npcs = 10, verbose = FALSE) %>%
        RunUMAP(dims = 1:10, verbose = FALSE)
    emb <- Embeddings(so, "umap")
    expect_equal(ncol(emb), 2)
    expect_equal(nrow(emb), ncol(so))
    expect_false(any(is.na(emb)))
})

try_test("[S4.3] PCA stdev is monotonically non-increasing", {
    so <- make_test_seurat(n_cells = 200, n_genes = 400) %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(verbose = FALSE) %>%
        ScaleData(verbose = FALSE) %>%
        RunPCA(npcs = 15, verbose = FALSE)
    stdev <- so@reductions$pca@stdev
    expect_true(all(diff(stdev) <= 0))
})

try_test("[S4.4] t-SNE produces 2D embedding", {
    so <- make_test_seurat(n_cells = 200) %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(verbose = FALSE) %>%
        ScaleData(verbose = FALSE) %>%
        RunPCA(npcs = 10, verbose = FALSE) %>%
        RunTSNE(dims = 1:10, verbose = FALSE)
    emb <- Embeddings(so, "tsne")
    expect_equal(ncol(emb), 2)
    expect_false(any(is.na(emb)))
})

# =============================================================================
# SUITE 5 — Clustering
# =============================================================================

try_test("[S5.1] FindClusters assigns every cell", {
    so <- run_pipeline(make_test_seurat(n_cells = 200))
    expect_equal(length(Idents(so)), ncol(so))
    expect_false(any(is.na(Idents(so))))
})

try_test("[S5.2] Higher resolution => more clusters", {
    so <- make_test_seurat(n_cells = 300, n_clusters = 6) %>%
        NormalizeData(verbose = FALSE) %>%
        FindVariableFeatures(verbose = FALSE) %>%
        ScaleData(verbose = FALSE) %>%
        RunPCA(npcs = 10, verbose = FALSE) %>%
        FindNeighbors(dims = 1:10, verbose = FALSE)
    n_lo <- length(unique(Idents(FindClusters(so, resolution = 0.1, verbose=FALSE))))
    n_hi <- length(unique(Idents(FindClusters(so, resolution = 2.0, verbose=FALSE))))
    expect_lt(n_lo, n_hi)
})

try_test("[S5.3] Cluster IDs are non-negative integers", {
    so  <- run_pipeline(make_test_seurat(n_cells = 150))
    ids <- as.integer(as.character(Idents(so)))
    expect_true(all(ids >= 0))
})

try_test("[S5.4] Seurat clusters metadata column is present", {
    so <- run_pipeline(make_test_seurat(n_cells = 200))
    expect_true("seurat_clusters" %in% colnames(so@meta.data))
})

# =============================================================================
# SUITE 6 — Differential Expression
# =============================================================================

try_test("[S6.1] FindMarkers returns required columns", {
    so  <- run_pipeline(make_test_seurat(n_cells = 200))
    DefaultAssay(so) <- "RNA"
    m   <- FindMarkers(so, ident.1 = levels(Idents(so))[1],
                        min.pct = 0.1, logfc.threshold = 0, verbose = FALSE)
    req_cols <- c("p_val","avg_log2FC","pct.1","pct.2","p_val_adj")
    expect_true(all(req_cols %in% colnames(m)))
})

try_test("[S6.2] p-values and adjusted p-values are in [0, 1]", {
    so <- run_pipeline(make_test_seurat(n_cells = 200))
    DefaultAssay(so) <- "RNA"
    m  <- FindMarkers(so, ident.1 = "0", min.pct = 0.1,
                       logfc.threshold = 0, verbose = FALSE)
    expect_true(all(m$p_val     >= 0 & m$p_val     <= 1))
    expect_true(all(m$p_val_adj >= 0 & m$p_val_adj <= 1))
})

try_test("[S6.3] pct.1 and pct.2 are in [0, 1]", {
    so <- run_pipeline(make_test_seurat(n_cells = 200))
    DefaultAssay(so) <- "RNA"
    m  <- FindMarkers(so, ident.1 = "0", min.pct = 0.05,
                       logfc.threshold = 0, verbose = FALSE)
    expect_true(all(m$pct.1 >= 0 & m$pct.1 <= 1))
    expect_true(all(m$pct.2 >= 0 & m$pct.2 <= 1))
})

try_test("[S6.4] DE test only.pos = TRUE returns positive log2FC", {
    so <- run_pipeline(make_test_seurat(n_cells = 300, n_clusters = 3))
    DefaultAssay(so) <- "RNA"
    m  <- FindAllMarkers(so, only.pos = TRUE, min.pct = 0.1,
                          logfc.threshold = 0.1, verbose = FALSE)
    if (nrow(m) > 0) {
        expect_true(all(m$avg_log2FC >= 0))
    }
})

try_test("[S6.5] Known marker genes rank highly in FindMarkers", {
    set.seed(42)
    n_c <- 300; n_g <- 500
    barcodes  <- paste0("C", seq_len(n_c))
    genes     <- paste0("Gene", seq_len(n_g))
    genes[1]  <- "MARKER_GENE"

    m <- matrix(rpois(n_g * n_c, 0.3), n_g, n_c)
    # Make MARKER_GENE highly expressed in cluster 0 (cells 1-150)
    m[1, 1:150] <- rpois(150, 15)
    sp  <- Matrix(m, sparse = TRUE)
    rownames(sp) <- genes; colnames(sp) <- barcodes
    so  <- CreateSeuratObject(sp, min.cells = 1, min.features = 5) %>%
        NormalizeData(verbose = FALSE)

    # Manually assign clusters
    Idents(so) <- ifelse(as.integer(gsub("C","",colnames(so))) <= 150, "0", "1")

    markers <- FindMarkers(so, ident.1 = "0", min.pct = 0.1,
                            logfc.threshold = 0, verbose = FALSE)
    top10_genes <- rownames(head(markers[order(markers$avg_log2FC,
                                                decreasing = TRUE),], 10))
    expect_true("MARKER_GENE" %in% top10_genes)
})

# =============================================================================
# SUITE 7 — Module Scores & Metadata
# =============================================================================

try_test("[S7.1] AddModuleScore produces score column for all cells", {
    so <- make_test_seurat(n_cells = 150) %>%
        NormalizeData(verbose = FALSE)
    gene_set <- list(head(rownames(so), 20))
    so       <- AddModuleScore(so, features = gene_set, name = "TestScore",
                                verbose = FALSE)
    expect_true("TestScore1" %in% colnames(so@meta.data))
    expect_equal(length(so$TestScore1), ncol(so))
    expect_false(any(is.na(so$TestScore1)))
})

try_test("[S7.2] AddModuleScore handles genes not in object", {
    so <- make_test_seurat(n_cells = 100) %>%
        NormalizeData(verbose = FALSE)
    gene_set <- list(c("TOTALLY_FAKE_GENE", head(rownames(so), 10)))
    expect_no_error(
        AddModuleScore(so, features = gene_set, name = "Mixed", verbose = FALSE)
    )
})

try_test("[S7.3] AddMetaData adds columns correctly", {
    so   <- make_test_seurat(n_cells = 100)
    meta <- data.frame(batch = sample(c("A","B"), 100, replace = TRUE),
                       row.names = colnames(so))
    so   <- AddMetaData(so, metadata = meta)
    expect_true("batch" %in% colnames(so@meta.data))
    expect_equal(length(so$batch), ncol(so))
})

# =============================================================================
# SUITE 8 — Multimodal
# =============================================================================

try_test("[S8.1] Multiple assays coexist in Seurat object", {
    so <- make_test_seurat(n_cells = 100, n_genes = 200)
    set.seed(7)
    adt <- Matrix(matrix(rpois(20 * 100, 5), 20, 100), sparse = TRUE)
    rownames(adt) <- paste0("Prot", 1:20)
    colnames(adt) <- colnames(so)
    so[["ADT"]] <- CreateAssayObject(counts = adt)
    expect_true("RNA" %in% names(so@assays))
    expect_true("ADT" %in% names(so@assays))
    expect_equal(ncol(GetAssayData(so, assay = "ADT", slot = "counts")),
                 ncol(so))
})

try_test("[S8.2] DefaultAssay getter/setter works", {
    so <- make_test_seurat(n_cells = 100)
    set.seed(7)
    adt <- Matrix(matrix(rpois(10 * 100, 5), 10, 100), sparse = TRUE)
    rownames(adt) <- paste0("P", 1:10); colnames(adt) <- colnames(so)
    so[["ADT"]] <- CreateAssayObject(counts = adt)

    DefaultAssay(so) <- "ADT"
    expect_equal(DefaultAssay(so), "ADT")
    DefaultAssay(so) <- "RNA"
    expect_equal(DefaultAssay(so), "RNA")
})

try_test("[S8.3] Merging objects preserves all cells", {
    so1 <- make_test_seurat(n_cells = 100, n_genes = 300, seed = 1)
    so2 <- make_test_seurat(n_cells = 120, n_genes = 300, seed = 2)
    merged <- merge(so1, so2, add.cell.ids = c("b1","b2"))
    expect_gte(ncol(merged), 200)
    expect_true(any(grepl("^b1_", colnames(merged))))
    expect_true(any(grepl("^b2_", colnames(merged))))
})

# =============================================================================
# SUITE 9 — Edge Cases
# =============================================================================

try_test("[S9.1] Pipeline handles 50-cell minimum dataset", {
    so <- make_test_seurat(n_cells = 50, n_genes = 200)
    expect_gte(ncol(so), 1)
    so2 <- NormalizeData(so, verbose = FALSE)
    so2 <- FindVariableFeatures(so2, nfeatures = 100, verbose = FALSE)
    expect_equal(length(VariableFeatures(so2)), 100)
})

try_test("[S9.2] Subset preserves assay data integrity", {
    so <- make_test_seurat(n_cells = 200) %>% NormalizeData(verbose = FALSE)
    cells_keep <- head(colnames(so), 80)
    so_sub <- subset(so, cells = cells_keep)
    expect_equal(ncol(so_sub), 80)
    expect_equal(nrow(so_sub), nrow(so))
    # Data slot preserved
    d <- GetAssayData(so_sub, slot = "data")
    expect_true(all(d >= 0))
})

try_test("[S9.3] WhichCells downsampling respects per-cluster limit", {
    so  <- run_pipeline(make_test_seurat(n_cells = 300, n_clusters = 3))
    cells_ds <- WhichCells(so, downsample = 20)
    per_cl <- table(Idents(so)[cells_ds])
    expect_true(all(per_cl <= 20))
})

try_test("[S9.4] Sparsity is preserved after normalization", {
    so <- make_test_seurat(n_cells = 200, n_genes = 500) %>%
        NormalizeData(verbose = FALSE)
    raw_sp  <- nnzero(GetAssayData(so, slot = "counts")) /
               (nrow(so) * ncol(so))
    norm_sp <- nnzero(GetAssayData(so, slot = "data"))  /
               (nrow(so) * ncol(so))
    # Normalized sparsity should roughly match raw (log1p preserves zeros)
    expect_true(abs(raw_sp - norm_sp) < 0.01)
})

# =============================================================================
# SUMMARY
# =============================================================================
cat("\n╔══════════════════════════════════════════════════╗\n")
cat("║  All tests complete.                             ║\n")
cat("╚══════════════════════════════════════════════════╝\n")
