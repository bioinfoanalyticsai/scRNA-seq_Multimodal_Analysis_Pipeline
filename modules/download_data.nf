/*
================================================================================
  Module: DOWNLOAD_DATA
  Downloads example datasets or stages custom input files.
  Supports: PBMC 10x Multiome (RNA+ATAC), PBMC 3k (RNA only)
================================================================================
*/

process DOWNLOAD_DATA {
    tag "dataset:${dataset}"
    label 'process_low'

    publishDir "${params.outdir}/data", mode: 'copy', overwrite: true

    input:
    val  dataset
    val  custom_rna
    val  custom_atac
    val  custom_metadata

    output:
    path "rna_matrix/",       emit: rna_matrix
    path "atac_fragments/",   emit: atac_fragments,  optional: true
    path "metadata.csv",      emit: metadata,        optional: true
    path "download.log",      emit: log

    script:
    """
    #!/bin/bash
    set -euo pipefail
    mkdir -p rna_matrix atac_fragments
    echo "[\$(date)] Starting data download for dataset: ${dataset}" > download.log

    generate_synthetic_data() {
        echo "[\$(date)] Generating synthetic demo data..." >> download.log
        Rscript - <<'REOF'
library(Matrix)
set.seed(42)
n_genes <- 2000
n_cells <- 500
gene_names <- paste0("Gene", seq_len(n_genes))
barcodes   <- paste0("CELL", seq_len(n_cells), "-1")

# Add MT genes for QC metrics
gene_names[1:10] <- paste0("MT-", c("CO1","CO2","CO3","ND1","ND2",
                                     "ND3","ND4","ND5","ND6","ATP6"))

# Simulate count matrix with 5-cluster structure
counts <- matrix(rpois(n_genes * n_cells, lambda = 0.5),
                 nrow = n_genes, ncol = n_cells)
for (cl in 1:5) {
  cl_cells     <- ((cl-1)*100 + 1):(cl*100)
  marker_genes <- ((cl-1)*50 + 11):min(cl*50 + 10, n_genes)
  counts[marker_genes, cl_cells] <- counts[marker_genes, cl_cells] +
    rpois(length(marker_genes) * length(cl_cells), lambda = 6)
}
counts_sparse <- Matrix(counts, sparse = TRUE)
rownames(counts_sparse) <- gene_names
colnames(counts_sparse) <- barcodes

# Write uncompressed MEX (gzip via shell below)
writeMM(counts_sparse, "rna_matrix/matrix.mtx")
writeLines(barcodes, "rna_matrix/barcodes.tsv")
writeLines(paste0(gene_names, "\t", gene_names, "\tGene Expression"),
           "rna_matrix/features.tsv")

# ATAC fragment file
chroms  <- paste0("chr", c(1:22, "X", "Y"))
n_frags <- 5000
starts  <- sample(1:248956422, n_frags, replace=TRUE)
frags <- data.frame(
  chrom   = sample(chroms, n_frags, replace=TRUE),
  start   = starts,
  end     = starts + sample(100:2000, n_frags, replace=TRUE),
  barcode = sample(barcodes, n_frags, replace=TRUE),
  count   = sample(1:5, n_frags, replace=TRUE)
)
frags <- frags[order(frags\$chrom, frags\$start), ]
write.table(frags, "atac_fragments/fragments.tsv", sep="\t",
            quote=FALSE, row.names=FALSE, col.names=FALSE)

# Metadata
meta <- data.frame(
  barcode = barcodes,
  batch   = sample(c("batch1","batch2"), n_cells, replace=TRUE),
  donor   = sample(paste0("donor", 1:3), n_cells, replace=TRUE),
  stringsAsFactors = FALSE
)
write.csv(meta, "metadata.csv", row.names=FALSE)
cat("Synthetic data written (uncompressed).\n")
REOF

        # Gzip the MEX files
        gzip -f rna_matrix/matrix.mtx
        gzip -f rna_matrix/barcodes.tsv
        gzip -f rna_matrix/features.tsv
        gzip -f atac_fragments/fragments.tsv
        echo "[\$(date)] Synthetic data ready." >> download.log
    }

    if [ "${dataset}" == "pbmc_multiome" ]; then
        echo "[\$(date)] Attempting to download PBMC 10k Multiome..." >> download.log
        wget -q --timeout=30 -O pbmc_multiome.tar.gz \
            "https://cf.10xgenomics.com/samples/cell-arc/2.0.0/pbmc_granulocyte_sorted_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.tar.gz" \
            2>> download.log || true

        if [ -s pbmc_multiome.tar.gz ] && tar -tzf pbmc_multiome.tar.gz &>/dev/null; then
            echo "[\$(date)] Extracting downloaded archive..." >> download.log
            tar -xzf pbmc_multiome.tar.gz -C rna_matrix/ --strip-components=2 || \
            tar -xzf pbmc_multiome.tar.gz -C rna_matrix/ --strip-components=1 || true
        fi

        # Check all three required files exist and are non-empty
        if [ ! -s rna_matrix/matrix.mtx.gz ] || \
           [ ! -s rna_matrix/barcodes.tsv.gz ] || \
           [ ! -s rna_matrix/features.tsv.gz ]; then
            echo "[\$(date)] Download incomplete — falling back to synthetic data." >> download.log
            rm -f rna_matrix/*.gz
            generate_synthetic_data
        fi

    elif [ "${dataset}" == "pbmc3k" ]; then
        echo "[\$(date)] Attempting to download PBMC 3k..." >> download.log
        wget -q --timeout=30 -O pbmc3k.tar.gz \
            "https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz" \
            2>> download.log || true

        if [ -s pbmc3k.tar.gz ] && tar -tzf pbmc3k.tar.gz &>/dev/null; then
            tar -xzf pbmc3k.tar.gz --strip-components=2 -C rna_matrix/ || true
        fi

        if [ ! -s rna_matrix/matrix.mtx.gz ] || \
           [ ! -s rna_matrix/barcodes.tsv.gz ]; then
            echo "[\$(date)] PBMC3k download incomplete — using synthetic data." >> download.log
            rm -f rna_matrix/*.gz
            generate_synthetic_data
        fi

    elif [ "${dataset}" == "custom" ]; then
        echo "[\$(date)] Staging custom data..." >> download.log
        if [ "${custom_rna}" != "NONE" ]; then
            cp -r "${custom_rna}"/* rna_matrix/ || true
        fi
        if [ "${custom_atac}" != "NONE" ]; then
            cp -r "${custom_atac}"/* atac_fragments/ || true
        fi
        if [ "${custom_metadata}" != "NONE" ]; then
            cp "${custom_metadata}" metadata.csv || true
        fi
        # Still fallback if rna_matrix is empty
        if [ ! -s rna_matrix/matrix.mtx.gz ] && [ ! -s rna_matrix/matrix.mtx ]; then
            echo "[\$(date)] Custom RNA missing — using synthetic data." >> download.log
            generate_synthetic_data
        fi
    else
        echo "[\$(date)] Unknown dataset '${dataset}' — using synthetic data." >> download.log
        generate_synthetic_data
    fi

    echo "[\$(date)] Data staging complete." >> download.log
    echo "=== Files in rna_matrix ===" >> download.log
    ls -lh rna_matrix/ >> download.log
    echo "=== Files in atac_fragments ===" >> download.log
    ls -lh atac_fragments/ >> download.log
    """

    stub:
    """
    mkdir -p rna_matrix atac_fragments
    touch rna_matrix/matrix.mtx.gz rna_matrix/barcodes.tsv.gz rna_matrix/features.tsv.gz
    touch atac_fragments/fragments.tsv.gz
    touch metadata.csv download.log
    """
}
