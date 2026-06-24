# task09_downsample_export.R
# Load gingival scRNA-seq Seurat object, downsample stratified by cell_type and condition,
# and export RNA counts as 10x MTX format for loom conversion.

options(future.globals.maxSize = 16 * 1024^3)
suppressPackageStartupMessages(library(Seurat))
set.seed(2025)

seu_path <- Sys.getenv("SC_SEURAT")
out_dir <- "scenic_output/10x_subset"
out_csv <- "scenic_output/downsample_strategy.csv"

cat("Loading Seurat object...\n")
seu <- readRDS(seu_path)
cat("Original object:\n")
print(seu)

cat("\nCondition distribution:\n")
print(table(seu$condition, useNA = "ifany"))
cat("\nCell type distribution:\n")
print(table(seu$cell_type, useNA = "ifany"))
cat("\nCell type x condition:\n")
print(table(seu$cell_type, seu$condition, useNA = "ifany"))

# Use RNA assay counts and join split layers (Seurat v5)
DefaultAssay(seu) <- "RNA"
seu <- JoinLayers(seu, assay = "RNA")
counts <- LayerData(seu, assay = "RNA", layer = "counts")
cat("\nRNA count matrix dimensions:", nrow(counts), "x", ncol(counts), "\n")

# Stratified downsample to ~10,000 cells
meta <- seu@meta.data
meta$cell_id <- rownames(meta)
target_total <- 10000
strata <- interaction(meta$cell_type, meta$condition, drop = TRUE)
strata_counts <- table(strata)
n_strata <- length(strata_counts)
per_stratum <- ceiling(target_total / n_strata)
cat("\nDownsampling strategy: target_total =", target_total, "; strata =", n_strata,
    "; max per stratum =", per_stratum, "\n")

selected_cells <- unlist(tapply(seq_len(nrow(meta)), strata, function(idx) {
  if (length(idx) <= per_stratum) return(meta$cell_id[idx])
  sample(meta$cell_id[idx], per_stratum)
}, simplify = FALSE))
selected_cells <- selected_cells[!is.na(selected_cells)]
cat("Selected cells:", length(selected_cells), "\n")

sel_meta <- meta[selected_cells, ]
cat("\nSelected cell type x condition:\n")
print(table(sel_meta$cell_type, sel_meta$condition))

# Subset counts directly by cell barcodes
counts_sub <- counts[, selected_cells]
cat("\nSubset count matrix dimensions:", nrow(counts_sub), "x", ncol(counts_sub), "\n")
cat("Non-zero entries:", sum(counts_sub > 0), "\n")

# Export as 10x MTX v3
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
cat("\nWriting 10x MTX to", out_dir, "\n")

# MatrixMarket sparse matrix (gzipped)
matrix_file <- file.path(out_dir, "matrix.mtx")
Matrix::writeMM(counts_sub, file = matrix_file)
system(paste("gzip -f", matrix_file))

# Barcodes
barcodes <- colnames(counts_sub)
writeLines(barcodes, con = gzfile(file.path(out_dir, "barcodes.tsv.gz")))

# Features (gene IDs and names)
features <- data.frame(
  gene_id = rownames(counts_sub),
  gene_name = rownames(counts_sub),
  feature_type = "Gene Expression",
  stringsAsFactors = FALSE
)
write.table(features, file = gzfile(file.path(out_dir, "features.tsv.gz")),
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# Metadata
write.csv(sel_meta[, c("cell_id", "cell_type", "condition", "sample_id", "tissue")],
          file = file.path(out_dir, "metadata.csv"), row.names = FALSE)

# Save strategy
downsample_strategy <- data.frame(
  original_cells = ncol(seu),
  selected_cells = length(selected_cells),
  n_strata = n_strata,
  per_stratum_max = per_stratum,
  target_total = target_total,
  export_dir = out_dir,
  timestamp = Sys.time()
)
write.csv(downsample_strategy, file = out_csv, row.names = FALSE)
cat("Done.\n")
