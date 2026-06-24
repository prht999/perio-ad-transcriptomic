# ============================================================
# Task 2: Build Custom Signature Matrix from scRNA-seq
# AD-PD Causal Inference Module
# Approach: Direct average expression (bypasses Seurat v5 layer issues)
# ============================================================

suppressMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

set.seed(20240608)

# Paths
SC_OBJ <- "D:/on going/project on the GO/ML重来2/1.生信部分/生信2.0/SC/SC3.1/output/step1/Step4_Annotation/checkpoint/seurat_sc_8pop_clean.rds"
OUT_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output/09_causal_inference"

PANEL_GENES <- c("PPBP","CSF1R","SOCS3","RGS1","TCIRG1",
                 "ELOVL4","ALOX12B","PIGW","GDA","ANKRD29","CD14")

# ── Load ──
cat("Loading scRNA-seq object...\n")
sc <- readRDS(SC_OBJ)
cat(sprintf("Loaded: %d genes x %d cells\n", nrow(sc), ncol(sc)))

cell_types <- unique(sc$cell_type)
cat(sprintf("Cell types (%d): %s\n", length(cell_types), paste(cell_types, collapse=", ")))

# ── Get log-normalized expression ──
# Seurat v5: RNA assay may have data split across layers
# Use GetAssayData to extract data slot (log-normalized)
cat("Extracting expression data...\n")

# Try to get data slot; join layers if needed
tryCatch({
  expr_data <- GetAssayData(sc, assay = "RNA", layer = "data")
}, error = function(e) {
  cat("Joining RNA layers...\n")
  sc <- JoinLayers(sc, assay = "RNA")
  expr_data <- GetAssayData(sc, assay = "RNA", layer = "data")
})

cat(sprintf("Expression matrix: %d genes x %d cells\n", nrow(expr_data), ncol(expr_data)))

# ── Compute mean expression per cell type ──
cat("Computing mean expression per cell type...\n")
ct_list <- unique(sc$cell_type)

mean_expr_list <- lapply(ct_list, function(ct) {
  cells_in_ct <- colnames(sc)[sc$cell_type == ct]
  if (length(cells_in_ct) == 0) return(rep(0, nrow(expr_data)))
  Matrix::rowMeans(expr_data[, cells_in_ct, drop = FALSE])
})
names(mean_expr_list) <- ct_list

sig_matrix <- do.call(cbind, mean_expr_list)
rownames(sig_matrix) <- rownames(expr_data)
colnames(sig_matrix) <- ct_list

cat(sprintf("Signature matrix: %d genes x %d cell types\n", nrow(sig_matrix), ncol(sig_matrix)))

# ── Select top markers per cell type by specificity ──
# For each gene, compute specificity = expression_in_CT / mean_across_all_CTs
cat("Selecting top 100 markers per cell type by specificity...\n")

global_mean <- Matrix::rowMeans(sig_matrix)

select_top_markers <- function(sig_mat, global_m, n = 100) {
  all_markers <- character()
  for (ct in colnames(sig_mat)) {
    ct_expr <- sig_mat[, ct]
    # Specificity: expression in CT relative to mean, penalized by absolute low expression
    specificity <- ct_expr / (global_m + 0.01)
    # Also require minimum expression in the cell type
    ct_scores <- data.frame(
      gene = rownames(sig_mat),
      ct_expr = ct_expr,
      specificity = specificity,
      stringsAsFactors = FALSE
    )
    ct_scores <- ct_scores[order(-ct_scores$specificity), ]
    # Take top 100 with minimum expression > 0.5
    top <- ct_scores[ct_scores$ct_expr > 0.5, ]
    if (nrow(top) > n) top <- top[1:n, ]
    all_markers <- c(all_markers, top$gene)
  }
  unique(all_markers)
}

selected_genes <- select_top_markers(sig_matrix, global_mean, n = 100)
cat(sprintf("Selected %d unique marker genes\n", length(selected_genes)))

sig_matrix_final <- sig_matrix[selected_genes, ]

# ── Per cell type marker count ──
ct_marker_counts <- sapply(ct_list, function(ct) {
  ct_spec <- sig_matrix[, ct] / (global_mean + 0.01)
  top_genes <- names(sort(ct_spec, decreasing = TRUE)[1:100])
  sum(top_genes %in% selected_genes)
})
cat(sprintf("Markers per cell type: %s\n", paste(paste0(ct_list, "=", ct_marker_counts), collapse=", ")))

# ── Panel gene check ──
panel_in_sig <- intersect(PANEL_GENES, rownames(sig_matrix_final))
cat(sprintf("\nPanel genes found in signature: %d/%d\n", length(panel_in_sig), length(PANEL_GENES)))

if (length(panel_in_sig) > 0) {
  panel_sig <- sig_matrix_final[panel_in_sig, , drop = FALSE]
  write.csv(panel_sig, file.path(OUT_DIR, "09_panel_genes_signature_profile.csv"))

  cat("\n── Panel Gene Dominant Cell Types (by signature expression) ──\n")
  for (g in panel_in_sig) {
    expr_vec <- panel_sig[g, ]
    top_ct <- names(expr_vec)[which.max(expr_vec)]
    cat(sprintf("  %-10s -> %-25s (expr=%.3f)\n", g, top_ct, max(expr_vec)))
  }
}

# Also show panel genes even if not in top markers
all_panel_in_sig <- intersect(PANEL_GENES, rownames(sig_matrix))
if (length(all_panel_in_sig) > 0) {
  cat("\n── Full Panel Expression Across Cell Types ──\n")
  full_panel <- sig_matrix[all_panel_in_sig, , drop = FALSE]
  write.csv(full_panel, file.path(OUT_DIR, "09_panel_full_expression_profile.csv"))
  for (g in all_panel_in_sig) {
    expr_vec <- full_panel[g, ]
    top_ct <- names(expr_vec)[which.max(expr_vec)]
    cat(sprintf("  %-10s -> %-25s (expr=%.3f)\n", g, top_ct, max(expr_vec)))
  }
}

# ── Save signature matrices ──
# Format A: CSV
write.csv(sig_matrix_final, file.path(OUT_DIR, "09_custom_signature_gingiva.csv"))

# Format B: CIBERSORT-compatible
sig_cibersort <- as.data.frame(sig_matrix_final)
sig_cibersort$GeneSymbol <- rownames(sig_cibersort)
sig_cibersort <- sig_cibersort[, c("GeneSymbol", setdiff(colnames(sig_cibersort), "GeneSymbol"))]
write.table(sig_cibersort, file.path(OUT_DIR, "09_custom_signature_gingiva_CIBERSORT.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Also save the full (unfiltered) matrix for reference
write.csv(sig_matrix, file.path(OUT_DIR, "09_full_mean_expression_all_genes.csv"))

# ── Cell type counts ──
ct_counts <- table(sc$cell_type)
write.csv(as.data.frame(ct_counts), file.path(OUT_DIR, "09_celltype_counts.csv"), row.names = FALSE)

cat("\n=== TASK 2 COMPLETE ===\n")
cat(sprintf("Signature matrix: %d genes x %d cell types\n", nrow(sig_matrix_final), ncol(sig_matrix_final)))
cat(sprintf("Output directory: %s\n", OUT_DIR))
