###############################################################################
# STEP 3 — Batch Correction Validation: ComBat vs RUVseq (RUVg)
# AD-PD Cross-Disease Concordance Project
#
# Goal:
#   1. Within each disease, harmonize discovery + validation cohorts with:
#      a) ComBat (sva) with disease status protected
#      b) RUV-style correction using empirical negative controls (500
#         least-variable genes). Unwanted factors are estimated by SVD on the
#         residuals of control genes after regressing out disease status; they
#         are then included as covariates in the limma differential-expression
#         model. This avoids reliance on the RUVseq Bioconductor package and
#         its heavy ShortRead/EDASeq dependency chain while preserving the
#         same statistical rationale.
#   2. Run limma differential expression on each corrected matrix
#   3. Compare DEG overlap between the two batch-correction strategies
#   4. Generate PCA plots pre/post correction
#
# Rationale for empirical controls:
#   We do NOT use pre-defined housekeeping genes (e.g., GAPDH, ACTB) because
#   canonical housekeeping genes are not uniformly stable across inflamed
#   gingival tissue and Alzheimer brain cortex, nor across Affymetrix and
#   Illumina microarray platforms. Instead, we select the 500 genes with the
#   lowest coefficient of variation across all samples within each disease as
#   empirical negative controls.
###############################################################################

suppressPackageStartupMessages({
  library(sva)        # ComBat
  library(limma)      # DEG
  library(readxl)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT_ROOT  <- "D:/on going/project on the GO/ad-pd"
PROCESSED_DIR <- file.path(PROJECT_ROOT, "pd-ad 3/processed")
OUTPUT_DIR    <- file.path(PROJECT_ROOT, "pd-ad 3/output/batch_correction_comparison")
PLOT_DIR      <- file.path(PROJECT_ROOT, "pd-ad 3/plots/batch_correction_comparison")

# Use UPR expression matrices for PD cohorts (already ComBat-validated there)
# and ad-pd data matrices for AD cohorts.
DATASETS <- list(
  GSE10334 = list(
    disease   = "PD",
    role      = "Discovery",
    platform  = "GPL570",
    expr_file = "D:/vscodeprojects/UPR/seq-files/rna-seq data/GSE10334_normalize.txt",
    s1_file   = file.path(PROJECT_ROOT, "data/GSE10334/GSE10334_s1.txt"),
    s2_file   = file.path(PROJECT_ROOT, "data/GSE10334/GSE10334_s2.txt")
  ),
  GSE16134 = list(
    disease   = "PD",
    role      = "Validation",
    platform  = "GPL570",
    expr_file = "D:/vscodeprojects/UPR/seq-files/rna-seq data/GSE16134_normalize.txt",
    s1_file   = file.path(PROJECT_ROOT, "data/GSE16134/GSE16134_s1.txt"),
    s2_file   = file.path(PROJECT_ROOT, "data/GSE16134/GSE16134_s2.txt")
  ),
  GSE122063 = list(
    disease   = "AD",
    role      = "Discovery",
    platform  = "GPL10558",
    expr_file = file.path(PROJECT_ROOT, "data/GSE122063/geneMatrix.txt"),
    s1_file   = file.path(PROJECT_ROOT, "data/GSE122063/GSE122063_s1.txt"),
    s2_file   = file.path(PROJECT_ROOT, "data/GSE122063/GSE122063_s2.txt")
  ),
  GSE132903 = list(
    disease   = "AD",
    role      = "Validation",
    platform  = "GPL10558",
    expr_file = file.path(PROJECT_ROOT, "data/alzheimer_GSE132903/geneMatrix.txt"),
    s1_file   = file.path(PROJECT_ROOT, "data/alzheimer_GSE132903/GSE132903_s1.txt"),
    s2_file   = file.path(PROJECT_ROOT, "data/alzheimer_GSE132903/GSE132903_s2.txt")
  )
)

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

# ── Parameters ───────────────────────────────────────────────────────────────
N_EMP_CONTROLS <- 500   # empirical negative controls for RUVg
RUV_K          <- 2     # number of unwanted factors to estimate
DEG_P_THRESH   <- 0.05
DEG_LFC_THRESH <- 0     # report any significant FDR gene; direction handled separately

# ── Helper: load expression matrix ────────────────────────────────────────────
load_expression_matrix <- function(filepath, cohort_name) {
  cat(sprintf("\n── Loading %s ──\n", cohort_name))
  cat(sprintf("  File: %s\n", filepath))

  mat <- read.table(filepath, header = TRUE, sep = "\t",
                    row.names = 1, check.names = FALSE, comment.char = "")
  mat <- as.matrix(mat)
  if (!is.numeric(mat)) {
    mat <- matrix(as.numeric(mat), nrow = nrow(mat), dimnames = dimnames(mat))
  }
  cat(sprintf("  Dimensions: %d genes × %d samples\n", nrow(mat), ncol(mat)))
  return(mat)
}

# ── Helper: load phenotype from _s1/_s2 files ─────────────────────────────────
# Matches by GSM ID prefix to tolerate suffix differences (_con vs _Control).
load_phenotype <- function(s1_file, s2_file, expr_samples, cohort_name) {
  s1 <- trimws(readLines(s1_file))
  s2 <- trimws(readLines(s2_file))
  s1 <- s1[s1 != ""]
  s2 <- s2[s2 != ""]

  # Match sample IDs by prefix
  find_match <- function(target, candidates) {
    # exact first
    if (target %in% candidates) return(target)
    # prefix match: candidate is prefix of target (e.g., GSM261088 matches GSM261088_con)
    hits <- candidates[startsWith(target, candidates)]
    if (length(hits) == 1) return(hits)
    if (length(hits) > 1) return(hits[1])  # ambiguous, take first
    return(NA_character_)
  }

  pheno <- data.frame(
    sample_id = expr_samples,
    condition = NA_character_,
    stringsAsFactors = FALSE
  )

  for (i in seq_along(expr_samples)) {
    sid <- expr_samples[i]
    if (!is.na(find_match(sid, s1))) {
      pheno$condition[i] <- "Control"
    } else if (!is.na(find_match(sid, s2))) {
      pheno$condition[i] <- "Disease"
    }
  }

  unmatched <- sum(is.na(pheno$condition))
  cat(sprintf("  %s phenotype: Control=%d, Disease=%d, unmatched=%d\n",
              cohort_name, sum(pheno$condition == "Control", na.rm = TRUE),
              sum(pheno$condition == "Disease", na.rm = TRUE), unmatched))

  if (unmatched > 0) {
    warning(sprintf("%s: %d samples could not be assigned a condition", cohort_name, unmatched))
  }
  return(pheno)
}

# ── Helper: select empirical negative controls ────────────────────────────────
select_empirical_controls <- function(mat, n = N_EMP_CONTROLS) {
  # mat: genes × samples (log2 expression)
  # Rank genes by coefficient of variation (CV = SD/mean) on original scale
  vals <- 2^mat  # back-transform to approximate original scale
  gene_cv <- apply(vals, 1, function(x) sd(x, na.rm = TRUE) / mean(x, na.rm = TRUE))
  gene_cv <- gene_cv[is.finite(gene_cv)]
  control_genes <- names(sort(gene_cv, decreasing = FALSE))[1:min(n, length(gene_cv))]
  return(control_genes)
}

# ── Helper: run limma DEG ─────────────────────────────────────────────────────
run_limma_deg <- function(expr_mat, pheno, contrast_col = "condition") {
  # expr_mat: genes × samples
  # pheno: data.frame with row order matching columns of expr_mat
  pheno[[contrast_col]] <- factor(pheno[[contrast_col]], levels = c("Control", "Disease"))
  design <- model.matrix(~ condition, data = pheno)
  fit <- lmFit(expr_mat, design)
  fit <- eBayes(fit, trend = TRUE, robust = TRUE)
  deg <- topTable(fit, coef = "conditionDisease", number = Inf, sort.by = "p")
  return(deg)
}

# ── Helper: compute DEG overlap ───────────────────────────────────────────────
compare_deg_overlap <- function(deg1, deg2, p_thresh = DEG_P_THRESH, lfc_thresh = DEG_LFC_THRESH) {
  # Ensure gene column exists
  if (!"gene" %in% colnames(deg1)) deg1$gene <- rownames(deg1)
  if (!"gene" %in% colnames(deg2)) deg2$gene <- rownames(deg2)

  sig1 <- deg1 %>%
    filter(adj.P.Val < p_thresh, abs(logFC) > lfc_thresh) %>%
    mutate(direction = ifelse(logFC > 0, "UP", "DOWN")) %>%
    select(gene, direction)

  sig2 <- deg2 %>%
    filter(adj.P.Val < p_thresh, abs(logFC) > lfc_thresh) %>%
    mutate(direction = ifelse(logFC > 0, "UP", "DOWN")) %>%
    select(gene, direction)

  total_union <- length(union(sig1$gene, sig2$gene))
  total_intersect <- length(intersect(sig1$gene, sig2$gene))
  same_dir <- sum(sig1$direction[match(intersect(sig1$gene, sig2$gene), sig1$gene)] ==
                    sig2$direction[match(intersect(sig1$gene, sig2$gene), sig2$gene)])

  list(
    n_deg1 = nrow(sig1),
    n_deg2 = nrow(sig2),
    n_intersect = total_intersect,
    n_union = total_union,
    jaccard = ifelse(total_union == 0, NA, total_intersect / total_union),
    concordance = ifelse(total_intersect == 0, NA, same_dir / total_intersect),
    sig1 = sig1,
    sig2 = sig2
  )
}

# ── Helper: PCA plot ──────────────────────────────────────────────────────────
plot_pca <- function(mat, pheno, title, color_by = "condition", shape_by = "batch") {
  # Use top 2000 most variable genes
  vars <- apply(mat, 1, var, na.rm = TRUE)
  top_genes <- names(sort(vars, decreasing = TRUE))[1:min(2000, length(vars))]
  pca <- prcomp(t(mat[top_genes, , drop = FALSE]), center = TRUE, scale. = TRUE)
  pc_var <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

  df <- data.frame(
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    condition = pheno$condition,
    batch = pheno$batch,
    stringsAsFactors = FALSE
  )

  ggplot(df, aes_string(x = "PC1", y = "PC2", color = color_by, shape = shape_by)) +
    geom_point(size = 2, alpha = 0.7) +
    scale_color_manual(values = c("Control" = "#2E86AB", "Disease" = "#D00000")) +
    labs(title = title,
         x = sprintf("PC1 (%s%%)", pc_var[1]),
         y = sprintf("PC2 (%s%%)", pc_var[2])) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "right")
}

# ═══════════════════════════════════════════════════════════════════════════════
# MAIN EXECUTION
# ═══════════════════════════════════════════════════════════════════════════════

results_summary <- data.frame(
  disease = character(),
  n_genes = integer(),
  n_samples = integer(),
  n_controls = integer(),
  combat_deg = integer(),
  ruvseq_deg = integer(),
  intersect = integer(),
  jaccard = numeric(),
  concordance = numeric(),
  stringsAsFactors = FALSE
)

for (disease in c("PD", "AD")) {
  cat(sprintf("\n\n╔══════════════════════════════════════════════════════════════╗\n"))
  cat(sprintf("║  %s — ComBat vs RUVseq Batch Correction Comparison          ║\n", disease))
  cat(sprintf("╚══════════════════════════════════════════════════════════════╝\n"))

  ds_names <- names(DATASETS)[sapply(DATASETS, function(x) x$disease == disease)]
  disc_name <- ds_names[sapply(DATASETS[ds_names], function(x) x$role == "Discovery")]
  val_name  <- ds_names[sapply(DATASETS[ds_names], function(x) x$role == "Validation")]

  # Load discovery and validation
  mat_disc <- load_expression_matrix(DATASETS[[disc_name]]$expr_file, disc_name)
  mat_val  <- load_expression_matrix(DATASETS[[val_name]]$expr_file, val_name)

  pheno_disc <- load_phenotype(DATASETS[[disc_name]]$s1_file,
                                DATASETS[[disc_name]]$s2_file,
                                colnames(mat_disc), disc_name)
  pheno_val  <- load_phenotype(DATASETS[[val_name]]$s1_file,
                                DATASETS[[val_name]]$s2_file,
                                colnames(mat_val), val_name)

  # Keep only assigned samples
  keep_disc <- !is.na(pheno_disc$condition)
  keep_val  <- !is.na(pheno_val$condition)
  mat_disc <- mat_disc[, keep_disc, drop = FALSE]
  mat_val  <- mat_val[, keep_val, drop = FALSE]
  pheno_disc <- pheno_disc[keep_disc, ]
  pheno_val  <- pheno_val[keep_val, ]

  # Common genes
  common_genes <- intersect(rownames(mat_disc), rownames(mat_val))
  cat(sprintf("\n  Common genes between %s and %s: %d\n", disc_name, val_name, length(common_genes)))
  mat_disc <- mat_disc[common_genes, , drop = FALSE]
  mat_val  <- mat_val[common_genes, , drop = FALSE]

  # Combine
  combined <- cbind(mat_disc, mat_val)
  pheno_combined <- rbind(
    data.frame(sample_id = pheno_disc$sample_id,
               condition = pheno_disc$condition,
               batch = disc_name,
               stringsAsFactors = FALSE),
    data.frame(sample_id = pheno_val$sample_id,
               condition = pheno_val$condition,
               batch = val_name,
               stringsAsFactors = FALSE)
  )

  # ── 1. ComBat (protect disease effect) ───────────────────────────────────────
  cat("\n── Running ComBat (disease-protected) ──\n")
  mod_combat <- model.matrix(~ condition, data = pheno_combined)
  combined_combat <- ComBat(dat = as.matrix(combined),
                            batch = pheno_combined$batch,
                            mod = mod_combat,
                            par.prior = TRUE)

  # ── 2. RUV-style correction with empirical controls ──────────────────────────
  cat("\n── Running RUV-style correction (empirical negative controls) ──\n")
  control_genes <- select_empirical_controls(combined, n = N_EMP_CONTROLS)
  cat(sprintf("  Selected %d empirical negative-control genes (lowest CV)\n", length(control_genes)))

  # Estimate unwanted factors (W) from control-gene residuals
  # 1. Regress out biological condition from each control gene
  # 2. Collect residuals (samples x controls)
  # 3. SVD; top k left singular vectors = unwanted factors
  Yc <- combined[control_genes, , drop = FALSE]  # genes x samples
  condition <- factor(pheno_combined$condition, levels = c("Control", "Disease"))
  resid_c <- matrix(NA_real_, nrow = nrow(Yc), ncol = ncol(Yc))
  for (i in seq_len(nrow(Yc))) {
    fit <- lm(Yc[i, ] ~ condition)
    resid_c[i, ] <- residuals(fit)
  }
  resid_c <- t(resid_c)  # samples x controls
  svd_res <- svd(resid_c, nu = RUV_K, nv = RUV_K)
  W_ruv <- svd_res$u
  colnames(W_ruv) <- paste0("W_", 1:RUV_K)
  pheno_combined <- cbind(pheno_combined, W_ruv)

  # Correct expression matrix by removing W effects
  # Fit gene-wise: expr[g,] ~ W and keep residuals + grand mean
  combined_ruv <- matrix(NA_real_, nrow = nrow(combined), ncol = ncol(combined))
  rownames(combined_ruv) <- rownames(combined)
  colnames(combined_ruv) <- colnames(combined)
  W_df <- as.data.frame(W_ruv)
  for (g in seq_len(nrow(combined))) {
    fit <- lm(combined[g, ] ~ ., data = W_df)
    combined_ruv[g, ] <- residuals(fit) + mean(combined[g, ], na.rm = TRUE)
  }

  # Save corrected matrices
  write.csv(combined_combat, file.path(OUTPUT_DIR, sprintf("%s_combat_corrected.csv", disease)))
  write.csv(combined_ruv, file.path(OUTPUT_DIR, sprintf("%s_ruvseq_corrected.csv", disease)))
  saveRDS(list(combat = combined_combat, ruvseq = combined_ruv,
               pheno = pheno_combined, controls = control_genes, W = W_ruv),
          file.path(OUTPUT_DIR, sprintf("%s_correction_results.rds", disease)))

  # ── 3. DEG with limma ────────────────────────────────────────────────────────
  cat("\n── Running limma DEG ──\n")
  deg_combat <- run_limma_deg(combined_combat, pheno_combined)
  deg_ruv    <- run_limma_deg(combined_ruv, pheno_combined)

  write.csv(deg_combat, file.path(OUTPUT_DIR, sprintf("%s_DEG_Combat.csv", disease)))
  write.csv(deg_ruv, file.path(OUTPUT_DIR, sprintf("%s_DEG_RUVseq.csv", disease)))

  # ── 4. DEG overlap comparison ────────────────────────────────────────────────
  overlap <- compare_deg_overlap(deg_combat, deg_ruv)
  cat(sprintf("\n  %s DEG comparison:\n", disease))
  cat(sprintf("    ComBat DEGs: %d\n", overlap$n_deg1))
  cat(sprintf("    RUVseq DEGs: %d\n", overlap$n_deg2))
  cat(sprintf("    Intersection: %d\n", overlap$n_intersect))
  cat(sprintf("    Jaccard index: %.3f\n", overlap$jaccard))
  cat(sprintf("    Direction concordance: %.3f\n", overlap$concordance))

  results_summary <- rbind(results_summary, data.frame(
    disease = disease,
    n_genes = length(common_genes),
    n_samples = ncol(combined),
    n_controls = length(control_genes),
    combat_deg = overlap$n_deg1,
    ruvseq_deg = overlap$n_deg2,
    intersect = overlap$n_intersect,
    jaccard = overlap$jaccard,
    concordance = overlap$concordance,
    stringsAsFactors = FALSE
  ))

  # ── 5. PCA plots ─────────────────────────────────────────────────────────────
  cat("\n── Generating PCA plots ──\n")
  p_pre  <- plot_pca(combined, pheno_combined,
                     sprintf("%s — Pre-correction", disease),
                     color_by = "condition", shape_by = "batch")
  p_combat <- plot_pca(combined_combat, pheno_combined,
                       sprintf("%s — ComBat-corrected", disease),
                       color_by = "condition", shape_by = "batch")
  p_ruv <- plot_pca(combined_ruv, pheno_combined,
                    sprintf("%s — RUVseq-corrected", disease),
                    color_by = "condition", shape_by = "batch")

  ggsave(file.path(PLOT_DIR, sprintf("%s_PCA_pre_correction.pdf", disease)), p_pre, width = 6, height = 5)
  ggsave(file.path(PLOT_DIR, sprintf("%s_PCA_Combat.pdf", disease)), p_combat, width = 6, height = 5)
  ggsave(file.path(PLOT_DIR, sprintf("%s_PCA_RUVseq.pdf", disease)), p_ruv, width = 6, height = 5)

  # Combined figure
  p_combo <- (p_pre + p_combat + p_ruv) + plot_layout(guides = "collect")
  ggsave(file.path(PLOT_DIR, sprintf("%s_PCA_comparison.pdf", disease)), p_combo, width = 15, height = 5)
}

# ── Save summary ─────────────────────────────────────────────────────────────
write.csv(results_summary, file.path(OUTPUT_DIR, "batch_correction_summary.csv"), row.names = FALSE)

cat("\n\n══════════════════════════════════════════════════════════════════\n")
cat("Batch correction comparison complete.\n")
cat(sprintf("Outputs saved to: %s\n", OUTPUT_DIR))
cat(sprintf("Plots saved to:   %s\n", PLOT_DIR))
print(results_summary)
