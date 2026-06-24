# ============================================================
# Task 3 v2: Deconvolution with per-gene normalized SCT signature
# Fix: scale each gene to [0,1] across cell types
# ============================================================

suppressMessages({
  library(nnls)
  library(dplyr)
})

set.seed(20240608)

OUT_DIR  <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output/09_causal_inference"
PLOT_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/plots/09_causal_inference"
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Load data ──
cat("Loading data...\n")
bulk_pd <- readRDS("D:/on going/project on the GO/ad-pd/pd-ad 3/processed/GSE10334_expr_filtered.rds")
sig_full <- read.csv(file.path(OUT_DIR, "09_full_sct_mean_expression.csv"), row.names = 1)

cat(sprintf("Bulk (PD): %d genes x %d samples\n", nrow(bulk_pd), ncol(bulk_pd)))
cat(sprintf("Full SCT signature: %d genes x %d cell types\n", nrow(sig_full), ncol(sig_full)))

# ── Step 1: Per-gene normalization of signature ──
# For each gene: expression / max across cell types → [0,1]
cat("Normalizing signature per gene (proportion-of-max)...\n")
sig_full_mat <- as.matrix(sig_full)
gene_max <- apply(sig_full_mat, 1, max)
# Ensure no division by zero
gene_max[gene_max < 0.001] <- 0.001
sig_norm <- sig_full_mat / gene_max

# genes with max=0.001 (effectively zero everywhere) get uniform values
zero_genes <- which(apply(sig_full_mat, 1, max) < 0.001)
if (length(zero_genes) > 0) {
  cat(sprintf("  %d genes with near-zero expression set to uniform\n", length(zero_genes)))
  sig_norm[zero_genes, ] <- 1 / ncol(sig_norm)
}

cat(sprintf("Signature normalized: range [%.4f, %.4f]\n", min(sig_norm), max(sig_norm)))

# ── Step 2: Prepare bulk — rank-based to handle scale mismatch ──
# Per-sample rank normalization (robust to platform differences)
cat("Rank-normalizing bulk per sample...\n")
bulk_mat <- as.matrix(bulk_pd)
bulk_ranked <- apply(bulk_mat, 2, function(x) rank(x, ties.method = "average") / length(x))

cat(sprintf("Bulk ranked: range [%.4f, %.4f]\n", min(bulk_ranked), max(bulk_ranked)))

# ── Intersect genes ──
common_genes <- intersect(rownames(bulk_ranked), rownames(sig_norm))
cat(sprintf("Common genes: %d\n", length(common_genes)))

sig_sub <- sig_norm[common_genes, , drop = FALSE]
bulk_sub <- bulk_ranked[common_genes, , drop = FALSE]

# ── NNLS deconvolution ──
cat("Running NNLS deconvolution...\n")

deconv_nnls <- function(bulk_vec, sig_mat) {
  bv <- pmax(bulk_vec, 0)
  fit <- nnls::nnls(sig_mat, bv)
  f <- fit$x
  if (sum(f) > 0) f <- f / sum(f)
  else f <- rep(1 / ncol(sig_mat), ncol(sig_mat))
  return(f)
}

n_samples <- ncol(bulk_sub)
n_ct <- ncol(sig_sub)
fractions_mat <- matrix(NA, nrow = n_samples, ncol = n_ct)

for (i in seq_len(n_samples)) {
  fractions_mat[i, ] <- deconv_nnls(bulk_sub[, i], sig_sub)
  if (i %% 50 == 0) cat(sprintf("  %d/%d samples done\n", i, n_samples))
}

rownames(fractions_mat) <- colnames(bulk_sub)
colnames(fractions_mat) <- colnames(sig_sub)

# ── Verify sums ──
fraction_sums <- rowSums(fractions_mat)
cat(sprintf("\nFraction sum: mean=%.4f, sd=%.4f, min=%.4f, max=%.4f\n",
            mean(fraction_sums), sd(fraction_sums), min(fraction_sums), max(fraction_sums)))

# ── Build sample phenotypes ──
pd_pheno <- data.frame(
  sample_id = colnames(bulk_pd),
  condition = ifelse(grepl("Control", colnames(bulk_pd)), "control", "case"),
  stringsAsFactors = FALSE
)

# ── Per-condition summary ──
fractions_df <- as.data.frame(fractions_mat)
fractions_df$sample_id <- rownames(fractions_df)
fractions_df$condition <- pd_pheno$condition[match(fractions_df$sample_id, pd_pheno$sample_id)]

cat("\n── Cell type fraction summary by condition ──\n")
for (ct in colnames(sig_sub)) {
  ctrl_mean <- mean(fractions_df[fractions_df$condition == "control", ct])
  case_mean <- mean(fractions_df[fractions_df$condition == "case", ct])
  delta <- case_mean - ctrl_mean
  # Basic t-test
  tt <- tryCatch(
    t.test(fractions_df[fractions_df$condition == "case", ct],
           fractions_df[fractions_df$condition == "control", ct]),
    error = function(e) list(p.value = NA)
  )
  cat(sprintf("  %-22s: ctrl=%.4f  case=%.4f  delta=%+.4f  p=%.3f\n",
              ct, ctrl_mean, case_mean, delta, tt$p.value))
}

# ── Save ──
write.csv(fractions_df, file.path(OUT_DIR, "09_deconvolution_fractions_GSE10334.csv"), row.names = FALSE)

# ── Visualization: Boxplots ──
cat("\nGenerating visualization...\n")

# Reshape for ggplot
library(ggplot2)
library(tidyr)

fractions_long <- fractions_df %>%
  pivot_longer(cols = all_of(colnames(sig_sub)),
               names_to = "cell_type", values_to = "fraction")

p <- ggplot(fractions_long, aes(x = cell_type, y = fraction, fill = condition)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
  scale_fill_manual(values = c("control" = "#4292C6", "case" = "#A23B72")) +
  labs(title = "Deconvolved Cell-Type Fractions (GSE10334 PD Gingiva)",
       subtitle = "SCT signature × rank-normalized bulk, NNLS deconvolution",
       x = "", y = "Estimated Fraction") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(PLOT_DIR, "09_deconvolution_boxplot.pdf"), p, width = 10, height = 6)

cat("\n=== TASK 3 COMPLETE ===\n")
cat(sprintf("Fractions: %d samples x %d cell types\n", n_samples, n_ct))
cat(sprintf("Output: %s\n", file.path(OUT_DIR, "09_deconvolution_fractions_GSE10334.csv")))
