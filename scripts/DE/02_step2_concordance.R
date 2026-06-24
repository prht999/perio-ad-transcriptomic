###############################################################################
# STEP 2 — Cross-Disease Concordance: Defining the Shared Signature
# AD-PD Cross-Disease Concordance Project
#
# The first and ONLY point where PD and AD analyses meet.
# S = { g in D_PD ∩ D_AD : sign(logFC_PD) == sign(logFC_AD) }
# No expression values pooled; only gene identities + signed log2FC compared.
###############################################################################

set.seed(42)

suppressPackageStartupMessages({
  library(ggplot2)
})

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT_ROOT <- "D:/on going/project on the GO/ad-pd"
STEP1_OUT    <- file.path(PROJECT_ROOT, "pd-ad 3/output")
STEP2_OUT    <- file.path(PROJECT_ROOT, "pd-ad 3/output")
STEP2_PLOTS  <- file.path(PROJECT_ROOT, "pd-ad 3/plots")
STEP0_PROC   <- file.path(PROJECT_ROOT, "pd-ad 3/processed")

dir.create(STEP2_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(STEP2_PLOTS, showWarnings = FALSE, recursive = TRUE)

B_PERMUTATIONS <- 10000

cat("═══ STEP 2 — Cross-Disease Concordance ═══\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# 2A. SHARED-MEASURABLE UNIVERSE
# ═════════════════════════════════════════════════════════════════════════════

cat("── 2A. Shared-Measurable Universe ──\n")

# Gene rownames from each STEP 0 filtered expression matrix
gene_sets <- list(
  GSE10334  = rownames(readRDS(file.path(STEP0_PROC, "GSE10334_expr_filtered.rds"))),
  GSE16134  = rownames(readRDS(file.path(STEP0_PROC, "GSE16134_expr_filtered.rds"))),
  GSE122063 = rownames(readRDS(file.path(STEP0_PROC, "GSE122063_expr_filtered.rds"))),
  GSE132903 = rownames(readRDS(file.path(STEP0_PROC, "GSE132903_expr_filtered.rds")))
)

U <- Reduce(intersect, gene_sets)
uN <- length(U)

cat(sprintf("  GSE10334:  %d genes\n", length(gene_sets$GSE10334)))
cat(sprintf("  GSE16134:  %d genes\n", length(gene_sets$GSE16134)))
cat(sprintf("  GSE122063: %d genes\n", length(gene_sets$GSE122063)))
cat(sprintf("  GSE132903: %d genes\n", length(gene_sets$GSE132903)))
cat(sprintf("  SHARED UNIVERSE (intersection of all 4): %d genes\n", uN))

# ═════════════════════════════════════════════════════════════════════════════
# 2B. BUILD THE SHARED SIGNATURE
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 2B. Building Shared Signature ──\n")

# Load validated DEG lists from STEP 1
pd_degs <- read.csv(file.path(STEP1_OUT, "01_PD_validated_deg_list.csv"),
                    stringsAsFactors = FALSE)
ad_degs <- read.csv(file.path(STEP1_OUT, "01_AD_validated_deg_list.csv"),
                    stringsAsFactors = FALSE)

cat(sprintf("  PD validated DEGs (loaded): %d\n", nrow(pd_degs)))
cat(sprintf("  AD validated DEGs (loaded): %d\n", nrow(ad_degs)))

# Restrict to shared-measurable universe
pd_degs <- pd_degs[pd_degs$gene %in% U, ]
ad_degs <- ad_degs[ad_degs$gene %in% U, ]

cat(sprintf("  PD validated DEGs (in universe): %d\n", nrow(pd_degs)))
cat(sprintf("  AD validated DEGs (in universe): %d\n", nrow(ad_degs)))

n_pd <- nrow(pd_degs)
n_ad <- nrow(ad_degs)

# Merge by gene symbol
merged <- merge(pd_degs, ad_degs, by = "gene", suffixes = c("_PD", "_AD"))
raw_overlap <- nrow(merged)

cat(sprintf("  Raw overlap (gene-level): %d\n", raw_overlap))

# Direction classification
merged$dir_PD <- sign(merged$disc_logFC_PD)
merged$dir_AD <- sign(merged$disc_logFC_AD)
merged$concordant <- merged$dir_PD == merged$dir_AD

S <- merged[merged$concordant, ]
S$direction <- ifelse(S$dir_PD > 0, "UP", "DOWN")

n_shared    <- nrow(S)
n_up        <- sum(S$direction == "UP")
n_down      <- sum(S$direction == "DOWN")
n_discordant <- sum(!merged$concordant)

cat(sprintf("  Shared (direction-concordant): %d (%d UP, %d DOWN)\n",
            n_shared, n_up, n_down))
cat(sprintf("  Discordant overlap: %d\n", n_discordant))

# ═════════════════════════════════════════════════════════════════════════════
# 2C. SIGNIFICANCE TESTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 2C. Significance Tests ──\n")

# ── (1) Permutation null ─────────────────────────────────────────────────────
cat(sprintf("  Running %d permutations...\n", B_PERMUTATIONS))

null <- integer(B_PERMUTATIONS)
for (b in seq_len(B_PERMUTATIONS)) {
  # Draw random gene sets of sizes n_pd, n_ad from universe
  a <- sample.int(uN, n_pd)
  c <- sample.int(uN, n_ad)
  ov <- intersect(a, c)
  if (length(ov) > 0) {
    # Assign random independent directions in each disease
    concord <- sum(sample(c(-1, 1), length(ov), replace = TRUE) ==
                   sample(c(-1, 1), length(ov), replace = TRUE))
    null[b] <- concord
  } else {
    null[b] <- 0L
  }
}

perm_p <- (1 + sum(null >= n_shared)) / (B_PERMUTATIONS + 1)

cat(sprintf("  Observed |S|: %d\n", n_shared))
cat(sprintf("  Null mean: %.2f  SD: %.2f  max: %d\n",
            mean(null), sd(null), max(null)))
cat(sprintf("  Permutation p (>= |S|): %.4e\n", perm_p))

# ── (2) Hypergeometric test ──────────────────────────────────────────────────
hp <- phyper(raw_overlap - 1, n_pd, uN - n_pd, n_ad, lower.tail = FALSE)
cat(sprintf("  Hypergeometric overlap p: %.4e\n", hp))

# ── (3) Direction-agreement binomial test ────────────────────────────────────
if (raw_overlap > 0) {
  dir_p <- binom.test(n_shared, raw_overlap, p = 0.5,
                      alternative = "greater")$p.value
  cat(sprintf("  Direction-agreement binomial p: %.4e\n", dir_p))
} else {
  dir_p <- NA
}

# ═════════════════════════════════════════════════════════════════════════════
# 2D. EFFECT-SIZE CONCORDANCE (continuous, all measurable genes)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 2D. Effect-Size Concordance ──\n")

# Read full discovery tables (all genes)
pd_full <- read.csv(file.path(STEP1_OUT, "01_PD_discovery_full.csv"),
                    stringsAsFactors = FALSE)
ad_full <- read.csv(file.path(STEP1_OUT, "01_AD_discovery_full.csv"),
                    stringsAsFactors = FALSE)

# Gene symbol is in first column (row name, named "")
gene_col_pd <- colnames(pd_full)[1]
gene_col_ad <- colnames(ad_full)[1]

# Subset to shared universe
pd_univ <- pd_full[pd_full[[gene_col_pd]] %in% U, c(gene_col_pd, "logFC")]
ad_univ <- ad_full[ad_full[[gene_col_ad]] %in% U, c(gene_col_ad, "logFC")]
colnames(pd_univ) <- c("gene", "logFC_PD")
colnames(ad_univ) <- c("gene", "logFC_AD")

fc_merged <- merge(pd_univ, ad_univ, by = "gene")
cat(sprintf("  Genes for effect-size correlation: %d\n", nrow(fc_merged)))

# (a) All shared-universe genes
rho_all <- cor(fc_merged$logFC_PD, fc_merged$logFC_AD,
               method = "spearman", use = "complete.obs")
p_all   <- cor.test(fc_merged$logFC_PD, fc_merged$logFC_AD,
                    method = "spearman", use = "complete.obs")$p.value

cat(sprintf("  Spearman rho (all %d genes): %.4f  p=%.4e\n",
            nrow(fc_merged), rho_all, p_all))

# (b) Union of DEGs (all genes that are DEG in either disease)
deg_union <- unique(c(pd_degs$gene, ad_degs$gene))
fc_degs <- fc_merged[fc_merged$gene %in% deg_union, ]

if (nrow(fc_degs) > 5) {
  rho_degs <- cor(fc_degs$logFC_PD, fc_degs$logFC_AD,
                  method = "spearman", use = "complete.obs")
  p_degs <- cor.test(fc_degs$logFC_PD, fc_degs$logFC_AD,
                     method = "spearman", use = "complete.obs")$p.value
  cat(sprintf("  Spearman rho (DEG union, %d genes): %.4f  p=%.4e\n",
              nrow(fc_degs), rho_degs, p_degs))
} else {
  rho_degs <- NA; p_degs <- NA
}

# ═════════════════════════════════════════════════════════════════════════════
# 2E. OUTPUTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 2E. Writing Outputs ──\n")

# 02_shared_signature.csv
sig_out <- S[, c("gene", "disc_logFC_PD", "disc_logFC_AD", "val_logFC_PD",
                  "val_logFC_AD", "direction")]
colnames(sig_out) <- c("gene", "logFC_PD_disc", "logFC_AD_disc",
                        "logFC_PD_val", "logFC_AD_val", "direction")
sig_out <- sig_out[order(-abs(sig_out$logFC_PD_disc)), ]
write.csv(sig_out, file.path(STEP2_OUT, "02_shared_signature.csv"), row.names = FALSE)
cat(sprintf("  ✓ 02_shared_signature.csv  (%d genes)\n", nrow(sig_out)))

# 02_overlap_stats.txt
writeLines(c(
  sprintf("=== STEP 2 — Cross-Disease Concordance: Overlap Statistics ==="),
  sprintf(""),
  sprintf("Shared-Measurable Universe (genes in all 4 cohorts): %d", uN),
  sprintf(""),
  sprintf("Validated PD DEGs (in universe): %d", n_pd),
  sprintf("Validated AD DEGs (in universe): %d", n_ad),
  sprintf(""),
  sprintf("Raw overlap (D_PD ∩ D_AD): %d", raw_overlap),
  sprintf("Shared — direction-concordant (S): %d", n_shared),
  sprintf("  Up in both:  %d", n_up),
  sprintf("  Down in both: %d", n_down),
  sprintf("Discordant overlap: %d", n_discordant),
  sprintf(""),
  sprintf("Direction-agreement rate: %d/%d (%.1f%%)",
          n_shared, raw_overlap,
          if (raw_overlap > 0) n_shared / raw_overlap * 100 else 0),
  sprintf("Direction-agreement binomial p: %.4e", dir_p)
), file.path(STEP2_OUT, "02_overlap_stats.txt"))
cat("  ✓ 02_overlap_stats.txt\n")

# 02_permutation_result.txt
writeLines(c(
  sprintf("=== Permutation Test (joint overlap + direction) ==="),
  sprintf(""),
  sprintf("Observed concordant overlap |S|: %d", n_shared),
  sprintf("Null mean: %.2f  Null SD: %.2f  Null max: %d",
          mean(null), sd(null), max(null)),
  sprintf("Permutation p-value: %.4e  (B = %d)", perm_p, B_PERMUTATIONS),
  sprintf(""),
  sprintf("H0: genes and directions are independent across diseases."),
  sprintf("The test jointly evaluates overlap size AND direction agreement.")
), file.path(STEP2_OUT, "02_permutation_result.txt"))
cat("  ✓ 02_permutation_result.txt\n")

# 02_hypergeometric_result.txt
writeLines(c(
  sprintf("=== Hypergeometric Test (overlap size only, secondary) ==="),
  sprintf(""),
  sprintf("n_PD: %d,  n_AD: %d,  universe: %d", n_pd, n_ad, uN),
  sprintf("Observed overlap: %d", raw_overlap),
  sprintf("Hypergeometric p: %.4e", hp),
  sprintf(""),
  sprintf("This is a sanity check; the permutation test is primary.")
), file.path(STEP2_OUT, "02_hypergeometric_result.txt"))
cat("  ✓ 02_hypergeometric_result.txt\n")

# 02_effect_size_concordance.txt
writeLines(c(
  sprintf("=== Effect-Size Concordance (Spearman correlation of log2FC) ==="),
  sprintf(""),
  sprintf("All shared-universe genes (n=%d):", nrow(fc_merged)),
  sprintf("  Spearman rho = %.4f  p = %.4e", rho_all, p_all),
  sprintf(""),
  sprintf("DEG union only (n=%d):", nrow(fc_degs)),
  sprintf("  Spearman rho = %.4f  p = %.4e",
          ifelse(is.na(rho_degs), NA, rho_degs),
          ifelse(is.na(p_degs), NA, p_degs)),
  sprintf(""),
  sprintf("A positive, significant rho supports a globally shared"),
  sprintf("transcriptional program independent of any DEG threshold.")
), file.path(STEP2_OUT, "02_effect_size_concordance.txt"))
cat("  ✓ 02_effect_size_concordance.txt\n")

# ═════════════════════════════════════════════════════════════════════════════
# 2E. CONCORDANCE SCATTER (the core figure)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Plotting ──\n")

# Annotate the merged data for plotting
plot_data <- merged
plot_data$direction <- ifelse(plot_data$concordant,
  ifelse(plot_data$dir_PD > 0, "UP", "DOWN"),
  NA)

# Add background: all shared-universe genes with subtle dots
bg <- fc_merged
bg$in_overlap <- bg$gene %in% merged$gene

p <- ggplot() +
  # Background: all genes in shared universe
  geom_point(data = bg[!bg$in_overlap, ],
             aes(x = logFC_PD, y = logFC_AD),
             size = 0.15, alpha = 0.25, color = "grey80") +
  # Discordant overlap genes
  geom_point(data = plot_data[!plot_data$concordant, ],
             aes(x = disc_logFC_PD, y = disc_logFC_AD),
             size = 1.2, alpha = 0.7, color = "grey50") +
  # Concordant overlap genes (on top for visibility)
  geom_point(data = plot_data[plot_data$concordant, ],
             aes(x = disc_logFC_PD, y = disc_logFC_AD,
                 color = direction),
             size = 1.2, alpha = 0.8) +
  scale_color_manual(values = c("UP" = "#A23B72", "DOWN" = "#2E86AB")) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey40") +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "grey40") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted",
              linewidth = 0.4, color = "grey50") +
  labs(
    title = "Cross-Disease Concordance: PD vs AD",
    subtitle = sprintf(
      "%d shared genes (%d up, %d down)  |  %d discordant\nPermutation p = %.2e  |  Spearman rho = %.3f  |  Hypergeometric p = %.2e",
      n_shared, n_up, n_down, n_discordant,
      perm_p, rho_all, hp),
    x = "log2 Fold Change — PD (GSE10334)",
    y = "log2 Fold Change — AD (GSE122063)",
    color = "Shared direction"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.subtitle = element_text(size = 9)
  )

ggsave(file.path(STEP2_PLOTS, "02_concordance_scatter.pdf"), p,
       width = 8, height = 8)
cat("  ✓ 02_concordance_scatter.pdf\n")

# Additional: permutation null distribution histogram
p_null <- data.frame(null = null)
p_hist <- ggplot(p_null, aes(x = null)) +
  geom_histogram(bins = 60, fill = "grey70", color = "grey40", linewidth = 0.2) +
  geom_vline(xintercept = n_shared, color = "firebrick", linewidth = 1) +
  annotate("text", x = n_shared, y = Inf,
           label = sprintf("observed = %d", n_shared),
           vjust = -0.5, hjust = -0.1, color = "firebrick", size = 3.5) +
  labs(
    title = "Permutation Null Distribution",
    subtitle = sprintf("B = %d, p = %.4e", B_PERMUTATIONS, perm_p),
    x = "Direction-concordant overlap size",
    y = "Frequency"
  ) +
  theme_minimal(base_size = 11)

ggsave(file.path(STEP2_PLOTS, "02_permutation_null.pdf"), p_hist,
       width = 7, height = 5)
cat("  ✓ 02_permutation_null.pdf\n")

# ═════════════════════════════════════════════════════════════════════════════
# SUMMARY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat(sprintf("║  STEP 2 COMPLETE                                       ║\n"))
cat(sprintf("║  Shared signature: %d genes (%d UP, %d DOWN)       ║\n",
            n_shared, n_up, n_down))
cat(sprintf("║  Permutation p: %.4e  |  Spearman rho: %.3f         ║\n",
            perm_p, rho_all))
cat("╚══════════════════════════════════════════════════════════╝\n")

# Return list for downstream Steps 3-7
invisible(list(
  signature  = list(S = S, merged = merged,
                    n_pd = n_pd, n_ad = n_ad,
                    raw_overlap = raw_overlap,
                    n_shared = n_shared, n_up = n_up, n_down = n_down,
                    n_discordant = n_discordant),
  universe   = U,
  universe_n = uN,
  permutation = list(observed = n_shared, null = null,
                     null_mean = mean(null), null_sd = sd(null),
                     p_value = perm_p, B = B_PERMUTATIONS),
  hypergeometric = list(p_value = hp),
  dir_p      = dir_p,
  effect_size = list(rho_all = rho_all, p_all = p_all,
                     rho_degs = rho_degs, p_degs = p_degs)
))
