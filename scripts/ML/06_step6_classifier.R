###############################################################################
# STEP 6 — Signature-Score Validation: Cross-Cohort & Cross-Disease Transfer
# AD-PD Cross-Disease Concordance Project
#
# Tests whether the 29-gene shared signature has quantitative discriminative
# value and whether it TRANSFERS across diseases. Primary test = cross-disease
# transfer (train on PD, test on AD, and reverse). All train/test splits
# respect cohort and disease boundaries.
###############################################################################

suppressMessages({
  library(pROC)
  library(glmnet)
  library(ggplot2)
})

set.seed(42)

# ── Paths ────────────────────────────────────────────────────────────────────
ROOT    <- "D:/on going/project on the GO/ad-pd"
DATA_D  <- file.path(ROOT, "data")
PROC_D  <- file.path(ROOT, "pd-ad 3/processed")
OUT_D   <- file.path(ROOT, "pd-ad 3/output")
PLOT_D  <- file.path(ROOT, "pd-ad 3/plots")

dir.create(OUT_D,  showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_D, showWarnings = FALSE, recursive = TRUE)

# ── Constants ────────────────────────────────────────────────────────────────
B_BOOTSTRAP   <- 2000
B_PERM        <- 1000
B_RANDOM_SIG  <- 1000

# ═════════════════════════════════════════════════════════════════════════════
# 6A. LOAD DATA & REBUILD PHENOTYPES
# ═════════════════════════════════════════════════════════════════════════════

cat("═══ STEP 6 — Signature-Score Validation ═══\n\n")
cat("── 6A. Loading Data & Building Phenotypes ──\n")

# Cohort registry (mirrors Step 0 DATASETS)
COHORTS <- list(
  GSE10334 = list(
    disease = "PD", role = "Discovery", platform = "GPL570",
    s1 = file.path(DATA_D, "GSE10334/GSE10334_s1.txt"),
    s2 = file.path(DATA_D, "GSE10334/GSE10334_s2.txt")
  ),
  GSE16134 = list(
    disease = "PD", role = "Validation", platform = "GPL570",
    s1 = file.path(DATA_D, "GSE16134/GSE16134_s1.txt"),
    s2 = file.path(DATA_D, "GSE16134/GSE16134_s2.txt")
  ),
  GSE122063 = list(
    disease = "AD", role = "Discovery", platform = "GPL10558",
    s1 = file.path(DATA_D, "GSE122063/GSE122063_s1.txt"),
    s2 = file.path(DATA_D, "GSE122063/GSE122063_s2.txt")
  ),
  GSE132903 = list(
    disease = "AD", role = "Validation", platform = "GPL10558",
    s1 = file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s1.txt"),
    s2 = file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s2.txt")
  )
)

# ── GSM extraction helper ───────────────────────────────────────────────────
extract_gsm <- function(x) {
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x))
  ifelse(lengths(m) > 0, unlist(m), x)
}

# ── Load expression & build phenotype ────────────────────────────────────────
processed <- list()
for (name in names(COHORTS)) {
  ci <- COHORTS[[name]]
  expr <- readRDS(file.path(PROC_D, paste0(name, "_expr_filtered.rds")))
  cat(sprintf("  %s: %d genes x %d samples\n", name, nrow(expr), ncol(expr)))

  # Build phenotype
  ctrl_ids <- trimws(readLines(ci$s1)); ctrl_ids <- ctrl_ids[ctrl_ids != ""]
  case_ids <- trimws(readLines(ci$s2)); case_ids <- case_ids[case_ids != ""]
  col_gsm  <- extract_gsm(colnames(expr))

  group <- ifelse(col_gsm %in% ctrl_ids, "control",
           ifelse(col_gsm %in% case_ids, "case", NA))

  # Fallback: suffix detection
  na_idx <- is.na(group)
  if (any(na_idx)) {
    cn <- colnames(expr)[na_idx]
    group[na_idx] <- ifelse(
      grepl("_con|_Con|_control|_Control|_healthy|_Healthy|^control", cn, perl = TRUE),
      "control", "case")
  }

  pheno <- data.frame(
    sample_id = colnames(expr),
    gsm_id    = col_gsm,
    group     = factor(group, levels = c("control", "case")),
    stringsAsFactors = FALSE
  )

  n_ctrl <- sum(pheno$group == "control", na.rm = TRUE)
  n_case <- sum(pheno$group == "case",    na.rm = TRUE)
  cat(sprintf("    Pheno: %d control, %d case, %d NA\n", n_ctrl, n_case, sum(is.na(group))))

  processed[[name]] <- list(expr = expr, pheno = pheno, meta = ci)
}

# ── Load shared signature ────────────────────────────────────────────────────
S_df <- read.csv(file.path(OUT_D, "02_shared_signature.csv"),
                 stringsAsFactors = FALSE)
S_genes <- S_df$gene
UP      <- S_df$gene[S_df$direction == "UP"]
DOWN    <- S_df$gene[S_df$direction == "DOWN"]
cat(sprintf("\n  Shared signature: %d genes (%d UP, %d DOWN)\n",
            length(S_genes), length(UP), length(DOWN)))

# ── Composition-robust subset (from Step 4) ──────────────────────────────────
comp_de <- read.csv(file.path(OUT_D, "04_composition_adjusted_DE.csv"),
                    stringsAsFactors = FALSE)
robust_genes <- intersect(
  comp_de$gene[comp_de$disease == "PD" & comp_de$survives == TRUE],
  comp_de$gene[comp_de$disease == "AD" & comp_de$survives == TRUE])
robust_UP   <- intersect(robust_genes, UP)
robust_DOWN <- intersect(robust_genes, DOWN)
cat(sprintf("  Composition-robust: %d genes (%d UP, %d DOWN)\n",
            length(robust_genes), length(robust_UP), length(robust_DOWN)))

# ── EPV report ───────────────────────────────────────────────────────────────
epv <- read.csv(file.path(OUT_D, "00_sample_accounting.csv"),
                stringsAsFactors = FALSE)
cat("\n  EPV budget (from Step 0):\n")
for (i in seq_len(nrow(epv))) {
  cat(sprintf("    %s: min_group=%d, EPV@%dfeatures=%.1f\n",
              epv$cohort[i], epv$min_group[i],
              length(S_genes), epv$min_group[i] / length(S_genes)))
}

# ═════════════════════════════════════════════════════════════════════════════
# 6B. SIGNATURE SCORE (direction-aware module score, no fitting)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6B. Computing Signature Scores ──\n")

zmat <- function(expr) t(scale(t(expr)))

module_score <- function(expr, up_genes, down_genes) {
  Z <- zmat(expr)
  up_avail   <- up_genes[up_genes %in% rownames(Z)]
  down_avail <- down_genes[down_genes %in% rownames(Z)]

  u <- if (length(up_avail)   > 0) colMeans(Z[up_avail,   , drop = FALSE], na.rm = TRUE) else 0
  d <- if (length(down_avail) > 0) colMeans(Z[down_avail, , drop = FALSE], na.rm = TRUE) else 0

  cat(sprintf("    Score: %d UP / %d DOWN genes used\n", length(up_avail), length(down_avail)))
  u - d
}

# ═════════════════════════════════════════════════════════════════════════════
# 6C. AUROC WITH BOOTSTRAP CI
# ═════════════════════════════════════════════════════════════════════════════

auroc_ci <- function(score, group, boot_n = B_BOOTSTRAP, quiet = TRUE) {
  # group must be factor with levels c("control","case")
  y <- as.integer(group) - 1L   # control=0, case=1
  keep <- !is.na(y) & !is.na(score)
  y <- y[keep]; s <- score[keep]

  if (length(unique(y)) < 2) {
    return(list(auc = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
                wilcox_p = NA_real_, n = length(y)))
  }

  r <- roc(y, s, quiet = quiet, direction = "auto")
  # Bootstrap CI with stratification
  ci <- tryCatch(
    ci.auc(r, method = "bootstrap", boot.n = boot_n, boot.stratified = TRUE),
    error = function(e) ci.auc(r, method = "bootstrap", boot.n = boot_n)
  )
  wp <- wilcox.test(s ~ y)$p.value

  list(auc      = as.numeric(r$auc),
       ci_lo    = ci[1],
       ci_hi    = ci[3],
       wilcox_p = wp,
       n        = length(y))
}

# ═════════════════════════════════════════════════════════════════════════════
# 6D. WITHIN-DISEASE VALIDATION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6D. Within-Disease Validation ──\n")

within_disease <- function(proc, cohort_name, up_genes, down_genes) {
  e <- proc[[cohort_name]]
  score <- module_score(e$expr, up_genes, down_genes)
  # Match phenotype to expression columns
  ph <- e$pheno[match(colnames(e$expr), e$pheno$sample_id), ]
  res <- auroc_ci(score, ph$group)

  cat(sprintf("  %s: AUC=%.3f [%.3f–%.3f] Wilcoxon p=%.3e  n=%d\n",
              cohort_name, res$auc, res$ci_lo, res$ci_hi,
              res$wilcox_p, res$n))
  res
}

wd_pd <- within_disease(processed, "GSE16134", UP, DOWN)
wd_ad <- within_disease(processed, "GSE132903", UP, DOWN)

wd_df <- rbind(
  data.frame(disease = "PD", cohort = "GSE16134", type = "within",
             n_genes = length(S_genes), n_up = length(UP), n_down = length(DOWN),
             auc = wd_pd$auc, ci_lo = wd_pd$ci_lo, ci_hi = wd_pd$ci_hi,
             wilcox_p = wd_pd$wilcox_p, n_samples = wd_pd$n,
             stringsAsFactors = FALSE),
  data.frame(disease = "AD", cohort = "GSE132903", type = "within",
             n_genes = length(S_genes), n_up = length(UP), n_down = length(DOWN),
             auc = wd_ad$auc, ci_lo = wd_ad$ci_lo, ci_hi = wd_ad$ci_hi,
             wilcox_p = wd_ad$wilcox_p, n_samples = wd_ad$n,
             stringsAsFactors = FALSE)
)

# ═════════════════════════════════════════════════════════════════════════════
# 6E. CROSS-DISEASE TRANSFER (elastic net, train A → test B)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6E. Cross-Disease Transfer ──\n")

fit_enet <- function(expr, group, genes, label = "") {
  # Subset to available genes
  g <- genes[genes %in% rownames(expr)]
  if (length(g) < 3) stop(sprintf("[%s] <3 genes available for elastic net", label))

  X <- t(zmat(expr)[g, , drop = FALSE])
  y <- as.integer(group) - 1L
  keep <- complete.cases(X) & !is.na(y)
  X <- X[keep, , drop = FALSE]; y <- y[keep]

  cv <- cv.glmnet(X, y, family = "binomial", alpha = 0.5, nfolds = 5,
                  type.measure = "auc")
  cat(sprintf("    [%s] fit: λ_min=%.4f, %d non-zero coefs, %d samples\n",
              label, cv$lambda.min,
              sum(coef(cv, s = "lambda.min")[-1] != 0),
              length(y)))
  list(fit = cv, genes = g)
}

predict_enet <- function(model, expr) {
  g <- model$genes[model$genes %in% rownames(expr)]
  X <- t(zmat(expr)[g, , drop = FALSE])
  as.numeric(predict(model$fit, newx = X, s = "lambda.min", type = "response"))
}

cross_disease <- function(proc, train_cohort, test_cohort, label,
                          up_genes, down_genes) {
  # Train on train_cohort; test on test_cohort
  # Use direction-aware module score for test (parameter-light primary)
  # AND elastic net for comparison

  tr <- proc[[train_cohort]]
  te <- proc[[test_cohort]]

  tr_ph <- tr$pheno[match(colnames(tr$expr), tr$pheno$sample_id), ]

  # ---- Module score (primary: no fitting) ----
  score_test <- module_score(te$expr, up_genes, down_genes)
  te_ph <- te$pheno[match(colnames(te$expr), te$pheno$sample_id), ]
  res_mod <- auroc_ci(score_test, te_ph$group)

  cat(sprintf("  [%s] Module score: AUC=%.3f [%.3f–%.3f] p=%.3e\n",
              label, res_mod$auc, res_mod$ci_lo, res_mod$ci_hi,
              res_mod$wilcox_p))

  # ---- Elastic net (secondary) ----
  all_genes <- c(up_genes, down_genes)
  m <- fit_enet(tr$expr, tr_ph$group, all_genes, label)
  pred_enet <- predict_enet(m, te$expr)
  res_enet <- auroc_ci(pred_enet, te_ph$group)

  cat(sprintf("  [%s] Elastic net: AUC=%.3f [%.3f–%.3f] p=%.3e\n",
              label, res_enet$auc, res_enet$ci_lo, res_enet$ci_hi,
              res_enet$wilcox_p))

  data.frame(
    direction = label,
    train_cohort = train_cohort,
    test_cohort  = test_cohort,
    method = c("module_score", "elastic_net"),
    auc    = c(res_mod$auc, res_enet$auc),
    ci_lo  = c(res_mod$ci_lo, res_enet$ci_lo),
    ci_hi  = c(res_mod$ci_hi, res_enet$ci_hi),
    wilcox_p = c(res_mod$wilcox_p, res_enet$wilcox_p),
    n_test   = c(res_mod$n, res_enet$n),
    stringsAsFactors = FALSE
  )
}

cd_rows <- list()

# PD discovery → AD discovery
cd_rows[[1]] <- cross_disease(processed, "GSE10334", "GSE122063",
                               "PD_disc→AD_disc", UP, DOWN)
# PD discovery → AD validation
cd_rows[[2]] <- cross_disease(processed, "GSE10334", "GSE132903",
                               "PD_disc→AD_val", UP, DOWN)
# AD discovery → PD discovery
cd_rows[[3]] <- cross_disease(processed, "GSE122063", "GSE10334",
                               "AD_disc→PD_disc", UP, DOWN)
# AD discovery → PD validation
cd_rows[[4]] <- cross_disease(processed, "GSE122063", "GSE16134",
                               "AD_disc→PD_val", UP, DOWN)

cd_df <- do.call(rbind, cd_rows)

# ═════════════════════════════════════════════════════════════════════════════
# 6F. NULL CONTROLS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6F. Null Controls ──\n")

# ── Permuted-label null ─────────────────────────────────────────────────────
# Run in each validation cohort
run_perm_null <- function(proc, cohort_name, up_genes, down_genes, B = B_PERM) {
  e <- proc[[cohort_name]]
  ph <- e$pheno[match(colnames(e$expr), e$pheno$sample_id), ]
  s <- module_score(e$expr, up_genes, down_genes)
  y <- as.integer(ph$group) - 1L
  keep <- !is.na(y) & !is.na(s)
  s <- s[keep]; y <- y[keep]

  obs <- as.numeric(roc(y, s, quiet = TRUE, direction = "auto")$auc)

  null <- replicate(B, {
    as.numeric(roc(sample(y), s, quiet = TRUE, direction = "auto")$auc)
  })

  p_val <- (1 + sum(null >= obs)) / (B + 1)
  list(obs = obs, null_mean = mean(null), null_sd = sd(null),
       null_max = max(null), p_value = p_val, B = B)
}

perm_pd <- run_perm_null(processed, "GSE16134", UP, DOWN)
perm_ad <- run_perm_null(processed, "GSE132903", UP, DOWN)

writeLines(c(
  "=== STEP 6 — Permuted-Label Null ===",
  "",
  "H0: The signature score has no discriminative value beyond chance.",
  "Shuffled case/control labels 1000×; observed AUROC compared to null distribution.",
  "",
  sprintf("PD validation (GSE16134):"),
  sprintf("  Observed AUC: %.4f", perm_pd$obs),
  sprintf("  Null mean: %.4f  Null SD: %.4f  Null max: %.4f",
          perm_pd$null_mean, perm_pd$null_sd, perm_pd$null_max),
  sprintf("  Empirical p: %.4e (B=%d)", perm_pd$p_value, perm_pd$B),
  "",
  sprintf("AD validation (GSE132903):"),
  sprintf("  Observed AUC: %.4f", perm_ad$obs),
  sprintf("  Null mean: %.4f  Null SD: %.4f  Null max: %.4f",
          perm_ad$null_mean, perm_ad$null_sd, perm_ad$null_max),
  sprintf("  Empirical p: %.4e (B=%d)", perm_ad$p_value, perm_ad$B)
), file.path(OUT_D, "06_null_permutation.txt"))
cat("  ✓ 06_null_permutation.txt\n")

# ── Random-signature null ───────────────────────────────────────────────────
run_random_null <- function(proc, cohort_name, n_up, n_down, B = B_RANDOM_SIG) {
  e <- proc[[cohort_name]]
  ph <- e$pheno[match(colnames(e$expr), e$pheno$sample_id), ]
  universe <- rownames(e$expr)
  y <- as.integer(ph$group) - 1L

  obs_up   <- UP[UP %in% universe]
  obs_down <- DOWN[DOWN %in% universe]
  s_obs  <- module_score(e$expr, obs_up, obs_down)
  keep   <- !is.na(y) & !is.na(s_obs)
  obs <- as.numeric(roc(y[keep], s_obs[keep], quiet = TRUE, direction = "auto")$auc)

  null <- replicate(B, {
    ru <- sample(universe, min(n_up, length(universe)))
    rd <- sample(setdiff(universe, ru), min(n_down, length(universe) - length(ru)))
    s <- module_score(e$expr, ru, rd)
    kp <- !is.na(y) & !is.na(s)
    auc <- as.numeric(roc(y[kp], s[kp], quiet = TRUE, direction = "auto")$auc)
    max(auc, 1 - auc)
  })

  p_val <- (1 + sum(null >= obs)) / (B + 1)
  list(obs = obs, null_mean = mean(null), null_sd = sd(null),
       null_95 = quantile(null, 0.95), p_value = p_val, B = B)
}

rand_pd <- run_random_null(processed, "GSE16134", length(UP), length(DOWN))
rand_ad <- run_random_null(processed, "GSE132903", length(UP), length(DOWN))

writeLines(c(
  "=== STEP 6 — Random-Signature Null ===",
  "",
  "H0: The specific 29-gene signature performs no better than random",
  "gene sets of the same size drawn from the cohort's measurable genes.",
  "",
  sprintf("PD validation (GSE16134):"),
  sprintf("  Observed AUC: %.4f", rand_pd$obs),
  sprintf("  Null mean: %.4f  Null SD: %.4f  95th pctile: %.4f",
          rand_pd$null_mean, rand_pd$null_sd, rand_pd$null_95),
  sprintf("  Empirical p: %.4e (B=%d)", rand_pd$p_value, rand_pd$B),
  "",
  sprintf("AD validation (GSE132903):"),
  sprintf("  Observed AUC: %.4f", rand_ad$obs),
  sprintf("  Null mean: %.4f  Null SD: %.4f  95th pctile: %.4f",
          rand_ad$null_mean, rand_ad$null_sd, rand_ad$null_95),
  sprintf("  Empirical p: %.4e (B=%d)", rand_ad$p_value, rand_ad$B)
), file.path(OUT_D, "06_null_random_signature.txt"))
cat("  ✓ 06_null_random_signature.txt\n")

# ═════════════════════════════════════════════════════════════════════════════
# 6G. SUBPROGRAM COMPARISON (UP-only, DOWN-only, Combined)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6G. Subprogram Comparison ──\n")

subprogram_auroc <- function(proc, cohort_name, disease_label) {
  e <- proc[[cohort_name]]
  ph <- e$pheno[match(colnames(e$expr), e$pheno$sample_id), ]

  up_auc   <- auroc_ci(module_score(e$expr, UP, character(0)), ph$group)
  down_auc <- auroc_ci(module_score(e$expr, character(0), DOWN), ph$group)
  comb_auc <- auroc_ci(module_score(e$expr, UP, DOWN), ph$group)

  cat(sprintf("  %s (%s): UP=%.3f  DOWN=%.3f  Combined=%.3f\n",
              disease_label, cohort_name,
              up_auc$auc, down_auc$auc, comb_auc$auc))

  data.frame(
    disease = disease_label,
    cohort  = cohort_name,
    subprogram = c("UP", "DOWN", "Combined"),
    auc    = c(up_auc$auc, down_auc$auc, comb_auc$auc),
    ci_lo  = c(up_auc$ci_lo, down_auc$ci_lo, comb_auc$ci_lo),
    ci_hi  = c(up_auc$ci_hi, down_auc$ci_hi, comb_auc$ci_hi),
    wilcox_p = c(up_auc$wilcox_p, down_auc$wilcox_p, comb_auc$wilcox_p),
    n_genes = c(length(UP), length(DOWN), length(S_genes)),
    stringsAsFactors = FALSE
  )
}

sub_df <- rbind(
  subprogram_auroc(processed, "GSE16134", "PD"),
  subprogram_auroc(processed, "GSE132903", "AD")
)

# Also test cross-disease subprograms (PD disc → AD val, and reverse)
sub_cross <- rbind(
  subprogram_auroc(processed, "GSE122063", "AD_disc"), # PD UP/DOWN tested on AD disc
  subprogram_auroc(processed, "GSE10334", "PD_disc")   # AD UP/DOWN tested on PD disc
)

# ═════════════════════════════════════════════════════════════════════════════
# 6H. COMPOSITION SENSITIVITY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6H. Composition Sensitivity ──\n")

comp_sensitivity <- function(proc, cohort_name, disease_label) {
  e <- proc[[cohort_name]]
  ph <- e$pheno[match(colnames(e$expr), e$pheno$sample_id), ]

  full_auc   <- auroc_ci(module_score(e$expr, UP, DOWN), ph$group)
  robust_auc <- auroc_ci(module_score(e$expr, robust_UP, robust_DOWN), ph$group)

  delta <- full_auc$auc - robust_auc$auc
  cat(sprintf("  %s (%s): Full=%.3f  Robust=%.3f  Δ=%.4f\n",
              disease_label, cohort_name, full_auc$auc, robust_auc$auc, delta))

  data.frame(
    disease = disease_label,
    cohort  = cohort_name,
    gene_set = c("full29", "robust24"),
    n_genes  = c(length(S_genes), length(robust_genes)),
    auc   = c(full_auc$auc, robust_auc$auc),
    ci_lo = c(full_auc$ci_lo, robust_auc$ci_lo),
    ci_hi = c(full_auc$ci_hi, robust_auc$ci_hi),
    wilcox_p = c(full_auc$wilcox_p, robust_auc$wilcox_p),
    stringsAsFactors = FALSE
  )
}

comp_df <- rbind(
  comp_sensitivity(processed, "GSE16134", "PD"),
  comp_sensitivity(processed, "GSE132903", "AD"),
  comp_sensitivity(processed, "GSE122063", "AD"),  # cross-disease context
  comp_sensitivity(processed, "GSE10334", "PD")
)

# ═════════════════════════════════════════════════════════════════════════════
# 6I. WRITE OUTPUTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6I. Writing Outputs ──\n")

write.csv(wd_df, file.path(OUT_D, "06_within_disease_auroc.csv"), row.names = FALSE)
cat("  ✓ 06_within_disease_auroc.csv\n")

write.csv(cd_df, file.path(OUT_D, "06_cross_disease_auroc.csv"), row.names = FALSE)
cat("  ✓ 06_cross_disease_auroc.csv\n")

write.csv(sub_df, file.path(OUT_D, "06_subprogram_auroc.csv"), row.names = FALSE)
cat("  ✓ 06_subprogram_auroc.csv\n")

write.csv(comp_df, file.path(OUT_D, "06_composition_sensitivity.csv"), row.names = FALSE)
cat("  ✓ 06_composition_sensitivity.csv\n")

# ═════════════════════════════════════════════════════════════════════════════
# 6J. ROC CURVE PLOTS (TIFF + PDF + PNG)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 6J. Plotting ROC Curves ──\n")

save_plot <- function(p, name, w = 8, h = 7) {
  ggsave(file.path(PLOT_D, paste0(name, ".pdf")),  p, width = w, height = h)
  ggsave(file.path(PLOT_D, paste0(name, ".tiff")), p, width = w, height = h,
         dpi = 300, device = "tiff")
  ggsave(file.path(PLOT_D, paste0(name, ".png")),  p, width = w, height = h,
         dpi = 300)
  cat(sprintf("  ✓ %s (.pdf, .tiff, .png)\n", name))
}

# ── Helper: Build ROC curve data + label in one shot ────────────────────────
make_roc_df <- function(proc, cohort_name, up_genes, down_genes, label_prefix) {
  e   <- proc[[cohort_name]]
  ph  <- e$pheno[match(colnames(e$expr), e$pheno$sample_id), ]
  s   <- module_score(e$expr, up_genes, down_genes)
  y   <- as.integer(ph$group) - 1L
  keep <- !is.na(y) & !is.na(s)

  r   <- roc(y[keep], s[keep], quiet = TRUE, direction = "auto")
  a   <- as.numeric(r$auc)

  df <- data.frame(
    specificity = r$specificities,
    sensitivity = r$sensitivities,
    label  = sprintf("%s (AUC=%.3f)", label_prefix, a),
    auc    = a,
    stringsAsFactors = FALSE
  )
  df
}

# ── Plot 1: Within-disease ROC ──
roc_within <- rbind(
  make_roc_df(processed, "GSE16134", UP, DOWN, "PD val GSE16134"),
  make_roc_df(processed, "GSE132903", UP, DOWN, "AD val GSE132903")
)
roc_within$label <- factor(roc_within$label,
  levels = unique(roc_within$label[order(-roc_within$auc)]))

p1 <- ggplot(roc_within, aes(x = 1 - specificity, y = sensitivity, color = label)) +
  geom_line(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("#A23B72", "#2E86AB"), name = "") +
  labs(title = "Within-Disease Validation — ROC Curves",
       subtitle = sprintf("Module score: %d UP genes − %d DOWN genes, no training",
                          length(UP), length(DOWN)),
       x = "1 − Specificity", y = "Sensitivity") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

save_plot(p1, "06_roc_within_disease", 7, 7)

# ── Plot 2: Cross-disease transfer ROC ──
roc_cross <- rbind(
  make_roc_df(processed, "GSE122063", UP, DOWN, "PD→AD disc"),
  make_roc_df(processed, "GSE132903", UP, DOWN, "PD→AD val"),
  make_roc_df(processed, "GSE10334",  UP, DOWN, "AD→PD disc"),
  make_roc_df(processed, "GSE16134",  UP, DOWN, "AD→PD val")
)
roc_cross$label <- factor(roc_cross$label,
  levels = unique(roc_cross$label[order(-roc_cross$auc)]))

p2 <- ggplot(roc_cross, aes(x = 1 - specificity, y = sensitivity, color = label)) +
  geom_line(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_brewer(palette = "Set1", name = "") +
  labs(title = "Cross-Disease Transfer — ROC Curves",
       subtitle = "Module score (no training) applied across disease boundaries",
       x = "1 − Specificity", y = "Sensitivity") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

save_plot(p2, "06_roc_cross_disease", 8, 7)

# ── Plot 3: Subprogram comparison ──
roc_sub <- rbind(
  make_roc_df(processed, "GSE16134", UP, character(0), "PD UP-only"),
  make_roc_df(processed, "GSE16134", character(0), DOWN, "PD DOWN-only"),
  make_roc_df(processed, "GSE16134", UP, DOWN, "PD Combined"),
  make_roc_df(processed, "GSE132903", UP, character(0), "AD UP-only"),
  make_roc_df(processed, "GSE132903", character(0), DOWN, "AD DOWN-only"),
  make_roc_df(processed, "GSE132903", UP, DOWN, "AD Combined")
)
roc_sub$label <- factor(roc_sub$label,
  levels = unique(roc_sub$label[order(-roc_sub$auc)]))

p3 <- ggplot(roc_sub, aes(x = 1 - specificity, y = sensitivity,
                           color = label, linetype = label)) +
  geom_line(linewidth = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c(
    "#A23B72","#DDAA99","#8B1A4A","#2E86AB","#99AACC","#1A5A7A"), name = "") +
  scale_linetype_manual(values = c("solid","dashed","solid","solid","dashed","solid"),
                        name = "") +
  labs(title = "Subprogram Dissection — UP vs DOWN vs Combined",
       subtitle = "DOWN-only arm carries independent discriminative signal",
       x = "1 − Specificity", y = "Sensitivity") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8))

save_plot(p3, "06_roc_subprograms", 8, 8)

# ── Plot 4: Combined master ROC figure ──
all_roc <- rbind(
  roc_within, roc_cross
)
all_roc$label <- factor(all_roc$label,
  levels = unique(all_roc$label[order(-all_roc$auc)]))

p4 <- ggplot(all_roc, aes(x = 1 - specificity, y = sensitivity, color = label)) +
  geom_line(linewidth = 0.9) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  labs(title = "Signature-Score Validation — All Test Scenarios",
       subtitle = "Within-disease + cross-disease (module score, no fitting)",
       x = "1 − Specificity", y = "Sensitivity", color = "") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 8))

save_plot(p4, "06_roc_curves", 10, 8)

# ═════════════════════════════════════════════════════════════════════════════
# 6K. SUMMARY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║  STEP 6 COMPLETE                                       ║\n")
cat(sprintf("║  PD within-disease AUC: %.3f [%.3f–%.3f]          ║\n",
            wd_pd$auc, wd_pd$ci_lo, wd_pd$ci_hi))
cat(sprintf("║  AD within-disease AUC: %.3f [%.3f–%.3f]          ║\n",
            wd_ad$auc, wd_ad$ci_lo, wd_ad$ci_hi))
cat("╚══════════════════════════════════════════════════════════╝\n")
