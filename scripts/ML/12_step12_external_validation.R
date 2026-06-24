###############################################################################
# STEP 12 — EXTERNAL VALIDATION: Locked 11-Gene Panel
# AD-PD Cross-Disease Concordance Project
#
# The hardest test: RAW data (pre-ComBat), cross-platform (GPL570↔GPL10558),
# cross-tissue (gingiva↔brain), cross-disease (PD↔AD).
#
# Fold A: Train PD discovery (GSE10334, GPL570) → Test AD validation (GSE132903, GPL10558)
# Fold B: Train AD discovery (GSE122063, GPL10558) → Test PD validation (GSE16134, GPL570)
#
# Inner: 5-fold CV on training for hyperparameter tuning.
# SHAP: arm-colored beeswarm + mean|SHAP| bar per direction.
###############################################################################

suppressMessages({
  library(pROC)
  library(glmnet)
  library(ggplot2)
  library(GEOquery)
})

set.seed(20260608)

# ── Paths ────────────────────────────────────────────────────────────────────
ROOT   <- "D:/on going/project on the GO/ad-pd"
PROC_D <- file.path(ROOT, "pd-ad 3/processed")
OUT_D  <- file.path(ROOT, "pd-ad 3/output")
PLOT_D <- file.path(ROOT, "pd-ad 3/plots")
DATA_D <- file.path(ROOT, "data")

dir.create(OUT_D,  showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_D, showWarnings = FALSE, recursive = TRUE)

# ── Constants ────────────────────────────────────────────────────────────────
B_BOOTSTRAP <- 2000
INNER_K     <- 5

# ═════════════════════════════════════════════════════════════════════════════
# 12A. LOAD RAW DATA + PHENOTYPES
# ═════════════════════════════════════════════════════════════════════════════

cat("═══ STEP 12 — External Validation (raw, cross-platform, cross-tissue) ═══\n\n")
cat("── 12A. Loading Raw Expression Data ──\n")

# ── PD discovery: GSE10334 (GPL570, gingiva) ──────────────────────────────────
pd_disc_expr <- readRDS(file.path(PROC_D, "GSE10334_expr_filtered.rds"))
cat(sprintf("  PD disc (GSE10334): %d genes × %d samples\n",
            nrow(pd_disc_expr), ncol(pd_disc_expr)))

# Phenotype from column name suffix
pd_disc_cn <- colnames(pd_disc_expr)
pd_disc_group <- ifelse(grepl("Control|^control|_con$|_Con$",
                              pd_disc_cn, perl = TRUE),
                        "control", "case")
cat(sprintf("    pheno: %s\n", paste(table(pd_disc_group), collapse = " / ")))

# ── PD validation: GSE16134 (GPL570, gingiva) ────────────────────────────────
pd_val_expr <- readRDS(file.path(PROC_D, "GSE16134_expr_filtered.rds"))
cat(sprintf("  PD val (GSE16134): %d genes × %d samples\n",
            nrow(pd_val_expr), ncol(pd_val_expr)))

pd_val_cn <- colnames(pd_val_expr)
pd_val_group <- ifelse(grepl("Control|^control|_con$|_Con$",
                             pd_val_cn, perl = TRUE),
                       "control", "case")
cat(sprintf("    pheno: %s\n", paste(table(pd_val_group), collapse = " / ")))

# ── AD discovery: GSE122063 (GPL10558, brain cortex) ──────────────────────────
ad_disc_expr <- readRDS(file.path(PROC_D, "GSE122063_expr_filtered.rds"))
cat(sprintf("  AD disc (GSE122063): %d genes × %d samples\n",
            nrow(ad_disc_expr), ncol(ad_disc_expr)))

# Use GEO series matrix for complete AD+VaD phenotype
gse122063_sm <- getGEO(
  filename = file.path(DATA_D, "GSE122063/GSE122063_series_matrix.txt.gz"),
  getGPL = FALSE)
gse122063_pd <- pData(gse122063_sm)
gse122063_diag  <- gse122063_pd[["patient diagnosis:ch1"]]
gse122063_gsm_all <- gse122063_pd[["geo_accession"]]

# Map to expression columns
extract_gsm <- function(x) {
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x))
  ifelse(lengths(m) > 0, unlist(m), x)
}
ad_disc_gsm <- extract_gsm(colnames(ad_disc_expr))
gse122063_lookup <- setNames(
  ifelse(grepl("control", gse122063_diag, ignore.case = TRUE), "control", "case"),
  gse122063_gsm_all)
ad_disc_group <- gse122063_lookup[ad_disc_gsm]
cat(sprintf("    pheno: %s, NA=%d\n",
            paste(table(ad_disc_group), collapse = " / "),
            sum(is.na(ad_disc_group))))

# ── AD validation: GSE132903 (GPL10558, brain MTG) ────────────────────────────
ad_val_expr <- readRDS(file.path(PROC_D, "GSE132903_expr_filtered.rds"))
cat(sprintf("  AD val (GSE132903): %d genes × %d samples\n",
            nrow(ad_val_expr), ncol(ad_val_expr)))

ad_val_gsm <- extract_gsm(colnames(ad_val_expr))
gse132903_ctrl <- trimws(readLines(
  file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s1.txt")))
gse132903_ctrl <- gse132903_ctrl[gse132903_ctrl != ""]
gse132903_case <- trimws(readLines(
  file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s2.txt")))
gse132903_case <- gse132903_case[gse132903_case != ""]

ad_val_group <- ifelse(ad_val_gsm %in% gse132903_ctrl, "control",
                ifelse(ad_val_gsm %in% gse132903_case, "case", NA))
cat(sprintf("    pheno: %s, NA=%d\n",
            paste(table(ad_val_group), collapse = " / "),
            sum(is.na(ad_val_group))))

# ── Build structured data holders ────────────────────────────────────────────
COHORTS <- list(
  pd_disc = list(expr = pd_disc_expr, group = pd_disc_group, name = "PD disc (GSE10334)",
                 disease = "PD", platform = "GPL570", tissue = "gingiva"),
  ad_disc = list(expr = ad_disc_expr, group = ad_disc_group, name = "AD disc (GSE122063)",
                 disease = "AD", platform = "GPL10558", tissue = "brain"),
  ad_val  = list(expr = ad_val_expr,  group = ad_val_group,  name = "AD val (GSE132903)",
                 disease = "AD", platform = "GPL10558", tissue = "brain"),
  pd_val  = list(expr = pd_val_expr,  group = pd_val_group,  name = "PD val (GSE16134)",
                 disease = "PD", platform = "GPL570", tissue = "gingiva")
)

# ── Remove NAs ───────────────────────────────────────────────────────────────
for (nm in names(COHORTS)) {
  na_idx <- is.na(COHORTS[[nm]]$group)
  if (any(na_idx)) {
    cat(sprintf("  Dropping %d NA samples from %s\n", sum(na_idx), COHORTS[[nm]]$name))
    COHORTS[[nm]]$expr  <- COHORTS[[nm]]$expr[, !na_idx, drop = FALSE]
    COHORTS[[nm]]$group <- COHORTS[[nm]]$group[!na_idx]
  }
}

# ═════════════════════════════════════════════════════════════════════════════
# 12B. LOCKED 11-GENE PANEL
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 12B. Locked 11-Gene Panel ──\n")

GENES_UP   <- c("PPBP", "CSF1R", "SOCS3", "RGS1", "TCIRG1")
GENES_DOWN <- c("ELOVL4", "ALOX12B", "PIGW", "GDA", "ANKRD29")
GENE_CTRL  <- "CD14"
GENES_ALL  <- c(GENES_UP, GENES_DOWN, GENE_CTRL)

gene_arm <- setNames(
  c(rep("immune-UP", 5), rep("metabolic-DOWN", 5), "control"),
  GENES_ALL
)

# Verify cross-platform gene availability
for (nm in names(COHORTS)) {
  missing <- GENES_ALL[!GENES_ALL %in% rownames(COHORTS[[nm]]$expr)]
  if (length(missing) > 0) {
    stop(sprintf("MISSING genes in %s: %s", COHORTS[[nm]]$name, paste(missing, collapse=", ")))
  }
  cat(sprintf("  %s: %d/%d genes present\n", COHORTS[[nm]]$name,
              sum(GENES_ALL %in% rownames(COHORTS[[nm]]$expr)), length(GENES_ALL)))
}

# ═════════════════════════════════════════════════════════════════════════════
# 12C. HELPER FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 12C. Helper Functions ──\n")

extract_X <- function(expr_mat, genes) {
  g <- genes[genes %in% rownames(expr_mat)]
  t(expr_mat[g, , drop = FALSE])
}

scale_fit_transform <- function(X_train, X_test = NULL) {
  means <- colMeans(X_train, na.rm = TRUE)
  sds   <- apply(X_train, 2, sd, na.rm = TRUE)
  sds[sds == 0] <- 1
  X_train_sc <- scale(X_train, center = means, scale = sds)
  if (is.null(X_test)) return(list(train = X_train_sc, means = means, sds = sds))
  list(train = X_train_sc, test = scale(X_test, center = means, scale = sds),
       means = means, sds = sds)
}

auroc_ci <- function(score, group, boot_n = B_BOOTSTRAP, quiet = TRUE) {
  y <- as.integer(factor(group, levels = c("control", "case"))) - 1L
  keep <- !is.na(y) & !is.na(score)
  y <- y[keep]; s <- score[keep]
  if (length(unique(y)) < 2) {
    return(list(auc = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
                wilcox_p = NA_real_, n = length(y)))
  }
  r <- roc(y, s, quiet = quiet, direction = "auto")
  ci <- tryCatch(
    ci.auc(r, method = "bootstrap", boot.n = boot_n, boot.stratified = TRUE),
    error = function(e) ci.auc(r, method = "bootstrap", boot.n = boot_n)
  )
  list(auc = as.numeric(r$auc), ci_lo = ci[1], ci_hi = ci[3],
       wilcox_p = wilcox.test(s ~ y)$p.value, n = length(y), roc_obj = r)
}

# ═════════════════════════════════════════════════════════════════════════════
# 12D. ELASTIC NET WITH INNER 5-FOLD CV + SHAP
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 12D. Nested CV Execution ──\n")

run_evaluation <- function(train_cohort, test_cohort, direction_label) {

  cat(sprintf("\n══════ %s ══════\n", direction_label))
  cat(sprintf("  Train: %s (%d samples, %s, %s)\n",
              train_cohort$name, ncol(train_cohort$expr),
              train_cohort$platform, train_cohort$tissue))
  cat(sprintf("  Test:  %s (%d samples, %s, %s)\n",
              test_cohort$name, ncol(test_cohort$expr),
              test_cohort$platform, test_cohort$tissue))

  # Extract features, scale within training, apply to test
  X_tr_raw <- extract_X(train_cohort$expr, GENES_ALL)
  X_te_raw <- extract_X(test_cohort$expr, GENES_ALL)
  y_tr <- factor(train_cohort$group, levels = c("control", "case"))
  y_te <- factor(test_cohort$group,  levels = c("control", "case"))

  sc <- scale_fit_transform(X_tr_raw, X_te_raw)
  X_tr <- sc$train; X_te <- sc$test

  y_tr_int <- as.integer(y_tr) - 1L
  y_te_int <- as.integer(y_te) - 1L

  # ── Inner 5-fold CV: tune alpha ───────────────────────────────────────────
  best_alpha <- 0.5; best_auc <- 0; best_fit <- NULL
  for (alpha in c(0, 0.25, 0.5, 0.75, 1)) {
    fit <- tryCatch(
      cv.glmnet(X_tr, y_tr_int, family = "binomial", alpha = alpha,
                nfolds = INNER_K, type.measure = "auc"),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      auc <- max(fit$cvm, na.rm = TRUE)
      if (auc > best_auc) { best_auc <- auc; best_alpha <- alpha; best_fit <- fit }
    }
  }

  cat(sprintf("  Inner CV: best alpha = %.2f, AUC = %.4f\n", best_alpha, best_auc))

  # Refit on all training
  final_fit <- glmnet(X_tr, y_tr_int, family = "binomial", alpha = best_alpha,
                      lambda = best_fit$lambda.min)

  # Predict on test
  pred_te <- as.numeric(predict(final_fit, newx = X_te, s = best_fit$lambda.min,
                                type = "response"))
  auc_res <- auroc_ci(pred_te, y_te)
  cat(sprintf("  TEST AUC = %.4f [%.4f–%.4f]  p = %.3e  n = %d\n",
              auc_res$auc, auc_res$ci_lo, auc_res$ci_hi,
              auc_res$wilcox_p, auc_res$n))

  # ── SHAP: coef × (X - μ) approximation for elastic net ────────────────────
  coefs <- as.numeric(coef(final_fit))[-1]
  bg_mean <- colMeans(X_tr)
  SHAP <- sweep(X_te, 2, bg_mean, "-") %*% diag(coefs)
  colnames(SHAP) <- colnames(X_te)

  # ── Module score comparison (no training) ─────────────────────────────────
  up_avail   <- GENES_UP[GENES_UP %in% colnames(X_te)]
  down_avail <- GENES_DOWN[GENES_DOWN %in% colnames(X_te)]
  mod_score <- rowMeans(X_te[, up_avail, drop = FALSE]) -
               rowMeans(X_te[, down_avail, drop = FALSE])
  mod_auc <- auroc_ci(mod_score, y_te)

  list(
    direction     = direction_label,
    train_cohort  = train_cohort$name,
    test_cohort   = test_cohort$name,
    train_platform = train_cohort$platform,
    test_platform  = test_cohort$platform,
    train_tissue   = train_cohort$tissue,
    test_tissue    = test_cohort$tissue,
    best_alpha    = best_alpha,
    inner_cv_auc  = best_auc,
    test_auc      = auc_res$auc,
    test_ci_lo    = auc_res$ci_lo,
    test_ci_hi    = auc_res$ci_hi,
    test_wilcox_p = auc_res$wilcox_p,
    test_n        = auc_res$n,
    mod_score_auc = mod_auc$auc,
    mod_score_ci_lo = mod_auc$ci_lo,
    mod_score_ci_hi = mod_auc$ci_hi,
    mod_score_p   = mod_auc$wilcox_p,
    SHAP          = SHAP,
    X_te          = X_te,
    y_te          = y_te_int,
    y_te_factor   = y_te,
    pred_te       = pred_te,
    coefs         = coefs,
    final_fit     = final_fit
  )
}

# ── Execute both folds ───────────────────────────────────────────────────────
res_A <- run_evaluation(COHORTS$pd_disc, COHORTS$ad_val,
                        "Fold A: PD disc → AD val")
res_B <- run_evaluation(COHORTS$ad_disc, COHORTS$pd_val,
                        "Fold B: AD disc → PD val")

# ═════════════════════════════════════════════════════════════════════════════
# 12E. SHAP VISUALIZATION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 12E. SHAP Visualization ──\n")

save_plot <- function(p, name, w = 9, h = 7) {
  ggsave(file.path(PLOT_D, paste0(name, ".pdf")),  p, width = w, height = h)
  ggsave(file.path(PLOT_D, paste0(name, ".png")),  p, width = w, height = h, dpi = 300)
  ggsave(file.path(PLOT_D, paste0(name, ".tiff")), p, width = w, height = h, dpi = 300, device = "tiff")
  cat(sprintf("  ✓ %s\n", name))
}

plot_shap_beeswarm <- function(shap_mat, X_eval, direction_label, plot_name) {
  genes <- colnames(shap_mat)
  mean_abs <- colMeans(abs(shap_mat))
  gene_order <- genes[order(mean_abs, decreasing = TRUE)]
  arm_colors <- c("immune-UP" = "#E74C3C", "metabolic-DOWN" = "#2980B9", "control" = "#95A5A6")

  df_list <- lapply(seq_along(gene_order), function(i) {
    g <- gene_order[i]
    data.frame(gene = factor(g, levels = gene_order), shap = shap_mat[, g],
               feature = X_eval[, g],
               arm = gene_arm[match(g, names(gene_arm))],
               stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, df_list)
  df$arm <- factor(df$arm, levels = c("immune-UP", "metabolic-DOWN", "control"))

  set.seed(42)
  p <- ggplot(df, aes(x = gene, y = shap, color = feature)) +
    geom_jitter(width = 0.25, size = 1.5, alpha = 0.7) +
    scale_color_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                          name = "Expression\n(scaled)") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
    labs(title = sprintf("External Validation SHAP — %s", direction_label),
         subtitle = "Elastic Net, locked 11 genes, cross-platform + cross-tissue",
         x = "", y = "SHAP value") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          panel.grid.major.x = element_blank())
  save_plot(p, plot_name, 10, 7)
  p
}

plot_shap_mean_bar <- function(shap_mat, direction_label, plot_name) {
  mean_abs <- colMeans(abs(shap_mat))
  gene_order <- names(sort(mean_abs, decreasing = TRUE))
  arm_colors <- c("immune-UP" = "#E74C3C", "metabolic-DOWN" = "#2980B9", "control" = "#95A5A6")

  df <- data.frame(
    gene = factor(gene_order, levels = rev(gene_order)),
    mean_abs_shap = mean_abs[gene_order],
    arm = gene_arm[match(gene_order, names(gene_arm))],
    stringsAsFactors = FALSE
  )
  df$arm <- factor(df$arm, levels = c("immune-UP", "metabolic-DOWN", "control"))

  p <- ggplot(df, aes(x = gene, y = mean_abs_shap, fill = arm)) +
    geom_col(width = 0.7, alpha = 0.85) +
    scale_fill_manual(values = arm_colors, name = "Arm") +
    coord_flip() +
    labs(title = sprintf("External Validation Mean |SHAP| — %s", direction_label),
         subtitle = "Feature importance across platform/tissue boundaries",
         x = "", y = "Mean |SHAP|") +
    theme_minimal(base_size = 11) +
    theme(legend.position = c(0.8, 0.2))
  save_plot(p, plot_name, 8, 6)
  p
}

plot_shap_arm_pie <- function(shap_mat, direction_label, plot_name) {
  mean_abs <- colMeans(abs(shap_mat))
  up_contrib   <- sum(mean_abs[intersect(names(mean_abs), GENES_UP)])
  down_contrib <- sum(mean_abs[intersect(names(mean_abs), GENES_DOWN)])
  total <- up_contrib + down_contrib

  df <- data.frame(
    arm = c("Immune UP", "Metabolic DOWN"),
    contribution = c(up_contrib, down_contrib),
    pct = c(up_contrib/total*100, down_contrib/total*100),
    stringsAsFactors = FALSE
  )

  p <- ggplot(df, aes(x = "", y = contribution, fill = arm)) +
    geom_col(width = 1, alpha = 0.85) +
    coord_polar(theta = "y") +
    scale_fill_manual(values = c("Immune UP" = "#E74C3C", "Metabolic DOWN" = "#2980B9")) +
    labs(title = sprintf("SHAP Arm Contribution — %s", direction_label),
         subtitle = sprintf("UP arm: %.1f%%  |  DOWN arm: %.1f%%", df$pct[1], df$pct[2]),
         fill = "Arm") +
    theme_void(base_size = 12) +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 10))
  save_plot(p, plot_name, 7, 6)
  p
}

# ── Generate all plots ───────────────────────────────────────────────────────
p1a <- plot_shap_beeswarm(res_A$SHAP, res_A$X_te,
                          "PD disc → AD val", "12_shap_beeswarm_PDdisc_to_ADval")
p2a <- plot_shap_mean_bar(res_A$SHAP,
                          "PD disc → AD val", "12_shap_mean_bar_PDdisc_to_ADval")
p3a <- plot_shap_arm_pie(res_A$SHAP,
                         "PD disc → AD val", "12_shap_arm_pie_PDdisc_to_ADval")

p1b <- plot_shap_beeswarm(res_B$SHAP, res_B$X_te,
                          "AD disc → PD val", "12_shap_beeswarm_ADdisc_to_PDval")
p2b <- plot_shap_mean_bar(res_B$SHAP,
                          "AD disc → PD val", "12_shap_mean_bar_ADdisc_to_PDval")
p3b <- plot_shap_arm_pie(res_B$SHAP,
                         "AD disc → PD val", "12_shap_arm_pie_ADdisc_to_PDval")

# ═════════════════════════════════════════════════════════════════════════════
# 12F. ROC CURVES
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 12F. ROC Curves ──\n")

make_roc_df <- function(pred, y_true, label_prefix) {
  y <- as.integer(factor(y_true, levels = c("control", "case"))) - 1L
  keep <- !is.na(y) & !is.na(pred)
  r <- roc(y[keep], pred[keep], quiet = TRUE, direction = "auto")
  data.frame(specificity = r$specificities, sensitivity = r$sensitivities,
             label = sprintf("%s (AUC=%.3f)", label_prefix, as.numeric(r$auc)),
             auc = as.numeric(r$auc), stringsAsFactors = FALSE)
}

# Combined ROC
roc_df <- rbind(
  make_roc_df(res_A$pred_te, res_A$y_te_factor,
              "PD disc → AD val [Elastic Net]"),
  make_roc_df(res_B$pred_te, res_B$y_te_factor,
              "AD disc → PD val [Elastic Net]"),
  make_roc_df(rowMeans(res_A$X_te[, GENES_UP, drop = FALSE]) -
              rowMeans(res_A$X_te[, GENES_DOWN, drop = FALSE]), res_A$y_te_factor,
              "PD disc → AD val [Module Score]"),
  make_roc_df(rowMeans(res_B$X_te[, GENES_UP, drop = FALSE]) -
              rowMeans(res_B$X_te[, GENES_DOWN, drop = FALSE]), res_B$y_te_factor,
              "AD disc → PD val [Module Score]")
)
roc_df$label <- factor(roc_df$label, levels = unique(roc_df$label[order(-roc_df$auc)]))

p_roc <- ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity, color = label)) +
  geom_line(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  labs(title = "External Validation — Raw Data, Cross-Platform, Cross-Tissue",
       subtitle = "Locked 11 genes. Elastic Net (inner 5-fold CV) vs Module Score.",
       x = "1 - Specificity", y = "Sensitivity", color = "") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
save_plot(p_roc, "12_roc_external_validation", 8.5, 7.5)

# ═════════════════════════════════════════════════════════════════════════════
# 12G. WRITE OUTPUT TABLES
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 12G. Writing Output Tables ──\n")

# ── AUC summary ─────────────────────────────────────────────────────────────
auc_df <- data.frame(
  direction = c("PD disc → AD val", "PD disc → AD val",
                "AD disc → PD val", "AD disc → PD val"),
  method    = c("Elastic Net", "Module Score",
                "Elastic Net", "Module Score"),
  auc       = c(res_A$test_auc, res_A$mod_score_auc,
                res_B$test_auc, res_B$mod_score_auc),
  ci_lo     = c(res_A$test_ci_lo, res_A$mod_score_ci_lo,
                res_B$test_ci_lo, res_B$mod_score_ci_lo),
  ci_hi     = c(res_A$test_ci_hi, res_A$mod_score_ci_hi,
                res_B$test_ci_hi, res_B$mod_score_ci_hi),
  wilcox_p  = c(res_A$test_wilcox_p, res_A$mod_score_p,
                res_B$test_wilcox_p, res_B$mod_score_p),
  n_test    = c(res_A$test_n, res_A$test_n, res_B$test_n, res_B$test_n),
  train_platform = c("GPL570", "GPL570", "GPL10558", "GPL10558"),
  test_platform  = c("GPL10558", "GPL10558", "GPL570", "GPL570"),
  train_tissue   = c("gingiva", "gingiva", "brain", "brain"),
  test_tissue    = c("brain", "brain", "gingiva", "gingiva"),
  stringsAsFactors = FALSE
)
write.csv(auc_df, file.path(OUT_D, "12_external_validation_auc.csv"),
          row.names = FALSE)
cat("  ✓ 12_external_validation_auc.csv\n")

# ── SHAP summary ─────────────────────────────────────────────────────────────
write_shap <- function(shap_mat, direction_label, filename) {
  mean_abs <- colMeans(abs(shap_mat))
  df <- data.frame(
    direction = direction_label,
    gene = names(mean_abs),
    arm  = gene_arm[match(names(mean_abs), names(gene_arm))],
    mean_abs_shap = round(mean_abs, 6),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$mean_abs_shap, decreasing = TRUE), ]
  write.csv(df, file.path(OUT_D, filename), row.names = FALSE)
  cat(sprintf("  ✓ %s\n", filename))
}
write_shap(res_A$SHAP, "PD disc → AD val", "12_shap_PDdisc_to_ADval.csv")
write_shap(res_B$SHAP, "AD disc → PD val", "12_shap_ADdisc_to_PDval.csv")

# ── Per-sample predictions ───────────────────────────────────────────────────
write_pred <- function(pred, y_true, direction_label, filename) {
  df <- data.frame(
    direction = direction_label,
    true_label = y_true,
    pred_score = pred,
    pred_class = ifelse(pred >= 0.5, "case", "control"),
    stringsAsFactors = FALSE
  )
  write.csv(df, file.path(OUT_D, filename), row.names = TRUE)
  cat(sprintf("  ✓ %s\n", filename))
}
write_pred(res_A$pred_te, as.character(res_A$y_te_factor),
           "PD disc → AD val", "12_predictions_PDdisc_to_ADval.csv")
write_pred(res_B$pred_te, as.character(res_B$y_te_factor),
           "AD disc → PD val", "12_predictions_ADdisc_to_PDval.csv")

# ═════════════════════════════════════════════════════════════════════════════
# 12H. REPORT
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 12H. Verbatim Report ──\n")

report <- c(
  "===========================================================================",
  "STEP 12 — EXTERNAL VALIDATION (raw data, cross-platform, cross-tissue)",
  "===========================================================================",
  "",
  sprintf("Fold A: PD disc (GPL570 gingiva) → AD val (GPL10558 brain)"),
  sprintf("  Elastic Net:  AUC = %.4f [%.4f–%.4f]  p = %.3e  n = %d",
          res_A$test_auc, res_A$test_ci_lo, res_A$test_ci_hi,
          res_A$test_wilcox_p, res_A$test_n),
  sprintf("  Module Score: AUC = %.4f [%.4f–%.4f]  p = %.3e",
          res_A$mod_score_auc, res_A$mod_score_ci_lo, res_A$mod_score_ci_hi,
          res_A$mod_score_p),
  sprintf("  Inner CV AUC: %.4f (alpha = %.2f)", res_A$inner_cv_auc, res_A$best_alpha),
  "",
  sprintf("Fold B: AD disc (GPL10558 brain) → PD val (GPL570 gingiva)"),
  sprintf("  Elastic Net:  AUC = %.4f [%.4f–%.4f]  p = %.3e  n = %d",
          res_B$test_auc, res_B$test_ci_lo, res_B$test_ci_hi,
          res_B$test_wilcox_p, res_B$test_n),
  sprintf("  Module Score: AUC = %.4f [%.4f–%.4f]  p = %.3e",
          res_B$mod_score_auc, res_B$mod_score_ci_lo, res_B$mod_score_ci_hi,
          res_B$mod_score_p),
  sprintf("  Inner CV AUC: %.4f (alpha = %.2f)", res_B$inner_cv_auc, res_B$best_alpha),
  "",
  "SHAP arm corroboration:",
  {
    ma_A <- colMeans(abs(res_A$SHAP))
    up_A  <- sum(ma_A[intersect(names(ma_A), GENES_UP)])
    dn_A  <- sum(ma_A[intersect(names(ma_A), GENES_DOWN)])
    sprintf("  Fold A: Immune-UP = %.1f%%  |  Metabolic-DOWN = %.1f%%",
            100*up_A/(up_A+dn_A), 100*dn_A/(up_A+dn_A))
  },
  {
    ma_B <- colMeans(abs(res_B$SHAP))
    up_B  <- sum(ma_B[intersect(names(ma_B), GENES_UP)])
    dn_B  <- sum(ma_B[intersect(names(ma_B), GENES_DOWN)])
    sprintf("  Fold B: Immune-UP = %.1f%%  |  Metabolic-DOWN = %.1f%%",
            100*up_B/(up_B+dn_B), 100*dn_B/(dn_B+up_B))
  },
  "",
  "==========================================================================="
)

report_path <- file.path(OUT_D, "12_external_validation_report.txt")
writeLines(report, report_path)
cat(paste(report, collapse = "\n"))

cat("\n╔═══════════════════════════════════════════════════════╗\n")
cat("║  STEP 12 COMPLETE                                   ║\n")
cat(sprintf("║  PD disc → AD val:  AUC = %.3f [%.3f–%.3f]          ║\n",
            res_A$test_auc, res_A$test_ci_lo, res_A$test_ci_hi))
cat(sprintf("║  AD disc → PD val:  AUC = %.3f [%.3f–%.3f]          ║\n",
            res_B$test_auc, res_B$test_ci_lo, res_B$test_ci_hi))
cat("╚═══════════════════════════════════════════════════════╝\n")
