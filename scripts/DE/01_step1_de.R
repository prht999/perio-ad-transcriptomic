###############################################################################
# STEP 1 — Independent Per-Disease Differential Expression
#         & Within-Disease Validation
# AD-PD Cross-Disease Concordance Project
#
# DEGs are DEFINED in the DISCOVERY cohort only.
# The VALIDATION cohort CONFIRMS (direction + significance), never defines.
# No statistic is ever pooled across diseases.
###############################################################################

suppressPackageStartupMessages({
  library(limma)
  library(readxl)
})

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT_ROOT <- "D:/on going/project on the GO/ad-pd"
DATA_DIR     <- file.path(PROJECT_ROOT, "data")
STEP0_PROC   <- file.path(PROJECT_ROOT, "pd-ad 3/processed")
STEP1_OUT    <- file.path(PROJECT_ROOT, "pd-ad 3/output")
STEP1_PLOTS  <- file.path(PROJECT_ROOT, "pd-ad 3/plots")

dir.create(STEP1_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(STEP1_PLOTS, showWarnings = FALSE, recursive = TRUE)

# ── Fixed thresholds ─────────────────────────────────────────────────────────
FDR_THRESHOLD  <- 0.05
LOGFC_THRESHOLD <- 0.585  # 1.5-fold

# ═════════════════════════════════════════════════════════════════════════════
# 1. LOAD FILTERED DATA & REBUILD PHENOTYPES
# ═════════════════════════════════════════════════════════════════════════════

cat("── Loading STEP 0 output ──\n")

# Load filtered expression matrices
expr <- list(
  GSE10334  = readRDS(file.path(STEP0_PROC, "GSE10334_expr_filtered.rds")),
  GSE16134  = readRDS(file.path(STEP0_PROC, "GSE16134_expr_filtered.rds")),
  GSE122063 = readRDS(file.path(STEP0_PROC, "GSE122063_expr_filtered.rds")),
  GSE132903 = readRDS(file.path(STEP0_PROC, "GSE132903_expr_filtered.rds"))
)

cat(sprintf("  Loaded: %s\n", paste(names(expr), collapse=", ")))

# ── Rebuild phenotypes (self-contained) ──────────────────────────────────────
# Uses the same GSM-matching logic as STEP 0.
extract_gsm <- function(x) {
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x))
  ifelse(lengths(m) > 0, unlist(m), x)
}

build_phenotype <- function(mat, s1_file, s2_file, clinical_file = NULL) {
  ctrl_ids <- trimws(readLines(s1_file)); ctrl_ids <- ctrl_ids[ctrl_ids != ""]
  case_ids <- trimws(readLines(s2_file)); case_ids <- case_ids[case_ids != ""]
  col_gsm  <- extract_gsm(colnames(mat))

  pheno <- data.frame(
    sample_id = colnames(mat),
    gsm_id    = col_gsm,
    condition = ifelse(col_gsm %in% ctrl_ids, "Control",
                ifelse(col_gsm %in% case_ids, "Disease", NA)),
    stringsAsFactors = FALSE
  )

  # Fallback: suffix detection
  unmatched <- is.na(pheno$condition)
  if (any(unmatched)) {
    cn <- colnames(mat)[unmatched]
    pheno$condition[unmatched] <- ifelse(
      grepl("_con|_Con|_control|_Control|_healthy|_Healthy|^control", cn, perl=TRUE),
      "Control", "Disease")
  }
  pheno$condition <- factor(pheno$condition, levels = c("Control", "Disease"))

  # Covariates: age, sex
  pheno$age <- NA_real_
  pheno$sex <- NA_character_

  if (!is.null(clinical_file) && file.exists(clinical_file)) {
    clin <- read_excel(clinical_file)
    clin_gsm_col <- NULL
    for (cn in colnames(clin)) {
      if (any(grepl("^GSM\\d{6,10}$", as.character(clin[[cn]])))) {
        clin_gsm_col <- cn; break
      }
    }
    if (is.null(clin_gsm_col)) clin_gsm_col <- colnames(clin)[1]
    clin_gsm_ids <- as.character(clin[[clin_gsm_col]])

    for (i in seq_len(nrow(pheno))) {
      gsm <- pheno$gsm_id[i]
      if (is.na(gsm)) next
      m_idx <- which(clin_gsm_ids == gsm)
      if (length(m_idx) == 0) m_idx <- which(grepl(gsm, clin_gsm_ids, fixed=TRUE))
      if (length(m_idx) == 0) next
      cr <- clin[m_idx[1], ]
      for (cn in colnames(clin)) {
        val <- as.character(cr[[cn]])
        if (grepl("^age:", val, ignore.case=TRUE)) {
          pheno$age[i] <- as.numeric(trimws(sub("^age:\\s*", "", val, ignore.case=TRUE)))
        } else if (grepl("^\\d{1,3}$", val) && grepl("age", cn, ignore.case=TRUE)) {
          pheno$age[i] <- as.numeric(val)
        }
        if (grepl("^Sex:", val, ignore.case=TRUE)) {
          pheno$sex[i] <- trimws(sub("^Sex:\\s*", "", val, ignore.case=TRUE))
        } else if (grepl("sex|gender", cn, ignore.case=TRUE) && !grepl(":", val)) {
          pheno$sex[i] <- val
        }
      }
    }
  }

  return(pheno)
}

pheno <- list(
  GSE10334  = build_phenotype(expr$GSE10334,
    file.path(DATA_DIR, "GSE10334/GSE10334_s1.txt"),
    file.path(DATA_DIR, "GSE10334/GSE10334_s2.txt"),
    file.path(DATA_DIR, "GSE10334/clinical.xlsx")),
  GSE16134  = build_phenotype(expr$GSE16134,
    file.path(DATA_DIR, "GSE16134/GSE16134_s1.txt"),
    file.path(DATA_DIR, "GSE16134/GSE16134_s2.txt")),
  GSE122063 = build_phenotype(expr$GSE122063,
    file.path(DATA_DIR, "GSE122063/GSE122063_s1.txt"),
    file.path(DATA_DIR, "GSE122063/GSE122063_s2.txt"),
    file.path(DATA_DIR, "GSE122063/clinical 063.xlsx")),
  GSE132903 = build_phenotype(expr$GSE132903,
    file.path(DATA_DIR, "alzheimer_GSE132903/GSE132903_s1.txt"),
    file.path(DATA_DIR, "alzheimer_GSE132903/GSE132903_s2.txt"))
)

# Verify
for (nm in names(pheno)) {
  cat(sprintf("  %s: %d Control, %d Disease, age=%d/%d, sex=%d/%d\n",
    nm, sum(pheno[[nm]]$condition == "Control"),
    sum(pheno[[nm]]$condition == "Disease"),
    sum(!is.na(pheno[[nm]]$age)), nrow(pheno[[nm]]),
    sum(!is.na(pheno[[nm]]$sex)), nrow(pheno[[nm]])))
}

# ═════════════════════════════════════════════════════════════════════════════
# 2. PER-DISEASE DIFFERENTIAL EXPRESSION (LIMMA)
# ═════════════════════════════════════════════════════════════════════════════

run_limma_de <- function(mat, pheno, covariates = NULL, label = "") {
  # mat: genes × samples (log2)
  # pheno: sample_id, condition, age, sex
  # Returns: topTable with all genes

  # Align phenotype to expression columns
  idx <- match(colnames(mat), pheno$sample_id)
  if (any(is.na(idx))) {
    cat(sprintf("  [%s] WARNING: %d expression columns not found in phenotype\n",
                label, sum(is.na(idx))))
  }
  ph <- pheno[idx, ]

  # Build design matrix
  if (!is.null(covariates) && length(covariates) > 0) {
    # Check availability
    covars_ok <- TRUE
    for (cv in covariates) {
      if (all(is.na(ph[[cv]]))) {
        cat(sprintf("  [%s] WARNING: covariate '%s' has no data; dropped from model\n", label, cv))
        covars_ok <- FALSE
      }
    }
    if (!covars_ok) {
      covariates <- covariates[sapply(covariates, function(cv) !all(is.na(ph[[cv]])))]
    }
  }

  if (!is.null(covariates) && length(covariates) > 0) {
    # Clean: remove NA rows for covariate columns
    cov_cols <- ph[, covariates, drop = FALSE]
    keep_rows <- complete.cases(cov_cols)
    if (!all(keep_rows)) {
      cat(sprintf("  [%s] Removing %d samples with missing covariates\n",
                  label, sum(!keep_rows)))
      ph <- ph[keep_rows, ]
      mat <- mat[, keep_rows, drop = FALSE]
    }

    # Build formula
    formula_str <- paste("~ 0 + condition +", paste(covariates, collapse = " + "))
    design <- model.matrix(as.formula(formula_str), data = ph)
    colnames(design) <- make.names(colnames(design))
  } else {
    design <- model.matrix(~ 0 + condition, data = ph)
    colnames(design) <- make.names(colnames(design))
  }

  cat(sprintf("  [%s] Design: %s\n", label, paste(colnames(design), collapse=" + ")))
  cat(sprintf("  [%s] Samples: %d, Genes: %d\n", label, nrow(ph), nrow(mat)))

  # Fit
  fit <- lmFit(mat, design)
  contrasts <- makeContrasts(
    Disease_vs_Control = paste0("conditionDisease - conditionControl"),
    levels = design
  )
  fit2 <- contrasts.fit(fit, contrasts)
  fit2 <- eBayes(fit2, trend = TRUE, robust = TRUE)

  # Extract all results
  tt <- topTable(fit2, coef = 1, number = Inf, adjust.method = "BH", sort.by = "none")

  # Add mean expression per group
  ctrl_cols <- which(ph$condition == "Control")
  case_cols <- which(ph$condition == "Disease")
  if (length(ctrl_cols) > 0) tt$mean_expr_control <- rowMeans(mat[, ctrl_cols, drop = FALSE])
  if (length(case_cols) > 0) tt$mean_expr_disease <- rowMeans(mat[, case_cols, drop = FALSE])

  return(list(
    table    = tt,
    fit      = fit2,
    design   = design,
    pheno    = ph,
    covariates_used = covariates
  ))
}

# ── 2A. PD Discovery (GSE10334) ──────────────────────────────────────────────
cat("\n═══ PD Differential Expression ═══\n")
cat("\n─ PD Discovery (GSE10334) ─\n")

# No age/sex available → intercept-only + condition
de_pd_disc <- run_limma_de(expr$GSE10334, pheno$GSE10334, covariates = NULL,
                            label = "PD-disc")

# ── 2A. AD Discovery (GSE122063) ─────────────────────────────────────────────
cat("\n─ AD Discovery (GSE122063) ─\n")

# age + sex available; PMI/RIN not available (documented)
ad_covars <- c("age", "sex")
de_ad_disc <- run_limma_de(expr$GSE122063, pheno$GSE122063, covariates = ad_covars,
                           label = "AD-disc")

# ═════════════════════════════════════════════════════════════════════════════
# 3. DEG CALLING
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── DEG Calling ──\n")

call_degs <- function(tt, fdr_thresh, logfc_thresh, label) {
  tt$is_deg <- with(tt, adj.P.Val < fdr_thresh & abs(logFC) >= logfc_thresh)
  n_up   <- sum(tt$is_deg & tt$logFC > 0, na.rm = TRUE)
  n_down <- sum(tt$is_deg & tt$logFC < 0, na.rm = TRUE)
  n_total <- sum(tt$is_deg, na.rm = TRUE)

  cat(sprintf("  [%s] DEGs: %d total (%d up, %d down) | FDR<%.2f & |log2FC|>=%.3f\n",
              label, n_total, n_up, n_down, fdr_thresh, logfc_thresh))
  return(tt)
}

de_pd_disc$table  <- call_degs(de_pd_disc$table, FDR_THRESHOLD, LOGFC_THRESHOLD, "PD-disc")
de_ad_disc$table  <- call_degs(de_ad_disc$table, FDR_THRESHOLD, LOGFC_THRESHOLD, "AD-disc")

# ═════════════════════════════════════════════════════════════════════════════
# 4. WITHIN-DISEASE VALIDATION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Within-Disease Validation ──\n")

validate_degs <- function(mat_val, pheno_val, degs, covariates = NULL, label = "") {
  # mat_val: validation expression matrix
  # degs: discovery DEG table (all genes, with is_deg column)
  # Returns: validation results for discovery DEGs

  # Run limma on validation cohort (same covariates where available)
  de_val <- run_limma_de(mat_val, pheno_val, covariates = covariates,
                         label = paste0(label, "-val"))
  tt_val <- de_val$table

  # Merge discovery and validation by gene symbol
  common_genes <- intersect(rownames(degs), rownames(tt_val))
  cat(sprintf("  [%s] Common genes for validation: %d\n", label, length(common_genes)))

  disc <- degs[common_genes, ]
  val  <- tt_val[common_genes, ]

  # Only evaluate discovery DEGs
  disc_degs <- disc[disc$is_deg, ]
  n_disc_deg <- nrow(disc_degs)

  if (n_disc_deg == 0) {
    cat(sprintf("  [%s] No discovery DEGs to validate\n", label))
    return(NULL)
  }

  val_degs <- val[rownames(disc_degs), ]

  # Validation criteria: (i) sign concordant, (ii) FDR < 0.05
  sign_concordant <- sign(disc_degs$logFC) == sign(val_degs$logFC)
  val_significant <- val_degs$adj.P.Val < FDR_THRESHOLD
  validated       <- sign_concordant & val_significant

  n_validated <- sum(validated, na.rm = TRUE)
  validation_rate <- n_validated / n_disc_deg * 100

  # Spearman correlation of log2FC
  spearman_rho <- cor(disc_degs$logFC, val_degs$logFC,
                      method = "spearman", use = "complete.obs")

  # Binomial sign-concordance test (H0: p = 0.5)
  n_sign_concordant <- sum(sign_concordant, na.rm = TRUE)
  binom_p <- binom.test(n_sign_concordant, n_disc_deg, p = 0.5,
                        alternative = "greater")$p.value

  cat(sprintf("  [%s] Discovery DEGs: %d\n", label, n_disc_deg))
  cat(sprintf("  [%s] Validated (sign-concordant + FDR<0.05): %d (%.1f%%)\n",
              label, n_validated, validation_rate))
  cat(sprintf("  [%s] Sign-concordant: %d/%d (%.1f%%), binomial p=%.2e\n",
              label, n_sign_concordant, n_disc_deg,
              n_sign_concordant/n_disc_deg*100, binom_p))
  cat(sprintf("  [%s] Spearman rho (log2FC): %.4f\n", label, spearman_rho))

  # Build validation result table
  result <- data.frame(
    gene          = rownames(disc_degs),
    disc_logFC    = disc_degs$logFC,
    disc_fdr      = disc_degs$adj.P.Val,
    val_logFC     = val_degs$logFC,
    val_fdr       = val_degs$adj.P.Val,
    sign_concordant = sign_concordant,
    val_significant = val_significant,
    validated     = validated,
    stringsAsFactors = FALSE
  )
  rownames(result) <- NULL

  return(list(
    result          = result,
    n_disc_deg      = n_disc_deg,
    n_validated     = n_validated,
    validation_rate = validation_rate,
    spearman_rho    = spearman_rho,
    binom_p         = binom_p,
    n_sign_concordant = n_sign_concordant
  ))
}

# ── 4A. PD Validation ────────────────────────────────────────────────────────
cat("\n─ PD Within-Disease Validation ─\n")
val_pd <- validate_degs(expr$GSE16134, pheno$GSE16134,
                        de_pd_disc$table, covariates = NULL, label = "PD")

# ── 4B. AD Validation ────────────────────────────────────────────────────────
cat("\n─ AD Within-Disease Validation ─\n")
# AD validation cohort (GSE132903) has no clinical file → no covariates
val_ad <- validate_degs(expr$GSE132903, pheno$GSE132903,
                        de_ad_disc$table, covariates = NULL, label = "AD")

# ═════════════════════════════════════════════════════════════════════════════
# 5. VOLCANO PLOTS
# ═════════════════════════════════════════════════════════════════════════════

library(ggplot2)

plot_volcano <- function(tt, title_str, fdr_thresh, logfc_thresh) {
  df <- data.frame(
    logFC    = tt$logFC,
    fdr      = tt$adj.P.Val,
    is_deg   = tt$is_deg,
    stringsAsFactors = FALSE
  )
  df$neg_log10_fdr <- -log10(df$fdr)
  df$neg_log10_fdr[is.infinite(df$neg_log10_fdr)] <- max(
    df$neg_log10_fdr[is.finite(df$neg_log10_fdr)], na.rm = TRUE) * 1.05

  df$category <- "NS"
  df$category[df$is_deg & df$logFC > 0] <- "Up"
  df$category[df$is_deg & df$logFC < 0] <- "Down"

  ymax <- max(df$neg_log10_fdr, na.rm = TRUE) * 1.05

  ggplot(df, aes(x = logFC, y = neg_log10_fdr, color = category)) +
    geom_point(size = 0.6, alpha = 0.6) +
    scale_color_manual(values = c("Up" = "#A23B72", "Down" = "#2E86AB", "NS" = "grey70")) +
    geom_vline(xintercept = c(-logfc_thresh, logfc_thresh), linetype = "dashed", color = "grey40", linewidth = 0.3) +
    geom_hline(yintercept = -log10(fdr_thresh), linetype = "dashed", color = "grey40", linewidth = 0.3) +
    labs(title = title_str,
         subtitle = sprintf("%d up, %d down (FDR<%.2f, |log2FC|≥%.3f)",
                            sum(df$category == "Up"), sum(df$category == "Down"),
                            fdr_thresh, logfc_thresh),
         x = "log2 Fold Change", y = "-log10(FDR)") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none")
}

p_pd_volcano <- plot_volcano(de_pd_disc$table, "PD Discovery — GSE10334",
                             FDR_THRESHOLD, LOGFC_THRESHOLD)
p_ad_volcano <- plot_volcano(de_ad_disc$table, "AD Discovery — GSE122063",
                             FDR_THRESHOLD, LOGFC_THRESHOLD)

ggsave(file.path(STEP1_PLOTS, "01_PD_volcano.pdf"), p_pd_volcano, width=7, height=7)
ggsave(file.path(STEP1_PLOTS, "01_AD_volcano.pdf"), p_ad_volcano, width=7, height=7)

# ═════════════════════════════════════════════════════════════════════════════
# 6. VALIDATION SCATTER PLOTS
# ═════════════════════════════════════════════════════════════════════════════

plot_validation <- function(val_res, disease_label) {
  df <- val_res$result
  rho <- val_res$spearman_rho

  ggplot(df, aes(x = disc_logFC, y = val_logFC, color = validated)) +
    geom_point(size = 1.2, alpha = 0.6) +
    scale_color_manual(values = c("TRUE" = "#A23B72", "FALSE" = "grey60")) +
    geom_hline(yintercept = 0, linewidth = 0.3, color = "grey40") +
    geom_vline(xintercept = 0, linewidth = 0.3, color = "grey40") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    labs(title = paste0(disease_label, " — Discovery vs Validation"),
         subtitle = sprintf("%d/%d validated (%.1f%%), Spearman rho = %.3f",
                            val_res$n_validated, val_res$n_disc_deg,
                            val_res$validation_rate, rho),
         x = "Discovery log2FC", y = "Validation log2FC") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none") +
    coord_fixed()
}

if (!is.null(val_pd)) {
  p_pd_val <- plot_validation(val_pd, "PD")
  ggsave(file.path(STEP1_PLOTS, "01_PD_validation_scatter.pdf"), p_pd_val, width=7, height=7)
}
if (!is.null(val_ad)) {
  p_ad_val <- plot_validation(val_ad, "AD")
  ggsave(file.path(STEP1_PLOTS, "01_AD_validation_scatter.pdf"), p_ad_val, width=7, height=7)
}

# ═════════════════════════════════════════════════════════════════════════════
# 7. OUTPUT
# ═════════════════════════════════════════════════════════════════════════════

cat("\n\n── Writing STEP 1 Outputs ──\n")

# 01_discovery_degs.csv — full DE table for discovery cohorts
write.csv(de_pd_disc$table, file.path(STEP1_OUT, "01_PD_discovery_full.csv"),
          row.names = TRUE)
write.csv(de_ad_disc$table, file.path(STEP1_OUT, "01_AD_discovery_full.csv"),
          row.names = TRUE)
cat("  ✓ Full discovery DE tables\n")

# 01_validated_degs.csv — validation results for discovery DEGs
if (!is.null(val_pd)) {
  write.csv(val_pd$result,
            file.path(STEP1_OUT, "01_PD_validated_degs.csv"), row.names = FALSE)
}
if (!is.null(val_ad)) {
  write.csv(val_ad$result,
            file.path(STEP1_OUT, "01_AD_validated_degs.csv"), row.names = FALSE)
}
cat("  ✓ Validated DEG tables\n")

# 01_validation_summary.csv — per-disease validation statistics
val_summary <- rbind(
  if (!is.null(val_pd)) data.frame(
    disease          = "PD",
    discovery_cohort = "GSE10334",
    validation_cohort = "GSE16134",
    n_discovery_degs  = val_pd$n_disc_deg,
    n_validated       = val_pd$n_validated,
    validation_rate   = round(val_pd$validation_rate, 2),
    n_sign_concordant = val_pd$n_sign_concordant,
    spearman_rho      = round(val_pd$spearman_rho, 4),
    binomial_p        = val_pd$binom_p,
    stringsAsFactors  = FALSE
  ),
  if (!is.null(val_ad)) data.frame(
    disease          = "AD",
    discovery_cohort = "GSE122063",
    validation_cohort = "GSE132903",
    n_discovery_degs  = val_ad$n_disc_deg,
    n_validated       = val_ad$n_validated,
    validation_rate   = round(val_ad$validation_rate, 2),
    n_sign_concordant = val_ad$n_sign_concordant,
    spearman_rho      = round(val_ad$spearman_rho, 4),
    binomial_p        = val_ad$binom_p,
    stringsAsFactors  = FALSE
  )
)
write.csv(val_summary, file.path(STEP1_OUT, "01_validation_summary.csv"), row.names = FALSE)
cat("  ✓ Validation summary\n")

# Write validated DEG gene lists (symbol + signed log2FC) for Step 2
for (disease_name in c("PD", "AD")) {
  val_obj <- if (disease_name == "PD") val_pd else val_ad
  if (is.null(val_obj)) next

  validated <- val_obj$result[val_obj$result$validated, ]
  deg_list <- data.frame(
    gene          = validated$gene,
    disc_logFC    = validated$disc_logFC,
    val_logFC     = validated$val_logFC,
    stringsAsFactors = FALSE
  )
  deg_list <- deg_list[order(-abs(deg_list$disc_logFC)), ]

  write.csv(deg_list,
            file.path(STEP1_OUT, paste0("01_", disease_name, "_validated_deg_list.csv")),
            row.names = FALSE)
  cat(sprintf("  ✓ %s validated DEG list: %d genes\n", disease_name, nrow(deg_list)))
}

# Covariate usage report
covar_report <- data.frame(
  disease = c("PD", "AD"),
  discovery_cohort = c("GSE10334", "GSE122063"),
  covariates_used  = c("none (age/sex unavailable)",
                       paste(de_ad_disc$covariates_used, collapse=", ")),
  covariates_missing = c("age, sex", "PMI, RIN"),
  stringsAsFactors = FALSE
)
write.csv(covar_report, file.path(STEP1_OUT, "01_covariate_report.csv"), row.names = FALSE)

cat("\n╔══════════════════════════════════════════════╗\n")
cat("║  STEP 1 COMPLETE                            ║\n")
cat("╚══════════════════════════════════════════════╝\n")
