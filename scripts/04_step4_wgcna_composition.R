###############################################################################
# STEP 4 — Co-expression Module Context & Cell-Composition Control
# AD-PD Cross-Disease Concordance Project
#
# WGCNA is run SEPARATELY per disease. Composition-adjusted DE controls for
# the possibility that shared DEGs merely reflect immune-cell infiltration.
###############################################################################

set.seed(42)
suppressPackageStartupMessages({
  library(WGCNA)
  library(limma)
})
options(stringsAsFactors = FALSE)
allowWGCNAThreads()

# ── Paths ────────────────────────────────────────────────────────────────────
ROOT    <- "D:/on going/project on the GO/ad-pd"
DATA_D  <- file.path(ROOT, "data")
PROC_D  <- file.path(ROOT, "pd-ad 3/processed")
OUT_D   <- file.path(ROOT, "pd-ad 3/output")
PLOT_D  <- file.path(ROOT, "pd-ad 3/plots")

TOP_VAR_GENES <- 5000   # WGCNA on top-variable genes per disease

# ── Marker gene sets ─────────────────────────────────────────────────────────
MICROGLIA_MARKERS <- c("AIF1","CSF1R","CX3CR1","TMEM119","P2RY12","ITGAM","C1QA","C1QB")
LEUKOCYTE_MARKERS <- c("PTPRC","CD68","CD14","ITGAM","LCP1","CD53")

# ═════════════════════════════════════════════════════════════════════════════
# HELPER: Build trait vector from column names + _s1/_s2 lists
# ═════════════════════════════════════════════════════════════════════════════

extract_gsm <- function(x) {
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x))
  ifelse(lengths(m) > 0, unlist(m), x)
}

build_trait <- function(col_names, s1_file, s2_file) {
  ctrl <- trimws(readLines(s1_file)); ctrl <- ctrl[ctrl != ""]
  case <- trimws(readLines(s2_file)); case <- case[case != ""]
  gsm  <- extract_gsm(col_names)

  # First try GSM prefix matching
  trait <- ifelse(gsm %in% ctrl, 0L,
           ifelse(gsm %in% case, 1L, NA_integer_))

  # Fallback: suffix detection (_Control/_control/_Con vs _PD/_Periodontitis/_AD)
  if (any(is.na(trait))) {
    na_idx <- is.na(trait)
    cn <- col_names[na_idx]
    trait[na_idx] <- ifelse(
      grepl("_Control$|_control$|_Con$|_con$|^Control|^control", cn), 0L,
      ifelse(grepl("_PD$|_Periodontitis$|_AD$|_Alzheimer$|_disease$|^Disease", cn), 1L, NA))
  }

  cat(sprintf("    Case=%d, Control=%d, NA=%d\n",
    sum(trait==1, na.rm=TRUE), sum(trait==0, na.rm=TRUE), sum(is.na(trait))))
  trait
}

# ═════════════════════════════════════════════════════════════════════════════
# 4A. LOAD HARMONIZED MATRICES & BUILD TRAITS
# ═════════════════════════════════════════════════════════════════════════════

cat("═══ STEP 4 — WGCNA & Cell-Composition Control ═══\n\n")
cat("── 4A. Loading Harmonized Matrices ──\n")

# PD: GSE10334 (disc) + GSE16134 (val)
pd_harmonized <- readRDS(file.path(PROC_D, "PD_combat_harmonized.rds"))
cat(sprintf("  PD harmonized: %d genes × %d samples\n", nrow(pd_harmonized), ncol(pd_harmonized)))

# AD: GSE122063 (disc) + GSE132903 (val)
ad_harmonized <- readRDS(file.path(PROC_D, "AD_combat_harmonized.rds"))
cat(sprintf("  AD harmonized: %d genes × %d samples\n", nrow(ad_harmonized), ncol(ad_harmonized)))

# Build trait vectors (1 = case, 0 = control)
cat("\n  PD trait:\n")
pd_trait <- build_trait(
  colnames(pd_harmonized),
  file.path(DATA_D, "GSE10334/GSE10334_s1.txt"),
  file.path(DATA_D, "GSE10334/GSE10334_s2.txt"))
# Also append GSE16134 controls/cases
pd_trait_p2 <- build_trait(
  colnames(pd_harmonized),
  file.path(DATA_D, "GSE16134/GSE16134_s1.txt"),
  file.path(DATA_D, "GSE16134/GSE16134_s2.txt"))
# Merge: if either matches (they shouldn't overlap on GSM prefix, but do on suffix)
pd_trait[is.na(pd_trait)] <- pd_trait_p2[is.na(pd_trait)]
cat(sprintf("    Final: Case=%d, Control=%d, NA=%d\n",
  sum(pd_trait==1, na.rm=TRUE), sum(pd_trait==0, na.rm=TRUE), sum(is.na(pd_trait))))

cat("\n  AD trait:\n")
ad_trait <- build_trait(
  colnames(ad_harmonized),
  file.path(DATA_D, "GSE122063/GSE122063_s1.txt"),
  file.path(DATA_D, "GSE122063/GSE122063_s2.txt"))
ad_trait_p2 <- build_trait(
  colnames(ad_harmonized),
  file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s1.txt"),
  file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s2.txt"))
ad_trait[is.na(ad_trait)] <- ad_trait_p2[is.na(ad_trait)]
cat(sprintf("    Final: Case=%d, Control=%d, NA=%d\n",
  sum(ad_trait==1, na.rm=TRUE), sum(ad_trait==0, na.rm=TRUE), sum(is.na(ad_trait))))

# ── Remove NA samples (shouldn't happen, but safety) ─────────────────────────
if (any(is.na(pd_trait))) {
  pd_harmonized <- pd_harmonized[, !is.na(pd_trait)]
  pd_trait <- pd_trait[!is.na(pd_trait)]
}
if (any(is.na(ad_trait))) {
  ad_harmonized <- ad_harmonized[, !is.na(ad_trait)]
  ad_trait <- ad_trait[!is.na(ad_trait)]
}

# ═════════════════════════════════════════════════════════════════════════════
# 4B. PER-DISEASE WGCNA
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 4B. WGCNA per Disease ──\n")

run_wgcna <- function(expr_matrix, trait_vec, disease_name) {
  # Select top variable genes
  vars <- apply(expr_matrix, 1, var, na.rm = TRUE)
  top  <- names(sort(vars, decreasing = TRUE))[1:min(TOP_VAR_GENES, nrow(expr_matrix))]
  datExpr <- t(expr_matrix[top, ])   # samples × genes

  cat(sprintf("\n  %s: %d samples × %d genes (top variable)\n",
    disease_name, nrow(datExpr), ncol(datExpr)))

  # Soft-threshold power
  powers <- 1:20
  sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed",
                           verbose = 0)
  pw <- sft$powerEstimate
  if (is.na(pw)) {
    # Fall back to the power achieving R² >= 0.85
    pw <- min(which(sft$fitIndices[, "SFT.R.sq"] >= 0.85))
    if (is.infinite(pw) || is.na(pw)) pw <- 12
  }
  cat(sprintf("    Soft power: %d (R²=%.2f)\n", pw,
    sft$fitIndices[pw, "SFT.R.sq"]))

  # Blockwise modules
  net <- blockwiseModules(datExpr, power = pw, networkType = "signed",
    TOMType = "signed", minModuleSize = 30, mergeCutHeight = 0.25,
    numericLabels = FALSE, verbose = 0, deepSplit = 2)

  # Module eigengenes
  MEs <- net$MEs
  mod_names <- sub("^ME", "", colnames(MEs))

  # Module-trait correlation
  traits <- data.frame(disease = trait_vec)
  modtrait <- cor(MEs, traits, use = "pairwise.complete.obs")
  modtrait_p <- corPvalueStudent(modtrait, nrow(datExpr))
  modtrait_fdr <- p.adjust(modtrait_p[, "disease"], "BH")

  modtrait_df <- data.frame(
    module = mod_names,
    cor_with_disease = round(modtrait[, "disease"], 4),
    p_value = signif(modtrait_p[, "disease"], 3),
    FDR = signif(modtrait_fdr, 3),
    n_genes = as.integer(table(net$colors)[mod_names]),
    stringsAsFactors = FALSE)
  modtrait_df <- modtrait_df[order(-modtrait_df$cor_with_disease), ]

  cat(sprintf("    Modules: %d | Significant (FDR<0.05): %d\n",
    nrow(modtrait_df), sum(modtrait_df$FDR < 0.05)))
  cat("    Top disease-associated modules:\n")
  for (i in 1:min(3, nrow(modtrait_df))) {
    cat(sprintf("      %-12s cor=%.3f FDR=%.3g n=%d\n",
      modtrait_df$module[i], modtrait_df$cor_with_disease[i],
      modtrait_df$FDR[i], modtrait_df$n_genes[i]))
  }

  # Gene-to-module mapping
  all_genes <- rownames(expr_matrix)
  genemod <- data.frame(
    gene   = all_genes,
    module = ifelse(all_genes %in% top, net$colors, "grey"),
    kME    = NA_real_,
    stringsAsFactors = FALSE)
  # Compute kME for top-variable genes (slow, do on demand)
  top_map <- data.frame(gene = colnames(datExpr), module = net$colors,
    stringsAsFactors = FALSE)

  list(net = net, power = pw, sft = sft,
    genemod = genemod, top_map = top_map,
    modtrait = modtrait_df, MEs = MEs,
    top_genes = top, datExpr = datExpr)
}

wgcna_pd <- run_wgcna(pd_harmonized, pd_trait, "PD")
wgcna_ad <- run_wgcna(ad_harmonized, ad_trait, "AD")

# ═════════════════════════════════════════════════════════════════════════════
# 4C. SHARED SIGNATURE ENRICHMENT IN DISEASE MODULES
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 4C. Shared Signature Enrichment in Disease Modules ──\n")

S_genes <- read.csv(file.path(OUT_D, "02_shared_signature.csv"),
  stringsAsFactors = FALSE)$gene
# Find hubs from Step 3
hub_genes <- c("CXCR4","LY96","CD14","SOCS3","CSF1R","MYO1F")
cat(sprintf("  Shared signature: %d genes | Hubs: %d genes\n",
  length(S_genes), length(hub_genes)))

test_enrichment <- function(genemod, S_set, universe_size, label) {
  mods <- unique(genemod$module)
  mods <- setdiff(mods, "grey")

  enr <- data.frame(
    module = character(0), module_size = integer(0),
    n_S_genes = integer(0), p_value = numeric(0),
    stringsAsFactors = FALSE)

  for (m in mods) {
    in_mod <- genemod$gene[genemod$module == m]
    k <- length(intersect(in_mod, S_set))
    K <- length(in_mod)
    n <- length(S_set)
    N <- universe_size
    p <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
    enr <- rbind(enr, data.frame(
      module = m, module_size = K, n_S_genes = k,
      p_value = p, stringsAsFactors = FALSE))
  }
  enr$FDR <- p.adjust(enr$p_value, "BH")
  enr <- enr[order(enr$p_value), ]

  cat(sprintf("\n  %s enrichment (universe=%d):\n", label, universe_size))
  for (i in 1:min(5, nrow(enr))) {
    cat(sprintf("    %-12s size=%4d  S_in=%d/%d  p=%.3g  FDR=%.3g\n",
      enr$module[i], enr$module_size[i], enr$n_S_genes[i],
      length(S_set), enr$p_value[i], enr$FDR[i]))
  }
  enr
}

# Universe = genes in the specific disease's WGCNA gene space
pd_universe <- nrow(pd_harmonized)   # 21654
ad_universe <- nrow(ad_harmonized)   # 18056

pd_enr <- test_enrichment(wgcna_pd$genemod, S_genes, pd_universe, "PD WGCNA")
ad_enr <- test_enrichment(wgcna_ad$genemod, S_genes, ad_universe, "AD WGCNA")

# Also test: are hubs specifically enriched?
pd_hub_enr <- test_enrichment(wgcna_pd$genemod, hub_genes, pd_universe, "PD Hubs")
ad_hub_enr <- test_enrichment(wgcna_ad$genemod, hub_genes, ad_universe, "AD Hubs")

# ═════════════════════════════════════════════════════════════════════════════
# 4D. CELL-COMPOSITION CONTROL
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 4D. Cell-Composition Control ──\n")

# Composition score: mean of scaled (z-scored per gene) expression of markers
composition_score <- function(expr, markers) {
  m <- markers[markers %in% rownames(expr)]
  if (length(m) < 2) {
    warning("Fewer than 2 markers found; returning NA")
    return(setNames(rep(NA_real_, ncol(expr)), colnames(expr)))
  }
  z <- t(scale(t(expr[m, , drop = FALSE])))
  scores <- colMeans(z, na.rm = TRUE)
  cat(sprintf("    Composition score: %d markers found, range [%.2f, %.2f]\n",
    length(m), min(scores), max(scores)))
  scores
}

# Load discovery cohort filtered expressions
cat("\n  PD Discovery (GSE10334):\n")
pd_expr  <- readRDS(file.path(PROC_D, "GSE10334_expr_filtered.rds"))

# Reconstruct phenotypes
cat("  Building discovery cohort phenotypes...\n")

# PD discovery phenotype
s1_pd <- trimws(readLines(file.path(DATA_D, "GSE10334/GSE10334_s1.txt")))
s2_pd <- trimws(readLines(file.path(DATA_D, "GSE10334/GSE10334_s2.txt")))
s1_pd <- s1_pd[s1_pd != ""]; s2_pd <- s2_pd[s2_pd != ""]
gsm_pd <- extract_gsm(colnames(pd_expr))
pd_pheno <- data.frame(
  sample_id = colnames(pd_expr),
  gsm_id = gsm_pd,
  group = ifelse(gsm_pd %in% s1_pd, "control", "case"),
  stringsAsFactors = FALSE)
pd_pheno$group <- factor(pd_pheno$group, levels = c("control", "case"))

# AD discovery phenotype
s1_ad <- trimws(readLines(file.path(DATA_D, "GSE122063/GSE122063_s1.txt")))
s2_ad <- trimws(readLines(file.path(DATA_D, "GSE122063/GSE122063_s2.txt")))
s1_ad <- s1_ad[s1_ad != ""]; s2_ad <- s2_ad[s2_ad != ""]
ad_expr  <- readRDS(file.path(PROC_D, "GSE122063_expr_filtered.rds"))
gsm_ad <- extract_gsm(colnames(ad_expr))
ad_pheno <- data.frame(
  sample_id = colnames(ad_expr),
  gsm_id = gsm_ad,
  group = ifelse(gsm_ad %in% s1_ad, "control", "case"),
  stringsAsFactors = FALSE)
ad_pheno$group <- factor(ad_pheno$group, levels = c("control", "case"))

# Add covariates from clinical where available
id_valid_pd <- s1_pd[s1_pd %in% pd_pheno$gsm_id | TRUE]  # placeholder
# For AD: age, sex from clinical 063
if (file.exists(file.path(DATA_D, "GSE122063/clinical 063.xlsx"))) {
  library(readxl)
  clin_ad <- read_excel(file.path(DATA_D, "GSE122063/clinical 063.xlsx"))
  clin_gsm <- NULL
  for (cn in colnames(clin_ad)) {
    if (any(grepl("^GSM\\d{6,10}$", as.character(clin_ad[[cn]])))) {
      clin_gsm <- cn; break
    }
  }
  if (is.null(clin_gsm)) clin_gsm <- colnames(clin_ad)[1]
  clin_ids <- as.character(clin_ad[[clin_gsm]])

  ad_pheno$age <- NA_real_
  ad_pheno$sex <- NA_character_
  for (i in seq_len(nrow(ad_pheno))) {
    gsm <- ad_pheno$gsm_id[i]
    m_idx <- which(clin_ids == gsm)
    if (length(m_idx) == 0) next
    cr <- clin_ad[m_idx[1], ]
    for (cn2 in colnames(clin_ad)) {
      val <- as.character(cr[[cn2]])
      if (grepl("^age:", val, ignore.case=TRUE)) {
        ad_pheno$age[i] <- as.numeric(trimws(sub("^age:\\s*", "", val, ignore.case=TRUE)))
      } else if (grepl("sex|gender", cn2, ignore.case=TRUE) && !grepl(":", val)) {
        ad_pheno$sex[i] <- val
      } else if (grepl("^Sex:", val, ignore.case=TRUE)) {
        ad_pheno$sex[i] <- trimws(sub("^Sex:\\s*", "", val, ignore.case=TRUE))
      }
    }
  }
  cat(sprintf("  AD covariates: age=%d/%d, sex=%d/%d\n",
    sum(!is.na(ad_pheno$age)), nrow(ad_pheno),
    sum(!is.na(ad_pheno$sex)), nrow(ad_pheno)))
}

# ── Composition scores ───────────────────────────────────────────────────────
cat("\n  PD leukocyte score:\n")
pd_comp <- composition_score(pd_expr, LEUKOCYTE_MARKERS)
cat("  AD microglia score:\n")
ad_comp <- composition_score(ad_expr, MICROGLIA_MARKERS)

# ── Composition-adjusted DE ──────────────────────────────────────────────────
cat("\n  Fitting composition-adjusted models...\n")

S_pd <- intersect(S_genes, rownames(pd_expr))
S_ad <- intersect(S_genes, rownames(ad_expr))
cat(sprintf("  S genes in PD: %d/%d  |  S genes in AD: %d/%d\n",
  length(S_pd), length(S_genes), length(S_ad), length(S_genes)))

run_adjusted_de <- function(expr, pheno, S_set, comp_scores, label, covariates = NULL) {
  # Subset to S genes
  mat <- expr[S_set, , drop = FALSE]
  ph  <- pheno
  ph$comp_score <- comp_scores[ph$sample_id]

  # Covariates: only keep those with data
  covars_ok <- NULL
  if (!is.null(covariates)) {
    covars_ok <- covariates[sapply(covariates, function(cv) {
      !all(is.na(ph[[cv]])) && length(unique(na.omit(ph[[cv]]))) > 1
    })]
  }

  # Remove samples with missing covariates
  if (length(covars_ok) > 0) {
    keep <- complete.cases(ph[, covars_ok, drop = FALSE])
    if (!all(keep)) {
      cat(sprintf("    [%s] Removing %d/%d samples with missing covariates\n",
        label, sum(!keep), nrow(ph)))
      ph <- ph[keep, ]; mat <- mat[, keep, drop = FALSE]
    }
  }

  # Model BEFORE: ~ group [+ covariates]
  f0_terms <- "group"
  if (length(covars_ok) > 0) f0_terms <- c(f0_terms, covars_ok)
  f0 <- as.formula(paste("~", paste(f0_terms, collapse = " + ")))
  design0 <- model.matrix(f0, data = ph)

  fit0 <- lmFit(mat, design0)
  fit0 <- eBayes(fit0, trend = TRUE, robust = TRUE)
  coef_name <- grep("groupcase", colnames(design0), value = TRUE)
  tt0 <- topTable(fit0, coef = coef_name[1], number = Inf, sort.by = "none")
  tt0 <- tt0[rownames(mat), ]

  # Model AFTER: ~ group + comp_score [+ covariates]
  f1_terms <- c("group", "comp_score")
  if (length(covars_ok) > 0) f1_terms <- c(f1_terms, covars_ok)
  f1 <- as.formula(paste("~", paste(f1_terms, collapse = " + ")))
  design1 <- model.matrix(f1, data = ph)

  fit1 <- lmFit(mat, design1)
  fit1 <- eBayes(fit1, trend = TRUE, robust = TRUE)
  coef_name1 <- grep("groupcase", colnames(design1), value = TRUE)
  tt1 <- topTable(fit1, coef = coef_name1[1], number = Inf, sort.by = "none")
  tt1 <- tt1[rownames(mat), ]

  result <- data.frame(
    gene           = rownames(tt0),
    logFC_before   = tt0$logFC,
    FDR_before     = tt0$adj.P.Val,
    logFC_after    = tt1$logFC,
    FDR_after      = tt1$adj.P.Val,
    comp_cor       = cor(t(mat), ph$comp_score, use = "complete.obs")[, 1],
    stringsAsFactors = FALSE)

  # Attenuation
  result$logFC_attenuation <- abs(result$logFC_before) - abs(result$logFC_after)
  result$survives <- with(result,
    FDR_after < 0.05 & sign(logFC_after) == sign(logFC_before))

  n_surv <- sum(result$survives, na.rm = TRUE)
  median_att <- median(result$logFC_attenuation, na.rm = TRUE)
  cat(sprintf("    [%s] Survive adjustment: %d/%d (%.0f%%) | Median atten: %.3f\n",
    label, n_surv, nrow(result), n_surv / nrow(result) * 100, median_att))

  # Direction warning
  n_flip <- sum(sign(tt1$logFC) != sign(tt0$logFC), na.rm = TRUE)
  if (n_flip > 0) cat(sprintf("    ⚠ %d genes sign-flipped after adjustment\n", n_flip))

  result
}

de_pd_adj <- run_adjusted_de(pd_expr, pd_pheno, S_pd, pd_comp,
  "PD", covariates = NULL)
de_ad_adj <- run_adjusted_de(ad_expr, ad_pheno, S_ad, ad_comp,
  "AD", covariates = c("age", "sex"))

de_pd_adj$disease <- "PD"
de_ad_adj$disease <- "AD"
de_both <- rbind(de_pd_adj, de_ad_adj)

# ═════════════════════════════════════════════════════════════════════════════
# 4E. SOFT-THRESHOLD + MODULE-TRAIT PLOTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 4E. Plotting ──\n")

# Suppress WGCNA plotting to PDF directly — wrap in pdf() calls
# since WGCNA uses base graphics, we control threading manually

# PD: soft threshold
pdf(file.path(PLOT_D, "04_PD_soft_threshold.pdf"), width = 8, height = 6)
plot(wgcna_pd$sft$fitIndices[, 1], -sign(wgcna_pd$sft$fitIndices[, 3]) *
     wgcna_pd$sft$fitIndices[, 2],
     type = "n", xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R²",
     main = "PD — Scale Independence")
text(wgcna_pd$sft$fitIndices[, 1], -sign(wgcna_pd$sft$fitIndices[, 3]) *
     wgcna_pd$sft$fitIndices[, 2],
     labels = wgcna_pd$sft$fitIndices[, 1], col = "steelblue")
abline(h = 0.85, col = "red", lty = 2)
dev.off()

# AD: soft threshold
pdf(file.path(PLOT_D, "04_AD_soft_threshold.pdf"), width = 8, height = 6)
plot(wgcna_ad$sft$fitIndices[, 1], -sign(wgcna_ad$sft$fitIndices[, 3]) *
     wgcna_ad$sft$fitIndices[, 2],
     type = "n", xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R²",
     main = "AD — Scale Independence")
text(wgcna_ad$sft$fitIndices[, 1], -sign(wgcna_ad$sft$fitIndices[, 3]) *
     wgcna_ad$sft$fitIndices[, 2],
     labels = wgcna_ad$sft$fitIndices[, 1], col = "steelblue")
abline(h = 0.85, col = "red", lty = 2)
dev.off()

# Module-trait barplot (simplified ggplot2 version to avoid WGCNA base-graphics issues)
library(ggplot2)

plot_module_trait <- function(modtrait_df, disease_name) {
  df <- modtrait_df[order(-modtrait_df$cor_with_disease), ]
  df <- head(df, 15)
  df$module <- factor(df$module, levels = df$module)
  df$signif <- ifelse(df$FDR < 0.05, "FDR<0.05", "NS")

  ggplot(df, aes(x = cor_with_disease, y = module, fill = cor_with_disease)) +
    geom_col(aes(color = signif), linewidth = 0.5) +
    scale_fill_gradient2(low = "#2E86AB", mid = "white", high = "#A23B72", midpoint = 0) +
    scale_color_manual(values = c("FDR<0.05" = "black", "NS" = NA)) +
    labs(title = paste0(disease_name, " — Module–Disease Association"),
         x = "Correlation with Disease Status", y = "",
         fill = "Pearson r") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
}

ggsave(file.path(PLOT_D, "04_PD_module_trait.pdf"),
  plot_module_trait(wgcna_pd$modtrait, "PD"), width = 8, height = 6)
ggsave(file.path(PLOT_D, "04_AD_module_trait.pdf"),
  plot_module_trait(wgcna_ad$modtrait, "AD"), width = 8, height = 6)
cat("  ✓ Module-trait barplots\n")

# Composition-adjusted logFC scatter
plot_attenuation <- function(de_df, disease_name) {
  lims <- range(c(de_df$logFC_before, de_df$logFC_after), na.rm = TRUE)
  lims <- c(-max(abs(lims)), max(abs(lims)))

  ggplot(de_df, aes(x = logFC_before, y = logFC_after, color = survives)) +
    geom_point(size = 2.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = 0, linewidth = 0.3, color = "grey40") +
    geom_vline(xintercept = 0, linewidth = 0.3, color = "grey40") +
    scale_color_manual(values = c("TRUE" = "#A23B72", "FALSE" = "grey50")) +
    coord_fixed(xlim = lims, ylim = lims) +
    labs(title = paste0(disease_name, " — Composition-Adjusted DE"),
         subtitle = sprintf("%d/%d genes survive (FDR<0.05, same sign)",
           sum(de_df$survives), nrow(de_df)),
         x = "logFC (before adjustment)", y = "logFC (after immune deconvolution)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none")
}

ggsave(file.path(PLOT_D, "04_PD_composition_adjusted.pdf"),
  plot_attenuation(de_pd_adj, "PD"), width = 7, height = 7)
ggsave(file.path(PLOT_D, "04_AD_composition_adjusted.pdf"),
  plot_attenuation(de_ad_adj, "AD"), width = 7, height = 7)
cat("  ✓ Composition attenuation plots\n")

# ═════════════════════════════════════════════════════════════════════════════
# 4F. OUTPUTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 4F. Writing Outputs ──\n")

# 04_PD_modules.csv / 04_AD_modules.csv
write.csv(wgcna_pd$genemod, file.path(OUT_D, "04_PD_modules.csv"), row.names = FALSE)
write.csv(wgcna_ad$genemod, file.path(OUT_D, "04_AD_modules.csv"), row.names = FALSE)
cat("  ✓ 04_PD_modules.csv / 04_AD_modules.csv\n")

# 04_PD_module_trait.csv / 04_AD_module_trait.csv
write.csv(wgcna_pd$modtrait, file.path(OUT_D, "04_PD_module_trait.csv"), row.names = FALSE)
write.csv(wgcna_ad$modtrait, file.path(OUT_D, "04_AD_module_trait.csv"), row.names = FALSE)
cat("  ✓ 04_PD_module_trait.csv / 04_AD_module_trait.csv\n")

# 04_PD_S_enrichment.txt / 04_AD_S_enrichment.txt
for (dis in c("PD", "AD")) {
  enr <- if (dis == "PD") pd_enr else ad_enr
  hub <- if (dis == "PD") pd_hub_enr else ad_hub_enr
  wg  <- if (dis == "PD") wgcna_pd else wgcna_ad

  # Find top disease-positively-associated module
  top_mod <- wg$modtrait$module[which.max(wg$modtrait$cor_with_disease)]
  top_row <- enr[enr$module == top_mod, ]

  writeLines(c(
    sprintf("=== %s — Shared Signature Enrichment in WGCNA Modules ===", dis),
    "",
    sprintf("WGCNA power: %d  |  Genes: %d  |  Samples: %d",
      wg$power, nrow(wg$genemod), nrow(wg$datExpr)),
    "",
    sprintf("Top disease-associated module: %s (cor=%.3f, FDR=%.3g, n=%d)",
      top_mod, max(wg$modtrait$cor_with_disease),
      min(wg$modtrait$FDR, na.rm = TRUE),
      if (nrow(top_row) > 0) top_row$module_size[1] else NA),
    "",
    "── S gene enrichment ──",
    if (nrow(top_row) > 0) {
      c(sprintf("S genes in '%s': %d (module size %d)",
        top_row$module[1], top_row$n_S_genes[1], top_row$module_size[1]),
        sprintf("Hypergeometric p: %.3g  FDR: %.3g", top_row$p_value[1], top_row$FDR[1]))
    } else {
      "No S gene enrichment in top disease-associated module."
    },
    "",
    "── Hub enrichment ──",
    if (nrow(hub) > 0 && any(hub$module == top_mod)) {
      hr <- hub[hub$module == top_mod, ]
      c(sprintf("Hub genes in '%s': %d/%d (p=%.3g, FDR=%.3g)",
        top_mod, hr$n_S_genes[1], length(hub_genes), hr$p_value[1], hr$FDR[1]))
    } else {
      "Hub genes not enriched in top module."
    }
  ), file.path(OUT_D, sprintf("04_%s_S_enrichment.txt", dis)))
}
cat("  ✓ 04_PD_S_enrichment.txt / 04_AD_S_enrichment.txt\n")

# 04_composition_scores.csv
comp_df <- rbind(
  data.frame(sample = names(pd_comp), disease = "PD",
    score = pd_comp, marker_set = "LEUKOCYTE",
    stringsAsFactors = FALSE),
  data.frame(sample = names(ad_comp), disease = "AD",
    score = ad_comp, marker_set = "MICROGLIA",
    stringsAsFactors = FALSE))
write.csv(comp_df, file.path(OUT_D, "04_composition_scores.csv"), row.names = FALSE)
cat("  ✓ 04_composition_scores.csv\n")

# 04_composition_adjusted_DE.csv
write.csv(de_both, file.path(OUT_D, "04_composition_adjusted_DE.csv"), row.names = FALSE)
cat("  ✓ 04_composition_adjusted_DE.csv\n")

# 04_composition_summary.txt
writeLines(c(
  "=== Composition-Adjusted DE Summary ===",
  "",
  "For each of the 29 shared-signature genes, limma was re-fit with an",
  "immune/microglial composition score as an additional covariate.",
  "Survival = FDR<0.05 after adjustment AND same sign as before.",
  "",
  sprintf("PD (leukocyte score, %d markers): %d/%d genes survive (%.0f%%)",
    length(LEUKOCYTE_MARKERS[LEUKOCYTE_MARKERS %in% rownames(pd_expr)]),
    sum(de_pd_adj$survives), nrow(de_pd_adj),
    sum(de_pd_adj$survives)/nrow(de_pd_adj)*100),
  sprintf("  Median |logFC|: %.3f -> %.3f (attenuation = %.3f)",
    median(abs(de_pd_adj$logFC_before)), median(abs(de_pd_adj$logFC_after)),
    median(abs(de_pd_adj$logFC_before)) - median(abs(de_pd_adj$logFC_after))),
  sprintf("  Sign-flipped: %d",
    sum(sign(de_pd_adj$logFC_after) != sign(de_pd_adj$logFC_before), na.rm=TRUE)),
  "",
  sprintf("AD (microglia score, %d markers): %d/%d genes survive (%.0f%%)",
    length(MICROGLIA_MARKERS[MICROGLIA_MARKERS %in% rownames(ad_expr)]),
    sum(de_ad_adj$survives), nrow(de_ad_adj),
    sum(de_ad_adj$survives)/nrow(de_ad_adj)*100),
  sprintf("  Median |logFC|: %.3f -> %.3f (attenuation = %.3f)",
    median(abs(de_ad_adj$logFC_before)), median(abs(de_ad_adj$logFC_after)),
    median(abs(de_ad_adj$logFC_before)) - median(abs(de_ad_adj$logFC_after))),
  sprintf("  Sign-flipped: %d",
    sum(sign(de_ad_adj$logFC_after) != sign(de_ad_adj$logFC_before), na.rm=TRUE)),
  "",
  "Interpretation:",
  "  - If survival > 50%: shared signature is not solely an immune-cell artifact",
  "  - If attenuation is substantial: immune activation is a major component",
  "  - Either outcome is reported honestly; this step confirms mechanism, not category"
), file.path(OUT_D, "04_composition_summary.txt"))
cat("  ✓ 04_composition_summary.txt\n")

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║  STEP 4 COMPLETE                                       ║\n")
cat("╚══════════════════════════════════════════════════════════╝\n")