###############################################################################
# Task 6 — Sample-label permutation test (v2)
# Periodontitis-AD manuscript revision
#
# Correlation-preserving null: disease labels are shuffled within each cohort,
# then the exact two-stage DE pipeline from 01_step1_de.R is re-run.
# Discovery: FDR < 0.05 & |log2FC| >= 0.585 in discovery cohort.
# Validation: FDR < 0.05 & sign-concordant in validation cohort.
# Cross-disease overlap: validated gene symbols shared by PD and AD with
# concordant direction.
###############################################################################

set.seed(20250624)

suppressPackageStartupMessages({
  library(limma)
  library(readxl)
  library(foreach)
  library(doParallel)
  library(ggplot2)
})

ROOT <- "D:/on going/project on the GO/ad-pd"
DATA <- file.path(ROOT, "data")
PROC <- file.path(ROOT, "pd-ad 3/processed")
OUT  <- file.path(ROOT, "pd-ad 3/output/task06")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

FDR_THRESHOLD   <- 0.05
LOGFC_THRESHOLD <- 0.585
B               <- 1000L
N_CORES         <- 2L

# ── 1. LOAD FILTERED EXPRESSION MATRICES ─────────────────────────────────────
cat("═══ Task 6 — Sample-label permutation (v2) ═══\n")
cat("── Loading filtered expression matrices ──\n")

expr <- list(
  GSE10334  = readRDS(file.path(PROC, "GSE10334_expr_filtered.rds")),
  GSE16134  = readRDS(file.path(PROC, "GSE16134_expr_filtered.rds")),
  GSE122063 = readRDS(file.path(PROC, "GSE122063_expr_filtered.rds")),
  GSE132903 = readRDS(file.path(PROC, "GSE132903_expr_filtered.rds"))
)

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
  unmatched <- is.na(pheno$condition)
  if (any(unmatched)) {
    cn <- colnames(mat)[unmatched]
    pheno$condition[unmatched] <- ifelse(
      grepl("_con|_Con|_control|_Control|_healthy|_Healthy|^control", cn, perl = TRUE),
      "Control", "Disease")
  }
  pheno$condition <- factor(pheno$condition, levels = c("Control", "Disease"))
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
      if (length(m_idx) == 0) m_idx <- which(grepl(gsm, clin_gsm_ids, fixed = TRUE))
      if (length(m_idx) == 0) next
      cr <- clin[m_idx[1], ]
      for (cn in colnames(clin)) {
        val <- as.character(cr[[cn]])
        if (grepl("^age:", val, ignore.case = TRUE)) {
          pheno$age[i] <- as.numeric(trimws(sub("^age:\\s*", "", val, ignore.case = TRUE)))
        } else if (grepl("^\\d{1,3}$", val) && grepl("age", cn, ignore.case = TRUE)) {
          pheno$age[i] <- as.numeric(val)
        }
        if (grepl("^Sex:", val, ignore.case = TRUE)) {
          pheno$sex[i] <- trimws(sub("^Sex:\\s*", "", val, ignore.case = TRUE))
        } else if (grepl("sex|gender", cn, ignore.case = TRUE) && !grepl(":", val)) {
          pheno$sex[i] <- val
        }
      }
    }
  }
  return(pheno)
}

pheno <- list(
  GSE10334  = build_phenotype(expr$GSE10334,
    file.path(DATA, "GSE10334/GSE10334_s1.txt"),
    file.path(DATA, "GSE10334/GSE10334_s2.txt"),
    file.path(DATA, "GSE10334/clinical.xlsx")),
  GSE16134  = build_phenotype(expr$GSE16134,
    file.path(DATA, "GSE16134/GSE16134_s1.txt"),
    file.path(DATA, "GSE16134/GSE16134_s2.txt")),
  GSE122063 = build_phenotype(expr$GSE122063,
    file.path(DATA, "GSE122063/GSE122063_s1.txt"),
    file.path(DATA, "GSE122063/GSE122063_s2.txt"),
    file.path(DATA, "GSE122063/clinical 063.xlsx")),
  GSE132903 = build_phenotype(expr$GSE132903,
    file.path(DATA, "alzheimer_GSE132903/GSE132903_s1.txt"),
    file.path(DATA, "alzheimer_GSE132903/GSE132903_s2.txt"))
)

for (nm in names(pheno)) {
  cat(sprintf("  %s: %d samples (%d Control, %d Disease)\n",
    nm, nrow(pheno[[nm]]),
    sum(pheno[[nm]]$condition == "Control"),
    sum(pheno[[nm]]$condition == "Disease")))
}

# ── 2. SHARED GENE UNIVERSE (report only; keep per-cohort matrices) ──────────
U <- Reduce(intersect, lapply(expr, rownames))
cat(sprintf("\nShared gene universe: %d genes\n", length(U)))
# Do NOT subset matrices here; primary pipeline runs DE on each cohort's full
# filtered matrix and intersects validated gene symbols afterwards.

# ── 3. LIMMA HELPER (matches 01_step1_de.R) ──────────────────────────────────
run_limma_de <- function(mat, pheno_df, covariates = NULL, label = "") {
  idx <- match(colnames(mat), pheno_df$sample_id)
  ph <- pheno_df[idx, ]
  ph$condition <- factor(ph$condition, levels = c("Control", "Disease"))

  if (!is.null(covariates) && length(covariates) > 0) {
    covars_ok <- covariates[sapply(covariates, function(cv) !all(is.na(ph[[cv]])))]
    if (length(covars_ok) > 0) {
      cov_cols <- ph[, covars_ok, drop = FALSE]
      keep_rows <- complete.cases(cov_cols)
      if (!all(keep_rows)) {
        ph  <- ph[keep_rows, ]
        mat <- mat[, keep_rows, drop = FALSE]
      }
      formula_str <- paste("~ 0 + condition +", paste(covars_ok, collapse = " + "))
      design <- model.matrix(as.formula(formula_str), data = ph)
      colnames(design) <- make.names(colnames(design))
    } else {
      design <- model.matrix(~ 0 + condition, data = ph)
      colnames(design) <- make.names(colnames(design))
    }
  } else {
    design <- model.matrix(~ 0 + condition, data = ph)
    colnames(design) <- make.names(colnames(design))
  }

  fit <- lmFit(mat, design)
  contrasts <- makeContrasts(
    Disease_vs_Control = conditionDisease - conditionControl,
    levels = design
  )
  fit2 <- contrasts.fit(fit, contrasts)
  fit2 <- eBayes(fit2, trend = TRUE, robust = TRUE)
  topTable(fit2, coef = 1, number = Inf, adjust.method = "BH", sort.by = "none")
}

validate <- function(disc_tt, val_mat, val_pheno, val_covars = NULL, label = "") {
  val_tt <- run_limma_de(val_mat, val_pheno, val_covars, label)
  disc_sig <- which(disc_tt$adj.P.Val < FDR_THRESHOLD & abs(disc_tt$logFC) >= LOGFC_THRESHOLD)
  disc_genes <- rownames(disc_tt)[disc_sig]
  common <- intersect(disc_genes, rownames(val_tt))
  common <- common[!is.na(common)]
  if (length(common) == 0) {
    return(list(genes = character(0), logFC_disc = numeric(0), logFC_val = numeric(0)))
  }
  val_sig <- val_tt[common, "adj.P.Val"] < FDR_THRESHOLD
  concord <- sign(disc_tt[common, "logFC"]) == sign(val_tt[common, "logFC"])
  validated <- common[val_sig & concord]
  validated <- validated[!is.na(validated)]
  list(
    genes = validated,
    logFC_disc = setNames(as.numeric(disc_tt[validated, "logFC"]), validated),
    logFC_val  = setNames(as.numeric(val_tt[validated, "logFC"]), validated)
  )
}

# ── 4. OBSERVED (non-permuted) OVERLAP ───────────────────────────────────────
cat("\n── Computing observed overlap ──\n")

de_pd_disc_obs <- run_limma_de(expr$GSE10334, pheno$GSE10334, NULL, "PD-disc")
de_ad_disc_obs <- run_limma_de(expr$GSE122063, pheno$GSE122063, c("age", "sex"), "AD-disc")

pd_val_obs <- validate(de_pd_disc_obs, expr$GSE16134, pheno$GSE16134, NULL, "PD-val")
ad_val_obs <- validate(de_ad_disc_obs, expr$GSE132903, pheno$GSE132903, NULL, "AD-val")

cat(sprintf("  PD validated genes: %d\n", length(pd_val_obs$genes)))
cat(sprintf("  AD validated genes: %d\n", length(ad_val_obs$genes)))

ov_obs <- intersect(pd_val_obs$genes, ad_val_obs$genes)
ov_obs <- ov_obs[!is.na(ov_obs)]
observed <- if (length(ov_obs) == 0) 0L else {
  as.integer(sum(sign(pd_val_obs$logFC_disc[ov_obs]) == sign(ad_val_obs$logFC_disc[ov_obs]), na.rm = TRUE))
}
cat(sprintf("  Observed direction-concordant overlap: %d\n", observed))

# ── 5. PERMUTATION FUNCTION ──────────────────────────────────────────────────
run_one_permutation <- function(seed_i) {
  set.seed(seed_i)

  shuffle <- function(ph) {
    ph$condition <- ave(as.character(ph$condition), ph$cohort,
                        FUN = function(x) sample(x))
    ph$condition <- factor(ph$condition, levels = c("Control", "Disease"))
    ph
  }

  # Ensure cohort column exists for shuffling
  pheno$GSE10334$cohort  <- "GSE10334"
  pheno$GSE16134$cohort  <- "GSE16134"
  pheno$GSE122063$cohort <- "GSE122063"
  pheno$GSE132903$cohort <- "GSE132903"

  ph_pd_disc <- shuffle(pheno$GSE10334)
  ph_pd_val  <- shuffle(pheno$GSE16134)
  ph_ad_disc <- shuffle(pheno$GSE122063)
  ph_ad_val  <- shuffle(pheno$GSE132903)

  de_pd_disc <- run_limma_de(expr$GSE10334, ph_pd_disc, NULL, "PD-disc")
  de_ad_disc <- run_limma_de(expr$GSE122063, ph_ad_disc, c("age", "sex"), "AD-disc")

  pd_val <- validate(de_pd_disc, expr$GSE16134, ph_pd_val, NULL, "PD-val")
  ad_val <- validate(de_ad_disc, expr$GSE132903, ph_ad_val, NULL, "AD-val")

  ov <- intersect(pd_val$genes, ad_val$genes)
  ov <- ov[!is.na(ov)]
  if (length(ov) == 0) return(0L)
  as.integer(sum(sign(pd_val$logFC_disc[ov]) == sign(ad_val$logFC_disc[ov]), na.rm = TRUE))
}

# ── 6. RUN PERMUTATIONS ──────────────────────────────────────────────────────
cat(sprintf("\n── Running %d permutations on %d cores ──\n", B, N_CORES))

cl <- makeCluster(N_CORES)
registerDoParallel(cl)

clusterExport(cl, c("expr", "pheno", "run_limma_de", "validate",
                    "FDR_THRESHOLD", "LOGFC_THRESHOLD"), envir = environment())
clusterEvalQ(cl, {
  suppressPackageStartupMessages(library(limma))
  NULL
})

perm_seeds <- sample.int(.Machine$integer.max, B)
null_overlaps <- foreach(i = seq_len(B), .combine = c, .packages = "limma") %dopar% {
  run_one_permutation(perm_seeds[i])
}

stopCluster(cl)

# ── 7. SUMMARIZE & PLOT ──────────────────────────────────────────────────────
empirical_p <- (sum(null_overlaps >= observed) + 1) / (B + 1)

cat("\n── Permutation results ──\n")
cat(sprintf("  Observed overlap: %d\n", observed))
cat(sprintf("  Null mean (SD): %.2f (%.2f)\n", mean(null_overlaps), sd(null_overlaps)))
cat(sprintf("  Null range: %d - %d\n", min(null_overlaps), max(null_overlaps)))
cat(sprintf("  Count >= observed: %d\n", sum(null_overlaps >= observed)))
cat(sprintf("  Empirical p-value: %.4f\n", empirical_p))
cat(sprintf("  p < 0.05: %s\n", ifelse(empirical_p < 0.05, "YES", "NO")))

write.csv(data.frame(null_overlap = null_overlaps),
          file.path(OUT, "null_overlaps_v2.csv"), row.names = FALSE)

pdf(file.path(OUT, "permutation_null_distribution_v2.pdf"), width = 6, height = 4.5)
hist(null_overlaps, breaks = seq(-0.5, max(null_overlaps) + 0.5, by = 1),
     main = "Sample-label permutation null (B = 1000)",
     xlab = "Direction-concordant overlap", col = "grey80", border = "white")
abline(v = observed, col = "#D55E00", lwd = 2)
legend("topright", legend = c(sprintf("Observed = %d", observed),
                              sprintf("p = %.4f", empirical_p)),
       bty = "n")
dev.off()

png(file.path(OUT, "permutation_null_distribution_v2.png"), width = 600, height = 450, res = 100)
hist(null_overlaps, breaks = seq(-0.5, max(null_overlaps) + 0.5, by = 1),
     main = "Sample-label permutation null (B = 1000)",
     xlab = "Direction-concordant overlap", col = "grey80", border = "white")
abline(v = observed, col = "#D55E00", lwd = 2)
dev.off()

summary_txt <- c(
  "Task 6 — Sample-label permutation test v2 (preserving gene-gene correlation)",
  "=========================================================================",
  sprintf("B (permutations):        %d", B),
  sprintf("Cores used:              %d", N_CORES),
  sprintf("Shared gene universe:    %d", length(U)),
  sprintf("Discovery thresholds:    FDR < %.2f, |log2FC| >= %.3f", FDR_THRESHOLD, LOGFC_THRESHOLD),
  sprintf("Validation thresholds:   FDR < %.2f and sign-concordant", FDR_THRESHOLD),
  "",
  sprintf("Observed overlap:        %d", observed),
  sprintf("Null mean (SD):          %.2f (%.2f)", mean(null_overlaps), sd(null_overlaps)),
  sprintf("Null range:              %d - %d", min(null_overlaps), max(null_overlaps)),
  sprintf("Count >= observed:       %d", sum(null_overlaps >= observed)),
  sprintf("Empirical p-value:       %.4f", empirical_p),
  sprintf("p < 0.05:                %s", ifelse(empirical_p < 0.05, "YES", "NO")),
  "",
  "Output files:",
  file.path(OUT, "null_overlaps_v2.csv"),
  file.path(OUT, "permutation_null_distribution_v2.pdf"),
  file.path(OUT, "permutation_null_distribution_v2.png"),
  "Done."
)
writeLines(summary_txt, con = file.path(OUT, "permutation_summary_v2.txt"))
cat("\n", summary_txt, sep = "\n")
