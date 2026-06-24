###############################################################################
# STEP 0 — Data Acquisition, Preprocessing & Quality Control
# AD-PD Cross-Disease Concordance Project
#
# Alzheimer's disease (AD, brain) and periodontitis (PD, gingiva) are analyzed
# ENTIRELY INDEPENDENTLY. No cross-disease matrix is ever constructed.
# ComBat is applied ONLY within a disease, between same-platform cohorts,
# and ONLY for visualization/WGCNA — never for differential expression.
#
# Output: 00_QC_report.csv, 00_sample_accounting.csv, 00_gene_space.csv
###############################################################################

# ── 0A. Dataset Registry ─────────────────────────────────────────────────────
# Each disease has a SAME-PLATFORM discovery/validation pair:
#   PD:  GSE10334  --ComBat (GPL570)----> GSE16134
#   AD:  GSE122063 --ComBat (GPL10558)--> GSE132903
# PD and AD are NEVER merged or co-normalized.

DATASETS <- list(
  GSE10334 = list(
    disease     = "PD",
    tissue      = "Gingiva",
    role        = "Discovery",
    platform    = "GPL570",
    n_raw       = 247,
    expr_file   = "data/GSE10334/GSE10334.normalize.txt",
    clinical_file = "data/GSE10334/clinical.xlsx",
    s1_file     = "data/GSE10334/GSE10334_s1.txt",   # control
    s2_file     = "data/GSE10334/GSE10334_s2.txt"     # disease
  ),
  GSE16134 = list(
    disease     = "PD",
    tissue      = "Gingiva",
    role        = "Validation",
    platform    = "GPL570",
    n_raw       = 310,
    expr_file   = "data/GSE16134/GSE16134_normalize.txt",
    clinical_file = NULL,                               # no clinical xlsx
    s1_file     = "data/GSE16134/GSE16134_s1.txt",
    s2_file     = "data/GSE16134/GSE16134_s2.txt"
  ),
  GSE122063 = list(
    disease     = "AD",
    tissue      = "Brain cortex",
    role        = "Discovery",
    platform    = "GPL10558",
    n_raw       = 100,
    expr_file   = "data/GSE122063/geneMatrix.txt",
    clinical_file = "data/GSE122063/clinical 063.xlsx",
    s1_file     = "data/GSE122063/GSE122063_s1.txt",
    s2_file     = "data/GSE122063/GSE122063_s2.txt"
  ),
  GSE132903 = list(
    disease     = "AD",
    tissue      = "Brain (MTG/BA21)",
    role        = "Validation",
    platform    = "GPL10558",
    n_raw       = 195,
    expr_file   = "data/alzheimer_GSE132903/geneMatrix.txt",
    clinical_file = NULL,
    s1_file     = "data/alzheimer_GSE132903/GSE132903_s1.txt",
    s2_file     = "data/alzheimer_GSE132903/GSE132903_s2.txt"
  )
)

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT_ROOT <- "D:/on going/project on the GO/ad-pd"
OUTPUT_DIR   <- file.path(PROJECT_ROOT, "pd-ad 3/output")
PROCESSED_DIR <- file.path(PROJECT_ROOT, "pd-ad 3/processed")
PLOT_DIR     <- file.path(PROJECT_ROOT, "pd-ad 3/plots")

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PROCESSED_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Packages ─────────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(readxl)
  library(sva)        # ComBat
  library(limma)      # normalizeBetweenArrays, avereps
  library(ggplot2)
  library(patchwork)
})

# ═════════════════════════════════════════════════════════════════════════════
# HELPER FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════

# ── 0B. LOG2-SCALE SAFETY GATE ───────────────────────────────────────────────
# A matrix whose median > 50 or 99th percentile > 1e4 is treated as raw/non-log
# and the pipeline HALTS with an error.
check_log2_scale <- function(mat, cohort_name) {
  vals  <- as.numeric(as.matrix(mat))
  med   <- median(vals, na.rm = TRUE)
  p99   <- quantile(vals, 0.99, na.rm = TRUE)
  p01   <- quantile(vals, 0.01, na.rm = TRUE)
  rng   <- max(vals, na.rm = TRUE) - min(vals, na.rm = TRUE)

  cat(sprintf("\n  [LOG2 GATE] %s: median=%.2f  p99=%.2f  p01=%.2f  range=%.2f\n",
              cohort_name, med, p99, p01, rng))

  if (med > 50 || p99 > 1e4) {
    stop(sprintf(
      "LOG2 SAFETY GATE FAILED for %s: median=%.1f, p99=%.1f. Matrix appears to be raw/non-log. Pipeline HALTED.",
      cohort_name, med, p99))
  }

  # Heuristic: if values are in typical log2 range (0-20), pass
  if (med > 0.5 && med < 20 && p99 > 2 && p99 < 25) {
    cat(sprintf("  [LOG2 GATE] %s: PASS (consistent with log2 scale)\n", cohort_name))
  } else {
    cat(sprintf("  [LOG2 GATE] %s: WARNING — unusual value distribution; verify manually\n", cohort_name))
  }
  invisible(TRUE)
}

# ── Parse SOFT series matrix (GEO format) ────────────────────────────────────
# Handles files where !series_matrix_table_begin / _end bracket the data
read_soft_matrix <- function(filepath) {
  raw <- readLines(filepath)
  begin_idx <- grep("^!series_matrix_table_begin", raw)
  end_idx   <- grep("^!series_matrix_table_end", raw)

  if (length(begin_idx) == 0 || length(end_idx) == 0) {
    # Not a SOFT matrix — try reading as standard TSV
    return(read.table(filepath, header = TRUE, sep = "\t",
                      row.names = 1, check.names = FALSE, comment.char = ""))
  }

  # Extract just the data block
  data_lines <- raw[(begin_idx + 1):(end_idx - 1)]
  tmpfile <- tempfile(fileext = ".txt")
  writeLines(data_lines, tmpfile)
  on.exit(unlink(tmpfile))

  mat <- read.table(tmpfile, header = TRUE, sep = "\t",
                    row.names = 1, check.names = FALSE, comment.char = "")
  return(mat)
}

# ── Parse GEO clinical characteristics (key: value format) ───────────────────
parse_geo_chars <- function(char_vec) {
  # char_vec is a vector of strings like "diagnosis: AD" "age: 75" "Sex: Male"
  result <- list()
  for (s in char_vec) {
    parts <- strsplit(s, ": ", fixed = FALSE)[[1]]
    if (length(parts) >= 2) {
      key <- trimws(parts[1])
      val <- trimws(paste(parts[-1], collapse = ": "))
      # Normalize keys to lowercase with underscores
      key_norm <- tolower(gsub("[^A-Za-z0-9]+", "_", key))
      result[[key_norm]] <- val
    }
  }
  return(result)
}

# ── Load expression matrix (gene-level) ──────────────────────────────────────
load_expression_matrix <- function(filepath, cohort_name) {
  cat(sprintf("\n── Loading %s ──\n", cohort_name))
  cat(sprintf("  File: %s\n", filepath))

  mat <- read.table(filepath, header = TRUE, sep = "\t",
                    row.names = 1, check.names = FALSE, comment.char = "")
  mat <- as.matrix(mat)

  # Ensure numeric
  if (!is.numeric(mat)) {
    mat <- matrix(as.numeric(mat), nrow = nrow(mat),
                  dimnames = dimnames(mat))
  }

  cat(sprintf("  Dimensions: %d genes × %d samples\n", nrow(mat), ncol(mat)))
  check_log2_scale(mat, cohort_name)

  return(mat)
}

# ── Load phenotype from _s1.txt / _s2.txt files ──────────────────────────────
load_phenotype_from_sample_files <- function(s1_file, s2_file) {
  s1 <- trimws(readLines(s1_file))
  s2 <- trimws(readLines(s2_file))
  # Remove any empty lines
  s1 <- s1[s1 != ""]
  s2 <- s2[s2 != ""]

  df <- data.frame(
    sample_id = c(s1, s2),
    condition = c(rep("Control", length(s1)), rep("Disease", length(s2))),
    stringsAsFactors = FALSE
  )
  return(df)
}

# ── Per-cohort outlier detection (PCA + correlation) ─────────────────────────
detect_outliers <- function(mat, cohort_name, z_threshold = 3) {
  # mat: genes × samples, already log2-normalized
  # Returns: logical vector (TRUE = keep, FALSE = outlier)

  n_samples <- ncol(mat)
  keep <- rep(TRUE, n_samples)

  # 1. Sample-sample correlation
  cor_mat <- cor(mat, use = "pairwise.complete.obs")
  mean_cor <- colMeans(cor_mat, na.rm = TRUE)

  cor_z <- scale(mean_cor)
  low_cor <- which(cor_z < -z_threshold)
  if (length(low_cor) > 0) {
    cat(sprintf("  [OUTLIER] %s: %d samples with low mean correlation (z < %.0f)\n",
                cohort_name, length(low_cor), -z_threshold))
    for (i in low_cor) {
      cat(sprintf("    - %s  mean_cor=%.4f  z=%.2f\n",
                  colnames(mat)[i], mean_cor[i], cor_z[i]))
    }
    keep[low_cor] <- FALSE
  }

  # 2. PCA-based outlier detection
  # Use top 2000 most variable genes for PCA
  vars <- apply(mat, 1, var, na.rm = TRUE)
  top_genes <- names(sort(vars, decreasing = TRUE))[1:min(2000, nrow(mat))]
  pca <- prcomp(t(mat[top_genes, ]), center = TRUE, scale. = TRUE)

  # Check PC1 and PC2
  for (pc_name in c("PC1", "PC2")) {
    pc_vals <- pca$x[, pc_name]
    pc_z <- scale(pc_vals)
    pc_outliers <- which(abs(pc_z) > z_threshold)
    if (length(pc_outliers) > 0) {
      cat(sprintf("  [OUTLIER] %s: %d samples beyond %s z=%.0f\n",
                  cohort_name, length(pc_outliers), pc_name, z_threshold))
      for (i in pc_outliers) {
        cat(sprintf("    - %s  %s=%.2f  z=%.2f\n",
                    colnames(mat)[i], pc_name, pc_vals[i], pc_z[i]))
      }
      keep[pc_outliers] <- FALSE
    }
  }

  # Save PCA summary for QC report
  pca_summary <- data.frame(
    sample_id = colnames(mat),
    PC1 = pca$x[, "PC1"],
    PC2 = pca$x[, "PC2"],
    mean_correlation = mean_cor,
    outlier = !keep,
    stringsAsFactors = FALSE
  )

  cat(sprintf("  [OUTLIER] %s: %d / %d samples flagged as outliers\n",
              cohort_name, sum(!keep), n_samples))

  return(list(keep = keep, pca = pca, pca_summary = pca_summary))
}

# ── Within-disease ComBat harmonization ───────────────────────────────────────
run_combat_harmonization <- function(mat_disc, mat_val, disease_name) {
  # mat_disc, mat_val: genes × samples matrices (already log2)
  # Returns: list(combined, batch_labels, common_genes, pre_pca, post_pca)

  cat(sprintf("\n── ComBat Harmonization: %s ──\n", disease_name))

  # Find common genes
  common_genes <- intersect(rownames(mat_disc), rownames(mat_val))
  cat(sprintf("  Common genes: %d (disc=%d, val=%d)\n",
              length(common_genes), nrow(mat_disc), nrow(mat_val)))

  if (length(common_genes) < 100) {
    stop(sprintf("Insufficient common genes (%d) for %s ComBat harmonization",
                 length(common_genes), disease_name))
  }

  # Subset to common genes
  disc_sub <- mat_disc[common_genes, , drop = FALSE]
  val_sub  <- mat_val[common_genes, , drop = FALSE]

  # Combine and create batch vector
  combined <- cbind(disc_sub, val_sub)
  batch <- c(rep("discovery", ncol(disc_sub)), rep("validation", ncol(val_sub)))

  cat(sprintf("  Combined matrix: %d genes × %d samples\n", nrow(combined), ncol(combined)))
  cat(sprintf("  Batch sizes: discovery=%d, validation=%d\n",
              ncol(disc_sub), ncol(val_sub)))

  # Pre-ComBat PCA (for comparison)
  pre_pca <- prcomp(t(combined), center = TRUE, scale. = TRUE)

  # ComBat
  cat("  Running ComBat...\n")
  mod <- model.matrix(~ 1, data = data.frame(row.names = colnames(combined)))
  combined_combat <- ComBat(dat = combined, batch = batch, mod = mod, par.prior = TRUE)

  # Post-ComBat PCA
  post_pca <- prcomp(t(combined_combat), center = TRUE, scale. = TRUE)

  cat("  ComBat complete.\n")

  return(list(
    combined_pre  = combined,
    combined_post = combined_combat,
    batch         = batch,
    common_genes  = common_genes,
    pre_pca       = pre_pca,
    post_pca      = post_pca
  ))
}

# ═════════════════════════════════════════════════════════════════════════════
# STEP 0 EXECUTION
# ═════════════════════════════════════════════════════════════════════════════

cat("╔══════════════════════════════════════════════╗\n")
cat("║  STEP 0 — Data Acquisition & QC             ║\n")
cat("╚══════════════════════════════════════════════╝\n")

# ── Load all expression matrices ─────────────────────────────────────────────
expr_matrices <- list()
for (name in names(DATASETS)) {
  ds <- DATASETS[[name]]
  filepath <- file.path(PROJECT_ROOT, ds$expr_file)

  if (!file.exists(filepath)) {
    stop(sprintf("Expression file not found: %s", filepath))
  }
  expr_matrices[[name]] <- load_expression_matrix(filepath, name)
}

# ── Build phenotype tables ───────────────────────────────────────────────────
# Strategy:
#   - CONDITION is always assigned via _s1.txt/_s2.txt sample lists (reliable,
#     consistent across all 4 datasets). GSM IDs are matched by prefix to handle
#     column names that have suffixes (e.g. GSM261088 in _s1.txt matches
#     GSM261088_Control in GSE10334 normalize.txt).
#   - COVARIATES (age, sex) are extracted from clinical.xlsx where available
#     (GSE10334 and GSE122063 only). PMI/RIN are documented as unavailable.
cat("\n\n── Building Phenotype Tables ──\n")

# Helper: extract pure GSM ID from a possibly-suffixed column name
# e.g. "GSM261088_Control" → "GSM261088"; "GSM3454053" → "GSM3454053"
extract_gsm <- function(x) {
  # GSM IDs are 9-10 digits preceded by "GSM"
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x, ignore.case = FALSE))
  ifelse(lengths(m) > 0, unlist(m), x)
}

phenotypes <- list()

for (name in names(DATASETS)) {
  ds <- DATASETS[[name]]
  mat <- expr_matrices[[name]]
  cat(sprintf("\n  %s:", name))

  # ── Step 1: Assign condition from _s1.txt / _s2.txt ──
  s1_path <- file.path(PROJECT_ROOT, ds$s1_file)
  s2_path <- file.path(PROJECT_ROOT, ds$s2_file)

  ctrl_ids  <- trimws(readLines(s1_path))
  case_ids  <- trimws(readLines(s2_path))
  ctrl_ids  <- ctrl_ids[ctrl_ids != ""]
  case_ids  <- case_ids[case_ids != ""]

  # Match GSM prefixes to column names
  col_gsm_ids <- extract_gsm(colnames(mat))

  pheno <- data.frame(
    sample_id    = colnames(mat),
    gsm_id       = col_gsm_ids,
    condition    = ifelse(col_gsm_ids %in% ctrl_ids, "Control",
                   ifelse(col_gsm_ids %in% case_ids, "Disease", NA)),
    stringsAsFactors = FALSE
  )

  n_matched <- sum(!is.na(pheno$condition))
  cat(sprintf(" %d/%d matched via sample lists", n_matched, ncol(mat)))

  # Supplement with column name suffix detection for any unmatched
  if (any(is.na(pheno$condition))) {
    # PD datasets: _Control/_control/_con vs _Periodontitis/_PD/_disease
    # AD datasets: _Con/_Control vs _AD/_Alzheimer
    unmatched <- is.na(pheno$condition)
    col_names <- colnames(mat)[unmatched]
    pheno$condition[unmatched] <- ifelse(
      grepl("_con|_Con|_control|_Control|_healthy|_Healthy|^control",
            col_names, perl = TRUE),
      "Control", "Disease"
    )
    n_now <- sum(!is.na(pheno$condition))
    cat(sprintf(" (+%d from suffix)", n_now - n_matched))
  }

  cat(sprintf(" → Control=%d, Disease=%d\n",
              sum(pheno$condition == "Control", na.rm = TRUE),
              sum(pheno$condition == "Disease", na.rm = TRUE)))

  # ── Step 2: Extract covariates from clinical file (if available) ──
  pheno$age <- NA
  pheno$sex <- NA

  if (!is.null(ds$clinical_file)) {
    clin_path <- file.path(PROJECT_ROOT, ds$clinical_file)
    cat(sprintf("    Clinical file: %s\n", basename(clin_path)))

    if (grepl("\\.xlsx$", clin_path)) {
      clin_raw <- read_excel(clin_path)
    } else {
      clin_raw <- read.table(clin_path, header = TRUE, sep = "\t",
                             check.names = FALSE, comment.char = "")
    }

    # Find GSM ID column in clinical data
    clin_gsm_col <- NULL
    for (cname in colnames(clin_raw)) {
      vals <- as.character(clin_raw[[cname]])
      if (any(grepl("^GSM\\d{6,10}$", vals))) {
        clin_gsm_col <- cname
        break
      }
    }
    if (is.null(clin_gsm_col)) clin_gsm_col <- colnames(clin_raw)[1]

    clin_gsm_ids <- as.character(clin_raw[[clin_gsm_col]])

    # Match each sample's GSM ID to clinical row
    for (i in seq_len(nrow(pheno))) {
      gsm <- pheno$gsm_id[i]
      if (is.na(gsm)) next
      m_idx <- which(clin_gsm_ids == gsm)
      if (length(m_idx) == 0) {
        # Try partial match
        m_idx <- which(grepl(gsm, clin_gsm_ids, fixed = TRUE))
      }
      if (length(m_idx) == 0) next

      cr <- clin_raw[m_idx[1], ]

      # Extract age
      for (cn in colnames(clin_raw)) {
        val <- as.character(cr[[cn]])
        if (grepl("^age:", val, ignore.case = TRUE)) {
          pheno$age[i] <- as.numeric(trimws(sub("^age:\\s*", "", val, ignore.case = TRUE)))
        } else if (grepl("^\\d{1,3}$", val) && grepl("age", cn, ignore.case = TRUE)) {
          # Column named "age" with numeric value
          pheno$age[i] <- as.numeric(val)
        }
        if (grepl("^Sex:", val, ignore.case = TRUE)) {
          pheno$sex[i] <- trimws(sub("^Sex:\\s*", "", val, ignore.case = TRUE))
        } else if (grepl("sex|gender", cn, ignore.case = TRUE) && !grepl(":", val)) {
          pheno$sex[i] <- val
        }
      }
    }

    cat(sprintf("    Age available: %d/%d, Sex available: %d/%d\n",
                sum(!is.na(pheno$age)), nrow(pheno),
                sum(!is.na(pheno$sex)), nrow(pheno)))
  }

  phenotypes[[name]] <- pheno
}

# ── 0C. Probe-to-gene collapse ───────────────────────────────────────────────
# Already gene-level for all four datasets; verify and remove duplicates
cat("\n\n── 0C. Gene-level verification ──\n")

for (name in names(expr_matrices)) {
  mat <- expr_matrices[[name]]
  n_genes <- nrow(mat)
  n_dup <- sum(duplicated(rownames(mat)))

  cat(sprintf("  %s: %d genes, %d duplicate row names\n", name, n_genes, n_dup))

  if (n_dup > 0) {
    # Use limma::avereps to collapse duplicates by max mean
    mat <- avereps(mat)
    expr_matrices[[name]] <- mat
    cat(sprintf("    Collapsed to %d unique genes via avereps\n", nrow(mat)))
  }
}

# ── 0D. Per-cohort outlier detection ─────────────────────────────────────────
cat("\n\n── 0D. Outlier Detection ──\n")

outlier_results <- list()
qc_report_rows <- list()

for (name in names(expr_matrices)) {
  mat <- expr_matrices[[name]]
  ds <- DATASETS[[name]]

  cat(sprintf("\n─── %s (%s, %s) ───\n", name, ds$disease, ds$role))

  # Run outlier detection
  res <- detect_outliers(mat, name, z_threshold = 3)
  outlier_results[[name]] <- res

  # Filter matrix
  mat_filtered <- mat[, res$keep, drop = FALSE]
  expr_matrices[[name]] <- mat_filtered

  # Save filtered expression matrix
  rds_path <- file.path(PROCESSED_DIR, paste0(name, "_expr_filtered.rds"))
  saveRDS(mat_filtered, rds_path)

  # Save PCA plot
  pca_df <- res$pca_summary
  pca_df$condition <- phenotypes[[name]]$condition[match(pca_df$sample_id, phenotypes[[name]]$sample_id)]
  pca_df$disease <- ds$disease
  pca_df$cohort <- name

  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = condition, shape = outlier)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 4)) +
    scale_color_manual(values = c("Control" = "#2E86AB", "Disease" = "#A23B72")) +
    labs(title = paste0(name, " — PCA (", ds$disease, " ", ds$role, ")"),
         subtitle = sprintf("%d samples retained, %d outliers removed",
                            sum(res$keep), sum(!res$keep)),
         x = sprintf("PC1 (%.1f%%)", summary(res$pca)$importance[2, 1] * 100),
         y = sprintf("PC2 (%.1f%%)", summary(res$pca)$importance[2, 2] * 100)) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "bottom")

  ggsave(file.path(PLOT_DIR, paste0(name, "_PCA_outliers.pdf")), p,
         width = 8, height = 7)

  # Build QC report row
  vals <- as.numeric(as.matrix(mat))
  n_removed <- sum(!res$keep)
  qc_report_rows[[name]] <- data.frame(
    cohort      = name,
    disease     = ds$disease,
    tissue      = ds$tissue,
    role        = ds$role,
    platform    = ds$platform,
    n_raw       = ds$n_raw,
    n_loaded    = ncol(mat),
    n_removed   = n_removed,
    n_final     = ncol(mat_filtered),
    pct_removed = round(n_removed / ncol(mat) * 100, 2),
    n_genes     = nrow(mat_filtered),
    median_expr = round(median(vals, na.rm = TRUE), 2),
    p99_expr    = round(quantile(vals, 0.99, na.rm = TRUE), 2),
    log2_pass   = TRUE,
    stringsAsFactors = FALSE
  )

  cat(sprintf("  Final: %d samples × %d genes\n", ncol(mat_filtered), nrow(mat_filtered)))
}

# ── 0E. Within-disease ComBat harmonization ──────────────────────────────────
cat("\n\n── 0E. Within-Disease ComBat Harmonization ──\n")

combat_results <- list()

for (disease in c("PD", "AD")) {
  # Find cohorts for this disease
  cohorts <- names(DATASETS)[sapply(DATASETS, function(x) x$disease == disease)]
  disc_name <- cohorts[sapply(DATASETS[cohorts], function(x) x$role == "Discovery")]
  val_name  <- cohorts[sapply(DATASETS[cohorts], function(x) x$role == "Validation")]

  cat(sprintf("\n── %s: %s (discovery) + %s (validation) ──\n",
              disease, disc_name, val_name))

  # Verify same platform
  p1 <- DATASETS[[disc_name]]$platform
  p2 <- DATASETS[[val_name]]$platform
  stopifnot(p1 == p2)
  cat(sprintf("  Platform: %s ✓\n", p1))

  mat_disc <- expr_matrices[[disc_name]]
  mat_val  <- expr_matrices[[val_name]]

  res <- run_combat_harmonization(mat_disc, mat_val, disease)
  combat_results[[disease]] <- res

  # Save ComBat PCA comparison plot
  pre_df <- data.frame(
    PC1 = res$pre_pca$x[, "PC1"],
    PC2 = res$pre_pca$x[, "PC2"],
    batch = res$batch,
    stage = "Pre-ComBat"
  )
  post_df <- data.frame(
    PC1 = res$post_pca$x[, "PC1"],
    PC2 = res$post_pca$x[, "PC2"],
    batch = res$batch,
    stage = "Post-ComBat"
  )
  pca_compare <- rbind(pre_df, post_df)
  pca_compare$stage <- factor(pca_compare$stage, levels = c("Pre-ComBat", "Post-ComBat"))

  p_combat <- ggplot(pca_compare, aes(x = PC1, y = PC2, color = batch)) +
    geom_point(size = 2, alpha = 0.7) +
    facet_wrap(~ stage, nrow = 1) +
    scale_color_manual(values = c("discovery" = "#D65F5F", "validation" = "#5F9ED6")) +
    labs(title = paste0(disease, " — ComBat Harmonization (", p1, ")"),
         subtitle = sprintf("%d common genes, %d total samples",
                            length(res$common_genes), length(res$batch))) +
    theme_minimal(base_size = 12)

  ggsave(file.path(PLOT_DIR, paste0(disease, "_ComBat_PCA.pdf")), p_combat,
         width = 12, height = 6)

  # Save harmonized matrix (for PCA/WGCNA use only)
  saveRDS(res$combined_post,
          file.path(PROCESSED_DIR, paste0(disease, "_combat_harmonized.rds")))
  saveRDS(res$combined_pre,
          file.path(PROCESSED_DIR, paste0(disease, "_precombat_merged.rds")))

  cat(sprintf("  %s harmonized matrix saved (%d genes × %d samples)\n",
              disease, nrow(res$combined_post), ncol(res$combined_post)))
}

# ── 0F. Covariate summary ────────────────────────────────────────────────────
cat("\n\n── 0F. Covariate Summary ──\n")

# PD covariates: age, sex (from available clinical data)
# AD covariates: age, sex, PMI, RIN (from available clinical data)
# Note: PMI/RIN not available in any current dataset — documented as limitation

covariate_report <- list()

for (name in names(DATASETS)) {
  ds <- DATASETS[[name]]
  pheno <- phenotypes[[name]]

  available_covars <- setdiff(colnames(pheno), c("sample_id", "condition"))
  cat(sprintf("\n  %s (%s): available covariates = %s\n",
              name, ds$disease, paste(available_covars, collapse = ", ")))

  covariate_report[[name]] <- data.frame(
    cohort = name,
    disease = ds$disease,
    age_available = any(grepl("age", available_covars, ignore.case = TRUE)),
    sex_available = any(grepl("sex|gender", available_covars, ignore.case = TRUE)),
    pmi_available = any(grepl("pmi|post.mortem", available_covars, ignore.case = TRUE)),
    rin_available = any(grepl("rin|rna.integrity", available_covars, ignore.case = TRUE)),
    all_covariates = paste(available_covars, collapse = "; "),
    stringsAsFactors = FALSE
  )
}

# ── 0G. Sample accounting + EPV ──────────────────────────────────────────────
cat("\n\n── 0G. Sample Accounting & EPV ──\n")

accounting_rows <- list()

for (name in names(expr_matrices)) {
  mat <- expr_matrices[[name]]
  ds <- DATASETS[[name]]
  pheno <- phenotypes[[name]]

  # Match phenotype to filtered expression matrix
  pheno_filt <- pheno[match(colnames(mat), pheno$sample_id), ]

  n_case    <- sum(pheno_filt$condition == "Disease", na.rm = TRUE)
  n_control <- sum(pheno_filt$condition == "Control", na.rm = TRUE)
  n_min     <- min(n_case, n_control)
  n_genes   <- nrow(mat)

  # EPV = min(n_case, n_control) / n_features
  # For a reasonable feature count per analysis, compute EPV at different feature limits
  epv_100  <- round(n_min / 100, 2)
  epv_500  <- round(n_min / 500, 2)
  epv_1000 <- round(n_min / 1000, 2)

  cat(sprintf("\n  %s: %d Control, %d Disease (min=%d) | %d genes | EPV@500=%s\n",
              name, n_control, n_case, n_min, n_genes, epv_500))

  # Detect condition encoding from column names for phenotypes without clinical
  if (is.null(ds$clinical_file)) {
    col_names <- colnames(mat)
    if (any(grepl("_con|_Con|control|Control", col_names))) {
      cat(sprintf("    → Condition inferred from column name suffixes\n"))
    }
  }

  accounting_rows[[name]] <- data.frame(
    cohort        = name,
    disease       = ds$disease,
    tissue        = ds$tissue,
    role          = ds$role,
    platform      = ds$platform,
    n_control     = n_control,
    n_case        = n_case,
    n_total       = n_case + n_control,
    min_group     = n_min,
    n_genes       = n_genes,
    epv_100feat   = epv_100,
    epv_500feat   = epv_500,
    epv_1000feat  = epv_1000,
    stringsAsFactors = FALSE
  )
}

# ── 0G. Gene space summary ───────────────────────────────────────────────────
cat("\n\n── 0G. Gene Space Summary ──\n")

gene_spaces <- list(
  PD_discovery  = rownames(expr_matrices[["GSE10334"]]),
  PD_validation = rownames(expr_matrices[["GSE16134"]]),
  AD_discovery  = rownames(expr_matrices[["GSE122063"]]),
  AD_validation = rownames(expr_matrices[["GSE132903"]])
)

# Per-disease intersections
pd_intersection <- intersect(gene_spaces$PD_discovery, gene_spaces$PD_validation)
ad_intersection <- intersect(gene_spaces$AD_discovery, gene_spaces$AD_validation)

gene_space_df <- data.frame(
  space = c(
    "PD_discovery", "PD_validation", "PD_intersection",
    "AD_discovery", "AD_validation", "AD_intersection",
    "PD_only_discovery", "PD_only_validation",
    "AD_only_discovery", "AD_only_validation"
  ),
  n_genes = c(
    length(gene_spaces$PD_discovery),
    length(gene_spaces$PD_validation),
    length(pd_intersection),
    length(gene_spaces$AD_discovery),
    length(gene_spaces$AD_validation),
    length(ad_intersection),
    length(setdiff(gene_spaces$PD_discovery, gene_spaces$PD_validation)),
    length(setdiff(gene_spaces$PD_validation, gene_spaces$PD_discovery)),
    length(setdiff(gene_spaces$AD_discovery, gene_spaces$AD_validation)),
    length(setdiff(gene_spaces$AD_validation, gene_spaces$AD_discovery))
  ),
  stringsAsFactors = FALSE
)

cat(sprintf("\n  PD gene space: disc=%d, val=%d, intersection=%d\n",
            gene_space_df$n_genes[1], gene_space_df$n_genes[2], gene_space_df$n_genes[3]))
cat(sprintf("  AD gene space: disc=%d, val=%d, intersection=%d\n",
            gene_space_df$n_genes[4], gene_space_df$n_genes[5], gene_space_df$n_genes[6]))

# ═════════════════════════════════════════════════════════════════════════════
# OUTPUT
# ═════════════════════════════════════════════════════════════════════════════

cat("\n\n── Writing Output Files ──\n")

# 00_QC_report.csv
qc_report <- do.call(rbind, qc_report_rows)
write.csv(qc_report, file.path(OUTPUT_DIR, "00_QC_report.csv"),
          row.names = FALSE)
cat(sprintf("  ✓ %s/00_QC_report.csv\n", OUTPUT_DIR))

# 00_sample_accounting.csv
sample_accounting <- do.call(rbind, accounting_rows)
write.csv(sample_accounting, file.path(OUTPUT_DIR, "00_sample_accounting.csv"),
          row.names = FALSE)
cat(sprintf("  ✓ %s/00_sample_accounting.csv\n", OUTPUT_DIR))

# 00_gene_space.csv
write.csv(gene_space_df, file.path(OUTPUT_DIR, "00_gene_space.csv"),
          row.names = FALSE)
cat(sprintf("  ✓ %s/00_gene_space.csv\n", OUTPUT_DIR))

# Covariate availability report
covariate_df <- do.call(rbind, covariate_report)
write.csv(covariate_df, file.path(OUTPUT_DIR, "00_covariate_availability.csv"),
          row.names = FALSE)
cat(sprintf("  ✓ %s/00_covariate_availability.csv\n", OUTPUT_DIR))

cat("\n── Saved processed objects ──\n")
for (f in list.files(PROCESSED_DIR, pattern = "\\.rds$")) {
  cat(sprintf("  %s/%s\n", PROCESSED_DIR, f))
}

cat("\n── Saved QC plots ──\n")
for (f in list.files(PLOT_DIR, pattern = "\\.pdf$")) {
  cat(sprintf("  %s/%s\n", PLOT_DIR, f))
}

cat("\n╔══════════════════════════════════════════════╗\n")
cat("║  STEP 0 COMPLETE                            ║\n")
cat("╚══════════════════════════════════════════════╝\n")
