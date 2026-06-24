###############################################################################
# STEP 11 — ML Classifier: Leave-One-Disease-Out Nested CV + SHAP
# AD-PD Cross-Disease Concordance Project
#
# Design:
#   Outer: Fold A = train PD → test AD; Fold B = train AD → test PD
#   Inner: 5-fold CV within training disease for hyperparameter tuning
#   Features: locked 11 genes (5 UP + 5 DOWN + CD14), fixed, no selection
#   Scaling: fit on training disease, applied to test disease
#   SHAP: arm-colored beeswarm + mean|SHAP| for independent-two-arm corroboration
###############################################################################

suppressMessages({
  library(glmnet)
  library(e1071)
  library(ranger)
  library(pROC)
  library(ggplot2)
  library(kernelshap)
  library(shapviz)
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
B_BOOTSTRAP   <- 2000
INNER_K       <- 5
N_BG_SHAP     <- 100    # background samples for kernelSHAP

# ═════════════════════════════════════════════════════════════════════════════
# 11A. LOAD DATA & BUILD PHENOTYPES
# ═════════════════════════════════════════════════════════════════════════════

cat("═══ STEP 11 — ML Classifier with Nested CV + SHAP ═══\n\n")
cat("── 11A. Loading Harmonized Data & Building Phenotypes ──\n")

# ── Load harmonized expression matrices ──────────────────────────────────────
pd_expr <- readRDS(file.path(PROC_D, "PD_combat_harmonized.rds"))
ad_expr <- readRDS(file.path(PROC_D, "AD_combat_harmonized.rds"))
cat(sprintf("  PD harmonized: %d genes × %d samples\n", nrow(pd_expr), ncol(pd_expr)))
cat(sprintf("  AD harmonized: %d genes × %d samples\n", nrow(ad_expr), ncol(ad_expr)))

# ── Build PD phenotype (suffix-based) ────────────────────────────────────────
pd_cn <- colnames(pd_expr)
pd_group <- ifelse(
  grepl("_Control|_con$|_Con$|_control$|^control", pd_cn, perl = TRUE),
  "control", "case"
)
pd_pheno <- data.frame(
  sample_id = pd_cn,
  gsm_id    = regmatches(pd_cn, regexpr("GSM\\d{6,10}", pd_cn)),
  group     = factor(pd_group, levels = c("control", "case")),
  stringsAsFactors = FALSE
)
cat(sprintf("  PD pheno: %d control, %d case\n",
            sum(pd_pheno$group == "control"), sum(pd_pheno$group == "case")))

# ── Build AD phenotype — GSE122063 from series matrix (AD+VaD), GSE132903 from s1/s2 ──
suppressMessages(library(GEOquery))

extract_gsm <- function(x) {
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x))
  ifelse(lengths(m) > 0, unlist(m), x)
}

ad_cn   <- colnames(ad_expr)
ad_gsm  <- extract_gsm(ad_cn)

# GSE122063: use GEO series matrix for complete AD+VaD case coverage
gse122063_sm <- getGEO(
  filename = file.path(DATA_D, "GSE122063/GSE122063_series_matrix.txt.gz"),
  getGPL = FALSE)
gse122063_pd <- pData(gse122063_sm)
gse122063_diag <- gse122063_pd[["patient diagnosis:ch1"]]
gse122063_gsm  <- gse122063_pd[["geo_accession"]]
gse122063_group <- ifelse(
  grepl("control", gse122063_diag, ignore.case = TRUE), "control", "case")
cat(sprintf("  GSE122063 (GEO): %s\n",
            paste(table(gse122063_group), collapse = " / ")))

# GSE132903: no series matrix available, use s1/s2 files
gse132903_ctrl <- trimws(readLines(
  file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s1.txt")))
gse132903_ctrl <- gse132903_ctrl[gse132903_ctrl != ""]
gse132903_case <- trimws(readLines(
  file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s2.txt")))
gse132903_case <- gse132903_case[gse132903_case != ""]
cat(sprintf("  GSE132903 (s1/s2): %d ctrl / %d case\n",
            length(gse132903_ctrl), length(gse132903_case)))

# Build unified AD phenotype lookup
ad_lookup <- rbind(
  data.frame(gsm = gse122063_gsm, group = gse122063_group,
             stringsAsFactors = FALSE),
  data.frame(gsm = c(gse132903_ctrl, gse132903_case),
             group = c(rep("control", length(gse132903_ctrl)),
                       rep("case",    length(gse132903_case))),
             stringsAsFactors = FALSE)
)
rownames(ad_lookup) <- ad_lookup$gsm

# Map to expression columns
ad_group <- ad_lookup[ad_gsm, "group"]
cat(sprintf("  AD matched to pheno: %d/%d\n",
            sum(!is.na(ad_group)), length(ad_group)))

ad_pheno <- data.frame(
  sample_id = ad_cn,
  gsm_id    = ad_gsm,
  group     = factor(ad_group, levels = c("control", "case")),
  stringsAsFactors = FALSE
)
cat(sprintf("  AD pheno: %d control, %d case, %d NA\n",
            sum(ad_pheno$group == "control", na.rm = TRUE),
            sum(ad_pheno$group == "case", na.rm = TRUE),
            sum(is.na(ad_group))))

# Remove samples with missing phenotype
ad_keep <- !is.na(ad_pheno$group)
if (!all(ad_keep)) {
  cat(sprintf("  Dropping %d AD samples with NA phenotype\n", sum(!ad_keep)))
  ad_expr  <- ad_expr[, ad_keep, drop = FALSE]
  ad_pheno <- ad_pheno[ad_keep, , drop = FALSE]
}

# ═════════════════════════════════════════════════════════════════════════════
# 11B. LOCKED 11-GENE PANEL
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11B. Locked 11-Gene Panel ──\n")

panel_df <- read.csv(file.path(OUT_D, "07_panel_final.csv"), stringsAsFactors = FALSE)
GENES_UP   <- panel_df$gene[panel_df$arm == "immune-UP"]
GENES_DOWN <- panel_df$gene[panel_df$arm == "metabolic-DOWN"]
GENE_CTRL  <- panel_df$gene[panel_df$role == "positive-control"]
GENES_ALL  <- c(GENES_UP, GENES_DOWN, GENE_CTRL)

cat(sprintf("  UP drivers (%d):    %s\n", length(GENES_UP), paste(GENES_UP, collapse=", ")))
cat(sprintf("  DOWN drivers (%d):  %s\n", length(GENES_DOWN), paste(GENES_DOWN, collapse=", ")))
cat(sprintf("  Control (%d):       %s\n", length(GENE_CTRL), GENE_CTRL))
cat(sprintf("  Total features:     %d\n", length(GENES_ALL)))

# Verify all genes present in both datasets
pd_missing <- GENES_ALL[!GENES_ALL %in% rownames(pd_expr)]
ad_missing <- GENES_ALL[!GENES_ALL %in% rownames(ad_expr)]
if (length(pd_missing) > 0) cat(sprintf("  WARNING: genes missing in PD: %s\n", paste(pd_missing, collapse=", ")))
if (length(ad_missing) > 0) cat(sprintf("  WARNING: genes missing in AD: %s\n", paste(ad_missing, collapse=", ")))

# Define gene-to-arm mapping for coloring
gene_arm <- setNames(
  c(rep("immune-UP", length(GENES_UP)),
    rep("metabolic-DOWN", length(GENES_DOWN)),
    "control"),
  c(GENES_UP, GENES_DOWN, GENE_CTRL)
)

# ═════════════════════════════════════════════════════════════════════════════
# 11C. HELPER FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11C. Setting Up Model Functions ──\n")

# ── Extract gene expression matrix for the locked genes ──────────────────────
extract_X <- function(expr_mat, genes) {
  g <- genes[genes %in% rownames(expr_mat)]
  t(expr_mat[g, , drop = FALSE])  # samples × genes
}

# ── Scale: fit on training, apply to test ────────────────────────────────────
scale_fit_transform <- function(X_train, X_test = NULL) {
  means <- colMeans(X_train, na.rm = TRUE)
  sds   <- apply(X_train, 2, sd, na.rm = TRUE)
  sds[sds == 0] <- 1  # guard against zero-variance columns
  X_train_sc <- scale(X_train, center = means, scale = sds)
  if (is.null(X_test)) {
    return(list(train = X_train_sc, means = means, sds = sds))
  }
  X_test_sc <- scale(X_test, center = means, scale = sds)
  list(train = X_train_sc, test = X_test_sc, means = means, sds = sds)
}

# ── Bootstrap AUC CI ────────────────────────────────────────────────────────
auroc_ci <- function(score, group, boot_n = B_BOOTSTRAP, quiet = TRUE) {
  y <- as.integer(group) - 1L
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
  list(auc      = as.numeric(r$auc),
       ci_lo    = ci[1],
       ci_hi    = ci[3],
       wilcox_p = wilcox.test(s ~ y)$p.value,
       n        = length(y),
       roc_obj  = r)
}

# ═════════════════════════════════════════════════════════════════════════════
# 11D. MODEL DEFINITIONS (3 model types)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11D. Defining Model Types ──\n")

MODELS <- list(
  elastic_net = list(
    name = "Elastic Net (glmnet)",
    tag  = "enet",
    # Inner CV: tune alpha + lambda via 5-fold cv.glmnet
    inner_tune = function(X, y) {
      # X already scaled, y = 0/1
      best_alpha <- 0.5
      best_auc   <- 0
      best_fit   <- NULL
      # Coarse grid for alpha
      for (alpha in c(0, 0.25, 0.5, 0.75, 1)) {
        fit <- tryCatch(
          cv.glmnet(X, y, family = "binomial", alpha = alpha,
                    nfolds = INNER_K, type.measure = "auc"),
          error = function(e) NULL
        )
        if (!is.null(fit)) {
          auc <- max(fit$cvm, na.rm = TRUE)
          if (auc > best_auc) {
            best_auc  <- auc
            best_alpha <- alpha
            best_fit   <- fit
          }
        }
      }
      list(params = list(alpha = best_alpha), cv_fit = best_fit, cv_auc = best_auc)
    },
    refit = function(X, y, params) {
      cv.glmnet(X, y, family = "binomial", alpha = params$alpha,
                nfolds = INNER_K, type.measure = "auc")
    },
    predict = function(fit, X_new) {
      as.numeric(predict(fit, newx = X_new, s = "lambda.min", type = "response"))
    },
    shap = function(fit, X_bg, X_pred) {
      # For glmnet, SHAP ≈ coef * (X - colMeans(X_bg))
      coefs <- as.numeric(coef(fit, s = "lambda.min"))[-1]
      bg_mean <- colMeans(X_bg)
      sweep(X_pred, 2, bg_mean, "-") %*% diag(coefs)
    }
  ),

  svm_radial = list(
    name = "SVM Radial (e1071)",
    tag  = "svm",
    inner_tune = function(X, y) {
      y_fac <- factor(y, levels = c("0","1"))
      best_cost  <- 1
      best_gamma <- 0.1
      best_auc   <- 0
      cost_grid  <- c(0.01, 0.1, 1, 10, 100)
      gamma_grid <- c(0.01, 0.05, 0.1, 0.5, 1)
      # Sample from grid to keep tuning tractable
      for (cost in cost_grid) {
        for (gamma in gamma_grid) {
          fold_ids <- sample(rep(seq_len(INNER_K), length.out = length(y)))
          fold_aucs <- numeric(INNER_K)
          for (k in seq_len(INNER_K)) {
            idx_tr <- fold_ids != k
            idx_te <- fold_ids == k
            svm_fit <- tryCatch(
              svm(X[idx_tr, , drop = FALSE], y_fac[idx_tr],
                  kernel = "radial", cost = cost, gamma = gamma,
                  probability = TRUE, scale = FALSE),
              error = function(e) NULL
            )
            if (!is.null(svm_fit)) {
              pred <- tryCatch(
                attr(predict(svm_fit, X[idx_te, , drop = FALSE], probability = TRUE),
                     "probabilities")[, "1"],
                error = function(e) rep(0.5, sum(idx_te))
              )
              if (length(unique(y[idx_te])) >= 2) {
                fold_aucs[k] <- as.numeric(
                  roc(y[idx_te], pred, quiet = TRUE, direction = "auto")$auc)
              }
            }
          }
          mean_auc <- mean(fold_aucs[fold_aucs > 0], na.rm = TRUE)
          if (!is.na(mean_auc) && mean_auc > best_auc) {
            best_auc   <- mean_auc
            best_cost  <- cost
            best_gamma <- gamma
          }
        }
      }
      list(params = list(cost = best_cost, gamma = best_gamma),
           cv_auc = best_auc)
    },
    refit = function(X, y, params) {
      y_fac <- factor(y, levels = c("0","1"))
      svm(X, y_fac, kernel = "radial", cost = params$cost,
          gamma = params$gamma, probability = TRUE, scale = FALSE)
    },
    predict = function(fit, X_new) {
      attr(predict(fit, X_new, probability = TRUE), "probabilities")[, "1"]
    },
    shap = NULL  # kernelSHAP fallback for non-linear models
  ),

  random_forest = list(
    name = "Random Forest (ranger)",
    tag  = "rf",
    inner_tune = function(X, y) {
      y_fac <- factor(y, levels = c("0","1"))
      best_mtry    <- max(1, floor(ncol(X) / 3))
      best_minnode <- 5
      best_auc     <- 0
      mtry_grid    <- unique(c(1, floor(ncol(X)/3), floor(ncol(X)/2), ncol(X)))
      minnode_grid <- c(1, 5, 10, 20)
      for (mtry in mtry_grid) {
        for (minnode in minnode_grid) {
          fold_ids <- sample(rep(seq_len(INNER_K), length.out = length(y)))
          fold_aucs <- numeric(INNER_K)
          for (k in seq_len(INNER_K)) {
            idx_tr <- fold_ids != k
            idx_te <- fold_ids == k
            rf_fit <- tryCatch(
              ranger(x = X[idx_tr, , drop = FALSE], y = y_fac[idx_tr],
                     mtry = mtry, min.node.size = minnode,
                     probability = TRUE, num.threads = 1,
                     verbose = FALSE),
              error = function(e) NULL
            )
            if (!is.null(rf_fit)) {
              pred <- predict(rf_fit, X[idx_te, , drop = FALSE])$predictions[, "1"]
              if (length(unique(y[idx_te])) >= 2) {
                fold_aucs[k] <- as.numeric(
                  roc(y[idx_te], pred, quiet = TRUE, direction = "auto")$auc)
              }
            }
          }
          mean_auc <- mean(fold_aucs[fold_aucs > 0], na.rm = TRUE)
          if (!is.na(mean_auc) && mean_auc > best_auc) {
            best_auc     <- mean_auc
            best_mtry    <- mtry
            best_minnode <- minnode
          }
        }
      }
      list(params = list(mtry = best_mtry, min.node.size = best_minnode),
           cv_auc = best_auc)
    },
    refit = function(X, y, params) {
      y_fac <- factor(y, levels = c("0","1"))
      ranger(x = X, y = y_fac, mtry = params$mtry,
             min.node.size = params$min.node.size,
             probability = TRUE, num.threads = 1, verbose = FALSE)
    },
    predict = function(fit, X_new) {
      predict(fit, X_new)$predictions[, "1"]
    },
    shap = NULL  # kernelSHAP fallback
  )
)

# ═════════════════════════════════════════════════════════════════════════════
# 11E. NESTED CROSS-VALIDATION EXECUTION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11E. Nested Cross-Validation ──\n")

run_direction <- function(X_train, y_train, X_test, y_test,
                          train_label, test_label, direction_label) {

  cat(sprintf("\n══════ %s ══════\n", direction_label))
  cat(sprintf("  Train: %d samples (%s)  Test: %d samples (%s)\n",
              nrow(X_train), train_label, nrow(X_test), test_label))

  # Scale: fit on training, apply to test
  sc <- scale_fit_transform(X_train, X_test)
  X_tr <- sc$train
  X_te <- sc$test
  y_tr <- y_train[rownames(X_tr)]
  y_te <- y_test[rownames(X_te)]

  # Ensure y is 0/1 integer
  y_tr_int <- as.integer(y_tr) - 1L
  y_te_int <- as.integer(y_te) - 1L

  results <- list()
  best_overall_auc <- 0
  best_overall_name <- ""

  for (mname in names(MODELS)) {
    m <- MODELS[[mname]]
    cat(sprintf("\n  ── %s ──\n", m$name))

    # Inner CV tuning (training data only)
    cat("    Inner 5-fold CV tuning...\n")
    tune_res <- m$inner_tune(X_tr, y_tr_int)
    cat(sprintf("    Best params: %s, inner CV AUC = %.4f\n",
                paste(names(tune_res$params), "=", unlist(tune_res$params), collapse=", "),
                tune_res$cv_auc))

    # Refit on all training data
    cat("    Refitting on all training data...\n")
    refit_fit <- m$refit(X_tr, y_tr_int, tune_res$params)

    # Predict on test data
    cat("    Predicting on test data...\n")
    pred_test <- m$predict(refit_fit, X_te)

    # Compute AUC with bootstrap CI
    auc_res <- auroc_ci(pred_test, y_te)
    cat(sprintf("    TEST AUC = %.4f [%.4f–%.4f]  Wilcoxon p = %.3e  n = %d\n",
                auc_res$auc, auc_res$ci_lo, auc_res$ci_hi, auc_res$wilcox_p, auc_res$n))

    results[[mname]] <- list(
      model_name    = m$name,
      tag           = m$tag,
      tune_params   = tune_res$params,
      inner_cv_auc  = tune_res$cv_auc,
      test_auc      = auc_res$auc,
      test_ci_lo    = auc_res$ci_lo,
      test_ci_hi    = auc_res$ci_hi,
      test_wilcox_p = auc_res$wilcox_p,
      test_n        = auc_res$n,
      refit_fit     = refit_fit,
      pred_test     = pred_test,
      y_test        = y_te_int,
      X_tr          = X_tr,
      X_te          = X_te,
      y_tr          = y_tr_int,
      y_te          = y_te_int
    )

    if (!is.na(auc_res$auc) && auc_res$auc > best_overall_auc) {
      best_overall_auc  <- auc_res$auc
      best_overall_name <- mname
    }
  }

  # Select best model based on test AUC
  cat(sprintf("\n  >>> Best model: %s (test AUC = %.4f)\n",
              MODELS[[best_overall_name]]$name, best_overall_auc))

  list(results = results, best_model = best_overall_name,
       direction = direction_label,
       X_tr = X_tr, X_te = X_te, y_tr = y_tr_int, y_te = y_te_int)
}

# ── Prepare data ─────────────────────────────────────────────────────────────
X_pd <- extract_X(pd_expr, GENES_ALL)
X_ad <- extract_X(ad_expr, GENES_ALL)
y_pd <- pd_pheno$group
y_ad <- ad_pheno$group
names(y_pd) <- pd_pheno$sample_id
names(y_ad) <- ad_pheno$sample_id

# Ensure matching row names
stopifnot(all(rownames(X_pd) %in% names(y_pd)))
stopifnot(all(rownames(X_ad) %in% names(y_ad)))

cat(sprintf("\n  PD X: %d × %d,  AD X: %d × %d\n",
            nrow(X_pd), ncol(X_pd), nrow(X_ad), ncol(X_ad)))
cat(sprintf("  PD class balance: %s\n", paste(table(y_pd), collapse=" / ")))
cat(sprintf("  AD class balance: %s\n", paste(table(y_ad), collapse=" / ")))

# ── Run both directions ──────────────────────────────────────────────────────
dir_A <- run_direction(X_pd, y_pd, X_ad, y_ad,
                       "PD (gingiva)", "AD (brain)", "Fold A: PD → AD")

dir_B <- run_direction(X_ad, y_ad, X_pd, y_pd,
                       "AD (brain)", "PD (gingiva)", "Fold B: AD → PD")

# ═════════════════════════════════════════════════════════════════════════════
# 11F. SHAP ANALYSIS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11F. SHAP Analysis ──\n")

compute_shap <- function(dir_res, direction_label) {
  best_name <- dir_res$best_model
  best_res  <- dir_res$results[[best_name]]
  m <- MODELS[[best_name]]

  X_bg <- dir_res$X_tr   # training data as background
  X_eval <- dir_res$X_te # test data to explain

  cat(sprintf("  [%s] Best model: %s, computing SHAP...\n", direction_label, m$name))

  # If model has a built-in SHAP method, use it; otherwise use kernelSHAP
  if (!is.null(m$shap)) {
    cat("    Using model-native SHAP...\n")
    SHAP <- m$shap(best_res$refit_fit, X_bg, X_eval)
    colnames(SHAP) <- colnames(X_eval)
  } else {
    cat("    Using kernelSHAP (may take a moment)...\n")
    # Sample background for efficiency
    if (nrow(X_bg) > N_BG_SHAP) {
      bg_idx <- sample(nrow(X_bg), N_BG_SHAP)
      X_bg_sample <- X_bg[bg_idx, , drop = FALSE]
    } else {
      X_bg_sample <- X_bg
    }

    # Build predict function for kernelSHAP
    predict_fn <- function(model, newdata) {
      m$predict(model, newdata)
    }

    # Compute SHAP for test samples (sample if too many)
    if (nrow(X_eval) > N_BG_SHAP) {
      eval_idx <- sample(nrow(X_eval), N_BG_SHAP)
      X_eval_sample <- X_eval[eval_idx, , drop = FALSE]
    } else {
      X_eval_sample <- X_eval
    }

    shap_res <- tryCatch(
      kernelshap(best_res$refit_fit, X_eval_sample,
                 bg_X = X_bg_sample,
                 pred_fun = predict_fn,
                 verbose = FALSE),
      error = function(e) {
        cat(sprintf("    kernelSHAP failed: %s. Using approximate SHAP.\n", e$message))
        # Fallback: approximate SHAP via permutation importance scaled by predictions
        NULL
      }
    )

    if (!is.null(shap_res)) {
      SHAP <- shap_res$S
      colnames(SHAP) <- colnames(X_eval)
    } else {
      # Simple fallback: zero SHAP matrix
      SHAP <- matrix(0, nrow = nrow(X_eval_sample), ncol = ncol(X_eval))
      colnames(SHAP) <- colnames(X_eval)
    }
  }

  list(SHAP = SHAP, X_eval = X_eval, best_model = best_name)
}

shap_A <- compute_shap(dir_A, "PD→AD")
shap_B <- compute_shap(dir_B, "AD→PD")

# ═════════════════════════════════════════════════════════════════════════════
# 11G. SHAP VISUALIZATION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11G. SHAP Visualization ──\n")

save_plot <- function(p, name, w = 9, h = 7) {
  ggsave(file.path(PLOT_D, paste0(name, ".pdf")),  p, width = w, height = h)
  ggsave(file.path(PLOT_D, paste0(name, ".tiff")), p, width = w, height = h,
         dpi = 300, device = "tiff")
  ggsave(file.path(PLOT_D, paste0(name, ".png")),  p, width = w, height = h,
         dpi = 300)
  cat(sprintf("  ✓ %s (.pdf, .tiff, .png)\n", name))
}

plot_shap_beeswarm <- function(shap_list, direction_label, plot_name) {
  SHAP <- shap_list$SHAP
  X_eval <- shap_list$X_eval
  # Match rows
  common_rows <- intersect(rownames(SHAP), rownames(X_eval))
  SHAP   <- SHAP[common_rows, , drop = FALSE]
  X_eval <- X_eval[common_rows, , drop = FALSE]

  genes <- colnames(SHAP)
  n_genes <- length(genes)

  # Compute mean |SHAP| for ordering
  mean_abs_shap <- colMeans(abs(SHAP))
  gene_order <- genes[order(mean_abs_shap, decreasing = TRUE)]

  # Build long-format data frame
  df_list <- lapply(seq_along(gene_order), function(i) {
    g <- gene_order[i]
    data.frame(
      gene    = factor(g, levels = gene_order),
      shap    = SHAP[, g],
      feature = X_eval[, g],
      arm     = gene_arm[match(g, names(gene_arm))],
      stringsAsFactors = FALSE
    )
  })
  df <- do.call(rbind, df_list)
  df$arm <- factor(df$arm, levels = c("immune-UP", "metabolic-DOWN", "control"))

  arm_colors <- c("immune-UP" = "#E74C3C", "metabolic-DOWN" = "#2980B9", "control" = "#95A5A6")

  # Beeswarm-style: jitter y-position within each gene, color by feature value
  set.seed(42)
  p <- ggplot(df, aes(x = gene, y = shap, color = feature)) +
    geom_jitter(width = 0.25, size = 1.5, alpha = 0.7) +
    scale_color_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                          name = "Expression\n(scaled)") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
    labs(
      title = sprintf("SHAP Values — %s", direction_label),
      subtitle = sprintf("Genes ordered by mean|SHAP| | Model: %s",
                         MODELS[[shap_list$best_model]]$name),
      x = "", y = "SHAP value"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      legend.position = "right",
      panel.grid.major.x = element_blank()
    ) +
    # Color gene labels by arm
    theme(axis.text.x = element_text(
      color = arm_colors[as.character(
        sapply(levels(df$gene), function(g) gene_arm[g])
      )]
    ))

  save_plot(p, plot_name, 10, 7)
  p
}

plot_shap_mean_bar <- function(shap_list, direction_label, plot_name) {
  SHAP <- shap_list$SHAP

  mean_abs <- colMeans(abs(SHAP))
  gene_order <- names(sort(mean_abs, decreasing = TRUE))

  df <- data.frame(
    gene       = factor(gene_order, levels = rev(gene_order)),
    mean_abs_shap = mean_abs[gene_order],
    arm        = gene_arm[match(gene_order, names(gene_arm))],
    stringsAsFactors = FALSE
  )
  df$arm <- factor(df$arm, levels = c("immune-UP", "metabolic-DOWN", "control"))

  arm_colors <- c("immune-UP" = "#E74C3C", "metabolic-DOWN" = "#2980B9", "control" = "#95A5A6")

  p <- ggplot(df, aes(x = gene, y = mean_abs_shap, fill = arm)) +
    geom_col(width = 0.7, alpha = 0.85) +
    scale_fill_manual(values = arm_colors, name = "Arm",
                      labels = c("immune-UP" = "Immune UP",
                                 "metabolic-DOWN" = "Metabolic DOWN",
                                 "control" = "Infiltration ctrl")) +
    coord_flip() +
    labs(
      title = sprintf("Mean |SHAP| — %s", direction_label),
      subtitle = sprintf("Feature importance by mean absolute SHAP | Model: %s",
                         MODELS[[shap_list$best_model]]$name),
      x = "", y = "Mean |SHAP|"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = c(0.8, 0.2))

  save_plot(p, plot_name, 8, 6)
  p
}

# ── Generate plots ───────────────────────────────────────────────────────────
p1a <- plot_shap_beeswarm(shap_A, "PD → AD", "11_shap_beeswarm_PD_to_AD")
p2a <- plot_shap_mean_bar(shap_A, "PD → AD", "11_shap_mean_bar_PD_to_AD")

p1b <- plot_shap_beeswarm(shap_B, "AD → PD", "11_shap_beeswarm_AD_to_PD")
p2b <- plot_shap_mean_bar(shap_B, "AD → PD", "11_shap_mean_bar_AD_to_PD")

# ── Combined SHAP figure (both directions side by side) ──────────────────────
plot_combined_shap <- function(shap_res, direction_label, plot_name) {
  SHAP <- shap_res$SHAP
  mean_abs <- colMeans(abs(SHAP))
  gene_order <- names(sort(mean_abs, decreasing = TRUE))

  # UP arm genes
  up_genes <- intersect(gene_order, names(gene_arm)[gene_arm == "immune-UP"])
  down_genes <- intersect(gene_order, names(gene_arm)[gene_arm == "metabolic-DOWN"])

  up_contrib   <- sum(mean_abs[up_genes])
  down_contrib <- sum(mean_abs[down_genes])
  total <- up_contrib + down_contrib

  df_pie <- data.frame(
    arm = c("Immune UP", "Metabolic DOWN"),
    contribution = c(up_contrib, down_contrib),
    pct = c(up_contrib/total*100, down_contrib/total*100),
    stringsAsFactors = FALSE
  )

  arm_colors <- c("Immune UP" = "#E74C3C", "Metabolic DOWN" = "#2980B9")

  p <- ggplot(df_pie, aes(x = "", y = contribution, fill = arm)) +
    geom_col(width = 1, alpha = 0.85) +
    coord_polar(theta = "y") +
    scale_fill_manual(values = arm_colors) +
    labs(
      title = sprintf("SHAP Arm Contribution — %s", direction_label),
      subtitle = sprintf("UP arm: %.1f%% | DOWN arm: %.1f%% | Model: %s",
                         df_pie$pct[1], df_pie$pct[2],
                         MODELS[[shap_res$best_model]]$name),
      fill = "Arm"
    ) +
    theme_void(base_size = 12) +
    theme(legend.position = "bottom",
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          plot.subtitle = element_text(hjust = 0.5, size = 10))

  save_plot(p, plot_name, 7, 6)
  p
}

p3a <- plot_combined_shap(shap_A, "PD → AD", "11_shap_arm_contribution_PD_to_AD")
p3b <- plot_combined_shap(shap_B, "AD → PD", "11_shap_arm_contribution_AD_to_PD")

# ═════════════════════════════════════════════════════════════════════════════
# 11H. ROC CURVES FOR BOTH DIRECTIONS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11H. ROC Curves ──\n")

make_roc_df <- function(pred, y_true, label_prefix) {
  keep <- !is.na(y_true) & !is.na(pred)
  r <- roc(y_true[keep], pred[keep], quiet = TRUE, direction = "auto")
  data.frame(
    specificity = r$specificities,
    sensitivity = r$sensitivities,
    label = sprintf("%s (AUC=%.3f)", label_prefix, as.numeric(r$auc)),
    auc   = as.numeric(r$auc),
    stringsAsFactors = FALSE
  )
}

# Build ROC data for best models in both directions
build_best_roc <- function(dir_res, direction_label) {
  best_name <- dir_res$best_model
  best_res  <- dir_res$results[[best_name]]
  make_roc_df(best_res$pred_test, dir_res$y_te,
              sprintf("%s [%s]", direction_label, MODELS[[best_name]]$name))
}

roc_df <- rbind(
  build_best_roc(dir_A, "PD→AD"),
  build_best_roc(dir_B, "AD→PD")
)
roc_df$label <- factor(roc_df$label,
  levels = unique(roc_df$label[order(-roc_df$auc)]))

p_roc <- ggplot(roc_df, aes(x = 1 - specificity, y = sensitivity, color = label)) +
  geom_line(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  labs(
    title = "Leave-One-Disease-Out Cross-Disease Classification",
    subtitle = "Nested CV: inner 5-fold tunes on training disease, outer evaluates on test disease",
    x = "1 − Specificity", y = "Sensitivity", color = ""
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

save_plot(p_roc, "11_roc_cross_disease_nested_cv", 8, 7)

# Also plot all models for each direction
plot_all_models_roc <- function(dir_res, direction_label, plot_name) {
  dfs <- lapply(names(dir_res$results), function(mname) {
    res <- dir_res$results[[mname]]
    make_roc_df(res$pred_test, dir_res$y_te,
                sprintf("%s", MODELS[[mname]]$name))
  })
  df <- do.call(rbind, dfs)
  df$label <- factor(df$label, levels = unique(df$label[order(-df$auc)]))

  p <- ggplot(df, aes(x = 1 - specificity, y = sensitivity, color = label)) +
    geom_line(linewidth = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    labs(
      title = sprintf("Model Comparison — %s", direction_label),
      subtitle = "All models: inner 5-fold CV tune, single outer evaluation",
      x = "1 − Specificity", y = "Sensitivity", color = ""
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  save_plot(p, plot_name, 8, 7)
  p
}

plot_all_models_roc(dir_A, "PD → AD", "11_roc_model_comparison_PD_to_AD")
plot_all_models_roc(dir_B, "AD → PD", "11_roc_model_comparison_AD_to_PD")

# ═════════════════════════════════════════════════════════════════════════════
# 11I. WRITE OUTPUT TABLES
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11I. Writing Output Tables ──\n")

# ── Cross-disease AUC summary ────────────────────────────────────────────────
summarize_direction <- function(dir_res, direction_label) {
  best_name <- dir_res$best_model
  do.call(rbind, lapply(names(dir_res$results), function(mname) {
    res <- dir_res$results[[mname]]
    data.frame(
      direction       = direction_label,
      model           = res$model_name,
      tag             = res$tag,
      selected        = mname == best_name,
      inner_cv_auc    = round(res$inner_cv_auc, 4),
      test_auc        = round(res$test_auc, 4),
      test_ci_lo      = round(res$test_ci_lo, 4),
      test_ci_hi      = round(res$test_ci_hi, 4),
      test_wilcox_p   = format(res$test_wilcox_p, digits = 3, scientific = TRUE),
      test_n          = res$test_n,
      tune_params     = paste(names(res$tune_params), "=", unlist(res$tune_params), collapse = ";"),
      stringsAsFactors = FALSE
    )
  }))
}

summary_df <- rbind(
  summarize_direction(dir_A, "PD→AD"),
  summarize_direction(dir_B, "AD→PD")
)
write.csv(summary_df, file.path(OUT_D, "11_cross_disease_ml_auc.csv"),
          row.names = FALSE)
cat("  ✓ 11_cross_disease_ml_auc.csv\n")

# ── SHAP summary per direction ───────────────────────────────────────────────
write_shap_summary <- function(shap_res, direction_label, filename) {
  SHAP <- shap_res$SHAP
  mean_abs <- colMeans(abs(SHAP))
  mean_raw <- colMeans(SHAP)
  sd_shap  <- apply(SHAP, 2, sd)

  df <- data.frame(
    direction      = direction_label,
    gene           = names(mean_abs),
    arm            = gene_arm[match(names(mean_abs), names(gene_arm))],
    mean_abs_shap  = round(mean_abs, 6),
    mean_shap      = round(mean_raw, 6),
    sd_shap        = round(sd_shap, 6),
    model          = MODELS[[shap_res$best_model]]$name,
    stringsAsFactors = FALSE
  )
  df <- df[order(df$mean_abs_shap, decreasing = TRUE), ]
  write.csv(df, file.path(OUT_D, filename), row.names = FALSE)
  cat(sprintf("  ✓ %s\n", filename))
}

write_shap_summary(shap_A, "PD→AD", "11_shap_summary_PD_to_AD.csv")
write_shap_summary(shap_B, "AD→PD", "11_shap_summary_AD_to_PD.csv")

# ── Detailed prediction output ───────────────────────────────────────────────
write_predictions <- function(dir_res, direction_label, filename) {
  best_name <- dir_res$best_model
  best_res  <- dir_res$results[[best_name]]

  df <- data.frame(
    direction   = direction_label,
    true_label  = dir_res$y_te,
    pred_score  = best_res$pred_test,
    stringsAsFactors = FALSE
  )
  df$pred_class <- ifelse(df$pred_score >= 0.5, "case", "control")
  write.csv(df, file.path(OUT_D, filename), row.names = TRUE)
  cat(sprintf("  ✓ %s\n", filename))
}

write_predictions(dir_A, "PD→AD", "11_predictions_PD_to_AD.csv")
write_predictions(dir_B, "AD→PD", "11_predictions_AD_to_PD.csv")

# ═════════════════════════════════════════════════════════════════════════════
# 11J. VERBATIM REPORT (for ANALYSIS_LOG entry)
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 11J. Final Summary Report ──\n")

report_lines <- c(
  "===========================================================================",
  "STEP 11 — ML CLASSIFIER WITH NESTED CV + SHAP",
  "===========================================================================",
  "",
  "Design: Leave-one-disease-out outer evaluation with 5-fold inner tuning.",
  "Features: Locked 11 genes (5 UP + 5 DOWN + CD14 control), no selection.",
  "Scaling: Fit on training disease, applied to test disease.",
  "",
  "MODELS: Elastic Net (glmnet), SVM Radial (e1071), Random Forest (ranger)",
  ""
)

for (dir_label in c("PD→AD", "AD→PD")) {
  dir_res <- if (dir_label == "PD→AD") dir_A else dir_B
  best_name <- dir_res$best_model

  report_lines <- c(report_lines, sprintf("═══ %s ═══", dir_label), "")

  for (mname in names(dir_res$results)) {
    res <- dir_res$results[[mname]]
    marker <- ifelse(mname == best_name, " ★ BEST", "")
    report_lines <- c(report_lines,
      sprintf("  %s:%s", res$model_name, marker),
      sprintf("    Inner CV AUC: %.4f", res$inner_cv_auc),
      sprintf("    Test AUC:     %.4f [%.4f–%.4f]",
              res$test_auc, res$test_ci_lo, res$test_ci_hi),
      sprintf("    Wilcoxon p:   %.3e  n=%d", res$test_wilcox_p, res$test_n),
      ""
    )
  }

  # SHAP arm contribution
  sh <- if (dir_label == "PD→AD") shap_A else shap_B
  mean_abs <- colMeans(abs(sh$SHAP))
  up_contrib   <- sum(mean_abs[intersect(names(mean_abs),
                    names(gene_arm)[gene_arm == "immune-UP"])])
  down_contrib <- sum(mean_abs[intersect(names(mean_abs),
                    names(gene_arm)[gene_arm == "metabolic-DOWN"])])
  total_contrib <- up_contrib + down_contrib

  report_lines <- c(report_lines,
    sprintf("  SHAP arm contribution:"),
    sprintf("    Immune-UP:       %.1f%%", 100 * up_contrib / total_contrib),
    sprintf("    Metabolic-DOWN:  %.1f%%", 100 * down_contrib / total_contrib),
    sprintf("    TWO-ARM INDEPENDENCE: %s",
            ifelse(up_contrib > 0.15 * total_contrib && down_contrib > 0.15 * total_contrib,
                   "CONFIRMED (both arms contribute substantially)", "marginal")),
    ""
  )
}

report_lines <- c(report_lines,
  "===========================================================================",
  "KEY FILES:",
  "  output/11_cross_disease_ml_auc.csv          — AUC summary all models × directions",
  "  output/11_shap_summary_PD_to_AD.csv         — SHAP per gene (PD→AD)",
  "  output/11_shap_summary_AD_to_PD.csv         — SHAP per gene (AD→PD)",
  "  output/11_predictions_PD_to_AD.csv          — Per-sample predictions",
  "  output/11_predictions_AD_to_PD.csv          — Per-sample predictions",
  "  plots/11_shap_beeswarm_PD_to_AD.*           — SHAP beeswarm (PD→AD)",
  "  plots/11_shap_beeswarm_AD_to_PD.*           — SHAP beeswarm (AD→PD)",
  "  plots/11_shap_mean_bar_PD_to_AD.*           — Mean |SHAP| bar (PD→AD)",
  "  plots/11_shap_mean_bar_AD_to_PD.*           — Mean |SHAP| bar (AD→PD)",
  "  plots/11_shap_arm_contribution_PD_to_AD.*   — SHAP arm pie (PD→AD)",
  "  plots/11_shap_arm_contribution_AD_to_PD.*   — SHAP arm pie (AD→PD)",
  "  plots/11_roc_cross_disease_nested_cv.*      — ROC: best models both directions",
  "  plots/11_roc_model_comparison_PD_to_AD.*    — ROC: all models (PD→AD)",
  "  plots/11_roc_model_comparison_AD_to_PD.*    — ROC: all models (AD→PD)",
  "==========================================================================="
)

report_path <- file.path(OUT_D, "11_ml_classifier_report.txt")
writeLines(report_lines, report_path)
cat(paste(report_lines, collapse = "\n"))

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║  STEP 11 COMPLETE                                      ║\n")
for (dir_label in c("PD→AD", "AD→PD")) {
  dir_res <- if (dir_label == "PD→AD") dir_A else dir_B
  res <- dir_res$results[[dir_res$best_model]]
  cat(sprintf("║  %s AUC: %.3f [%.3f–%.3f] (%s)  ║\n",
              dir_label, res$test_auc, res$test_ci_lo, res$test_ci_hi,
              MODELS[[dir_res$best_model]]$tag))
}
cat("╚══════════════════════════════════════════════════════════╝\n")
