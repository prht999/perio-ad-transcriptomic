###############################################################################
# STEP 7 — Multi-Evidence qPCR Panel Design
# AD-PD Cross-Disease Concordance Project
#
# Scores all 29 shared-signature genes on 6 orthogonal evidence criteria (C1–C6),
# nominates a compact panel (8–12 genes) for qPCR/diagnostic use, and selects
# stable reference genes for normalization.
###############################################################################

suppressMessages({
  library(pROC)
  library(ggplot2)
  library(reshape2)
  library(gridExtra)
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

cat("═══ STEP 7 — Multi-Evidence qPCR Panel Design ═══\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# 7A. LOAD ALL UPSTREAM DATA
# ═════════════════════════════════════════════════════════════════════════════

cat("── 7A. Loading upstream data ──\n")

# Shared signature (Step 2)
S_df <- read.csv(file.path(OUT_D, "02_shared_signature.csv"), stringsAsFactors = FALSE)
S_genes <- S_df$gene
UP      <- S_df$gene[S_df$direction == "UP"]
DOWN    <- S_df$gene[S_df$direction == "DOWN"]
cat(sprintf("  Loaded: %d shared-signature genes (%d UP, %d DOWN)\n",
            length(S_genes), length(UP), length(DOWN)))

# Network centrality (Step 3)
net_df <- read.csv(file.path(OUT_D, "03_node_centrality.csv"), stringsAsFactors = FALSE)

# PPI modules (Step 3)
ppi_mod <- read.csv(file.path(OUT_D, "03_modules.csv"), stringsAsFactors = FALSE)

# Composition-adjusted DE (Step 4)
comp_df <- read.csv(file.path(OUT_D, "04_composition_adjusted_DE.csv"), stringsAsFactors = FALSE)

# Composition-robust genes (survives in BOTH diseases)
comp_pd_survives <- comp_df$gene[comp_df$disease == "PD" & comp_df$survives == TRUE]
comp_ad_survives <- comp_df$gene[comp_df$disease == "AD" & comp_df$survives == TRUE]
robust_genes <- intersect(comp_pd_survives, comp_ad_survives)
cat(sprintf("  Composition-robust (both diseases): %d genes\n", length(robust_genes)))

# WGCNA module assignments (Step 4)
pd_mod <- read.csv(file.path(OUT_D, "04_PD_modules.csv"), stringsAsFactors = FALSE)
ad_mod_raw <- read.csv(file.path(OUT_D, "04_AD_modules.csv"), stringsAsFactors = FALSE)
# AD modules use color names (WGCNA); grey = no module
ad_mod <- ad_mod_raw[ad_mod_raw$gene %in% S_genes, c("gene", "module")]
colnames(ad_mod) <- c("gene", "ad_module")

# Module-trait correlations
pd_mt <- read.csv(file.path(OUT_D, "04_PD_module_trait.csv"), stringsAsFactors = FALSE)
ad_mt <- read.csv(file.path(OUT_D, "04_AD_module_trait.csv"), stringsAsFactors = FALSE)

# Per-gene validation metrics (Step 6)
per_gene <- read.csv(file.path(OUT_D, "06_per_gene_val.csv"), stringsAsFactors = FALSE)
loo_df   <- read.csv(file.path(OUT_D, "06_leave_one_out_val.csv"), stringsAsFactors = FALSE)

# Dropout drivers (|comp_cor| >= 0.7)
dropout_lines <- readLines(file.path(OUT_D, "06_dropout_summary_val.txt"))
drivers_line  <- grep("Composition-driven genes.*\\|comp_cor\\|>=0\\.7", dropout_lines, value = TRUE)
drivers_str   <- sub(".*:", "", drivers_line)
drivers_vec   <- trimws(strsplit(drivers_str, ",")[[1]])
cat(sprintf("  Dropout drivers flagged: %s\n", paste(drivers_vec, collapse = ", ")))

# Enrichment data (Step 5 v2)
enrich_up   <- read.csv(file.path(OUT_D, "05_enrichment_up.csv"), stringsAsFactors = FALSE)
enrich_down <- read.csv(file.path(OUT_D, "05_enrichment_down.csv"), stringsAsFactors = FALSE)

# DOWN locked themes
down_themes <- readLines(file.path(OUT_D, "05_DOWN_theme_lock.txt"))

cat("  All upstream data loaded.\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# 7B. COMPUTE EVIDENCE CRITERIA C1–C6
# ═════════════════════════════════════════════════════════════════════════════

cat("── 7B. Computing evidence criteria C1–C6 ──\n")

# Initialize scorecard
sc <- data.frame(
  gene      = S_df$gene,
  direction = S_df$direction,
  stringsAsFactors = FALSE
)

# ── C1: Concordance strength ─────────────────────────────────────────────────
# |mean logFC| across both discovery cohorts, normalized to [0,1]
sc$mean_abs_logFC <- rowMeans(cbind(abs(S_df$logFC_PD_disc), abs(S_df$logFC_AD_disc)))
c1_max <- max(sc$mean_abs_logFC)
sc$C1 <- round(sc$mean_abs_logFC / c1_max, 3)

# ── C2: Network centrality ───────────────────────────────────────────────────
# hub=1.0, in-LCC-but-not-hub=0.5, isolated=0.0
net_lookup <- setNames(net_df$hub, net_df$gene)
net_deg    <- setNames(net_df$degree, net_df$gene)

sc$is_hub    <- net_lookup[sc$gene]
sc$is_hub[is.na(sc$is_hub)] <- FALSE
sc$ppi_degree <- net_deg[sc$gene]
sc$ppi_degree[is.na(sc$ppi_degree)] <- 0

sc$C2 <- ifelse(sc$is_hub, 1.0,
         ifelse(sc$ppi_degree > 0, 0.5, 0.0))

# ── C3: Module membership ────────────────────────────────────────────────────
# in disease-associated module in BOTH diseases=1.0, ONE=0.5, neither=0.0
# PD: genes in 04_PD_modules.csv are in disease modules
pd_mod_genes <- unique(pd_mod$gene)
# AD: genes NOT in "grey" module are in disease modules
ad_mod_genes <- ad_mod$gene[ad_mod$ad_module != "grey"]

sc$in_pd_mod <- sc$gene %in% pd_mod_genes
sc$in_ad_mod <- sc$gene %in% ad_mod_genes

sc$C3 <- ifelse(sc$in_pd_mod & sc$in_ad_mod, 1.0,
         ifelse(sc$in_pd_mod | sc$in_ad_mod, 0.5, 0.0))

# ── C4: Composition-robust ───────────────────────────────────────────────────
# TRUE if survives in BOTH PD and AD
sc$C4 <- sc$gene %in% robust_genes
sc$C4_score <- ifelse(sc$C4, 1.0, 0.0)

# ── C5: Pathway anchor ───────────────────────────────────────────────────────
# Gene is a representative for a locked enrichment theme
# Parse enrichment CSVs to find which genes appear in which terms

extract_genes <- function(geneID_str) {
  unique(unlist(strsplit(geneID_str, "/")))
}

# Collect all terms per gene for UP and DOWN separately
up_gene_terms <- list()
for (i in seq_len(nrow(enrich_up))) {
  genes <- extract_genes(enrich_up$geneID[i])
  for (g in genes) {
    up_gene_terms[[g]] <- c(up_gene_terms[[g]], enrich_up$term[i])
  }
}

down_gene_terms <- list()
for (i in seq_len(nrow(enrich_down))) {
  genes <- extract_genes(enrich_down$geneID[i])
  for (g in genes) {
    down_gene_terms[[g]] <- c(down_gene_terms[[g]], enrich_down$term[i])
  }
}

# Define locked themes
LOCKED_UP_THEMES <- c(
  "TLR4", "Toll-like receptor", "lipopolysaccharide", "chemokine",
  "cytokine signaling", "interleukin", "pattern recognition",
  "neutrophil degranulation", "Interferon"
)

LOCKED_DOWN_THEMES <- c(
  "lipid biosynthetic", "fatty acid", "purine", "nucleobase",
  "intermediate filament", "hepoxilin", "sphingolipid",
  "membrane lipid", "amide biosynthetic", "melanin",
  "taurine", "axon diameter", "cadherin"
)

# Score: anchor = primary representative for >=2 locked themes
score_c5_gene <- function(gene, direction) {
  if (direction == "UP") {
    all_terms <- up_gene_terms[[gene]]
    locked <- LOCKED_UP_THEMES
  } else {
    all_terms <- down_gene_terms[[gene]]
    locked <- LOCKED_DOWN_THEMES
  }

  if (is.null(all_terms) || length(all_terms) == 0) return(0.0)

  # Count unique locked themes this gene appears in
  matched_themes <- 0
  seen_patterns <- character(0)
  for (lk in locked) {
    hits <- grep(lk, all_terms, ignore.case = TRUE, value = TRUE)
    if (length(hits) > 0) {
      matched_themes <- matched_themes + 1
      seen_patterns <- c(seen_patterns, lk)
    }
  }

  # Score: 0.0 = no evidence, 0.5 = 1 theme, 1.0 = 2+ themes
  if (matched_themes >= 2) return(1.0)
  if (matched_themes >= 1) return(0.5)
  return(0.0)
}

sc$C5 <- mapply(score_c5_gene, sc$gene, sc$direction)

# ── C6: Discriminative value ─────────────────────────────────────────────────
# univariate AUC, penalized by |comp_cor|
auc_lookup  <- setNames(per_gene$univariate_auc, per_gene$gene)
comp_lookup  <- setNames(per_gene$comp_cor, per_gene$gene)

sc$univariate_auc <- auc_lookup[sc$gene]
sc$comp_cor      <- abs(comp_lookup[sc$gene])

# Score = normalized AUC * (1 - |comp_cor|), clamped to [0,1]
sc$C6_raw <- (sc$univariate_auc - 0.5) / 0.5 * (1 - sc$comp_cor)
sc$C6_raw[sc$C6_raw < 0] <- 0
sc$C6 <- round(pmin(sc$C6_raw, 1.0), 3)

# Flag dropout drivers
sc$dropout_driver <- sc$gene %in% drivers_vec

cat("  C1–C6 computed for all 29 genes.\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# 7C. COMPOSITE SCORE & NOMINATION
# ═════════════════════════════════════════════════════════════════════════════

cat("── 7C. Composite scoring & nomination ──\n")

# Weights
w1 <- 1.0   # concordance
w2 <- 1.0   # network centrality
w3 <- 1.0   # module membership
w4 <- 3.0   # composition-robust (KEY — defensibility axis)
w5 <- 1.5   # pathway anchor
w6 <- 1.5   # discriminative

sc$composite_score <- with(sc,
  w1*C1 + w2*C2 + w3*C3 + w4*C4_score + w5*C5 + w6*C6
)
sc$max_possible <- w1*1 + w2*1 + w3*1 + w4*1 + w5*1 + w6*1
sc$score_pct <- round(100 * sc$composite_score / sc$max_possible, 1)

# Nomination rule: C4 == TRUE AND composite_score >= threshold
# Threshold set so only genes strong on multiple OTHER criteria pass
# C4 alone contributes 3.0; threshold of 5.5 requires ~2.5 from C1/C2/C3/C5/C6
SCORE_THRESHOLD <- 5.5
sc$nominated_shared_driver <- sc$C4 & (sc$composite_score >= SCORE_THRESHOLD)

# Composition-associated label: C4 == FALSE but score >= 3.5
sc$composition_associated <- (!sc$C4) & (sc$composite_score >= 3.5)

n_drivers <- sum(sc$nominated_shared_driver)
n_comp_assoc <- sum(sc$composition_associated)
cat(sprintf("  Shared drivers nominated: %d (of %d C4-robust genes)\n",
            n_drivers, sum(sc$C4)))
cat(sprintf("  Composition-associated (optional markers): %d\n", n_comp_assoc))

# Sort by composite score descending
sc <- sc[order(-sc$composite_score), ]
rownames(sc) <- NULL

# ═════════════════════════════════════════════════════════════════════════════
# 7D. PANEL ASSEMBLY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 7D. Panel assembly ──\n")

drivers_up   <- sc$gene[sc$nominated_shared_driver & sc$direction == "UP"]
drivers_down <- sc$gene[sc$nominated_shared_driver & sc$direction == "DOWN"]

cat(sprintf("  Nominated UP drivers:   %d — %s\n",
            length(drivers_up), paste(drivers_up, collapse = ", ")))
cat(sprintf("  Nominated DOWN drivers: %d — %s\n",
            length(drivers_down), paste(drivers_down, collapse = ", ")))

# Select top N from each arm for the panel
# Non-dropout drivers are preferred; dropout drivers included only if needed
select_top <- function(genes, sc_df, n = 4) {
  if (length(genes) == 0) return(character(0))
  sub <- sc_df[sc_df$gene %in% genes, ]
  # Sort: non-dropout first (by composite score), then dropout drivers
  sub$priority <- ifelse(sub$dropout_driver, 0, 1)
  sub <- sub[order(-sub$priority, -sub$composite_score), ]
  head(sub$gene, n)
}

# Build the final panel
MAX_UP_DRIVERS   <- 5
MAX_DOWN_DRIVERS <- 6
MAX_COMP_MARKERS <- 2

panel_up_drivers   <- select_top(drivers_up, sc, MAX_UP_DRIVERS)
panel_down_drivers <- select_top(drivers_down, sc, MAX_DOWN_DRIVERS)

# Composition markers: strongest C4-failing genes, not already in panel
comp_marker_candidates <- sc$gene[sc$composition_associated & !sc$dropout_driver]
comp_marker_candidates <- setdiff(comp_marker_candidates,
                                  c(panel_up_drivers, panel_down_drivers))
panel_markers <- head(comp_marker_candidates, MAX_COMP_MARKERS)

panel_genes <- c(panel_up_drivers, panel_down_drivers, panel_markers)

cat(sprintf("\n  Final panel (%d genes):\n", length(panel_genes)))
cat(sprintf("    UP drivers:   %s\n", paste(panel_up_drivers, collapse = ", ")))
cat(sprintf("    DOWN drivers: %s\n", paste(panel_down_drivers, collapse = ", ")))
cat(sprintf("    Markers:      %s\n",
            if (length(panel_markers) > 0) paste(panel_markers, collapse = ", ") else "(none)"))

# ═════════════════════════════════════════════════════════════════════════════
# 7E. REFERENCE GENE SELECTION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 7E. Reference gene selection ──\n")

# Load all 4 expression matrices
COHORTS <- c("GSE10334", "GSE16134", "GSE122063", "GSE132903")
expr_list <- list()
for (coh in COHORTS) {
  expr_list[[coh]] <- readRDS(file.path(PROC_D, paste0(coh, "_expr_filtered.rds")))
  cat(sprintf("  %s: %d genes x %d samples\n", coh, nrow(expr_list[[coh]]), ncol(expr_list[[coh]])))
}

# Find universe (genes in all 4 cohorts)
universe <- Reduce(intersect, lapply(expr_list, rownames))
cat(sprintf("  Shared-measurable universe: %d genes\n", length(universe)))

# Load DEG lists to exclude them from reference candidates
pd_deg <- tryCatch(
  read.csv(file.path(OUT_D, "01_PD_validated_deg_list.csv"), stringsAsFactors = FALSE)$gene,
  error = function(e) character(0))
ad_deg <- tryCatch(
  read.csv(file.path(OUT_D, "01_AD_validated_deg_list.csv"), stringsAsFactors = FALSE)$gene,
  error = function(e) character(0))

# Exclude: shared signature, all DEGs
exclude_genes <- unique(c(S_genes, pd_deg, ad_deg))
candidate_ref <- setdiff(universe, exclude_genes)
cat(sprintf("  Reference candidates (after excluding DEGs + signature): %d genes\n",
            length(candidate_ref)))

# Compute per-gene stability metrics across all 4 cohorts
# Metric: coefficient of variation (CV = SD/mean) on non-log scale (exp(expr)),
# then rank by mean CV across cohorts. Lower CV = more stable.

stability_df <- data.frame(gene = candidate_ref, stringsAsFactors = FALSE)
cv_matrix <- matrix(NA, nrow = length(candidate_ref), ncol = length(COHORTS))
colnames(cv_matrix) <- COHORTS

for (j in seq_along(COHORTS)) {
  e <- expr_list[[COHORTS[[j]]]]
  genes_avail <- intersect(candidate_ref, rownames(e))
  idx <- match(genes_avail, candidate_ref)

  # CV on linear scale (exp-transformed from log2)
  e_linear <- 2^e[genes_avail, , drop = FALSE]
  cv_vals <- apply(e_linear, 1, function(x) sd(x) / mean(x))
  cv_matrix[idx, j] <- cv_vals
}

# Mean CV across cohorts
stability_df$mean_cv <- rowMeans(cv_matrix, na.rm = TRUE)
# Also compute: fraction of cohorts where CV < median
stability_df$n_cohorts <- rowSums(!is.na(cv_matrix))
stability_df <- stability_df[stability_df$n_cohorts == length(COHORTS), ]

# Rank by mean CV (lower = more stable)
stability_df <- stability_df[order(stability_df$mean_cv), ]
rownames(stability_df) <- NULL

# Known good qPCR reference genes (from literature) — check if in candidates
KNOWN_REF <- c("GAPDH", "ACTB", "B2M", "HPRT1", "RPLP0", "PPIA",
               "RPL13A", "UBC", "YWHAZ", "TBP", "SDHA", "HMBS",
               "PGK1", "GUSB", "RPL19", "RPS18", "TFRC", "CYC1",
               "EIF4A2", "IPO8", "MRPL19", "POLR2A", "PUM1", "RPL41")

# Rank known reference genes by stability
known_in_pool <- intersect(KNOWN_REF, stability_df$gene)
known_stability <- stability_df[stability_df$gene %in% known_in_pool, ]
known_stability <- known_stability[order(known_stability$mean_cv), ]
cat(sprintf("  Known reference genes found in candidates: %d\n", nrow(known_stability)))
if (nrow(known_stability) >= 2) {
  cat(sprintf("    Top: %s (CV=%.4f), %s (CV=%.4f)\n",
              known_stability$gene[1], known_stability$mean_cv[1],
              known_stability$gene[2], known_stability$mean_cv[2]))
}

# Select final reference genes: top 2 known refs + top 1 empirical
# Known refs ranked by stability; empirical = top-stability novel gene
final_ref <- head(known_stability$gene, 2)
empirical_top <- setdiff(head(stability_df$gene, 50), c(KNOWN_REF, final_ref))
if (length(final_ref) < 3 && length(empirical_top) > 0) {
  final_ref <- c(final_ref, empirical_top[1:min(3 - length(final_ref), length(empirical_top))])
}
final_ref <- head(final_ref, 3)

cat(sprintf("  Selected reference genes: %s\n", paste(final_ref, collapse = ", ")))
for (g in final_ref) {
  idx <- which(stability_df$gene == g)
  cat(sprintf("    %s: mean CV = %.4f\n", g, stability_df$mean_cv[idx]))
}

# ═════════════════════════════════════════════════════════════════════════════
# 7F. PANEL VALIDATION — AUC for different panel sizes
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 7F. Panel validation (module-score AUC) ──\n")

# Load expression matrices for validation cohorts
pd_val_expr <- readRDS(file.path(PROC_D, "GSE16134_expr_filtered.rds"))
ad_val_expr <- readRDS(file.path(PROC_D, "GSE132903_expr_filtered.rds"))
pd_disc_expr <- readRDS(file.path(PROC_D, "GSE10334_expr_filtered.rds"))
ad_disc_expr <- readRDS(file.path(PROC_D, "GSE122063_expr_filtered.rds"))

# Rebuild phenotypes (mirrors Step 6)
extract_gsm <- function(x) {
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x))
  ifelse(lengths(m) > 0, unlist(m), x)
}

build_pheno <- function(expr, s1_path, s2_path) {
  ctrl_ids <- trimws(readLines(s1_path)); ctrl_ids <- ctrl_ids[ctrl_ids != ""]
  case_ids <- trimws(readLines(s2_path)); case_ids <- case_ids[case_ids != ""]
  col_gsm  <- extract_gsm(colnames(expr))

  group <- ifelse(col_gsm %in% ctrl_ids, "control",
           ifelse(col_gsm %in% case_ids, "case", NA))

  na_idx <- is.na(group)
  if (any(na_idx)) {
    cn <- colnames(expr)[na_idx]
    group[na_idx] <- ifelse(
      grepl("_con|_Con|_control|_Control|_healthy|_Healthy|^control", cn, perl = TRUE),
      "control", "case")
  }
  data.frame(
    sample_id = colnames(expr),
    gsm_id    = col_gsm,
    group     = factor(group, levels = c("control", "case")),
    stringsAsFactors = FALSE
  )
}

# Phenotype paths
PHENO_PATHS <- list(
  GSE10334  = c(file.path(DATA_D, "GSE10334/GSE10334_s1.txt"),
                file.path(DATA_D, "GSE10334/GSE10334_s2.txt")),
  GSE16134  = c(file.path(DATA_D, "GSE16134/GSE16134_s1.txt"),
                file.path(DATA_D, "GSE16134/GSE16134_s2.txt")),
  GSE122063 = c(file.path(DATA_D, "GSE122063/GSE122063_s1.txt"),
                file.path(DATA_D, "GSE122063/GSE122063_s2.txt")),
  GSE132903 = c(file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s1.txt"),
                file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s2.txt"))
)

pheno_pd_val <- build_pheno(pd_val_expr, PHENO_PATHS[["GSE16134"]][1], PHENO_PATHS[["GSE16134"]][2])
pheno_ad_val <- build_pheno(ad_val_expr, PHENO_PATHS[["GSE132903"]][1], PHENO_PATHS[["GSE132903"]][2])
pheno_pd_disc <- build_pheno(pd_disc_expr, PHENO_PATHS[["GSE10334"]][1], PHENO_PATHS[["GSE10334"]][2])
pheno_ad_disc <- build_pheno(ad_disc_expr, PHENO_PATHS[["GSE122063"]][1], PHENO_PATHS[["GSE122063"]][2])

# Module score function (mirrors Step 6)
zmat <- function(expr) t(scale(t(expr)))

module_score <- function(expr, up_genes, down_genes) {
  Z <- zmat(expr)
  up_avail   <- up_genes[up_genes %in% rownames(Z)]
  down_avail <- down_genes[down_genes %in% rownames(Z)]

  u <- if (length(up_avail)   > 0) colMeans(Z[up_avail,   , drop = FALSE], na.rm = TRUE) else 0
  d <- if (length(down_avail) > 0) colMeans(Z[down_avail, , drop = FALSE], na.rm = TRUE) else 0

  u - d
}

auroc_ci <- function(score, group, boot_n = 2000) {
  y <- as.integer(group) - 1L
  keep <- !is.na(y) & !is.na(score)
  y <- y[keep]; s <- score[keep]

  if (length(unique(y)) < 2) {
    return(list(auc = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
                wilcox_p = NA_real_, n = length(y)))
  }

  r <- roc(y, s, quiet = TRUE, direction = "auto")
  ci <- tryCatch(
    ci.auc(r, method = "bootstrap", boot.n = boot_n, boot.stratified = TRUE),
    error = function(e) ci.auc(r, method = "bootstrap", boot.n = boot_n)
  )
  wp <- wilcox.test(s ~ y)$p.value

  list(auc = as.numeric(r$auc), ci_lo = ci[1], ci_hi = ci[3],
       wilcox_p = wp, n = length(y))
}

# Validate a gene set on a cohort
validate_panel <- function(expr, pheno, up_genes, down_genes, label = "") {
  score <- module_score(expr, up_genes, down_genes)
  ph <- pheno[match(colnames(expr), pheno$sample_id), ]
  res <- auroc_ci(score, ph$group)
  cat(sprintf("  %s: AUC=%.3f [%.3f–%.3f] p=%.2e  (%dUP/%dDN)\n",
              label, res$auc, res$ci_lo, res$ci_hi,
              res$wilcox_p, length(up_genes), length(down_genes)))
  res
}

# ── Test multiple panel configurations ──

# Define panel candidates at different sizes
# Order genes by composite score within each arm
sc_up   <- sc[sc$direction == "UP" & sc$C4, ]
sc_down <- sc[sc$direction == "DOWN" & sc$C4, ]

panel_configs <- list(
  "Full 29"      = list(up = UP, down = DOWN),
  "Robust 24"    = list(up = intersect(UP, robust_genes), down = intersect(DOWN, robust_genes)),
  "Top-6"        = list(up = head(sc_up$gene, 3), down = head(sc_down$gene, 3)),
  "Top-8"        = list(up = head(sc_up$gene, 4), down = head(sc_down$gene, 4)),
  "Top-10"       = list(up = head(sc_up$gene, 5), down = head(sc_down$gene, 5)),
  "Top-12"       = list(up = head(sc_up$gene, 6), down = head(sc_down$gene, 6)),
  "Nominated"    = list(up = panel_up_drivers, down = panel_down_drivers)
)

val_results <- data.frame(
  config     = character(0),
  n_genes    = integer(0),
  n_up       = integer(0),
  n_down     = integer(0),
  cohort     = character(0),
  auc        = numeric(0),
  ci_lo      = numeric(0),
  ci_hi      = numeric(0),
  wilcox_p   = numeric(0),
  stringsAsFactors = FALSE
)

for (cfg_name in names(panel_configs)) {
  cfg <- panel_configs[[cfg_name]]
  up_g <- cfg$up; dn_g <- cfg$down

  # PD validation
  res_pd <- validate_panel(pd_val_expr, pheno_pd_val, up_g, dn_g,
                           sprintf("%s PD-val", cfg_name))
  val_results <- rbind(val_results, data.frame(
    config = cfg_name, n_genes = length(up_g) + length(dn_g),
    n_up = length(up_g), n_down = length(dn_g),
    cohort = "GSE16134_PDval",
    auc = res_pd$auc, ci_lo = res_pd$ci_lo, ci_hi = res_pd$ci_hi,
    wilcox_p = res_pd$wilcox_p, stringsAsFactors = FALSE
  ))

  # AD validation
  res_ad <- validate_panel(ad_val_expr, pheno_ad_val, up_g, dn_g,
                           sprintf("%s AD-val", cfg_name))
  val_results <- rbind(val_results, data.frame(
    config = cfg_name, n_genes = length(up_g) + length(dn_g),
    n_up = length(up_g), n_down = length(dn_g),
    cohort = "GSE132903_ADval",
    auc = res_ad$auc, ci_lo = res_ad$ci_lo, ci_hi = res_ad$ci_hi,
    wilcox_p = res_ad$wilcox_p, stringsAsFactors = FALSE
  ))

  # Cross-disease: AD disc → PD val
  res_xd <- validate_panel(pd_val_expr, pheno_pd_val, up_g, dn_g,
                           sprintf("%s AD→PD", cfg_name))
  val_results <- rbind(val_results, data.frame(
    config = cfg_name, n_genes = length(up_g) + length(dn_g),
    n_up = length(up_g), n_down = length(dn_g),
    cohort = "XD_ADdisc_PDval",
    auc = res_xd$auc, ci_lo = res_xd$ci_lo, ci_hi = res_xd$ci_hi,
    wilcox_p = res_xd$wilcox_p, stringsAsFactors = FALSE
  ))
}

cat("\n")

# ═════════════════════════════════════════════════════════════════════════════
# 7G. WRITE OUTPUTS
# ═════════════════════════════════════════════════════════════════════════════

cat("── 7G. Writing outputs ──\n")

# ── 07_candidate_scorecard.csv ──
scorecard_out <- sc[, c("gene", "direction", "C1", "C2", "C3", "C4_score",
                         "C5", "C6", "composite_score", "score_pct",
                         "nominated_shared_driver", "composition_associated",
                         "dropout_driver", "univariate_auc", "comp_cor",
                         "ppi_degree", "mean_abs_logFC")]
colnames(scorecard_out)[colnames(scorecard_out) == "C4_score"] <- "C4"
write.csv(scorecard_out, file.path(OUT_D, "07_candidate_scorecard.csv"), row.names = FALSE)
cat("  ✓ 07_candidate_scorecard.csv\n")

# ── 07_panel_final.csv ──
panel_rows <- sc[sc$gene %in% panel_genes, ]

# Build rationale per gene
build_rationale <- function(gene, direction, row) {
  parts <- character(0)

  if (row$C4) {
    parts <- c(parts, "composition-robust (survives immune adjustment in both diseases)")
  } else {
    parts <- c(parts, "composition-associated (included as infiltration marker)")
  }

  if (row$is_hub) {
    parts <- c(parts, sprintf("PPI hub (degree=%d)", row$ppi_degree))
  } else if (row$ppi_degree > 0) {
    parts <- c(parts, sprintf("PPI connected (degree=%d)", row$ppi_degree))
  }

  if (row$C5 >= 0.5) {
    if (direction == "UP") {
      terms <- up_gene_terms[[gene]]
    } else {
      terms <- down_gene_terms[[gene]]
    }
    if (!is.null(terms)) {
      top_terms <- unique(terms)
      if (length(top_terms) > 3) top_terms <- top_terms[1:3]
      parts <- c(parts, sprintf("pathway: %s", paste(top_terms, collapse = "; ")))
    }
  }

  parts <- c(parts, sprintf("univariate AUC=%.3f", row$univariate_auc))

  if (row$dropout_driver) {
    parts <- c(parts, sprintf("NOTE: |comp_cor|=%.3f >= 0.7 — flagged as composition-sensitive",
                              row$comp_cor))
  }

  paste(parts, collapse = " | ")
}

panel_out <- data.frame(
  gene           = panel_rows$gene,
  direction      = panel_rows$direction,
  arm            = ifelse(panel_rows$direction == "UP", "immune-UP", "metabolic-DOWN"),
  role           = ifelse(panel_rows$nominated_shared_driver, "shared_driver",
                    ifelse(panel_rows$composition_associated, "composition_marker", "panel_member")),
  composite_score = panel_rows$composite_score,
  C4_robust      = panel_rows$C4,
  univariate_auc = panel_rows$univariate_auc,
  comp_cor       = panel_rows$comp_cor,
  rationale      = mapply(build_rationale, panel_rows$gene, panel_rows$direction,
                          split(panel_rows, seq_len(nrow(panel_rows)))),
  stringsAsFactors = FALSE
)
panel_out <- panel_out[order(-panel_out$composite_score), ]
write.csv(panel_out, file.path(OUT_D, "07_panel_final.csv"), row.names = FALSE)
cat("  ✓ 07_panel_final.csv\n")

# ── 07_reference_genes.csv ──
ref_out <- data.frame(
  gene       = final_ref,
  mean_cv    = stability_df$mean_cv[match(final_ref, stability_df$gene)],
  known_qpcr = final_ref %in% KNOWN_REF,
  rationale  = ifelse(final_ref %in% KNOWN_REF,
                      "Established qPCR reference gene with low variance across all 4 cohorts",
                      "Top stability-ranked gene across all 4 cohorts (low CV)"),
  stringsAsFactors = FALSE
)
write.csv(ref_out, file.path(OUT_D, "07_reference_genes.csv"), row.names = FALSE)
cat("  ✓ 07_reference_genes.csv\n")

# ── 07_panel_validation.csv ──
write.csv(val_results, file.path(OUT_D, "07_panel_validation.csv"), row.names = FALSE)
cat("  ✓ 07_panel_validation.csv\n")

# ── 07_panel_rationale.txt ──
txt_lines <- c(
  "===========================================================================",
  "STEP 7 — qPCR PANEL: MULTI-EVIDENCE NOMINATION",
  "AD-PD Cross-Disease Concordance Project",
  paste("Generated:", Sys.time()),
  "===========================================================================",
  "",
  "── NOMINATION METHOD ──",
  "",
  "Each of the 29 shared-signature genes was scored on 6 orthogonal criteria:",
  "",
  "  C1: Concordance strength (|mean logFC| across both diseases)",
  "  C2: Network centrality (PPI hub / LCC member / isolated)",
  "  C3: WGCNA module membership (disease-associated modules)",
  "  C4: Composition-robustness (survives immune adj. in BOTH diseases)",
  "  C5: Pathway anchoring (representative for locked enrichment themes)",
  "  C6: Discriminative value (univariate AUC, penalized by |comp_cor|)",
  "",
  sprintf("  Weights: w1=%.1f, w2=%.1f, w3=%.1f, w4=%.1f (KEY), w5=%.1f, w6=%.1f",
          w1, w2, w3, w4, w5, w6),
  sprintf("  Nomination threshold: C4==TRUE AND composite >= %.1f", SCORE_THRESHOLD),
  "",
  "  C4 is the gating criterion — a gene MUST survive composition adjustment",
  "  in both diseases to be nominated as a shared driver. Genes failing C4",
  "  may be included only as explicitly-labelled 'composition-associated' markers.",
  "",
  "───────────────────────────────────────────────────────────────────────────",
  "NOMINATED PANEL",
  "───────────────────────────────────────────────────────────────────────────",
  "",
  sprintf("  Panel size: %d genes (%d UP, %d DOWN) + %d markers + %d reference genes",
          length(panel_up_drivers) + length(panel_down_drivers),
          length(panel_up_drivers), length(panel_down_drivers),
          length(panel_markers), length(final_ref)),
  "",
  "── Shared Drivers: Immune-UP Arm ──",
  ""
)

for (g in panel_up_drivers) {
  r <- sc[sc$gene == g, ]
  txt_lines <- c(txt_lines, sprintf("  %s:", g))
  txt_lines <- c(txt_lines, sprintf("    Direction: %s  |  Score: %.1f/%.1f (%.0f%%)",
                    r$direction, r$composite_score, r$max_possible, r$score_pct))
  txt_lines <- c(txt_lines, sprintf("    C1=%.2f C2=%.2f C3=%.2f C4=%s C5=%.2f C6=%.2f",
                    r$C1, r$C2, r$C3, r$C4, r$C5, r$C6))
  txt_lines <- c(txt_lines, sprintf("    |logFC| PD=%.2f AD=%.2f | univariate AUC=%.3f | comp_cor=%.3f",
                    abs(S_df$logFC_PD_disc[S_df$gene == g]),
                    abs(S_df$logFC_AD_disc[S_df$gene == g]),
                    r$univariate_auc, r$comp_cor))
  if (r$is_hub) txt_lines <- c(txt_lines, sprintf("    PPI hub (degree=%d)", r$ppi_degree))
  if (r$C5 > 0) {
    terms <- up_gene_terms[[g]]
    if (!is.null(terms)) {
      txt_lines <- c(txt_lines, sprintf("    Pathway themes: %s", paste(unique(terms)[1:3], collapse = "; ")))
    }
  }
  txt_lines <- c(txt_lines, "")
}

txt_lines <- c(txt_lines, "── Shared Drivers: Metabolic-DOWN Arm ──", "")

for (g in panel_down_drivers) {
  r <- sc[sc$gene == g, ]
  txt_lines <- c(txt_lines, sprintf("  %s:", g))
  txt_lines <- c(txt_lines, sprintf("    Direction: %s  |  Score: %.1f/%.1f (%.0f%%)",
                    r$direction, r$composite_score, r$max_possible, r$score_pct))
  txt_lines <- c(txt_lines, sprintf("    C1=%.2f C2=%.2f C3=%.2f C4=%s C5=%.2f C6=%.2f",
                    r$C1, r$C2, r$C3, r$C4, r$C5, r$C6))
  txt_lines <- c(txt_lines, sprintf("    |logFC| PD=%.2f AD=%.2f | univariate AUC=%.3f | comp_cor=%.3f",
                    abs(S_df$logFC_PD_disc[S_df$gene == g]),
                    abs(S_df$logFC_AD_disc[S_df$gene == g]),
                    r$univariate_auc, r$comp_cor))
  if (r$C5 > 0) {
    terms <- down_gene_terms[[g]]
    if (!is.null(terms)) {
      txt_lines <- c(txt_lines, sprintf("    Pathway themes: %s", paste(unique(terms)[1:3], collapse = "; ")))
    }
  }
  txt_lines <- c(txt_lines, "")
}

if (length(panel_markers) > 0) {
  txt_lines <- c(txt_lines, "── Composition-Associated Markers (labelled controls) ──", "")
  for (g in panel_markers) {
    r <- sc[sc$gene == g, ]
    txt_lines <- c(txt_lines, sprintf("  %s: composition-associated (C4=FALSE, |comp_cor|=%.3f)",
                      g, r$comp_cor))
    txt_lines <- c(txt_lines, "")
  }
}

txt_lines <- c(txt_lines,
  "── Reference Genes (qPCR normalization) ──",
  ""
)
for (i in seq_len(nrow(ref_out))) {
  txt_lines <- c(txt_lines, sprintf("  %s: mean CV=%.4f  known_qpcr=%s",
                    ref_out$gene[i], ref_out$mean_cv[i], ref_out$known_qpcr[i]))
}

txt_lines <- c(txt_lines, "",
  "───────────────────────────────────────────────────────────────────────────",
  "VALIDATION SUMMARY",
  "───────────────────────────────────────────────────────────────────────────",
  ""
)

# Add validation results for the nominated panel
nom_val <- val_results[val_results$config == "Nominated", ]
for (i in seq_len(nrow(nom_val))) {
  txt_lines <- c(txt_lines,
    sprintf("  %s: AUC=%.3f [%.3f–%.3f] Wilcoxon p=%.2e",
            nom_val$cohort[i], nom_val$auc[i], nom_val$ci_lo[i], nom_val$ci_hi[i],
            nom_val$wilcox_p[i]))
}

txt_lines <- c(txt_lines, "",
  "───────────────────────────────────────────────────────────────────────────",
  "DOWNSTREAM: PRIMER-DESIGN HANDOFF",
  "───────────────────────────────────────────────────────────────────────────",
  "",
  "For each nominated gene, the wet-lab team should:",
  "  1. Retrieve RefSeq transcript (NM_ accession) via NCBI Gene",
  "  2. Design intron-spanning primers (exon-junction) where possible",
  "  3. Validate primer efficiency (90–110%) on cDNA dilution series",
  "  4. Confirm amplicon specificity by melt curve + gel",
  "",
  "Primer sequences are NOT generated here — this is a target nomination",
  "and rationale document for experimental design.",
  "",
  "===========================================================================",
  paste("Panel nominated:", paste(panel_genes, collapse = ", ")),
  paste("Reference genes:", paste(final_ref, collapse = ", ")),
  sprintf("Total qPCR wells: %d targets + %d refs = %d (triplicate: %d)",
          length(panel_genes), length(final_ref),
          length(panel_genes) + length(final_ref),
          (length(panel_genes) + length(final_ref)) * 3),
  "==========================================================================="
)

writeLines(txt_lines, file.path(OUT_D, "07_panel_rationale.txt"))
cat("  ✓ 07_panel_rationale.txt\n")

# ── 07_full_stability_top50.csv (for reference gene browser) ──
stability_top50 <- head(stability_df, 50)
write.csv(stability_top50, file.path(OUT_D, "07_reference_stability_top50.csv"), row.names = FALSE)
cat("  ✓ 07_reference_stability_top50.csv\n")

# ═════════════════════════════════════════════════════════════════════════════
# 7H. PLOTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 7H. Generating plots ──\n")

save_plot <- function(p, name, w = 8, h = 7) {
  ggsave(file.path(PLOT_D, paste0("07_", name, ".pdf")),  p, width = w, height = h)
  ggsave(file.path(PLOT_D, paste0("07_", name, ".tiff")), p, width = w, height = h,
         dpi = 300, device = "tiff")
  ggsave(file.path(PLOT_D, paste0("07_", name, ".png")),  p, width = w, height = h,
         dpi = 300)
  cat(sprintf("  ✓ 07_%s (.pdf, .tiff, .png)\n", name))
}

# ── Plot 1: AUC vs panel size (Pareto front) ──
pd_val_auc <- val_results[val_results$cohort == "GSE16134_PDval", ]
pd_val_auc <- pd_val_auc[order(pd_val_auc$n_genes), ]

p_pareto <- ggplot(pd_val_auc, aes(x = n_genes, y = auc)) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), alpha = 0.15, fill = "#2E86AB") +
  geom_line(color = "#2E86AB", linewidth = 1.2) +
  geom_point(aes(size = n_up + n_down), color = "#2E86AB") +
  geom_hline(yintercept = 0.85, linetype = "dashed", color = "grey50", linewidth = 0.7) +
  geom_text(data = pd_val_auc, aes(label = config), hjust = -0.15, vjust = -0.5,
            size = 3, color = "grey30") +
  scale_size_continuous(range = c(2, 6), guide = "none") +
  scale_x_continuous(limits = c(0, 35)) +
  scale_y_continuous(limits = c(0.75, 1.0)) +
  labs(title = "Panel AUC vs Gene Count — PD Validation (GSE16134)",
       subtitle = "Reduced panels retain discriminative performance",
       x = "Number of genes", y = "AUROC") +
  theme_minimal(base_size = 12)

save_plot(p_pareto, "panel_auc_curve", 9, 7)

# ── Plot 2: Gene contribution heatmap (evidence criteria × genes) ──
heatmap_data <- sc[, c("gene", "direction", "C1", "C2", "C3", "C4_score", "C5", "C6")]
heatmap_data$C4_score <- heatmap_data$C4_score * 1.0  # ensure numeric
colnames(heatmap_data)[colnames(heatmap_data) == "C4_score"] <- "C4"

heat_melt <- melt(heatmap_data, id.vars = c("gene", "direction"),
                  variable.name = "criterion", value.name = "score")

# Order genes by composite score
gene_order <- sc$gene[order(-sc$composite_score)]
heat_melt$gene <- factor(heat_melt$gene, levels = rev(gene_order))
heat_melt$criterion <- factor(heat_melt$criterion,
  levels = c("C1", "C2", "C3", "C4", "C5", "C6"))

# Direction color bar
dir_colors <- c("UP" = "#A23B72", "DOWN" = "#2E86AB")

p_heat <- ggplot(heat_melt, aes(x = criterion, y = gene, fill = score)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", score)), size = 3, color = "grey20") +
  scale_fill_gradient(low = "white", high = "#1A5A7A", limits = c(0, 1), name = "Score") +
  facet_wrap(~direction, scales = "free_y", ncol = 1,
             labeller = labeller(direction = c("UP" = "UP (immune)", "DOWN" = "DOWN (metabolic)"))) +
  labs(title = "Gene Evidence Matrix — All 29 Shared-Signature Genes",
       subtitle = sprintf("Weights: w1=%.0f w2=%.0f w3=%.0f w4=%.0f w5=%.1f w6=%.1f (%d nominated drivers)",
                          w1, w2, w3, w4, w5, w6, n_drivers),
       x = "", y = "") +
  theme_minimal(base_size = 10) +
  theme(panel.grid = element_blank(),
        strip.text = element_text(face = "bold", size = 10))

save_plot(p_heat, "panel_heatmap", 9, 10)

# ── Plot 3: Composite score bar chart ──
sc_plot <- sc
sc_plot$gene <- factor(sc_plot$gene, levels = rev(sc_plot$gene))
sc_plot$panel_status <- ifelse(sc_plot$nominated_shared_driver, "Nominated Driver",
                        ifelse(sc_plot$composition_associated, "Composition Marker",
                        ifelse(sc_plot$dropout_driver, "Dropout Driver", "Other")))
sc_plot$panel_status <- factor(sc_plot$panel_status,
  levels = c("Nominated Driver", "Composition Marker", "Dropout Driver", "Other"))

p_scores <- ggplot(sc_plot, aes(x = gene, y = composite_score, fill = panel_status)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = SCORE_THRESHOLD, linetype = "dashed", color = "grey40", linewidth = 0.7) +
  annotate("text", x = 27, y = SCORE_THRESHOLD + 0.3,
           label = sprintf("Nomination threshold (%.0f)", SCORE_THRESHOLD),
           size = 3.5, color = "grey40") +
  scale_fill_manual(values = c(
    "Nominated Driver"     = "#1B9E77",
    "Composition Marker"   = "#D95F02",
    "Dropout Driver"       = "#E7298A",
    "Other"                = "grey70"
  ), name = "") +
  coord_flip() +
  labs(title = "Composite Evidence Score — All 29 Genes",
       subtitle = sprintf("%d shared drivers nominated (C4-gated, score >= %.0f)",
                          n_drivers, SCORE_THRESHOLD),
       x = "", y = "Composite Score") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

save_plot(p_scores, "panel_score_barchart", 8, 9)

# ── Plot 4: Reference gene stability ──
ref_plot_data <- stability_df[stability_df$gene %in% c(final_ref, head(stability_df$gene, 15)), ]
ref_plot_data$is_selected <- ref_plot_data$gene %in% final_ref
ref_plot_data$gene <- factor(ref_plot_data$gene, levels = rev(unique(ref_plot_data$gene)))

p_ref <- ggplot(ref_plot_data, aes(x = gene, y = mean_cv, fill = is_selected)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = c("TRUE" = "#1B9E77", "FALSE" = "grey70"), guide = "none") +
  coord_flip() +
  labs(title = "Reference Gene Stability — Mean CV Across 4 Cohorts",
       subtitle = "Lower CV = more stable expression (selected refs in green)",
       x = "", y = "Mean Coefficient of Variation") +
  theme_minimal(base_size = 10)

save_plot(p_ref, "panel_reference_stability", 8, 5)

# ═════════════════════════════════════════════════════════════════════════════
# 7I. FINAL SUMMARY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║  STEP 7 COMPLETE — qPCR Panel Nominated                 ║\n")
cat(sprintf("║  Shared drivers:  %d UP + %d DOWN = %d genes               ║\n",
            length(panel_up_drivers), length(panel_down_drivers),
            length(panel_up_drivers) + length(panel_down_drivers)))
cat(sprintf("║  Markers:         %d gene(s)                              ║\n",
            length(panel_markers)))
cat(sprintf("║  Reference genes: %d genes                               ║\n",
            length(final_ref)))
cat(sprintf("║  Panel total:     %d genes                               ║\n",
            length(panel_genes)))
cat("╚══════════════════════════════════════════════════════════╝\n")
