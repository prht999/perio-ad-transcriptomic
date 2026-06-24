###############################################################################
# STEP 6 ROBUSTNESS — Drop-out Check
# AD-PD Cross-Disease Concordance Project
#
# Tests whether AD→PD AUC=0.938 is a genuine multi-gene program or driven
# by a few high-variance / composition-linked genes.
# Three checks: (A) variance drop, (B) composition-correlation drop,
# (C) leave-one-out indispensability.
###############################################################################

suppressMessages({ library(pROC); library(ggplot2) })

set.seed(42)

# ── Paths ────────────────────────────────────────────────────────────────────
ROOT    <- "D:/on going/project on the GO/ad-pd"
DATA_D  <- file.path(ROOT, "data")
PROC_D  <- file.path(ROOT, "pd-ad 3/processed")
OUT_D   <- file.path(ROOT, "pd-ad 3/output")
PLOT_D  <- file.path(ROOT, "pd-ad 3/plots")

dir.create(OUT_D,  showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_D, showWarnings = FALSE, recursive = TRUE)

# ── Helpers ──────────────────────────────────────────────────────────────────
extract_gsm <- function(x) {
  m <- regmatches(x, regexpr("GSM\\d{6,10}", x))
  ifelse(lengths(m) > 0, unlist(m), x)
}

zmat <- function(expr) t(scale(t(expr)))

# ═════════════════════════════════════════════════════════════════════════════
# LOAD DATA
# ═════════════════════════════════════════════════════════════════════════════

cat("═══ STEP 6 ROBUSTNESS — Drop-out Check ═══\n\n")
cat("── Loading Data ──\n")

COHORTS <- list(
  GSE10334 = list(disease="PD", role="Discovery",
    s1=file.path(DATA_D,"GSE10334/GSE10334_s1.txt"),
    s2=file.path(DATA_D,"GSE10334/GSE10334_s2.txt")),
  GSE16134 = list(disease="PD", role="Validation",
    s1=file.path(DATA_D,"GSE16134/GSE16134_s1.txt"),
    s2=file.path(DATA_D,"GSE16134/GSE16134_s2.txt")),
  GSE122063 = list(disease="AD", role="Discovery",
    s1=file.path(DATA_D,"GSE122063/GSE122063_s1.txt"),
    s2=file.path(DATA_D,"GSE122063/GSE122063_s2.txt")),
  GSE132903 = list(disease="AD", role="Validation",
    s1=file.path(DATA_D,"alzheimer_GSE132903/GSE132903_s1.txt"),
    s2=file.path(DATA_D,"alzheimer_GSE132903/GSE132903_s2.txt"))
)

processed <- list()
for (name in names(COHORTS)) {
  ci <- COHORTS[[name]]
  expr <- readRDS(file.path(PROC_D, paste0(name, "_expr_filtered.rds")))
  ctrl_ids <- trimws(readLines(ci$s1)); ctrl_ids <- ctrl_ids[ctrl_ids != ""]
  case_ids <- trimws(readLines(ci$s2)); case_ids <- case_ids[case_ids != ""]
  col_gsm  <- extract_gsm(colnames(expr))
  group <- ifelse(col_gsm %in% ctrl_ids, "control",
           ifelse(col_gsm %in% case_ids, "case", NA))
  na_idx <- is.na(group)
  if (any(na_idx)) {
    cn <- colnames(expr)[na_idx]
    group[na_idx] <- ifelse(
      grepl("_con|_Con|_control|_Control|_healthy|_Healthy|^control",cn,perl=TRUE),
      "control", "case")
  }
  pheno <- data.frame(
    sample = colnames(expr),
    group  = factor(group, levels = c("control","case")),
    stringsAsFactors = FALSE)
  processed[[name]] <- list(expr=expr, pheno=pheno)
  cat(sprintf("  %s: %d samples (%d ctrl, %d case)\n",
      name, ncol(expr), sum(group=="control"), sum(group=="case")))
}

# ── Signature ────────────────────────────────────────────────────────────────
S_df <- read.csv(file.path(OUT_D, "02_shared_signature.csv"),
                 stringsAsFactors = FALSE)
UP   <- S_df$gene[S_df$direction == "UP"]
DOWN <- S_df$gene[S_df$direction == "DOWN"]

cat(sprintf("  Loaded signature: %d UP, %d DOWN\n", length(UP), length(DOWN)))

# ═════════════════════════════════════════════════════════════════════════════
# CORE FUNCTIONS
# ═════════════════════════════════════════════════════════════════════════════

module_score_subset <- function(expr, up, down, keep) {
  up   <- intersect(up, keep)
  down <- intersect(down, keep)
  Z    <- zmat(expr)
  up   <- up[up %in% rownames(Z)]
  down <- down[down %in% rownames(Z)]
  u <- if (length(up))   colMeans(Z[up,   , drop=FALSE], na.rm=TRUE) else 0
  d <- if (length(down)) colMeans(Z[down, , drop=FALSE], na.rm=TRUE) else 0
  u - d
}

auc_of <- function(expr, group, up, down, keep) {
  s <- module_score_subset(expr, up, down, keep)
  y <- as.integer(group) - 1L
  keep_idx <- !is.na(y) & !is.na(s)
  if (sum(keep_idx) < 2 || length(unique(s[keep_idx])) < 2) return(NA_real_)
  as.numeric(roc(y[keep_idx], s[keep_idx], quiet=TRUE, direction="auto")$auc)
}

# ═════════════════════════════════════════════════════════════════════════════
# RUN ON BOTH PD COHORTS
# ═════════════════════════════════════════════════════════════════════════════

run_dropout <- function(test_cohort, label) {
  cat(sprintf("\n─── Dropout Check: %s (%s) ───\n", test_cohort, label))

  e   <- processed[[test_cohort]]
  grp <- e$pheno$group[match(colnames(e$expr), e$pheno$sample)]
  genes_all <- c(UP, DOWN)
  present   <- intersect(genes_all, rownames(e$expr))

  cat(sprintf("  %d/%d signature genes present in %s\n",
              length(present), length(genes_all), test_cohort))

  # Baseline
  auc_full <- auc_of(e$expr, grp, UP, DOWN, present)
  cat(sprintf("  BASELINE AUC (all %d genes): %.4f\n", length(present), auc_full))

  # ── (A) Variance ranking IN THE TEST COHORT ────────────────────────────────
  raw_vars <- apply(e$expr[present, , drop=FALSE], 1, var)
  var_rank <- present[order(-raw_vars)]

  max_drop <- min(10, length(present) - 3)
  ks <- 0:max_drop
  cum_var <- sapply(ks, function(k) {
    keep <- setdiff(present, head(var_rank, k))
    auc_of(e$expr, grp, UP, DOWN, keep)
  })

  var_curve <- data.frame(
    k_dropped     = ks,
    dropped_genes = sapply(ks, function(k)
      paste(head(var_rank, k), collapse = ";")),
    auc = round(cum_var, 4),
    stringsAsFactors = FALSE)

  # ── (B) Composition-linked drop ─────────────────────────────────────────────
  LEUKO <- c("PTPRC","CD68","CD14","ITGAM","LCP1","CD53")
  cs_markers <- LEUKO[LEUKO %in% rownames(e$expr)]

  if (length(cs_markers) >= 2) {
    comp_score <- colMeans(zmat(e$expr)[cs_markers, , drop=FALSE], na.rm=TRUE)
    gene_comp_cor <- sapply(present, function(g)
      suppressWarnings(cor(e$expr[g, ], comp_score, method = "spearman")))
  } else {
    gene_comp_cor <- setNames(rep(0, length(present)), present)
  }

  comp_linked <- names(sort(abs(gene_comp_cor), decreasing = TRUE))
  comp_curve <- sapply(ks, function(k) {
    keep <- setdiff(present, head(comp_linked, k))
    auc_of(e$expr, grp, UP, DOWN, keep)
  })

  comp_curve_df <- data.frame(
    k_dropped     = ks,
    dropped_genes = sapply(ks, function(k)
      paste(head(comp_linked, k), collapse = ";")),
    auc = round(comp_curve, 4),
    stringsAsFactors = FALSE)

  # Drop known infiltration markers
  known_infil <- intersect(c("LCP1","SLA","MYO1F","BTN3A2","LOR"), present)
  auc_drop_known <- auc_of(e$expr, grp, UP, DOWN,
                           setdiff(present, known_infil))

  # ── (C) Leave-one-out ───────────────────────────────────────────────────────
  loo <- sapply(present, function(g)
    auc_of(e$expr, grp, UP, DOWN, setdiff(present, g)))

  loo_df <- data.frame(
    gene       = present,
    raw_var    = round(raw_vars[present], 4),
    comp_cor   = round(gene_comp_cor[present], 4),
    auc_without = round(loo, 4),
    delta      = round(loo - auc_full, 4),
    stringsAsFactors = FALSE)
  loo_df <- loo_df[order(loo_df$delta), ]

  # ── Per-gene univariate AUC ─────────────────────────────────────────────────
  uni <- sapply(present, function(g) {
    s <- as.numeric(zmat(e$expr)[g, ])
    y <- as.integer(grp) - 1L
    keep_idx <- !is.na(y) & !is.na(s)
    a <- as.numeric(roc(y[keep_idx], s[keep_idx], quiet=TRUE)$auc)
    max(a, 1 - a)
  })
  uni_df <- data.frame(
    gene           = present,
    univariate_auc = round(uni, 4),
    comp_cor       = round(gene_comp_cor[present], 4),
    stringsAsFactors = FALSE)
  uni_df <- uni_df[order(-uni_df$univariate_auc), ]

  # ── Composition-driven genes (|comp_cor| >= 0.7) ────────────────────────────
  drivers <- loo_df$gene[abs(loo_df$comp_cor) >= 0.7]

  list(
    auc_full         = auc_full,
    variance_curve   = var_curve,
    composition_curve = comp_curve_df,
    leave_one_out    = loo_df,
    per_gene         = uni_df,
    dropout_drivers  = drivers,
    known_infil      = known_infil,
    auc_drop_known   = auc_drop_known
  )
}

# Run on both PD cohorts
dc_val  <- run_dropout("GSE16134", "PD validation (0.938 headline)")
dc_disc <- run_dropout("GSE10334", "PD discovery (0.918 cross)")

# ═════════════════════════════════════════════════════════════════════════════
# WRITE OUTPUTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Writing Outputs ──\n")

for (suffix in c("val", "disc")) {
  dc <- if (suffix == "val") dc_val else dc_disc
  nm <- if (suffix == "val") "GSE16134" else "GSE10334"

  write.csv(dc$variance_curve,
    file.path(OUT_D, paste0("06_dropout_variance_curve_", suffix, ".csv")),
    row.names = FALSE)
  write.csv(dc$composition_curve,
    file.path(OUT_D, paste0("06_dropout_composition_curve_", suffix, ".csv")),
    row.names = FALSE)
  write.csv(dc$leave_one_out,
    file.path(OUT_D, paste0("06_leave_one_out_", suffix, ".csv")),
    row.names = FALSE)
  write.csv(dc$per_gene,
    file.path(OUT_D, paste0("06_per_gene_", suffix, ".csv")),
    row.names = FALSE)
}
cat("  ✓ CSVs written\n")

# ── Summary text ──────────────────────────────────────────────────────────────
write_dropout_summary <- function(dc, nm, label) {
  present <- dc$leave_one_out$gene
  lines <- c(
    sprintf("=== Dropout Check: %s (%s) ===", nm, label),
    "",
    sprintf("Test cohort: %s", nm),
    sprintf("Baseline module-score AUC (all %d genes): %.4f",
            length(present), dc$auc_full),
    "",
    "--- (A) Drop top-variance genes (cumulative) ---",
    apply(dc$variance_curve, 1, function(r)
      sprintf("  drop %2d (%s) -> AUC %s",
              as.integer(r["k_dropped"]), r["dropped_genes"], r["auc"])),
    "",
    "--- (B) Drop composition-linked genes (cumulative) ---",
    apply(dc$composition_curve, 1, function(r)
      sprintf("  drop %2d (%s) -> AUC %s",
              as.integer(r["k_dropped"]), r["dropped_genes"], r["auc"])),
    sprintf("  Drop KNOWN infiltration markers (%s) -> AUC %.4f",
            paste(dc$known_infil, collapse=", "), dc$auc_drop_known),
    "",
    "--- (C) Most indispensable genes (largest AUC drop if removed) ---",
    apply(head(dc$leave_one_out, 8), 1, function(r)
      sprintf("  %-8s remove->AUC %s (delta %s, var %s, compcor %s)",
              r["gene"], r["auc_without"], r["delta"],
              r["raw_var"], r["comp_cor"])),
    "",
    "--- (D) Top univariate genes ---",
    apply(head(dc$per_gene, 8), 1, function(r)
      sprintf("  %-8s univariate AUC=%s  comp_cor=%s",
              r["gene"], r["univariate_auc"], r["comp_cor"])),
    "",
    sprintf("Composition-driven genes (|comp_cor|>=0.7): %s",
            if (length(dc$dropout_drivers) > 0)
              paste(dc$dropout_drivers, collapse=", ") else "NONE"),
    "",
    "Interpretation:",
    "  - If AUC stays stable as top-variance genes are dropped: genuine multi-gene program",
    "  - If AUC drops sharply on composition-linked genes: immune infiltration driving signal",
    "  - If LOO delta is small for all genes: no single gene is indispensable"
  )
  writeLines(lines, file.path(OUT_D,
    paste0("06_dropout_summary_", if(nm=="GSE16134") "val" else "disc", ".txt")))
}

write_dropout_summary(dc_val,  "GSE16134", "PD validation (0.938 headline)")
write_dropout_summary(dc_disc, "GSE10334", "PD discovery (0.918 cross)")
cat("  ✓ Summary TXTs written\n")

# ═════════════════════════════════════════════════════════════════════════════
# PLOTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Plotting ──\n")

save_plot <- function(p, name, w=8, h=6) {
  ggsave(file.path(PLOT_D, paste0(name,".pdf")),  p, width=w, height=h)
  ggsave(file.path(PLOT_D, paste0(name,".tiff")), p, width=w, height=h, dpi=300, device="tiff")
  ggsave(file.path(PLOT_D, paste0(name,".png")),  p, width=w, height=h, dpi=300)
  cat(sprintf("  ✓ %s (.pdf, .tiff, .png)\n", name))
}

# ── Plot 1: Variance drop curve (both cohorts) ──
var_both <- rbind(
  cbind(dc_val$variance_curve,  cohort = "PD val (GSE16134)"),
  cbind(dc_disc$variance_curve, cohort = "PD disc (GSE10334)")
)
p1 <- ggplot(var_both, aes(x = k_dropped, y = auc, color = cohort)) +
  geom_line(linewidth = 1.2) + geom_point(size = 2.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("#A23B72", "#DD9999"), name = "") +
  labs(title = "Dropout Check — Top-Variance Genes Removed",
       subtitle = "If AUC stable: multi-gene program. If AUC drops: variance-driven.",
       x = "Number of top-variance genes dropped", y = "AUROC") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
save_plot(p1, "06_dropout_variance", 8, 6)

# ── Plot 2: Composition-linked drop curve ──
comp_both <- rbind(
  cbind(dc_val$composition_curve,  cohort = "PD val (GSE16134)"),
  cbind(dc_disc$composition_curve, cohort = "PD disc (GSE10334)")
)
p2 <- ggplot(comp_both, aes(x = k_dropped, y = auc, color = cohort)) +
  geom_line(linewidth = 1.2) + geom_point(size = 2.5) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("#A23B72", "#DD9999"), name = "") +
  labs(title = "Dropout Check — Composition-Linked Genes Removed",
       subtitle = "Genes ranked by |correlation| with leukocyte composition score",
       x = "Number of composition-linked genes dropped", y = "AUROC") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
save_plot(p2, "06_dropout_composition", 8, 6)

# ── Plot 3: Leave-one-out barplot (PD val) ──
loo_plot <- dc_val$leave_one_out
loo_plot$gene <- factor(loo_plot$gene, levels = rev(loo_plot$gene))
p3 <- ggplot(loo_plot, aes(x = delta, y = gene, fill = delta > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_manual(values = c("TRUE"="steelblue","FALSE"="firebrick"), guide="none") +
  labs(title = "Leave-One-Out — AUC Change Per Gene Removed (PD val)",
       subtitle = sprintf("Baseline AUC=%.3f. Red = hurts performance, Blue = helps.",
                          dc_val$auc_full),
       x = expression(Delta * " AUC (without gene − baseline)"), y = "") +
  theme_minimal(base_size = 11)
save_plot(p3, "06_dropout_leave_one_out", 8, 8)

# ── Plot 4: Combined dual-panel ──
library(patchwork)
p_combined <- (p1 + theme(legend.position="none")) /
              (p2 + theme(legend.position="none")) +
  plot_annotation(title = "Step 6 Robustness — Dropout Analysis",
                  subtitle = sprintf("PD val baseline AUC=%.3f | PD disc baseline AUC=%.3f",
                                     dc_val$auc_full, dc_disc$auc_full))
save_plot(p_combined, "06_dropout_combined", 10, 10)

# ═════════════════════════════════════════════════════════════════════════════
# SUMMARY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║  STEP 6 ROBUSTNESS COMPLETE                            ║\n")
cat(sprintf("║  PD val  baseline AUC: %.4f  (0.938 headline)      ║\n", dc_val$auc_full))
cat(sprintf("║  PD disc baseline AUC: %.4f  (0.918 cross)         ║\n", dc_disc$auc_full))
cat(sprintf("║  # dropout drivers (|comp_cor|>=0.7): %d               ║\n",
            length(dc_val$dropout_drivers)))
cat("╚══════════════════════════════════════════════════════════╝\n")
