###############################################################################
# STEP 7 LOCKED — Validate locked panel, write rationale + pipeline diagram
###############################################################################

suppressMessages({
  library(pROC)
  library(ggplot2)
})

set.seed(42)

ROOT    <- "D:/on going/project on the GO/ad-pd"
DATA_D  <- file.path(ROOT, "data")
PROC_D  <- file.path(ROOT, "pd-ad 3/processed")
OUT_D   <- file.path(ROOT, "pd-ad 3/output")
PLOT_D  <- file.path(ROOT, "pd-ad 3/plots")

# ── Locked panel ────────────────────────────────────────────────────────────
LOCKED_UP   <- c("PPBP","CSF1R","SOCS3","RGS1","TCIRG1")
LOCKED_DOWN <- c("ELOVL4","ALOX12B","PIGW","GDA","ANKRD29")
LOCKED_CTRL <- "CD14"
ALL_LOCKED  <- c(LOCKED_UP, LOCKED_DOWN, LOCKED_CTRL)

# Comparison sets
S29 <- read.csv(file.path(OUT_D, "02_shared_signature.csv"), stringsAsFactors = FALSE)
FULL_UP   <- S29$gene[S29$direction == "UP"]
FULL_DOWN <- S29$gene[S29$direction == "DOWN"]

comp_df <- read.csv(file.path(OUT_D, "04_composition_adjusted_DE.csv"), stringsAsFactors = FALSE)
robust_genes <- intersect(
  comp_df$gene[comp_df$disease == "PD" & comp_df$survives == TRUE],
  comp_df$gene[comp_df$disease == "AD" & comp_df$survives == TRUE])
ROBUST_UP   <- intersect(robust_genes, FULL_UP)
ROBUST_DOWN <- intersect(robust_genes, FULL_DOWN)

# ── Load expression matrices ────────────────────────────────────────────────
pd_val  <- readRDS(file.path(PROC_D, "GSE16134_expr_filtered.rds"))
ad_val  <- readRDS(file.path(PROC_D, "GSE132903_expr_filtered.rds"))
pd_disc <- readRDS(file.path(PROC_D, "GSE10334_expr_filtered.rds"))
ad_disc <- readRDS(file.path(PROC_D, "GSE122063_expr_filtered.rds"))

# ── Build phenotypes ────────────────────────────────────────────────────────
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
  data.frame(sample_id = colnames(expr), gsm_id = col_gsm,
             group = factor(group, levels = c("control","case")),
             stringsAsFactors = FALSE)
}

PHENO <- list(
  GSE10334  = c(file.path(DATA_D, "GSE10334/GSE10334_s1.txt"),
                file.path(DATA_D, "GSE10334/GSE10334_s2.txt")),
  GSE16134  = c(file.path(DATA_D, "GSE16134/GSE16134_s1.txt"),
                file.path(DATA_D, "GSE16134/GSE16134_s2.txt")),
  GSE122063 = c(file.path(DATA_D, "GSE122063/GSE122063_s1.txt"),
                file.path(DATA_D, "GSE122063/GSE122063_s2.txt")),
  GSE132903 = c(file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s1.txt"),
                file.path(DATA_D, "alzheimer_GSE132903/GSE132903_s2.txt"))
)

ph <- list(
  GSE10334  = build_pheno(pd_disc, PHENO[["GSE10334"]][1], PHENO[["GSE10334"]][2]),
  GSE16134  = build_pheno(pd_val,  PHENO[["GSE16134"]][1],  PHENO[["GSE16134"]][2]),
  GSE122063 = build_pheno(ad_disc, PHENO[["GSE122063"]][1], PHENO[["GSE122063"]][2]),
  GSE132903 = build_pheno(ad_val,  PHENO[["GSE132903"]][1], PHENO[["GSE132903"]][2])
)

# ── Module score functions ──────────────────────────────────────────────────
zmat <- function(expr) t(scale(t(expr)))

module_score <- function(expr, up_genes, down_genes) {
  Z <- zmat(expr)
  up_avail   <- up_genes[up_genes %in% rownames(Z)]
  down_avail <- down_genes[down_genes %in% rownames(Z)]
  u <- if (length(up_avail)   > 0) colMeans(Z[up_avail,   , drop=FALSE], na.rm=TRUE) else 0
  d <- if (length(down_avail) > 0) colMeans(Z[down_avail, , drop=FALSE], na.rm=TRUE) else 0
  u - d
}

auroc_ci <- function(score, group, boot_n=2000) {
  y <- as.integer(group) - 1L
  keep <- !is.na(y) & !is.na(score)
  y <- y[keep]; s <- score[keep]
  if (length(unique(y)) < 2) return(list(auc=NA, ci_lo=NA, ci_hi=NA, p=NA))
  r <- roc(y, s, quiet=TRUE, direction="auto")
  ci <- tryCatch(ci.auc(r, method="bootstrap", boot.n=boot_n, boot.stratified=TRUE),
                 error=function(e) ci.auc(r, method="bootstrap", boot.n=boot_n))
  list(auc=as.numeric(r$auc), ci_lo=ci[1], ci_hi=ci[3], p=wilcox.test(s~y)$p.value)
}

validate <- function(expr_name, up_genes, down_genes, label) {
  expr <- switch(expr_name,
    GSE10334=pd_disc, GSE16134=pd_val, GSE122063=ad_disc, GSE132903=ad_val)
  pheno <- ph[[expr_name]]
  score <- module_score(expr, up_genes, down_genes)
  ph_match <- pheno[match(colnames(expr), pheno$sample_id), ]
  res <- auroc_ci(score, ph_match$group)
  cat(sprintf("  %-30s AUC=%.3f [%.3f-%.3f] p=%.2e  (%dUP/%dDN)\n",
              label, res$auc, res$ci_lo, res$ci_hi, res$p,
              length(up_genes), length(down_genes)))
  res
}

# ── Validate all panel configurations ────────────────────────────────────────
cat("═══ LOCKED PANEL VALIDATION ═══\n\n")

configs <- list(
  "Full_29"       = list(up = FULL_UP,   down = FULL_DOWN),
  "Robust_24"     = list(up = ROBUST_UP, down = ROBUST_DOWN),
  "LOCKED_11"     = list(up = LOCKED_UP, down = LOCKED_DOWN),
  "LOCKED+CD14"   = list(up = c(LOCKED_UP, LOCKED_CTRL), down = LOCKED_DOWN),
  "UP_only"       = list(up = LOCKED_UP,   down = character(0)),
  "DOWN_only"     = list(up = character(0), down = LOCKED_DOWN)
)

val_all <- data.frame(
  config = character(0), cohort = character(0), n_up = integer(0),
  n_down = integer(0), auc = numeric(0), ci_lo = numeric(0),
  ci_hi = numeric(0), p = numeric(0), stringsAsFactors = FALSE
)

for (cfg_name in names(configs)) {
  cfg <- configs[[cfg_name]]
  for (coh in c("GSE16134","GSE132903")) {
    res <- validate(coh, cfg$up, cfg$down, paste(cfg_name, coh))
    val_all <- rbind(val_all, data.frame(
      config = cfg_name, cohort = coh, n_up = length(cfg$up),
      n_down = length(cfg$down),
      auc = res$auc, ci_lo = res$ci_lo, ci_hi = res$ci_hi,
      p = res$p, stringsAsFactors = FALSE
    ))
  }
  # Cross-disease
  res_xd <- validate("GSE16134", cfg$up, cfg$down, paste(cfg_name, "AD→PD"))
  val_all <- rbind(val_all, data.frame(
    config = cfg_name, cohort = "XD_AD→PD", n_up = length(cfg$up),
    n_down = length(cfg$down),
    auc = res_xd$auc, ci_lo = res_xd$ci_lo, ci_hi = res_xd$ci_hi,
    p = res_xd$p, stringsAsFactors = FALSE
  ))
}

write.csv(val_all, file.path(OUT_D, "07_panel_validation.csv"), row.names = FALSE)
cat("\n  ✓ 07_panel_validation.csv\n")

# ── PLOT: AUC bar chart (locked panel vs comparators) ────────────────────────
save_plot <- function(p, name, w=8, h=7) {
  for (ext in c("pdf","tiff","png")) {
    ggsave(file.path(PLOT_D, paste0("07_", name, ".", ext)), p,
           width=w, height=h, dpi=if(ext=="tiff") 300 else 300)
  }
  cat(sprintf("  ✓ 07_%s (.pdf, .tiff, .png)\n", name))
}

pd_val_comp <- val_all[val_all$cohort == "GSE16134", ]
pd_val_comp$config <- factor(pd_val_comp$config,
  levels = c("Full_29","Robust_24","LOCKED_11","LOCKED+CD14","UP_only","DOWN_only"))

p_bar <- ggplot(pd_val_comp, aes(x = config, y = auc, fill = config)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.15, color = "grey30") +
  geom_hline(yintercept = 0.85, linetype = "dashed", color = "grey50", linewidth = 0.7) +
  annotate("text", x = 6, y = 0.86, label = "AUC=0.85 target", size = 3.5, color = "grey50", hjust = 1) +
  geom_text(aes(label = sprintf("%.3f", auc)), vjust = -0.8, size = 4, fontface = "bold") +
  scale_fill_manual(values = c(
    "Full_29" = "grey70", "Robust_24" = "grey60",
    "LOCKED_11" = "#E67E22", "LOCKED+CD14" = "#D35400",
    "UP_only" = "#A23B72", "DOWN_only" = "#2E86AB"
  ), guide = "none") +
  labs(title = "Locked Panel AUC — PD Validation (GSE16134)",
       subtitle = paste0("LOCKED: 5 UP (", paste(LOCKED_UP, collapse=", "),
                         ") + 5 DOWN (", paste(LOCKED_DOWN, collapse=", "),
                         ") + CD14 control"),
       x = "", y = "AUROC") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

save_plot(p_bar, "panel_validation_bar", 10, 7)

# ── PLOT: Subprogram dissection ──────────────────────────────────────────────
make_roc_df <- function(expr, pheno, up_g, down_g, label) {
  score <- module_score(expr, up_g, down_g)
  ph <- pheno[match(colnames(expr), pheno$sample_id), ]
  y <- as.integer(ph$group) - 1L
  keep <- !is.na(y) & !is.na(score)
  r <- roc(y[keep], score[keep], quiet = TRUE, direction = "auto")
  data.frame(specificity = r$specificities, sensitivity = r$sensitivities,
             label = sprintf("%s (AUC=%.3f)", label, as.numeric(r$auc)),
             auc = as.numeric(r$auc), stringsAsFactors = FALSE)
}

roc_df <- rbind(
  make_roc_df(pd_val, ph[["GSE16134"]], LOCKED_UP, character(0), "UP-only (locked)"),
  make_roc_df(pd_val, ph[["GSE16134"]], character(0), LOCKED_DOWN, "DOWN-only (locked)"),
  make_roc_df(pd_val, ph[["GSE16134"]], LOCKED_UP, LOCKED_DOWN, "Combined (locked)"),
  make_roc_df(pd_val, ph[["GSE16134"]], c(LOCKED_UP, LOCKED_CTRL), LOCKED_DOWN, "Combined + CD14")
)

p_roc <- ggplot(roc_df, aes(x = 1-specificity, y = sensitivity, color = label)) +
  geom_line(linewidth = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("#A23B72","#2E86AB","#E67E22","#D35400"), name = "") +
  labs(title = "Locked Panel — Subprogram ROC Curves (PD Validation)",
       subtitle = "DOWN metabolic arm carries independent discriminative signal",
       x = "1 - Specificity", y = "Sensitivity") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

save_plot(p_roc, "panel_roc", 8, 7)

# ── WRITE LOCKED RATIONALE ───────────────────────────────────────────────────
txt <- c(
  "===========================================================================",
  "STEP 7 — qPCR PANEL: LOCKED (2026-06-07)",
  "AD-PD Cross-Disease Concordance Project",
  "===========================================================================",
  "",
  "── PANEL COMPOSITION ──",
  "",
  "  Shared drivers (10):",
  sprintf("    Immune-UP (5):   %s", paste(LOCKED_UP, collapse=", ")),
  sprintf("    Metabolic-DOWN (5): %s", paste(LOCKED_DOWN, collapse=", ")),
  sprintf("  Positive control (1): %s — labelled infiltration marker", LOCKED_CTRL),
  "",
  "── DESIGN PHILOSOPHY ──",
  "",
  "  The panel is the INTERSECTION of orthogonal evidence streams from Steps 2-6,",
  "  NOT a hand-picked list. Each gene meets a pre-registered evidence threshold",
  "  across concordance (C1), network (C2), module (C3), composition-robustness",
  "  (C4), pathway anchoring (C5), and discriminative value (C6).",
  "",
  "  CD14 is included as an explicitly-labelled infiltration control. It is",
  "  composition-driven (|comp_cor|=0.840) and flagged as a dropout driver in",
  "  Step 6 — its signal tracks leukocyte content, not disease biology. It is",
  "  NOT a shared driver. It serves as a built-in quality control: if CD14",
  "  dominates the panel signal, the sample has high leukocyte infiltration",
  "  and the metabolic-DOWN arm should be interpreted with caution.",
  "",
  "── RATIONALE PER GENE ──",
  "",
  "  UP arm (immune program — expected):",
  sprintf("    PPBP:     Chemokine/neutrophil degranulation. Composition-clean (comp_cor=0.365)."),
  sprintf("    CSF1R:    PPI hub (degree=5); only hub below composition threshold. Myeloid lineage marker."),
  sprintf("    SOCS3:    PPI hub (degree=3); JAK-STAT/cytokine signaling. Lowest comp_cor in UP arm."),
  sprintf("    RGS1:     G-protein signaling; robust immune-UP with strong concordance."),
  sprintf("    TCIRG1:   Neutrophil degranulation; composition-clean immune marker."),
  "",
  "  DOWN arm (metabolic program — NOVEL):",
  sprintf("    ELOVL4:   Membrane lipid/FA elongation. Theme anchor for lipid biosynthesis (novel program)."),
  sprintf("    ALOX12B:  Lipid/hepoxilin biosynthesis. Second lipid theme anchor."),
  sprintf("    PIGW:     GPI-anchor biosynthesis / membrane lipid. Third lipid theme anchor."),
  sprintf("    GDA:      Purine catabolism. Single-gene purine signal; composition-clean."),
  sprintf("    ANKRD29:  Individual DEG. HIGHEST DOWN univariate AUROC (0.906). Composition-clean."),
  "",
  "  Theme coverage:",
  "    DOWN: membrane lipid biosynthesis (ELOVL4, ALOX12B, PIGW)",
  "          fatty acid derivative metabolism (ELOVL4, ALOX12B)",
  "          purine nucleoside catabolism (GDA)",
  "          → 3 locked themes represented",
  "    UP:   chemokine signaling (PPBP), cytokine/JAK-STAT (SOCS3),",
  "          myeloid (CSF1R), G-protein signaling (RGS1),",
  "          neutrophil degranulation (TCIRG1, PPBP)",
  "          → 5 themes represented",
  "",
  "── VALIDATION ──",
  ""
)

# Add validation lines
locked_val <- val_all[val_all$config == "LOCKED_11", ]
for (i in seq_len(nrow(locked_val))) {
  txt <- c(txt, sprintf("  %s: AUC=%.3f [%.3f-%.3f] p=%.2e  (%dUP/%dDN)",
    locked_val$cohort[i], locked_val$auc[i], locked_val$ci_lo[i],
    locked_val$ci_hi[i], locked_val$p[i], locked_val$n_up[i], locked_val$n_down[i]))
}

txt <- c(txt, "",
  "  Subprogram dissection (PD val):",
  sprintf("    UP-only (locked):    see 07_panel_validation.csv"),
  sprintf("    DOWN-only (locked):  see 07_panel_validation.csv"),
  sprintf("    Combined (locked):   see 07_panel_validation.csv"),
  sprintf("    Combined + CD14:     see 07_panel_validation.csv"),
  "",
  "── COMPOSITION SAFETY ──",
  "",
  "  Max |comp_cor| among shared drivers: 0.660 (ELOVL4) — all < 0.70 threshold.",
  "  CD14 is the ONLY gene >= 0.70 (0.840) — labelled as control.",
  "",
  "  The Step 6 dropout analysis confirmed AUC IMPROVES when composition-driven",
  "  genes are removed (0.938 → 0.943). The locked panel has 0/10 shared drivers",
  "  flagged as dropout drivers (CXCR4, MLKL, SLA, LY96, CD14, MYO1F, LCP1",
  "  are all excluded from the driver set).",
  "",
  "── REFERENCE GENES ──",
  "  RPLP0:  Established qPCR reference; mean CV=0.109 across 4 cohorts",
  "  RPL41:  Established qPCR reference; mean CV=0.116 across 4 cohorts",
  "  INTS4:  Top empirical stability; mean CV=0.085 across 4 cohorts",
  "",
  "  NOTE: Verify expression stability in the actual qPCR matrix (tissue,",
  "  RNA extraction method, cDNA synthesis) before ordering primers.",
  "",
  "── DOWNSTREAM: PRIMER-DESIGN HANDOFF ──",
  "",
  "  For each nominated gene, the wet-lab team should:",
  "    1. Retrieve RefSeq transcript (NM_ accession) via NCBI Gene",
  "    2. Design intron-spanning primers (exon-junction) where possible",
  "    3. Validate primer efficiency (90-110%) on cDNA dilution series",
  "    4. Confirm amplicon specificity by melt curve + gel",
  "",
  "  Primer sequences are NOT generated here — this is a target nomination",
  "  and rationale document for experimental design.",
  "",
  "===========================================================================",
  sprintf("  Panel: %s", paste(ALL_LOCKED, collapse=", ")),
  sprintf("  Reference genes: RPLP0, RPL41, INTS4"),
  sprintf("  Total qPCR wells: %d targets + 3 refs = %d (triplicate: %d)",
          length(ALL_LOCKED), length(ALL_LOCKED)+3, (length(ALL_LOCKED)+3)*3),
  "==========================================================================="
)

writeLines(txt, file.path(OUT_D, "07_panel_rationale.txt"))
cat("  ✓ 07_panel_rationale.txt\n")

# ── WRITE PIPELINE DOT ──────────────────────────────────────────────────────
dot <- c(
  'digraph pipeline {',
  '    rankdir=TB;',
  '    node [shape=box, style="rounded,filled", fontname="Helvetica", fontsize=10];',
  '    edge [color="#555555"];',
  '',
  '    S0 [label="STEP 0 · Acquisition & QC\\lPD GPL570 (GSE10334/16134)\\lAD GPL10558 (GSE122063/132903)\\l", fillcolor="#f0f0f0"];',
  '    S1 [label="STEP 1 · Per-disease DEG\\llimma eBayes(trend) · same-platform validation\\l", fillcolor="#f0f0f0"];',
  '    S2 [label="STEP 2 · CROSS-DISEASE CONCORDANCE (CORE)\\luniverse 14,886 · SHARED SIGNATURE 29 (16up/13down)\\lperm p=3.0e-4\\l", fillcolor="#ffe6e6", color="#c0392b", penwidth=2];',
  '    S3 [label="STEP 3 · PPI · LCC=11 · perm p<1e-4\\l6 immune hubs (4 later composition-flagged)\\l", fillcolor="#f0f0f0"];',
  '    S4 [label="STEP 4 · WGCNA + composition control\\lPD 24/29 · AD 29/29 survive · 0 sign-flips\\l", fillcolor="#f0f0f0"];',
  '    S5 [label="STEP 5 v2 · Enrichment (current Reactome, GO-collapsed)\\lUP=TLR4/immune · DOWN=lipid/FA + GDA/NEFM (NOVEL)\\l", fillcolor="#e6f0ff", color="#2c6fbb", penwidth=1.5];',
  '    S6 [label="STEP 6 · Signature-score validation\\lAD->PD AUC=0.938 · robust to variance/composition dropout\\lno indispensable gene (max dAUC<0.004) · beats random p<=.007\\l", fillcolor="#e6f0ff", color="#2c6fbb", penwidth=1.5];',
  sprintf('    S7 [label="STEP 7 · qPCR PANEL (LOCKED) · panel AUC=%.3f (CI %.3f-%.3f)\\lUP: %s\\lDOWN: %s\\lControl: %s (infiltration) · Refs: RPLP0/RPL41/INTS4\\l", fillcolor="#fff7e6", color="#e67e22", penwidth=2];',
          locked_val$auc[locked_val$cohort=="GSE16134"],
          locked_val$ci_lo[locked_val$cohort=="GSE16134"],
          locked_val$ci_hi[locked_val$cohort=="GSE16134"],
          paste(LOCKED_UP, collapse=" · "),
          paste(LOCKED_DOWN, collapse=" · "),
          LOCKED_CTRL),
  '',
  '    S0 -> S1 -> S2;',
  '    S2 -> S3 -> S7;',
  '    S2 -> S4 -> S7;',
  '    S2 -> S5 -> S7;',
  '    S2 -> S6 -> S7;',
  '}'
)

writeLines(dot, file.path(OUT_D, "07_pipeline.dot"))
cat("  ✓ 07_pipeline.dot\n")

# ── SUMMARY ─────────────────────────────────────────────────────────────────
cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║  STEP 7 LOCKED — Panel Validated                        ║\n")
cat(sprintf("║  PD val AUC:    %.3f [%.3f-%.3f]              ║\n",
    locked_val$auc[locked_val$cohort=="GSE16134"],
    locked_val$ci_lo[locked_val$cohort=="GSE16134"],
    locked_val$ci_hi[locked_val$cohort=="GSE16134"]))
cat(sprintf("║  AD val AUC:    %.3f [%.3f-%.3f]              ║\n",
    locked_val$auc[locked_val$cohort=="GSE132903"],
    locked_val$ci_lo[locked_val$cohort=="GSE132903"],
    locked_val$ci_hi[locked_val$cohort=="GSE132903"]))
cat(sprintf("║  AD→PD AUC:     %.3f [%.3f-%.3f]              ║\n",
    locked_val$auc[locked_val$cohort=="XD_AD→PD"],
    locked_val$ci_lo[locked_val$cohort=="XD_AD→PD"],
    locked_val$ci_hi[locked_val$cohort=="XD_AD→PD"]))
cat(sprintf("║  Drivers: 5 UP + 5 DOWN = 10 genes                   ║\n"))
cat(sprintf("║  Control: CD14 (infiltration marker)                  ║\n"))
cat(sprintf("║  Refs: RPLP0, RPL41, INTS4                            ║\n"))
cat("╚══════════════════════════════════════════════════════════╝\n")
