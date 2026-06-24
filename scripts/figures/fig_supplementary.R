#!/usr/bin/env Rscript
# fig_supplementary.R — ALL supplementary figures (S1–S6)
# Each figure: PDF + TIFF 300dpi + PNG 300dpi
# Colorblind-friendly palette, no panel letters, tight layout

suppressMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
  library(pheatmap); library(gridExtra); library(grid); library(scales); library(ggrepel)
})

OUT_DIR  <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures"
PANEL_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures/unpatched figures"
DATA_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output"
CAUSAL_D <- file.path(DATA_DIR, "09_causal_inference")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

C_black <- "#000000"; C_orange <- "#E69F00"; C_skyblue <- "#56B4E9"; C_green <- "#009E73"
C_yellow <- "#F0E442"; C_blue <- "#0072B2"; C_vermilion <- "#D55E00"; C_purple <- "#CC79A7"; C_grey <- "#949494"

theme_supp <- theme_minimal(base_size = 10, base_family = "Arial") +
  theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 6)),
        axis.title = element_text(size = 10), axis.text = element_text(size = 10),
        panel.grid.minor = element_blank(), legend.position = "bottom",
        legend.title = element_text(size = 8), legend.text = element_text(size = 7))

save_fig <- function(pl, name, w, h) {
  cairo_pdf(file.path(OUT_DIR, paste0(name, ".pdf")), width = w, height = h); print(pl); dev.off()
  tiff(file.path(OUT_DIR, paste0(name, ".tiff")), width = w, height = h, units = "in", res = 300, compression = "lzw", family = "Arial"); print(pl); dev.off()
  png(file.path(OUT_DIR, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, family = "Arial"); print(pl); dev.off()
  message("  Saved: ", name)
}

safe_read <- function(path) {
  if (file.exists(path)) {
    d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    names(d) <- gsub('"', '', names(d))
    d
  } else NULL
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S1 — Batch/QC and cohort composition
# ══════════════════════════════════════════════════════════════════════════════
make_s1 <- function() {
  # S1A: Sample accounting
  d_acc <- safe_read(file.path(DATA_DIR, "00_sample_accounting.csv"))
  if (!is.null(d_acc)) {
    names(d_acc) <- gsub('"', '', names(d_acc))
    d_acc$n_control <- as.numeric(d_acc$n_control); d_acc$n_case <- as.numeric(d_acc$n_case)
    dl <- rbind(data.frame(cohort = d_acc$cohort, disease = d_acc$disease, group = "Control", n = d_acc$n_control),
                data.frame(cohort = d_acc$cohort, disease = d_acc$disease, group = "Case", n = d_acc$n_case))
    dl$label <- paste0(dl$cohort, "\n(", dl$disease, ")")
    pA <- ggplot(dl, aes(x = label, y = n, fill = group)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.65, colour = C_black, linewidth = 0.2) +
      scale_fill_manual(values = c("Control" = C_grey, "Case" = C_vermilion)) +
      labs(title = "Sample accounting per cohort", x = NULL, y = "N") + theme_supp
  } else { pA <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # S1B: Gene space
  d_gs <- safe_read(file.path(DATA_DIR, "00_gene_space.csv"))
  if (!is.null(d_gs)) {
    names(d_gs) <- gsub('"', '', names(d_gs))
    pB <- ggplot(d_gs, aes(x = n_genes, y = reorder(space, n_genes))) +
      geom_col(fill = C_skyblue, width = 0.7, colour = C_black, linewidth = 0.2) +
      geom_text(aes(label = comma(n_genes)), hjust = -0.15, size = 3) +
      labs(title = "Gene space summary", x = "N genes", y = NULL) + theme_supp
  } else { pB <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # S1C: Covariate availability
  d_cov <- safe_read(file.path(DATA_DIR, "00_covariate_availability.csv"))
  if (!is.null(d_cov)) {
    names(d_cov) <- gsub('"', '', names(d_cov))
    cov_cols <- grep("available$", names(d_cov), value = TRUE)
    if (length(cov_cols) > 0) {
      dm <- d_cov[, c("cohort", cov_cols)]
      dl2 <- pivot_longer(dm, -cohort, names_to = "covariate", values_to = "available")
      dl2$available <- factor(dl2$available, levels = c("TRUE", "FALSE"))
      pC <- ggplot(dl2, aes(x = gsub("_available", "", covariate), y = cohort, fill = available)) +
        geom_tile(colour = "white", linewidth = 0.5) +
        scale_fill_manual(values = c("TRUE" = C_green, "FALSE" = "#F5F5F5"), labels = c("Yes", "No")) +
        labs(title = "Covariate availability", x = NULL, y = NULL) + theme_supp +
        theme(axis.text.x = element_text(angle = 30, hjust = 1))
    } else { pC <- ggplot() + annotate("text", 0, 0, label = "No covariate cols", colour = C_grey) + theme_void() }
  } else { pC <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Save individual panels for figure composer
  cairo_pdf(file.path(PANEL_DIR, "FigS1_PanelA_sample.pdf"),   width=10, height=4); print(pA); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS1_PanelB_gene_space.pdf"), width=5, height=4); print(pB); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS1_PanelC_covariate.pdf"), width=5, height=4); print(pC); dev.off()

  fig <- pA / (pB | pC) + plot_layout(heights = c(1.2, 1))
  save_fig(fig, "fig_s1_qc_batch", w = 10, h = 8)
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S2 — SVM overfit control and ablation detail
# ══════════════════════════════════════════════════════════════════════════════
make_s2 <- function() {
  d_ml <- safe_read(file.path(DATA_DIR, "11_cross_disease_ml_auc.csv"))
  if (!is.null(d_ml)) {
    names(d_ml) <- gsub('"', '', names(d_ml))
    d_ml$inner_cv_auc <- as.numeric(d_ml$inner_cv_auc); d_ml$test_auc <- as.numeric(d_ml$test_auc)
    long <- rbind(
      data.frame(label = paste0(d_ml$model, "\n", d_ml$direction), direction = d_ml$direction,
                 model = d_ml$model, auc = d_ml$inner_cv_auc, stage = "Inner CV"),
      data.frame(label = paste0(d_ml$model, "\n", d_ml$direction), direction = d_ml$direction,
                 model = d_ml$model, auc = d_ml$test_auc, stage = "Test"))
    long$stage <- factor(long$stage, levels = c("Inner CV", "Test"))
    pA <- ggplot(long, aes(x = label, y = auc, fill = stage)) +
      geom_col(position = position_dodge(width = 0.7), width = 0.6, colour = C_black, linewidth = 0.2) +
      geom_hline(yintercept = 0.5, linetype = "dashed", colour = C_grey, linewidth = 0.3) +
      scale_fill_manual(values = c("Inner CV" = "#E8C87A", "Test" = "#3B7CB6")) +
      annotate("text", x = grep("SVM.*PD", long$label)[1], y = max(long$auc) * 1.05,
               label = "SVM: inner 0.98 → outer 0.52", size = 3, colour = C_vermilion, fontface = "bold") +
      labs(title = "Inner-CV vs test AUC — all models", x = NULL, y = "AUC") + theme_supp
  } else { pA <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Ablation
  d_abl <- safe_read(file.path(DATA_DIR, "06_composition_sensitivity.csv"))
  if (!is.null(d_abl)) {
    pB <- ggplot(d_abl, aes(x = n_genes, y = auc, colour = disease)) +
      geom_pointrange(aes(ymin = ci_lo, ymax = ci_hi), size = 0.4, fatten = 2) +
      geom_line(aes(group = interaction(disease, cohort)), linewidth = 0.4, alpha = 0.5) +
      scale_colour_manual(values = c("PD" = C_orange, "AD" = C_skyblue)) +
      labs(title = "Stepwise composition-correlated gene removal", x = "N genes", y = "AUC") + theme_supp
  } else { pB <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Save individual panels for figure composer
  cairo_pdf(file.path(PANEL_DIR, "FigS2_PanelA_inner_test.pdf"), width=12, height=4.5); print(pA); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS2_PanelB_ablation.pdf"),   width=12, height=4.5); print(pB); dev.off()

  fig <- pA / pB + plot_layout(heights = c(1.2, 1))
  save_fig(fig, "fig_s2_ml_detail", w = 12, h = 9)
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S3 — Per-gene SHAP + external AUC
# ══════════════════════════════════════════════════════════════════════════════
make_s3 <- function() {
  d_si <- safe_read(file.path(DATA_DIR, "11_shap_summary_PD_to_AD.csv"))
  d_se <- safe_read(file.path(DATA_DIR, "12_shap_PDdisc_to_ADval.csv"))
  d_au <- safe_read(file.path(DATA_DIR, "12_external_validation_auc.csv"))

  if (!is.null(d_si)) {
    d_si <- d_si[order(d_si$mean_abs_shap), ]; d_si$gene <- factor(d_si$gene, levels = d_si$gene)
    pA <- ggplot(d_si, aes(x = mean_abs_shap, y = gene, fill = arm)) +
      geom_col(colour = C_black, linewidth = 0.15, width = 0.7) +
      scale_fill_manual(values = c("immune-UP" = C_vermilion, "metabolic-DOWN" = C_blue, "control" = C_grey)) +
      labs(title = "Internal SHAP — PD→AD", x = "Mean |SHAP|", y = NULL) + theme_supp +
      theme(axis.text.y = element_text(face = "italic", size = 7))
  } else { pA <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  if (!is.null(d_se)) {
    d_se <- d_se[order(d_se$mean_abs_shap), ]; d_se$gene <- factor(d_se$gene, levels = d_se$gene)
    pB <- ggplot(d_se, aes(x = mean_abs_shap, y = gene, fill = arm)) +
      geom_col(colour = C_black, linewidth = 0.15, width = 0.7) +
      scale_fill_manual(values = c("immune-UP" = C_vermilion, "metabolic-DOWN" = C_blue, "control" = C_grey)) +
      labs(title = "External SHAP — PD disc→AD val", x = "Mean |SHAP|", y = NULL) + theme_supp +
      theme(axis.text.y = element_text(face = "italic", size = 7))
  } else { pB <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  if (!is.null(d_au)) {
    d_au$auc <- round(as.numeric(d_au$auc), 3)
    d_au$ci <- paste0(round(as.numeric(d_au$ci_lo), 3), "–", round(as.numeric(d_au$ci_hi), 3))
    d_au$wilcox_p <- formatC(as.numeric(d_au$wilcox_p), format = "e", digits = 2)
    tg <- tableGrob(d_au[, c("direction", "method", "auc", "ci", "wilcox_p")], rows = NULL,
                    theme = ttheme_minimal(base_size = 7, base_family = "Arial"))
    pC <- wrap_elements(panel = tg) + labs(title = "External AUC summary") +
      theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5))
  } else { pC <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Save individual panels for figure composer
  cairo_pdf(file.path(PANEL_DIR, "FigS3_PanelA_SHAP_int.pdf"), width=6, height=4); print(pA); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS3_PanelB_SHAP_ext.pdf"), width=6, height=4); print(pB); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS3_PanelC_AUC_table.pdf"), width=12, height=4); print(pC); dev.off()

  fig <- (pA | pB) / pC + plot_layout(heights = c(1, 0.6))
  save_fig(fig, "fig_s3_shap_auc_detail", w = 12, h = 8)
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S4 — scRNA robustness + Visium detail
# ══════════════════════════════════════════════════════════════════════════════
make_s4 <- function() {
  d_sc <- safe_read(file.path(DATA_DIR, "08_singlecell_expression.csv"))
  if (!is.null(d_sc)) {
    pA <- ggplot(d_sc, aes(x = gene, y = cell_type, size = pct_expressed, colour = mean_expr)) +
      geom_point() + scale_size_continuous(range = c(0.3, 4), name = "% expr") +
      scale_colour_viridis_c(option = "D") +
      labs(title = "scRNA expression — all panel genes", x = NULL, y = NULL) + theme_supp +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic", size = 7))
  } else { pA <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  d_va <- safe_read(file.path(DATA_DIR, "08_spatial_auc.csv"))
  if (!is.null(d_va)) {
    pB <- ggplot(d_va, aes(x = arm, y = auc, fill = arm)) +
      geom_col(width = 0.6, colour = C_black, linewidth = 0.2) +
      scale_fill_manual(values = c("UP-only" = C_vermilion, "DOWN-only" = C_blue, "Combined" = C_purple)) +
      geom_hline(yintercept = 0.5, linetype = "dashed", colour = C_grey) +
      labs(title = "Per-spot Visium AUC by arm", x = NULL, y = "AUC") + theme_supp
  } else { pB <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  d_vs <- safe_read(file.path(DATA_DIR, "08_spatial_sample_summary.csv"))
  if (!is.null(d_vs) && nrow(d_vs) > 0) {
    d_vs <- head(d_vs, 20)
    pC <- ggplot(d_vs, aes(x = mean_combined, y = reorder(sample_id, mean_combined))) +
      geom_col(fill = C_purple, width = 0.7, alpha = 0.85) +
      labs(title = "Visium per-sample mean score (top 20)", x = "Mean score", y = NULL) + theme_supp
  } else { pC <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Save individual panels for figure composer
  cairo_pdf(file.path(PANEL_DIR, "FigS4_PanelA_scrna_dot.pdf"),  width=12, height=4.5); print(pA); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS4_PanelB_spot_auc.pdf"),   width=6, height=4.5); print(pB); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS4_PanelC_sample_mean.pdf"), width=6, height=4.5); print(pC); dev.off()

  fig <- pA / (pB | pC) + plot_layout(heights = c(1.2, 1))
  save_fig(fig, "fig_s4_scrna_spatial_detail", w = 12, h = 9)
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S5 — Signature matrix and mediation detail
# ══════════════════════════════════════════════════════════════════════════════
make_s5 <- function() {
  d_sig <- safe_read(file.path(CAUSAL_D, "09_custom_signature_gingiva.csv"))
  if (!is.null(d_sig)) {
    gn <- d_sig[[1]]; sm <- as.matrix(d_sig[, -1, drop = FALSE])
    sm <- apply(sm, 2, as.numeric); rownames(sm) <- gn
    if (nrow(sm) > 50) sm <- sm[1:50, ]
    sm[sm > 3] <- 3; sm[sm < -3] <- -3
    ph <- pheatmap(sm, silent = TRUE, scale = "none", cluster_rows = TRUE, cluster_cols = TRUE,
                   show_rownames = TRUE, show_colnames = TRUE, fontsize = 6, fontsize_row = 5,
                   color = colorRampPalette(c(C_blue, "white", C_vermilion))(100),
                   main = "Top 50 signature markers — gingiva")
    pA <- wrap_elements(panel = ph$gtable) + labs(title = "Custom signature matrix (gingiva, 836×10)") +
      theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5))
  } else { pA <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  d_med <- safe_read(file.path(CAUSAL_D, "09_mediation_all_results.csv"))
  if (!is.null(d_med)) {
    keep <- intersect(c("exposure", "mediator", "ACME", "ADE", "prop_mediated", "ACME_p", "ADE_p"), names(d_med))
    mt <- d_med[, keep]
    if (nrow(mt) > 48) mt <- mt[1:48, ]
    tg <- tableGrob(mt, rows = NULL, theme = ttheme_minimal(base_size = 6, base_family = "Arial"))
    pB <- wrap_elements(panel = tg) + labs(title = "Full mediation results (48 tests)") +
      theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5))
  } else { pB <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  d_dc <- safe_read(file.path(CAUSAL_D, "09_deconvolution_fractions_GSE10334.csv"))
  if (!is.null(d_dc)) {
    cell_cols <- names(d_dc)[sapply(d_dc, is.numeric)]; cell_cols <- cell_cols[nchar(cell_cols) > 0]
    if (length(cell_cols) > 0) {
      top_n <- min(nrow(d_dc), 30); dsub <- d_dc[1:top_n, ]
      dl <- pivot_longer(dsub, all_of(cell_cols), names_to = "cell_type", values_to = "fraction")
      dl$sample_id <- factor(dl$sample_id, levels = rev(unique(dl$sample_id)))
      n_ct <- length(cell_cols)
      pC <- ggplot(dl, aes(x = fraction, y = sample_id, fill = cell_type)) +
        geom_col(position = "fill", width = 0.85) +
        scale_fill_manual(values = colorRampPalette(c(C_orange, C_skyblue, C_green, C_blue, C_vermilion, C_purple, C_grey))(n_ct)) +
        labs(title = "Deconvolution — per-sample cell fractions (top 30)", x = "Proportion", y = NULL) + theme_supp
    } else { pC <- ggplot() + annotate("text", 0, 0, label = "No numeric columns", colour = C_grey) + theme_void() }
  } else { pC <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Save individual panels for figure composer
  cairo_pdf(file.path(PANEL_DIR, "FigS5_PanelA_heatmap.pdf"),       width=14, height=5); print(pA); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS5_PanelB_mediation_tab.pdf"), width=7, height=5); print(pB); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS5_PanelC_deconv_stack.pdf"),  width=7, height=5); print(pC); dev.off()

  fig <- pA / (pB | pC) + plot_layout(heights = c(1, 1.2))
  save_fig(fig, "fig_s5_signature_mediation_detail", w = 14, h = 10)
}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE S6 — DEG overlap and WGCNA detail
# ══════════════════════════════════════════════════════════════════════════════
make_s6 <- function() {
  d_val <- safe_read(file.path(DATA_DIR, "01_validation_summary.csv"))
  if (!is.null(d_val)) {
    names(d_val) <- gsub('"', '', names(d_val))
    if ("n_discovery_degs" %in% names(d_val) && "n_validated" %in% names(d_val)) {
      long <- rbind(data.frame(disease = d_val$disease, metric = "Discovery", value = d_val$n_discovery_degs),
                    data.frame(disease = d_val$disease, metric = "Validated", value = d_val$n_validated))
      pA <- ggplot(long, aes(x = disease, y = value, fill = metric)) +
        geom_col(position = position_dodge(width = 0.7), width = 0.6, colour = C_black, linewidth = 0.2) +
        scale_fill_manual(values = c("Discovery" = C_grey, "Validated" = C_green)) +
        labs(title = "DEG validation summary", x = NULL, y = "N genes") + theme_supp
    } else { pA <- ggplot() + annotate("text", 0, 0, label = "Columns missing", colour = C_grey) + theme_void() }
  } else { pA <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  d_mod <- safe_read(file.path(DATA_DIR, "04_PD_module_trait.csv"))
  if (is.null(d_mod)) d_mod <- safe_read(file.path(DATA_DIR, "04_AD_module_trait.csv"))
  if (!is.null(d_mod)) {
    d_mod$sig <- ifelse(d_mod$p_value < 0.001, "***", ifelse(d_mod$p_value < 0.01, "**", ifelse(d_mod$p_value < 0.05, "*", "")))
    pB <- ggplot(d_mod, aes(x = cor_with_disease, y = reorder(module, cor_with_disease), fill = cor_with_disease)) +
      geom_col(colour = C_black, linewidth = 0.2, width = 0.7) +
      geom_text(aes(label = sig), hjust = -0.3, size = 4) +
      scale_fill_gradient2(low = C_blue, mid = "white", high = C_vermilion, midpoint = 0, limits = c(-1, 1)) +
      labs(title = "WGCNA module–trait correlation", x = "Pearson r", y = NULL) + theme_supp +
      theme(legend.position = "none")
  } else { pB <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Enrichment combined dotplot
  enrich_list <- list()
  for (f in c("05_enrichment_up.csv", "05_enrichment_down.csv", "05_enrichment_robust.csv")) {
    fp <- file.path(DATA_DIR, f)
    if (file.exists(fp)) enrich_list[[f]] <- read.csv(fp, stringsAsFactors = FALSE)
  }
  if (length(enrich_list) > 0) {
    ea <- do.call(rbind, enrich_list)
    ea <- ea[order(ea$p.adjust), ]
    if (nrow(ea) > 40) ea <- ea[1:40, ]
    ea$term <- factor(ea$term, levels = rev(unique(ea$term)))
    pC <- ggplot(ea, aes(x = -log10(p.adjust), y = term, size = Count, colour = source)) +
      geom_point() +
      scale_colour_manual(values = c("GO_BP" = C_skyblue, "GO_MF" = C_green, "GO_CC" = C_purple,
                                      "Reactome" = C_vermilion, "KEGG" = C_orange)) +
      scale_size_continuous(range = c(1.5, 6)) +
      labs(title = "Functional enrichment — combined", x = expression(-log[10](p[adj])), y = NULL) + theme_supp
  } else { pC <- ggplot() + annotate("text", 0, 0, label = "Not available", colour = C_grey) + theme_void() }

  # Save individual panels for figure composer
  cairo_pdf(file.path(PANEL_DIR, "FigS6_PanelA_deg_valid.pdf"), width=12, height=3); print(pA); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS6_PanelB_mod_corr.pdf"),  width=6, height=4.5); print(pB); dev.off()
  cairo_pdf(file.path(PANEL_DIR, "FigS6_PanelC_enrich.pdf"),    width=6, height=4.5); print(pC); dev.off()

  fig <- pA / (pB | pC) + plot_layout(heights = c(0.6, 1.2))
  save_fig(fig, "fig_s6_deg_wgcna_detail", w = 12, h = 9)
}

# ══════════════════════════════════════════════════════════════════════════════
# RUN ALL
# ══════════════════════════════════════════════════════════════════════════════
message("=== Generating Supplementary Figures ===")
make_s1(); make_s2(); make_s3(); make_s4(); make_s5(); make_s6()
message("=== All supplementary figures complete ===")
