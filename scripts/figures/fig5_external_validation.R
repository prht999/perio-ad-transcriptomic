#!/usr/bin/env Rscript
# fig5_external_validation.R — Fig 5: External validation (cross-platform, cross-tissue)
# Layout: 2x2 — ROC curves | SHAP beeswarm | AUC table | EN vs Module Score

suppressMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(pROC); library(gridExtra); library(grid)
})

OUT_DIR  <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures"
PANEL_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures/unpatched figures"
DATA_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

C_black <- "#000000"; C_orange <- "#E69F00"; C_skyblue <- "#56B4E9"; C_green <- "#009E73"
C_blue <- "#0072B2"; C_vermilion <- "#D55E00"; C_purple <- "#CC79A7"; C_grey <- "#949494"

theme_fig <- theme_minimal(base_size = 10, base_family = "Arial") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.2),
        plot.margin = margin(5, 6, 5, 6),
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 4)),
        axis.title = element_text(size = 10), legend.position = "none")

save_fig <- function(pl, name, w, h) {
  cairo_pdf(file.path(OUT_DIR, paste0(name, ".pdf")), width = w, height = h); print(pl); dev.off()
  tiff(file.path(OUT_DIR, paste0(name, ".tiff")), width = w, height = h, units = "in", res = 300, compression = "lzw", family = "Arial"); print(pl); dev.off()
  png(file.path(OUT_DIR, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, family = "Arial"); print(pl); dev.off()
  message("Saved: ", name)
}

# ── Load data ──────────────────────────────────────────────────────────────────
ext_auc    <- read.csv(file.path(DATA_DIR, "12_external_validation_auc.csv"), stringsAsFactors = FALSE)
shap_pd2ad <- read.csv(file.path(DATA_DIR, "12_shap_PDdisc_to_ADval.csv"), stringsAsFactors = FALSE)
shap_ad2pd <- read.csv(file.path(DATA_DIR, "12_shap_ADdisc_to_PDval.csv"), stringsAsFactors = FALSE)
pred_pd2ad <- read.csv(file.path(DATA_DIR, "12_predictions_PDdisc_to_ADval.csv"), stringsAsFactors = FALSE)
pred_ad2pd <- read.csv(file.path(DATA_DIR, "12_predictions_ADdisc_to_PDval.csv"), stringsAsFactors = FALSE)

# ── 5A: External ROC curves ───────────────────────────────────────────────────
roc_lines <- list()
# Build ROC curves from predictions
for (d in c("PD disc → AD val", "AD disc → PD val")) {
  if (grepl("PD disc", d)) {
    roc_obj <- roc(pred_pd2ad$true_label, pred_pd2ad$pred_score, quiet = TRUE)
    col <- C_orange
  } else {
    roc_obj <- roc(pred_ad2pd$true_label, pred_ad2pd$pred_score, quiet = TRUE)
    col <- C_skyblue
  }
  roc_lines[[d]] <- data.frame(
    FPR = 1 - roc_obj$specificities, TPR = roc_obj$sensitivities,
    direction = d, colour = col, stringsAsFactors = FALSE)
}
roc_df <- do.call(rbind, roc_lines)

# AUC annotations from ext_auc results
auc_annot <- ext_auc %>%
  mutate(label = paste0(direction, " (", method, "): ", sprintf("%.3f", round(auc, 3)),
                        " [", sprintf("%.3f", round(ci_lo, 3)), "–", sprintf("%.3f", round(ci_hi, 3)), "]"))

p_roc_ext <- ggplot(roc_df, aes(x = FPR, y = TPR, colour = direction)) +
  geom_line(linewidth = 0.8) +
  geom_abline(intercept = 0, slope = 1, linewidth = 0.3, linetype = "dashed", colour = "grey60") +
  scale_colour_manual(values = c("PD disc → AD val" = C_orange, "AD disc → PD val" = C_skyblue)) +
  coord_fixed() +
  annotate("text", x = 0.55, y = 0.35, size = 2.6, hjust = 0, colour = C_orange,
           label = paste0("PD disc → AD val\nEN: 0.748\nModule: 0.787\np < 3.3e-9")) +
  annotate("text", x = 0.55, y = 0.12, size = 2.6, hjust = 0, colour = C_skyblue,
           label = paste0("AD disc → PD val\nEN: 0.913\nModule: 0.941\np < 3.6e-25")) +
  labs(x = "False positive rate", y = "True positive rate",
       title = "External validation ROC — cross-platform, no ComBat") + theme_fig

# ── 5B: External SHAP ─────────────────────────────────────────────────────────
shap_pd2ad <- shap_pd2ad[order(shap_pd2ad$mean_abs_shap), ]
shap_pd2ad$gene <- factor(shap_pd2ad$gene, levels = shap_pd2ad$gene)
p_shap_ext <- ggplot(shap_pd2ad, aes(x = mean_abs_shap, y = gene, fill = arm)) +
  geom_col(colour = C_black, linewidth = 0.15, width = 0.7) +
  scale_fill_manual(values = c("immune-UP" = C_vermilion, "metabolic-DOWN" = C_blue, "control" = C_grey)) +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = -1.0, size = 3.0, colour = C_blue, fontface = "italic",
           label = "Metabolic-DOWN ~70%") +
  labs(x = "Mean |SHAP|", y = NULL,
       title = "External SHAP — PD disc → AD val") +
  theme_fig + theme(axis.text.y = element_text(face = "italic", size = 7.5),
                    legend.position = c(0.85, 0.25), legend.text = element_text(size = 7))

# ── 5C: AUC summary barplot ───────────────────────────────────────────────────
ext_auc$auc <- round(ext_auc$auc, 3)
ext_auc$direction <- gsub(" disc", "", ext_auc$direction)
ext_auc$direction <- gsub(" val", "", ext_auc$direction)
ext_auc$direction <- factor(ext_auc$direction, levels = c("PD → AD", "AD → PD"))
ext_auc$method <- factor(ext_auc$method, levels = c("Module Score", "Elastic Net"))

# Annotation labels
ext_auc$label <- paste0(sprintf("%.3f", ext_auc$auc))

p_table <- ggplot(ext_auc, aes(x = direction, y = auc, fill = method)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, colour = C_black, linewidth = 0.2) +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), position = position_dodge(width = 0.7), width = 0.15, linewidth = 0.6) +
  geom_text(aes(label = label, y = ci_hi), position = position_dodge(width = 0.7), vjust = -0.8, size = 2.5, colour = C_black) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = C_grey, linewidth = 0.3) +
  scale_fill_manual(values = c("Elastic Net" = C_orange, "Module Score" = C_skyblue)) +
  scale_y_continuous(limits = c(0, 1.05), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(x = NULL, y = "AUC", title = "External validation — AUC summary") +
  theme_fig + theme(legend.position = "bottom", legend.text = element_text(size = 7))

# ── 5D: EN vs Module Score comparison ──────────────────────────────────────────
ext_wide <- ext_auc %>%
  select(direction, method, auc, ci_lo, ci_hi) %>%
  tidyr::pivot_wider(names_from = method, values_from = c(auc, ci_lo, ci_hi),
                     names_sep = "_")

if (nrow(ext_wide) >= 2) {
  p_compare <- ggplot(ext_auc, aes(x = method, y = auc, colour = direction, group = direction)) +
    geom_point(size = 3, alpha = 0.85) +
    geom_line(linewidth = 0.6, alpha = 0.5) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.15, linewidth = 0.7) +
    scale_colour_manual(values = c("PD disc → AD val" = C_orange, "AD disc → PD val" = C_skyblue)) +
    geom_hline(yintercept = 0.5, linewidth = 0.25, linetype = "dashed", colour = "grey60") +
    annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = -1.5, size = 2.8, colour = C_green,
             label = "Module score matched or\n exceeded EN in hardest direction") +
    labs(x = NULL, y = "AUC", title = "Trained (EN) vs untrained module score") +
    theme_fig + theme(legend.position = "bottom", legend.text = element_text(size = 7))
} else {
  p_compare <- ggplot() + annotate("text", x = 0, y = 0, label = "Comparison data unavailable", size = 5, colour = C_grey) + theme_void()
}

# Save individual panels for figure composer
cairo_pdf(file.path(PANEL_DIR, "Fig5_PanelA_ROC_ext.pdf"),   width=5.5, height=4.5); print(p_roc_ext); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig5_PanelB_SHAP_ext.pdf"),  width=5.5, height=4.5); print(p_shap_ext); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig5_PanelC_AUC_table.pdf"), width=5.5, height=3.5); print(p_table); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig5_PanelD_EN_compare.pdf"),width=5.5, height=3.5); print(p_compare); dev.off()

# ── Assemble ───────────────────────────────────────────────────────────────────
fig5 <- (p_roc_ext | p_shap_ext) / (p_table | p_compare) + plot_layout(heights = c(1.2, 1))
save_fig(fig5, "Fig5_external_validation", w = 11, h = 9)
message("=== Fig 5 done ===")
