#!/usr/bin/env Rscript
# fig3_coherence_transfer.R — Fig 3: Coherence, composition-robustness, cross-disease transfer
# Layout: row1 (WGCNA | composition-sensitivity), row2 (per-arm AUC | ROC | SHAP arm contribution)

suppressMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(pROC); library(scales)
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
        plot.margin = margin(5, 6, 5, 6), legend.position = "none",
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 4)),
        axis.title = element_text(size = 10))

save_fig <- function(pl, name, w, h) {
  cairo_pdf(file.path(OUT_DIR, paste0(name, ".pdf")), width = w, height = h); print(pl); dev.off()
  tiff(file.path(OUT_DIR, paste0(name, ".tiff")), width = w, height = h, units = "in", res = 300, compression = "lzw", family = "Arial"); print(pl); dev.off()
  png(file.path(OUT_DIR, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, family = "Arial"); print(pl); dev.off()
  message("Saved: ", name)
}

# ── 3A: WGCNA module preservation ─────────────────────────────────────────────
pd_mod <- read.csv(file.path(DATA_DIR, "04_PD_module_trait.csv"), stringsAsFactors = FALSE)
ad_mod <- read.csv(file.path(DATA_DIR, "04_AD_module_trait.csv"), stringsAsFactors = FALSE)
all_mods <- rbind(
  data.frame(module = pd_mod$module, cor = pd_mod$cor_with_disease, FDR = pd_mod$FDR, disease = "PD"),
  data.frame(module = ad_mod$module, cor = ad_mod$cor_with_disease, FDR = ad_mod$FDR, disease = "AD"))
all_mods$neglogFDR <- -log10(pmax(all_mods$FDR, 1e-100))
top_mods <- unique(c(head(pd_mod$module, 6), head(ad_mod$module, 6)))
all_mods <- all_mods[all_mods$module %in% top_mods, ]
all_mods$module <- factor(all_mods$module, levels = rev(sort(unique(all_mods$module))))

p_wgcna <- ggplot(all_mods, aes(x = neglogFDR, y = module, fill = disease)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7, alpha = 0.85) +
  scale_fill_manual(values = c("PD" = C_orange, "AD" = C_skyblue)) +
  labs(x = expression(-log[10]~FDR), y = "WGCNA module", title = "Module-disease association significance", fill = NULL) +
  theme_fig + theme(legend.position = c(0.85, 0.25), legend.text = element_text(size = 8),
                    axis.text.y = element_text(size = 8))

# ── 3B: Composition sensitivity ───────────────────────────────────────────────
comp_sens <- read.csv(file.path(DATA_DIR, "06_composition_sensitivity.csv"), stringsAsFactors = FALSE)
p_comp <- ggplot(comp_sens, aes(x = auc, y = reorder(paste0(cohort, " (", disease, ")"), auc), colour = gene_set)) +
  geom_point(size = 2.5, alpha = 0.85, position = position_dodge(width = 0.5)) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.2, linewidth = 0.7, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c("full29" = C_black, "robust24" = C_vermilion)) +
  geom_vline(xintercept = 0.5, linewidth = 0.25, linetype = "dashed", colour = "grey60") +
  labs(x = "AUC (module score)", y = NULL, title = "AUC under composition-correlated gene removal", colour = NULL) +
  theme_fig + theme(legend.position = c(0.82, 0.15), legend.text = element_text(size = 7))

# ── 3C: Per-arm discrimination ────────────────────────────────────────────────
sub_auc <- read.csv(file.path(DATA_DIR, "06_subprogram_auroc.csv"), stringsAsFactors = FALSE)
arm_cols <- c("UP" = C_vermilion, "DOWN" = C_blue, "Combined" = C_black)
p_arm <- ggplot(sub_auc, aes(x = auc, y = paste0(disease, "\n", cohort), colour = subprogram)) +
  geom_point(aes(shape = subprogram), size = 2.5, alpha = 0.85) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.15, linewidth = 0.7) +
  scale_colour_manual(values = arm_cols) + scale_shape_manual(values = c(16, 17, 15)) +
  geom_vline(xintercept = 0.5, linewidth = 0.25, linetype = "dashed", colour = "grey60") +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = -1.0, size = 2.8, colour = C_black,
           fontface = "italic", label = "DOWN ~ 0.912  |  UP ~ 0.913") +
  labs(x = "AUC", y = NULL, title = "Per-arm independent discrimination", colour = NULL, shape = NULL) +
  theme_fig + theme(legend.position = "right", legend.text = element_text(size = 7))

# ── 3D: Nested CV ROC ─────────────────────────────────────────────────────────
pred_pd2ad <- read.csv(file.path(DATA_DIR, "11_predictions_PD_to_AD.csv"), stringsAsFactors = FALSE)
pred_ad2pd <- read.csv(file.path(DATA_DIR, "11_predictions_AD_to_PD.csv"), stringsAsFactors = FALSE)
roc_pd2ad <- roc(pred_pd2ad$true_label, pred_pd2ad$pred_score, quiet = TRUE)
roc_ad2pd <- roc(pred_ad2pd$true_label, pred_ad2pd$pred_score, quiet = TRUE)
roc_df <- rbind(
  data.frame(FPR = 1 - roc_pd2ad$specificities, TPR = roc_pd2ad$sensitivities, direction = "PD to AD"),
  data.frame(FPR = 1 - roc_ad2pd$specificities, TPR = roc_ad2pd$sensitivities, direction = "AD to PD"))
auc_labs <- data.frame(direction = c("PD to AD", "AD to PD"),
  label = c("PD→AD  0.773 [0.722–0.821]", "AD→PD  0.938 [0.911–0.961]"))

p_roc <- ggplot(roc_df, aes(x = FPR, y = TPR, colour = direction)) +
  geom_line(linewidth = 0.8) +
  geom_abline(intercept = 0, slope = 1, linewidth = 0.3, linetype = "dashed", colour = "grey60") +
  geom_line(data = data.frame(FPR = seq(0, 1, length.out = 50), TPR = seq(0, 1, length.out = 50)),
            linewidth = 0.4, linetype = "dotted", colour = C_grey) +
  annotate("text", x = 0.60, y = 0.15, label = "SVM overfit:\ninner 0.98 → outer 0.52",
           size = 2.5, colour = C_grey, hjust = 0) +
  geom_text(data = auc_labs, aes(x = 0.55, y = c(0.30, 0.20), label = label),
            size = 2.8, hjust = 0, inherit.aes = FALSE, colour = c(C_orange, C_skyblue)) +
  scale_colour_manual(values = c("PD to AD" = C_orange, "AD to PD" = C_skyblue)) +
  coord_fixed() +
  labs(x = "False positive rate", y = "True positive rate",
       title = expression(Leave-one-disease-out~nested~CV~PD %->% AD~0.773~"[0.722–0.821]")) +
  theme_fig

# ── 3E: SHAP arm contribution ─────────────────────────────────────────────────
shap_pd2ad <- read.csv(file.path(DATA_DIR, "11_shap_summary_PD_to_AD.csv"), stringsAsFactors = FALSE)
shap_ad2pd <- read.csv(file.path(DATA_DIR, "11_shap_summary_AD_to_PD.csv"), stringsAsFactors = FALSE)
arm_sum <- function(df, dir_label) {
  df %>% group_by(arm) %>% summarise(total = sum(mean_abs_shap), .groups = "drop") %>%
    mutate(frac = total / sum(total), direction = dir_label)
}
contrib <- rbind(arm_sum(shap_pd2ad, "PD to AD"), arm_sum(shap_ad2pd, "AD to PD"))

p_shap <- ggplot(contrib, aes(x = direction, y = frac, fill = arm)) +
  geom_col(width = 0.55, alpha = 0.85) +
  geom_text(aes(label = paste0(round(frac * 100, 1), "%")),
            position = position_stack(vjust = 0.5), size = 2.8, colour = "white", fontface = "bold") +
  scale_fill_manual(values = c("immune-UP" = C_vermilion, "metabolic-DOWN" = C_blue, "control" = C_grey)) +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = -1.0, size = 3.0, colour = C_blue,
           fontface = "italic", label = "Metabolic-DOWN ~72%") +
  labs(x = NULL, y = "Fraction of total |SHAP|",
       title = "SHAP arm contribution — Metabolic-DOWN dominant (~72%)", fill = NULL) +
  theme_fig + theme(legend.position = "bottom", legend.text = element_text(size = 7))

# Save individual panels for figure composer
cairo_pdf(file.path(PANEL_DIR, "Fig3_PanelA_WGCNA.pdf"),      width=5.75, height=4); print(p_wgcna); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig3_PanelB_comp_sens.pdf"),  width=5.75, height=4); print(p_comp); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig3_PanelC_per_arm_auc.pdf"), width=3.83, height=4); print(p_arm); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig3_PanelD_nested_roc.pdf"), width=3.83, height=4); print(p_roc); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig3_PanelE_SHAP_contrib.pdf"),width=3.83, height=4); print(p_shap); dev.off()

# ── Assemble ───────────────────────────────────────────────────────────────────
fig3 <- (p_wgcna | p_comp) / (p_arm | p_roc | p_shap) + plot_layout(heights = c(1, 1.1))
save_fig(fig3, "Fig3_coherence_transfer", w = 11.5, h = 8.5)
message("=== Fig 3 done ===")
