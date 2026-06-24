#!/usr/bin/env Rscript
# fig1_study_design.R
# Fig 1 — Study design & cross-disease concordance
# Layout: concordance scatter (top, full-width) | PD volcano (bottom-left) | AD volcano (bottom-right)

suppressMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(ggrepel)
  library(scales)
})

OUT_DIR  <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures"
PANEL_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures/unpatched figures"
DATA_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

# Colour palette (Wong 2011, colourblind-friendly)
C_black    <- "#000000"; C_orange   <- "#E69F00"; C_skyblue  <- "#56B4E9"
C_green    <- "#009E73"; C_yellow   <- "#F0E442"; C_blue     <- "#0072B2"
C_vermilion <- "#D55E00"; C_purple  <- "#CC79A7"; C_grey     <- "#949494"

theme_fig <- theme_minimal(base_size = 10, base_family = "Arial") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.2),
        plot.margin = margin(6, 8, 6, 8),
        plot.title  = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 6)),
        axis.title  = element_text(size = 10), legend.position = "none")

save_fig <- function(pl, name, w, h) {
  cairo_pdf(file.path(OUT_DIR, paste0(name, ".pdf")), width = w, height = h); print(pl); dev.off()
  tiff(file.path(OUT_DIR, paste0(name, ".tiff")), width = w, height = h, units = "in", res = 300, compression = "lzw", family = "Arial"); print(pl); dev.off()
  png(file.path(OUT_DIR, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, family = "Arial"); print(pl); dev.off()
  message("Saved: ", name)
}

# ── Load data ──────────────────────────────────────────────────────────────────
pd_raw <- read.csv(file.path(DATA_DIR, "01_PD_discovery_full.csv"), stringsAsFactors = FALSE, check.names = FALSE)
colnames(pd_raw)[1] <- "gene"
ad_raw <- read.csv(file.path(DATA_DIR, "01_AD_discovery_full.csv"), stringsAsFactors = FALSE, check.names = FALSE)
colnames(ad_raw)[1] <- "gene"
shared29 <- read.csv(file.path(DATA_DIR, "02_shared_signature.csv"), stringsAsFactors = FALSE)
shared_genes <- shared29$gene

# ── Workflow schematic (text-based placeholder for drawio) ─────────────────────
p_schematic <- ggplot() +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "grey95", colour = C_grey, linewidth = 0.3) +
  annotate("text", x = 0.5, y = 0.94, label = "Study Design — Cross-Disease Transcriptomic Concordance",
           size = 4.5, fontface = "bold", family = "Arial", colour = C_black) +
  annotate("text", x = 0.12, y = 0.78, label = "Discovery Cohorts\nPD: GSE10334/16134 (gingiva, GPL570, n=548)\nAD: GSE122063/132903 (brain, GPL10558, n=324)",
           size = 2.8, hjust = 0, family = "Arial", colour = C_black) +
  annotate("text", x = 0.12, y = 0.58, label = "DEG Analysis\nlimma per disease → within-disease validation →\n29 shared-direction genes (16 UP, 13 DOWN)",
           size = 2.8, hjust = 0, family = "Arial", colour = C_black) +
  annotate("text", x = 0.12, y = 0.38, label = "Signature Characterization\nTwo-arm split: Immune-UP (5) + Metabolic-DOWN (5)\nLocked 11-gene panel (+CD14 control)",
           size = 2.8, hjust = 0, family = "Arial", colour = C_black) +
  annotate("text", x = 0.55, y = 0.78, label = "Cellular Origin (scRNA + Visium)\nPD gingiva, 10 cell types, 55μm resolution\nMetabolic-DOWN → resident stromal cells",
           size = 2.8, hjust = 0, family = "Arial", colour = C_black) +
  annotate("text", x = 0.55, y = 0.58, label = "External Validation\nCross-platform (GPL570↔GPL10558), no ComBat\nPD→AD AUC 0.748 | AD→PD AUC 0.913",
           size = 2.8, hjust = 0, family = "Arial", colour = C_black) +
  annotate("text", x = 0.55, y = 0.38, label = "Mediation Analysis\nNNLS deconvolution (836×10 signature)\nADE ≫ ACME — 0/10 cell types mediate",
           size = 2.8, hjust = 0, family = "Arial", colour = C_black) +
  annotate("segment", x = c(0.28, 0.28, 0.28), xend = c(0.50, 0.50, 0.50),
           y = c(0.78, 0.58, 0.38) + 0.02, yend = c(0.78, 0.58, 0.38) + 0.02,
           colour = C_grey, linewidth = 0.3,
           arrow = arrow(length = unit(0.08, "inches"), type = "closed")) +
  theme_void() + theme(plot.margin = margin(4, 8, 4, 8))

# ── Concordance scatter ────────────────────────────────────────────────────────
merged <- merge(pd_raw[, c("gene", "logFC", "P.Value", "adj.P.Val")],
                ad_raw[, c("gene", "logFC", "P.Value", "adj.P.Val")],
                by = "gene", suffixes = c("_PD", "_AD"), all = FALSE)
merged$in_signature <- merged$gene %in% shared_genes
spr <- cor.test(merged$logFC_PD, merged$logFC_AD, method = "spearman")

p_concord <- ggplot(merged, aes(x = logFC_PD, y = logFC_AD)) +
  geom_point(data = subset(merged, !in_signature), colour = C_grey, alpha = 0.12, size = 0.4, shape = 16) +
  geom_point(data = subset(merged, in_signature), colour = C_orange, alpha = 0.90, size = 1.0, shape = 16) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.6, colour = C_black, fill = C_grey, alpha = 0.12) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.6, size = 2.8, colour = C_black,
           label = paste0("rho == ", sprintf("%.3f", spr$estimate), "~~~P == ", sprintf("%.2e", spr$p.value)), parse = TRUE) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 3.6, size = 2.6, colour = "grey40",
           label = paste0("n = ", nrow(merged), " shared-universe genes | ", sum(merged$in_signature), " in signature")) +
  scale_x_continuous(breaks = pretty_breaks(6)) + scale_y_continuous(breaks = pretty_breaks(6)) +
  coord_fixed(ratio = 1) +
  labs(x = expression(PD~log[2]~fold~change), y = expression(AD~log[2]~fold~change),
       title = "Cross-disease effect-size concordance") + theme_fig

# ── PD volcano ─────────────────────────────────────────────────────────────────
pd_deg <- pd_raw; pd_deg$neglog10p <- -log10(pd_deg$P.Value); pd_deg$in_sig <- pd_deg$gene %in% shared_genes
pd_sig <- pd_deg[pd_deg$in_sig, ]; pd_sig <- pd_sig[order(-abs(pd_sig$logFC)), ]
pd_top5 <- head(pd_sig$gene, 5)
pd_deg$lab <- ifelse(pd_deg$gene %in% pd_top5 & pd_deg$in_sig, pd_deg$gene, "")

p_volc_pd <- ggplot(pd_deg, aes(x = logFC, y = neglog10p)) +
  geom_point(data = subset(pd_deg, !in_sig), colour = C_grey, alpha = 0.20, size = 0.4, shape = 16) +
  geom_point(data = subset(pd_deg, in_sig), colour = C_orange, alpha = 0.85, size = 0.9, shape = 16) +
  geom_text_repel(aes(label = lab), size = 2.5, fontface = "italic", colour = C_black,
                  max.overlaps = 20, box.padding = 0.25, min.segment.length = 0, segment.size = 0.2, family = "Arial") +
  geom_hline(yintercept = -log10(0.05), linewidth = 0.2, linetype = "dotted", colour = "grey50") +
  labs(x = expression(log[2]~fold~change), y = expression(-log[10]~italic(P)),
       title = "Periodontitis (PD) — Discovery DEGs") + theme_fig

# ── AD volcano ─────────────────────────────────────────────────────────────────
ad_deg <- ad_raw; ad_deg$neglog10p <- -log10(ad_deg$P.Value); ad_deg$in_sig <- ad_deg$gene %in% shared_genes
ad_sig <- ad_deg[ad_deg$in_sig, ]; ad_sig <- ad_sig[order(-abs(ad_sig$logFC)), ]
ad_top5 <- head(ad_sig$gene, 5)
ad_deg$lab <- ifelse(ad_deg$gene %in% ad_top5 & ad_deg$in_sig, ad_deg$gene, "")

p_volc_ad <- ggplot(ad_deg, aes(x = logFC, y = neglog10p)) +
  geom_point(data = subset(ad_deg, !in_sig), colour = C_grey, alpha = 0.20, size = 0.4, shape = 16) +
  geom_point(data = subset(ad_deg, in_sig), colour = C_skyblue, alpha = 0.85, size = 0.9, shape = 16) +
  geom_text_repel(aes(label = lab), size = 2.5, fontface = "italic", colour = C_black,
                  max.overlaps = 20, box.padding = 0.25, min.segment.length = 0, segment.size = 0.2, family = "Arial") +
  geom_hline(yintercept = -log10(0.05), linewidth = 0.2, linetype = "dotted", colour = "grey50") +
  labs(x = expression(log[2]~fold~change), y = expression(-log[10]~italic(P)),
       title = "Alzheimer Disease (AD) — Discovery DEGs") + theme_fig

# Save individual panels for figure composer
cairo_pdf(file.path(PANEL_DIR, "Fig1_PanelA_workflow.pdf"),    width=9.5, height=3.5); print(p_schematic); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig1_PanelB_PD_volcano.pdf"),  width=4.75, height=4.5); print(p_volc_pd); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig1_PanelC_AD_volcano.pdf"),  width=4.75, height=4.5); print(p_volc_ad); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig1_PanelD_concordance.pdf"), width=9.5, height=4.5); print(p_concord); dev.off()

# ── Assemble ───────────────────────────────────────────────────────────────────
fig1 <- p_schematic / p_concord / (p_volc_pd | p_volc_ad) + plot_layout(heights = c(0.55, 1, 1))
save_fig(fig1, "Fig1_study_design", w = 9.5, h = 12)
message("=== Fig 1 done ===")
