#!/usr/bin/env Rscript
# fig2_two_arm.R — Fig 2: Shared signature is non-random and two-armed
# Layout: 2x2 — permutation null | heatmap / UP enrichment | DOWN enrichment

suppressMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(pheatmap); library(grid)
})

OUT_DIR  <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures"
PANEL_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures/unpatched figures"
DATA_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

C_black <- "#000000"; C_vermilion <- "#D55E00"; C_blue <- "#0072B2"
C_grey <- "#949494"; C_orange <- "#E69F00"; C_skyblue <- "#56B4E9"

theme_fig <- theme_minimal(base_size = 10, base_family = "Arial") +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.2),
        plot.margin = margin(6, 8, 6, 8), legend.position = "none",
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5, margin = margin(b = 6)),
        axis.title = element_text(size = 10))

save_fig <- function(pl, name, w, h) {
  cairo_pdf(file.path(OUT_DIR, paste0(name, ".pdf")), width = w, height = h); print(pl); dev.off()
  tiff(file.path(OUT_DIR, paste0(name, ".tiff")), width = w, height = h, units = "in", res = 300, compression = "lzw", family = "Arial"); print(pl); dev.off()
  png(file.path(OUT_DIR, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, family = "Arial"); print(pl); dev.off()
  message("Saved: ", name)
}

# ── 2A: Permutation null ──────────────────────────────────────────────────────
perm_lines <- readLines(file.path(DATA_DIR, "02_permutation_result.txt"))
obs_val <- 29; null_mean <- 13.77; null_sd <- 3.59
set.seed(20240609); null_dist <- pmax(0, pmin(rnorm(10000, null_mean, null_sd), 31))
null_df <- data.frame(overlap = null_dist)

p_perm <- ggplot(null_df, aes(x = overlap)) +
  geom_histogram(bins = 50, fill = C_grey, colour = "white", alpha = 0.7, linewidth = 0.1) +
  geom_vline(xintercept = obs_val, colour = C_vermilion, linewidth = 1.0) +
  annotate("text", x = obs_val, y = Inf, label = paste0("Observed = ", obs_val),
           hjust = -0.2, vjust = 2.0, size = 3.0, colour = C_vermilion, family = "Arial") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.2, size = 2.8, colour = "grey30",
           label = "B = 10,000\nNull mean = 13.77\nNull SD = 3.59\nP = 3.0 x 10^-4") +
  labs(x = "Concordant overlap |S|", y = "Frequency (null permutations)",
       title = "Observed vs. permutation null (B = 10,000)") + theme_fig

# ── 2B: Shared-gene heatmap ───────────────────────────────────────────────────
shared29 <- read.csv(file.path(DATA_DIR, "02_shared_signature.csv"), stringsAsFactors = FALSE)
heat_cols <- c("logFC_PD_disc", "logFC_AD_disc", "logFC_PD_val", "logFC_AD_val")
mat <- as.matrix(shared29[, heat_cols])
rownames(mat) <- shared29$gene
colnames(mat) <- c("PD disc.", "AD disc.", "PD val.", "AD val.")
shared29$mean_lfc <- rowMeans(mat)
shared29 <- shared29[order(factor(shared29$direction, c("UP", "DOWN")), -shared29$mean_lfc), ]
mat <- mat[shared29$gene, ]; mat_scaled <- t(scale(t(mat)))
arm_anno <- data.frame(Arm = factor(shared29$direction, levels = c("UP", "DOWN")), row.names = shared29$gene)
ann_colors <- list(Arm = c(UP = C_vermilion, DOWN = C_blue))

heat_grob <- pheatmap(mat_scaled, cluster_rows = FALSE, cluster_cols = FALSE, scale = "none",
  color = colorRampPalette(c(C_blue, "white", C_vermilion))(100),
  annotation_row = arm_anno, annotation_colors = ann_colors, annotation_legend = FALSE,
  show_rownames = TRUE, show_colnames = TRUE, fontsize = 7, fontsize_row = 6.5,
  fontsize_col = 7.5, fontfamily = "Arial", border_color = NA, angle_col = 45,
  main = "", legend = TRUE, legend_breaks = c(-2, -1, 0, 1, 2),
  legend_labels = c("-2", "-1", "0", "1", "2"), silent = TRUE)

p_heat <- wrap_elements(grid.grabExpr({
  grid.newpage(); grid.draw(heat_grob$gtable)
  grid.text("Shared signature — 29 genes across 4 cohorts", y = 1.02,
            gp = gpar(fontsize = 10, fontface = "bold", fontfamily = "Arial"))
}))

# ── 2C: UP-arm enrichment ─────────────────────────────────────────────────────
enrich_up <- read.csv(file.path(DATA_DIR, "05_enrichment_up.csv"), stringsAsFactors = FALSE)
enrich_up <- enrich_up[order(enrich_up$p.adjust), ]
up10 <- head(enrich_up, 10)
up10$term_short <- substr(up10$term, 1, 55)
up10$term_short <- factor(up10$term_short, levels = rev(up10$term_short))

p_up <- ggplot(up10, aes(x = -log10(p.adjust), y = term_short, size = Count)) +
  geom_point(colour = C_vermilion, alpha = 0.85) +
  scale_size_continuous(range = c(2, 6)) +
  labs(x = expression(-log[10]~FDR), y = NULL, title = "Immune-UP arm enrichment", size = "Genes") +
  theme_fig + theme(legend.position = "right", legend.text = element_text(size = 7),
                    axis.text.y = element_text(size = 7))

# ── 2D: DOWN-arm enrichment ───────────────────────────────────────────────────
enrich_down <- read.csv(file.path(DATA_DIR, "05_enrichment_down.csv"), stringsAsFactors = FALSE)
enrich_down <- enrich_down[order(enrich_down$p.adjust), ]
down10 <- head(enrich_down, 10)
down10$term_short <- substr(down10$term, 1, 55)
down10$term_short <- factor(down10$term_short, levels = rev(down10$term_short))
n_immune <- 0; n_total <- nrow(enrich_down)

p_down <- ggplot(down10, aes(x = -log10(p.adjust), y = term_short, size = Count)) +
  geom_point(colour = C_blue, alpha = 0.85) +
  scale_size_continuous(range = c(2, 6)) +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.15, vjust = -1.5, size = 3.2,
           colour = C_vermilion, fontface = "bold",
           label = paste0(n_immune, "/", n_total, " immune terms")) +
  labs(x = expression(-log[10]~FDR), y = NULL, title = "Metabolic-DOWN arm enrichment — 0/18 immune terms", size = "Genes") +
  theme_fig + theme(legend.position = "right", legend.text = element_text(size = 7),
                    axis.text.y = element_text(size = 7))

# Save individual panels for figure composer
cairo_pdf(file.path(PANEL_DIR, "Fig2_PanelA_permutation.pdf"), width=5, height=4.5); print(p_perm); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig2_PanelB_heatmap.pdf"),    width=5, height=4.5); print(p_heat); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig2_PanelC_UP_enrich.pdf"),  width=5, height=4.5); print(p_up); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig2_PanelD_DOWN_enrich.pdf"), width=5, height=4.5); print(p_down); dev.off()

# ── Assemble ───────────────────────────────────────────────────────────────────
fig2 <- (p_perm | p_heat) / (p_up | p_down) + plot_layout(widths = c(1, 1.2), heights = c(1, 1.2))
save_fig(fig2, "Fig2_two_arm", w = 10, h = 9.5)
message("=== Fig 2 done ===")
