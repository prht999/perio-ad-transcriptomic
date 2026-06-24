#!/usr/bin/env Rscript
# fig4_celltype_spatial.R — Fig 4: Cellular and spatial basis (periodontal tissue)
# Layout: row1 (scRNA UMAP summary | DOWN dotplot), row2 (UP dotplot | PPI hubs), row3 (spatial scatter)

suppressMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(scales)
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
sc_expr      <- read.csv(file.path(DATA_DIR, "08_singlecell_expression.csv"), stringsAsFactors = FALSE)
gene_class   <- read.csv(file.path(DATA_DIR, "08_gene_celltype_classification.csv"), stringsAsFactors = FALSE)
centrality   <- read.csv(file.path(DATA_DIR, "03_node_centrality.csv"), stringsAsFactors = FALSE)
comp_de      <- read.csv(file.path(DATA_DIR, "04_composition_adjusted_DE.csv"), stringsAsFactors = FALSE)
spatial      <- read.csv(file.path(DATA_DIR, "08_spatial_scores.csv"), stringsAsFactors = FALSE)

# ── 4A: scRNA cell-type composition summary ────────────────────────────────────
# Create a bar chart of cell types and their representation
ct_summary <- sc_expr %>%
  group_by(cell_type) %>%
  summarise(n_genes = n(), mean_expr = mean(mean_expr, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_expr))

p_ct <- ggplot(ct_summary, aes(x = mean_expr, y = reorder(cell_type, mean_expr))) +
  geom_col(fill = C_skyblue, alpha = 0.75, width = 0.7) +
  geom_text(aes(label = paste0(n_genes, " genes")), hjust = -0.1, size = 2.5, family = "Arial", colour = "grey40") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(x = "Mean expression", y = NULL, title = "Cell-type composition — scRNA-seq (PD gingiva)") +
  theme_fig

# ── 4B: Metabolic-DOWN dotplot ─────────────────────────────────────────────────
down_genes <- gene_class$gene[gene_class$arm == "metabolic-DOWN" | gene_class$classification == "stromal"]
if (length(down_genes) == 0) down_genes <- c("ELOVL4", "PIGW", "GDA", "ANKRD29", "ALOX12B")

sc_down <- sc_expr[sc_expr$gene %in% down_genes, ]
if (nrow(sc_down) > 0) {
  sc_down$gene <- factor(sc_down$gene, levels = rev(sort(unique(sc_down$gene))))
  # Detect how many of the expected 5 were detected
  ndet <- length(unique(sc_down$gene))
  immune_ct <- sc_down[sc_down$cell_type %in% c("Leukocyte", "Macrophage", "Neutrophil", "Monocyte", "T cell", "B cell", "Plasma"), ]
  n_immune <- length(unique(immune_ct$gene))

  p_down_dot <- ggplot(sc_down, aes(x = gene, y = cell_type, size = pct_expressed, colour = mean_expr)) +
    geom_point() +
    scale_size_continuous(range = c(0.3, 5), name = "% expressed") +
    scale_colour_gradient(low = C_grey, high = C_blue, name = "Mean expr.") +
    annotate("text", x = -Inf, y = -Inf, hjust = -0.05, vjust = -1.2, size = 3.0, colour = C_vermilion, fontface = "bold",
             label = paste0(ndet, "/5 detected resident-stromal, ", n_immune, " immune")) +
    labs(x = NULL, y = NULL, title = "Metabolic-DOWN arm — single-cell expression") +
    theme_fig + theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "italic", size = 7.5),
                      legend.position = "right", legend.text = element_text(size = 7))
} else {
  p_down_dot <- ggplot() + annotate("text", x = 0, y = 0, label = "scRNA data unavailable", size = 5, colour = C_grey) + theme_void()
}

# ── 4C: Immune-UP dotplot ──────────────────────────────────────────────────────
up_genes <- gene_class$gene[gene_class$arm == "immune-UP" | gene_class$classification == "leukocyte"]
if (length(up_genes) == 0) up_genes <- c("CSF1R", "RGS1", "TCIRG1", "PPBP", "SOCS3")

sc_up <- sc_expr[sc_expr$gene %in% up_genes, ]
if (nrow(sc_up) > 0) {
  sc_up$gene <- factor(sc_up$gene, levels = rev(sort(unique(sc_up$gene))))
  p_up_dot <- ggplot(sc_up, aes(x = gene, y = cell_type, size = pct_expressed, colour = mean_expr)) +
    geom_point() +
    scale_size_continuous(range = c(0.3, 5), name = "% expressed") +
    scale_colour_gradient(low = C_grey, high = C_vermilion, name = "Mean expr.") +
    annotate("text", x = -Inf, y = -Inf, hjust = -0.05, vjust = -1.2, size = 2.8, colour = "grey40",
             label = expression(PPBP~"(platelet under-recovery),"~SOCS3~"(broad/inducible)")) +
    labs(x = NULL, y = NULL, title = "Immune-UP arm — single-cell expression") +
    theme_fig + theme(axis.text.x = element_text(angle = 35, hjust = 1, face = "italic", size = 7.5),
                      legend.position = "right", legend.text = element_text(size = 7))
} else {
  p_up_dot <- ggplot() + annotate("text", x = 0, y = 0, label = "scRNA data unavailable", size = 5, colour = C_grey) + theme_void()
}

# ── 4D: PPI hubs composition demotion ─────────────────────────────────────────
# Merge centrality with composition-correlation
comp_merge <- merge(centrality, comp_de[, c("gene", "comp_cor", "logFC_attenuation")], by = "gene", all.x = TRUE)
comp_merge$hub <- comp_merge$hub %in% c(TRUE, "TRUE", "yes", "Yes", 1)
comp_merge$arm <- ifelse(comp_merge$gene %in% up_genes, "Immune-UP",
                  ifelse(comp_merge$gene %in% down_genes, "Metabolic-DOWN", "Other"))
p_hubs <- ggplot(comp_merge, aes(x = degree, y = comp_cor, colour = arm, size = betweenness)) +
  geom_point(alpha = 0.8) +
  geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted", colour = "grey50") +
  scale_colour_manual(values = c("Immune-UP" = C_vermilion, "Metabolic-DOWN" = C_blue, "Other" = C_grey)) +
  labs(x = "Degree (PPI)", y = "Composition correlation", title = "PPI hubs — composition demotion", colour = NULL, size = "Betweenness") +
  theme_fig + theme(legend.position = "right", legend.text = element_text(size = 7))

# ── 4E: Spatial arm anti-correlation ──────────────────────────────────────────
if (nrow(spatial) > 0 && all(c("up_score", "down_score") %in% names(spatial))) {
  spatial$condition <- ifelse(is.null(spatial$condition), "All", spatial$condition)
  # Sample for performance if large
  if (nrow(spatial) > 5000) spatial <- spatial[sample(nrow(spatial), 5000), ]
  r_overall <- cor(spatial$up_score, spatial$down_score, method = "spearman", use = "complete.obs")
  p_spatial <- ggplot(spatial, aes(x = up_score, y = down_score)) +
    geom_point(alpha = 0.15, size = 0.4, colour = C_grey) +
    geom_smooth(method = "lm", se = TRUE, colour = C_purple, linewidth = 0.7, fill = C_purple, alpha = 0.1) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.5, size = 3.0, colour = C_black,
             label = paste0("r = ", sprintf("%.2f", r_overall), " overall")) +
    labs(x = "Immune-UP arm score", y = "Metabolic-DOWN arm score",
         title = "Visium spatial — UP vs DOWN arm anti-correlation") + theme_fig
} else {
  p_spatial <- ggplot() + annotate("text", x = 0, y = 0, label = "Spatial data unavailable", size = 5, colour = C_grey) + theme_void()
}

# Save individual panels for figure composer
cairo_pdf(file.path(PANEL_DIR, "Fig4_PanelA_celltype_comp.pdf"), width=6, height=4); print(p_ct); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig4_PanelB_DOWN_dot.pdf"),     width=6, height=4); print(p_down_dot); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig4_PanelC_UP_dot.pdf"),       width=6, height=4); print(p_up_dot); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig4_PanelD_PPI_hubs.pdf"),     width=6, height=4); print(p_hubs); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig4_PanelE_spatial.pdf"),      width=12, height=4); print(p_spatial); dev.off()

# ── Assemble ───────────────────────────────────────────────────────────────────
fig4 <- (p_ct | p_down_dot) / (p_up_dot | p_hubs) / p_spatial +
  plot_layout(heights = c(1, 1, 1.2))
save_fig(fig4, "Fig4_celltype_spatial", w = 12, h = 12)
message("=== Fig 4 done ===")
