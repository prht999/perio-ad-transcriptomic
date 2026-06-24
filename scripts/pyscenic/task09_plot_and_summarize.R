# task09_plot_and_summarize.R
# Analyze AUCell results, identify signature-associated regulons, test disease and
# cell-type differences, and generate heatmaps/dot plots.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(reshape2)
})

base_dir <- "D:/on going/project on the GO/ad-pd/pd-ad 3"
aucell_file <- file.path(base_dir, "output", "task09", "aucell_matrix.csv")
regulon_file <- file.path(base_dir, "scenic_output", "regulons.csv")
sig_file <- file.path(base_dir, "output", "02_shared_signature.csv")
out_dir <- file.path(base_dir, "output", "task09")

aucell <- read.csv(aucell_file, row.names = 1, check.names = FALSE)
regulons <- read.csv(regulon_file)
sig_df <- read.csv(sig_file)
gene_col <- if ("gene" %in% names(sig_df)) "gene" else "Gene"
sig_genes <- sig_df[[gene_col]]
metabolic_down <- c("ELOVL4", "ALOX12B", "PIGW", "GDA", "ANKRD29")

meta <- aucell[, c("CellID", "cell_type", "condition", "sample_id")]
auc_mtx <- as.matrix(aucell[, setdiff(names(aucell), c("CellID", "cell_type", "condition", "sample_id"))])
reg_names <- colnames(auc_mtx)

# Z-score per regulon across cells
auc_z <- apply(auc_mtx, 2, function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE))

# Mean z-score per cell type
ct_mean <- as.data.frame(auc_z) %>%
  mutate(cell_type = meta$cell_type) %>%
  group_by(cell_type) %>%
  summarise(across(everything(), mean, na.rm = TRUE)) %>%
  as.data.frame()
rownames(ct_mean) <- ct_mean$cell_type
ct_mean_mat <- as.matrix(ct_mean[, -1])

# Focus on fibroblasts and endothelial cells for ordering, but keep all cell types
focus_cell_types <- c("Fibroblasts", "Endothelial_cells")

# Identify top signature-associated regulons (especially metabolic-DOWN)
reg_top <- regulons %>%
  filter(n_signature_targets > 0) %>%
  arrange(desc(n_metabolic_down_targets), desc(n_signature_targets)) %>%
  head(30)

# Select top regulons for heatmap: top 30 by metabolic-DOWN targets, plus top by total signature targets
top_reg_heat <- regulons %>%
  filter(n_signature_targets > 0) %>%
  mutate(score = n_metabolic_down_targets * 10 + n_signature_targets) %>%
  arrange(desc(score)) %>%
  head(40) %>%
  pull(TF)

# Heatmap data: z-score by cell type for selected regulons
heat_mat <- t(ct_mean_mat[, top_reg_heat, drop = FALSE])

# Save heatmap PDF/PNG using ggplot2 tile
heat_df <- melt(heat_mat, varnames = c("Regulon", "cell_type"), value.name = "z_score")
heat_df$Regulon <- factor(heat_df$Regulon, levels = rownames(heat_mat))
heat_df$cell_type <- factor(heat_df$cell_type, levels = colnames(heat_mat))

p_heat <- ggplot(heat_df, aes(x = cell_type, y = Regulon, fill = z_score)) +
  geom_tile(color = "white", size = 0.1) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       name = "Mean z-score") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_blank()) +
  labs(title = "Regulon activity (z-score) by cell type",
       subtitle = "Top signature-associated regulons")

ggsave(file.path(out_dir, "regulon_activity_heatmap.pdf"), p_heat, width = 10, height = 12)
ggsave(file.path(out_dir, "regulon_activity_heatmap.png"), p_heat, width = 10, height = 12, dpi = 150)

# Bar/dot plot of top metabolic-DOWN regulons
top_meta <- regulons %>%
  filter(n_metabolic_down_targets > 0) %>%
  arrange(desc(n_metabolic_down_targets), desc(n_signature_targets)) %>%
  head(20)

p_dot <- ggplot(top_meta, aes(x = reorder(TF, n_metabolic_down_targets),
                              y = n_metabolic_down_targets,
                              color = n_signature_targets,
                              size = n_targets)) +
  geom_point() +
  coord_flip() +
  scale_color_gradient(low = "#74add1", high = "#d73027", name = "Signature\ntargets") +
  labs(x = "TF", y = "Metabolic-DOWN target count",
       title = "Top regulons linked to the metabolic-DOWN arm") +
  theme_minimal(base_size = 11) +
  guides(size = guide_legend(title = "Total targets"))

ggsave(file.path(out_dir, "top_regulons.pdf"), p_dot, width = 8, height = 7)
ggsave(file.path(out_dir, "top_regulons.png"), p_dot, width = 8, height = 7, dpi = 150)

# Statistical testing per regulon: Periodontitis vs Health (Wilcoxon)
# and strongest cell-type enrichment (mean AUC)
sig_results <- lapply(reg_names, function(tf) {
  x <- auc_mtx[, tf]
  # disease comparison
  healthy <- x[meta$condition == "Health"]
  disease <- x[meta$condition == "Periodontitis"]
  if (length(healthy) > 2 && length(disease) > 2) {
    w <- wilcox.test(disease, healthy)
    pval <- w$p.value
    direction <- if (mean(disease, na.rm = TRUE) > mean(healthy, na.rm = TRUE)) "higher_in_Periodontitis" else "higher_in_Health"
  } else {
    pval <- NA
    direction <- "insufficient_data"
  }
  # cell type with highest mean AUC
  ct_auc <- tapply(x, meta$cell_type, mean, na.rm = TRUE)
  top_ct <- names(which.max(ct_auc))
  data.frame(TF = tf, disease_pval = pval, disease_direction = direction, top_cell_type = top_ct,
             stringsAsFactors = FALSE)
})
sig_df_stat <- bind_rows(sig_results)

# Merge with regulon counts
summary <- regulons %>%
  left_join(sig_df_stat, by = "TF") %>%
  mutate(disease_association_note = sprintf("%s (Wilcoxon p=%.2e)", disease_direction, disease_pval),
         cell_type_enrichment = top_cell_type) %>%
  select(TF, n_targets, n_signature_targets, n_metabolic_down_targets,
         cell_type_enrichment, disease_association_note, disease_pval, disease_direction, top_cell_type) %>%
  arrange(desc(n_metabolic_down_targets), desc(n_signature_targets))

write.csv(summary, file.path(out_dir, "regulon_summary.csv"), row.names = FALSE)

# Print top 5 metabolic-DOWN regulons
cat("\nTop 5 regulons associated with metabolic-DOWN arm:\n")
print(summary %>%
        filter(n_metabolic_down_targets > 0) %>%
        head(5) %>%
        select(TF, n_targets, n_signature_targets, n_metabolic_down_targets,
               cell_type_enrichment, disease_direction, disease_pval))

cat("\nOutput files:\n")
cat(file.path(out_dir, "regulon_activity_heatmap.pdf"), "\n")
cat(file.path(out_dir, "regulon_activity_heatmap.png"), "\n")
cat(file.path(out_dir, "top_regulons.pdf"), "\n")
cat(file.path(out_dir, "top_regulons.png"), "\n")
cat(file.path(out_dir, "regulon_summary.csv"), "\n")
