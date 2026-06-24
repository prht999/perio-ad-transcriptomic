#!/usr/bin/env Rscript
# fig_supplementary_tables.R — All supplementary tables (ST1–ST18)
# Output: formatted CSV files to result 6-10/tables/

suppressMessages({ library(dplyr); library(tidyr) })

OUT_DIR  <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/tables"
DATA_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output"
CAUSAL_D <- file.path(DATA_DIR, "09_causal_inference")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

safe_read <- function(path) {
  if (file.exists(path)) {
    d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    names(d) <- gsub('"', '', names(d))
    d
  } else NULL
}

write_table <- function(df, name) {
  fp <- file.path(OUT_DIR, name)
  write.csv(df, fp, row.names = FALSE, quote = TRUE)
  message("  ", name)
}

# ST1: Cohort characteristics
cat("\nST1: Cohort characteristics\n")
d <- safe_read(file.path(DATA_DIR, "00_sample_accounting.csv"))
if (!is.null(d)) {
  for (cn in grep("^n_", names(d), value = TRUE)) d[[cn]] <- as.numeric(d[[cn]])
  write_table(d, "ST1_cohort_characteristics.csv")
}

# ST2: PD full DEG list
cat("ST2: PD full DEG list\n")
d_pd_disc <- safe_read(file.path(DATA_DIR, "01_PD_discovery_full.csv"))
d_pd_val  <- safe_read(file.path(DATA_DIR, "01_PD_validated_degs.csv"))
if (!is.null(d_pd_disc)) {
  colnames(d_pd_disc)[1] <- "gene"
  write_table(d_pd_disc, "ST2_pd_discovery_full_deg.csv")
}
if (!is.null(d_pd_val)) write_table(d_pd_val, "ST2_pd_validated_degs.csv")

# ST3: AD full DEG list
cat("ST3: AD full DEG list\n")
d_ad_disc <- safe_read(file.path(DATA_DIR, "01_AD_discovery_full.csv"))
d_ad_val  <- safe_read(file.path(DATA_DIR, "01_AD_validated_degs.csv"))
if (!is.null(d_ad_disc)) {
  colnames(d_ad_disc)[1] <- "gene"
  write_table(d_ad_disc, "ST3_ad_discovery_full_deg.csv")
}
if (!is.null(d_ad_val)) write_table(d_ad_val, "ST3_ad_validated_degs.csv")

# ST4: Shared 29-gene signature
cat("ST4: Shared signature\n")
d <- safe_read(file.path(DATA_DIR, "02_shared_signature.csv"))
if (!is.null(d)) write_table(d, "ST4_shared_signature.csv")

# ST5: PPI network
cat("ST5: PPI network\n")
d_cen <- safe_read(file.path(DATA_DIR, "03_node_centrality.csv"))
d_mod <- safe_read(file.path(DATA_DIR, "03_modules.csv"))
if (!is.null(d_cen)) write_table(d_cen, "ST5_ppi_centrality.csv")
if (!is.null(d_mod)) write_table(d_mod, "ST5_ppi_modules.csv")

# ST6: Composition-adjusted DE
cat("ST6: Composition-adjusted DE\n")
d <- safe_read(file.path(DATA_DIR, "04_composition_adjusted_DE.csv"))
if (!is.null(d)) write_table(d, "ST6_composition_adjusted_de.csv")

# ST7: Full enrichment
cat("ST7: Full enrichment\n")
d <- safe_read(file.path(DATA_DIR, "05_enrichment_full29.csv"))
if (!is.null(d)) write_table(d, "ST7_full_enrichment.csv")

# ST8: Robust enrichment
cat("ST8: Robust enrichment\n")
d <- safe_read(file.path(DATA_DIR, "05_enrichment_robust.csv"))
if (!is.null(d)) write_table(d, "ST8_robust_enrichment.csv")

# ST9: Candidate scorecard
cat("ST9: Candidate scorecard\n")
d <- safe_read(file.path(DATA_DIR, "07_candidate_scorecard.csv"))
if (!is.null(d)) write_table(d, "ST9_candidate_scorecard.csv")

# ST10: Reference genes
cat("ST10: Reference genes\n")
d <- safe_read(file.path(DATA_DIR, "07_reference_stability_top50.csv"))
if (!is.null(d)) write_table(d, "ST10_reference_genes.csv")

# ST11: Locked panel
cat("ST11: Locked panel\n")
d <- safe_read(file.path(DATA_DIR, "07_panel_final.csv"))
if (!is.null(d)) write_table(d, "ST11_locked_panel.csv")

# ST12: AUROC summary (aggregate from all sources)
cat("ST12: AUROC summary\n")
auc_files <- c(
  file.path(DATA_DIR, "06_cross_disease_auroc.csv"),
  file.path(DATA_DIR, "06_within_disease_auroc.csv"),
  file.path(DATA_DIR, "06_subprogram_auroc.csv"),
  file.path(DATA_DIR, "07_panel_validation.csv"),
  file.path(DATA_DIR, "11_cross_disease_ml_auc.csv"),
  file.path(DATA_DIR, "12_external_validation_auc.csv"))
auc_list <- lapply(auc_files, function(f) if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL)
auc_list <- auc_list[!sapply(auc_list, is.null)]
if (length(auc_list) > 0) {
  # Standardize and bind
  for (i in seq_along(auc_list)) {
    names(auc_list[[i]]) <- gsub('"', '', names(auc_list[[i]]))
    auc_list[[i]]$source_file <- basename(auc_files[i])
  }
  auc_all <- bind_rows(auc_list)
  write_table(auc_all, "ST12_auroc_summary.csv")
}

# ST13: ML predictions
cat("ST13: ML predictions\n")
d1 <- safe_read(file.path(DATA_DIR, "11_predictions_PD_to_AD.csv"))
d2 <- safe_read(file.path(DATA_DIR, "11_predictions_AD_to_PD.csv"))
if (!is.null(d1)) write_table(d1, "ST13_predictions_PD_to_AD.csv")
if (!is.null(d2)) write_table(d2, "ST13_predictions_AD_to_PD.csv")

# ST14: SHAP summary
cat("ST14: SHAP summary\n")
d1 <- safe_read(file.path(DATA_DIR, "11_shap_summary_PD_to_AD.csv"))
d2 <- safe_read(file.path(DATA_DIR, "11_shap_summary_AD_to_PD.csv"))
if (!is.null(d1)) write_table(d1, "ST14_shap_PD_to_AD.csv")
if (!is.null(d2)) write_table(d2, "ST14_shap_AD_to_PD.csv")

# ST15: External predictions
cat("ST15: External predictions\n")
d1 <- safe_read(file.path(DATA_DIR, "12_predictions_PDdisc_to_ADval.csv"))
d2 <- safe_read(file.path(DATA_DIR, "12_predictions_ADdisc_to_PDval.csv"))
if (!is.null(d1)) write_table(d1, "ST15_predictions_PDdisc_to_ADval.csv")
if (!is.null(d2)) write_table(d2, "ST15_predictions_ADdisc_to_PDval.csv")

# ST16: Mediation all results
cat("ST16: Mediation results\n")
d <- safe_read(file.path(CAUSAL_D, "09_mediation_all_results.csv"))
if (!is.null(d)) write_table(d, "ST16_mediation_all.csv")

# ST17: Deconvolution fractions
cat("ST17: Deconvolution fractions\n")
d <- safe_read(file.path(CAUSAL_D, "09_deconvolution_fractions_GSE10334.csv"))
if (!is.null(d)) write_table(d, "ST17_deconvolution_fractions.csv")

# ST18: Cell-type classification
cat("ST18: Cell-type classification\n")
d <- safe_read(file.path(DATA_DIR, "08_gene_celltype_classification.csv"))
if (!is.null(d)) write_table(d, "ST18_celltype_classification.csv")

message("\n=== All supplementary tables written to: ", OUT_DIR, " ===")
