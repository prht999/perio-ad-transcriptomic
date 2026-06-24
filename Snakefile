# ==============================================================================
# AD-PD Cross-Disease Concordance Pipeline — Snakemake Workflow v2.0
# Generated: 2026-06-09
# Purpose: Complete manuscript-ready pipeline from raw data → publication figures
# Usage:
#   snakemake -s Snakefile --cores 8                    (run pipeline)
#   snakemake -s Snakefile --cores 8 -n                 (dry-run)
#   snakemake -s Snakefile --cores 8 --forceall         (force re-run all)
#   snakemake -s Snakefile --cores 8 --dag | dot -Tpdf > dag.pdf
# ==============================================================================

import os
import yaml

# ── Load configuration ────────────────────────────────────────────────────────
configfile: "config.yaml"

# Fallback defaults if config.yaml missing
project_dir   = config.get("project_dir",   "D:/on going/project on the GO/ad-pd/pd-ad 3")
project_root  = config.get("project_root",  "D:/on going/project on the GO/ad-pd")
data_dir      = config.get("data_dir",      "D:/on going/project on the GO/ad-pd/data")
output_dir    = config.get("output_dir",    "D:/on going/project on the GO/ad-pd/pd-ad 3/output")
processed_dir = config.get("processed_dir", "D:/on going/project on the GO/ad-pd/pd-ad 3/processed")
plot_dir      = config.get("plot_dir",      "D:/on going/project on the GO/ad-pd/pd-ad 3/plots")
script_dir    = config.get("script_dir",    "D:/on going/project on the GO/ad-pd/pd-ad 3/scripts")
log_dir       = config.get("log_dir",       "D:/on going/project on the GO/ad-pd/pd-ad 3/logs")
result_dir    = config.get("result_dir",    "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10")
rscript       = config.get("rscript",       "D:/R.lib/R-4.4.1/bin/Rscript.exe")
sc_obj        = config.get("sc_rnaseq_object", "D:/on going/project on the GO/ML重来2/1.生信部分/生信2.0/SC/SC3.1/output/step1/Step4_Annotation/checkpoint/seurat_sc_8pop_clean.rds")

# Ensure directories exist
os.makedirs(output_dir, exist_ok=True)
os.makedirs(processed_dir, exist_ok=True)
os.makedirs(plot_dir, exist_ok=True)
os.makedirs(log_dir, exist_ok=True)
os.makedirs(f"{result_dir}/figures", exist_ok=True)
os.makedirs(f"{result_dir}/tables", exist_ok=True)
os.makedirs(f"{result_dir}/output", exist_ok=True)
os.makedirs(f"{result_dir}/logs", exist_ok=True)
os.makedirs(f"{script_dir}/figures", exist_ok=True)


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 0 — QC, Preprocessing, ComBat Harmonization
# ═══════════════════════════════════════════════════════════════════════════════
rule step0_qc:
    input:
        script = f"{script_dir}/00_step0_qc.R",
        gse10334_expr  = f"{data_dir}/GSE10334/GSE10334.normalize.txt",
        gse10334_clin  = f"{data_dir}/GSE10334/clinical.xlsx",
        gse10334_s1    = f"{data_dir}/GSE10334/GSE10334_s1.txt",
        gse10334_s2    = f"{data_dir}/GSE10334/GSE10334_s2.txt",
        gse16134_expr  = f"{data_dir}/GSE16134/GSE16134_normalize.txt",
        gse16134_s1    = f"{data_dir}/GSE16134/GSE16134_s1.txt",
        gse16134_s2    = f"{data_dir}/GSE16134/GSE16134_s2.txt",
        gse122063_expr = f"{data_dir}/GSE122063/geneMatrix.txt",
        gse122063_clin = f"{data_dir}/GSE122063/clinical 063.xlsx",
        gse122063_s1   = f"{data_dir}/GSE122063/GSE122063_s1.txt",
        gse122063_s2   = f"{data_dir}/GSE122063/GSE122063_s2.txt",
        gse132903_expr = f"{data_dir}/alzheimer_GSE132903/geneMatrix.txt",
        gse132903_s1   = f"{data_dir}/alzheimer_GSE132903/GSE132903_s1.txt",
        gse132903_s2   = f"{data_dir}/alzheimer_GSE132903/GSE132903_s2.txt",
    output:
        expand(f"{output_dir}/00_{{f}}.csv",
               f=["QC_report", "sample_accounting", "gene_space", "covariate_availability"]),
        expand(f"{processed_dir}/{{c}}_expr_filtered.rds",
               c=["GSE10334", "GSE16134", "GSE122063", "GSE132903"]),
        expand(f"{processed_dir}/{{d}}_combat_harmonized.rds", d=["PD", "AD"]),
        expand(f"{processed_dir}/{{d}}_precombat_merged.rds", d=["PD", "AD"]),
        expand(f"{plot_dir}/{{c}}_PCA_outliers.pdf",
               c=["GSE10334", "GSE16134", "GSE122063", "GSE132903"]),
        expand(f"{plot_dir}/{{d}}_ComBat_PCA.pdf", d=["PD", "AD"]),
    log:    f"{log_dir}/step0_qc.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 1 — Differential Expression & Within-Disease Validation
# ═══════════════════════════════════════════════════════════════════════════════
rule step1_de:
    input:
        script    = f"{script_dir}/01_step1_de.R",
        gse10334  = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse16134  = f"{processed_dir}/GSE16134_expr_filtered.rds",
        gse122063 = f"{processed_dir}/GSE122063_expr_filtered.rds",
        gse132903 = f"{processed_dir}/GSE132903_expr_filtered.rds",
    output:
        expand(f"{output_dir}/01_{{d}}_{{t}}.csv",
               d=["PD","AD"], t=["discovery_full","validated_degs","validated_deg_list"]),
        f"{output_dir}/01_validation_summary.csv",
        f"{output_dir}/01_covariate_report.csv",
        expand(f"{plot_dir}/01_{{d}}_{{p}}.pdf",
               d=["PD","AD"], p=["volcano","validation_scatter"]),
    log:    f"{log_dir}/step1_de.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 2 — Cross-Disease Concordance & 29-Gene Shared Signature
# ═══════════════════════════════════════════════════════════════════════════════
rule step2_concordance:
    input:
        script      = f"{script_dir}/02_step2_concordance.R",
        pd_disc     = f"{output_dir}/01_PD_discovery_full.csv",
        ad_disc     = f"{output_dir}/01_AD_discovery_full.csv",
        pd_val_list = f"{output_dir}/01_PD_validated_deg_list.csv",
        ad_val_list = f"{output_dir}/01_AD_validated_deg_list.csv",
        gse10334    = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse16134    = f"{processed_dir}/GSE16134_expr_filtered.rds",
        gse122063   = f"{processed_dir}/GSE122063_expr_filtered.rds",
        gse132903   = f"{processed_dir}/GSE132903_expr_filtered.rds",
    output:
        f"{output_dir}/02_shared_signature.csv",
        f"{output_dir}/02_overlap_stats.txt",
        f"{output_dir}/02_permutation_result.txt",
        f"{output_dir}/02_hypergeometric_result.txt",
        f"{output_dir}/02_effect_size_concordance.txt",
        f"{plot_dir}/02_concordance_scatter.pdf",
        f"{plot_dir}/02_permutation_null.pdf",
    log:    f"{log_dir}/step2_concordance.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 3 — PPI Network Connectivity
# ═══════════════════════════════════════════════════════════════════════════════
rule step3_ppi:
    input:
        script       = f"{script_dir}/03_step3_ppi.R",
        shared_sig   = f"{output_dir}/02_shared_signature.csv",
        null_edges   = f"{data_dir}/string_null_edges_50.rds",
        string_edges = f"{data_dir}/string_29_edges.csv",
    output:
        f"{output_dir}/03_string_edges.csv",
        f"{output_dir}/03_node_centrality.csv",
        f"{output_dir}/03_modules.csv",
        f"{output_dir}/03_connectivity_test.txt",
        f"{plot_dir}/03_ppi_network.pdf",
        f"{plot_dir}/03_connectivity_null.pdf",
        f"{plot_dir}/03_lcc_null.pdf",
    log:    f"{log_dir}/step3_ppi.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 4 — WGCNA Composition Control
# ═══════════════════════════════════════════════════════════════════════════════
rule step4_wgcna:
    input:
        script     = f"{script_dir}/04_step4_wgcna_composition.R",
        pd_combat  = f"{processed_dir}/PD_combat_harmonized.rds",
        ad_combat  = f"{processed_dir}/AD_combat_harmonized.rds",
        gse10334   = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse122063  = f"{processed_dir}/GSE122063_expr_filtered.rds",
        shared_sig = f"{output_dir}/02_shared_signature.csv",
    output:
        expand(f"{output_dir}/04_{{d}}_modules.csv", d=["PD","AD"]),
        expand(f"{output_dir}/04_{{d}}_module_trait.csv", d=["PD","AD"]),
        expand(f"{output_dir}/04_{{d}}_S_enrichment.txt", d=["PD","AD"]),
        f"{output_dir}/04_composition_scores.csv",
        f"{output_dir}/04_composition_adjusted_DE.csv",
        f"{output_dir}/04_composition_summary.txt",
        expand(f"{plot_dir}/04_{{d}}_soft_threshold.pdf", d=["PD","AD"]),
        expand(f"{plot_dir}/04_{{d}}_module_trait.pdf", d=["PD","AD"]),
        expand(f"{plot_dir}/04_{{d}}_composition_adjusted.pdf", d=["PD","AD"]),
    log:    f"{log_dir}/step4_wgcna.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 5 — Functional Enrichment (Locked Themes)
# ═══════════════════════════════════════════════════════════════════════════════
rule step5_enrichment:
    input:
        script     = f"{script_dir}/05_step5_enrichment_v2.R",
        gse10334   = f"{processed_dir}/GSE10334_expr_filtered.rds",
        shared_sig = f"{output_dir}/02_shared_signature.csv",
        comp_de    = f"{output_dir}/04_composition_adjusted_DE.csv",
    output:
        f"{output_dir}/05_enrichment_up.csv",
        f"{output_dir}/05_enrichment_down.csv",
        f"{output_dir}/05_enrichment_robust.csv",
        f"{output_dir}/05_enrichment_full29.csv",
        f"{output_dir}/05_DOWN_theme_lock.txt",
        f"{output_dir}/05_term_partition.txt",
        f"{plot_dir}/05_v2_enrichment_dotplot.pdf",
    log:    f"{log_dir}/step5_enrichment.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 6a — Signature Score Validation (AUC, Cross-Disease Transfer)
# ═══════════════════════════════════════════════════════════════════════════════
rule step6_classifier:
    input:
        script     = f"{script_dir}/06_step6_classifier.R",
        gse10334   = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse16134   = f"{processed_dir}/GSE16134_expr_filtered.rds",
        gse122063  = f"{processed_dir}/GSE122063_expr_filtered.rds",
        gse132903  = f"{processed_dir}/GSE132903_expr_filtered.rds",
        shared_sig = f"{output_dir}/02_shared_signature.csv",
        comp_de    = f"{output_dir}/04_composition_adjusted_DE.csv",
        sample_acc = f"{output_dir}/00_sample_accounting.csv",
    output:
        f"{output_dir}/06_within_disease_auroc.csv",
        f"{output_dir}/06_cross_disease_auroc.csv",
        f"{output_dir}/06_subprogram_auroc.csv",
        f"{output_dir}/06_composition_sensitivity.csv",
        f"{output_dir}/06_null_permutation.txt",
        f"{output_dir}/06_null_random_signature.txt",
        f"{plot_dir}/06_roc_cross_disease.pdf",
    log:    f"{log_dir}/step6_classifier.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 6b — Dropout Robustness Check
# ═══════════════════════════════════════════════════════════════════════════════
rule step6_dropout:
    input:
        script     = f"{script_dir}/06_step6_dropout_check.R",
        gse10334   = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse16134   = f"{processed_dir}/GSE16134_expr_filtered.rds",
        gse122063  = f"{processed_dir}/GSE122063_expr_filtered.rds",
        gse132903  = f"{processed_dir}/GSE132903_expr_filtered.rds",
        shared_sig = f"{output_dir}/02_shared_signature.csv",
    output:
        expand(f"{output_dir}/06_dropout_summary_{{t}}.txt", t=["val","disc"]),
        expand(f"{output_dir}/06_leave_one_out_{{t}}.csv", t=["val","disc"]),
        expand(f"{output_dir}/06_per_gene_{{t}}.csv", t=["val","disc"]),
        expand(f"{output_dir}/06_dropout_variance_curve_{{t}}.csv", t=["val","disc"]),
        expand(f"{output_dir}/06_dropout_composition_curve_{{t}}.csv", t=["val","disc"]),
        f"{plot_dir}/06_dropout_combined.pdf",
        f"{plot_dir}/06_dropout_leave_one_out.pdf",
    log:    f"{log_dir}/step6_dropout.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 7a — Panel Nomination (score all 29 genes on C1-C6 criteria)
# ═══════════════════════════════════════════════════════════════════════════════
rule step7_panel_nominate:
    input:
        script          = f"{script_dir}/07_step7_panel.R",
        shared_sig      = f"{output_dir}/02_shared_signature.csv",
        centrality      = f"{output_dir}/03_node_centrality.csv",
        ppi_modules     = f"{output_dir}/03_modules.csv",
        comp_de         = f"{output_dir}/04_composition_adjusted_DE.csv",
        pd_modules      = f"{output_dir}/04_PD_modules.csv",
        ad_modules      = f"{output_dir}/04_AD_modules.csv",
        pd_mod_trait    = f"{output_dir}/04_PD_module_trait.csv",
        ad_mod_trait    = f"{output_dir}/04_AD_module_trait.csv",
        per_gene_val    = f"{output_dir}/06_per_gene_val.csv",
        loo_val         = f"{output_dir}/06_leave_one_out_val.csv",
        dropout_sum_val = f"{output_dir}/06_dropout_summary_val.txt",
        enrich_up       = f"{output_dir}/05_enrichment_up.csv",
        enrich_down     = f"{output_dir}/05_enrichment_down.csv",
        theme_lock      = f"{output_dir}/05_DOWN_theme_lock.txt",
        gse10334        = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse16134        = f"{processed_dir}/GSE16134_expr_filtered.rds",
        gse122063       = f"{processed_dir}/GSE122063_expr_filtered.rds",
        gse132903       = f"{processed_dir}/GSE132903_expr_filtered.rds",
        pd_val_list     = f"{output_dir}/01_PD_validated_deg_list.csv",
        ad_val_list     = f"{output_dir}/01_AD_validated_deg_list.csv",
    output:
        f"{output_dir}/07_candidate_scorecard.csv",
        f"{output_dir}/07_reference_stability_top50.csv",
        f"{plot_dir}/07_panel_heatmap.pdf",
        f"{plot_dir}/07_panel_score_barchart.pdf",
    log:    f"{log_dir}/step7_panel_nominate.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 7b — Lock Final 11-Gene Panel
# ═══════════════════════════════════════════════════════════════════════════════
rule step7_lock_panel:
    input:
        script             = f"{script_dir}/07_lock_panel.R",
        candidate_scorecard = f"{output_dir}/07_candidate_scorecard.csv",
    output:
        f"{output_dir}/07_panel_final.csv",
        f"{output_dir}/07_reference_genes.csv",
    log:    f"{log_dir}/step7_lock_panel.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 7c — Validate Locked Panel
# ═══════════════════════════════════════════════════════════════════════════════
rule step7_lock_validate:
    input:
        script     = f"{script_dir}/07_lock_validate.R",
        panel_final = f"{output_dir}/07_panel_final.csv",
        shared_sig  = f"{output_dir}/02_shared_signature.csv",
        comp_de     = f"{output_dir}/04_composition_adjusted_DE.csv",
        gse10334    = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse16134    = f"{processed_dir}/GSE16134_expr_filtered.rds",
        gse122063   = f"{processed_dir}/GSE122063_expr_filtered.rds",
        gse132903   = f"{processed_dir}/GSE132903_expr_filtered.rds",
    output:
        f"{output_dir}/07_panel_validation.csv",
        f"{output_dir}/07_panel_rationale.txt",
        f"{output_dir}/07_pipeline.dot",
        f"{plot_dir}/07_panel_validation_bar.pdf",
        f"{plot_dir}/07_panel_roc.pdf",
    log:    f"{log_dir}/step7_lock_validate.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 8 — Cell-Type & Spatial Localization (PD gingiva)
# ═══════════════════════════════════════════════════════════════════════════════
rule step8_celltype_spatial:
    input:
        script  = f"{script_dir}/08_step8_celltype_spatial.R",
        sc_obj  = sc_obj,
    output:
        f"{output_dir}/08_singlecell_expression.csv",
        f"{output_dir}/08_gene_celltype_classification.csv",
        f"{output_dir}/08_spatial_scores.csv",
        f"{output_dir}/08_spatial_sample_summary.csv",
        f"{output_dir}/08_spatial_auc.csv",
        f"{output_dir}/08_celltype_spatial_report.txt",
        f"{plot_dir}/08_singlecell_dotplot.pdf",
        f"{plot_dir}/08_compartment_heatmap.pdf",
        f"{plot_dir}/08_spatial_arm_boxplot.pdf",
    log:    f"{log_dir}/step8_celltype_spatial.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 9 — Task 2: Build Custom Signature Matrix from scRNA-seq
# ═══════════════════════════════════════════════════════════════════════════════
rule step9_task2_signature:
    input:
        script = f"{script_dir}/09_causal_inference/task2_signature_matrix.R",
        sc_obj = sc_obj,
    output:
        f"{output_dir}/09_causal_inference/09_custom_signature_gingiva.csv",
        f"{output_dir}/09_causal_inference/09_panel_genes_signature_profile.csv",
        f"{output_dir}/09_causal_inference/09_panel_full_expression_profile.csv",
        f"{output_dir}/09_causal_inference/09_full_mean_expression_all_genes.csv",
        f"{output_dir}/09_causal_inference/09_celltype_counts.csv",
    log:    f"{log_dir}/step9_task2_signature.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# Fix filename mismatch: task2→task3 bridge
rule fix_task2_filename:
    input:  f"{output_dir}/09_causal_inference/09_full_mean_expression_all_genes.csv"
    output: f"{output_dir}/09_causal_inference/09_full_sct_mean_expression.csv"
    shell:  'cp "{input}" "{output}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 9 — Task 3: NNLS Deconvolution
# ═══════════════════════════════════════════════════════════════════════════════
rule step9_task3_deconvolution:
    input:
        script     = f"{script_dir}/09_causal_inference/task3_deconvolution.R",
        bulk_pd    = f"{processed_dir}/GSE10334_expr_filtered.rds",
        sig_matrix = f"{output_dir}/09_causal_inference/09_full_sct_mean_expression.csv",
    output:
        f"{output_dir}/09_causal_inference/09_deconvolution_fractions_GSE10334.csv",
        f"{plot_dir}/09_causal_inference/09_deconvolution_boxplot.pdf",
    log:    f"{log_dir}/step9_task3_deconvolution.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 9 — Task 4: Causal Mediation Analysis
# ═══════════════════════════════════════════════════════════════════════════════
rule step9_task4_mediation:
    input:
        script            = f"{script_dir}/09_causal_inference/task4_mediation.R",
        bulk_pd           = f"{processed_dir}/GSE10334_expr_filtered.rds",
        deconv_fractions  = f"{output_dir}/09_causal_inference/09_deconvolution_fractions_GSE10334.csv",
    output:
        f"{output_dir}/09_causal_inference/09_mediation_all_results.csv",
        f"{output_dir}/09_causal_inference/09_mediation_significant_results.csv",
        f"{output_dir}/09_causal_inference/09_mediation_input_data.csv",
    log:    f"{log_dir}/step9_task4_mediation.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 9 — Task 6: Integration & Causal Evidence Report
# ═══════════════════════════════════════════════════════════════════════════════
rule step9_task6_integration:
    input:
        script            = f"{script_dir}/09_causal_inference/task6_integration.R",
        deconv_fractions  = f"{output_dir}/09_causal_inference/09_deconvolution_fractions_GSE10334.csv",
        mediation_all     = f"{output_dir}/09_causal_inference/09_mediation_all_results.csv",
        sig_matrix        = f"{output_dir}/09_causal_inference/09_custom_signature_gingiva.csv",
        panel_sct         = f"{output_dir}/09_causal_inference/09_panel_genes_signature_profile.csv",
    output:
        f"{output_dir}/09_causal_inference/09_text_causal_evidence.md",
        f"{output_dir}/09_causal_inference/09_checkpoint_master.csv",
        f"{plot_dir}/09_causal_inference/09_figure_causal_inference_panel.pdf",
    log:    f"{log_dir}/step9_task6_integration.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 11 — ML Classifier: Leave-One-Disease-Out Nested CV + SHAP
# ═══════════════════════════════════════════════════════════════════════════════
rule step11_ml_classifier:
    input:
        script      = f"{script_dir}/11_step11_ml_classifier.R",
        pd_combat   = f"{processed_dir}/PD_combat_harmonized.rds",
        ad_combat   = f"{processed_dir}/AD_combat_harmonized.rds",
        panel_final = f"{output_dir}/07_panel_final.csv",
    output:
        f"{output_dir}/11_cross_disease_ml_auc.csv",
        f"{output_dir}/11_shap_summary_PD_to_AD.csv",
        f"{output_dir}/11_shap_summary_AD_to_PD.csv",
        f"{output_dir}/11_predictions_PD_to_AD.csv",
        f"{output_dir}/11_predictions_AD_to_PD.csv",
        f"{output_dir}/11_ml_classifier_report.txt",
        f"{plot_dir}/11_roc_cross_disease_nested_cv.pdf",
        f"{plot_dir}/11_shap_beeswarm_PD_to_AD.pdf",
        f"{plot_dir}/11_shap_beeswarm_AD_to_PD.pdf",
    log:    f"{log_dir}/step11_ml_classifier.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# STEP 12 — External Validation (Raw, Cross-Platform, Cross-Tissue)
# ═══════════════════════════════════════════════════════════════════════════════
rule step12_external_validation:
    input:
        script      = f"{script_dir}/12_step12_external_validation.R",
        gse10334    = f"{processed_dir}/GSE10334_expr_filtered.rds",
        gse16134    = f"{processed_dir}/GSE16134_expr_filtered.rds",
        gse122063   = f"{processed_dir}/GSE122063_expr_filtered.rds",
        gse132903   = f"{processed_dir}/GSE132903_expr_filtered.rds",
        panel_final = f"{output_dir}/07_panel_final.csv",
    output:
        f"{output_dir}/12_external_validation_auc.csv",
        f"{output_dir}/12_external_validation_report.txt",
        f"{output_dir}/12_shap_PDdisc_to_ADval.csv",
        f"{output_dir}/12_shap_ADdisc_to_PDval.csv",
        f"{output_dir}/12_predictions_PDdisc_to_ADval.csv",
        f"{output_dir}/12_predictions_ADdisc_to_PDval.csv",
        f"{plot_dir}/12_roc_external_validation.pdf",
        f"{plot_dir}/12_shap_beeswarm_PDdisc_to_ADval.pdf",
        f"{plot_dir}/12_shap_beeswarm_ADdisc_to_PDval.pdf",
    log:    f"{log_dir}/step12_external_validation.log"
    threads: 1
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# FIGURE ASSEMBLY — Manuscript figures from analysis outputs
# ═══════════════════════════════════════════════════════════════════════════════

rule fig1_study_design:
    input:
        script      = f"{script_dir}/figures/fig1_study_design.R",
        pd_disc     = f"{output_dir}/01_PD_discovery_full.csv",
        ad_disc     = f"{output_dir}/01_AD_discovery_full.csv",
        shared_sig  = f"{output_dir}/02_shared_signature.csv",
    output:
        expand(f"{result_dir}/figures/Fig1_study_design.{{ext}}", ext=["pdf","tiff","png"]),
    log:    f"{log_dir}/fig1_study_design.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


rule fig2_two_arm:
    input:
        script          = f"{script_dir}/figures/fig2_two_arm.R",
        shared_sig      = f"{output_dir}/02_shared_signature.csv",
        perm_result     = f"{output_dir}/02_permutation_result.txt",
        enrich_up       = f"{output_dir}/05_enrichment_up.csv",
        enrich_down     = f"{output_dir}/05_enrichment_down.csv",
    output:
        expand(f"{result_dir}/figures/Fig2_two_arm.{{ext}}", ext=["pdf","tiff","png"]),
    log:    f"{log_dir}/fig2_two_arm.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


rule fig3_coherence_transfer:
    input:
        script         = f"{script_dir}/figures/fig3_coherence_transfer.R",
        pd_mod_trait   = f"{output_dir}/04_PD_module_trait.csv",
        ad_mod_trait   = f"{output_dir}/04_AD_module_trait.csv",
        comp_sens      = f"{output_dir}/06_composition_sensitivity.csv",
        sub_auc        = f"{output_dir}/06_subprogram_auroc.csv",
        pred_pd2ad     = f"{output_dir}/11_predictions_PD_to_AD.csv",
        pred_ad2pd     = f"{output_dir}/11_predictions_AD_to_PD.csv",
        shap_pd2ad     = f"{output_dir}/11_shap_summary_PD_to_AD.csv",
        shap_ad2pd     = f"{output_dir}/11_shap_summary_AD_to_PD.csv",
    output:
        expand(f"{result_dir}/figures/Fig3_coherence_transfer.{{ext}}", ext=["pdf","tiff","png"]),
    log:    f"{log_dir}/fig3_coherence_transfer.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


rule fig4_celltype_spatial:
    input:
        script             = f"{script_dir}/figures/fig4_celltype_spatial.R",
        sc_expr            = f"{output_dir}/08_singlecell_expression.csv",
        gene_class         = f"{output_dir}/08_gene_celltype_classification.csv",
        centrality         = f"{output_dir}/03_node_centrality.csv",
        comp_de            = f"{output_dir}/04_composition_adjusted_DE.csv",
        spatial_scores     = f"{output_dir}/08_spatial_scores.csv",
    output:
        expand(f"{result_dir}/figures/Fig4_celltype_spatial.{{ext}}", ext=["pdf","tiff","png"]),
    log:    f"{log_dir}/fig4_celltype_spatial.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


rule fig5_external_validation:
    input:
        script         = f"{script_dir}/figures/fig5_external_validation.R",
        ext_auc        = f"{output_dir}/12_external_validation_auc.csv",
        shap_pd2ad     = f"{output_dir}/12_shap_PDdisc_to_ADval.csv",
        shap_ad2pd     = f"{output_dir}/12_shap_ADdisc_to_PDval.csv",
        pred_pd2ad     = f"{output_dir}/12_predictions_PDdisc_to_ADval.csv",
        pred_ad2pd     = f"{output_dir}/12_predictions_ADdisc_to_PDval.csv",
    output:
        expand(f"{result_dir}/figures/Fig5_external_validation.{{ext}}", ext=["pdf","tiff","png"]),
    log:    f"{log_dir}/fig5_external_validation.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


rule fig6_mediation:
    input:
        script            = f"{script_dir}/figures/fig6_mediation.R",
        deconv_fractions  = f"{output_dir}/09_causal_inference/09_deconvolution_fractions_GSE10334.csv",
        mediation_all     = f"{output_dir}/09_causal_inference/09_mediation_all_results.csv",
    output:
        expand(f"{result_dir}/figures/Fig6_mediation.{{ext}}", ext=["pdf","tiff","png"]),
    log:    f"{log_dir}/fig6_mediation.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


rule fig_supplementary:
    input:
        script            = f"{script_dir}/figures/fig_supplementary.R",
        sample_acc        = f"{output_dir}/00_sample_accounting.csv",
        gene_space        = f"{output_dir}/00_gene_space.csv",
        cov_avail         = f"{output_dir}/00_covariate_availability.csv",
        ml_auc            = f"{output_dir}/11_cross_disease_ml_auc.csv",
        comp_sens         = f"{output_dir}/06_composition_sensitivity.csv",
        shap_pd2ad_int    = f"{output_dir}/11_shap_summary_PD_to_AD.csv",
        shap_pd2ad_ext    = f"{output_dir}/12_shap_PDdisc_to_ADval.csv",
        ext_auc           = f"{output_dir}/12_external_validation_auc.csv",
        sc_expr           = f"{output_dir}/08_singlecell_expression.csv",
        spatial_auc       = f"{output_dir}/08_spatial_auc.csv",
        spatial_sample    = f"{output_dir}/08_spatial_sample_summary.csv",
        sig_matrix        = f"{output_dir}/09_causal_inference/09_custom_signature_gingiva.csv",
        mediation_all     = f"{output_dir}/09_causal_inference/09_mediation_all_results.csv",
        deconv_fractions  = f"{output_dir}/09_causal_inference/09_deconvolution_fractions_GSE10334.csv",
        val_summary       = f"{output_dir}/01_validation_summary.csv",
        pd_mod_trait      = f"{output_dir}/04_PD_module_trait.csv",
        enrich_up         = f"{output_dir}/05_enrichment_up.csv",
        enrich_down       = f"{output_dir}/05_enrichment_down.csv",
    output:
        expand(f"{result_dir}/figures/fig_s{{n}}_{{name}}.{{ext}}",
               n=[1,2,3,4,5,6],
               name=["qc_batch","ml_detail","shap_auc_detail","scrna_spatial_detail",
                     "signature_mediation_detail","deg_wgcna_detail"],
               ext=["pdf","tiff","png"]),
    log:    f"{log_dir}/fig_supplementary.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


rule supplementary_tables:
    input:
        script            = f"{script_dir}/figures/fig_supplementary_tables.R",
        sample_acc        = f"{output_dir}/00_sample_accounting.csv",
        pd_disc           = f"{output_dir}/01_PD_discovery_full.csv",
        pd_val_degs       = f"{output_dir}/01_PD_validated_degs.csv",
        ad_disc           = f"{output_dir}/01_AD_discovery_full.csv",
        ad_val_degs       = f"{output_dir}/01_AD_validated_degs.csv",
        shared_sig        = f"{output_dir}/02_shared_signature.csv",
        centrality        = f"{output_dir}/03_node_centrality.csv",
        modules           = f"{output_dir}/03_modules.csv",
        comp_de           = f"{output_dir}/04_composition_adjusted_DE.csv",
        enrich_full       = f"{output_dir}/05_enrichment_full29.csv",
        enrich_robust     = f"{output_dir}/05_enrichment_robust.csv",
        scorecard         = f"{output_dir}/07_candidate_scorecard.csv",
        ref_genes         = f"{output_dir}/07_reference_stability_top50.csv",
        panel_final       = f"{output_dir}/07_panel_final.csv",
        panel_rationale   = f"{output_dir}/07_panel_rationale.txt",
        cross_auc         = f"{output_dir}/06_cross_disease_auroc.csv",
        within_auc        = f"{output_dir}/06_within_disease_auroc.csv",
        sub_auc           = f"{output_dir}/06_subprogram_auroc.csv",
        panel_val         = f"{output_dir}/07_panel_validation.csv",
        ml_auc            = f"{output_dir}/11_cross_disease_ml_auc.csv",
        ext_auc           = f"{output_dir}/12_external_validation_auc.csv",
        pred_pd2ad        = f"{output_dir}/11_predictions_PD_to_AD.csv",
        pred_ad2pd        = f"{output_dir}/11_predictions_AD_to_PD.csv",
        shap_pd2ad        = f"{output_dir}/11_shap_summary_PD_to_AD.csv",
        shap_ad2pd        = f"{output_dir}/11_shap_summary_AD_to_PD.csv",
        pred_ext_pd2ad    = f"{output_dir}/12_predictions_PDdisc_to_ADval.csv",
        pred_ext_ad2pd    = f"{output_dir}/12_predictions_ADdisc_to_PDval.csv",
        mediation_all     = f"{output_dir}/09_causal_inference/09_mediation_all_results.csv",
        deconv_fractions  = f"{output_dir}/09_causal_inference/09_deconvolution_fractions_GSE10334.csv",
        gene_class        = f"{output_dir}/08_gene_celltype_classification.csv",
    output:
        expand(f"{result_dir}/tables/ST{{n}}_{{name}}.csv",
               n=range(1,19),
               name=["cohort_characteristics","pd_full_deg","ad_full_deg",
                     "shared_signature","ppi_network","composition_adjusted_de",
                     "full_enrichment","robust_enrichment","candidate_scorecard",
                     "reference_genes","locked_panel","auroc_summary",
                     "ml_predictions","shap_summary","external_predictions",
                     "mediation_all","deconvolution_fractions","celltype_classification"]),
    log:    f"{log_dir}/supplementary_tables.log"
    shell:  '"{rscript}" "{input.script}" 2>&1 | tee "{log}"'


# ═══════════════════════════════════════════════════════════════════════════════
# COLLECT ALL RESULTS
# ═══════════════════════════════════════════════════════════════════════════════
rule collect_results:
    input:
        rules.fig1_study_design.output,
        rules.fig2_two_arm.output,
        rules.fig3_coherence_transfer.output,
        rules.fig4_celltype_spatial.output,
        rules.fig5_external_validation.output,
        rules.fig6_mediation.output,
        rules.fig_supplementary.output,
        rules.supplementary_tables.output,
    output:
        touch(f"{result_dir}/_PIPELINE_COMPLETE.txt"),
    shell:
        'cp -r "{output_dir}"/* "{result_dir}/output/" 2>/dev/null; '
        'cp -r "{plot_dir}"/* "{result_dir}/plots/" 2>/dev/null; '
        'cp -r "{log_dir}"/*.log "{result_dir}/logs/" 2>/dev/null; '
        'echo "AD-PD Pipeline complete: $(date)" > "{output}"'


# ═══════════════════════════════════════════════════════════════════════════════
# TARGET: ALL
# ═══════════════════════════════════════════════════════════════════════════════
rule all:
    input:
        f"{result_dir}/_PIPELINE_COMPLETE.txt"
