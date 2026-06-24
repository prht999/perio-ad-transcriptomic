# ============================================================
# Task 1: TwoSampleMR — Blood eQTL → Alzheimer's / Parkinson's GWAS
# AD-PD Cross-Disease Causal Inference Module
# ============================================================
# Two paths:
#   A) IEU OpenGWAS API (requires token from https://api.opengwas.io)
#   B) Local GWAS + eQTLGen files (requires manual download)
# ============================================================

suppressMessages({
  library(TwoSampleMR)
  library(ieugwasr)
  library(org.Hs.eg.db)
  library(dplyr)
})

set.seed(20240608)

OUT_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output/09_causal_inference"

# ── Panel genes ──
PANEL_GENES <- c("PPBP","CSF1R","SOCS3","RGS1","TCIRG1",
                 "ELOVL4","ALOX12B","PIGW","GDA","ANKRD29","CD14")

# Ensembl IDs
ensembl_ids <- mapIds(org.Hs.eg.db, PANEL_GENES, "ENSEMBL", "SYMBOL", multiVals = "first")
ensembl_ids <- ensembl_ids[!is.na(ensembl_ids)]

cat("Panel genes with Ensembl IDs:\n")
for (g in names(ensembl_ids)) {
  cat(sprintf("  %-10s -> %s\n", g, ensembl_ids[g]))
}

# ── Check IEU API access ──
cat("\n── Checking IEU OpenGWAS API ──\n")

has_ieu_access <- FALSE
tryCatch({
  # Try to get or verify token
  token <- ieugwasr::get_access_token()
  cat(sprintf("  Token found: %s...\n", substr(token, 1, 20)))
  has_ieu_access <- TRUE
}, error = function(e) {
  cat("  No API token found.\n")
  cat("  To use IEU API: visit https://api.opengwas.io to get a free token,\n")
  cat("  then run: ieugwasr::get_access_token() in R.\n")
})

# Known IEU GWAS IDs for Alzheimer's and Parkinson's
# AD: ieu-b-2 = Kunkle 2019 (n=63,926)
# PD: ebi-a-GCST009028 or ieu-b-7 = Nalls 2019
AD_GWAS_ID <- "ieu-b-2"
PD_GWAS_ID <- "ieu-b-7"  # most complete PD GWAS in IEU

cat(sprintf("\nTarget GWAS IDs:\n  AD: %s\n  PD: %s\n", AD_GWAS_ID, PD_GWAS_ID))

# ── Method A: IEU API (if token available) ──
if (has_ieu_access) {
  cat("\n── METHOD A: IEU OpenGWAS API ──\n")

  iv_list <- list()

  for (g in names(ensembl_ids)) {
    ens <- ensembl_ids[g]
    ieu_id <- paste0("eqtl-a-", ens)
    cat(sprintf("\n  %s (%s, IEU: %s): ", g, ens, ieu_id))

    # Try to extract instruments
    inst <- tryCatch({
      extract_instruments(outcomes = ieu_id, p1 = 5e-8,
                          clump_kb = 10000, clump_r2 = 0.001)
    }, error = function(e) {
      # Try relaxed threshold
      tryCatch({
        extract_instruments(outcomes = ieu_id, p1 = 5e-6,
                            clump_kb = 10000, clump_r2 = 0.3)
      }, error = function(e2) NULL)
    })

    if (!is.null(inst) && nrow(inst) > 0) {
      inst$gene_symbol <- g
      iv_list[[g]] <- inst
      cat(sprintf("✓ %d SNPs", nrow(inst)))
    } else {
      cat("✗ no instruments")
    }
  }

  if (length(iv_list) > 0) {
    iv_all <- bind_rows(iv_list)
    cat(sprintf("\n\nTotal instruments across %d genes: %d\n", length(iv_list), nrow(iv_all)))

    # Extract outcomes
    cat("\nExtracting AD GWAS outcome data...\n")
    ad_out <- tryCatch(
      extract_outcome_data(snps = iv_all$SNP, outcomes = AD_GWAS_ID),
      error = function(e) NULL
    )

    cat("Extracting PD GWAS outcome data...\n")
    pd_out <- tryCatch(
      extract_outcome_data(snps = iv_all$SNP, outcomes = PD_GWAS_ID),
      error = function(e) NULL
    )

    # MR pipeline
    run_mr <- function(dat, label) {
      res <- mr(dat, method_list = c("mr_wald_ratio","mr_ivw",
                                      "mr_egger_regression","mr_weighted_median"))
      het <- mr_heterogeneity(dat)
      plt <- mr_pleiotropy_test(dat)
      stg <- directionality_test(dat)
      list(res = res, het = het, plt = plt, stg = stg, dat = dat, label = label)
    }

    all_mr <- list()
    if (!is.null(ad_out) && nrow(ad_out) > 0) {
      dat_ad <- harmonise_data(iv_all, ad_out)
      all_mr[["AD"]] <- run_mr(dat_ad, "AD")
    }
    if (!is.null(pd_out) && nrow(pd_out) > 0) {
      dat_pd <- harmonise_data(iv_all, pd_out)
      all_mr[["PD"]] <- run_mr(dat_pd, "PD")
    }

    # Combine results
    if (length(all_mr) > 0) {
      res_all <- bind_rows(lapply(all_mr, function(x) {
        df <- x$res
        df$disease <- x$label
        df
      }))
      res_all$FDR <- p.adjust(res_all$pval, method = "BH")

      write.csv(res_all, file.path(OUT_DIR, "09_mr_eqtl_all_results.csv"), row.names = FALSE)

      sig_res <- res_all %>%
        filter(FDR < 0.05, method == "Inverse variance weighted") %>%
        arrange(FDR)

      if (nrow(sig_res) > 0) {
        write.csv(sig_res, file.path(OUT_DIR, "09_mr_eqtl_significant_results.csv"), row.names = FALSE)
      }

      cat("\n=== MR SIGNIFICANT RESULTS (FDR < 0.05) ===\n")
      print(sig_res[, c("exposure","disease","b","se","pval","FDR")])

      # Save instruments for coloc
      saveRDS(all_mr, file.path(OUT_DIR, "09_mr_full_results.rds"))
    }
  } else {
    cat("\nNo eQTL instruments found for any panel gene.\n")
  }

} else {
  # ── Method B: Instructions for local data ──
  cat("\n── METHOD B: Local data path ──\n")
  cat("\nIEU API unavailable. To run MR locally, you need:\n\n")
  cat("1. eQTLGen cis-eQTL data:\n")
  cat("   Download from: https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/\n")
  cat("   File: 2019-12-11-cis-eQTLsFDR0.05-ProbeLevel.txt.gz (~10GB)\n\n")
  cat("2. Alzheimer's GWAS (one of):\n")
  cat("   - Bellenguez 2022: https://www.ebi.ac.uk/gwas/ (GCST90132260)\n")
  cat("   - Kunkle 2019: https://www.ebi.ac.uk/gwas/ (GCST007320)\n\n")
  cat("3. Parkinson's GWAS (one of):\n")
  cat("   - Nalls 2019: https://pdgenetics.org/resources\n")
  cat("   - Foo 2023 (Asian+European meta): https://www.ebi.ac.uk/gwas/\n\n")
  cat("Place files in: output/09_causal_inference/gwas/\n")
  cat("Then re-run this script with has_ieu_access = FALSE (local mode).\n")
}

# ── Checkpoint summary ──
cat("\n=== TASK 1 CHECKPOINT ===\n")
if (has_ieu_access && length(all_mr) > 0) {
  n_sig <- sum(res_all$FDR < 0.05, na.rm = TRUE)
  n_genes <- length(unique(res_all$exposure[res_all$FDR < 0.05]))
  cat(sprintf("Significant genes (FDR<0.05): %d genes, %d tests\n", n_genes, n_sig))
  cat(sprintf("Output: %s\n", file.path(OUT_DIR, "09_mr_eqtl_all_results.csv")))
} else {
  cat("MR analysis pending — requires IEU API token or local GWAS data download.\n")
  cat("Action needed: obtain IEU token from https://api.opengwas.io OR download local GWAS files.\n")
}
