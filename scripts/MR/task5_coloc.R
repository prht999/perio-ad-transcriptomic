# ============================================================
# Task 5: Coloc Analysis — Blood eQTL × AD/PD GWAS
# Adapted from COLOC project coloc code
# AD-PD Cross-Disease Causal Inference Module
# ============================================================

suppressMessages({
  library(coloc)
  library(data.table)
  library(org.Hs.eg.db)
  library(dplyr)
})

set.seed(20240608)

OUT_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output/09_causal_inference"

# ── Config ──
PANEL_GENES <- c("PPBP","CSF1R","SOCS3","RGS1","TCIRG1",
                 "ELOVL4","ALOX12B","PIGW","GDA","ANKRD29","CD14")

WINDOW <- 500000  # ±500 kb around gene

# Target GWAS files (need to be downloaded)
AD_GWAS_FILE <- file.path(OUT_DIR, "gwas", "alzheimers_bellenguez2022.txt.gz")
PD_GWAS_FILE <- file.path(OUT_DIR, "gwas", "parkinsons_nalls2019.txt.gz")
EQTL_FILE    <- file.path(OUT_DIR, "gwas", "eqtlgen_cis_eqtl_panel_genes.txt.gz")

# ── Get gene coordinates (GRCh38) ──
cat("── Gene coordinates ──\n")
suppressMessages(library(biomaRt))
ensembl <- tryCatch(
  useMart("ensembl", dataset = "hsapiens_gene_ensembl"),
  error = function(e) NULL
)

if (!is.null(ensembl)) {
  coords <- getBM(
    attributes = c("hgnc_symbol","chromosome_name","start_position","end_position"),
    filters = "hgnc_symbol",
    values = PANEL_GENES,
    mart = ensembl
  )
  coords <- coords[coords$chromosome_name %in% as.character(1:22), ]
  cat(sprintf("  Retrieved coordinates for %d/%d genes\n", nrow(coords), length(PANEL_GENES)))
} else {
  # Fallback: hardcoded GRCh38 coordinates for panel genes
  cat("  biomaRt unavailable, using hardcoded GRCh38 coordinates\n")
  coords <- data.frame(
    hgnc_symbol = PANEL_GENES,
    chromosome_name = c("4","5","17","1","11","6","17","17","9","18","5"),
    start_position = c(7398000,149432854,78356000,190618000,68050000,
                       80714600,7981000,34892000,71959000,53070000,140013000),
    end_position = c(7400000,149492900,78380000,190635000,68075000,
                      80731400,7991000,34907000,72160000,53086000,140033000),
    stringsAsFactors = FALSE
  )
  # Note: these are approximate - use biomaRt for exact coordinates
}

write.csv(coords, file.path(OUT_DIR, "09_gene_coordinates.csv"), row.names = FALSE)

# ── Check data availability ──
cat("\n── Data availability ──\n")
cat(sprintf("AD GWAS:  %s %s\n", AD_GWAS_FILE, ifelse(file.exists(AD_GWAS_FILE), "✓ FOUND", "✗ MISSING")))
cat(sprintf("PD GWAS:  %s %s\n", PD_GWAS_FILE, ifelse(file.exists(PD_GWAS_FILE), "✓ FOUND", "✗ MISSING")))
cat(sprintf("eQTL:     %s %s\n", EQTL_FILE, ifelse(file.exists(EQTL_FILE), "✓ FOUND", "✗ MISSING")))

all_files_found <- file.exists(AD_GWAS_FILE) && file.exists(PD_GWAS_FILE) && file.exists(EQTL_FILE)

if (!all_files_found) {
  cat("\n── DATA DOWNLOAD REQUIRED ──\n")
  cat("Please download the following files and place them in:\n")
  cat(sprintf("  %s\n\n", file.path(OUT_DIR, "gwas")))
  cat("1. Alzheimer's GWAS (Bellenguez 2022):\n")
  cat("   https://www.ebi.ac.uk/gwas/ → search GCST90132260\n")
  cat("   Columns needed: SNP CHR BP A1 A2 BETA SE P N MAF\n\n")
  cat("2. Parkinson's GWAS (Nalls 2019):\n")
  cat("   https://pdgenetics.org/resources\n")
  cat("   Columns needed: SNP CHR BP A1 A2 BETA SE P N MAF\n\n")
  cat("3. eQTLGen blood cis-eQTL (subset for panel genes):\n")
  cat("   Download full file from: https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/\n")
  cat("   Then extract panel gene regions with:\n")
  cat("   awk 'NR==1 || FNR>1' ... | gzip > eqtlgen_cis_eqtl_panel_genes.txt.gz\n\n")
  cat("Once files are in place, re-run this script.\n")
}

# ── Coloc functions (adapted from COLOC project) ──

run_coloc_eqtl_gwas <- function(gwas_file, eqtl_file, gene_name, chr, start, end,
                                 s_case = 0.5, disease_label = "") {
  # Read GWAS region
  gwas <- tryCatch(
    fread(cmd = sprintf("zcat < %s", gwas_file)),
    error = function(e) fread(gwas_file)
  )

  # Standardize column names
  # Expected: CHR BP SNP A1 A2 BETA SE P N FRQ/MAF
  setnames(gwas, tolower(names(gwas)))
  if (!all(c("chr","bp","snp","beta","se","p") %in% names(gwas))) {
    cat(sprintf("  GWAS columns: %s\n", paste(names(gwas), collapse=", ")))
    cat("  WARNING: Expected chr,bp,snp,beta,se,p columns\n")
    return(NULL)
  }

  gwas_region <- gwas[chr == chr & bp >= start & bp <= end]
  if (nrow(gwas_region) < 10) {
    cat(sprintf("  <10 SNPs in GWAS region\n"))
    return(NULL)
  }

  # Read eQTL
  eqtl <- tryCatch(
    fread(cmd = sprintf("zcat < %s", eqtl_file)),
    error = function(e) fread(eqtl_file)
  )
  setnames(eqtl, tolower(names(eqtl)))

  # Filter eQTL for this gene
  if ("gene" %in% names(eqtl)) {
    eqtl_region <- eqtl[gene == gene_name & chr == chr & bp >= start & bp <= end]
  } else if ("genesymbol" %in% names(eqtl)) {
    eqtl_region <- eqtl[genesymbol == gene_name & chr == chr & bp >= start & bp <= end]
  } else {
    eqtl_region <- eqtl[chr == chr & bp >= start & bp <= end]
  }

  if (nrow(eqtl_region) < 10) {
    cat(sprintf("  <10 SNPs in eQTL region\n"))
    return(NULL)
  }

  # Merge GWAS and eQTL by SNP
  merged <- merge(gwas_region, eqtl_region, by = c("snp","chr","bp"),
                  suffixes = c("_gwas","_eqtl"))
  if (nrow(merged) < 10) {
    cat(sprintf("  <10 shared SNPs after merge\n"))
    return(NULL)
  }

  # Allele alignment
  if (all(c("a1_gwas","a2_gwas","a1_eqtl","a2_eqtl") %in% names(merged))) {
    merged[, aligned := (a1_gwas == a1_eqtl & a2_gwas == a2_eqtl) |
                        (a1_gwas == a2_eqtl & a2_gwas == a1_eqtl)]
    merged <- merged[aligned == TRUE]
    merged[, flip := a1_gwas != a1_eqtl]
    if ("beta_eqtl" %in% names(merged)) {
      merged[flip == TRUE, beta_eqtl := -beta_eqtl]
    }
  }

  if (nrow(merged) < 10) {
    cat(sprintf("  <10 SNPs after allele alignment\n"))
    return(NULL)
  }

  # MAF
  maf_gwas <- if ("maf_gwas" %in% names(merged)) merged$maf_gwas
              else if ("frq_gwas" %in% names(merged)) merged$frq_gwas
              else rep(0.3, nrow(merged))
  maf_eqtl <- if ("maf_eqtl" %in% names(merged)) merged$maf_eqtl
              else if ("frq_eqtl" %in% names(merged)) merged$frq_eqtl
              else rep(0.3, nrow(merged))
  maf_gwas <- pmin(pmax(maf_gwas, 0.01), 0.99)
  maf_eqtl <- pmin(pmax(maf_eqtl, 0.01), 0.99)

  # N
  n_gwas <- if ("n_gwas" %in% names(merged)) median(merged$n_gwas, na.rm = TRUE) else 50000
  n_eqtl <- if ("n_eqtl" %in% names(merged)) median(merged$n_eqtl, na.rm = TRUE) else 31684

  # Build coloc datasets
  d1 <- list(
    snp = merged$snp,
    beta = merged$beta_gwas,
    varbeta = merged$se_gwas^2,
    MAF = maf_gwas,
    N = n_gwas,
    type = "cc",
    s = s_case
  )

  d2 <- list(
    snp = merged$snp,
    beta = merged$beta_eqtl,
    varbeta = merged$se_eqtl^2,
    MAF = maf_eqtl,
    N = n_eqtl,
    type = "quant"
  )

  # Remove invalid
  valid <- is.finite(d1$beta) & is.finite(d1$varbeta) & d1$varbeta > 0 &
           is.finite(d2$beta) & is.finite(d2$varbeta) & d2$varbeta > 0
  if (sum(valid) < 10) return(NULL)

  d1 <- lapply(d1, function(x) if (length(x) == length(valid)) x[valid] else x)
  d2 <- lapply(d2, function(x) if (length(x) == length(valid)) x[valid] else x)

  res <- tryCatch(coloc.abf(d1, d2), error = function(e) NULL)
  return(res)
}

# ── Run coloc ──
if (all_files_found) {
  cat("\n── Running coloc analysis ──\n")

  results <- data.table()

  for (disease in c("AD", "PD")) {
    gwas_file <- if (disease == "AD") AD_GWAS_FILE else PD_GWAS_FILE
    s_case <- if (disease == "AD") 0.33 else 0.35  # approximate case proportions

    for (i in seq_len(nrow(coords))) {
      gene <- coords$hgnc_symbol[i]
      chr <- coords$chromosome_name[i]
      start <- coords$start_position[i] - WINDOW
      end <- coords$end_position[i] + WINDOW

      cat(sprintf("\n  %s (%s): chr%s:%d-%d\n", gene, disease, chr, start, end))

      res <- run_coloc_eqtl_gwas(gwas_file, EQTL_FILE, gene, chr, start, end,
                                  s_case = s_case, disease_label = disease)

      if (is.null(res)) {
        cat("    -> Skipped\n")
        next
      }

      pp <- res$summary
      results <- rbind(results, data.table(
        gene = gene,
        disease = disease,
        chr = chr,
        bp_start = start,
        bp_end = end,
        n_snps = pp["nsnps"],
        PP_H0 = pp["PP.H0.abf"],
        PP_H1 = pp["PP.H1.abf"],
        PP_H2 = pp["PP.H2.abf"],
        PP_H3 = pp["PP.H3.abf"],
        PP_H4 = pp["PP.H4.abf"]
      ))

      cat(sprintf("    -> PP.H4=%.3f (n=%d SNPs)\n", pp["PP.H4.abf"], pp["nsnps"]))
    }
  }

  # Save
  if (nrow(results) > 0) {
    setorderv(results, -"PP_H4")
    fwrite(results, file.path(OUT_DIR, "09_coloc_summary.csv"))

    cat("\n=== COLOC SUMMARY ===\n")
    cat(sprintf("Total tests: %d\n", nrow(results)))
    cat(sprintf("PP.H4 > 0.75: %d\n", sum(results$PP_H4 > 0.75)))
    cat(sprintf("PP.H4 > 0.50: %d\n", sum(results$PP_H4 > 0.5)))
    print(head(results[, .(gene, disease, n_snps, PP_H4)], 10))
  }
}

cat("\n=== TASK 5 READY ===\n")
cat("Script is ready. Coloc analysis will run once GWAS + eQTL data are downloaded.\n")
cat(sprintf("Output directory: %s\n", OUT_DIR))
