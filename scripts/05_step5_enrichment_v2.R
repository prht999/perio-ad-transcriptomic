###############################################################################
# STEP 5 v2 — Functional Enrichment with current Reactome, GO collapse, clean KEGG
# AD-PD Cross-Disease Concordance Project
#
# Changes from v1:
#   - GO semantic-similarity redundancy collapse (clusterProfiler::simplify)
#   - KEGG: probed once, online-or-skip gate (no partial/silent-NULL results)
#   - Reactome: version-gated (min 1.86.0; current 1.89.0 passes)
#   - Theme locker: DOWN program frozen with full provenance
###############################################################################

suppressMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ReactomePA)
  library(reactome.db)
  library(ggplot2)
})

set.seed(42)

# ── Paths ────────────────────────────────────────────────────────────────────
ROOT    <- "D:/on going/project on the GO/ad-pd/pd-ad 3"
OUT_D   <- file.path(ROOT, "output")
PLOT_D  <- file.path(ROOT, "plots")
PROC_D  <- file.path(ROOT, "processed")

V2_OUT  <- file.path(ROOT, "step5_v2")
dir.create(V2_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_D, showWarnings = FALSE, recursive = TRUE)

# ── Constants ────────────────────────────────────────────────────────────────
FDR_CUT          <- 0.05
MIN_GS           <- 5
MAX_GS           <- 500
GO_SIMPLIFY_CUT  <- 0.7    # Wang semantic-similarity redundancy cutoff
MIN_REACTOME_VERSION <- "1.86.0"

IMMUNE_KEYWORDS <- c(
  "immun","inflamm","leukocyte","myeloid","cytokine","chemokine",
  "macrophage","microglia","interleukin","toll","phagocyt",
  "defense response","T cell","B cell","innate","interferon","complement"
)

# ═════════════════════════════════════════════════════════════════════════════
# REACTOME VERSION GATE
# ═════════════════════════════════════════════════════════════════════════════

react_ver <- as.character(packageVersion("reactome.db"))
cat("═══ STEP 5 v2 — Functional Enrichment ═══\n\n")
cat("── Version Gates ──\n")
cat(sprintf("  reactome.db: %s (min required: %s)\n", react_ver, MIN_REACTOME_VERSION))

if (utils::compareVersion(react_ver, MIN_REACTOME_VERSION) < 0) {
  stop(sprintf("reactome.db %s < %s. Update Bioconductor.", react_ver, MIN_REACTOME_VERSION))
}
cat("  reactome.db version OK ✓\n")

cat(sprintf("  clusterProfiler: %s\n", as.character(packageVersion("clusterProfiler"))))
cat(sprintf("  org.Hs.eg.db: %s\n", as.character(packageVersion("org.Hs.eg.db"))))
cat(sprintf("  GO simplify cutoff (Wang): %.2f\n", GO_SIMPLIFY_CUT))

# ═════════════════════════════════════════════════════════════════════════════
# KEGG PROBE-ONCE GATE
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── KEGG Probe ──\n")
kegg_available <- function() {
  ok <- tryCatch({
    test <- enrichKEGG(gene = c("1","2","3"), organism = "hsa",
                       pvalueCutoff = 1, minGSSize = 1)
    TRUE
  }, error = function(e) FALSE)
  ok
}
USE_KEGG <- kegg_available()
cat(sprintf("  KEGG: %s\n", if (USE_KEGG) "reachable → included" else "UNREACHABLE → SKIPPED (logged)"))

# ═════════════════════════════════════════════════════════════════════════════
# SYMBOL → ENTREZ
# ═════════════════════════════════════════════════════════════════════════════

to_entrez <- function(symbols, label = "") {
  mapped <- suppressMessages(
    bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
         OrgDb = org.Hs.eg.db)
  )
  n_unmapped <- length(setdiff(symbols, mapped$SYMBOL))
  if (n_unmapped > 0) {
    unmapped <- setdiff(symbols, mapped$SYMBOL)
    cat(sprintf("  ⚠ [%s] %d/%d symbols unmapped: %s\n",
                label, n_unmapped, length(symbols),
                paste(unmapped, collapse = ", ")))
  }
  mapped
}

# ═════════════════════════════════════════════════════════════════════════════
# ORA WITH GO REDUNDANCY COLLAPSE + KEGG GATE
# ═════════════════════════════════════════════════════════════════════════════

run_ora <- function(genes_sym, universe_sym, label = "") {
  gm <- to_entrez(genes_sym, label)
  um <- to_entrez(universe_sym, "universe")
  g  <- gm$ENTREZID
  u  <- um$ENTREZID
  n_mapped <- nrow(gm)
  n_input  <- length(genes_sym)

  cat(sprintf("  [%s] %d/%d ENTREZ mapped | Running ORA...\n",
              label, n_mapped, n_input))

  # ── GO Biological Process (WITH semantic-similarity collapse) ──
  go_bp <- enrichGO(g, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                    ont = "BP", universe = u, pAdjustMethod = "BH",
                    pvalueCutoff = FDR_CUT, qvalueCutoff = FDR_CUT,
                    minGSSize = MIN_GS, maxGSSize = MAX_GS, readable = TRUE)

  go_bp_simplified <- NULL
  n_go_raw <- 0
  if (!is.null(go_bp) && nrow(as.data.frame(go_bp)) > 0) {
    n_go_raw <- nrow(as.data.frame(go_bp))
    go_bp_simplified <- tryCatch(
      clusterProfiler::simplify(go_bp, cutoff = GO_SIMPLIFY_CUT,
                                by = "p.adjust", select_fun = min,
                                measure = "Wang"),
      error = function(e) {
        cat(sprintf("  ⚠ GO simplify failed: %s — using raw results\n", e$message))
        go_bp
      })
    n_go_simp <- nrow(as.data.frame(go_bp_simplified))
    cat(sprintf("    GO_BP: %d raw → %d after semantic collapse (cutoff=%.2f)\n",
                n_go_raw, n_go_simp, GO_SIMPLIFY_CUT))
  }

  # ── GO Molecular Function ──
  go_mf <- enrichGO(g, OrgDb = org.Hs.eg.db, keyType = "ENTREZID",
                    ont = "MF", universe = u, pAdjustMethod = "BH",
                    pvalueCutoff = FDR_CUT, qvalueCutoff = FDR_CUT,
                    minGSSize = MIN_GS, maxGSSize = MAX_GS, readable = TRUE)

  go_mf_simplified <- NULL
  if (!is.null(go_mf) && nrow(as.data.frame(go_mf)) > 0) {
    go_mf_simplified <- tryCatch(
      clusterProfiler::simplify(go_mf, cutoff = GO_SIMPLIFY_CUT,
                                by = "p.adjust", select_fun = min,
                                measure = "Wang"),
      error = function(e) go_mf)
  }

  # ── Reactome (current DB, no network needed) ──
  rp <- tryCatch(
    enrichPathway(g, organism = "human", universe = u,
                  pvalueCutoff = FDR_CUT, readable = TRUE,
                  minGSSize = MIN_GS, maxGSSize = MAX_GS),
    error = function(e) {
      cat(sprintf("  ⚠ Reactome enrichment failed: %s\n", e$message))
      NULL
    })

  # ── KEGG (gated) ──
  kg <- NULL
  if (USE_KEGG) {
    kg <- tryCatch(
      enrichKEGG(g, organism = "hsa", keyType = "ncbi-geneid",
                 universe = u, pvalueCutoff = FDR_CUT,
                 minGSSize = MIN_GS, maxGSSize = MAX_GS),
      error = function(e) {
        cat(sprintf("  ⚠ KEGG enrichment failed: %s\n", e$message))
        NULL
      })
  }

  # ── Collate ──
  collate <- function(x, src) {
    if (is.null(x) || nrow(as.data.frame(x)) == 0) return(NULL)
    df <- as.data.frame(x)
    data.frame(source    = src,
               ID        = df$ID,
               term      = df$Description,
               p.adjust  = df$p.adjust,
               geneID    = df$geneID,
               Count     = df$Count,
               stringsAsFactors = FALSE)
  }

  result <- do.call(rbind, Filter(Negate(is.null),
    list(collate(go_bp_simplified, "GO_BP"),
         collate(go_mf_simplified, "GO_MF"),
         collate(rp,   "Reactome"),
         collate(kg,   "KEGG"))))

  if (!is.null(result)) {
    result <- result[order(result$p.adjust), ]
    n_kegg <- if (!is.null(kg)) nrow(as.data.frame(kg)) else 0
    cat(sprintf("  [%s] %d enriched terms (%d GO_BP, %d GO_MF, %d Reactome, %d KEGG)\n",
                label, nrow(result),
                if (!is.null(go_bp_simplified)) nrow(as.data.frame(go_bp_simplified)) else 0,
                if (!is.null(go_mf_simplified)) nrow(as.data.frame(go_mf_simplified)) else 0,
                if (!is.null(rp)) nrow(as.data.frame(rp)) else 0,
                n_kegg))
  } else {
    cat(sprintf("  [%s] 0 enriched terms\n", label))
  }
  attr(result, "n_mapped")  <- n_mapped
  attr(result, "n_input")   <- n_input
  attr(result, "go_raw")    <- n_go_raw
  result
}

# ═════════════════════════════════════════════════════════════════════════════
# TERM PARTITION
# ═════════════════════════════════════════════════════════════════════════════

partition_terms <- function(enr) {
  if (is.null(enr) || nrow(enr) == 0) return(enr)
  pat <- paste(IMMUNE_KEYWORDS, collapse = "|")
  enr$category <- ifelse(grepl(pat, enr$term, ignore.case = TRUE),
                         "immune/expected", "other/novel")
  enr
}

# ═════════════════════════════════════════════════════════════════════════════
# RECONSTRUCT INPUTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Reconstructing Inputs ──\n")

# Shared universe
genesets <- list(
  GSE10334  = rownames(readRDS(file.path(PROC_D, "GSE10334_expr_filtered.rds"))),
  GSE16134  = rownames(readRDS(file.path(PROC_D, "GSE16134_expr_filtered.rds"))),
  GSE122063 = rownames(readRDS(file.path(PROC_D, "GSE122063_expr_filtered.rds"))),
  GSE132903 = rownames(readRDS(file.path(PROC_D, "GSE132903_expr_filtered.rds")))
)
U <- Reduce(intersect, genesets)
cat(sprintf("  Shared universe: %d genes\n", length(U)))

# Signature
S_df <- read.csv(file.path(OUT_D, "02_shared_signature.csv"),
                 stringsAsFactors = FALSE)
S_genes <- S_df$gene
up_genes  <- S_df$gene[S_df$direction == "UP"]
down_genes <- S_df$gene[S_df$direction == "DOWN"]
cat(sprintf("  Signature: %d genes (%d UP, %d DOWN)\n", length(S_genes), length(up_genes), length(down_genes)))

# Composition-robust
comp_de <- read.csv(file.path(OUT_D, "04_composition_adjusted_DE.csv"),
                    stringsAsFactors = FALSE)
get_survivors <- function(dis) {
  comp_de$gene[comp_de$disease == dis & comp_de$survives == TRUE]
}
robust_genes <- intersect(intersect(get_survivors("PD"), get_survivors("AD")), S_genes)
robust_up   <- intersect(robust_genes, up_genes)
robust_down <- intersect(robust_genes, down_genes)

cat(sprintf("  Composition-robust: %d genes (%d UP, %d DOWN)\n",
            length(robust_genes), length(robust_up), length(robust_down)))
cat(sprintf("  Dropped: %s\n",
            paste(setdiff(S_genes, robust_genes), collapse = ", ")))

# ═════════════════════════════════════════════════════════════════════════════
# GENE SETS
# ═════════════════════════════════════════════════════════════════════════════

sets <- list(
  robust = robust_genes,
  up     = up_genes,
  down   = down_genes
)

# ═════════════════════════════════════════════════════════════════════════════
# RUN ENRICHMENTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Running ORA ──\n\n")

cat("=== PRIMARY: Composition-Robust ===\n")
res_robust <- run_ora(sets$robust, U, "robust")
res_robust <- partition_terms(res_robust)

cat("\n=== UP Sub-Signature ===\n")
res_up <- run_ora(sets$up, U, "UP")
res_up <- partition_terms(res_up)

cat("\n=== DOWN Sub-Signature (the non-obvious program) ===\n")
res_down <- run_ora(sets$down, U, "DOWN")
res_down <- partition_terms(res_down)

# ═════════════════════════════════════════════════════════════════════════════
# WRITE CSVs
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Writing Outputs ──\n")

wr <- function(x, f) {
  if (!is.null(x)) write.csv(x, file.path(V2_OUT, f), row.names = FALSE)
  cat(sprintf("  ✓ %s (%d rows)\n", f, if (is.null(x)) 0 else nrow(x)))
}

wr(res_robust, "05_enrichment_robust.csv")
wr(res_up,     "05_enrichment_up.csv")
wr(res_down,   "05_enrichment_down.csv")

# ── Provenance ───────────────────────────────────────────────────────────────
writeLines(c(
  sprintf("STEP 5 v2 — Provenance"),
  sprintf("Executed: %s", Sys.time()),
  sprintf("R: %s", getRversion()),
  sprintf("clusterProfiler: %s", packageVersion("clusterProfiler")),
  sprintf("org.Hs.eg.db: %s", packageVersion("org.Hs.eg.db")),
  sprintf("reactome.db: %s", packageVersion("reactome.db")),
  sprintf("ReactomePA: %s", packageVersion("ReactomePA")),
  sprintf("KEGG included: %s", USE_KEGG),
  sprintf("GO simplify cutoff: %.2f (Wang semSim)", GO_SIMPLIFY_CUT),
  "",
  sprintf("Robust set (%d genes): %d/%d mapped to ENTREZ",
          length(sets$robust),
          if(is.null(res_robust)) 0 else attr(res_robust,"n_mapped"),
          length(sets$robust)),
  sprintf("UP set (%d genes): %d/%d mapped to ENTREZ",
          length(sets$up),
          if(is.null(res_up)) 0 else attr(res_up,"n_mapped"),
          length(sets$up)),
  sprintf("DOWN set (%d genes): %d/%d mapped to ENTREZ",
          length(sets$down),
          if(is.null(res_down)) 0 else attr(res_down,"n_mapped"),
          length(sets$down))
), file.path(V2_OUT, "05_provenance.txt"))
cat("  ✓ 05_provenance.txt\n")

# ── Theme Locker: DOWN program ──────────────────────────────────────────────
lock_prov <- c(
  sprintf("LOCKED: %s", Sys.time()),
  sprintf("R %s · clusterProfiler %s · reactome.db %s · org.Hs.eg.db %s",
          getRversion(), packageVersion("clusterProfiler"),
          packageVersion("reactome.db"), packageVersion("org.Hs.eg.db")),
  sprintf("KEGG included: %s · GO simplify cutoff: %.2f",
          USE_KEGG, GO_SIMPLIFY_CUT),
  sprintf("DOWN genes (n=%d): %s", length(sets$down),
          paste(sets$down, collapse = ", ")),
  "",
  "=== REPRESENTATIVE DOWN THEMES (post-collapse) ==="
)

if (is.null(res_down) || nrow(res_down) == 0) {
  lock_body <- "  (no significant DOWN terms after collapse)"
} else {
  d <- res_down[order(res_down$p.adjust), ]
  lock_body <- apply(d, 1, function(r)
    sprintf("  [%s] %s (FDR=%.2g, n=%s genes: %s)",
            r["source"], r["term"],
            as.numeric(r["p.adjust"]),
            r["Count"], r["geneID"]))
}

writeLines(c(lock_prov, lock_body), file.path(V2_OUT, "05_DOWN_theme_lock.txt"))
cat("  ✓ 05_DOWN_theme_lock.txt\n")

# ═════════════════════════════════════════════════════════════════════════════
# PLOTTING
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── Plotting ──\n")

save_plot <- function(p, name, w = 9, h = 7) {
  ggsave(file.path(PLOT_D, paste0(name, ".pdf")),  p, width = w, height = h)
  ggsave(file.path(PLOT_D, paste0(name, ".tiff")), p, width = w, height = h, dpi = 300, device = "tiff")
  ggsave(file.path(PLOT_D, paste0(name, ".png")),  p, width = w, height = h, dpi = 300)
  cat(sprintf("  ✓ %s (.pdf, .tiff, .png)\n", name))
}

make_dotplot <- function(enr, title, subtitle, n_show = 20) {
  if (is.null(enr) || nrow(enr) == 0) {
    cat(sprintf("  ⚠ Skipping dotplot (0 terms): %s\n", title))
    return(NULL)
  }
  e <- enr[order(enr$p.adjust), ]
  e <- head(e, n_show)
  e$term <- factor(e$term, levels = rev(e$term))
  ggplot(e, aes(x = -log10(p.adjust), y = term, fill = category)) +
    geom_col(width = 0.7) +
    scale_fill_manual(
      values = c("immune/expected" = "firebrick", "other/novel" = "steelblue"),
      name = "Term category") +
    labs(title = title, subtitle = subtitle,
         x = expression(-log[10](FDR)), y = "") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold"))
}

# ── Plot 1: UP sub-signature (collapsed) ──
p1 <- make_dotplot(res_up,
  "UP-regulated Shared Signature — Enriched Terms (GO-collapsed)",
  sprintf("%d UP genes | %d terms | GO semantic collapse cutoff=%.2f | KEGG=%s",
          length(sets$up),
          if(is.null(res_up)) 0 else nrow(res_up),
          GO_SIMPLIFY_CUT, if(USE_KEGG) "yes" else "skipped"))
if (!is.null(p1)) save_plot(p1, "05_v2_enrichment_dotplot_up", 9, 8)

# ── Plot 2: DOWN sub-signature (collapsed) ──
p2 <- make_dotplot(res_down,
  "DOWN-regulated Shared Signature — Enriched Terms (GO-collapsed)",
  sprintf("%d DOWN genes | %d terms | GO semantic collapse cutoff=%.2f | KEGG=%s",
          length(sets$down),
          if(is.null(res_down)) 0 else nrow(res_down),
          GO_SIMPLIFY_CUT, if(USE_KEGG) "yes" else "skipped"))
if (!is.null(p2)) save_plot(p2, "05_v2_enrichment_dotplot_down", 9, 8)

# ── Plot 3: Direction-split combined ──
combine_up_down_terms <- function(up, down) {
  parts <- list()
  if (!is.null(up) && nrow(up) > 0) {
    u <- up[order(up$p.adjust), ]; u <- head(u, 15)
    u$direction <- "UP"; parts[[1]] <- u
  }
  if (!is.null(down) && nrow(down) > 0) {
    d <- down[order(down$p.adjust), ]; d <- head(d, 15)
    d$direction <- "DOWN"; parts[[2]] <- d
  }
  if (length(parts) == 0) return(NULL)
  combined <- do.call(rbind, parts)
  combined$direction <- factor(combined$direction, levels = c("UP", "DOWN"))
  combined
}

combined <- combine_up_down_terms(res_up, res_down)
if (!is.null(combined)) {
  combined$term <- factor(combined$term,
    levels = rev(unique(combined$term[order(combined$p.adjust)])))

  p3 <- ggplot(combined, aes(x = -log10(p.adjust), y = term, fill = category)) +
    geom_col(width = 0.7) +
    facet_wrap(~ direction, ncol = 1, scales = "free_y") +
    scale_fill_manual(
      values = c("immune/expected" = "firebrick", "other/novel" = "steelblue"),
      name = "Term category") +
    labs(title = "Shared Signature Enrichment — Split by Direction (GO-collapsed)",
         subtitle = sprintf("GO semantic collapse cutoff=%.2f | KEGG=%s | reactome.db %s",
                            GO_SIMPLIFY_CUT,
                            if(USE_KEGG) "yes" else "skipped",
                            react_ver),
         x = expression(-log[10](FDR)), y = "") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold"),
          strip.text = element_text(face = "bold", size = 12))

  save_plot(p3, "05_v2_enrichment_dotplot", 10, 11)
}

# ── Plot 4: Robust set (PRIMARY) ──
p4 <- make_dotplot(res_robust,
  "Composition-Robust Set — Enriched Terms (PRIMARY)",
  sprintf("%d genes survive immune adjustment in both diseases | GO-collapsed",
          length(sets$robust)))
if (!is.null(p4)) save_plot(p4, "05_v2_enrichment_dotplot_robust", 9, 7)

# ═════════════════════════════════════════════════════════════════════════════
# SUMMARY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat("║  STEP 5 v2 COMPLETE                                    ║\n")
if (!is.null(res_down)) {
  n_novel <- sum(res_down$category == "other/novel")
  cat(sprintf("║  DOWN terms: %d (%d novel, post-collapse)        ║\n",
              nrow(res_down), n_novel))
}
if (!is.null(res_up)) {
  cat(sprintf("║  UP terms: %d (post-collapse)                      ║\n",
              nrow(res_up)))
}
cat(sprintf("║  KEGG: %s                                           ║\n",
            if(USE_KEGG) "included" else "skipped (unreachable)"))
cat(sprintf("║  reactome.db: %s                                  ║\n", react_ver))
cat("╚══════════════════════════════════════════════════════════╝\n")
