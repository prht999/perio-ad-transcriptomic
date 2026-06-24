###############################################################################
# STEP 3 — Protein-Protein Interaction Network of the Shared Signature
# AD-PD Cross-Disease Concordance Project
#
# Tests whether the 29-gene shared signature forms a PPI network more connected
# than expected by chance. Connectivity significance provides STRUCTURAL evidence
# of shared biology, INDEPENDENT of the direction-agreement statistic in Step 2.
###############################################################################

set.seed(42)

suppressPackageStartupMessages({
  library(igraph)
  library(ggplot2)
})

# ── Paths ────────────────────────────────────────────────────────────────────
PROJECT_ROOT <- "D:/on going/project on the GO/ad-pd"
STEP3_OUT    <- file.path(PROJECT_ROOT, "pd-ad 3/output")
STEP3_PLOTS  <- file.path(PROJECT_ROOT, "pd-ad 3/plots")
STEP3_DATA   <- file.path(PROJECT_ROOT, "pd-ad 3/data")
STEP0_PROC   <- file.path(PROJECT_ROOT, "pd-ad 3/processed")

dir.create(STEP3_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(STEP3_PLOTS, showWarnings = FALSE, recursive = TRUE)

STRING_SCORE_CUT <- 0.4       # primary confidence threshold
PERM_B           <- 10000      # internal permutation draws

cat("═══ STEP 3 — PPI Network Analysis ═══\n\n")

# ═════════════════════════════════════════════════════════════════════════════
# 3A. LOAD DATA
# ═════════════════════════════════════════════════════════════════════════════

cat("── 3A. Loading Data ──\n")

# Shared signature from Step 2
S <- read.csv(file.path(STEP3_OUT, "02_shared_signature.csv"), stringsAsFactors = FALSE)
genes_29 <- S$gene
cat(sprintf("  Shared signature: %d genes (%d UP, %d DOWN)\n",
            nrow(S), sum(S$direction == "UP"), sum(S$direction == "DOWN")))

# STRING edges (pre-downloaded from STRING v12 API)
# If the pre-downloaded file doesn't exist, fetch from STRING API now
edges_file <- file.path(STEP3_DATA, "string_29_edges.csv")
if (!file.exists(edges_file)) {
  cat("  Fetching STRING network from API...\n")
  options(timeout = 120)
  url <- paste0("https://string-db.org/api/tsv/network?identifiers=",
    paste(genes_29, collapse = "%0A"),
    "&species=9606&required_score=", as.integer(STRING_SCORE_CUT * 1000))
  edges_raw <- tryCatch(
    read.delim(url, stringsAsFactors = FALSE),
    error = function(e) {
      cat("  WARNING: STRING API unavailable. Checkpoint required.\n")
      return(NULL)
    }
  )
  if (!is.null(edges_raw)) {
    write.csv(edges_raw, edges_file, row.names = FALSE)
  }
} else {
  edges_raw <- read.csv(edges_file, stringsAsFactors = FALSE)
}

cat(sprintf("  STRING edges at score >= %.1f: %d\n", STRING_SCORE_CUT,
            ifelse(is.null(edges_raw), 0, nrow(edges_raw))))

# Null distribution (pre-computed from 50 random gene sets of size 29)
null_file <- file.path(STEP3_DATA, "string_null_edges_50.rds")
if (file.exists(null_file)) {
  null_edges_vec <- readRDS(null_file)
  cat(sprintf("  Null distribution: %d draws, mean=%.2f, sd=%.2f, range=%d-%d\n",
              length(null_edges_vec), mean(null_edges_vec),
              sd(null_edges_vec), min(null_edges_vec), max(null_edges_vec)))
} else {
  cat("  WARNING: No pre-computed null distribution. Will use parametric null.\n")
  null_edges_vec <- NULL
}

# Load shared-measurable universe for permutation
g1 <- rownames(readRDS(file.path(STEP0_PROC, "GSE10334_expr_filtered.rds")))
g2 <- rownames(readRDS(file.path(STEP0_PROC, "GSE16134_expr_filtered.rds")))
g3 <- rownames(readRDS(file.path(STEP0_PROC, "GSE122063_expr_filtered.rds")))
g4 <- rownames(readRDS(file.path(STEP0_PROC, "GSE132903_expr_filtered.rds")))
U <- Reduce(intersect, list(g1, g2, g3, g4))
uN <- length(U)
cat(sprintf("  Shared-measurable universe: %d genes\n", uN))

# ═════════════════════════════════════════════════════════════════════════════
# 3B. BUILD NETWORK
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 3B. Network Construction ──\n")

if (!is.null(edges_raw) && nrow(edges_raw) > 0) {
  # STRING returns preferredName_A / preferredName_B (gene symbols)
  edges <- edges_raw[, c("preferredName_A", "preferredName_B", "score")]
  colnames(edges) <- c("gene1", "gene2", "combined_score")

  # Build igraph (include all 29 genes, even isolates)
  g <- graph_from_data_frame(edges[, c("gene1", "gene2")],
       directed = FALSE,
       vertices = data.frame(name = genes_29))
  # Add edge weights
  E(g)$weight <- edges$combined_score

  # Simplify (remove self-loops, multiple edges — take max score)
  g <- simplify(g, edge.attr.comb = list(weight = "max"))

} else {
  # No edges — create empty graph
  g <- make_empty_graph(n = length(genes_29), directed = FALSE)
  V(g)$name <- genes_29
}

n_nodes <- vcount(g)
n_edges <- ecount(g)
comp    <- components(g)
lcc     <- max(comp$csize)
n_isolates <- sum(degree(g) == 0)

cat(sprintf("  Nodes: %d  |  Edges: %d  |  LCC: %d  |  Isolates: %d\n",
            n_nodes, n_edges, lcc, n_isolates))

# ═════════════════════════════════════════════════════════════════════════════
# 3C. CONNECTIVITY SIGNIFICANCE
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 3C. Connectivity Significance ──\n")

# ── (1) Parametric null from empirical edge density ──────────────────────────
# Edge density = probability any random pair has an edge
# Estimate from: null mean edges / possible pairs

n_possible_pairs <- n_nodes * (n_nodes - 1) / 2  # = 406

if (!is.null(null_edges_vec) && length(null_edges_vec) > 0) {
  null_mean  <- mean(null_edges_vec)
  null_sd    <- sd(null_edges_vec)
  null_max   <- max(null_edges_vec)

  # Negative binomial fit (accounts for overdispersion)
  suppressMessages({
    fit <- tryCatch(
      MASS::fitdistr(null_edges_vec, "negative binomial",
                     start = list(size = 2, mu = max(null_mean, 0.1)),
                     method = "BFGS"),
      error = function(e) NULL
    )
  })

  if (!is.null(fit)) {
    p_edges_nb <- pnbinom(n_edges - 1, size = fit$estimate[1],
                          mu = fit$estimate[2], lower.tail = FALSE)
    cat(sprintf("  NegBin(null mean=%.2f, size=%.2f): P(edges >= %d) = %.3e\n",
                null_mean, fit$estimate[1], n_edges, p_edges_nb))
  } else {
    # Fallback: Poisson
    p_edges_nb <- ppois(n_edges - 1, null_mean, lower.tail = FALSE)
    cat(sprintf("  Poisson(lambda=%.2f): P(edges >= %d) = %.3e\n",
                null_mean, n_edges, p_edges_nb))
  }

  # Empirical p (conservative)
  emp_p_edges <- (1 + sum(null_edges_vec >= n_edges)) / (length(null_edges_vec) + 1)
  cat(sprintf("  Empirical p (edges): %.4f (based on %d null draws)\n",
              emp_p_edges, length(null_edges_vec)))

} else {
  # No empirical null — use genome-wide edge density estimate
  # Human STRING v12: ~673K edges among ~17K proteins at score >= 400
  # p_edge ≈ 0.0046 per possible pair
  est_p_edge <- 0.0046
  expected_edges <- est_p_edge * n_possible_pairs
  p_edges_nb <- pbinom(n_edges - 1, n_possible_pairs, est_p_edge, lower.tail = FALSE)
  null_mean <- expected_edges
  null_sd <- sqrt(n_possible_pairs * est_p_edge * (1 - est_p_edge))
  emp_p_edges <- NA
  cat(sprintf("  Genome-wide density estimate: p=%.4f, expected=%.1f edges\n",
              est_p_edge, expected_edges))
  cat(sprintf("  Binomial: P(edges >= %d) = %.3e\n", n_edges, p_edges_nb))
}

# ── (2) LCC significance (Erdos-Renyi simulation) ────────────────────────────
# Generate B random graphs with same null edge density, count LCC sizes
cat(sprintf("  Simulating LCC null (%d draws)...\n", PERM_B))

edge_prob <- max(null_mean / n_possible_pairs, 0.0001)
null_lcc <- integer(PERM_B)

for (b in seq_len(PERM_B)) {
  rg <- sample_gnp(n_nodes, edge_prob)
  null_lcc[b] <- max(components(rg)$csize)
}

p_lcc <- (1 + sum(null_lcc >= lcc)) / (PERM_B + 1)
cat(sprintf("  LCC null: mean=%.2f, sd=%.2f, 95th pctile=%d\n",
            mean(null_lcc), sd(null_lcc), quantile(null_lcc, 0.95)))
cat(sprintf("  Observed LCC: %d  |  Permutation p: %.4e\n", lcc, p_lcc))

# ═════════════════════════════════════════════════════════════════════════════
# 3D. HUB IDENTIFICATION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 3D. Hub Identification ──\n")

deg  <- degree(g)
btw  <- betweenness(g, normalized = TRUE)
clo  <- closeness(g, normalized = TRUE)
ecc  <- eigen_centrality(g)$vector

# Add direction from Step 2
dir_lookup <- setNames(S$direction, S$gene)

ctab <- data.frame(
  gene          = V(g)$name,
  degree        = deg,
  betweenness   = round(btw, 4),
  closeness     = round(clo, 4),
  eigen_centrality = round(ecc, 4),
  direction     = dir_lookup[V(g)$name],
  stringsAsFactors = FALSE
)

# Hub threshold: top quartile of non-zero degree
nonzero_deg <- ctab$degree[ctab$degree > 0]
degree_q75 <- if (length(nonzero_deg) > 0) quantile(nonzero_deg, 0.75) else 1
ctab$hub <- ctab$degree >= degree_q75 & ctab$degree > 0

n_hubs <- sum(ctab$hub)
cat(sprintf("  Degree Q75 (non-zero): %.0f  |  Hubs identified: %d\n",
            degree_q75, n_hubs))

if (n_hubs > 0) {
  cat("  Hub genes:\n")
  for (i in which(ctab$hub)) {
    cat(sprintf("    %-12s deg=%d  btw=%.3f  eig=%.3f  dir=%s\n",
                ctab$gene[i], ctab$degree[i],
                ctab$betweenness[i], ctab$eigen_centrality[i],
                ctab$direction[i]))
  }
}

# ═════════════════════════════════════════════════════════════════════════════
# 3E. COMMUNITY DETECTION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 3E. Community Detection (Louvain) ──\n")

# Remove isolates for community detection
g_connected <- delete_vertices(g, V(g)[degree(g) == 0])

if (vcount(g_connected) >= 3) {
  cl <- cluster_louvain(g_connected)
  modules <- data.frame(
    gene   = V(g_connected)$name,
    module = membership(cl),
    stringsAsFactors = FALSE
  )
  modules <- merge(modules, ctab[, c("gene", "direction")], by = "gene", all.x = TRUE)
  modules <- modules[order(modules$module, modules$gene), ]

  cat(sprintf("  Modules detected: %d\n", length(unique(modules$module))))

  # Summarize each module
  for (m in sort(unique(modules$module))) {
    members <- modules[modules$module == m, ]
    n_up <- sum(members$direction == "UP", na.rm = TRUE)
    n_dn <- sum(members$direction == "DOWN", na.rm = TRUE)
    dom_dir <- if (n_up > n_dn) "UP-dominant" else if (n_dn > n_up) "DOWN-dominant" else "mixed"
    cat(sprintf("    Module %d: %d genes (%s), UP=%d DOWN=%d  [%s]\n",
                m, nrow(members), dom_dir, n_up, n_dn,
                paste(members$gene, collapse = ", ")))
  }
} else {
  modules <- data.frame(gene = character(), module = integer())
  cat("  Insufficient connected nodes for community detection.\n")
}

# ═════════════════════════════════════════════════════════════════════════════
# 3F. NETWORK VISUALIZATION
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 3F. Plotting ──\n")

# Node colors by direction; size by degree
node_colors <- ifelse(is.na(ctab$direction), "grey60",
               ifelse(ctab$direction == "UP", "#D65F5F", "#5F9ED6"))
node_sizes  <- 4 + 2.5 * sqrt(ctab$degree)
node_sizes[is.na(node_sizes)] <- 4

# Use Fruchterman-Reingold layout
if (ecount(g) > 0) {
  layout_fr <- layout_with_fr(g, weights = E(g)$weight, niter = 2000)
} else {
  layout_fr <- layout_in_circle(g)
}

pdf(file.path(STEP3_PLOTS, "03_ppi_network.pdf"), width = 8, height = 8)
par(mar = c(1, 1, 3, 1))

plot(g,
     layout = layout_fr,
     vertex.color = node_colors,
     vertex.size  = node_sizes,
     vertex.label  = V(g)$name,
     vertex.label.cex = 0.65,
     vertex.label.color = "grey20",
     vertex.frame.color = NA,
     edge.width   = pmax(0.5, E(g)$weight * 3),
     edge.color   = "grey60",
     main = sprintf("Shared-Signature PPI Network\n%d nodes, %d edges, LCC=%d",
                    n_nodes, n_edges, lcc))

legend("topright",
       legend = c("UP in both diseases", "DOWN in both diseases", "Isolated"),
       col = c("#D65F5F", "#5F9ED6", "grey60"),
       pch = 19, pt.cex = 1.5, bty = "n", cex = 0.8)
dev.off()
cat("  ✓ 03_ppi_network.pdf\n")

# Permutation null histogram
if (!is.null(null_edges_vec)) {
  null_df <- data.frame(edges = null_edges_vec)
  p_null_hist <- ggplot(null_df, aes(x = edges)) +
    geom_histogram(bins = 20, fill = "grey70", color = "grey40", linewidth = 0.3) +
    geom_vline(xintercept = n_edges, color = "#D65F5F", linewidth = 1.2) +
    annotate("text", x = n_edges, y = Inf,
             label = sprintf("observed = %d", n_edges),
             vjust = -0.5, hjust = -0.1, color = "#D65F5F", size = 3.5) +
    labs(title = "PPI Connectivity — Null Distribution",
         subtitle = sprintf("%d random gene sets of size 29, mean = %.1f, p = %.3e",
                            length(null_edges_vec), null_mean, p_edges_nb),
         x = "Number of STRING edges in random set of 29 genes",
         y = "Count") +
    theme_minimal(base_size = 11)
  ggsave(file.path(STEP3_PLOTS, "03_connectivity_null.pdf"), p_null_hist,
         width = 7, height = 5)
  cat("  ✓ 03_connectivity_null.pdf\n")
}

# LCC null distribution
lcc_df <- data.frame(lcc = null_lcc)
p_lcc_hist <- ggplot(lcc_df, aes(x = lcc)) +
  geom_histogram(bins = 30, fill = "grey70", color = "grey40", linewidth = 0.3) +
  geom_vline(xintercept = lcc, color = "#D65F5F", linewidth = 1.2) +
  labs(title = sprintf("LCC Size — Null Distribution (B=%d)", PERM_B),
       subtitle = sprintf("ER graphs, p_edge=%.4f, p = %.3e", edge_prob, p_lcc),
       x = "Largest connected component size",
       y = "Frequency") +
  theme_minimal(base_size = 11)
ggsave(file.path(STEP3_PLOTS, "03_lcc_null.pdf"), p_lcc_hist, width = 7, height = 5)
cat("  ✓ 03_lcc_null.pdf\n")

# ═════════════════════════════════════════════════════════════════════════════
# 3G. OUTPUTS
# ═════════════════════════════════════════════════════════════════════════════

cat("\n── 3G. Writing Outputs ──\n")

# 03_string_edges.csv
if (!is.null(edges_raw) && nrow(edges_raw) > 0) {
  edge_out <- edges_raw[, c("preferredName_A", "preferredName_B", "score")]
  colnames(edge_out) <- c("node1", "node2", "combined_score")
  edge_out <- edge_out[order(-edge_out$combined_score), ]
  write.csv(edge_out, file.path(STEP3_OUT, "03_string_edges.csv"), row.names = FALSE)
  cat(sprintf("  ✓ 03_string_edges.csv (%d edges)\n", nrow(edge_out)))
}

# 03_node_centrality.csv
write.csv(ctab, file.path(STEP3_OUT, "03_node_centrality.csv"), row.names = FALSE)
cat(sprintf("  ✓ 03_node_centrality.csv (%d nodes, %d hubs)\n",
            nrow(ctab), n_hubs))

# 03_modules.csv
if (nrow(modules) > 0) {
  write.csv(modules, file.path(STEP3_OUT, "03_modules.csv"), row.names = FALSE)
  cat(sprintf("  ✓ 03_modules.csv (%d genes, %d modules)\n",
              nrow(modules), length(unique(modules$module))))
}

# 03_connectivity_test.txt
writeLines(c(
  "=== STEP 3 — PPI Connectivity Test ===",
  "",
  sprintf("STRING confidence cutoff: %.1f", STRING_SCORE_CUT),
  "",
  "── Observed Network ──",
  sprintf("  Nodes: %d (of 29 shared-signature genes)", n_nodes),
  sprintf("  Edges: %d", n_edges),
  sprintf("  Largest connected component (LCC): %d", lcc),
  sprintf("  Isolated nodes: %d (no STRING interactions at this threshold)", n_isolates),
  sprintf("  Edge density: %.4f (%d / %d possible pairs)",
          n_edges / n_possible_pairs, n_edges, n_possible_pairs),
  "",
  "── Null Model (shared-measurable universe, 14,886 genes) ──",
  sprintf("  Null type: random gene sets of size 29 from universe"),
  sprintf("  Null edge count distribution:"),
  if (!is.null(null_edges_vec)) {
    c(sprintf("    Mean = %.2f, SD = %.2f, Max = %d (N=%d draws)",
              null_mean, null_sd, null_max, length(null_edges_vec)),
      sprintf("    Negative binomial p (edges): %.3e", p_edges_nb),
      sprintf("    Empirical p (edges >= %d): %.4f", n_edges, emp_p_edges))
  } else {
    c(sprintf("    Genome-wide density estimate: %.4f", est_p_edge),
      sprintf("    Expected edges: %.1f", expected_edges),
      sprintf("    Binomial p: %.3e", p_edges_nb))
  },
  sprintf("  LCC permutation p (B=%d): %.4e", PERM_B, p_lcc),
  "",
  "── Interpretation ──",
  if (p_edges_nb < 0.05 && p_lcc < 0.05) {
    "  The network is SIGNIFICANTLY connected (p < 0.05 for both edges and LCC)."
  } else if (p_edges_nb < 0.05) {
    "  Edge count is significant but LCC is not — suggests many small components."
  } else {
    "  Network is NOT significantly more connected than random gene sets."
  },
  "  This provides STRUCTURAL evidence independent of the Step 2",
  "  direction-agreement statistic.",
  "",
  sprintf("Analysis date: %s", Sys.Date())
), file.path(STEP3_OUT, "03_connectivity_test.txt"))
cat("  ✓ 03_connectivity_test.txt\n")

# ═════════════════════════════════════════════════════════════════════════════
# SUMMARY
# ═════════════════════════════════════════════════════════════════════════════

cat("\n╔══════════════════════════════════════════════════════════╗\n")
cat(sprintf("║  STEP 3 COMPLETE                                       ║\n"))
cat(sprintf("║  Nodes: %d  |  Edges: %d  |  LCC: %d  |  Hubs: %d   ║\n",
            n_nodes, n_edges, lcc, n_hubs))
cat(sprintf("║  Edge p: %.3e  |  LCC p: %.3e                       ║\n",
            p_edges_nb, p_lcc))
cat("╚══════════════════════════════════════════════════════════╝\n")

# Return for downstream steps
invisible(list(
  graph          = g,
  n_nodes        = n_nodes,
  n_edges        = n_edges,
  lcc            = lcc,
  n_isolates     = n_isolates,
  centrality     = ctab,
  modules        = modules,
  p_edges        = p_edges_nb,
  p_lcc          = p_lcc,
  null_mean      = null_mean,
  signature      = S
))
