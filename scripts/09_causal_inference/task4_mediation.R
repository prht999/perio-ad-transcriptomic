# ============================================================
# Task 4 v2: Causal Mediation Analysis
# Fix: use global scope to avoid mediate() scoping issue
# ============================================================

suppressMessages({
  library(mediation)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

set.seed(20240608)

OUT_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output/09_causal_inference"

# ── Gene sets ──
UP_GENES_29 <- c("CXCR4","RGS1","DDIT4L","LY96","PPBP","CD14","LCP1","C10orf10",
                 "SLA","MLKL","SOCS3","ADAMTS1","CSF1R","TCIRG1","MYO1F","BTN3A2")
DOWN_GENES_29 <- c("LOR","ELOVL4","EPCAM","TYRP1","ANKRD29","ALOX12B","XK","PPP1R14C",
                   "SLC16A6","GDA","NEFM","PIGW","NIP7")
UP_PANEL <- c("PPBP","CSF1R","SOCS3","RGS1","TCIRG1")
DOWN_PANEL <- c("ELOVL4","ALOX12B","PIGW","GDA","ANKRD29")

# ── Load data ──
cat("Loading data...\n")
bulk_pd <- readRDS("D:/on going/project on the GO/ad-pd/pd-ad 3/processed/GSE10334_expr_filtered.rds")
fractions <- read.csv(file.path(OUT_DIR, "09_deconvolution_fractions_GSE10334.csv"), stringsAsFactors = FALSE)

samples <- colnames(bulk_pd)
condition <- ifelse(grepl("Control", samples), 0, 1)

# Compute module scores
compute_ms <- function(mat, genes) {
  present <- intersect(genes, rownames(mat))
  colMeans(mat[present, , drop = FALSE])
}

score_up29 <- compute_ms(bulk_pd, UP_GENES_29)
score_down29 <- compute_ms(bulk_pd, DOWN_GENES_29)
score_delta29 <- score_up29 - score_down29
score_up_panel <- compute_ms(bulk_pd, UP_PANEL)
score_down_panel <- compute_ms(bulk_pd, DOWN_PANEL)
score_delta_panel <- score_up_panel - score_down_panel

cat(sprintf("Delta-29 range: [%.3f, %.3f]\n", min(score_delta29), max(score_delta29)))

# Assemble data
mediator_cts <- setdiff(colnames(fractions), c("sample_id", "condition"))

data <- data.frame(
  sample_id = samples,
  condition = condition,
  score_up29 = score_up29,
  score_down29 = score_down29,
  score_delta29 = score_delta29,
  score_up_panel = score_up_panel,
  score_down_panel = score_down_panel,
  score_delta_panel = score_delta_panel
)
frac_sub <- fractions[match(data$sample_id, fractions$sample_id), ]
for (ct in mediator_cts) {
  data[[ct]] <- frac_sub[[ct]]
}

# ── Mediation: one result per combination ──
exposures <- c("score_delta29", "score_up29", "score_down29",
               "score_delta_panel", "score_up_panel", "score_down_panel")

cat("\n── Running mediation (global scope) ──\n")
all_results <- list()

# DEBUG: test single case first
cat("\n--- Quick test: Myeloid.cells ~ score_delta29 ---\n")
mm_test <- lm(Myeloid.cells ~ score_delta29, data = data)
my_test <- glm(condition ~ score_delta29 + Myeloid.cells, data = data, family = binomial)
med_test <- mediate(mm_test, my_test, treat = "score_delta29", mediator = "Myeloid.cells",
                    boot = TRUE, sims = 500)
s_test <- summary(med_test)
cat(sprintf("ACME=%.4f p=%.3f prop=%.3f\n", s_test$d0, s_test$d0.p, s_test$n0))

# Now run all
for (exp_var in exposures) {
  cat(sprintf("\nExposure: %s\n", exp_var))
  for (med in mediator_cts) {
    if (sd(data[[med]]) < 1e-6) {
      cat(sprintf("  %-22s: SKIP (zero variance)\n", med))
      next
    }
    cat(sprintf("  %-22s: ", med))

    # Model M (mediator ~ exposure) — in global scope
    fmla_m <- as.formula(paste("`", med, "` ~ ", exp_var, sep = ""))
    mod_m <- lm(fmla_m, data = data)

    # Model Y (outcome ~ exposure + mediator)
    fmla_y <- as.formula(paste("condition ~ ", exp_var, " + `", med, "`", sep = ""))
    mod_y <- glm(fmla_y, data = data, family = binomial(link = "logit"))

    # Mediation
    med_out <- tryCatch({
      mediate(mod_m, mod_y, treat = exp_var, mediator = med,
              boot = TRUE, sims = 1000)
    }, error = function(e) {
      cat(sprintf("FAIL: %s\n", e$message))
      NULL
    })

    if (is.null(med_out)) next

    sm <- summary(med_out)

    result <- data.frame(
      exposure = exp_var,
      mediator = med,
      ACME = sm$d0,
      ACME_ci_lower = sm$d0.ci[1],
      ACME_ci_upper = sm$d0.ci[2],
      ACME_p = sm$d0.p,
      ADE = sm$z0,
      ADE_ci_lower = sm$z0.ci[1],
      ADE_ci_upper = sm$z0.ci[2],
      ADE_p = sm$z0.p,
      total_effect = sm$tau.coef,
      total_p = sm$tau.p,
      prop_mediated = sm$n0,
      prop_mediated_ci_lower = sm$n0.ci[1],
      prop_mediated_ci_upper = sm$n0.ci[2],
      prop_mediated_p = sm$n0.p,
      stringsAsFactors = FALSE
    )

    all_results[[length(all_results) + 1]] <- result
    cat(sprintf("ACME=%.4f p=%.3f prop=%.3f\n",
                result$ACME, result$ACME_p, result$prop_mediated))
  }
}

med_df <- bind_rows(all_results)

if (nrow(med_df) == 0) {
  stop("No mediation results produced.")
}

# FDR correction
med_df$FDR_ACME <- p.adjust(med_df$ACME_p, method = "BH")
med_df$FDR_ADE <- p.adjust(med_df$ADE_p, method = "BH")

# Significant
sig_med <- med_df %>% filter(FDR_ACME < 0.05) %>% arrange(FDR_ACME)

cat("\n=== SIGNIFICANT MEDIATORS (FDR < 0.05) ===\n")
if (nrow(sig_med) > 0) {
  print(sig_med[, c("exposure","mediator","ACME","ACME_p","FDR_ACME","prop_mediated")])
} else {
  cat("  None passed FDR<0.05. Top results:\n")
  top <- med_df %>% arrange(ACME_p) %>% head(10)
  print(top[, c("exposure","mediator","ACME","ACME_p","FDR_ACME","prop_mediated")])
}

# Save
write.csv(med_df, file.path(OUT_DIR, "09_mediation_all_results.csv"), row.names = FALSE)
if (nrow(sig_med) > 0) {
  write.csv(sig_med, file.path(OUT_DIR, "09_mediation_significant_results.csv"), row.names = FALSE)
}
write.csv(data, file.path(OUT_DIR, "09_mediation_input_data.csv"), row.names = FALSE)

# ── Visualization ──
for (exp_lbl in unique(med_df$exposure)) {
  med_exp <- med_df %>% filter(exposure == exp_lbl)
  if (nrow(med_exp) == 0) next

  exp_title <- gsub("score_", "", exp_lbl)
  p <- ggplot(med_exp, aes(x = ACME, y = reorder(mediator, ACME))) +
    geom_point(aes(color = FDR_ACME < 0.05), size = 3) +
    geom_errorbarh(aes(xmin = ACME_ci_lower, xmax = ACME_ci_upper), height = 0.2) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    scale_color_manual(values = c("TRUE" = "#A23B72", "FALSE" = "grey60"), guide = "none") +
    labs(title = paste("Mediation:", exp_title, "→ Cell Fraction → PD"),
         x = "ACME (logit scale)", y = "Cell Type") +
    theme_minimal(base_size = 12)

  ggsave(file.path(OUT_DIR, sprintf("09_mediation_forest_%s.pdf", exp_lbl)),
         p, width = 8, height = 5)
}

cat("\n=== TASK 4 COMPLETE ===\n")
cat(sprintf("Total tests: %d, Significant (FDR<0.05): %d\n", nrow(med_df), nrow(sig_med)))
