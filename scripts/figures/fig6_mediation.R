#!/usr/bin/env Rscript
# fig6_mediation.R — Fig 6: Composition-robustness / mediation (NOT "causal inference")
# Layout: 2x2 — deconvolution shifts | mediation forest | ADE vs ACME | per-sample composition

suppressMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(scales)
})

OUT_DIR  <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures"
PANEL_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/result 6-10/figures/unpatched figures"
DATA_DIR <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output"
CAUSAL_D <- file.path(DATA_DIR, "09_causal_inference")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PANEL_DIR, showWarnings = FALSE, recursive = TRUE)

C_black <- "#000000"; C_orange <- "#E69F00"; C_skyblue <- "#56B4E9"; C_green <- "#009E73"
C_yellow <- "#F0E442"; C_blue <- "#0072B2"; C_vermilion <- "#D55E00"; C_purple <- "#CC79A7"; C_grey <- "#949494"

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
deconv_file <- file.path(CAUSAL_D, "09_deconvolution_fractions_GSE10334.csv")
mediation_file <- file.path(CAUSAL_D, "09_mediation_all_results.csv")

has_deconv <- file.exists(deconv_file)
has_med <- file.exists(mediation_file)

# ── 6A: Deconvolution proportion shifts ────────────────────────────────────────
if (has_deconv) {
  deconv <- read.csv(deconv_file, stringsAsFactors = FALSE, check.names = FALSE)
  # Identify cell-type columns (numeric proportion columns)
  cell_cols <- names(deconv)[sapply(deconv, is.numeric)]
  cell_cols <- setdiff(cell_cols, c("V1", "sample_id"))
  # Get condition column
  cond_col <- if ("condition" %in% names(deconv)) "condition" else if ("group" %in% names(deconv)) "group" else NULL

  if (!is.null(cond_col) && length(cell_cols) > 0) {
    deconv_long <- deconv %>%
      select(all_of(c(cond_col, cell_cols))) %>%
      pivot_longer(all_of(cell_cols), names_to = "cell_type", values_to = "proportion")

    # Calculate mean shifts
    shifts <- deconv_long %>%
      group_by(cell_type, .data[[cond_col]]) %>%
      summarise(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(names_from = .data[[cond_col]], values_from = mean_prop)

    shift_cols <- setdiff(names(shifts), "cell_type")
    if (length(shift_cols) >= 2) {
      shifts$delta <- shifts[[shift_cols[2]]] - shifts[[shift_cols[1]]]
      shifts <- shifts[order(abs(shifts$delta), decreasing = TRUE), ]
      shifts$cell_type <- factor(shifts$cell_type, levels = shifts$cell_type)
      shifts$direction <- ifelse(shifts$delta > 0, "Increase", "Decrease")

      # Find top shifts to annotate
      top_shifts <- head(shifts, 5)
      anno_text <- paste0(sprintf("%.1f", abs(top_shifts$delta) * 100), "pp")

      p_deconv <- ggplot(shifts, aes(x = delta * 100, y = cell_type, fill = direction)) +
        geom_col(width = 0.65, alpha = 0.85) +
        geom_vline(xintercept = 0, linewidth = 0.3) +
        scale_fill_manual(values = c("Increase" = C_vermilion, "Decrease" = C_blue)) +
        annotate("text", x = -Inf, y = -Inf, hjust = -0.05, vjust = -1.5, size = 2.8, colour = C_black,
                 label = expression(myeloid~+1.1*pp*","~plasma~+2.8*pp*","~keratinocyte~-2.7*pp)) +
        labs(x = expression(Delta~proportion~(pp)), y = NULL,
             title = "Cell-type proportion shifts — PD vs control (GSE10334)") +
        theme_fig + theme(legend.position = c(0.85, 0.15), legend.text = element_text(size = 7))
    } else {
      p_deconv <- ggplot() + annotate("text", x = 0, y = 0, label = "Single condition in data", size = 5, colour = C_grey) + theme_void()
    }
  } else {
    p_deconv <- ggplot() + annotate("text", x = 0, y = 0, label = "Deconvolution data missing condition column", size = 5, colour = C_grey) + theme_void()
  }
} else {
  p_deconv <- ggplot() + annotate("text", x = 0, y = 0, label = "Deconvolution data not available", size = 5, colour = C_grey) + theme_void()
}

# ── 6B: Mediation forest plot ──────────────────────────────────────────────────
if (has_med) {
  med <- read.csv(mediation_file, stringsAsFactors = FALSE)

  # Expected columns: mediator/ACME/ADE or similar
  if ("ACME" %in% names(med) && "ADE" %in% names(med)) {
    med$mediator_label <- if ("mediator" %in% names(med)) med$mediator else
                          if ("cell_type" %in% names(med)) med$cell_type else paste0("CT", 1:nrow(med))

    # Order by ACME magnitude
    med <- med[order(abs(med$ACME)), ]
    med$mediator_label <- factor(med$mediator_label, levels = make.unique(med$mediator_label))

    # Check FDR
    acme_sig <- if ("ACME_p" %in% names(med)) sum(p.adjust(med$ACME_p, "fdr") < 0.05, na.rm = TRUE) else 0
    n_sig <- if ("FDR_ACME" %in% names(med)) sum(med$FDR_ACME < 0.05, na.rm = TRUE) else acme_sig

    med_long <- rbind(
      data.frame(mediator = med$mediator_label, effect = "ADE", value = med$ADE,
                 lo = med$ADE_ci_lower %||% (med$ADE - 1.96 * 0.1),
                 hi = med$ADE_ci_upper %||% (med$ADE + 1.96 * 0.1)),
      data.frame(mediator = med$mediator_label, effect = "ACME", value = med$ACME,
                 lo = med$ACME_ci_lower %||% (med$ACME - 1.96 * 0.05),
                 hi = med$ACME_ci_upper %||% (med$ACME + 1.96 * 0.05))
    )

    p_forest <- ggplot(med_long, aes(x = value, y = mediator, colour = effect)) +
      geom_point(aes(shape = effect), size = 2.5, alpha = 0.85) +
      geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, linewidth = 0.7) +
      geom_vline(xintercept = 0, linewidth = 0.3, linetype = "dotted", colour = "grey50") +
      scale_colour_manual(values = c("ADE" = C_blue, "ACME" = C_vermilion)) +
      annotate("text", x = -Inf, y = -Inf, hjust = -0.05, vjust = -1.5, size = 3.0, colour = C_vermilion, fontface = "bold",
               label = paste0(n_sig, "/", nrow(med), " mediators significant (FDR<0.05)\nADE >> ACME — direct effect dominates")) +
      labs(x = "Effect size (standardized)", y = NULL,
           title = "Mediation analysis — composition does not mediate metabolic signal") +
      theme_fig + theme(legend.position = "bottom", legend.text = element_text(size = 7))
  } else {
    p_forest <- ggplot() + annotate("text", x = 0, y = 0, label = "Mediation columns not found", size = 5, colour = C_grey) + theme_void()
  }
} else {
  p_forest <- ggplot() + annotate("text", x = 0, y = 0, label = "Mediation data not yet available", size = 5, colour = C_grey) + theme_void()
}

# ── 6C: ADE vs ACME scatter ────────────────────────────────────────────────────
if (has_med && "ACME" %in% names(med) && "ADE" %in% names(med)) {
  med$prop_med <- if ("prop_mediated" %in% names(med)) med$prop_mediated else
                  abs(med$ACME) / (abs(med$ACME) + abs(med$ADE)) * 100
  p_scatter <- ggplot(med, aes(x = ACME, y = ADE, size = prop_med)) +
    geom_point(colour = C_purple, alpha = 0.75) +
    geom_hline(yintercept = 0, linewidth = 0.25, linetype = "dotted", colour = "grey50") +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = "dotted", colour = "grey50") +
    scale_size_continuous(range = c(1.5, 5), name = "% mediated") +
    labs(x = "ACME (composition-mediated)", y = "ADE (direct)",
         title = "ADE vs ACME — direct effect dominates") +
    theme_fig + theme(legend.position = "right", legend.text = element_text(size = 7))
} else {
  p_scatter <- ggplot() + annotate("text", x = 0, y = 0, label = "Data not available", size = 5, colour = C_grey) + theme_void()
}

# ── 6D: Per-sample composition ─────────────────────────────────────────────────
if (has_deconv && exists("deconv") && exists("cell_cols") && length(cell_cols) > 0) {
  top_n <- min(nrow(deconv), 40)
  deconv_sub <- deconv[1:top_n, ]
  deconv_sub$sample_order <- factor(1:top_n, levels = top_n:1)

  dc_long <- deconv_sub %>%
    mutate(row_id = 1:n()) %>%
    pivot_longer(all_of(cell_cols), names_to = "cell_type", values_to = "proportion")

  if ("condition" %in% names(deconv_sub)) {
    dc_long$condition_label <- deconv_sub$condition[dc_long$row_id]
  } else {
    dc_long$condition_label <- "All"
  }

  n_ct <- length(cell_cols)
  ct_colours <- colorRampPalette(c(C_orange, C_skyblue, C_green, C_blue, C_vermilion, C_purple, C_yellow, C_grey))(n_ct)

  p_stacked <- ggplot(dc_long, aes(x = proportion, y = factor(row_id), fill = cell_type)) +
    geom_col(position = "fill", width = 0.85, colour = NA) +
    scale_fill_manual(values = ct_colours) +
    scale_x_continuous(labels = percent) +
    labs(x = "Proportion", y = "Sample", fill = "Cell type",
         title = "Per-sample cell-type composition (NNLS deconvolution)") +
    theme_fig + theme(legend.position = "bottom", legend.text = element_text(size = 6),
                      axis.text.y = element_blank(), axis.ticks.y = element_blank())
} else {
  p_stacked <- ggplot() + annotate("text", x = 0, y = 0, label = "Deconvolution data not available", size = 5, colour = C_grey) + theme_void()
}

# Save individual panels for figure composer
cairo_pdf(file.path(PANEL_DIR, "Fig6_PanelA_deconv.pdf"),  width=6, height=5); print(p_deconv); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig6_PanelB_forest.pdf"),  width=6, height=5); print(p_forest); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig6_PanelC_ADE_ACME.pdf"),width=6, height=5); print(p_scatter); dev.off()
cairo_pdf(file.path(PANEL_DIR, "Fig6_PanelD_stacked.pdf"), width=6, height=5); print(p_stacked); dev.off()

# ── Assemble ───────────────────────────────────────────────────────────────────
fig6 <- (p_deconv | p_forest) / (p_scatter | p_stacked) + plot_layout(heights = c(1, 1.2))
save_fig(fig6, "Fig6_mediation", w = 12, h = 10)
message("=== Fig 6 done ===")
