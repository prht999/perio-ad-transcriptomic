###############################################################################
# STEP 7 LOCK — Write locked panel CSVs (Python-equivalent in R to avoid lock)
###############################################################################

OUT_D <- "D:/on going/project on the GO/ad-pd/pd-ad 3/output"

# Locked panel
panel <- data.frame(
  gene          = c("PPBP","CSF1R","SOCS3","RGS1","TCIRG1",
                    "ELOVL4","ALOX12B","PIGW","GDA","ANKRD29","CD14"),
  arm           = c(rep("immune-UP",5), rep("metabolic-DOWN",5), "control"),
  direction     = c(rep("UP",5), rep("DOWN",5), "UP"),
  role          = c(rep("shared-driver",10), "positive-control"),
  mean_auroc    = c(0.801,0.830,0.794,0.839,0.815,0.876,0.787,0.840,0.742,0.906,0.851),
  comp_cor      = c(0.365,0.649,0.393,0.587,0.516,0.660,0.541,0.470,0.443,0.642,0.840),
  theme         = c("chemokine signaling","myeloid/cytokine","cytokine/JAK-STAT",
                    "G-protein signaling","neutrophil degranulation",
                    "membrane lipid biosynthesis","lipid/hepoxilin",
                    "GPI-anchor/membrane lipid","purine catabolism",
                    "(none - individual DEG)","infiltration marker"),
  rationale     = c("Chemokine/neutrophil; composition-clean",
                    "PPI hub; only hub below comp threshold",
                    "Hub; lowest comp_cor in UP arm",
                    "Robust immune-UP; composition-clean",
                    "Composition-clean immune-UP",
                    "Lipid/FA-elongation theme anchor (novel)",
                    "Lipid theme anchor",
                    "Membrane-lipid theme anchor",
                    "Single-gene purine signal; composition-clean",
                    "Highest DOWN AUROC; composition-clean",
                    "LABELLED infiltration control - NOT a shared-driver"),
  stringsAsFactors = FALSE
)

# Locked reference genes
ref <- data.frame(
  gene           = c("RPLP0","RPL41","INTS4"),
  selection_basis = rep("low CV across all 4 cohorts", 3),
  note            = rep("Verify CV/expression in actual qPCR matrix before ordering", 3),
  stringsAsFactors = FALSE
)

# Overwrite
write.csv(panel, file.path(OUT_D, "07_panel_final.csv"), row.names = FALSE)
write.csv(ref,   file.path(OUT_D, "07_reference_genes.csv"), row.names = FALSE)

# Sanity checks
stopifnot(!"TYRP1" %in% panel$gene)
stopifnot(!"EPCAM" %in% panel$gene)
stopifnot("ANKRD29" %in% panel$gene)
stopifnot("CD14" %in% panel$gene)

drivers <- panel[panel$role == "shared-driver", ]
cat(sprintf("Shared-drivers: %d (%d UP / %d DOWN)\n",
            nrow(drivers), sum(drivers$direction=="UP"), sum(drivers$direction=="DOWN")))
cat(sprintf("Control: %s\n", paste(panel$gene[panel$role=="positive-control"], collapse=", ")))
cat(sprintf("Max comp_cor among shared-drivers: %.3f (must be <0.70)\n", max(drivers$comp_cor)))
cat("All checks passed. Files written: 07_panel_final.csv, 07_reference_genes.csv\n")
