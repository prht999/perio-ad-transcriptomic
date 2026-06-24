#!/usr/bin/env python3
"""Regenerate the locked Step 7 qPCR panel files. No dependencies beyond stdlib."""
import csv

panel = [
    # gene, arm, direction, role, mean_auroc, comp_cor, theme, rationale
    ("PPBP","immune-UP","UP","shared-driver",0.801,0.365,"chemokine signaling","Chemokine/neutrophil; composition-clean"),
    ("CSF1R","immune-UP","UP","shared-driver",0.830,0.649,"myeloid/cytokine","PPI hub; only hub below comp threshold"),
    ("SOCS3","immune-UP","UP","shared-driver",0.794,0.393,"cytokine/JAK-STAT","Hub; lowest comp_cor in UP arm"),
    ("RGS1","immune-UP","UP","shared-driver",0.839,0.587,"G-protein signaling","Robust immune-UP; composition-clean"),
    ("TCIRG1","immune-UP","UP","shared-driver",0.815,0.516,"neutrophil degranulation","Composition-clean immune-UP"),
    ("ELOVL4","metabolic-DOWN","DOWN","shared-driver",0.876,0.660,"membrane lipid biosynthesis","Lipid/FA-elongation theme anchor (novel)"),
    ("ALOX12B","metabolic-DOWN","DOWN","shared-driver",0.787,0.541,"lipid/hepoxilin","Lipid theme anchor"),
    ("PIGW","metabolic-DOWN","DOWN","shared-driver",0.840,0.470,"GPI-anchor/membrane lipid","Membrane-lipid theme anchor"),
    ("GDA","metabolic-DOWN","DOWN","shared-driver",0.742,0.443,"purine catabolism","Single-gene purine signal; composition-clean"),
    ("ANKRD29","metabolic-DOWN","DOWN","shared-driver",0.906,0.642,"(none - individual DEG)","Highest DOWN AUROC; composition-clean"),
    ("CD14","control","UP","positive-control",0.851,0.840,"infiltration marker","LABELLED infiltration control - NOT a shared-driver"),
]
panel_cols = ["gene","arm","direction","role","mean_auroc","comp_cor","theme","rationale"]

refs = [
    ("RPLP0","low CV across all 4 cohorts","Verify CV/expression in actual qPCR matrix before ordering"),
    ("RPL41","low CV across all 4 cohorts","Verify CV/expression in actual qPCR matrix before ordering"),
    ("INTS4","low CV across all 4 cohorts","Verify CV/expression in actual qPCR matrix before ordering"),
]
ref_cols = ["gene","selection_basis","note"]

with open("output/07_panel_final.csv","w",newline="") as f:
    w = csv.writer(f); w.writerow(panel_cols); w.writerows(panel)

with open("output/07_reference_genes.csv","w",newline="") as f:
    w = csv.writer(f); w.writerow(ref_cols); w.writerows(refs)

# sanity checks
shared = [r for r in panel if r[3]=="shared-driver"]
up = [r for r in shared if r[2]=="UP"]; down = [r for r in shared if r[2]=="DOWN"]
print(f"Shared-drivers: {len(shared)} ({len(up)} UP / {len(down)} DOWN)")
print(f"Control: {[r[0] for r in panel if r[3]=='positive-control']}")
print(f"Max comp_cor among shared-drivers: {max(r[5] for r in shared):.3f} (must be <0.70)")
assert "TYRP1" not in [r[0] for r in panel] and "EPCAM" not in [r[0] for r in panel]
assert "ANKRD29" in [r[0] for r in panel]
print("All checks passed. Files written: 07_panel_final.csv, 07_reference_genes.csv")
