#!/usr/bin/env python
# task09_adj_to_regulons.py
# Build regulons (GMT + CSV) from the custom signature-restricted adjacency matrix.
# Because pySCENIC ctx fails in this Windows/Python-3.8 environment
# (multiprocessing_on_dill incompatibility / dask hang), we use the GRNBoost2-like
# adjacency directly as regulons.

import os
import pandas as pd

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
adj_file = os.path.join(base_dir, "scenic_output", "adj.csv")
sig_file = os.path.join(base_dir, "output", "02_shared_signature.csv")
gmt_out = os.path.join(base_dir, "scenic_output", "regulons.gmt")
csv_out = os.path.join(base_dir, "scenic_output", "regulons.csv")

adj = pd.read_csv(adj_file)

# Load signature genes
sig_df = pd.read_csv(sig_file)
gene_col = "gene" if "gene" in sig_df.columns else "Gene"
sig_genes = set(sig_df[gene_col].astype(str).str.strip())
metabolic_down = {"ELOVL4", "ALOX12B", "PIGW", "GDA", "ANKRD29"}

# Build regulons: for each TF, keep top targets by importance
top_n = 50
records = []
gmt_lines = []
for tf, group in adj.groupby("TF"):
    group = group.sort_values("importance", ascending=False)
    top = group.head(top_n)
    targets = top["target"].tolist()
    if len(targets) == 0:
        continue
    # GMT line: name, description (NA), tab-separated genes
    gmt_lines.append("\t".join([tf, "NA"] + targets))
    n_sig = len(set(targets) & sig_genes)
    n_met = len(set(targets) & metabolic_down)
    records.append({
        "TF": tf,
        "n_targets": len(targets),
        "n_signature_targets": n_sig,
        "n_metabolic_down_targets": n_met,
        "targets": ";".join(targets),
    })

with open(gmt_out, "w") as f:
    f.write("\n".join(gmt_lines) + "\n")

regulons = pd.DataFrame(records)
regulons = regulons.sort_values("n_metabolic_down_targets", ascending=False)
regulons.to_csv(csv_out, index=False)

print(f"Regulons: {len(regulons)}")
print(f"GMT written to {gmt_out}")
print(f"CSV written to {csv_out}")
print("Top regulons by metabolic-DOWN targets:")
print(regulons.head(10).to_string(index=False))
