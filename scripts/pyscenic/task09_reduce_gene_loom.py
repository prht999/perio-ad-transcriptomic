#!/usr/bin/env python
# task09_reduce_gene_loom.py
# Create a smaller loom containing only the union of TFs and the 29-gene signature,
# used to speed up the pySCENIC grn step. The full-gene 4k loom is retained for AUCell.

import os
import numpy as np
import pandas as pd
import loompy

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
loom_in = os.path.join(base_dir, "scenic_output", "gingival_sc_4k.loom")
loom_out = os.path.join(base_dir, "scenic_output", "gingival_sc_4k_tfsig.loom")
tf_file = os.path.join(base_dir, "scenic_output", "databases", "hs_hgnc_tfs.txt")
sig_file = os.path.join(base_dir, "output", "02_shared_signature.csv")

# Load TF list
tfs = set(pd.read_csv(tf_file, header=None)[0].astype(str).str.strip())

# Load signature genes
sig = pd.read_csv(sig_file)
gene_col = "gene" if "gene" in sig.columns else "Gene"
sig_genes = set(sig[gene_col].astype(str).str.strip())
print(f"TFs: {len(tfs)}, signature genes: {len(sig_genes)}")

keep_genes = sorted(tfs.union(sig_genes))
print(f"Union genes to keep: {len(keep_genes)}")

with loompy.connect(loom_in) as ds:
    gene_names = ds.ra.Gene.astype(str)
    keep_mask = np.isin(gene_names, keep_genes)
    kept = gene_names[keep_mask]
    print(f"Genes present in loom: {kept.shape[0]}")
    matrix = ds[keep_mask, :]
    row_attrs = {"Gene": kept, "Accession": ds.ra.Accession[keep_mask]}
    col_attrs = {
        "CellID": ds.ca.CellID,
        "cell_type": ds.ca.cell_type,
        "condition": ds.ca.condition,
        "sample_id": ds.ca.sample_id,
    }
    loompy.create(loom_out, layers={"": matrix}, row_attrs=row_attrs, col_attrs=col_attrs)

print("Wrote", loom_out, "shape", matrix.shape)

# Save kept gene list
pd.DataFrame({"gene": kept}).to_csv(
    os.path.join(base_dir, "scenic_output", "grn_gene_subset.csv"), index=False
)
