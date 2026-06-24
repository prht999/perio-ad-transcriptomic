#!/usr/bin/env python
# task09_mtx_to_loom.py
# Convert 10x MTX output to loom file for pySCENIC.

import os
import sys
import gzip
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp
import loompy

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
mtx_dir = os.path.join(base_dir, "scenic_output", "10x_subset")
loom_path = os.path.join(base_dir, "scenic_output", "gingival_sc.loom")

print("Reading 10x MTX from", mtx_dir)
matrix = sio.mmread(os.path.join(mtx_dir, "matrix.mtx.gz"))
print("Matrix shape:", matrix.shape)

# Convert to CSR for loompy (genes x cells)
if not sp.isspmatrix_csr(matrix):
    matrix = matrix.tocsr()

# Features and barcodes
features = pd.read_csv(
    os.path.join(mtx_dir, "features.tsv.gz"),
    sep="\t", header=None, names=["gene_id", "gene_name", "feature_type"]
)
barcodes = pd.read_csv(
    os.path.join(mtx_dir, "barcodes.tsv.gz"),
    sep="\t", header=None, names=["cell_id"]
)
meta = pd.read_csv(os.path.join(mtx_dir, "metadata.csv"))

# Ensure barcode order matches metadata
barcodes["cell_id"] = barcodes["cell_id"].astype(str)
meta["cell_id"] = meta["cell_id"].astype(str)
if not barcodes["cell_id"].equals(meta["cell_id"]):
    meta = meta.set_index("cell_id").loc[barcodes["cell_id"]].reset_index()

row_attrs = {
    "Gene": features["gene_name"].values.astype(str),
    "Accession": features["gene_id"].values.astype(str),
}

col_attrs = {
    "CellID": barcodes["cell_id"].values.astype(str),
    "cell_type": meta["cell_type"].values.astype(str),
    "condition": meta["condition"].values.astype(str),
    "sample_id": meta["sample_id"].values.astype(str),
}

print("Creating loom file at", loom_path)
loompy.create(loom_path, layers={"": matrix}, row_attrs=row_attrs, col_attrs=col_attrs)
print("Done.")
