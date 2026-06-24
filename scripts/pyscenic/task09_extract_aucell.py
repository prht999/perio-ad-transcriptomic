#!/usr/bin/env python
# task09_extract_aucell.py
# Extract AUCell matrix and cell metadata from aucell.loom into CSV for R plotting.

import os
import pandas as pd
import loompy

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
loom_path = os.path.join(base_dir, "scenic_output", "aucell.loom")
out_csv = os.path.join(base_dir, "output", "task09", "aucell_matrix.csv")

with loompy.connect(loom_path) as ds:
    cell_ids = ds.ca.CellID.astype(str)
    cell_types = ds.ca.cell_type.astype(str)
    conditions = ds.ca.condition.astype(str)
    sample_ids = ds.ca.sample_id.astype(str)
    # Regulon AUCs are column attributes starting with "Regulon" or containing the TF names.
    # In pyscenic aucell output, column attribute names are the regulon names.
    # Identify attributes that are not metadata and have length = n_cells.
    auc_attrs = {}
    for key in ds.ca.keys():
        if key in ("CellID", "cell_type", "condition", "sample_id"):
            continue
        val = ds.ca[key]
        if hasattr(val, "__len__") and len(val) == len(cell_ids):
            auc_attrs[key] = val
    auc_df = pd.DataFrame(auc_attrs, index=cell_ids)

meta_df = pd.DataFrame({
    "CellID": cell_ids,
    "cell_type": cell_types,
    "condition": conditions,
    "sample_id": sample_ids,
}, index=cell_ids)

combined = pd.concat([meta_df, auc_df], axis=1)
combined.to_csv(out_csv)
print("Wrote", out_csv, "shape", combined.shape)
print("Regulons:", len(auc_attrs))
