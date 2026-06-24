#!/usr/bin/env python
# task09_subsample_loom.py
# Subsample the existing loom to a smaller balanced subset for faster pySCENIC.

import os
import numpy as np
import pandas as pd
import loompy

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
loom_in = os.path.join(base_dir, "scenic_output", "gingival_sc.loom")
loom_out = os.path.join(base_dir, "scenic_output", "gingival_sc_4k.loom")
meta_path = os.path.join(base_dir, "scenic_output", "10x_subset", "metadata.csv")

target_total = 4000
np.random.seed(2025)

print("Opening loom", loom_in)
with loompy.connect(loom_in) as ds:
    cell_ids = ds.ca.CellID
    cell_types = ds.ca.cell_type
    conditions = ds.ca.condition
    genes = ds.ra.Gene
    accessions = ds.ra.Accession
    print("Input shape:", ds.shape)

    meta = pd.read_csv(meta_path)
    meta["cell_id"] = meta["cell_id"].astype(str)
    meta = meta.set_index("cell_id").loc[cell_ids].reset_index()
    meta["cell_type"] = cell_types
    meta["condition"] = conditions

    strata = meta["cell_type"] + "_" + meta["condition"]
    strata_counts = meta.groupby(strata).size()
    n_strata = len(strata_counts)
    per_stratum = max(1, target_total // n_strata)
    print(f"Strata={n_strata}, per_stratum={per_stratum}")

    selected = []
    for s, group in meta.groupby(strata):
        n = min(len(group), per_stratum)
        selected.extend(group.sample(n=n).index.tolist())
    selected = sorted(selected)
    print("Selected cells:", len(selected))
    print(meta.iloc[selected].groupby(["cell_type", "condition"]).size().unstack(fill_value=0))

    print("Loading full matrix...")
    matrix = ds[:, :]
    print("Matrix shape:", matrix.shape)
    matrix_sub = matrix[:, selected]

    row_attrs = {"Gene": genes, "Accession": accessions}
    col_attrs = {
        "CellID": meta.iloc[selected]["cell_id"].values,
        "cell_type": meta.iloc[selected]["cell_type"].values,
        "condition": meta.iloc[selected]["condition"].values,
        "sample_id": meta.iloc[selected]["sample_id"].values,
    }

    print("Writing", loom_out)
    loompy.create(loom_out, layers={"": matrix_sub}, row_attrs=row_attrs, col_attrs=col_attrs)

print("Done.")
strategy = pd.DataFrame({
    "input_cells": matrix.shape[1],
    "selected_cells": len(selected),
    "n_strata": n_strata,
    "per_stratum_max": per_stratum,
    "target_total": target_total,
}, index=[0])
strategy.to_csv(os.path.join(base_dir, "scenic_output", "downsample_strategy_4k.csv"), index=False)
