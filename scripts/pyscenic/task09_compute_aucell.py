#!/usr/bin/env python
# task09_compute_aucell.py
# Compute AUCell scores from the 4k loom and the GMT regulons.
# pyscenic aucell succeeded in calculating AUCs but crashed during binarization
# before writing them to the loom, so we recompute using ctxcore.recovery.

import os
import logging
import numpy as np
import pandas as pd
import loompy
from ctxcore.genesig import GeneSignature
from ctxcore.recovery import enrichment4cells

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
loom_path = os.path.join(base_dir, "scenic_output", "gingival_sc_4k.loom")
gmt_path = os.path.join(base_dir, "scenic_output", "regulons.gmt")
out_csv = os.path.join(base_dir, "output", "task09", "aucell_matrix.csv")

# Load loom
logging.info("Loading loom %s", loom_path)
with loompy.connect(loom_path) as ds:
    genes = ds.ra.Gene.astype(str)
    cells = ds.ca.CellID.astype(str)
    cell_types = ds.ca.cell_type.astype(str)
    conditions = ds.ca.condition.astype(str)
    sample_ids = ds.ca.sample_id.astype(str)
    expr = ds[:, :].T  # cells x genes, dense

expr_df = pd.DataFrame(expr, index=cells, columns=genes)
logging.info("Expression matrix shape: %s", expr_df.shape)

# Rank per cell (highest expression = highest rank)
logging.info("Ranking expression per cell...")
rank_df = expr_df.rank(axis=1, method="average", ascending=False)

del expr_df, expr

# Load regulons
regulons = GeneSignature.from_gmt(gmt_path)
logging.info("Loaded %d regulons", len(regulons))

# Compute AUC per regulon
auc_results = []
for i, regulon in enumerate(regulons):
    if (i + 1) % 200 == 0:
        logging.info("Processed %d/%d regulons", i + 1, len(regulons))
    df = enrichment4cells(rank_df, regulon, auc_threshold=0.05)
    if not df.empty:
        df = df.reset_index()[['Cell', 'AUC']]
        df['Regulon'] = regulon.name
        auc_results.append(df)

auc_all = pd.concat(auc_results, ignore_index=True)
auc_mtx = auc_all.pivot(index='Cell', columns='Regulon', values='AUC')
auc_mtx = auc_mtx.reindex(index=cells)

# Add metadata
meta = pd.DataFrame({
    'CellID': cells,
    'cell_type': cell_types,
    'condition': conditions,
    'sample_id': sample_ids,
}, index=cells)
combined = pd.concat([meta, auc_mtx], axis=1)
combined.to_csv(out_csv)
logging.info("Wrote AUCell matrix: %s", out_csv)
logging.info("Shape: %s", combined.shape)
