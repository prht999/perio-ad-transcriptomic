#!/usr/bin/env python
# task09_grn_signature.py
# Custom GRN inference restricted to the 29-gene shared signature as targets.
# Uses scikit-learn GradientBoostingRegressor with the same hyperparameters
# GRNBoost2/arboreto falls back to when xgboost is absent. Edges are formatted
# as the pySCENIC adj.csv (TF, target, importance).

import os
import logging
import numpy as np
import pandas as pd
import loompy
from sklearn.ensemble import GradientBoostingRegressor

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
loom_path = os.path.join(base_dir, "scenic_output", "gingival_sc_4k_tfsig.loom")
sig_file = os.path.join(base_dir, "output", "02_shared_signature.csv")
tf_file = os.path.join(base_dir, "scenic_output", "databases", "hs_hgnc_tfs.txt")
adj_out = os.path.join(base_dir, "scenic_output", "adj.csv")

top_n_per_target = 100

# Load signature genes
sig_df = pd.read_csv(sig_file)
gene_col = "gene" if "gene" in sig_df.columns else "Gene"
direction_col = "direction" if "direction" in sig_df.columns else "Direction"
sig_genes = sig_df[gene_col].astype(str).str.strip().tolist()
metabolic_down = {"ELOVL4", "ALOX12B", "PIGW", "GDA", "ANKRD29"}

# Load TFs
tfs = set(pd.read_csv(tf_file, header=None)[0].astype(str).str.strip())

with loompy.connect(loom_path) as ds:
    genes = ds.ra.Gene.astype(str)
    X = ds[:, :].T  # cells x genes (dense)

# Build expression DataFrame
df = pd.DataFrame(X, columns=genes)

# TF feature matrix: use TFs that are present and have non-zero variance
tf_genes = sorted([g for g in genes if g in tfs])
tf_var = df[tf_genes].var()
expressed_tfs = tf_var[tf_var > 0].index.tolist()
X_tfs = df[expressed_tfs].values
logging.info("Cells: %d | TF features: %d | Signature targets: %d", X_tfs.shape[0], len(expressed_tfs), len(sig_genes))

# GRNBoost2 sklearn fallback hyperparameters
regressor = GradientBoostingRegressor(
    learning_rate=0.01,
    n_estimators=500,
    max_features=0.1,
    subsample=0.9,
    max_depth=3,
    random_state=2025,
)

links = []
for target in sig_genes:
    if target not in df.columns:
        logging.warning("Signature gene %s not found in loom; skipping", target)
        continue
    y = df[target].values
    # skip if target has no variance
    if np.var(y) == 0:
        logging.warning("Signature gene %s has zero variance; skipping", target)
        continue
    logging.info("Fitting target %s", target)
    regressor.fit(X_tfs, y)
    imp = regressor.feature_importances_
    # keep top N nonzero edges
    nz_idx = np.where(imp > 0)[0]
    if len(nz_idx) == 0:
        continue
    order = nz_idx[np.argsort(-imp[nz_idx])]
    if top_n_per_target:
        order = order[:top_n_per_target]
    for idx in order:
        links.append({"TF": expressed_tfs[idx], "target": target, "importance": imp[idx]})

adj = pd.DataFrame(links)
adj = adj.sort_values("importance", ascending=False)
logging.info("Total edges: %d", len(adj))
adj.to_csv(adj_out, index=False)
logging.info("Wrote adjacency to %s", adj_out)

# Quick summary
logging.info("Top 10 edges:\n%s", adj.head(10).to_string(index=False))
logging.info("Edges involving metabolic-DOWN targets: %d", adj[adj["target"].isin(metabolic_down)].shape[0])
