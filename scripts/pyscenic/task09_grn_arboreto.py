#!/usr/bin/env python
# task09_grn_arboreto.py
# Run GRNBoost2 via arboreto using a thread-based Dask cluster to avoid Windows
# process-spawn overhead, then write the adjacency CSV in pySCENIC format.

import os
import logging
import pandas as pd
import numpy as np
import scipy.sparse as sp
import loompy
from arboreto.algo import grnboost2
from dask.distributed import Client

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
loom_path = os.path.join(base_dir, "scenic_output", "gingival_sc_4k_tfsig.loom")
tf_file = os.path.join(base_dir, "scenic_output", "databases", "hs_hgnc_tfs.txt")
adj_out = os.path.join(base_dir, "scenic_output", "adj.csv")

# Load TF list
tfs = pd.read_csv(tf_file, header=None)[0].astype(str).str.strip().tolist()

# Load loom as sparse CSC (cells x genes)
logging.info("Loading loom %s", loom_path)
with loompy.connect(loom_path) as ds:
    genes = ds.ra.Gene.astype(str)
    cells = ds.ca.CellID.astype(str)
    # ds[:, :] returns dense; convert to sparse csc (cells x genes)
    X_dense = ds[:, :].T  # cells x genes
    X = sp.csc_matrix(X_dense)
    del X_dense

gene_to_tf = [g in set(tfs) for g in genes]
expressed_tfs = [g for g, is_tf in zip(genes, gene_to_tf) if is_tf]
logging.info("Matrix shape: %s, expressed TFs: %d", X.shape, len(expressed_tfs))

# Use thread-based Dask cluster to avoid Windows process spawn overhead
logging.info("Starting thread-based Dask client (2 workers)")
client = Client(processes=False, n_workers=2, threads_per_worker=2)
logging.info("Dask dashboard: %s", client.dashboard_link)

try:
    adj = grnboost2(
        expression_data=X,
        gene_names=genes.tolist(),
        tf_names=expressed_tfs,
        client_or_address=client,
        limit=500000,
        seed=2025,
        verbose=True,
    )
finally:
    client.close()

logging.info("Adjacencies returned: %d", len(adj))
adj.columns = ["TF", "target", "importance"]
adj.to_csv(adj_out, index=False)
logging.info("Wrote adjacency to %s", adj_out)
