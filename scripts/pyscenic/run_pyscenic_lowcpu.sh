#!/bin/bash
# Task 9 — pySCENIC on downsampled gingival scRNA-seq (low CPU)
# Note on Windows: --mode custom_multiprocessing was killed by the OS and a
# single dask worker hung at 0%. dask_multiprocessing with 4 workers completed
# successfully on this workstation while keeping total CPU load moderate.
set -e

source /d/anaconda/etc/profile.d/conda.sh
conda activate pyscenic_env

cd "D:/on going/project on the GO/ad-pd/pd-ad 3"

# Limit thread usage for all linear-algebra / numba backends
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

N_WORKERS=4
LOOM="scenic_output/gingival_sc_4k.loom"
TF_LIST="scenic_output/databases/hs_hgnc_tfs.txt"
RANKINGS="scenic_output/databases/hg38_10kb.genes_vs_motifs.rankings.feather"
MOTIFS="scenic_output/databases/motifs-v9-nr.hgnc-m0.001-o0.0.tbl"
OUT_DIR="output/task09"
mkdir -p "$OUT_DIR"

echo "[$(date)] Starting pySCENIC GRN step..."
pyscenic grn \
  --output scenic_output/adj.csv \
  --num_workers "$N_WORKERS" \
  --sparse \
  "$LOOM" "$TF_LIST"

echo "[$(date)] Starting pySCENIC ctx step..."
pyscenic ctx \
  scenic_output/adj.csv "$RANKINGS" \
  --annotations_fname "$MOTIFS" \
  --expression_mtx_fname "$LOOM" \
  --mode dask_multiprocessing \
  --num_workers "$N_WORKERS" \
  --output scenic_output/regulons.gmt \
  --gene_attribute Gene \
  --cell_id_attribute CellID \
  --sparse \
  --min_genes 3 \
  --top_n_targets 5 10 20 \
  --thresholds 0.75

echo "[$(date)] Starting pySCENIC AUCell step..."
pyscenic aucell \
  "$LOOM" scenic_output/regulons.gmt \
  --output "$OUT_DIR/auc_mtx.loom" \
  --num_workers "$N_WORKERS" \
  --gene_attribute Gene \
  --cell_id_attribute CellID

echo "[$(date)] pySCENIC pipeline complete."
