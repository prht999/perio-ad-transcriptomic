#!/usr/bin/env python
# task09_analyze_regulons.py
# Summarize pySCENIC regulons and AUC activity for the shared periodontitis-AD
# signature, with emphasis on metabolic-DOWN vs immune-UP arm regulation.

import os
import re
import logging
import numpy as np
import pandas as pd
import loompy
from scipy.stats import mannwhitneyu, fisher_exact


def bh_fdr(pvals):
    pvals = np.asarray(pvals)
    n = len(pvals)
    order = np.argsort(pvals)
    ranked = pvals[order]
    fdr = np.empty(n)
    # BH
    for i, p in enumerate(ranked):
        fdr[order[i]] = min(1.0, p * n / (i + 1))
    # enforce monotonicity
    for i in range(n - 2, -1, -1):
        fdr[order[i]] = min(fdr[order[i]], fdr[order[i + 1]])
    return fdr

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REGULONS = os.path.join(BASE, 'scenic_output', 'regulons.gmt')
AUC_LOOM = os.path.join(BASE, 'output', 'task09', 'auc_mtx.loom')
ADJ_CSV = os.path.join(BASE, 'scenic_output', 'adj.csv')
SIG_CSV = os.path.join(BASE, 'output', '02_shared_signature.csv')
OUT_DIR = os.path.join(BASE, 'output', 'task09')
os.makedirs(OUT_DIR, exist_ok=True)

# Load signature
sig = pd.read_csv(SIG_CSV)
gene_col = 'gene' if 'gene' in sig.columns else 'Gene'
dir_col = 'direction' if 'direction' in sig.columns else 'Direction'
sig[gene_col] = sig[gene_col].astype(str).str.strip()
up_genes = set(sig.loc[sig[dir_col].str.upper() == 'UP', gene_col])
down_genes = set(sig.loc[sig[dir_col].str.upper() == 'DOWN', gene_col])
all_sig = up_genes | down_genes
panel_genes = {'ELOVL4', 'ALOX12B', 'PIGW', 'GDA', 'ANKRD29', 'CSF1R', 'RGS1', 'TCIRG1', 'SOCS3', 'PPBP', 'CD14'}
logging.info('UP arm: %d genes; DOWN arm: %d genes', len(up_genes), len(down_genes))

# Parse regulons.gmt: TF<TAB>NA<TAB>target1<TAB>target2...
regulon_targets = {}
with open(REGULONS) as fh:
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        tf = parts[0]
        targets = set(parts[2:])
        regulon_targets[tf] = targets
logging.info('Loaded %d regulons', len(regulon_targets))

# Per-regulon overlap with signature arms
rows = []
for tf, targets in regulon_targets.items():
    n_up = len(targets & up_genes)
    n_down = len(targets & down_genes)
    n_panel = len(targets & panel_genes)
    n_total = len(targets)
    rows.append({
        'TF': tf,
        'n_targets': n_total,
        'n_UP': n_up,
        'n_DOWN': n_down,
        'n_panel': n_panel,
        'targets': ';'.join(sorted(targets))
    })
reg_df = pd.DataFrame(rows)
reg_df['frac_UP'] = reg_df['n_UP'] / reg_df['n_targets']
reg_df['frac_DOWN'] = reg_df['n_DOWN'] / reg_df['n_targets']
reg_df.to_csv(os.path.join(OUT_DIR, 'regulon_summary.csv'), index=False)
logging.info('Wrote regulon_summary.csv')

# Fisher enrichment for arm-specific regulons (targets vs universe = all targets across regulons)
universe = set()
for t in regulon_targets.values():
    universe |= t
N_universe = len(universe)
N_up = len(up_genes & universe)
N_down = len(down_genes & universe)

enrich_rows = []
for tf, targets in regulon_targets.items():
    n = len(targets)
    a_up = len(targets & up_genes)
    a_down = len(targets & down_genes)
    _, p_up = fisher_exact([[a_up, n - a_up], [N_up - a_up, N_universe - n - N_up + a_up]], alternative='greater')
    _, p_down = fisher_exact([[a_down, n - a_down], [N_down - a_down, N_universe - n - N_down + a_down]], alternative='greater')
    enrich_rows.append({'TF': tf, 'n_targets': n, 'UP_enrich_p': p_up, 'DOWN_enrich_p': p_down,
                        'n_UP': a_up, 'n_DOWN': a_down})
enrich_df = pd.DataFrame(enrich_rows)
enrich_df['UP_FDR'] = bh_fdr(enrich_df['UP_enrich_p'].values)
enrich_df['DOWN_FDR'] = bh_fdr(enrich_df['DOWN_enrich_p'].values)
enrich_df.to_csv(os.path.join(OUT_DIR, 'regulon_arm_enrichment.csv'), index=False)
logging.info('Wrote regulon_arm_enrichment.csv')

# Load AUC matrix and metadata
with loompy.connect(AUC_LOOM) as ds:
    auc = ds[:, :].T  # cells x regulons
    cell_ids = ds.ca['CellID']
    cell_types = ds.ca['cell_type']
    conditions = ds.ca['condition']
    regulon_names = ds.ra['Gene']

auc_df = pd.DataFrame(auc, index=cell_ids, columns=regulon_names)
meta = pd.DataFrame({'CellID': cell_ids, 'cell_type': cell_types, 'condition': conditions})
meta = meta.set_index('CellID')
logging.info('AUC matrix shape: %s', auc_df.shape)

# Condition-level differential activity for regulons enriched in each arm
results = []
for tf in regulon_names:
    case = auc_df.loc[meta['condition'] == 'Periodontitis', tf]
    ctrl = auc_df.loc[meta['condition'] == 'Health', tf]
    if len(case) < 3 or len(ctrl) < 3:
        continue
    stat, p = mannwhitneyu(case, ctrl, alternative='two-sided')
    results.append({
        'TF': tf,
        'mean_case': case.mean(),
        'mean_ctrl': ctrl.mean(),
        'log2FC': np.log2((case.mean() + 1e-6) / (ctrl.mean() + 1e-6)),
        'p_value': p
    })
diff_df = pd.DataFrame(results)
diff_df['FDR'] = bh_fdr(diff_df['p_value'].values)
diff_df = diff_df.merge(enrich_df[['TF', 'n_targets', 'n_UP', 'n_DOWN', 'UP_FDR', 'DOWN_FDR']], on='TF', how='left')
diff_df.to_csv(os.path.join(OUT_DIR, 'regulon_differential_activity.csv'), index=False)
logging.info('Wrote regulon_differential_activity.csv')

# Top regulators per arm: regulons enriched for arm AND differentially active
# (rank by DOWN_FDR for metabolic, UP_FDR for immune)
top_down = diff_df[(diff_df['DOWN_FDR'] < 0.25) & (diff_df['n_DOWN'] >= 2)].sort_values(['DOWN_FDR', 'FDR']).head(10)
top_up = diff_df[(diff_df['UP_FDR'] < 0.25) & (diff_df['n_UP'] >= 2)].sort_values(['UP_FDR', 'FDR']).head(10)
top_down.to_csv(os.path.join(OUT_DIR, 'top_metabolic_regulators.csv'), index=False)
top_up.to_csv(os.path.join(OUT_DIR, 'top_immune_regulators.csv'), index=False)
logging.info('Top metabolic regulators: %d; top immune regulators: %d', len(top_down), len(top_up))

# TFs directly targeting each panel gene (from regulons.gmt)
targeting_rows = []
for gene in sorted(panel_genes):
    arm = 'metabolic-DOWN' if gene in down_genes else ('immune-UP' if gene in up_genes else 'control')
    tfs = [tf for tf, targets in regulon_targets.items() if gene in targets]
    targeting_rows.append({'gene': gene, 'arm': arm, 'n_regulators': len(tfs), 'regulators': ';'.join(tfs)})
targeting_df = pd.DataFrame(targeting_rows)
targeting_df.to_csv(os.path.join(OUT_DIR, 'panel_gene_regulators.csv'), index=False)
logging.info('Wrote panel_gene_regulators.csv')

# Top TF-target edges from adj.csv for panel genes
adj = pd.read_csv(ADJ_CSV)
adj = adj[adj['target'].isin(panel_genes)].sort_values('importance', ascending=False)
adj.to_csv(os.path.join(OUT_DIR, 'panel_gene_tf_edges.csv'), index=False)
logging.info('Wrote panel_gene_tf_edges.csv')

# Summary text for manuscript
summary_path = os.path.join(OUT_DIR, 'pyscenic_summary.txt')
with open(summary_path, 'w') as fh:
    fh.write('pySCENIC summary (gingival scRNA-seq, n=3,883 cells)\n')
    fh.write('=' * 60 + '\n')
    fh.write(f'Regulons: {len(regulon_targets)}\n')
    fh.write(f'Regulons containing metabolic-DOWN targets: {(enrich_df["n_DOWN"] > 0).sum()}\n')
    fh.write(f'Regulons containing immune-UP targets: {(enrich_df["n_UP"] > 0).sum()}\n')
    fh.write(f'Metabolic-DOWN-enriched regulons (FDR<0.25): {(enrich_df["DOWN_FDR"] < 0.25).sum()}\n')
    fh.write(f'Immune-UP-enriched regulons (FDR<0.25): {(enrich_df["UP_FDR"] < 0.25).sum()}\n')
    fh.write(f'Differentially active regulons (FDR<0.05): {(diff_df["FDR"] < 0.05).sum()}\n')
    fh.write('\nTop metabolic-DOWN regulators:\n')
    fh.write(top_down[['TF', 'n_DOWN', 'DOWN_FDR', 'mean_case', 'mean_ctrl', 'log2FC', 'FDR']].to_string(index=False))
    fh.write('\n\nTop immune-UP regulators:\n')
    fh.write(top_up[['TF', 'n_UP', 'UP_FDR', 'mean_case', 'mean_ctrl', 'log2FC', 'FDR']].to_string(index=False))
    fh.write('\n')
logging.info('Wrote pyscenic_summary.txt')
