# Periodontitis–AD Genome Biology revision status

Last updated: 2026-06-25 02:50

## Completed revision tasks

| Task | Description | Key output | Status |
|------|-------------|------------|--------|
| 1 | GitHub/repo organisation | `scripts/{preprocessing,DE,ML,MR,figures,pyscenic}` | Committed locally; **push pending** |
| 2 | Zenodo data deposit package | `data_export/` | Ready; **DOI pending** |
| 3 | RUVseq batch-correction sensitivity | `output/batch_correction_comparison/` | Done: PD Jaccard 0.918, AD Jaccard 0.510 |
| 4+5 | Nested CV stability + SHAP interactions | `output/task04_task05/` | Done: AD→PD AUC 0.931±0.031; PD→AD 0.785±0.054; mean cross-arm \|interaction\| = 0.0096 |
| 6 v2 | Sample-label permutation (correlation-preserving) | `output/task06/null_overlaps_v2.csv` | **Done**: B=1000, observed=29, null degenerate at 0, p=0.001 |
| 7 | Methodological triangulation table | `output/task07/triangulation_table.csv` | Done |
| 8 | 11-gene panel druggability | `output/task08/druggability_11gene_panel.csv` | Done |
| 9 | pySCENIC TF network | `output/task09/`, `scenic_output/` | **Done**: `adj.csv`, `regulons.gmt`, `auc_mtx.loom` generated; analysis CSVs and TF-network paragraph in `main.tex` |
| 10 | AD blood-biomarker coloc | `output/task10/` | Done: no locus overlap with MAPT/NEFL/GFAP/APP |
| 11 | Colorblind-safe figures | `plots/supplementary_revision/` | Done (Okabe-Ito + magma) |
| 13 | Moran's I spatial autocorrelation | `output/task13/` | Done: 5/8 samples significant for DOWN arm |

## Manuscript updates

- `draft/latex/submission/main.tex` updated with all revision results.
- New supplementary figures S9–S13 added to `supplementary_figures.tex`:
  - S9: RUVseq vs ComBat PCA
  - S10: Nested-CV AUC stability
  - S11: SHAP waterfall plots
  - S12: SHAP interaction heatmap
  - S13: Moran's I spatial autocorrelation
- `supplementary.tex` includes manual cross-references so `S\ref{fig:batchpca}` etc. resolve in `main.pdf`.
- `main.pdf` (29 pages) and `supplementary_figures.pdf` (13 pages) compile without undefined references.

## Ready-to-upload artifacts

- **LaTeX submission package**: `draft/latex/submission/submission_package.zip` (8.1 MB) — contains `main.tex/pdf`, `supplementary.tex`, `supplementary_figures.tex/pdf`, all figures, cover letter, and supplementary tables.
- **Zenodo code archive**: `pd-ad 3/code_zenodo.zip` (313 KB) — tracked scripts from the local git repo.
- **Zenodo data archive**: `pd-ad 3/data_export_zenodo.zip` (91 KB) — processed data objects, DEG tables, signatures, panel, and deconvolution fractions.

## Still requiring manual action

1. **GitHub repository**
   - Local repo: `D:/on going/project on the GO/ad-pd/pd-ad 3/`
   - Remote currently set to: `https://github.com/prht999/perio-ad-transcriptomic`
   - The remote repository does not exist. Create it on GitHub, then run:
     ```bash
     cd "D:/on going/project on the GO/ad-pd/pd-ad 3"
     git push -u origin master
     ```
   - Alternative: provide a GitHub personal access token with `repo` scope and I can create the repository and push for you.

2. **Zenodo DOIs**
   - Upload `data_export_zenodo.zip` and `code_zenodo.zip` to Zenodo, or provide a Zenodo API token and I can create the deposits.
   - Replace `10.5281/zenodo.YYYYYYY` (data) and `10.5281/zenodo.XXXXXXX` (code) in `draft/latex/submission/main.tex` Data Availability.
   - The same placeholders appear in `pd-ad 3/README.md` and `draft/latex/submission/cover_letter.md`.

## Recent commits

- `fa79cfd` chore: add pySCENIC GRN/arborito + low-CPU runner scripts to scripts/pyscenic; reduce Dask workers to 2
- `a045b08` feat: add sample-label permutation test script (B=1000, correlation-preserving null)
