# Periodontitis-AD Cross-Disease Transcriptomic Signature

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![Data DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.YYYYYYY.svg)](https://doi.org/10.5281/zenodo.YYYYYYY)

A 29-gene shared transcriptomic signature between periodontitis and Alzheimer's disease.

## Key Results
- 4 independent cohorts (N=872), two diseases, two tissues, two microarray platforms
- 29-gene shared signature: 16 immune-UP, 13 metabolic-DOWN
- 11-gene pre-specified qPCR panel
- Metabolic-DOWN arm: stromal-confined, 74.6% SHAP contribution
- ELOVL4: bidirectional MR significance
- Hold-out cross-platform validation: AUC 0.748–0.941

## Repository Structure
```
scripts/
  preprocessing/      # QC and normalization
  DE/                 # differential expression and concordance
  ML/                 # machine-learning panel selection and validation
  MR/                 # Mendelian randomization, coloc, mediation
  spatial/            # scRNA-seq and Visium spatial analysis
  figures/            # manuscript figure assembly
  09_causal_inference/# legacy causal-inference scripts (also copied to MR/)
```

## Environment
- R v4.4.1 (see `session_info.txt` for full package list)
- Python 3.8.20 + pyscenic 0.12.1 for TF network analysis

Key R packages used: `limma`, `sva`, `glmnet`, `caret`, `pROC`, `clusterProfiler`, `Seurat`, `WGCNA`, `mediation`, `coloc`, `shapr`, `spdep`.

## Data
- Processed data and supplementary tables: [Zenodo data DOI]
- Raw microarray data: GEO (GSE10334, GSE16134, GSE122063, GSE132903)
- Raw single-cell RNA-seq: GEO GSE164241

## Reproducibility
- Random seeds and analysis decisions are recorded in `ANALYSIS_LOG.txt` and `manifest.yaml`.
- The Snakemake workflow (`Snakefile`) runs the full pipeline end-to-end.
- This repository is archived at Zenodo: [DOI].

## Citation
Paerhati A, Yang B, Wu Y, Wang X, Xu Q, Wang J. A resident-cell metabolic stress program links periodontitis and Alzheimer's disease independently of inflammation. [Manuscript submitted].
