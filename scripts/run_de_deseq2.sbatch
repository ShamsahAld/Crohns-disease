#!/bin/bash
#SBATCH --job-name=de_deseq2
#SBATCH --partition=ws-ia
#SBATCH --cpus-per-task=8
#SBATCH --mem=60G
#SBATCH --time=04:00:00
#SBATCH --output=de_deseq2_%j.log
# Roadmap step 9: pseudobulk differential expression with edgeR AND DESeq2 (inflamed vs non-inflamed, ~ site + status).
# Run from a folder that contains:
#   scripts:  24b_pseudobulk_export.py  25a_prepare_pseudobulk.py  25_pseudobulk_de.R  25c_pseudobulk_deseq2.R
#   tables:   cell_state_labels.csv.gz   (repo: result_tables/04_annotation/)
#             biopsy_metadata_mrvi.csv   (repo: result_tables/01_qc_normalisation_pca/)
# Submit:  sbatch run_de_deseq2.sbatch
set -eo pipefail

# ---- EDIT THESE THREE LINES to match your HPC ----
PY=~/.claude-science-scratch/envs/scrna_py312/bin/python        # Python with scanpy/anndata
R_ACTIVATE="conda activate r"                                     # how you switch on the R environment with edgeR (e.g. 'conda activate r' or 'module load R')
export GSE_PROC=~/.claude-science-scratch/gse266616/processed    # folder with 06_immune_mrvi_input.h5ad
# ---------------------------------------------------

export GSE_OUT=$PWD OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

echo "== 1. Pseudobulk: sum raw counts per biopsy for each cell type"
$PY -u 24b_pseudobulk_export.py

echo "== 2. Split into one count table per cell type (folder pbde/)"
$PY -u 25a_prepare_pseudobulk.py

echo "== 3. R: edgeR and DESeq2"
source ~/.bashrc 2>/dev/null || true
eval "$R_ACTIVATE"
Rscript -e 'for (p in c("DESeq2","apeglm")) if (!requireNamespace(p, quietly=TRUE)) { if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install(p, update=FALSE, ask=FALSE) }; library(DESeq2); cat("DESeq2", as.character(packageVersion("DESeq2")), "ready\n")'
Rscript 25_pseudobulk_de.R pbde
Rscript 25c_pseudobulk_deseq2.R pbde

echo "== done. Results:"
ls -la pbde/pseudobulk_de_results.csv pbde/pseudobulk_deseq2_results.csv
