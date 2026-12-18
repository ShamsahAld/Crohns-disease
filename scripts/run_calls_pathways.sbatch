#!/bin/bash
#SBATCH --job-name=de_calls_pathways
#SBATCH --partition=ws-ia
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=de_calls_pathways_%j.log
# Roadmap steps 9-10: gene calls from edgeR + DESeq2, then pathway enrichment.
# Run INSIDE the folder of the previous DE run (the one with pbde/, pseudobulk_counts.npz, pseudobulk_units.csv),
# after copying in: 26b_de_calls_edgeR_DESeq2.py, 27b_pathway_enrichment_edgeR_DESeq2.R, epithelial_dominant_genes.csv, de_called_genes_edgeR_MrVI_old.csv
set -eo pipefail
# ---- EDIT THESE TWO LINES ----
PY=~/.claude-science-scratch/envs/scrna_py312/bin/python      # any Python with numpy + pandas
R_PATHWAY_ACTIVATE="conda activate r_pathway"                   # R environment with fgsea + msigdbr (the 'r_pathway' env used for the original step 27)
# ------------------------------
echo "== 1. Gene calls (edgeR + DESeq2)"; $PY -u -W ignore 26b_de_calls_edgeR_DESeq2.py .
echo "== 2. Pathway enrichment"; source ~/.bashrc 2>/dev/null || true; eval "$R_PATHWAY_ACTIVATE"; Rscript 27b_pathway_enrichment_edgeR_DESeq2.R
echo "== done"; ls -la de_called_genes_edgeR_DESeq2.csv de_unit_summary_edgeR_DESeq2.csv de_edgeR_DESeq2_all.csv.gz pathway_*_edgeR_DESeq2.csv pathway_gsea_consistency.csv
