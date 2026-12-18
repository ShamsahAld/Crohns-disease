# Immune cells in inflamed vs non-inflamed Crohn's disease biopsies (GSE266616)

**Ghaya Alkamali and Shamsah Aldhanhani** · CBIO 7102 Final Project

We reanalyse the public single-cell RNA-seq dataset **GEO GSE266616** to ask whether inflamed and non-inflamed Crohn's disease (CD) biopsies differ in which immune cells are present (composition), in what those cells express (within-cell-type expression), or both. The biopsy is the unit of analysis, and all results are exploratory.

## Data
- GSE266616: 85 biopsies from 46 donors (terminal ileum and ascending colon), profiled with 10x Genomics 3′ v3.1.
- Primary comparison: 33 CD biopsies (17 inflamed, 16 non-inflamed) from 28 patients; 61,538 immune cells after quality control (≤ 15% mitochondrial reads).
- **No data are stored in this repository.** `scripts/01_download_geo.py` downloads and verifies the GEO files.

## Folder layout
```
scripts/          numbered analysis scripts (Python and R), in run order
result_tables/    result tables, grouped by analysis step (01 ... 09)
figures/          figures used in the report
docs/             notes per step, literature comparison, label comparison
environment/      package versions (Python and R environments)
```

## Pipeline (run in this order)
| Step | Script(s) | What it does |
|---|---|---|
| Setup | `00_setup_env.sh`, `00_env_witness.py`, `common.py`, `run_pipeline.sh` | Build and check the environment; `run_pipeline.sh` runs steps 1–5 |
| 1. Download data | `01_download_geo.py` | Download and verify the GSE266616 count matrices |
| 2. Check metadata | `02_load_and_check.py` | Patient, site and inflammation labels; one AnnData of raw counts |
| 3. Quality control | `03_qc.py`, `qc_figures.py` | ≥ 200 genes, ≤ 25% mitochondrial reads, Scrublet doublets per biopsy |
| 4. Normalisation | `04_normalize.py` | Library-size normalisation, log transform, highly variable genes |
| 5. PCA and UMAP | `05a_` … `05e_*.py`, `11_composition_tests.py` | PCA/UMAP of all and immune cells; biopsy-level (pseudobulk) PCA; lineage composition |
| 6. Train MrVI | `13_immune_mt_cutoff.py`, `14_build_immune_mrvi_input.py`, `15a_install_mrvi_env.sh`, `17_mrvi_train_full.py`, `17b_mrvi_mixing_diagnostics.py` | Immune cells at ≤ 15% MT; MrVI on raw counts of 3,000 genes (biopsy = sample); diagnostics |
| 7. Annotate immune cells | `18_annotate_immune_states.py`, `31_zenodo_label_comparison.py` | Leiden clustering on MrVI *u*, marker-based naming (51 states with confidence grades); comparison with the authors' Zenodo labels |
| 8. Differential abundance | `19_mrvi_da_persample.py`, `20_da_proportions.py`, `21_mrvi_da_permutation.py`, `22_export_cell_qc_isotypes.py`, `23_plasma_isotypes.py` | Per-biopsy proportions and MrVI densities with permutation tests; plasma-cell isotype shares |
| 9. Differential expression | `24b_pseudobulk_export.py`, `25a_prepare_pseudobulk.py`, `25_pseudobulk_de.R`, `25c_pseudobulk_deseq2.R`, `26b_de_calls_edgeR_DESeq2.py` (Slurm: `run_de_deseq2.sbatch`) | Pseudobulk per biopsy and cell type, `~ site + status`; a gene is called when edgeR and DESeq2 agree |
| 10. Pathway enrichment | `27b_pathway_enrichment_edgeR_DESeq2.R` (Slurm: `run_calls_pathways.sbatch`) | fgsea on Hallmark and Reactome, edgeR ranking checked against the DESeq2 ranking |
| 11. Literature comparison | `docs/literature_comparison.md` | Comparison with the source study and other CD single-cell studies |
| Sensitivity checks | `25b_*.R`, `28b_mrvi_hvg_rerun.py`, `29_pca_robustness.py`, `30_da_robustness.py` | Dropping influential biopsies, covariates, patient clustering, stricter MT limit, MrVI with 2,000 / 5,000 genes |

An earlier edgeR + MrVI version of steps 9–10 (`24c_*.py`, `26_de_calls.py`, `27_pathway_enrichment.R`) is kept for reference; its outputs are in `previous_edgeR_MrVI/` folders.

## Main results (exploratory)
- **Composition:** inflamed biopsies have fewer CD8 tissue-resident memory T cells (6.0% vs 15.4% of immune cells, q = 0.009) and more mast cells, both supported by MrVI. Fewer γδ/innate-like T cells and more pDCs are significant by per-biopsy proportions only. The CD8 decrease is relative to other immune cells.
- **Plasma cells:** proportion unchanged, but IgG's share of heavy-chain transcripts is higher (12.8% vs 2.1%, q = 0.017).
- **Expression:** 1,270 genes called by both edgeR and DESeq2 (768 pass stricter checks), mostly in T/NK (678) and plasma cells (472).
- **Pathways:** interferon and TNF-α/NF-κB programmes in myeloid, B and cDC2 cells; cell-cycle programmes in T/NK cells.
- **Sensitivity:** most results hold after removing influential biopsies and with patient-level resampling; mast cells weaken after adjusting for therapy, age and disease location, and MrVI support depends on the gene set.

## Reproducing
- Data paths are set with `GSE_BASE` (default `~/.claude-science-scratch/gse266616`), `GSE_PROC` and `GSE_OUT`. Four scripts (`17b_`, `24c_`, `28b_`, `29_`) have the path written in the code: edit the `PROC = ...` line near the top.
- `run_pipeline.sh` also needs `filelist.csv` (the GEO /suppl/ listing, not included) and `result_tables/01_qc_normalisation_pca/sample_metadata_inf_vs_non.csv` (included).
- Versions (full lists in `environment/`): Python 3.12; scanpy 1.12.4 (QC) / 1.12.5 (MrVI); scvi-tools 1.5.2; PyTorch 2.15.0 (CPU); R 4.5.3 with edgeR 4.10.7, limma 3.68.5, DESeq2 1.50.2, apeglm 1.32.0, fgsea 1.36.2; msigdbr 7.5.1 (R 4.4.3).
- MrVI was trained on 8 CPU cores with 56 GB RAM (about 28 min). Seeds are fixed, but CPU training is not bit-for-bit reproducible.

## Not included
- Raw and processed data (`.h5ad`), trained model weights and MrVI density arrays; these are regenerated by the scripts.
- Some combined tables and figures were assembled interactively rather than by a script: `da_state_results_combined.csv`, `robustness_summary.csv` and figures `fig06`–`fig11`.

## Credits
- Dataset: GEO GSE266616. Source study: Zhou R, Xie B, Weber C, et al., bioRxiv 2025, doi:10.1101/2025.03.26.645552 (preprint).
- Comparison labels: Zenodo record 10.5281/zenodo.21508422 (Zhao Y and Pott S, CC-BY-4.0), used only to check our annotation.
- Methods: MrVI (Boyeau et al., Nat Methods 2025) in scvi-tools; scanpy; edgeR; DESeq2; limma-voom; fgsea; MSigDB via msigdbr.
