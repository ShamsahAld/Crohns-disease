# Immune cells in inflamed vs non-inflamed Crohn's disease biopsies (GSE266616)

Course project (CBIO7102). Single-cell RNA-seq of intestinal biopsies from the public dataset **GEO GSE266616**: we compare **inflamed vs non-inflamed Crohn's disease (CD)** biopsies, focusing on immune cell composition and expression within cell types. Adjacent-to-inflamed biopsies and non-IBD controls are used only as reference groups. All results are **exploratory** (33 biopsies from 28 patients; the biopsy is the unit of analysis).

## Data
- GSE266616: 85 biopsies from 46 donors (terminal ileum and ascending colon), 497,181 deposited barcodes. (GEO's summary text says 79 biopsies / 32 CD; the sample records show 85 / 46.)
- Primary comparison: 33 CD biopsies (17 inflamed, 16 non-inflamed) from 28 patients. The immune-only analysis uses 61,538 immune cells (mitochondrial reads <= 15%).
- **No data are stored in this repository.** `scripts/01_download_geo.py` downloads and verifies the GEO files.

## Folder layout
```
scripts/          numbered analysis scripts (Python and R), see the table below
result_tables/    small result tables, grouped by analysis step (01 ... 09)
figures/          figures fig02 ... fig11
docs/             written notes per step, literature comparison, label comparison
environment/      package versions of the environments used (cluster venvs, local Python, R)
```

## Pipeline, following the project roadmap (run in this order)
| Roadmap step | Script(s) | What it does |
|---|---|---|
| Setup | `00_setup_env.sh`, `00_env_witness.py`, `run_pipeline.sh`, `common.py` | Build and check the scanpy environment; `run_pipeline.sh` re-runs steps 1-5 |
| 1. Download data | `01_download_geo.py` | Download the GSE266616 count matrices and verify them |
| 2. Check metadata | `02_load_and_check.py` | Patient IDs, inflammation labels, tissue site, cells per sample; one AnnData of raw counts |
| 3. Quality control | `03_qc.py`, `qc_figures.py` | Cell QC (>= 200 genes, <= 25% mitochondrial reads, Scrublet doublets per biopsy) |
| 4. Normalisation | `04_normalize.py` | Library-size normalisation, log transform, highly variable genes |
| 5. PCA and UMAP | `05a_` ... `05e_*.py`, `11_composition_tests.py` | PCA/UMAP of all and immune cells, pseudobulk (biopsy-level) PCA, four-group reference axis, biopsy-level composition tests (midterm results) |
| 6. Train MrVI | `13_immune_mt_cutoff.py`, `14_build_immune_mrvi_input.py`, `15a_install_mrvi_env.sh`, `17_mrvi_train_full.py`, `17b_mrvi_mixing_diagnostics.py` | Immune mitochondrial cutoff (15%), immune-only MrVI input, MrVI training on raw counts (biopsy = sample) and diagnostics |
| 7. Annotate immune cells | `18_annotate_immune_states.py`, `31_zenodo_label_comparison.py` | Marker-based immune states on the MrVI embedding (51 states with confidence classes); check against the authors' published labels |
| 8. Differential abundance | `19_mrvi_da_persample.py`, `20_da_proportions.py`, `21_mrvi_da_permutation.py`, `22_export_cell_qc_isotypes.py`, `23_plasma_isotypes.py` | MrVI densities and per-biopsy proportions, permutation tests; plasma-cell isotype use |
| 9. Within-cell-type DE | `24b_pseudobulk_export.py`, `25a_prepare_pseudobulk.py`, `25_pseudobulk_de.R` (edgeR, limma-voom checks), `25c_pseudobulk_deseq2.R` (DESeq2), `26b_de_calls_edgeR_DESeq2.py`; batch scripts `run_de_deseq2.sbatch`, `run_calls_pathways.sbatch` | Pseudobulk per biopsy and cell type; inflamed vs non-inflamed (~ site + status) with **edgeR and DESeq2**; a gene is called when both agree. Earlier edgeR + MrVI version: `24c_*.py`, `26_de_calls.py` (outputs in `previous_edgeR_MrVI/`) |
| 10. Pathway enrichment | `27b_pathway_enrichment_edgeR_DESeq2.R` | Hallmark and Reactome enrichment (fgsea on the edgeR ranking, checked with the DESeq2 ranking; over-representation of called genes). Earlier version: `27_pathway_enrichment.R` |
| 11. Literature comparison | `docs/literature_comparison.md` | Comparison with the source study and other Crohn's single-cell studies |
| Supplementary: robustness | `25b_*.R`, `28b_mrvi_hvg_rerun.py`, `29_pca_robustness.py`, `30_da_robustness.py` | Sensitivity checks promised in the midterm report (extreme biopsy, covariates, patient clustering, MT cap, MrVI with 2,000 / 5,000 genes) |

Written notes per step are in `docs/` (annotation, abundance, expression, pathways, literature, robustness, label comparison). The current expression and pathway results are in `docs/de_pathways_edgeR_DESeq2_note.md`; `de_results_note.md` and `pathway_results_note.md` describe the earlier edgeR + MrVI version.

## Main results (exploratory)
- **Plasma cells shift toward IgG** in inflamed biopsies: IgG share of heavy-chain counts 12.8% vs 2.1% (q = 0.018).
- **CD8 tissue-resident memory T cells are lower** (6.0% vs 15.4% of immune cells, q = 0.009), but only relative to other immune cells. **Mast cells are higher** (activated and core states). **pDCs are higher and gamma-delta/innate-like T cells lower**, mainly in the per-biopsy proportion tests. Neutrophils and inflammatory macrophage/monocytes are higher but not significant after correction (a few biopsies carry them).
- **Expression (edgeR + DESeq2):** 1,270 genes called across the five lineages (768 pass stricter checks); most in T/NK (678) and plasma cells (472). edgeR and DESeq2 agree in direction for every gene both call significant. Pathways (significant with both rankings): interferon, TNF-alpha/NF-kB and inflammatory-response programmes in myeloid, B and cDC2 cells; cell-cycle programmes in T/NK cells; few standard programmes in plasma cells. 609 of the 621 genes called in the earlier edgeR + MrVI analysis are still called.
- **Robustness:** 91 checks. Per-biopsy results are stable to dropping the most extreme biopsy and to patient-level resampling; mast cells weaken when therapy, age and disease location are added. MrVI-based support depends on the gene set (q < 0.05 with 3,000 and 5,000 genes, not with 2,000).
- **Annotation check:** 99.2% of matched cells fall in the same broad lineage as the authors' Zenodo labels; state-level adjusted Rand index 0.45, normalised mutual information 0.73. See `docs/zenodo_label_comparison_note.md`.

## Reproducing
- Data location: `common.py` and `run_pipeline.sh` read the environment variable `GSE_BASE` (default `~/.claude-science-scratch/gse266616`; raw data in `data/`, AnnData files in `processed/`). Most later scripts accept `GSE_PROC` and `GSE_OUT`. Four scripts have the default path written in the code (`17b_`, `24c_`, `28b_`, `29_`): edit the `PROC = ...` line near the top, or link your data folder to that path.
- `run_pipeline.sh` also needs `filelist.csv` (the GEO /suppl/ listing, not included) and `sample_metadata_inf_vs_non.csv` (included in `result_tables/01_qc_normalisation_pca/`).
- MrVI steps were run on CPU (8 cores, 56 GB RAM). Versions are in `environment/`: scvi-tools 1.5.2, torch 2.15.0 (CPU), scanpy 1.12.5 (MrVI environment) / 1.12.4 (QC environment), R 4.5.3 with edgeR 4.10.7, limma 3.68.5, DESeq2 1.50.2, fgsea 1.36.2; the pathway step used msigdbr 7.5.1 in a separate R 4.4.3 environment.
- Random seeds are fixed (seed 0 / script-specific) but CPU training is not bit-for-bit reproducible: two runs of the same 5,000-gene MrVI model stopped at different epochs.

## What is and is not included
- **Included:** all scripts, small result tables, figures, notes.
- **Not included (large or regenerable):** raw and processed data, `.h5ad` files, trained model weights, MrVI per-sample density arrays (`.npz`), per-cell score tables, the merged DE table with MrVI columns, and the pseudobulk robustness table (re-created by the scripts).
- **Produced interactively (no script):** the combined table `da_state_results_combined.csv`, `robustness_summary.csv`, `mrvi_rank_stats.csv`, and figures `fig06a-f`, `fig07a-f`, `fig08a-e`, `fig09a-c`, `fig10`, `fig11`. Tables from the annotation step were renamed when copied (`step5_*`, `cluster_to_state_labels.csv`, `state_summary.csv`, `cell_state_labels.csv.gz`).
- MrVI pilot runs, software probes and exploratory side analyses were left out to keep the repository focused on the roadmap. Slide-building scripts are not included.

## External resources and credits
- Dataset: GEO GSE266616. Source study: Zhou R, Xie B, Weber C, et al. bioRxiv 10.1101/2025.03.26.645552 (preprint; later titled "Mucosal ecosystems of the ileum and colon shape the therapeutic response in Crohn's Disease").
- Cell labels from Zenodo record 10.5281/zenodo.21508422 (Zhao Y and Pott S, CC-BY-4.0) were used **only to check our annotation**. The authors state that these labels differ slightly from their final annotation, which is not yet public.
- Methods: MrVI (Boyeau et al., Nat Methods 2025;22(11):2264-2274) in scvi-tools; scanpy; edgeR; DESeq2; limma-voom; fgsea; MSigDB Hallmark and Reactome via msigdbr.

## Limitations
33 biopsies from 28 patients and mostly treated patients (24 of 33 on biologics); immune states are named from marker genes by us and are not validated against the authors' full annotation; shares are compositional; MrVI gene-level estimates have no calibrated error and were used only as an agreement filter. No treatment-response analysis was done.
