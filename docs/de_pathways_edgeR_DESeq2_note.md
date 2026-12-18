# Within-cell-type expression and pathways with edgeR and DESeq2 (roadmap steps 9 and 10)

This note describes the current version of the expression and pathway analysis. On the course instructor's advice, genes are now called with two pseudobulk methods, edgeR and DESeq2. The earlier version used edgeR together with MrVI; its notes (`de_results_note.md`, `pathway_results_note.md`) and outputs (`previous_edgeR_MrVI/` folders) are kept for reference.

## Method
- **Pseudobulk:** for each cell unit (5 lineages and 15 cell states), raw counts of its cells are summed per biopsy (`24b_pseudobulk_export.py`, `25a_prepare_pseudobulk.py`). Only biopsies with at least 20 cells of the unit are used.
- **Which states:** high- or medium-confidence states with at least 800 cells, at least 10 biopsies with 20 or more cells, and at least 5 biopsies in each group (inflamed and non-inflamed). This keeps 15 of the 51 states. Rare states (for example pDCs and core mast cells) are covered only through their lineage.
- **Tests:** inflamed vs non-inflamed, design `~ site + status`, with the same gene filter for both methods (`edgeR::filterByExpr`).
  - edgeR quasi-likelihood test (`25_pseudobulk_de.R`)
  - DESeq2 Wald test with apeglm-shrunken fold changes (`25c_pseudobulk_deseq2.R`)
- **Called gene** (`26b_de_calls_edgeR_DESeq2.py`): edgeR FDR < 0.05 and |log2 fold change| >= 0.25; DESeq2 adjusted p < 0.05 in the same direction; not an artefact gene (immunoglobulin, epithelial-dominant, mitochondrial, ribosomal, haemoglobin, sex-linked); not at risk of ambient RNA from another immune lineage.
- **Strict (robust) gene:** a called gene that also has logCPM >= 1 and stays significant in the same direction with limma-voom (patient as a block) and with edgeR adjusted for therapy and age.
- **Pathways** (`27b_pathway_enrichment_edgeR_DESeq2.R`): MSigDB Hallmark and Reactome (msigdbr 7.5.1). GSEA (fgsea) on the edgeR ranking (signed square root of F), repeated on the DESeq2 Wald statistic. A pathway is **consistent** when both rankings give q < 0.05 in the same direction. Over-representation of called genes (up and down separately) is reported as well.

## Results
| Unit | Genes tested | Called | Strict | Up / down |
|---|---|---|---|---|
| T/NK | 11,088 | 678 | 401 | 389 / 289 |
| Plasma | 10,810 | 472 | 335 | 302 / 170 |
| B | 6,979 | 59 | 19 | 42 / 17 |
| Myeloid | 7,946 | 33 | 11 | 21 / 12 |
| Mast | 2,545 | 28 | 2 | 16 / 12 |

- Lineages together: 1,270 called genes, 768 strict. State-level counts are in `result_tables/06_expression/de_unit_summary_edgeR_DESeq2.csv`. A lineage is tested on all its cells, so its count is not the sum of its states.
- **Agreement between methods:** edgeR reproduced the earlier run exactly (3,085 significant unit-gene pairs). Of the genes significant in edgeR, almost all are also significant in DESeq2 (T/NK 772 of 788, plasma 951 of 971), and no gene is significant in opposite directions.
- **Comparison with the earlier edgeR + MrVI calls:** 609 of 621 are still called; 12 are not confirmed by DESeq2; none is flagged for ambient RNA.
- **Hallmark pathways consistent in both rankings:** myeloid 24, B 17, T/NK 12, mast 6, plasma 1.
  - Myeloid, B and cDC2: interferon-gamma and interferon-alpha response, TNF-alpha/NF-kB signalling, inflammatory response (higher in inflamed tissue).
  - T/NK: cell-cycle programmes (G2M checkpoint, E2F targets, mitotic spindle) higher.
  - B: protein-secretion programmes (unfolded protein response, protein secretion, mTORC1) higher.
  - Oxidative phosphorylation lower in myeloid, mast and T/NK cells.
  - Plasma: only apoptosis; the main plasma change is the IgG shift (step 8).

## Caveats
- Comparisons are mostly between patients (33 biopsies, 28 patients); most patients were on biologics.
- Gene counts depend on cells and biopsies per unit, so small units have less power; pathway enrichment can show coordinated shifts even where few single genes pass.
- Pathway enrichment shows that a programme's genes shift together, not that the pathway is functionally active.

## Files
- `result_tables/06_expression/`: `pseudobulk_de_results_edgeR_limma.csv.gz` (edgeR and limma), `pseudobulk_deseq2_results.csv.gz` (DESeq2), `de_edgeR_DESeq2_all.csv.gz` (both methods, flags), `de_called_genes_edgeR_DESeq2.csv`, `de_unit_summary_edgeR_DESeq2.csv`, `de_method_comparison_by_unit.csv`
- `result_tables/07_pathways/`: `pathway_gsea_edgeR_DESeq2.csv.gz`, `pathway_gsea_consistency.csv`, `pathway_ora_edgeR_DESeq2.csv`
- Figures: `fig08d` (lineage tree of called genes), `fig08e` (volcano plots, T/NK and plasma), `fig09c` (Hallmark dot plot)
- Versions: `environment/versions_de_deseq2_pathways.txt` (R 4.5.3, edgeR 4.10.7, limma 3.68.5, DESeq2 1.50.2, apeglm 1.32.0; pathways R 4.4.3, fgsea 1.32.2, msigdbr 7.5.1)
