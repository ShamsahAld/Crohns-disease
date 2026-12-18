# 27b_pathway_enrichment_edgeR_DESeq2.R - roadmap step 10: pathway enrichment of the inflamed vs non-inflamed changes per cell unit,
# using the edgeR + DESeq2 gene calls (26b_de_calls_edgeR_DESeq2.py). Replaces the MrVI-based parts of 27_pathway_enrichment.R.
# Input : de_edgeR_DESeq2_all.csv.gz.   Gene sets: MSigDB Hallmark (H) and Reactome (C2:CP:REACTOME) from msigdbr (human symbols).
# (1) ORA on CALLED genes (edgeR + DESeq2 agree), up and down separately; background = all genes tested in the unit.
# (2) Ranked-list GSEA (fgsea multilevel) on edgeR signed sqrt(F) of all tested genes, excluding guarded and ambient-risk genes (primary).
# (3) Same GSEA on the DESeq2 Wald statistic (consistency check). A pathway is CONSISTENT when edgeR padj < 0.05 and DESeq2 padj < 0.05 with the same NES sign.
# Gene sets restricted to the background, 10-500 genes there; ORA needs >= 3 overlapping genes and >= 8 called genes. BH within (unit, list/ranking, collection).
suppressMessages({library(data.table); library(fgsea); library(msigdbr)})
de <- fread(cmd = "gzip -dc de_edgeR_DESeq2_all.csv.gz"); mv <- as.character(packageVersion("msigdbr"))
get_sets <- function(cat, sub = NULL) { d <- tryCatch(if (is.null(sub)) msigdbr(species = "Homo sapiens", category = cat) else msigdbr(species = "Homo sapiens", category = cat, subcategory = sub), error = function(e) NULL)
  if (is.null(d)) d <- if (is.null(sub)) msigdbr(species = "Homo sapiens", collection = cat) else msigdbr(species = "Homo sapiens", collection = cat, subcollection = sub); split(d$gene_symbol, d$gs_name) }
sets <- list(Hallmark = get_sets("H"), Reactome = get_sets("C2", "CP:REACTOME")); cat("msigdbr", mv, "| Hallmark:", length(sets$Hallmark), "| Reactome:", length(sets$Reactome), "\n")
ora <- function(genes, bg, ps, minsz = 10, maxsz = 500, minov = 3) {
  genes <- intersect(genes, bg); N <- length(bg); K <- length(genes); out <- list()
  for (nm in names(ps)) { s <- intersect(unique(ps[[nm]]), bg); m <- length(s); if (m < minsz || m > maxsz) next; ov <- intersect(genes, s); k <- length(ov); if (k < minov) next
    p <- phyper(k - 1, m, N - m, K, lower.tail = FALSE); out[[length(out) + 1]] <- data.table(pathway = nm, overlap = k, set_size = m, n_genes = K, bg_size = N, fold_enrichment = (k / K) / (m / N), p = p, genes = paste(sort(ov), collapse = ";")) }
  if (!length(out)) return(NULL); o <- rbindlist(out); o[, padj := p.adjust(p, "BH")]; o[order(p)] }
run_gsea <- function(st, u, cl, ranking) { set.seed(1); fg <- suppressWarnings(fgseaMultilevel(sets[[cl]], st, minSize = 10, maxSize = 500, eps = 0)); fg <- as.data.table(fg)
  fg[, leadingEdge := sapply(leadingEdge, function(x) paste(head(x, 12), collapse = ";"))]; fg[, `:=`(unit = u, collection = cl, ranking = ranking, n_ranked = length(st))]; fg[, padj_unit := p.adjust(pval, "BH")]; fg }
res_ora <- list(); res_gsea <- list()
for (u in unique(de$unit)) {
  d <- de[unit == u]; tested <- d$gene
  lists <- list(called_up = d[called == TRUE & logFC > 0]$gene, called_down = d[called == TRUE & logFC < 0]$gene)
  for (ln in names(lists)) { g <- lists[[ln]]; if (length(g) < 8) next
    for (cl in names(sets)) { o <- ora(g, tested, sets[[cl]]); if (!is.null(o)) { o[, `:=`(unit = u, list = ln, collection = cl)]; res_ora[[length(res_ora) + 1]] <- o } } }
  k <- d[guarded == FALSE & ambient_risk == FALSE]
  st_e <- sign(k$logFC) * sqrt(pmax(k$F, 0)); names(st_e) <- k$gene; st_e <- st_e[is.finite(st_e) & !duplicated(names(st_e))]
  st_d <- k$stat_deseq2; names(st_d) <- k$gene; st_d <- st_d[is.finite(st_d) & !duplicated(names(st_d))]
  if (length(st_e) >= 1000) for (cl in names(sets)) {
    res_gsea[[length(res_gsea) + 1]] <- run_gsea(st_e, u, cl, "edgeR")
    if (length(st_d) >= 1000) res_gsea[[length(res_gsea) + 1]] <- run_gsea(st_d, u, cl, "DESeq2") }
  cat(u, "done\n") }
ora_all <- rbindlist(res_ora, fill = TRUE); gsea_all <- rbindlist(res_gsea, fill = TRUE)
w <- dcast(gsea_all, unit + collection + pathway ~ ranking, value.var = c("NES", "padj_unit"))
w[, consistent := !is.na(padj_unit_edgeR) & !is.na(padj_unit_DESeq2) & padj_unit_edgeR < 0.05 & padj_unit_DESeq2 < 0.05 & sign(NES_edgeR) == sign(NES_DESeq2)]
fwrite(ora_all, "pathway_ora_edgeR_DESeq2.csv"); fwrite(gsea_all, "pathway_gsea_edgeR_DESeq2.csv"); fwrite(w, "pathway_gsea_consistency.csv")
cat("Hallmark consistent (edgeR & DESeq2 padj < 0.05, same direction) per unit:\n"); print(w[collection == "Hallmark", .(n_consistent = sum(consistent)), by = unit])
cat("saved\n")
