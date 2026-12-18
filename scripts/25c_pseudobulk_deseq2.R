# 25c_pseudobulk_deseq2.R - roadmap step 9: pseudobulk differential expression with DESeq2, as the second method next to edgeR (25_pseudobulk_de.R).
# Inputs (same files as 25_pseudobulk_de.R, written by 25a_prepare_pseudobulk.py): pb_units.csv, pb_<i>_counts.csv.gz (genes x biopsies, raw summed UMI), pb_<i>_meta.csv.
# Same unit rules as edgeR: biopsies with >= 20 cells of the unit; units skipped if < 5 biopsies in either status group or only one site.
# Same gene filter as edgeR (edgeR::filterByExpr on ~ site + status), so both methods test the same genes.
# DESeq2: design ~ site + status, Wald test for status (inflamed vs non-inflamed), BH-adjusted padj within unit; apeglm-shrunken log2FC added for plotting/ranking.
# Output: pseudobulk_deseq2_results.csv (unit, gene, baseMean, log2FC, log2FC_shrunk, lfcSE, stat, pvalue, padj)
# Usage:  Rscript 25c_pseudobulk_deseq2.R <folder with pb_* files>
suppressMessages({library(DESeq2); library(edgeR)})
has_apeglm <- requireNamespace("apeglm", quietly = TRUE)
args <- commandArgs(trailingOnly = TRUE); wd <- if (length(args) >= 1) args[1] else "."
units <- read.csv(file.path(wd, "pb_units.csv"), stringsAsFactors = FALSE); out <- list()
for (i in seq_len(nrow(units))) {
  u <- units[i, , drop = FALSE]
  meta <- read.csv(file.path(wd, sprintf("pb_%02d_meta.csv", i)), stringsAsFactors = FALSE)
  cnt <- as.matrix(read.csv(gzfile(file.path(wd, sprintf("pb_%02d_counts.csv.gz", i))), row.names = 1, check.names = FALSE))
  meta$status <- factor(meta$status, levels = c("non_inflamed", "inflamed")); meta$site <- factor(meta$site, levels = c("TI", "AC"))
  rownames(meta) <- meta$sample_id; cnt <- cnt[, meta$sample_id, drop = FALSE]
  if (min(table(meta$status)) < 5 || nlevels(droplevels(meta$site)) < 2) { cat(u$unit, ": skipped\n"); next }
  keep <- filterByExpr(DGEList(cnt), model.matrix(~ site + status, meta)); cnt <- round(cnt[keep, , drop = FALSE])
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = meta, design = ~ site + status)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, name = "status_inflamed_vs_non_inflamed", alpha = 0.05)
  shr <- if (has_apeglm) lfcShrink(dds, coef = "status_inflamed_vs_non_inflamed", type = "apeglm", quiet = TRUE)$log2FoldChange else rep(NA_real_, nrow(res))
  out[[i]] <- data.frame(unit = u$unit, gene = rownames(res), baseMean = res$baseMean, log2FC = res$log2FoldChange, log2FC_shrunk = shr,
                         lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj, stringsAsFactors = FALSE)
  cat(sprintf("%s: %d biopsies, %d genes, padj<0.05: %d\n", u$unit, ncol(cnt), nrow(res), sum(res$padj < 0.05, na.rm = TRUE)))
}
write.csv(do.call(rbind, out), file.path(wd, "pseudobulk_deseq2_results.csv"), row.names = FALSE)
