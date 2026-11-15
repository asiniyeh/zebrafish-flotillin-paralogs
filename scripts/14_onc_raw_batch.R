# Re-analysis of GSE289140 from the per-sample STAR ReadsPerGene files (uniquely mapped reads only),
# with RNA-extraction batch as a covariate instead of the submitters' pyCombat-corrected counts.
# Library strandedness is chosen from the N_noFeature rows (fewest unassigned reads).
suppressPackageStartupMessages({library(DESeq2); library(data.table)})
files <- list.files("data/expr/onc/raw", pattern = "readcounts.*tab.gz$", full.names = TRUE)
gsm <- sub("_.*", "", basename(files)); lab <- gsub("^GSM[0-9]+_readcounts_|\\.tab\\.gz$", "", basename(files))
lab <- sub("\\.tab$", "", lab)
tabs <- lapply(files, fread, header = FALSE)
nf <- sapply(tabs, function(t) unlist(t[V1 == "N_noFeature", 2:4]))
strand_col <- which.min(rowMeans(nf)) + 1
cat("count column used:", strand_col, "(2 = unstranded)\n")
stats <- rbindlist(lapply(seq_along(tabs), function(i) data.table(sample = lab[i],
  multimapping = tabs[[i]][V1 == "N_multimapping"][[2]], assigned = sum(tabs[[i]][!grepl("^N_", V1)][[strand_col]]))))
m <- sapply(tabs, function(t) t[!grepl("^N_", V1)][[strand_col]]); rownames(m) <- tabs[[1]][!grepl("^N_", V1)]$V1
colnames(m) <- lab
# batch from the series matrix
sm <- readLines(gzfile("data/expr/onc/series_matrix.txt.gz"))
acc <- strsplit(sm[grepl("^!Sample_geo_accession", sm)], "\t")[[1]][-1]
bl <- sm[grepl("^!Sample_characteristics_ch1", sm) & grepl("batch:", sm)]
bt <- gsub('"|batch: RNA extraction ', "", strsplit(bl, "\t")[[1]][-1])
batch <- factor(bt[match(gsm, gsub('"', "", acc))])
tp <- factor(sub("_[0-9]+$", "", lab), levels = c("naive", "1dpi", "3dpi", "6dpi", "10dpi", "14dpi"))
print(table(tp, batch))
cd <- data.frame(row.names = lab, tp = tp, batch = batch)
keep <- rowSums(m >= 10) >= 5
dds <- DESeq(DESeqDataSetFromMatrix(m[keep, ], cd, ~ batch + tp), quiet = TRUE)
lrt <- DESeq(dds, test = "LRT", reduced = ~ batch, quiet = TRUE)
ids <- c(flot1a = "ENSDARG00000001710", flot1b = "ENSDARG00000037998", flot2a = "ENSDARG00000004830",
         flot2b = "ENSDARG00000069774", tuba1a = "ENSDARG00000001889")
lr <- results(lrt)
res <- rbindlist(lapply(levels(tp)[-1], function(t) {
  r <- as.data.frame(results(dds, contrast = c("tp", t, "naive")))
  up <- r[!is.na(r$padj) & r$log2FoldChange > 0, ]; up$pct <- 100 * rank(up$pvalue) / nrow(up)
  data.table(gene = names(ids), timepoint = t, baseMean = r[ids, "baseMean"], log2FC = r[ids, "log2FoldChange"],
             lfcSE = r[ids, "lfcSE"], padj = r[ids, "padj"], top_pct_of_up = up[ids, "pct"],
             genes_sig_up = sum(r$padj < 0.05 & r$log2FoldChange > 0, na.rm = TRUE), genes_tested = sum(!is.na(r$padj)))
}))
res[, LRT_padj := lr[ids[gene], "padj"]]
print(res[, .(gene, timepoint, baseMean = round(baseMean), log2FC = round(log2FC, 2), padj = signif(padj, 2),
              top_pct_of_up = round(top_pct_of_up, 1), LRT_padj = signif(LRT_padj, 2))])
nc <- counts(dds, normalized = TRUE)
d <- rbindlist(lapply(c("flot1b", "flot2b"), function(g) data.table(gene = g, tp = tp, batch = batch, y = log2(nc[ids[g], ] + 1))))
d <- d[tp %in% c("naive", "3dpi", "6dpi")][, inj := tp != "naive"]
cf <- summary(lm(y ~ batch + gene * inj, d))$coefficients
inter <- data.table(term = rownames(cf), est = cf[, 1], se = cf[, 2], p = cf[, 4]); print(inter)
fwrite(res, "out/expr/onc_rgc_flot_DE_raw_batch.tsv", sep = "\t")
fwrite(inter, "out/expr/onc_flot1b_vs_flot2b_raw_batch.tsv", sep = "\t")
fwrite(stats, "out/expr/onc_mapping_stats.tsv", sep = "\t")
cat("median multimapping reads:", median(stats$multimapping), " median assigned:", median(stats$assigned), "\n")
# flot2a vs flot2b: interaction per time point (gene x injury on log2 normalised counts, batch-adjusted)
d2 <- rbindlist(lapply(c("flot2a", "flot2b"), function(g) data.table(gene = g, tp = tp, batch = batch, y = log2(nc[ids[g], ] + 1))))
int2 <- rbindlist(lapply(c("1dpi", "3dpi", "6dpi", "10dpi", "14dpi"), function(t) {
  dd <- d2[tp %in% c("naive", t)][, inj := tp != "naive"]
  cf <- summary(lm(y ~ batch + gene * inj, dd))$coefficients
  data.table(timepoint = t, flot2a_change = cf["injTRUE", 1], extra_in_flot2b = cf["geneflot2b:injTRUE", 1], p = cf["geneflot2b:injTRUE", 4])
}))
print(int2); fwrite(int2, "out/expr/onc_flot2a_vs_flot2b_raw_batch.tsv", sep = "\t")
print(table(tp, batch))
# normalised counts for Figure 4 (batch effect removed on the log scale for display only)
lg <- log2(nc[ids, ] + 1)
lg_adj <- limma::removeBatchEffect(lg, batch = batch, design = model.matrix(~ tp))
nd <- rbindlist(lapply(names(ids), function(g) data.table(gene = g, sample = colnames(nc), tp = as.character(tp), norm_count = 2^lg_adj[ids[g], ] - 1)))
fwrite(nd, "out/expr/onc_rgc_flot_normcounts_raw_batch.tsv", sep = "\t")
