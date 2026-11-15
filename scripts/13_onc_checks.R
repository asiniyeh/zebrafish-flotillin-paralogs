# Checks on the optic-nerve-crush analysis (GSE289140) added after internal review:
# baseMean per gene, genome-wide rank of each flotillin among induced genes, scope of BH correction,
# extent of non-integer (batch-corrected) counts, flot1a/b vs flot2b response comparison by interaction.
suppressPackageStartupMessages({library(DESeq2); library(data.table)})
cnt <- fread("data/expr/onc/counts.csv.gz")
genes <- cnt[[1]]; m <- as.matrix(cnt[, -1]); rownames(m) <- genes
colnames(m) <- trimws(colnames(m))
nonint <- mean(abs(m - round(m)) > 1e-6); neg <- sum(m < 0)
m <- round(pmax(m, 0)); storage.mode(m) <- "integer"
tp <- factor(sub("_[0-9]+$", "", colnames(m)), levels = c("naive", "1dpi", "3dpi", "6dpi", "10dpi", "14dpi"))
keep <- rowSums(m >= 10) >= 5
dds <- DESeq(DESeqDataSetFromMatrix(m[keep, ], data.frame(row.names = colnames(m), tp = tp), ~ tp), quiet = TRUE)
ids <- c(flot1a = "ENSDARG00000001710", flot1b = "ENSDARG00000037998", flot2a = "ENSDARG00000004830",
         flot2b = "ENSDARG00000069774", tuba1a = "ENSDARG00000001889")
out <- rbindlist(lapply(c("1dpi", "3dpi", "6dpi"), function(t) {
  r <- as.data.frame(results(dds, contrast = c("tp", t, "naive")))
  r <- r[!is.na(r$padj), ]
  up <- r[r$log2FoldChange > 0, ]; up$rank_p <- rank(up$pvalue); up$pct <- 100 * up$rank_p / nrow(up)
  sig_up <- sum(r$padj < 0.05 & r$log2FoldChange > 0)
  data.table(gene = names(ids), timepoint = t, baseMean = r[ids, "baseMean"], log2FC = r[ids, "log2FoldChange"],
             lfcSE = r[ids, "lfcSE"], padj = r[ids, "padj"],
             rank_among_up = up[ids, "rank_p"], top_pct_of_up = up[ids, "pct"],
             genes_tested = nrow(r), genes_sig_up = sig_up)
}))
print(out[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
# interaction: does flot1b's 3-6 dpi response differ from flot2b's? (two-gene model on normalised counts, log scale)
nc <- counts(dds, normalized = TRUE)
d <- rbindlist(lapply(c("flot1b", "flot2b"), function(g) data.table(gene = g, tp = tp, y = log2(nc[ids[g], ] + 1))))
d <- d[tp %in% c("naive", "3dpi", "6dpi")][, inj := tp != "naive"]
fit <- summary(lm(y ~ gene * inj, d))$coefficients
inter <- data.table(term = rownames(fit), est = fit[, 1], se = fit[, 2], p = fit[, 4])
print(inter)
meta <- data.table(item = c("fraction non-integer counts", "negative values", "genes tested", "BH scope"),
                   value = c(signif(nonint, 3), neg, sum(keep), "genome-wide, per contrast (DESeq2 results())"))
fwrite(out, "out/expr/onc_checks.tsv", sep = "\t"); fwrite(inter, "out/expr/onc_flot1b_vs_flot2b.tsv", sep = "\t")
fwrite(meta, "out/expr/onc_meta.tsv", sep = "\t"); print(meta)
