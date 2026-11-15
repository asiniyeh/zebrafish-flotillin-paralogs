# Flotillin paralogs in FAC-sorted adult zebrafish RGCs after optic nerve crush (GSE289140)
# DESeq2: each time point vs naive; LRT for any change over time. Counts were batch-corrected by the
# submitters, so they are rounded to integers. tuba1a is the positive control (classic regeneration-associated gene).
suppressPackageStartupMessages({library(DESeq2); library(data.table)})
# run from the repository root
dir.create("out/expr", showWarnings = FALSE)
cnt <- fread("data/expr/onc/counts.csv.gz")
genes <- cnt[[1]]; m <- as.matrix(cnt[, -1]); rownames(m) <- genes
colnames(m) <- trimws(colnames(m))
cat("non-integer values:", sum(abs(m - round(m)) > 1e-6), "of", length(m), "\n")
m <- round(pmax(m, 0)); storage.mode(m) <- "integer"
tp <- sub("_[0-9]+$", "", colnames(m))
tp <- factor(tp, levels = c("naive", "1dpi", "3dpi", "6dpi", "10dpi", "14dpi"))
print(table(tp))
cd <- data.frame(row.names = colnames(m), tp = tp)
keep <- rowSums(m >= 10) >= 5
dds <- DESeqDataSetFromMatrix(m[keep, ], cd, ~ tp)
dds <- DESeq(dds, quiet = TRUE)
lrt <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)

ids <- c(flot1a = "ENSDARG00000001710", flot1b = "ENSDARG00000037998",
         flot2a = "ENSDARG00000004830", flot2b = "ENSDARG00000069774",
         tuba1a = "ENSDARG00000001889")
ids <- ids[ids %in% rownames(dds)]
cat("genes found:", names(ids), "\n")
res_all <- rbindlist(lapply(levels(tp)[-1], function(t) {
  r <- results(dds, contrast = c("tp", t, "naive"))
  data.table(gene = names(ids), id = ids, timepoint = t, log2FC = r[ids, "log2FoldChange"],
             lfcSE = r[ids, "lfcSE"], padj = r[ids, "padj"], pvalue = r[ids, "pvalue"])
}))
lr <- results(lrt)
res_all[, LRT_padj := lr[id, "padj"], by = id]
fwrite(res_all, "out/expr/onc_rgc_flot_DE.tsv", sep = "\t")
nc <- counts(dds, normalized = TRUE)[ids, ]; rownames(nc) <- names(ids)
long <- data.table(gene = rep(rownames(nc), ncol(nc)), sample = rep(colnames(nc), each = nrow(nc)),
                   tp = rep(as.character(tp), each = nrow(nc)), norm_count = as.vector(nc))
fwrite(long, "out/expr/onc_rgc_flot_normcounts.tsv", sep = "\t")
print(res_all[, .(gene, timepoint, log2FC = round(log2FC, 2), padj = signif(padj, 2), LRT_padj = signif(LRT_padj, 2))])
