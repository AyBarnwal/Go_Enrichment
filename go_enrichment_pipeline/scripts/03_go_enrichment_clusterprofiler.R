#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: 03_go_enrichment_clusterprofiler.R <gene_symbols.txt> <out_tsv> <out_png>")
}

gene_file <- args[[1]]
out_tsv <- args[[2]]
out_png <- args[[3]]

genes <- unique(trimws(readLines(gene_file)))
genes <- genes[nzchar(genes)]

mapped <- bitr(
  genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

if (nrow(mapped) == 0) {
  stop("No gene symbols could be mapped to Entrez IDs.")
}

ego <- enrichGO(
  gene = unique(mapped$ENTREZID),
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.20,
  readable = TRUE
)

ego_table <- as.data.frame(ego)
write.table(
  ego_table,
  file = out_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

if (nrow(ego_table) > 0) {
  plot <- dotplot(ego, showCategory = 20) + ggtitle("GO Biological Process enrichment")
  ggsave(out_png, plot = plot, width = 9, height = 7, dpi = 300)
} else {
  png(out_png, width = 1600, height = 1000, res = 200)
  plot.new()
  text(0.5, 0.5, "No significant GO Biological Process terms")
  dev.off()
}
