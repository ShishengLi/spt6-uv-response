# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/gsea_enrichment.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
library(data.table)
library(clusterProfiler)
library(org.Sc.sgd.db)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript gsea_enrichment.R <input_deseq2_csv> <output_csv>", call. = FALSE)
}

input_file <- args[1]
output_csv <- args[2]

# 1. Load and sort rank metric
df <- fread(input_file)

if (!"stat" %in% names(df)) {
  df[, rank_score := -log10(pvalue) * sign(log2FoldChange)]
  df <- df[!is.na(rank_score)]
  setorder(df, -rank_score)
  gene_list <- df$rank_score
} else {
  df <- df[!is.na(stat)]
  setorder(df, -stat)
  gene_list <- df$stat
}
names(gene_list) <- df[[1]]

# 2. Execute GSEA
set.seed(42)

gsea_res <- gseGO(
  geneList      = gene_list,
  OrgDb         = org.Sc.sgd.db,
  keyType       = "ORF",
  ont           = "BP",
  minGSSize     = 10,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  eps           = 0
)

# Save master full GSEA table once
gsea_df <- as.data.frame(gsea_res)
fwrite(gsea_df, output_csv)
