# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/var_z_score.R
# ---------------------------------------------------------------
#z_score_heatmap.R
library(data.table)

args   <- commandArgs(trailingOnly = TRUE)
COUNTS <- args[1]
META   <- args[2]
out    <- args[3]

# COUNTS <- "Results/DESeq_SPT6/normalized_counts.tsv"
# META   <- "Samples_spt6.csv"
# out <- "Results/DESeq_SPT6/var_z_score.csv"

# 1. Load Data
counts <- fread(COUNTS)
meta <- fread(META)
mat <- as.matrix(counts[, -1, with=FALSE])
rownames(mat) <- counts[[1]]

# 2. Average Replicates
setnames(meta, names(meta)[1], "sample")
meta[, group := paste(strain, timepoint, sep = "_")]

avg_mat <- sapply(unique(meta$group), function(g) {
  cols <- meta[group == g, sample]
  rowMeans(mat[, cols, drop = FALSE])
})

z_score <- t(scale(t(avg_mat)))
row_var <- apply(avg_mat, 1, var)
z_score <- as.data.frame(cbind(row_var, z_score))
z_score <- z_score[order(z_score$row_var, decreasing=TRUE), ]
#reorder columns

z_score <- z_score[, c("row_var", 
               "WT_0h", "WT_0.5h", "WT_1h", "WT_2h",
               "spt6_hhh_0h", "spt6_hhh_0.5h", "spt6_hhh_1h", "spt6_hhh_2h",
               "spt6_tsh2_0h", "spt6_tsh2_0.5h", "spt6_tsh2_1h", "spt6_tsh2_2h")]
write.csv(z_score, out)
