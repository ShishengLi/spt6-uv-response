# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/z_score_heatmap.R
# ---------------------------------------------------------------
#z_score_heatmap.R
library(data.table)
library(pheatmap)
library(RColorBrewer)

args         <- commandArgs(trailingOnly = TRUE)
Z_score_path <- args[1]
current_var  <- as.numeric(args[2]) # Now a single number from {wildcards.var}
out_png      <- args[3]             # Changed variable name to reflect PNG format
out_tsv      <- args[4]

# 1. Load and Sort
z_score <- read.csv(Z_score_path, header=TRUE, sep=",", row.names=1)
# Ensure sorting by row_var (Column 1)
z_score <- z_score[order(z_score$row_var, decreasing=TRUE),]

# 2. Prepare Data
# Select top N genes and remove the 'row_var' column to keep only samples
plot_mat <- as.matrix(z_score[1:current_var, -1])

# 3. Initial Plotting to get clustering order
# We run pheatmap once without a filename to extract the row order
ph_temp <- pheatmap(plot_mat, cluster_cols = FALSE, cluster_rows = TRUE, silent = TRUE)

# Reorder the matrix rows based on the dendrogram
plot_mat_ordered <- plot_mat[ph_temp$tree_row$order, ]

# Apply staggering to the ordered row names
original_names <- rownames(plot_mat_ordered)
staggered_names <- sapply(seq_along(original_names), function(i) {
  if (i %% 2 == 0) {
    # Increase the number of spaces to separate the "columns" further apart
    return(paste0("                    ", original_names[i])) 
  } else {
    return(original_names[i])
  }
})
rownames(plot_mat_ordered) <- staggered_names

# 4. Final Plotting
# CRITICAL: We set cluster_rows = FALSE here because we already 
# ordered the matrix manually. This prevents pheatmap from 
# re-sorting based on the leading spaces we added.

ph <- pheatmap(plot_mat_ordered,
         cluster_cols = FALSE, 
         cluster_rows = FALSE, 
         show_colnames = TRUE,
         color = colorRampPalette(c("blue", "white", "red"))(50),
         main = paste("Top", current_var, "variable genes"),
         filename = out_png,
         width = 7,    
         height = 22,  
         fontsize = 16,
         legend = TRUE)

# 5. Cluster Extraction
num_clusters <- 2
# Use ph_temp$tree_row instead of ph$tree_row because ph no longer has a tree
clusters <- cutree(ph_temp$tree_row, k = num_clusters)

# Use original names for the CSV, not the staggered ones
cluster_dt <- data.table(gene_id = names(clusters), cluster = clusters)

# Ensure plot_mat (original matrix without spaces) is used for the CSV data
cluster_means <- as.data.table(plot_mat, keep.rownames = "gene_id")
cluster_dt <- merge(cluster_dt, cluster_means, by = "gene_id")

setorder(cluster_dt, cluster)
fwrite(cluster_dt, out_tsv, sep="\t", col.names = T)
