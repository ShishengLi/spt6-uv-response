# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/go_comparison.R
# ---------------------------------------------------------------
#go_comparison.R

library(data.table)
library(clusterProfiler)
library(org.Sc.sgd.db)
library(ggplot2)
library(stringr)

args <- commandArgs(trailingOnly = TRUE)
# args[1]: Comma-separated list of CSV files
# args[2]: Comma-separated list of labels (e.g., "0.5h,1h,2h")
# args[3]: OUT_CSV
# args[4]: OUT_PDF
# args[5]: Plot Title

files  <- unlist(strsplit(args[1], ","))
labels <- unlist(strsplit(args[2], ","))
OUT_CSV <- args[3]
OUT_PDF <- args[4]
title   <- args[5]

# 1. Load and combine gene lists into a named list
gene_list <- list()
for (i in seq_along(files)) {
    res <- fread(files[i])
    if (!"gene_id" %in% names(res)) setnames(res, 1, "gene_id")
    
    # Use your established threshold
    gene_list[[labels[i]]] <- res[padj < 0.05, gene_id]
}

# 2. Run Comparative GO Enrichment
cp_res <- compareCluster(geneClusters = gene_list, 
                         fun          = "enrichGO", 
                         OrgDb        = org.Sc.sgd.db, 
                         keyType      = "ORF",
                         ont          = "BP", 
                         pAdjustMethod = "BH",
                         pvalueCutoff  = 0.05)

# 3. Plotting
if(!is.null(cp_res) && nrow(as.data.frame(cp_res)) > 0) {
    # Save the data frame to the path provided by Snakemake
    write.csv(as.data.frame(cp_res), OUT_CSV, row.names = FALSE)    
    
    # Use dotplot() for compareCluster objects
    p <- dotplot(cp_res, showCategory = 10, title = title) +
        scale_color_gradientn(
            name = "p.adjust",
            colors = c("red", "purple", "blue"),
            trans = "log10",
            limits = c(1e-10, 0.05)
        ) +
        theme_bw() +
        theme(
            plot.title = element_text(size = 22, face = "bold"),
            axis.text.y = element_text(size = 14, color = "black"),
            axis.text.x = element_text(size = 16, color = "black", face = "bold"),
            legend.text = element_text(size = 14)
        )
    
    # Standardize the Y-axis labels by wrapping
    p <- p + scale_y_discrete(labels = function(x) str_wrap(x, width = 45))

    ggsave(OUT_PDF, plot = p, width = 12, height = 10)
}
