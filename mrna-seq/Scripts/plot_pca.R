# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/plot_pca.R
# ---------------------------------------------------------------
# Scripts/plot_pca.R

library(data.table)
library(ggplot2)

args    <- commandArgs(trailingOnly = TRUE)
COUNTS  <- args[1]
META    <- args[2]
out_tsv <- args[3] 
out_png <- args[4]
VAR     <- as.numeric(args[5])

# 1. Load data
counts <- fread(COUNTS)
meta   <- fread(META)

# 2. PCA Calculation
mat <- as.matrix(counts[, -1, with=FALSE])

# Remove genes with zero variance to avoid prcomp crashing
rv  <- apply(mat, 1, var) 
mat <- mat[rv > 0, ] 

select <- order(rv, decreasing = TRUE)[1:min(VAR, nrow(mat))]
pca    <- prcomp(t(log2(mat[select, ] + 1)), scale. = TRUE)

# 3. Join with meta
pca_data <- as.data.table(pca$x, keep.rownames = "sample")
setnames(meta, names(meta)[1], "sample") 

common_samples <- intersect(pca_data$sample, meta$sample)
message("Number of matching samples: ", length(common_samples))

pca_data <- merge(pca_data, meta, by = "sample")

# 4. Handle Factors & NAs
pca_data[is.na(timepoint), timepoint := "0h"] 
pca_data[, strain := factor(as.character(strain), levels = c("WT", "spt6_tsh2", "spt6_hhh"))]
pca_data[, timepoint := factor(as.character(timepoint), levels = c("0h", "0.5h", "1h", "2h"))]

fwrite(pca_data, out_tsv, sep = "\t", col.names = TRUE)

# 5. Plot
message("Rows in plotting data: ", nrow(pca_data))

p <- ggplot(pca_data, aes(x = PC1, y = PC2, color = strain, shape = timepoint)) +
  geom_point(size = 5, alpha = 0.8) + 
  theme_bw() + 
  labs(title = paste0("PCA: Top ", VAR, " variable genes"),
       x = paste0("PC1: ", round(100 * summary(pca)$importance[2,1]), "% variance"),
       y = paste0("PC2: ", round(100 * summary(pca)$importance[2,2]), "% variance")) +
  theme(
      axis.line = element_line(color = "black", linewidth = 0.6), 
      axis.ticks = element_line(color = "black"),                
      axis.ticks.length = unit(0.15, "cm"),                      
      plot.title = element_text(size = 22, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 20, face = "bold"),
      axis.text.y = element_text(size = 16, color = "black", lineheight = 0.7),
      axis.text.x = element_text(size = 16, color = "black"),
      legend.title = element_text(size = 20, face = "bold", vjust = 2),
      legend.text = element_text(size = 18),
      legend.spacing.y = unit(0.35, "cm")
  )

ggsave(out_png, p, width = 5.5, height = 4, dpi = 300)
