# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/volcano_LFC_padj.R
# ---------------------------------------------------------------
library(data.table)
library(ggplot2)
library(ggrepel)

args <- commandArgs(trailingOnly = TRUE)
csv  <- args[1] 
comp_name   <- args[2] 
output_path <- args[3] 

# 1. Load shrunken results
res <- fread(csv)
setnames(res, "V1", "gene") # Fix rowname column from write.csv

# 2. Define Significance (Handling NAs safely)
res[, Sig := "NS"]
res[log2FoldChange > 1 & !is.na(padj) & padj < 0.01, Sig := "Up"]
res[log2FoldChange < -1 & !is.na(padj) & padj < 0.01, Sig := "Down"]

# Ensure Significance is a factor so colors map consistently even if "Down" or "Up" is missing
res[, Sig := factor(Sig, levels = c("Down", "NS", "Up"))]

# 3. Plot
p <- ggplot(res, aes(x = log2FoldChange, y = -log10(padj))) +
  # Draw background reference lines for thresholds first (so they sit behind points)
  geom_hline(yintercept = -log10(0.01), linetype = "dashed", color = "gray40", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray40", linewidth = 0.4) +
  
  # Main scatter plot
  geom_point(aes(color = Sig), alpha = 0.6, size = 2) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "grey")) +
  
  # Theme definitions
  theme_bw() +
  theme(
    panel.grid.major = element_blank(), # Clean up background grids
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.6), 
    axis.ticks = element_line(color = "black"),                
    axis.ticks.length = unit(0.15, "cm"),                      
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 20, hjust = 0.5),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text.y = element_text(size = 18, color = "black"),
    axis.text.x = element_text(size = 18, color = "black"),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 18)
  ) +
  
  # Text labeling for top hits
  geom_text_repel(
    data = res[!is.na(padj) & padj < 0.0001 & abs(log2FoldChange) > 1.5], 
    aes(label = gene), 
    color = "black", 
    size = 3,
    max.overlaps = 30 # Adjust or set to Inf if labels disappear
  ) +
  
  labs(
    title = comp_name,
    subtitle = "Threshold: |LFC| > 1, padj < 0.01",
    x = "log2FoldChange",
    y = "-log10 padj"
  )

# Save output
ggsave(output_path, p, width = 8, height = 8, dpi = 300)
#end
