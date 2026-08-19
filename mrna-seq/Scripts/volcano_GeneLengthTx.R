# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/volcano_GeneLengthTx.R
# ---------------------------------------------------------------
library(data.table)
library(ggplot2)
library(ggrepel)

args <- commandArgs(trailingOnly = TRUE)
Wald_csv        <- args[1] 
gene_meta       <- args[2] 
comp_name       <- args[3] 
out_length_csv  <- args[4]  
out_length      <- args[5] 
out_tx_csv      <- args[6] 
out_tx          <- args[7] 

# Wald_csv <- "Results/DESeq_SPT6/Wald/spt6_hhh_0.5h_vs_0h.csv"
# gene_meta <- "features/combined_gene_tx_density_PROseq.csv"


# 1. Load and Merge
Wald <- fread(Wald_csv)
setnames(Wald, 1, "gene") 

gen <- fread(gene_meta)
setnames(gen, c("gene_id", "tx_rate_density"), c("gene", "tx_rate"), skip_absent=TRUE)
setDT(gen)

# Calculate length and subset
gen <- gen[, .(gene, tx_rate, gene_length = end - start + 1)]
res <- merge(Wald, gen, by = "gene", all.x = FALSE) 

# 2. Define Significance Safely (Handling NAs)
res[, Sig := "NS"]
res[log2FoldChange > 0.5 & !is.na(padj) & padj < 0.01, Sig := "Up"]
res[log2FoldChange < -0.5 & !is.na(padj) & padj < 0.01, Sig := "Down"]
res[, Sig := factor(Sig, levels = c("Down", "NS", "Up"))]

res_length <- res[, -"tx_rate"]
#save length_LFC
fwrite(res_length, out_length_csv, sep=",", col.names=T)

# 3. Establish base theme structure
my_theme <- theme_bw() + 
  theme(
    plot.title = element_text(face = "bold", size = 20, hjust = 0.8),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 18, color = "black"),
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 18),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey95"),
    axis.line = element_line(color = "black", linewidth = 0.6), 
    axis.ticks = element_line(color = "black"),                
    axis.ticks.length = unit(0.12, "cm"),                      
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6) 
  )

# 4. Plot gene_length vs LFC
p_len <- ggplot(res_length, aes(x = log2FoldChange, y = gene_length)) +
  geom_point(aes(color = Sig), alpha = 0.4, size = 1.2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE, linewidth = 1.2) +
  scale_y_log10(labels = scales::comma) + 
  scale_color_manual(values = c("Up" = "#EF8A62", "Down" = "#67A9CF", "NS" = "grey80")) +
  my_theme + 
  # Zooming the x-axis safely keeps the original trendline calculation intact
  coord_cartesian(xlim = c(-4, 4), ylim = c(300, NA)) + 
  labs(title = comp_name,
       x = "Log2 Fold Change",
       y = "Gene Length (bp, log10)")

ggsave(out_length, p_len, width = 5, height = 3.5, dpi = 300)

# 5. Plot tx_rate vs LFC
min_nonzero <- min(res[tx_rate > 0, tx_rate], na.rm = TRUE) #finds the smallest, non-zero transcription rate in the entire dataset
res[, tx_rate_plog := tx_rate + (min_nonzero / 2)] # creates a new column called tx_rate_plog (short for "pseudo-log transformation") by adding a small constant value to every single gene's rate.

res_tx <- res[, -"gene_length"]
#save tx_LFC
fwrite(res_tx, out_tx_csv, sep=",", col.names=T)

p_tx <- ggplot(res_tx, aes(x = log2FoldChange, y = tx_rate_plog)) +
  geom_point(aes(color = Sig), alpha = 0.4, size = 1.2) +
  geom_smooth(method = "lm", color = "black", linetype = "dashed", se = TRUE, linewidth = 1.2) +
  scale_y_log10() + 
  scale_color_manual(values = c("Up" = "#EF8A62", "Down" = "#67A9CF", "NS" = "grey80")) +
  my_theme + 
  # Zooming the x-axis safely keeps the original trendline calculation intact
  coord_cartesian(xlim = c(-4, 4)) +
  labs(title = comp_name,
       x = "Log2 Fold Change",
       y = "Transcription Rate (log10)")

ggsave(out_tx, p_tx, width = 5, height = 3.5, dpi = 300)
