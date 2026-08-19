# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/go_enrichment.R
# ---------------------------------------------------------------
pdf(NULL)
library(data.table)
library(clusterProfiler)
library(org.Sc.sgd.db) # Yeast database
library(stringr)
library(grid)
library(gtable)
library(ggplot2)
    
args <- commandArgs(trailingOnly = TRUE)
STATS    <- args[1] 
OUT_CSV  <- args[2] 
OUT_PNG  <- args[3] 
title    <- args[4]

# STATS <- "Results/DESeq_SPT6/WT_0.5h_vs_0h.csv"

# 1. Load results
res <- fread(STATS)

if (!"gene_id" %in% names(res)) {
    setnames(res, 1, "gene_id")
}

# Ensure log2FoldChange column exists
if (!"log2FoldChange" %in% names(res)) {
    stop("Error: 'log2FoldChange' column not found in the input CSV.")
}

# Filter for significant Up and Down regulated genes
up_genes   <- res[padj < 0.01 & log2FoldChange > 0, gene_id]
down_genes <- res[padj < 0.01 & log2FoldChange < 0, gene_id]

# Helper function to run enrichment cleanly
run_go <- function(genes) {
    if(length(genes) == 0) return(NULL)
    tryCatch({
        enrichGO(gene          = genes,
                 OrgDb         = org.Sc.sgd.db,
                 keyType       = "ORF", 
                 ont           = "BP",      
                 pAdjustMethod = "BH",
                 pvalueCutoff  = 0.01,
                 qvalueCutoff  = 0.05)
    }, error = function(e) NULL)
}

# 2. Run GO Enrichment separately
go_up   <- run_go(up_genes)
go_down <- run_go(down_genes)

# Convert to data frames and tag them
df_up   <- if(!is.null(go_up))   as.data.frame(go_up)   else data.frame()
df_down <- if(!is.null(go_down)) as.data.frame(go_down) else data.frame()

if(nrow(df_up) > 0)   df_up$Direction <- "Up-regulated"
if(nrow(df_down) > 0) df_down$Direction <- "Down-regulated"

# Combine results
combined_data <- rbind(df_up, df_down)

# Structure for dummy file saving
empty_go_df <- data.frame(ID=character(), Description=character(), GeneRatio=character(), 
                          BgRatio=character(), pvalue=numeric(), p.adjust=numeric(), 
                          qvalue=numeric(), geneID=character(), Count=integer(), Direction=character())

# --- PLOTTING & SAVING LOGIC ---

if(nrow(combined_data) > 0) {

    # 3. Save Combined Results
    write.csv(combined_data, OUT_CSV, row.names = FALSE)

    # Process GeneRatio to Numeric
    combined_data$GeneRatio_Num <- sapply(combined_data$GeneRatio, function(x) {
        parts <- as.numeric(unlist(strsplit(x, "/")))
        return(parts[1] / parts[2])
    })
    
    # Sort and take top 10 per direction to avoid overcrowding the panel
    combined_data <- combined_data[order(-combined_data$GeneRatio_Num, combined_data$p.adjust), ]
    
    # Grab top 10 Up and top 10 Down terms separately
    plot_data <- do.call(rbind, lapply(split(combined_data, combined_data$Direction), head, n = 10))

    # Text Wrapping and Factor leveling
    plot_data$Description_Wrapped <- str_wrap(plot_data$Description, width = 45)
    
    # Order factors logically so they plot nicely on the Y-axis
    plot_data <- plot_data[order(plot_data$Direction, plot_data$GeneRatio_Num), ]
    plot_data$Description_Wrapped <- factor(plot_data$Description_Wrapped, levels = unique(plot_data$Description_Wrapped))
    
    # Enforce complete explicit factor levels even if one direction has 0 entries
    plot_data$Direction <- factor(plot_data$Direction, levels = c("Up-regulated", "Down-regulated"))

    # Dynamic limits to prevent dropped points
    max_ratio <- max(plot_data$GeneRatio_Num, 0.35)
    max_count <- max(plot_data$Count, 200)

    # 4. Build Facetted Plot
    p <- ggplot(plot_data, aes(x = GeneRatio_Num, y = Description_Wrapped, 
                               color = p.adjust, size = Count)) +
        geom_point() +
        xlab("GeneRatio") + ylab(NULL) + ggtitle(title) +
        scale_color_gradientn(
            name = "padj",
            colors = c("red", "purple", "blue"), 
            values = c(0, 0.2, 1),
            limits = c(1e-10, 0.01), 
            trans = "log10",
            oob = scales::squish
        ) +
        scale_radius(name = "Count", range = c(3, 12), limits = c(0, max_count)) + 
        scale_x_continuous(limits = c(0, max_ratio), expand = c(0.01, 0.01)) + 
        theme_bw() + 
        # Using free_y avoids overlapping terms across panels
        facet_grid(Direction ~ ., scales = "free_y", space = "free_y", drop = FALSE) + 
        theme(
          plot.title = element_text(size = 26, face = "bold", hjust = 1),
          axis.title = element_text(size = 24, face = "bold"),
          axis.text.y = element_text(size = 20, color = "black", lineheight = 0.8),
          axis.text.x = element_text(size = 20, color = "black"),
          legend.title = element_text(size = 20, face = "bold", vjust = 2),
          legend.text = element_text(size = 20),
          strip.text = element_text(size = 20, face = "bold"), 
          panel.grid.major = element_line(linewidth = 0.5),
          panel.grid.minor = element_blank(),
          plot.margin = margin(t = 20, r = 20, b = 20, l = 20, unit = "pt")
        )

    # =========================================================================
    # --- THE ALIGNMENT ENGINE (EXPLICIT 4" PANEL & 6" TEXT BOX LOCK) ---
    # =========================================================================
    g <- ggplotGrob(p)
    
    # Locate core data display panel columns
    panel_cols <- unique(g$layout$l[grep("panel", g$layout$name)])
    
    # Target the lane directly to the left of the plotting window for the labels
    left_of_panel <- panel_cols - 1
    
    # 1. Lock X-Axis Panel Width to exactly 2.5 Inches
    for(col in panel_cols){
        g$widths[col] <- unit(2.5, "in") 
    }

    # 2. Lock Left Axis Text Area to exactly 6.0 Inches
    for(col in left_of_panel) {
        if(col > 0) {
            g$widths[col] <- unit(6, "in")
        }
    }

    # 3. Lock Panel Vertical Grid Heights to exactly 4.2 Inches
    panel_rows <- unique(g$layout$t[grep("panel", g$layout$name)])
    for(row in panel_rows) {
        g$heights[row] <- unit(4.5, "in") 
    }

    # 4. Calculate Final Composite Canvas Size
    total_width_in_inches  <- convertWidth(sum(g$widths), "in", valueOnly = TRUE)
    total_height_in_inches <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)

    # Export crisp high-res image
    png(OUT_PNG, width = total_width_in_inches, height = total_height_in_inches, units = "in", res = 300) 
    grid.newpage()
    grid.draw(g)
    dev.off()
    
} else {
    # Fallback dummy file logic if absolutely no enrichment is found
    write.csv(empty_go_df, OUT_CSV, row.names = FALSE)

    png(OUT_PNG, width = 14, height = 12, units = "in", res = 300)
    grid.newpage()
    grid.text(paste("No significant GO enrichment found\nfor Up or Down regulated genes\nin:", title), 
              gp = gpar(fontsize = 20, col = "red"))
    dev.off()
}
