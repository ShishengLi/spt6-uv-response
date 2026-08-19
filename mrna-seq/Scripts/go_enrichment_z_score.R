# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/go_enrichment_z_score.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
pdf(NULL)
library(data.table)
library(clusterProfiler)
library(org.Sc.sgd.db) # Yeast database
library(stringr)
library(grid)
library(gtable)
library(ggplot2)
library(scales)

args <- commandArgs(trailingOnly = TRUE)
Z_SCORE      <- args[1]
current_var  <- as.numeric(args[2]) 
target_clust <- args[3] 
out_csv      <- args[4]
out_png      <- args[5]
title        <- paste(args[6], target_clust)

# 1. Load data
z_score <- fread(Z_SCORE)

# Safety check: Force first column name to 'gene_id' if blank or 'V1'
if (colnames(z_score)[1] %in% c("V1", "")) setnames(z_score, 1, "gene_id")

# Isolate just the target cluster passed down by Snakemake wildcards
target_cluster_df <- subset(z_score, cluster == target_clust)
genes_to_test     <- as.character(target_cluster_df$gene_id)

# 2. Run GO Enrichment
go_res <- enrichGO(gene          = genes_to_test,
                   OrgDb         = org.Sc.sgd.db,
                   keyType       = "ORF", 
                   ont           = "BP",      
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05)

# 3. Save Results
write.csv(as.data.frame(go_res), out_csv, row.names = FALSE)

# 4. Standardized Plotting
if(nrow(as.data.frame(go_res)) > 0) {

    plot_data <- as.data.frame(go_res)
    plot_data <- as.data.table(plot_data)
    
    # Calculate GeneRatio numeric values
    plot_data$GeneRatio_Num <- sapply(plot_data$GeneRatio, function(x) {
        parts <- as.numeric(unlist(strsplit(x, "/")))
        return(parts[1] / parts[2])
    })
    
    # Filter to top 20 items by GeneRatio, then sort ASCENDING for continuous Y positioning
    if (nrow(plot_data) > 20) {
        plot_data <- plot_data[order(-GeneRatio_Num, p.adjust), ][1:20, ]
    }
    setorder(plot_data, GeneRatio_Num)
    
    ordered_descriptions <- plot_data$Description

    # Text Wrapping and coordinate generation
    wrapped_strings <- stringr::str_wrap(ordered_descriptions, width = 34)
    line_counts     <- stringr::str_count(wrapped_strings, "\n") + 1
    
    y_positions <- numeric(length(ordered_descriptions))
    current_pos <- 0
    
    # Uniform layout constraints
    fixed_margin_step  <- 0.10  
    line_height_scalar <- 0.70  
    
    for (i in seq_along(ordered_descriptions)) {
        if (i == 1) {
            current_pos <- (line_counts[i] * line_height_scalar) / 2
        } else {
            prev_half_height    <- (line_counts[i-1] * line_height_scalar) / 2
            current_half_height <- (line_counts[i] * line_height_scalar) / 2
            
            current_pos <- current_pos + prev_half_height + fixed_margin_step + current_half_height
        }
        y_positions[i] <- current_pos
    }
    
    position_map <- data.table(
        Description = as.character(ordered_descriptions),
        YPos        = as.numeric(y_positions),
        Label       = as.character(wrapped_strings)
    )
    
    plot_data[, Description := as.character(Description)]
    plot_data <- merge(plot_data, position_map, by = "Description", all.x = TRUE)

    # --- FIX 1: Calculate boundaries using BOTH data limits and grid breaks safely ---
    data_min_x <- min(plot_data$GeneRatio_Num, na.rm = TRUE)
    data_max_x <- max(plot_data$GeneRatio_Num, na.rm = TRUE)

    raw_breaks <- pretty(range(plot_data$GeneRatio_Num, na.rm = TRUE))
    x_breaks   <- unique(round(raw_breaks, 1))
    
    if (length(x_breaks) < 2) {
        x_breaks <- c(floor(data_min_x * 10) / 10, ceiling(data_max_x * 10) / 10)
        if(x_breaks[1] == x_breaks[2]) { x_breaks <- c(x_breaks[1] - 0.1, x_breaks[1] + 0.1) }
    }
    
    # Encompass the absolute outer limits of both grid lines and true data points
    grid_min_x <- min(c(x_breaks, data_min_x))
    grid_max_x <- max(c(x_breaks, data_max_x))
    
    x_range <- grid_max_x - grid_min_x
    if (x_range == 0) { x_range <- 0.1 }
    
    canvas_min_x <- grid_min_x - (x_range * 0.08)
    canvas_max_x <- grid_max_x + (x_range * 0.08)
    
    y_max        <- max(position_map$YPos)
    y_line_top   <- y_max + 0.4  # Extend background vertical lines higher

    # Build the Continuous Base Plot Layout
    p <- ggplot(plot_data) +
        # Vertical grid lines
        geom_segment(data = data.frame(x = x_breaks),
                     aes(x = x, xend = x, y = 0, yend = y_line_top),
                     color = "grey93", linewidth = 0.5) +
        geom_segment(aes(x = canvas_min_x, xend = canvas_max_x, y = YPos, yend = YPos),
                     color = "grey93", linewidth = 0.5) +
        geom_point(aes(x = GeneRatio_Num, y = YPos, color = p.adjust, size = Count)) +
        xlab("GeneRatio") + ylab(NULL) + ggtitle(title) +
        scale_color_gradientn(
            name = "padj",
            colors = c("red", "purple", "blue"), 
            values = c(0, 0.2, 1),
            limits = c(1e-10, 0.01), 
            trans = "log10",
            oob = scales::squish
        ) +
        scale_radius(name = "Count", range = c(2, 12), limits = c(0, 100)) + 
        scale_x_continuous(
            breaks = x_breaks,
            labels = scales::label_number(accuracy = 0.1),
            expand = c(0, 0)
        ) + 
        scale_y_continuous(
            breaks = position_map$YPos,
            labels = position_map$Label,
            # FIX 2: Increased top padding (0.8) so top data dots and grid lines aren't cut off
            expand = expansion(add = c(0.4, 0.8)) 
        ) +
        # FIX 3: Use coord_cartesian so points outside scale breaks are NOT deleted
        coord_cartesian(xlim = c(canvas_min_x, canvas_max_x)) +
        theme_bw() + 
        theme(
            plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
            axis.title = element_text(size = 14, face = "bold"),
            axis.text.y = element_text(size = 11, color = "black", lineheight = 0.80, hjust = 1, vjust = 0.5), 
            axis.text.x = element_text(size = 14, color = "black"),
            legend.title = element_text(size = 13, face = "bold", vjust = 2),
            legend.text = element_text(size = 12),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_rect(color = "grey80", fill = NA),
            plot.margin = margin(t = 10, r = 5, b = 5, l = 2, unit = "pt")
        ) +
        theme(legend.key.height = unit(0.3, "in")) +
        guides(size = guide_legend(order = 1), color = guide_colorbar(order = 2))

    # --- THE ALIGNMENT ENGINE (Grob Manipulation) ---
    g <- ggplotGrob(p)
    
    panel_cols  <- unique(g$layout$l[grep("panel", g$layout$name)])
    panel_rows  <- unique(g$layout$t[grep("panel", g$layout$name)])
    axis_l_cols <- unique(g$layout$l[grep("axis-l", g$layout$name)])
    
    # Standardize widths
    for(col in panel_cols)  { g$widths[col]  <- unit(2.5, "in") }
    for(col in axis_l_cols) {
        if(col > 0) { g$widths[col] <- unit(4.8, "in") }
    }

    # Lock spacing boundary strictly based on data row counts to stop stretching
    num_terms      <- length(ordered_descriptions)
    dynamic_height <- num_terms * 0.22 + 0.50
    for(row in panel_rows)  { g$heights[row] <- unit(dynamic_height, "in") }

    # Safely compute width and height properties to crop dead space margins
    total_w <- convertWidth(sum(g$widths), "in", valueOnly = TRUE)
    total_h <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)
    
    if (total_w < 8.2) { total_w <- 8.2 }

    # Save final pixel-locked matrix
    png(out_png, width = total_w, height = total_h, units = "in", res = 300)
    grid.newpage()
    grid.draw(g)
    dev.off()
    
} else {
    # Empty CSV tracking for Snakemake placeholder demands
    write.csv(data.frame(), out_csv, row.names = FALSE)

    # Create placeholder PNG without referencing undefined 'g'
    png(out_png, width = 8.2, height = 5.0, units = "in", res = 300)
    grid.newpage()
    grid.text(paste("No significant GO enrichment found\nfor:", title, "\n(padj < 0.05)"), 
              gp = gpar(fontsize = 14, fontface = "bold", col = "red"))
    dev.off()
}
