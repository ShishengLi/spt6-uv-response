# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/plot_gsea.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
library(data.table)
library(ggplot2)
library(grid)
library(gtable)
library(stringr)
library(scales)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 4) {
  stop("Usage: Rscript plot_gsea.R <gsea_csv> <output_png> <title> <top_go>", call. = FALSE)
}

input_file <- args[1]
output_png <- args[2]
plot_title <- args[3]
top_go     <- as.integer(args[4])

gsea_df <- fread(input_file)

activated_df  <- gsea_df[gsea_df$NES > 0, ]
suppressed_df <- gsea_df[gsea_df$NES < 0, ]

make_clean_dotplot <- function(sub_df, status_title) {
  if (nrow(sub_df) == 0) return(NULL)
  
  target_col <- intersect(c("core_enrichment", "core_enriched"), names(sub_df))
  
  sub_df$CoreCount <- sapply(strsplit(as.character(sub_df[[target_col]]), "/"), function(x) {
    if (length(x) == 1 && (x == "" || is.na(x))) return(0) else return(length(x))
  })
  sub_df$GeneRatio <- sub_df$CoreCount / sub_df$setSize
  
  if (nrow(sub_df) > top_go) {
    sub_df <- sub_df[order(-abs(sub_df$NES), sub_df$p.adjust), ][1:top_go, ]
  }
  
  sub_df <- as.data.table(sub_df)
  sub_df[, sort_metric := abs(NES)]
  setorder(sub_df, sort_metric)
  
  ordered_descriptions <- sub_df$Description
  
  wrapped_strings <- stringr::str_wrap(ordered_descriptions, width = 53)
  line_counts     <- stringr::str_count(wrapped_strings, "\n") + 1
  
  y_positions <- numeric(length(ordered_descriptions))
  current_pos <- 0
  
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
  
  sub_df[, Description := as.character(Description)]
  sub_df <- merge(sub_df, position_map, by = "Description", all.x = TRUE)
  
  raw_breaks <- pretty(range(sub_df$GeneRatio, na.rm = TRUE))
  x_breaks   <- unique(round(raw_breaks, 1))
  
  if (length(x_breaks) < 2) {
    x_breaks <- c(floor(min(sub_df$GeneRatio, na.rm = TRUE)*10)/10, 
                  ceiling(max(sub_df$GeneRatio, na.rm = TRUE)*10)/10)
    if(x_breaks[1] == x_breaks[2]) {
      x_breaks <- c(x_breaks[1] - 0.1, x_breaks[1] + 0.1)
    }
  }
  
  grid_min_x <- min(x_breaks)
  grid_max_x <- max(x_breaks)
  y_max      <- max(position_map$YPos)
  
  x_range      <- grid_max_x - grid_min_x
  if (x_range == 0) { x_range <- 0.1 }
  
  canvas_min_x <- grid_min_x - (x_range * 0.06)
  canvas_max_x <- grid_max_x + (x_range * 0.06)
  
  p <- ggplot(sub_df) +
    geom_segment(data = data.frame(x = x_breaks),
                 aes(x = x, xend = x, y = 0, yend = y_max + 0.2),
                 color = "grey93", linewidth = 0.5) +
    geom_segment(aes(x = canvas_min_x, xend = canvas_max_x, y = YPos, yend = YPos),
                 color = "grey93", linewidth = 0.5) +
    geom_point(aes(x = GeneRatio, y = YPos, size = abs(NES), color = p.adjust)) +
    scale_color_gradient(
      low = "red", 
      high = "blue", 
      name = "p.adjust",
      labels = scales::label_scientific(digits = 1)
    ) +
    scale_size_continuous(
      name = "|NES|",
      labels = scales::label_number(accuracy = 0.1)
    ) +
    scale_x_continuous(
      breaks = x_breaks,
      limits = c(canvas_min_x, canvas_max_x),
      labels = scales::label_number(accuracy = 0.1),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = position_map$YPos,
      labels = position_map$Label,
      expand = expansion(add = c(0.2, 0.2))
    ) +
    labs(title = paste0(plot_title, " (", status_title, ")"),
         x = "Gene Ratio", y = NULL) + 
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
      plot.margin = margin(t = 5, r = 5, b = 5, l = 2, unit = "pt")
    ) +
    guides(
      color = guide_colorbar(order = 1), 
      size  = guide_legend(order = 2)    
    ) 
  
  g <- ggplotGrob(p)
  
  panel_cols  <- unique(g$layout$l[grep("panel", g$layout$name)])
  panel_rows  <- unique(g$layout$t[grep("panel", g$layout$name)])
  axis_l_cols <- unique(g$layout$l[grep("axis-l", g$layout$name)])
  
  for(col in panel_cols)  { g$widths[col]  <- unit(2.5, "in") }
  for(col in axis_l_cols) {
    if(col > 0) { g$widths[col] <- unit(4.8, "in") }
  }
  
  num_terms      <- length(ordered_descriptions)
  dynamic_height <- num_terms * 0.22 + 0.50
  
  for(row in panel_rows)  { g$heights[row] <- unit(dynamic_height, "in") }
  
  return(g)
}

g_act  <- make_clean_dotplot(activated_df, "Activated")
g_supp <- make_clean_dotplot(suppressed_df, "Suppressed")

save_grob_to_png <- function(g_obj, out_path, is_combined = FALSE) {
  total_w <- convertWidth(sum(g_obj$widths), "in", valueOnly = TRUE)
  total_h <- convertHeight(sum(g_obj$heights), "in", valueOnly = TRUE)
  
  if (is_combined) { total_h <- total_h + 0.8 }
  if (total_w < 8.2) { total_w <- 8.2 }
  
  png(out_path, width = total_w, height = total_h, units = "in", res = 300)
  grid.newpage()
  grid.draw(g_obj)
  dev.off()
}

if (!is.null(g_act)) {
  save_grob_to_png(g_act, gsub(".png$", "_activated.png", output_png))
}
if (!is.null(g_supp)) {
  save_grob_to_png(g_supp, gsub(".png$", "_suppressed.png", output_png))
}

if (!is.null(g_act) && !is.null(g_supp)) {
  p_combined <- tryCatch({
    gtable:::rbind.gtable(g_act, g_supp, size = "max")
  }, error = function(e) {
    gridExtra::marrangeGrob(list(g_act, g_supp), nrow = 2, ncol = 1, top = NULL)
  })
  save_grob_to_png(p_combined, output_png, is_combined = TRUE)
} else if (!is.null(g_act)) {
  save_grob_to_png(g_act, output_png)
} else if (!is.null(g_supp)) {
  save_grob_to_png(g_supp, output_png)
} else {
  png(output_png, width = 8.2, height = 5.0, units = "in", res = 300)
  grid.newpage()
  grid.text(paste0(plot_title, "\nNo significant GSEA terms found."), 
            gp = gpar(fontsize = 14, fontface = "bold", col = "red"))
  dev.off()
}
