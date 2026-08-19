# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/gsea_comparison.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
library(data.table)
library(ggplot2)
library(grid)
library(gtable)
library(stringr)
library(scales)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 5) {
  stop("Usage: Rscript gsea_comparison.R <summary_csv> <labels_comma_separated> <output_png> <title> <top_go>", call. = FALSE)
}

summary_csv <- args[1]
labels      <- unlist(strsplit(args[2], ","))
output_png  <- args[3]
plot_title  <- args[4]
top_go      <- as.integer(args[5])

merged_dt <- fread(summary_csv)

if (nrow(merged_dt) == 0 || !"Description" %in% names(merged_dt)) {
  png(output_png, width = 6, height = 8, units = "in", res = 300)
  grid.newpage()
  grid.text(paste0(plot_title, "\nNo source GSEA terms found to compare."), 
            gp = gpar(fontsize = 18, fontface = "bold", col = "red"))
  dev.off()
  quit(save = "no", status = 0)
}

# 1. Filter for top GO terms based on absolute max NES
top_terms_dt <- merged_dt[, .(max_abs_nes = max(abs(NES), na.rm = TRUE)), by = Description]
setorder(top_terms_dt, -max_abs_nes)
top_terms <- head(na.omit(top_terms_dt$Description), top_go)
plot_dt <- merged_dt[Description %in% top_terms]

# 2. Sort pathways strictly by peak absolute NES magnitude
ordered_descriptions <- plot_dt[, .(max_abs_nes = max(abs(NES), na.rm = TRUE)), by = Description]
ordered_descriptions <- ordered_descriptions[order(max_abs_nes)]$Description

# 3. Wrap text strings and calculate custom symmetric gaps
wrapped_strings <- stringr::str_wrap(ordered_descriptions, width = 53)
line_counts     <- stringr::str_count(wrapped_strings, "\n") + 1

y_positions <- numeric(length(ordered_descriptions))
current_pos <- 0

fixed_margin_step  <- 0.40  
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

plot_dt[, Description := as.character(Description)]
plot_dt <- merge(plot_dt, position_map, by = "Description", all.x = TRUE)
plot_dt[, Timepoint := factor(as.character(Timepoint), levels = labels)]

x_breaks   <- seq_along(labels)
grid_min_x <- min(x_breaks)
grid_max_x <- max(x_breaks)
y_max      <- max(position_map$YPos)

canvas_min_x <- grid_min_x - 0.4
canvas_max_x <- grid_max_x + 0.4

p <- ggplot(plot_dt) +
  geom_segment(data = data.frame(x = x_breaks),
               aes(x = x, xend = x, y = 0, yend = y_max + 0.4),
               color = "grey93", linewidth = 0.5) +
  geom_segment(aes(x = canvas_min_x, xend = canvas_max_x, y = YPos, yend = YPos),
               color = "grey93", linewidth = 0.5) +
  geom_point(aes(x = as.numeric(Timepoint), y = YPos, size = abs(NES), color = NES)) +
  scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  scale_size_continuous(
    name = "|NES|",
    labels = scales::label_number(accuracy = 0.1)
  ) +
  scale_x_continuous(
    breaks = x_breaks,
    labels = labels,
    limits = c(canvas_min_x, canvas_max_x),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = position_map$YPos,
    labels = position_map$Label,
    expand = expansion(add = c(0.4, 0.4))
  ) +
  labs(title = plot_title, x = "Time after UV", y = NULL) +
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

for(col in panel_cols) { g$widths[col] <- unit(1.2, "in") }

for(col in axis_l_cols) {
  if(col > 0) { g$widths[col] <- unit(4.8, "in") } 
}

num_terms      <- length(ordered_descriptions)
dynamic_height <- num_terms * 0.22 + 0.50

for(row in panel_rows) { g$heights[row] <- unit(dynamic_height, "in") }

total_width_in_inches  <- convertWidth(sum(g$widths), "in", valueOnly = TRUE)
total_height_in_inches <- convertHeight(sum(g$heights), "in", valueOnly = TRUE)

if (total_width_in_inches < 8.2) {
  total_width_in_inches = 8.2
}

png(output_png, width = total_width_in_inches, height = total_height_in_inches, units = "in", res = 300) 
grid.newpage()
grid.draw(g)
dev.off()
