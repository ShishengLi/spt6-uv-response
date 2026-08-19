# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/gviz_tracks.R
# ---------------------------------------------------------------
library(Gviz)
library(dplyr)
library(TxDb.Scerevisiae.UCSC.sacCer3.sgdGene)

args        <- commandArgs(trailingOnly = TRUE)
metadata    <- args[1]
output_png  <- args[2]
chrom       <- args[3]
start_pos   <- as.numeric(args[4])
end_pos     <- as.numeric(args[5])
strain      <- args[6] 
y_height    <- as.numeric(args[7])
plot_width  <- as.numeric(args[8])
plot_height <- as.numeric(args[9])

# Parse metadata and order timepoints
df <- read.csv(metadata)
timepoints <- df %>%
  mutate(tp_num = as.numeric(gsub("[^0-9.]", "", timepoint))) %>%
  arrange(tp_num) %>%
  distinct(timepoint) %>% 
  pull(timepoint)

n_tp <- length(timepoints)

# 1. Setup Static Annotation Tracks
axis_track <- GenomeAxisTrack(
  fontcolor = "#333333", 
  fontsize = 8,
  digits = 0,
  col = "#333333",
  labelPos = "above",
  distFromAxis = 8,
  ticksAt = seq(start_pos, end_pos, by = 3000),
  size = 1.6
)

txdb       <- TxDb.Scerevisiae.UCSC.sacCer3.sgdGene
gene_track <- GeneRegionTrack(
  txdb, chromosome = chrom, start = start_pos, end = end_pos, 
  name = "genes", transcriptAnnotation = "symbol",
  collapseTranscripts = "meta", shape = "arrow", fill = "darkgray", 
  stacking = "squish",
  col = NULL
)

# 2. Assign Color Scheme 
strain_colors <- c("WT" = "#1f77b4", "spt6_tsh2" = "#e377c2", "spt6_hhh" = "#d62728")
track_color   <- if(strain %in% names(strain_colors)) strain_colors[strain] else "#7f7f7f"

plus_tracks  <- list()
minus_tracks <- list()

# 3. Load pre-averaged BigWig files
for(i in seq_along(timepoints)) {
  tp <- timepoints[i]
  
  p_avg_bw <- sprintf("Results/bw_average/%s_%s_plus_avg.bw", strain, tp)
  m_avg_bw <- sprintf("Results/bw_average/%s_%s_minus_avg.bw", strain, tp)
  
  plus_tracks[[i]] <- DataTrack(
    range = p_avg_bw, genome = "sacCer3", type = "histogram",
    name = sprintf("%s\n%s (+)", strain, tp),
    fill.histogram = track_color, col.histogram = track_color,
    ylim = c(0, y_height)
  )
  
  minus_tracks[[i]] <- DataTrack(
    range = m_avg_bw, genome = "sacCer3", type = "histogram",
    name = sprintf("%s\n%s (-)", strain, tp),
    fill.histogram = track_color, col.histogram = track_color,
    ylim = c(-y_height, 0)
  )
}

# 4. Assemble Tracks and Sizes
track_list <- c(plus_tracks, list(axis_track, gene_track), minus_tracks)

track_sizes <- c(
  rep(1.5, n_tp),  # Plus tracks
  0.8,             # Axis track
  2.0,             # Gene track
  rep(1.5, n_tp)   # Minus tracks
)

calculated_height <- max(plot_height, length(track_list) * 0.45)

# 5. Render Output
png(output_png, width = plot_width, height = calculated_height, units = "in", res = 600)

plotTracks(
  track_list,
  chromosome = chrom,
  from = start_pos,
  to = end_pos,
  background.title = "transparent",
  col.title = "#333333",
  col.axis = "#333333",
  fontface.title = 2,
  cex.title = 0.7,
  sizes = track_sizes
)

dev.off()
