# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/plot_smooth_frac_rem_gene_tx3_dyad.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(1)

args <- commandArgs(trailingOnly = TRUE)

in_0h  <- args[1]
in_05h <- args[2]
in_1h  <- args[3]
in_3h  <- args[4]
tsv    <- args[5]
png    <- args[6]
png_nd <- args[7]

genotype <- args[8]
title    <- args[9]
x_label  <- args[10]
y_label  <- args[11]
x_start  <- as.numeric(args[12])
x_end    <- as.numeric(args[13])
y_start  <- as.numeric(args[14])
y_end    <- as.numeric(args[15])
v_L1     <- as.numeric(args[16])
v_L2     <- as.numeric(args[17])
p_width  <- as.numeric(args[18])
p_height <- as.numeric(args[19])
sm       <- as.numeric(args[20])

## in_0h  <- "GW/topNTS_NormedCounts_Bins/gene_tx3_dyad/TSS_200up_600down/A_185.tsv"
## in_05h <- "GW/topNTS_NormedCounts_Bins/gene_tx3_dyad/TSS_200up_600down/A_186.tsv"
## in_1h  <- "GW/topNTS_NormedCounts_Bins/gene_tx3_dyad/TSS_200up_600down/A_187.tsv"
## in_3h  <- "GW/topNTS_NormedCounts_Bins/gene_tx3_dyad/TSS_200up_600down/A_188.tsv"
## sm   <- 10
message("Reading input files ...")
dt0  <- fread(in_0h)
dt05 <- fread(in_05h)
dt1  <- fread(in_1h)
dt3  <- fread(in_3h)

dt0 <- dt0[, .(bin, strand_type, tx_tier, rel_dyad_occ, netCPD)]
dt05 <- dt05[, .(bin, strand_type, tx_tier, netCPD)]
dt1 <- dt1[, .(bin, strand_type, tx_tier, netCPD)]
dt3 <- dt3[, .(bin, strand_type, tx_tier, netCPD)]

setnames(dt0,  c("netCPD", "rel_dyad_occ"), c("s_0h", "dyad"))
setnames(dt05, "netCPD", "s_05h")
setnames(dt1,  "netCPD", "s_1h")
setnames(dt3,  "netCPD", "s_3h")

message("Merging by bin + strand_type_class ...")
profile <- Reduce(
  function(x, y) merge(x, y, by = c("bin", "strand_type", "tx_tier"), all = TRUE),
  list(dt0, dt05, dt1, dt3)
)

#convert the tx_tier column to a factor with explicit levels
profile[, tx_tier := factor(tx_tier, 
                            levels = c(1, 2, 3), 
                            labels = c("High_transcription", "Intermediate_transcription", "Low_transcription"))]

frac <- profile[, .(
  bin, 
  strand_type,
  tx_tier,
  dyad = dyad/1.7,
  r_05h = ifelse(s_0h > 0, s_05h/s_0h, NA_real_), 
  r_1h   = ifelse(s_0h > 0, s_1h/s_0h,   NA_real_), 
  r_3h   = ifelse(s_0h > 0, s_3h/s_0h,   NA_real_)
)]

setorder(frac, strand_type, tx_tier, bin)

# FIX 2: Group smoothing by both strand and tier
smooth_cols <- c("r05_s", "r1_s", "r3_s")
frac[, (smooth_cols) := lapply(.SD, frollmean, n = sm, align = "center", na.rm = TRUE), 
     by = .(strand_type, tx_tier), 
     .SDcols = c("r_05h", "r_1h", "r_3h")]

fwrite(frac, tsv, sep = "\t")

# FIX 3: Multi-column melt uses index levels
frac_m <- melt(
  frac,
  id.vars = c("bin", "tx_tier", "strand_type", "dyad"),
  measure.vars = list(
    raw    = c("r_05h", "r_1h", "r_3h"),
    smooth = smooth_cols
  ),
  variable.name = "timepoint_id"
)

# Label based on levels 1, 2, 3 (since we melted list-columns)
frac_m[, timepoint := factor(timepoint_id, levels = 1:3, labels = c("0.5h", "1h", "3h"))]

# Define the universal color mapping
timepoint_colors <- c(
  "0.5h" = "#D55E00", # Vermillion (Red-Orange)
  "1h"   = "#56B4E9", # Sky Blue
  "3h"   = "#009E73"  # Bluish Green
)

# ---- Plotting ----
message("Making plot ...")

#with dyad
p <- ggplot(frac_m, aes(x = bin, color = timepoint, group = timepoint)) +
  
  # 1. THEME FIRST (Draws canvas elements at the very bottom layer)
  theme_bw() + 
  theme(
    legend.position = "bottom", 
    strip.text = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    axis.text.y = element_text(size = 16, color = "black"), 
    axis.text.x = element_text(size = 16, color = "black"),
    legend.title = element_text(size = 16, face = "bold"), 
    legend.text = element_text(size = 16),   
    # Enable the minor x-gridlines cleanly; keep y-gridlines clean
    panel.grid.minor.x = element_line(),
    panel.grid.minor.y = element_line(), 
    
    panel.spacing = unit(0.6, "lines") # Maintains perfect panel breathing room
  ) +
  
  # 2. BACKGROUND GEOMS (Dyad tracking for the 0.5h timepoint)
  # FIX: Replaced bracket filtering with subset() for data framework security
  geom_area(data = subset(frac_m, timepoint == "0.5h"), 
            aes(x = bin, y = dyad), 
            fill = "gray90", alpha = 0.5, inherit.aes = FALSE) +
  
  geom_line(data = subset(frac_m, timepoint == "0.5h"), 
            aes(x = bin, y = dyad), 
            color = "gray80", linewidth = 0.5, inherit.aes = FALSE) +
            
  # 3. REFERENCE LINES (Tucked cleanly behind your main trend lines)
  # Reference line at y=1 (Baseline) 
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "red", linewidth = 0.5) +
  # Vertical markers (TSS/TES)
  geom_vline(xintercept = c(v_L1, v_L2), linetype = "dashed", color = "gray40", linewidth = 0.6) +
  
  # 4. FOREGROUND DATA LAYERS (Sit cleanly on top of backgrounds and grids)
  # Raw data: "Cloud" effect
  geom_point(aes(y = raw), alpha = 0.1, size = 0.2) +
  
  # Smoothed data: Strong trend lines
  geom_line(aes(y = smooth), linewidth = 0.8, linejoin = "round") + 
  
  # 5. SCALES & FACETS
  scale_y_continuous(
    limits = c(y_start, y_end), # Forces the axis to span exactly to y_end
    breaks = seq(y_start, y_end, by = 0.2), 
    minor_breaks = seq(y_start, y_end, by = 0.1),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  
  # FIX: Added scale block to explicitly structure your minor intervals and ticks
  scale_x_continuous(
    limits = c(x_start, x_end), # Forces the axis to span exactly to x_end
    breaks = seq(x_start, x_end, by = 200), 
    minor_breaks = seq(x_start, x_end, by = 100),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  
  scale_color_manual(values = timepoint_colors) +
  facet_grid(strand_type ~ tx_tier, scales = "fixed") +  
  
  labs(
    title = title,
    subtitle = paste0(genotype, " (", sm, "-nt smoothing)"),
    x = x_label, 
    y = y_label, 
    color = "Timepoint"
  )

ggsave(png, p, width = p_width, height = p_height, dpi = 600)



#without dyad
p_nd <- ggplot(frac_m, aes(x = bin, color = timepoint, group = timepoint)) +
  
  # 1. THEME FIRST (Draws canvas background elements at the very bottom layer)
  theme_bw() + 
  theme(
    legend.position = "bottom", 
    strip.text = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    axis.text.y = element_text(size = 16, color = "black"), 
    axis.text.x = element_text(size = 16, color = "black"),
    legend.title = element_text(size = 16, face = "bold"), 
    legend.text = element_text(size = 16),   
    # Enable the minor x-gridlines cleanly; keep y-gridlines clean
    panel.grid.minor.x = element_line(),
    panel.grid.minor.y = element_line(),
    
    panel.spacing = unit(0.6, "lines") # Keeps perfect panel breathing room
  ) +
  
  # 2. REFERENCE LINES
  # Reference line at y=1 (Baseline) 
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "red", linewidth = 0.5) +
  # Vertical markers (TSS/TES)
  geom_vline(xintercept = c(v_L1, v_L2), linetype = "dashed", color = "gray40", linewidth = 0.6) +
  
  # 3. FOREGROUND DATA LAYERS (Sit crisply on top of the gridlines)
  # 1. Raw data: "Cloud" effect
  geom_point(aes(y = raw), alpha = 0.1, size = 0.2) +
  
  # 2. Smoothed data: Strong trend lines
  geom_line(aes(y = smooth), linewidth = 0.8, linejoin = "round") + 
  
  # 4. SCALES & FACETS
  scale_y_continuous(
    limits = c(y_start, y_end), # Forces the axis to span exactly to y_end
    breaks = seq(y_start, y_end, by = 0.2), 
    minor_breaks = seq(y_start, y_end, by = 0.1),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  
  # FIX: Restored custom x-scale to establish minor grid intervals and ticks across your grid columns
  scale_x_continuous(
    limits = c(x_start, x_end), # Forces the axis to span exactly to x_end
    breaks = seq(x_start, x_end, by = 200), 
    minor_breaks = seq(x_start, x_end, by = 100),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  
  scale_color_manual(values = timepoint_colors) +
  facet_grid(strand_type ~ tx_tier, scales = "fixed") +  
  
  labs(
    title = title,
    subtitle = paste0(genotype, " (", sm, "-nt smoothing)"),
    x = x_label, 
    y = y_label, 
    color = "Timepoint"
  )

ggsave(png_nd, p_nd, width = p_width, height = p_height, dpi = 600)
#end
