# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/plot_smooth_profile_gene_all_dyad.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(1)

args <- commandArgs(trailingOnly = TRUE)

in_0h    <- args[1]
in_05h  <- args[2]
in_1h    <- args[3]
in_3h    <- args[4]
genotype <- args[5]
tsv  <- args[6]
png  <- args[7]
png_nd <- args[8]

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
sm   <- as.numeric(args[20])

## in_0h   <- "GW/normCPDs_byTopGeneNTS_gene_dyad_all/gene_UpDown200/A_185.tsv"
## in_05h <- "GW/normCPDs_byTopGeneNTS_gene_dyad_all/gene_UpDown200/A_186.tsv"
## in_1h   <- "GW/normCPDs_byTopGeneNTS_gene_dyad_all/gene_UpDown200/A_187.tsv"
## in_3h   <- "GW/normCPDs_byTopGeneNTS_gene_dyad_all/gene_UpDown200/A_188.tsv"
## bkg   <- 0.5
## genotype <- "rad16_rad26"
## sm   <- 5
message("Reading input files ...")
dt0  <- fread(in_0h)
dt05 <- fread(in_05h)
dt1  <- fread(in_1h)
dt3  <- fread(in_3h)

dt0 <- dt0[, .(bin, strand_type, netCPD, rel_dyad_occ = rel_dyad_occ * 3)]
dt05 <- dt05[, .(bin, strand_type, netCPD)]
dt1 <- dt1[, .(bin, strand_type, netCPD)]
dt3 <- dt3[, .(bin, strand_type, netCPD)]

setnames(dt0,  c("netCPD", "rel_dyad_occ"), c("s_0h", "dyad"))
setnames(dt05, "netCPD", "s_05h")
setnames(dt1,  "netCPD", "s_1h")
setnames(dt3,  "netCPD", "s_3h")

message("Merging by bin + strand_type ...")
profile <- Reduce(
  function(x, y) merge(x, y, by = c("bin", "strand_type"), all = TRUE),
  list(dt0, dt05, dt1, dt3)
)

setorder(profile, strand_type, bin)

# --- Smoothing ---
raw_cols    <- c("s_0h", "s_05h", "s_1h", "s_3h")
smooth_cols <- c("s0_s", "s05_s", "s1_s", "s3_s")

profile[, (smooth_cols) := lapply(.SD, frollmean, n = sm, align = "center", na.rm = TRUE), 
        by = strand_type, .SDcols = raw_cols]

fwrite(profile, tsv, sep = "\t")

profile_m <- melt(
  profile,
  id.vars = c("bin", "strand_type", "dyad"),
  measure.vars = list(raw = raw_cols, smooth = smooth_cols),
  variable.name = "timepoint_id"
)

profile_m[, timepoint := factor(timepoint_id, levels = 1:4, labels = c("0h", "0.5h", "1h", "3h"))]

# Define the universal color mapping
timepoint_colors <- c(
  "0h"   = "#CC79A7", # Reddish Purple
  "0.5h" = "#D55E00", # Vermillion (Red-Orange)
  "1h"   = "#56B4E9", # Sky Blue
  "3h"   = "#009E73"  # Bluish Green
)


#Plotting ---
message("Making plot ...")

#with dyad
p <- ggplot(profile_m, aes(x = bin, color = timepoint, group = timepoint)) +
  
  # 1. THEME FIRST (Establishes background and minor grids safely at the bottom)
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
  
  # 2. BACKGROUND GEOMS (Dyad tracking for the "0h" timepoint)
  # FIX: Swapped to subset() for universal data frame / tibble safety
  geom_area(data = subset(profile_m, timepoint == "0h"), 
            aes(x = bin, y = dyad), 
            fill = "gray90", alpha = 0.5, inherit.aes = FALSE) +
  
  geom_line(data = subset(profile_m, timepoint == "0h"), 
            aes(x = bin, y = dyad), 
            color = "gray80", linewidth = 0.5, inherit.aes = FALSE) +
            
  # Vertical markers (TSS/TES)
  geom_vline(xintercept = c(v_L1, v_L2), linetype = "dashed", color = "gray40", linewidth = 0.7) +
  
  # 3. FOREGROUND DATA LAYERS (Sits cleanly on top of the gridlines)
  # Raw data background
  geom_point(aes(y = raw), alpha = 0.1, size = 0.2) +
  
  # Smoothed trend line
  geom_line(data = subset(profile_m, !is.na(smooth)), aes(y = smooth), linewidth = 0.8) + 
  
  # 4. SCALES & FACETING
  scale_y_continuous(
    limits = c(y_start, y_end), # Forces the axis to span exactly to y_end
    breaks = seq(y_start, y_end, by = 1), 
    minor_breaks = seq(y_start, y_end, by = 0.5),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  scale_x_continuous(
    limits = c(x_start, x_end), # Forces the axis to span exactly to x_end
    breaks = seq(x_start, x_end, by = 200), 
    minor_breaks = seq(x_start, x_end, by = 100),
    guide = guide_axis(minor.ticks = TRUE) # FIX: Added minor ticks back to axis line
  ) +
  
  scale_color_manual(values = timepoint_colors) +
  facet_grid(strand_type ~ ., switch = NULL) +
  labs(
    title = title,
    subtitle = paste0(genotype, " (", sm, "-nt smoothing)"),
    x = x_label, y = y_label, color = "Timepoint"
  )

ggsave(png, p, width = p_width, height = p_height, dpi = 600)




#without dyad
p_nd <- ggplot(profile_m, aes(x = bin, color = timepoint, group = timepoint)) +
  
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
    
    panel.spacing = unit(0.6, "lines") # Keeps perfect panel breathing room
  ) +
  
  # 2. REFERENCE LINES
  # Vertical markers (TSS/TES)
  geom_vline(xintercept = c(v_L1, v_L2), linetype = "dashed", color = "gray40", linewidth = 0.7) +
  
  # 3. FOREGROUND DATA LAYERS (Sit cleanly on top of the gridlines)
  # Raw data background (highly transparent)
  geom_point(aes(y = raw), alpha = 0.1, size = 0.2) +
  
  # Smoothed trend line (thicker, continuous, and universally safe syntax)
  geom_line(data = subset(profile_m, !is.na(smooth)), aes(y = smooth), linewidth = 0.8) + 
  
  # 4. SCALES, FACETS, & LABELS
  scale_y_continuous(
    limits = c(y_start, y_end), # Forces the axis to span exactly to y_end
    breaks = seq(y_start, y_end, by = 1), 
    minor_breaks = seq(y_start, y_end, by = 0.5),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  scale_x_continuous(
    limits = c(x_start, x_end), # Forces the axis to span exactly to x_end
    breaks = seq(x_start, x_end, by = 200), 
    minor_breaks = seq(x_start, x_end, by = 100),
    guide = guide_axis(minor.ticks = TRUE) # FIX: Restored minor ticks to the x-axis line
  ) +
  
  scale_color_manual(values = timepoint_colors) +
  facet_grid(strand_type ~ ., switch = NULL) +
  labs(
    title = title,
    subtitle = paste0(genotype, " (", sm, "-nt smoothing)"),
    x = x_label, y = y_label, color = "Timepoint"
  )

ggsave(png_nd, p_nd, width = p_width, height = p_height, dpi = 600)


#end
