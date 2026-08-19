# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/plot_noSmooth_frac_rem_gene_tx3.R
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
out_tsv  <- args[6]
out_png  <- args[7]

title    <- args[8]
x_label  <- args[9]
y_label  <- args[10]
x_start  <- as.numeric(args[11])
x_end    <- as.numeric(args[12])
y_start  <- as.numeric(args[13])
y_end    <- as.numeric(args[14])
v_L1     <- as.numeric(args[15])
v_L2     <- as.numeric(args[16])
p_width  <- as.numeric(args[17])
p_height <- as.numeric(args[18])

## in_0h   <- "GW/normCPDs_byTopGeneNTS_gene_tx3/gene_UpDown200/A_185.tsv"
## in_05h <- "GW/normCPDs_byTopGeneNTS_gene_tx3/gene_UpDown200/A_186.tsv"
## in_1h   <- "GW/normCPDs_byTopGeneNTS_gene_tx3/gene_UpDown200/A_187.tsv"
## in_3h   <- "GW/normCPDs_byTopGeneNTS_gene_tx3/gene_UpDown200/A_188.tsv"
## genotype <- "rad16_rad26"

message("Reading input files ...")
dt0  <- fread(in_0h)
dt05 <- fread(in_05h)
dt1  <- fread(in_1h)
dt3  <- fread(in_3h)

dt0 <- dt0[, .(bin, strand_type, tx_tier, netCPD)]
dt05 <- dt05[, .(bin, strand_type, tx_tier, netCPD)]
dt1 <- dt1[, .(bin, strand_type, tx_tier, netCPD)]
dt3 <- dt3[, .(bin, strand_type, tx_tier, netCPD)]

setnames(dt0,  "netCPD", "s_0h")
setnames(dt05, "netCPD", "s_05h")
setnames(dt1,  "netCPD", "s_1h")
setnames(dt3,  "netCPD", "s_3h")

message("Merging by bin + strand_type_class ...")
profile <- Reduce(
  function(x, y) merge(x, y, by = c("bin", "strand_type", "tx_tier"), all = TRUE),
  list(dt0, dt05, dt1, dt3))

#convert the tx_tier column to a factor with explicit levels
profile[, tx_tier := factor(tx_tier, 
                            levels = c(1, 2, 3), 
                            labels = c("High_transcription", "Intermediate_transcription", "Low_transcription"))]

frac <- profile[, .(
  bin, 
  strand_type,
  tx_tier,
  r_05h = ifelse(s_0h > 0, s_05h/s_0h, NA_real_), 
  r_1h   = ifelse(s_0h > 0, s_1h/s_0h,   NA_real_), 
  r_3h   = ifelse(s_0h > 0, s_3h/s_0h,   NA_real_)
)]

setorder(frac, strand_type, tx_tier, bin)
fwrite(frac, out_tsv, sep = "\t")

# ---- Plot ----
message("Making plot ...")

m <- melt(
  frac,
  id.vars = c("bin", "strand_type", "tx_tier"),
  measure.vars = c("r_05h", "r_1h", "r_3h"),
  variable.name = "timepoint_id",
  value.name = "raw"
)

m[, timepoint := factor(timepoint_id, 
                        levels = c("r_05h", "r_1h", "r_3h"), 
                        labels = c("0.5h", "1h", "3h"))]

# Define the universal color mapping
timepoint_colors <- c(
  "0.5h" = "#D55E00", # Vermillion (Red-Orange)
  "1h"   = "#56B4E9", # Sky Blue
  "3h"   = "#009E73"  # Bluish Green
)


# 4. Final Plotting logic
p <- ggplot(m, aes(x = bin, y = raw, color = timepoint, group = timepoint)) +
  
  # 1. THEME FIRST (Establishes background panel canvas at the very bottom layer)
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
  
  # 2. REFERENCE LINES (Tucked cleanly behind your data lines)
  # Reference line at baseline (safely handles NAs)
  geom_hline(yintercept = 0, linetype = "solid", color = "black", alpha = 0) +
  # Reference line at y=1
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "red", alpha = 0.5) + 
  # Vertical markers (TSS/TES)
  geom_vline(xintercept = c(v_L1, v_L2), linetype = "dashed", color = "gray40", linewidth = 0.8) +
  
  # 3. FOREGROUND DATA LAYERS (Lines FIRST, then Points cleanly on top)
  geom_line(alpha = 0.6, linewidth = 1) + 
  geom_point(alpha = 0.4, size = 1.5) +
  
  # 4. SCALES & FACETS
  scale_y_continuous(
    limits = c(y_start, y_end), # Forces the axis to span exactly to y_end
    breaks = seq(y_start, y_end, by = 0.2), 
    minor_breaks = seq(y_start, y_end, by = 0.1),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  
  # Restored custom x-scale to dictate minor grid intervals and ticks
  scale_x_continuous(
    limits = c(x_start, x_end), # Forces the axis to span exactly to x_end
    breaks = seq(x_start, x_end, by = 4), 
    minor_breaks = seq(x_start, x_end, by = 2),
    guide = guide_axis(minor.ticks = TRUE)
  ) +
  
  scale_color_manual(values = timepoint_colors) +
  
  # Rows = strand (NTS/TS), Columns = tiers (e.g., High/Med/Low Expression)
  facet_grid(strand_type ~ tx_tier) +    
  
  labs(
    title = title,
    subtitle = genotype,
    x = x_label,
    y = y_label,
    color = "Timepoint"
  )

ggsave(out_png, p, width = p_width, height = p_height, dpi = 600)
#end
