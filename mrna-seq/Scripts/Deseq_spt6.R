# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/Deseq_spt6.R
# ---------------------------------------------------------------
#Deseq_spt6.R
library(DESeq2)
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
META        <- args[1] 
COUNT       <- args[2] 
out_dir     <- args[3]
clean_names <- unlist(strsplit(args[4], ",")) 

# --- 1. Load Data & Validate ---
m <- read.csv(META, row.names = 1)
m[] <- lapply(m, factor)
m$strain    <- factor(m$strain, levels = c("WT", "spt6_hhh", "spt6_tsh2"))
m$timepoint <- factor(m$timepoint, levels = c("0h", "0.5h", "1h", "2h"))

c <- read.table(COUNT, sep="\t", header=TRUE, row.names=1)

# Ensure strictly matched sample ordering
c <- c[, order(names(c))]
m <- m[order(rownames(m)), ]
stopifnot(identical(colnames(c), rownames(m)))

# --- 2. Main DESeq2 Run (Wald Test) ---
dds <- DESeqDataSetFromMatrix(countData = c, colData = m, design = ~ strain + timepoint + strain:timepoint)

# Filtering low counts (>= 50 counts across >= 6 samples)
dds <- dds[rowSums(counts(dds) >= 50) >= 6, ] 
dds <- DESeq(dds)

# Create output directories safely
dir.create(file.path(out_dir, "Wald"), recursive = TRUE, showWarnings = FALSE)

# Save Normalized Counts
c_n <- as.data.table(counts(dds, normalized=TRUE), keep.rownames = "gene")
fwrite(c_n, file.path(out_dir, "normalized_counts.tsv"), sep="\t")

# --- 3. EXPLICIT COEFFICIENT MAPPING ---
coef_map <- c(
  "strain_spt6_hhh_vs_WT"         = "spt6_hhh_vs_WT_noUV",
  "strain_spt6_tsh2_vs_WT"        = "spt6_tsh2_vs_WT_noUV",
  "timepoint_0.5h_vs_0h"          = "WT_0.5h_vs_0h",
  "timepoint_1h_vs_0h"            = "WT_1h_vs_0h",
  "timepoint_2h_vs_0h"            = "WT_2h_vs_0h",
  "strainspt6_hhh.timepoint0.5h"  = "spt6_hhh_vs_WT_0.5h",
  "strainspt6_tsh2.timepoint0.5h" = "spt6_tsh2_vs_WT_0.5h",
  "strainspt6_hhh.timepoint1h"    = "spt6_hhh_vs_WT_1h",
  "strainspt6_tsh2.timepoint1h"   = "spt6_tsh2_vs_WT_1h",
  "strainspt6_hhh.timepoint2h"    = "spt6_hhh_vs_WT_2h",
  "strainspt6_tsh2.timepoint2h"   = "spt6_tsh2_vs_WT_2h"
)

# Verify coefficients exist in this run
missing_coefs <- setdiff(names(coef_map), resultsNames(dds))
if (length(missing_coefs) > 0) {
  stop(paste("Fatal: Missing expected coefficients in DESeq2 object:", paste(missing_coefs, collapse=", ")))
}

# Run extraction for mapped single coefficients
for (current_coef in names(coef_map)) {
  file_label <- coef_map[current_coef]
  res <- results(dds, name = current_coef)
  write.csv(as.data.frame(res), file.path(out_dir, "Wald", paste0(file_label, ".csv")))
}

# --- 4. COMPLEX CONTRASTS (Within-Strain Recovery) ---
complex_contrasts <- list(
  spt6_hhh_0.5h_vs_0h  = list(c("timepoint_0.5h_vs_0h", "strainspt6_hhh.timepoint0.5h")),
  spt6_hhh_1h_vs_0h    = list(c("timepoint_1h_vs_0h", "strainspt6_hhh.timepoint1h")),
  spt6_hhh_2h_vs_0h    = list(c("timepoint_2h_vs_0h", "strainspt6_hhh.timepoint2h")),
  spt6_tsh2_0.5h_vs_0h = list(c("timepoint_0.5h_vs_0h", "strainspt6_tsh2.timepoint0.5h")),
  spt6_tsh2_1h_vs_0h   = list(c("timepoint_1h_vs_0h", "strainspt6_tsh2.timepoint1h")),
  spt6_tsh2_2h_vs_0h   = list(c("timepoint_2h_vs_0h", "strainspt6_tsh2.timepoint2h"))
)

# Run extraction for complex list contrasts
for (n in names(complex_contrasts)) {
  res <- results(dds, contrast = complex_contrasts[[n]])
  write.csv(as.data.frame(res), file.path(out_dir, "Wald", paste0(n, ".csv")))
}

#end

