# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/bed2STDbin_topGeneNTS.R
# ---------------------------------------------------------------
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript topGeneSTDbins.R <input_bed> <output_top_bed> <output_bins>")
}

bed_file <- args[1]
top_bed  <- args[2]  # Keep as string path (was as.numeric)
top_bin  <- args[3]

# 1. Read input
a <- fread(bed_file) # Removed quotes around bed_file
b <- copy(a)

# Filter by length
b <- b[(V3 - V2) >= 400, ]

# Adjust coordinates based on strand
b[V6 == "+", `:=`(V2 = V2 + 50, V3 = V3 - 200)]
b[V6 == "-", `:=`(V2 = V2 + 200, V3 = V3 - 50)]

# Select top 1000 genes by signal (column V5)
setorder(b, -V5)
num_genes <- min(1000, nrow(b))
bed <- b[1:num_genes, ]

# Save top BED file
setorder(bed, V1, V2)
fwrite(bed, top_bed, sep = "\t", col.names = FALSE)

# Rename standard BED columns
setnames(bed, c("V1", "V2", "V3", "V4", "V5", "V6"), c("chr", "start", "end", "gene", "tx", "strand"))

n_bins <- 101

# Expand data.table by replicating rows
res <- bed[rep(seq_len(nrow(bed)), each = n_bins)]

# Assign bin index sequence per gene
res[, bin_index := rep(seq_len(n_bins), times = nrow(bed))]

# Calculate feature width
res[, width_total := end - start]

# Calculate scaled coordinate boundaries
res[, `:=`(
  new_start = start + floor((bin_index - 1) * (width_total / n_bins)),
  new_end   = start + floor(bin_index * (width_total / n_bins)),
  bin       = ifelse(strand == "+", bin_index, n_bins - bin_index + 1)
)]

# Prevent start >= end issues
res[, new_end := pmax(new_start + 1, new_end)]
res[, w := new_end - new_start]

# Format and sort output
out <- res[, .(chr, start = new_start, end = new_end, gene, bin, strand, w)]
setorder(out, chr, start)

# Save bin result
fwrite(out, top_bin, sep = "\t", col.names = TRUE)

