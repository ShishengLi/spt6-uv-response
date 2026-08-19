# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/bed2bin_HeadBodyTail_genes.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1) 

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) stop("Expected 7 arguments: bed, head, tail, h_bw, t_bw, body_bins, out")

# Assign arguments from Snakemake
bed_file  <- args[1]
head_size <- as.numeric(args[2])
tail_size <- as.numeric(args[3])
h_bin_w   <- as.numeric(args[4])
t_bin_w   <- as.numeric(args[5])
body_bins <- as.numeric(args[6])
out_file  <- args[7]

# bed_file  <- "genome/Compiled_gene_range/bed_HeadBodyTail/gene_UpDown200.bed"
# head_size <- 200
# tail_size <- 200
# h_bin_w   <- 50
# t_bin_w   <- 50
# body_bins <- 5

bed <- fread(bed_file, header=FALSE, col.names=c("chr","start","end","feature","score","strand"))

setorder(bed, -score)
bed[, tx_tier := ceiling(3*.I/.N)]

# 1. Define Boundaries
n_head_bins <- floor(head_size / h_bin_w)
n_tail_bins <- floor(tail_size / t_bin_w)
total_bins  <- n_head_bins + body_bins + n_tail_bins

# 2. Expand and Index (Biological 5' to 3')
dt_exp <- bed[rep(seq_len(.N), each = total_bins)]
dt_exp[, local_idx := rep(seq_len(total_bins), nrow(bed))]
# bin is ALWAYS 1 at the 5' end and 'total_bins' at the 3' end
dt_exp[, bin := ifelse(strand == "+", local_idx, (total_bins - local_idx + 1))]

#3 define d_start and d_end
h <- dt_exp[bin <= n_head_bins]
h[, c("d_start", "d_end") := .((bin - 1) * h_bin_w, bin * h_bin_w - 1)]

b <- dt_exp[bin > n_head_bins & bin <= (n_head_bins + body_bins)]
b[, c("bi", "bw") := .(bin - n_head_bins, (end - start) - head_size - tail_size + 1)]
b[, c("d_start", "d_end") := .(head_size + round((bi - 1) * (bw / body_bins)), head_size + round(bi * (bw / body_bins)) - 1)]
b[, c("bi", "bw") := NULL]

t <- dt_exp[bin > n_head_bins + body_bins]
t[, c("ti", "flen") := .(bin - (n_head_bins + body_bins), end - start + 1)]
t[, c("d_start", "d_end") := .(flen - tail_size + (ti - 1) * t_bin_w, flen - tail_size + (ti * t_bin_w) - 1)]
t[, c("ti", "flen") := NULL] 

all <- rbind(h,b,t)

all[, `:=`(
  final_start = ifelse(strand == "+", as.integer(start + d_start), as.integer(end - d_end)),
  final_end   = ifelse(strand == "+", as.integer(start + d_end),   as.integer(end - d_start))
)]

all[, bin_w := final_end - final_start + 1]

# 4. Save (Output includes bin index and original strand)
output <- all[, .(chr, final_start, final_end, feature, bin = bin - 5, strand, bin_w, tx_tier)]
setnames(output, c("final_start", "final_end"), c("start", "end")) 
setorder(output, chr, start)
fwrite(output, out_file, sep="\t", col.names=TRUE)

