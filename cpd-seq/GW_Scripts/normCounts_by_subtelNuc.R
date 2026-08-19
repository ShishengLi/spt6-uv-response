# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/normCounts_by_subtelNuc.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1)

args <- commandArgs(trailingOnly=TRUE)
SAM          <- args[1]
BIN          <- args[2]
CPD_sites    <- args[3]
NONCPD_sites <- args[4]

dyad_score        <- as.integer(args[5])
bin_start    <- as.integer(args[6])
bin_end      <- as.integer(args[7])
norm         <- as.integer(args[8])
bkg_frac     <- as.numeric(args[9])
out_cpd      <- args[10] 
out_noncpd   <- args[11]

# SAM ="GW/bam2count/B_015.tsv"
# BIN <- "genome/Nucleosomes/bins/dyad_in_rX_UpDown90_bins"
# CPD_sites <- "genome/GW_CPDs.tsv"
# NONCPD_sites <- "genome/GW_nonCPDs.tsv"
# dyad_score   <- 1
# bin_start <- -20
# bin_end   <- 20
# norm <- 5
# bkg_frac <- 0.9
 
# Load data
sam     <- fread(SAM)
sam[, end := start]
bin     <- fread(BIN)[bin >= bin_start & bin <= bin_end & dyad_score >= dyad_score,]
cpds    <- fread(CPD_sites)
noncpds <- fread(NONCPD_sites)

cpds[, `:=`(start = as.integer(start), end = as.integer(end))]
noncpds[, `:=`(start = as.integer(start), end = as.integer(end))]

# Set keys for genomic interval overlapping
setkey(sam, chr, strand, start, end)
setkey(cpds, chr, strand, start, end)
setkey(noncpds, chr, strand, start, end)

CPD    <- foverlaps(cpds, sam, by.x = c("chr", "strand", "start", "end"), type = "any", nomatch = NA)
nonCPD <- foverlaps(noncpds, sam, by.x = c("chr", "strand", "start", "end"), type = "any", nomatch = NA)

# Free RAM
rm(cpds, noncpds, sam)
gc()           

# Clean up overlaps
CPD <- CPD[, .(chr, start = i.start, end = i.end, type, score, strand)]
setorder(CPD, chr, start)
CPD[is.na(score), score := 0]

nonCPD <- nonCPD[, .(chr, start = i.start, end = i.end, type, score, strand)]
setorder(nonCPD, chr, start)
nonCPD[is.na(score), score := 0]

# Map to nucleosome bins
setkey(CPD, chr, strand, start, end)
setkey(nonCPD, chr, strand, start, end)
setkey(bin, chr, strand, start, end)

CPD_bin    <- foverlaps(bin, CPD, by.x = c("chr", "strand", "start", "end"), type = "any", nomatch = NULL)
nonCPD_bin <- foverlaps(bin, nonCPD, by.x = c("chr", "strand", "start", "end"), type = "any", nomatch = NULL)

CPD_agg <- CPD_bin[, .(score = sum(as.numeric(score)), occ = .N), by = "bin"]
CPD_agg[, rel_score := score/occ]

nonCPD_agg <- nonCPD_bin[, .(score = sum(as.numeric(score)), occ = .N), by = "bin"]
nonCPD_agg[, rel_score := score/occ]

# Calculate background normalization factor 
all <- merge(CPD_agg, nonCPD_agg, by="bin", all=TRUE)

# Handle missing bins by substituting NA with 0 count data
all[is.na(rel_score.x), rel_score.x := 0]
all[is.na(rel_score.y), rel_score.y := 0]

all[, netCPD := (rel_score.x - (rel_score.y * bkg_frac))]

med_netCPD <- median(all$netCPD, na.rm = TRUE)
factor <- norm/med_netCPD

# Apply scaling factor
CPD_m <- CPD[, .(chr, start, raw_score = score, score = score*factor, strand)]
CPD_m <- CPD_m[raw_score > 0]
setorder(CPD_m, chr, start)

nonCPD_m <- nonCPD[, .(chr, start, raw_score = score, score = score*factor, strand)]
nonCPD_m <- nonCPD_m[raw_score > 0]
setorder(nonCPD_m, chr, start)

# Save outputs
fwrite(CPD_m, out_cpd, sep = "\t", col.names = TRUE)
fwrite(nonCPD_m, out_noncpd, sep = "\t", col.names = TRUE)


