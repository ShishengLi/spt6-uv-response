# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/binAgg_StrandAware_NTS_TS_subtelNuc.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)

# 1. Setup paths
COUNT_CPD    <- args[1]
COUNT_NONCPD <- args[2]
CPD      <- args[3]
nonCPD   <- args[4]
FEAT     <- args[5]
out_paths <- args[6:11]    # Thresholds 0-5
bkg_frac  <- as.numeric(args[12])

# COUNT  <- "GW/rXnucNormedCounts/A_185.tsv"
# CPD    <- "genome/GW_CPDs.tsv"
# NONCPD <- "genome/GW_nonCPDs.tsv"
# FEAT   <- "genome/Nucleosomes/bins/dyad_in_rX_UpDown90_bins"

# --- 1. Load data tables ---
cpd_count    <- fread(COUNT_CPD)
noncpd_count <- fread(COUNT_NONCPD)

cpd    <- fread(CPD)
noncpd <- fread(nonCPD) 
feat   <- fread(FEAT)

# --- 2. merge with CPD and nonCPD sites ---
cpd_c <- merge(cpd, cpd_count, by = c("chr", "start", "strand"), all.x = TRUE)
cpd_c <- cpd_c[, .(chr, start, end = start, score, strand)]
cpd_c[is.na(score), score := 0]

noncpd_c <- merge(noncpd, noncpd_count, by = c("chr", "start", "strand"), all.x = TRUE)
noncpd_c <- noncpd_c[, .(chr, start, end = start, score, strand)]
noncpd_c[is.na(score), score := 0]

# CRITICAL: Free RAM from initial raw loads
rm(cpd, noncpd, cpd_count, noncpd_count) 
gc()     

# --- 3. Bin-aggregation ---
setkey(feat, chr, start, end)
setkey(cpd_c, chr, start, end)
setkey(noncpd_c, chr, start, end)

cpd_bin <- foverlaps(feat, cpd_c, by.x = c("chr", "start", "end"), nomatch = NULL)
non_bin <- foverlaps(feat, noncpd_c, by.x = c("chr", "start", "end"), nomatch = NULL)

rm(cpd_c, noncpd_c)
gc()

# Define strand awareness (Assumes feat has i.strand)
# Note: Ensure cpd_bin is a data.table before this
setDT(cpd_bin); setDT(non_bin)
cpd_bin[, strand_type := ifelse(strand == i.strand, "NTS", "TS")]
non_bin[, strand_type := ifelse(strand == i.strand, "NTS", "TS")]

# 4. Refined Helper Function
process_and_save <- function(c_dt, n_dt, out) {
  # Ensure inputs are treated as data.tables
  setDT(c_dt); setDT(n_dt)
  
  agg_c <- c_dt[, list(score = sum(as.numeric(score)), occ = .N), by = list(bin, strand_type)]
  agg_n <- n_dt[, list(score = sum(as.numeric(score)), occ = .N), by = list(bin, strand_type)]
  
  res <- merge(agg_c, agg_n, by = c("bin", "strand_type"), all = TRUE)
  res[, rel_c := score.x/occ.x]
  res[, rel_n := score.y/occ.y]
  res[is.na(rel_c), rel_c := 0]
  res[is.na(rel_n), rel_n := 0]
  res[, netCPD := rel_c - (rel_n * bkg_frac)]
  setorder(res, strand_type, bin)
  fwrite(res, out, sep = "\t")
}

# 5. Execution Loops
for (i in 0:5) {
  process_and_save(cpd_bin[dyad_score >= i], non_bin[dyad_score >= i], out_paths[i+1])
}

#end
