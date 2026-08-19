# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/binAgg_StrandAware_NTS_TS_nuc.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)

COUNT_CPD    <- args[1]
COUNT_NONCPD <- args[2]
CPD      <- args[3]
nonCPD   <- args[4]
FEAT     <- args[5]

out_paths <- list(
  main      = args[6:10],    # Thresholds 1-5
  all_stats = args[11:15],  # Thresholds 1-5 (all combined)
  tiers     = args[16:18],  # Top, Mid, Bottom
  tiers_all = args[19:21]
)

signal_noise_ratio <- as.numeric(args[22])
bkg_frac <- as.numeric(args[23])

# COUNT <- "GW/rXnucNormedCounts/A_185.tsv"
# CPD    <- "genome/GW_CPDs.tsv"
# NONCPD <- "genome/GW_nonCPDs.tsv"
# FEAT   <- "genome/Nucleosomes/bins/dyad_gene_annotated_UpDown90_bins"
# signal_noise_ratio <- 1.2

# --- 1. Load data tables ---
cpd_count    <- fread(COUNT_CPD)
noncpd_count <- fread(COUNT_NONCPD)

cpd    <- fread(CPD)
noncpd <- fread(nonCPD) 
feat   <- fread(FEAT)
feat <- feat[sn_ratio >= signal_noise_ratio,]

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
process_and_save <- function(c_dt, n_dt, out_main, out_all) {
  if(is.null(out_main) || is.na(out_main) || nrow(c_dt) == 0) return(NULL)
  
  # Ensure inputs are treated as data.tables
  setDT(c_dt); setDT(n_dt)
  
  # A. Aggregation by tx_tier (if tx_tier exists)
  group_cols <- if("tx_tier" %in% names(c_dt)) c("bin", "strand_type", "tx_tier") else c("bin", "strand_type")
  
  # Use list() instead of .() to solve the "could not find function" error
  agg_c <- c_dt[, list(score = sum(as.numeric(score)), occ = .N), by = group_cols]
  agg_n <- n_dt[, list(score = sum(as.numeric(score)), occ = .N), by = group_cols]
  
  res <- merge(agg_c, agg_n, by = group_cols, all = TRUE)
  res[, rel_c := score.x/occ.x]
  res[, rel_n := score.y/occ.y]
  res[is.na(rel_c), rel_c := 0]; res[is.na(rel_n), rel_n := 0]
  res[, netCPD := rel_c - (rel_n * bkg_frac)]
  
  fwrite(res, out_main, sep = "\t")
  
  # B. Combined Stats (ignore tiers)
  agg_c_all <- c_dt[, list(score = sum(as.numeric(score)), occ = .N), by = list(bin, strand_type)]
  agg_n_all <- n_dt[, list(score = sum(as.numeric(score)), occ = .N), by = list(bin, strand_type)]
  
  res_all <- merge(agg_c_all, agg_n_all, by = c("bin", "strand_type"), all = TRUE)
  res_all[, rel_c := score.x/occ.x]
  res_all[, rel_n := score.y/occ.y]
  res_all[is.na(rel_c), rel_c := 0]; res_all[is.na(rel_n), rel_n := 0]
  res_all[, netCPD := rel_c - (rel_n * bkg_frac)]
  
  fwrite(res_all, out_all, sep = "\t")
}

# 5. Execution Loops
for (i in 5:9) {
  process_and_save(cpd_bin[dyad_score >= i], non_bin[dyad_score >= i], 
                   out_paths$main[i-4], out_paths$all_stats[i-4])
}

# Tiers
thresholds <- quantile(feat$dyad_score, probs = c(0, 0.333, 0.667, 1))
thresholds
#   0% 33.3% 66.7%  100% 
# 0.60  3.02  4.74 37.60 

for (j in 1:3) {
  sub_c <- cpd_bin[dyad_score > thresholds[j] & dyad_score <= thresholds[j+1]]
  sub_n <- non_bin[dyad_score > thresholds[j] & dyad_score <= thresholds[j+1]]
  process_and_save(sub_c, sub_n, out_paths$tiers[j], out_paths$tiers_all[j])
}

#end
