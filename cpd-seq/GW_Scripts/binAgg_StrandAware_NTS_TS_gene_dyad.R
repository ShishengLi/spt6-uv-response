# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/binAgg_StrandAware_NTS_TS_gene_dyad.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)

#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)

# Since input.counts expanded to 2 files, they take up args[1] and args[2]
COUNT_CPD    <- args[1]
COUNT_NONCPD <- args[2]
CPD      <- args[3]
nonCPD   <- args[4]
FEAT     <- args[5]
DYAD     <- args[6]
bkg_frac <- as.numeric(args[7])
out_tx   <- args[8]
out_all  <- args[9]

# COUNT_CPD <- "GW/topNTSnormedCounts/A_185_CPD.tsv"
# COUNT_NONCPD <- "GW/topNTSnormedCounts/A_185_nonCPD.tsv"
# CPD   <- "genome/GW_CPDs.tsv"
# nonCPD <- "genome/GW_nonCPDs.tsv"
# FEAT <- "genome/Compiled_gene_range/bins/TSS_200up_600down_bins"
# DYAD <- "genome/Nucleosomes/dyad_gene_annotated.bed"

# --- 1. Load data tables ---
# Instead of one count file, we load the pre-split count datasets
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

cpd_bin    <- foverlaps(feat, cpd_c, by.x = c("chr", "start", "end"), type = "any", nomatch = NULL)
noncpd_bin <- foverlaps(feat, noncpd_c, by.x = c("chr", "start", "end"), type = "any", nomatch = NULL)

rm(cpd_c, noncpd_c) 
gc()           

cpd_bin[, strand_type := ifelse(strand == i.strand, "NTS", "TS")]
noncpd_bin[, strand_type := ifelse(strand == i.strand, "NTS", "TS")]

# --- 4. Process Tiers (tx) ---
cpd_agg <- cpd_bin[, .(score = sum(as.numeric(score)), occ = .N), by = c("bin", "strand_type", "tx_tier")]
cpd_agg[, rel_score := score/occ]

noncpd_agg <- noncpd_bin[, .(score = sum(as.numeric(score)), occ = .N), by = c("bin", "strand_type", "tx_tier")]
noncpd_agg[, rel_score := score/occ]

tx <- merge(cpd_agg, noncpd_agg, by = c("bin", "strand_type", "tx_tier"), all.x = TRUE)
tx <- tx[, .(bin, strand_type, tx_tier, rel_count = rel_score.x, rel_bkg = rel_score.y, netCPD = (rel_score.x - (rel_score.y * bkg_frac)))]

# --- 5. Nucleosome Dyad Intersections ---
dyad <- fread(DYAD)
setkey(dyad, chr, start, end)

h_dyad <- foverlaps(feat, dyad, by.x = c("chr", "start", "end"), type = "any", nomatch = NA)
h_dyad[, strand_type := ifelse(strand == i.strand, "NTS", "TS")]
h_dyad <- h_dyad[strand_type == "NTS",]

dyad_occ <- h_dyad[, .(dyad_occ = .N), by = c("bin", "strand_type", "tx_tier")]
dyad_occ <- dyad_occ[, .(bin, strand_type, tx_tier, rel_dyad_occ = dyad_occ/max(dyad_occ)*0.8)]

all_df <- merge(tx, dyad_occ, by = c("bin", "strand_type", "tx_tier"), all.x = TRUE)

all_bins <- CJ(bin = min(feat$bin):max(feat$bin), strand_type = c("NTS", "TS"), tx_tier = unique(feat$tx_tier))
tx_final <- merge(all_df, all_bins, by = c("bin", "strand_type", "tx_tier"), all.y = TRUE)
setorder(tx_final, strand_type, tx_tier, bin)

fwrite(tx_final, out_tx, sep = "\t", col.names = TRUE)

# --- 6. Process Combined (tx_tier-ignored) ---
cpd_com <- cpd_bin[, .(score = sum(as.numeric(score)), occ = .N), by = c("bin", "strand_type")]
cpd_com[, rel_score := score/occ]

noncpd_com <- noncpd_bin[, .(score = sum(as.numeric(score)), occ = .N), by = c("bin", "strand_type")]
noncpd_com[, rel_score := score/occ]

com <- merge(cpd_com, noncpd_com, by = c("bin", "strand_type"), all.x = TRUE)
com <- com[, .(bin, strand_type, rel_count = rel_score.x, rel_bkg = rel_score.y, netCPD = (rel_score.x - (rel_score.y * bkg_frac)))]

dyad_occ_com <- h_dyad[, .(dyad_occ = .N), by = c("bin", "strand_type")]
dyad_occ_com <- dyad_occ_com[, .(bin, strand_type, rel_dyad_occ = dyad_occ/max(dyad_occ)*0.8)]

all_com <- merge(com, dyad_occ_com, by = c("bin", "strand_type"), all.x = TRUE)

com_all_bins <- CJ(bin = min(feat$bin):max(feat$bin), strand_type = c("NTS", "TS"))
com_final    <- merge(all_com, com_all_bins, by = c("bin", "strand_type"), all.y = TRUE)
setorder(com_final, strand_type, bin)

fwrite(com_final, out_all, sep = "\t", col.names = TRUE)

