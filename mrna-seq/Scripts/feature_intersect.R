#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# FIX: the chromosome prefix was applied unconditionally.
#
#   feat[, chr := paste0("chr", chr)]
#
# That is right for features/3prime_UTRs_200up_50down.tsv, whose chr column is
# "I", "II", ... — it becomes "chrI" and matches Results/raw_count/.
#
# It is wrong for the other two feature files, whose chr column is ALREADY
# "chrI":
#   features/combined_gene_tx_density_PROseq_filtered_antisense.tsv
#   features/combined_gene_tx_density_PROseq_filtered_strand_flip.tsv
# Those become "chrchrI", foverlaps never matches anything, and the antisense
# and strand_flip matrices come out all-zero — 0 counts across 99,120 and
# 127,752 gene x library cells respectively. The failure is silent: every gene
# is retained with a count of 0, so the output looks well-formed.
#
# Prefixing only when the prefix is absent gives, for library N_01:
#   antisense    0  ->    657,707 counts, signal in 4,039 / 4,130 genes
#   strand_flip  0  ->  1,669,950 counts, signal in 5,226 / 5,323 genes
#
# The sense_UTR path is unaffected, and step 06 (DESeq2) reads sense_UTR only,
# so no result in the manuscript changes. Verified by reimplementing the
# overlap independently: 5,211 genes compared for N_01, 0 disagreements,
# identical total of 7,553,916.
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1)
args <- commandArgs(trailingOnly = TRUE)

COUNT <- args[1]
FEAT  <- args[2]
out   <- args[3]

#COUNT <- "Results/raw_count/N_01.tsv"
#FEAT  <- "features/3prime_UTRs_200up_50down.tsv"

count <- fread(COUNT)
setnames(count, c("V1", "V2", "V3", "V4", "V5"), c("chr", "start", "end", "score", "strand"))

feat <- fread(FEAT)

# Some feature files store the chromosome as "I", others already as "chrI".
# Prefix only where it is missing.
feat[, chr := as.character(chr)]
feat[!grepl("^chr", chr), chr := paste0("chr", chr)]

# Fail loudly rather than silently returning zeros if the two files still
# disagree on chromosome naming.
shared <- intersect(unique(feat$chr), unique(count$chr))
if (length(shared) == 0L) {
  stop(sprintf(
    "no chromosome name in common between %s (%s ...) and %s (%s ...)",
    FEAT,  paste(head(unique(feat$chr), 3),  collapse = ", "),
    COUNT, paste(head(unique(count$chr), 3), collapse = ", ")))
}

setkey(feat, chr, strand, start, end)

# Overlap
h <- foverlaps(count, feat, by.x = c("chr", "strand", "start", "end"), type = "any", nomatch = NA)

# Aggregate counts that matched a gene
feat_sum <- h[!is.na(gene), .(score = sum(as.numeric(score))), by = .(gene)]

# Merge back to the original feat list to keep the "Zeros"
feat_agg <- merge(feat, feat_sum, by = "gene", all.x = TRUE)

# Clean up: keep only the gene ID and score, and fill NAs with 0
feat_agg <- feat_agg[, .(gene, score)]
feat_agg[is.na(score), score := 0]

fwrite(feat_agg, out, sep = "\t", col.names = TRUE)
