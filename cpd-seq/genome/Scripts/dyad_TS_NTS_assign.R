# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/dyad_TS_NTS_assign.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
library(data.table)

# 1. Load Data
gene <- fread("Compiled_gene_range/sigTSS_TTS_amend2_tx_PROseq.bed")
dyad  <- fread("Nucleosomes/dyad.bed")

# Rename for foverlaps compatibility
setnames(gene, c("V1","V2","V3","V4","V5","V6"), c("chr","start","end","gene","tx","strand"))

# 2. Prepare for Overlap
# Set keys for foverlaps (must be chr, start, end)
setkey(gene, chr, start, end)
setkey(dyad,  chr, start, end)

# 3. Find Overlaps (ignore.strand = TRUE equivalent)
hits <- foverlaps(dyad, gene, type = "any", nomatch = NULL)

# 4. Resolve Multi-hits
# Calculate TSS location and distance for each hit
hits[, tss_loc := ifelse(strand == "+", start, end)]
hits[, dist_to_tss := abs(i.end - tss_loc)]

# Sort: Higher tier first, then closest TSS. If a nucleosome is assigned to multiple genes, choose the significantly higher tx gene, then whose TSS is closer.
hits[, tx_tier := signif(log2(tx), 1)]

# Sort and keep best hit: Highest tier first, then closest TSS
# q = i.start/i.end (the dyad location)
setorder(hits, chr, i.start, -tx_tier, dist_to_tss)
best_hits <- hits[, .SD[1], by = .(chr, i.start, i.end)]

# 5. Output Generation
# Clean up columns to match your original output requirements
out_dt <- best_hits[, .(chr, start = i.start, end = i.end, dyad_score, sn_ratio, strand, gene, tx)]
out_dt <- out_dt[tx >= 0.01,]
setorder(out_dt, chr, start)
fwrite(out_dt, "Nucleosomes/dyad_gene_annotated.bed", sep="\t", col.names=TRUE)

# UpDown 90bp (Centered on the dyad)
out_dt[, `:=`(start = end - 90, end = end + 90)]
fwrite(out_dt, "Nucleosomes/dyad_gene_annotated_UpDown90.bed", sep="\t", col.names=TRUE)
