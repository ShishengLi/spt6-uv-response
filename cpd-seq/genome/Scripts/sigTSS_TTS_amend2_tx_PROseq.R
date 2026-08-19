# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/sigTSS_TTS_amend2_tx_PROseq.R
# ---------------------------------------------------------------
#sigTSS_TTS_amend2_tx_PROseq.R
suppressPackageStartupMessages({
  library(BRGenomics)
  library(rtracklayer)
  library(data.table)
})

# --- 1. LOAD DATA ---
# Load your PRO-seq signal (Nascent RNA)
plus_raw  <- import("Refs/GSE76142_PRO_seq/GSM1974989_5410_7157_22677_HFJG2BGXX_cerevisiae_WT_COMBINED_mRNA_CGATGT_R1_cerevisiae_plus_3PendsspikeNormed_plus.bw")
minus_raw <- import("Refs/GSE76142_PRO_seq/GSM1974989_5410_7157_22677_HFJG2BGXX_cerevisiae_WT_COMBINED_mRNA_CGATGT_R1_cerevisiae_minus_3PendsspikeNormed_minus.bw")

plus_raw  <- plus_raw[!(seqnames(plus_raw) %in% "chrmt")]
minus_raw <- minus_raw[!(seqnames(minus_raw) %in% "chrmt")]
score(minus_raw) <- abs(score(minus_raw))

com <- fread("Compiled_gene_range/sigTSS_TTS_amend2.bed")

setnames(com, c("seqnames", "start", "end", "gene_id", "ypd_total", "strand"))

# --- 2. PREPARE FORMATS ---
# Convert WIG to Base-pair Resolution GRanges (BRG)
plus_brg  <- makeGRangesBRG(plus_raw)
minus_brg <- makeGRangesBRG(minus_raw)
strand(plus_brg)  <- "+"
strand(minus_brg) <- "-"

# Convert Bed Table to GRanges
genes_gr <- makeGRangesFromDataFrame(com, keep.extra.columns = TRUE)

# --- 3. CALCULATE TRANSCRIPTION RATES ---
cat("Quantifying PRO-seq signal for", length(genes_gr), "genes...\n")

# Logic: Sum of signal within gene / width of gene = Nascent Transcription Rate
# We quantify strands separately to ensure strand-specificity
calculate_rates <- function(gr, p_brg, m_brg) {
    # Initialize output column
    mcols(gr)$proseq_total_signal <- 0
    mcols(gr)$tx_rate_density <- 0
    
    # Identify strands
    plus_idx  <- which(strand(gr) == "+")
    minus_idx <- which(strand(gr) == "-")
    
    # Quantify Plus strand genes
    if(length(plus_idx) > 0) {
        counts_p <- getCountsByRegions(p_brg, gr[plus_idx])
        mcols(gr)$proseq_total_signal[plus_idx] <- counts_p
        mcols(gr)$tx_rate_density[plus_idx]     <- counts_p / width(gr[plus_idx])
    }
    
    # Quantify Minus strand genes
    if(length(minus_idx) > 0) {
        counts_m <- getCountsByRegions(m_brg, gr[minus_idx])
        mcols(gr)$proseq_total_signal[minus_idx] <- counts_m
        mcols(gr)$tx_rate_density[minus_idx]     <- counts_m / width(gr[minus_idx])
    }
    
    return(gr)
}

# Apply calculation
genes_with_rates_gr <- calculate_rates(genes_gr, plus_brg, minus_brg)

# --- 4. EXPORT RESULTS ---
# Convert back to data.table for easy viewing/saving
final_rates_dt <- as.data.table(genes_with_rates_gr)

# Reorder to keep important columns at the front
final_rates_dt <- final_rates_dt[, .(
    gene_id, seqnames, start, end, strand, 
    tx_rate_density, proseq_total_signal, ypd_total
)]

# Save to file
fwrite(final_rates_dt, "Compiled_gene_range/sigTSS_TTS_amend2_tx_PROseq.csv")

# Optional: Export a BED file where the 'Score' is the Transcription Rate
# (This allows you to color genes by activity level in IGV)
final_bed <- final_rates_dt[, .(seqnames, start, end, gene_id, tx_rate_density, strand)]
fwrite(final_bed, "Compiled_gene_range/sigTSS_TTS_amend2_tx_PROseq.bed", sep = "\t", col.names = FALSE, quote = FALSE)
cat("Success: Transcription rates calculated and saved to CSV/BED.\n")
cat("Mean Transcription Rate:", round(mean(final_rates_dt$tx_rate_density, na.rm=T), 4), "counts/bp\n")
