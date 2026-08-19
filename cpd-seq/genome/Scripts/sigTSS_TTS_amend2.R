# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/sigTSS_TTS_amend2.R
# ---------------------------------------------------------------
#sigTSS_TTS_amend2.R
suppressPackageStartupMessages({
    library(BRGenomics)
    library(rtracklayer)
    library(data.table)
})

# --- 1. DATA PREPARATION ---
all <- fread("Compiled_gene_range/S_cerevisiae_CDS_spans.bed")
all <- all[!(V1 == "chrM"), ]
dub <- fread("Refs/yeast_dubious_ORFs", sep = ",")
all <- all[!(V4 %in% dub$name), ]

known_withNA <- fread("Compiled_gene_range/sigTSS_TTS_amend1.bed")

# Separate known complete annotations from missing/partial annotations
known <- known_withNA[!is.na(V2) & !is.na(V3), ]
partial_unknown <- known_withNA[is.na(V2) | is.na(V3), ]
setnames(partial_unknown, c("V1", "V2", "V3", "V4", "V5", "V6"), 
                          c("chrom", "start", "end", "gene_id", "score", "strand"))

plus_raw  <- import("Refs/GSE25107_NET_seq/GSM617028_WT_mRNA_plus.wig")
minus_raw <- import("Refs/GSE25107_NET_seq/GSM617028_WT_mRNA_minus.wig")

plus_brg  <- makeGRangesBRG(plus_raw)
minus_brg <- makeGRangesBRG(minus_raw)
strand(plus_brg)  <- "+"
strand(minus_brg) <- "-"

SIG_THRESHOLD <- 0.7  
MAX_GAP       <- 50    

all_gr   <- makeGRangesFromDataFrame(all, seqnames.field = "V1", start.field = "V2", end.field = "V3", strand.field = "V6", keep.extra.columns = TRUE)
known_gr <- makeGRangesFromDataFrame(known, seqnames.field = "V1", start.field = "V2", end.field = "V3", strand.field = "V6")

# Filter out unknown genes overlapping known same-strand annotations
unknown_non_overlap_gr <- all_gr[!(all_gr %over% known_gr)]
unknown_non_overlap_gr <- unknown_non_overlap_gr[!(mcols(unknown_non_overlap_gr)$V4 %in% known$V4)]

original_dt <- as.data.table(unknown_non_overlap_gr)

# --- 2. REFINEMENT LOOP ---
refined_df <- copy(original_dt)
cat("Refining", nrow(refined_df), "non-overlapping unknown transcripts...\n")
pb <- txtProgressBar(min = 0, max = nrow(refined_df), style = 3)

for(i in seq_len(nrow(refined_df))) {
    s   <- refined_df$strand[i]
    chr <- refined_df$seqnames[i]
    brg <- if(s == "+") plus_brg else minus_brg
    
    orig_start <- refined_df$start[i]
    orig_end   <- refined_df$end[i]
    
    # Trim search area to prevent start < 1
    search_start <- max(1, orig_start - 500)
    search_end   <- orig_end + 500
    
    search_area <- GRanges(chr, IRanges(search_start, search_end), strand = s)
    
    local_hits  <- subsetByOverlaps(brg[score(brg) > SIG_THRESHOLD], search_area)
    
    if(length(local_hits) > 0) {
        clusters    <- reduce(local_hits, min.gapwidth = MAX_GAP)
        current_orf <- GRanges(chr, IRanges(orig_start, orig_end), strand = s)
        
        target_cluster <- subsetByOverlaps(clusters, current_orf)
        
        if(length(target_cluster) > 0) {
            best_fit <- target_cluster[which.max(width(target_cluster))]
            
            # Clip extension if overlapping same-strand known neighbor
            neighbors <- subsetByOverlaps(known_gr[strand(known_gr) == s], search_area)
            if(length(neighbors) > 0) {
                best_fit_clipped <- setdiff(best_fit, neighbors)
                final_piece      <- subsetByOverlaps(best_fit_clipped, current_orf)
                if(length(final_piece) > 0) {
                    best_fit <- final_piece[which.max(width(final_piece))]
                }
            }
            
            # Expand boundaries
            refined_df$start[i] <- min(start(best_fit), orig_start)
            refined_df$end[i]   <- max(end(best_fit), orig_end)
        }
    }
    setTxtProgressBar(pb, i)
}
close(pb)

# --- 3. REPORTING & EXPORT ---
report_dt <- merge(
    original_dt[, .(gene_id = V4, chrom = seqnames, orf_start = start, orf_end = end, strand)], 
    refined_df[, .(gene_id = V4, refined_start = start, refined_end = end)], 
    by = "gene_id"
)

# Merge with partial_unknown to pull existing non-NA coordinates
report_dt <- merge(report_dt, partial_unknown[, .(gene_id, partial_start = start, partial_end = end)], 
                   by = "gene_id", all.x = TRUE)

# Override with partial_known coordinate if start/end is not NA
report_dt[!is.na(partial_start), refined_start := partial_start]
report_dt[!is.na(partial_end),   refined_end   := partial_end]

# Calculate extensions and refinement status
report_dt[, start_extension := abs(refined_start - orf_start)]
report_dt[, end_extension   := abs(refined_end - orf_end)]
report_dt[, is_refined      := (start_extension > 0 | end_extension > 0)]
report_dt <- report_dt[order(chrom, refined_start)]

fwrite(report_dt, "Compiled_gene_range/NETseq_refined_unknowns_TSS_TTS.csv")

# Format into standard BED6 format
refined_bed <- report_dt[, .(
    V1 = chrom,
    V2 = refined_start,
    V3 = refined_end,
    V4 = gene_id,
    V5 = ".",
    V6 = strand
)]

# Combine known complete annotations with refined annotations
com <- rbind(known, refined_bed)
com <- com[order(V1, V2)]

fwrite(com, "Compiled_gene_range/sigTSS_TTS_amend2.bed", sep = "\t", col.names = FALSE, quote = FALSE)

# --- 4. STATISTICS ---
total_genes   <- nrow(report_dt)
refined_genes <- sum(report_dt$is_refined, na.rm = TRUE)
avg_tss_ext   <- if(any(report_dt$start_extension > 0, na.rm = TRUE)) mean(report_dt[start_extension > 0, start_extension], na.rm = TRUE) else 0
avg_tts_ext   <- if(any(report_dt$end_extension > 0, na.rm = TRUE)) mean(report_dt[end_extension > 0, end_extension], na.rm = TRUE) else 0

cat("\n========================================\n")
cat("      FINAL REFINEMENT STATISTICS       \n")
cat("========================================\n")
cat("Total Genes Processed:      ", total_genes, "\n")
cat("Genes with New Boundaries:  ", refined_genes, " (", round(refined_genes / total_genes * 100, 1), "%)\n")
cat("Average TSS Growth:         ", round(avg_tss_ext, 1), " bp\n")
cat("Average TTS Growth:         ", round(avg_tts_ext, 1), " bp\n")
cat("========================================\n")
