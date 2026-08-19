# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/TSS_TTS_from_ORF_transcripts.R
# ---------------------------------------------------------------
library(data.table)
library(GenomicRanges)
library(rtracklayer)

# 1. Load and Parse GFF3
gff <- fread("Refs/Pelechano_2013_PMID_23615609/unfiltered_full-ORF_transcripts.gff3", skip = 3, header = FALSE)
setnames(gff, c("seqnames", "source", "type", "start", "end", "score", "strand", "phase", "attributes"))

# Extract ypd_count and clean Gene IDs
gff[, ypd_count := as.numeric(sub(".*ypd=([0-9]+);.*", "\\1", attributes))]
gff[, gene_id   := sub(".*ID=(.*)_id[0-9]+.*", "\\1", attributes)]

# major TSS to major TTS
major_dt <- gff[ypd_count > 0, {
  # Calculate Total Expression for the gene (sum of all active isoforms)
  total_val <- sum(ypd_count)
  
  # Find the rows that tie for the highest ypd_count
  max_val <- max(ypd_count)
  ties <- .SD[ypd_count == max_val]
  
  if (strand[1] == "+") {
    # Plus strand: 5'-most TSS is min(start), 3'-most TTS is max(end)
    .(
      seqnames  = seqnames[1],
      start     = min(ties$start), 
      end       = max(ties$end),
      strand    = "+",
      ypd_max   = max_val,
      ypd_total = total_val
    )
  } else {
    # Minus strand: 5'-most TSS is max(end), 3'-most TTS is min(start)
    .(
      seqnames  = seqnames[1],
      start     = min(ties$start), 
      end       = max(ties$end),
      strand    = "-",
      ypd_max   = max_val,
      ypd_total = total_val
    )
  }
}, by = gene_id]

major_dt <- major_dt[, .(seqnames, start, end, gene_id, ypd_total, strand)]
major_dt <- major_dt[order(seqnames, start),]

# significant TSS to significant TTS (Isoforms >= 1/2 of max)
sig_dt <- gff[ypd_count > 0, {
  # Calculate threshold (using 1/3 as per your comment)
  max_val <- max(ypd_count)
  threshold <- max_val / 2
  
  # Subset significant isoforms within this gene group
  # We use the internal ypd_count directly
  sig_idx <- which(ypd_count >= threshold)
  
  # Handle cases where no isoforms meet threshold (safety check)
  if(length(sig_idx) == 0) {
    return(NULL) 
  }
  
  .(
    seqnames  = seqnames[1],
    start     = min(start[sig_idx]),
    end       = max(end[sig_idx]),
    strand    = strand[1],
    ypd_max   = max_val,
    ypd_total = sum(ypd_count),
    threshold_val = threshold
  )
}, by = gene_id]

sig_dt <- sig_dt[, .(seqnames, start, end, gene_id, ypd_total, strand)]
setorder(sig_dt, seqnames, start)


# from 5'-most TSS to 3'-most TTS
extreme_dt <- gff[ypd_count > 0, {
  max_val <- max(ypd_count)
  .(
    seqnames = head(seqnames, 1),
    start    = min(start),
    end      = max(end),
    ypd_total = sum(ypd_count),
    ypd_max = max_val,
    strand   = head(strand, 1)
  )}, by = gene_id]

extreme_dt <- extreme_dt[, .(seqnames, start, end, gene_id, ypd_total, strand)]
extreme_dt <- extreme_dt[order(seqnames, start),]

fwrite(major_dt, "Compiled_gene_range/GSE39128_majorTSS_TTS_ypd.bed", sep = "\t", col.names=F)
fwrite(sig_dt, "Compiled_gene_range/GSE39128_sigTSS_TTS_ypd.bed", sep = "\t", col.names=F)
fwrite(extreme_dt, "Compiled_gene_range/GSE39128_5_3primeMostTSS_TTS_ypd.bed", sep = "\t", col.names=F)


