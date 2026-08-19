# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/fa2CPD.R
# ---------------------------------------------------------------
#col2(start) = col3(end) = CPD's 5'nt
library(Biostrings)

# Load the genome
fa <- readDNAStringSet("Refs/sacCer3.fa")
dimers <- c("TT", "TC", "CT", "CC")
  
bed_list <- list()
  
for (chr in names(fa)) {
    seq <- as.character(fa[[chr]])
    seqlen <- nchar(seq)
    
    # + strand
    for (dimer in dimers) {
      start <- start(matchPattern(dimer, seq))
      if (length(start) > 0) {
        bed_list[[length(bed_list) + 1]] <- data.frame(
          chr = chr,
          start = start,
          end = start,
          type = dimer,
          strand = "+"
        )
      }
    }

# - strand
    rc_seq <- as.character(reverseComplement(DNAString(seq)))
    for (dimer in dimers) {
      rc_start <- start(matchPattern(dimer, rc_seq))
      if (length(rc_start) > 0) {
        # Convert reverse complement match to original coordinates
        start <- seqlen - (rc_start) + 1 # 1-based
        bed_list[[length(bed_list) + 1]] <- data.frame(
          chr = chr,
          start = start,
          end = start,
          type = dimer,
          strand = "-"
        )
      }
    }
}
  
# Combine and write to file
bed_df <- do.call(rbind, bed_list)
bed_df <- bed_df[order(bed_df$chr, bed_df$start), ]
write.table(bed_df, "GW_sites/GW_CPDs.tsv", sep = "\t", row.names = FALSE, col.names = TRUE)
