# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/fa2nonCPD.R
# ---------------------------------------------------------------
#col2(start) = col3(end) = nonCPD sites (including the 3' nt of CPDs)

library(Biostrings)
library(data.table)

# Load the FASTA file
fa <- readDNAStringSet("Refs/sacCer3.fa")

# Define pyrimidine dimers
dimers <- c("TT", "CC", "CT", "TC")

# Prepare empty nonCPD data frame
nonCPD <- data.frame(chr = character(), start = integer(), end = integer(), type = character(), feature = character(), strand = character())

# Process each chromosome/contig
#nonCPD sites
for (chr in names(fa)) {
  seq <- as.character(fa[[chr]])
  len <- nchar(seq)

  # Positions on + strand
  dimer_locs <- which(sapply(1:(len - 1), function(i) substr(seq, i, i + 1) %in% dimers)) #5' nt of CPDs
  excluded_pos <- unique(dimer_locs)  # exclude all 5' nt positions of CPDs
  all_pos <- 1:len
  non_dimer_pos <- setdiff(all_pos, excluded_pos)

  plus_df <- data.frame(
    chr = chr,
    start = non_dimer_pos,
    end = non_dimer_pos ,
    type = unlist(strsplit(seq, ""))[non_dimer_pos],
    strand = "+"
  )

  # Positions on – strand (reverse complement)
  rev_seq <- as.character(reverseComplement(DNAString(seq)))
  dimer_locs_rev <- which(sapply(1:(len - 1), function(i) substr(rev_seq, i, i + 1) %in% dimers)) #5' nt of CPDs
  excluded_pos_rev <- unique(dimer_locs_rev) # exclude all 5' nt positions of CPDs
  all_pos_rev <- 1:len
  non_dimer_pos_rev <- setdiff(all_pos_rev, excluded_pos_rev)

  # Convert positions on reverse strand to 1-based genomic coordinate from left (same as + strand)
  minus_df <- data.frame(
    chr = chr,
    start = len - non_dimer_pos_rev +1,
    end = len - non_dimer_pos_rev +1,
    type = unlist(strsplit(rev_seq, ""))[non_dimer_pos_rev],
    strand = "-"
  )

  # Combine
  nonCPD <- rbind(nonCPD, plus_df, minus_df)
}

nonCPD <- as.data.table(nonCPD) 
setorder(nonCPD, chr, start)

write.table(nonCPD, "GW_sites/GW_nonCPDs.tsv", sep = "\t", row.names = FALSE, col.names = TRUE)

#end
