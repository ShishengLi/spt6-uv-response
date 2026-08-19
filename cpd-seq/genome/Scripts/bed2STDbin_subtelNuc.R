# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/bed2STDbin_subtelNuc.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1) 

args <- commandArgs(trailingOnly = TRUE)
bed_file <- args[1]
bin_out  <- args[2]

#  bed_file <- "Nucleosomes/dyad_in_silentSubtelCore_UpDown90.bed"

# 1. Load Data
bed <- fread(bed_file, header = T)

# 2. Expand ranges to 1-nt resolution
# Using standard BED width (end - start) + 1 for inclusive coordinates
bed[, width_val := end - start + 1]
bin <- bed[rep(seq_len(.N), width_val)]

# 3. Create Physical Indices
# .I is a data.table special symbol for the row index
bin[, index := sequence(bed$width_val)]

# 4. Robust Strand-Aware Indexing
# We calculate the center base position (e.g., 91 for a 181bp sequence)
# and subtract it from the current index.
bin[, bin := {
    center_base <- (width_val + 1) / 2
    ifelse(strand == "+", 
           index - center_base, 
           center_base - index)
}]

# 5. Coordinate Shift
# Standard 0-based BED: the actual genomic coordinate for each nucleotide
bin[, `:=`(
    new_start = start + index - 1,
    new_end   = start + index - 1
)]

# 6. Final Selection and Physical Sort
out <- bin[, .(
  chr, 
  start = as.integer(new_start), 
  end   = as.integer(new_end), 
  telo, 
  bin, 
  strand, 
  dyad_score, 
  dyad_ratio
)]

# Important: Sort by chromosome and THEN by physical coordinate
setorder(out, chr, start)

fwrite(out, bin_out, sep = "\t", col.names = TRUE)

