# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/bed2bin_nt_HeadBody_genes.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
})
setDTthreads(1) 

args <- commandArgs(trailingOnly = TRUE)
bed_file  <- args[1]
out_bin   <- args[2]
# If not provided via args, default to 200
head_size <- if(length(args) >= 3) as.numeric(args[3]) else 200


# bed_file <- "genome/Compiled_gene_range/bed_nt_HeadBody/TSS_200up_600down.bed"
# 1. Load Data
# V1=chr, V2=start, V3=end, V4=feature, V6=strand
bed <- fread(bed_file, header = FALSE)
setnames(bed, c("V1", "V2", "V3", "V4", "V5", "V6"), 
         c("chr", "start", "end", "feature", "score", "strand"), 
         skip_absent = TRUE)

setorder(bed, -score)
bed[, tx_tier := ceiling(3*.I/.N)]

# 2. Expand ranges to 1-nt resolution
bed[, bin_w := end - start + 1]
res <- bed[rep(seq_len(.N), bin_w)]

# 3. Create indices (Physical and Biological)
# index: always 1 to Width physically (left-to-right)
res[, physical_idx := sequence(bed$bin_w)]

# bio_idx: 1 to Width biologically (5' to 3')
# If strand is -, 1st physical nt is the end of the gene biologically.
res[, bio_idx := ifelse(strand == "+", 
                        physical_idx, 
                        bin_w - physical_idx + 1)]

# 4. Calculate relative index
# bin: bio_idx - head_size - 1 
# (e.g., if head_size is 200, bio_idx 201 becomes 0)
res[, bin := bio_idx - head_size - 1]

# 5. Shift coordinates to 1-nt resolution
res[, `:=`(
  new_start = start + physical_idx -1,
  new_end   = start + physical_idx -1
)]

out <- res[, .(chr, new_start, new_end, feature, bin, strand, bin_w, tx_tier)]
setnames(out, c("new_start", "new_end"), c("start", "end"))  
# 6. Physical Sort & Export
# Required for BED format compatibility
setorder(out, chr, start)

# Export standard columns
fwrite(out, out_bin, sep = "\t", col.names = TRUE)

