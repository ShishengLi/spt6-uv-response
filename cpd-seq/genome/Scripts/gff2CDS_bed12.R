# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/gff2CDS_bed12.R
# ---------------------------------------------------------------
library(rtracklayer)
library(GenomicRanges)

# 1. Import GFF3 and extract CDS features
gff <- import("Refs/saccharomyces_cerevisiae.20250226.gff", format = "gff3")
cds <- gff[gff$type == "CDS"]

# 2. Extract primary parent ID cleanly (returns exactly 7,072 elements)
primary_parents <- sapply(cds$Parent, function(x) x[1])
cds$transcript_id <- gsub("(_mRNA|_id[0-9]+|_CDS).*", "", primary_parents)

# 3. Split GenomicRanges by transcript ID
cds_by_tx <- split(cds, cds$transcript_id)
seqlevels(cds_by_tx) <- sub("^chrmt$", "chrM", seqlevels(cds_by_tx), ignore.case = TRUE)

# 4. Export directly to BED12 format
export.bed(cds_by_tx, "Compiled_gene_range/S_cerevisiae_CDS_bed12.bed")
