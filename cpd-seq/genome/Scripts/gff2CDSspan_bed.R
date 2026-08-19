# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/gff2CDSspan_bed.R
# ---------------------------------------------------------------
library(rtracklayer)
library(GenomicRanges)
library(data.table)

# 1. Import GFF3 and filter for CDS features
gff <- import("Refs/saccharomyces_cerevisiae.20250226.gff", format = "gff3")
cds <- gff[gff$type == "CDS"]

# 2. Extract the first Parent ID cleanly (guarantees length matches cds)
primary_parents <- sapply(cds$Parent, function(x) x[1])
cds$gene_id <- gsub("(_mRNA|_id[0-9]+|_CDS).*", "", primary_parents)

# 3. Merge/reduce CDS blocks per gene into a single span
cds_span <- unlist(range(split(cds, cds$gene_id)))

# 4. Convert to standard 6-column BED
bed_span <- data.frame(
  chrom = seqnames(cds_span),
  start = start(cds_span) - 1, # 0-based start
  end = end(cds_span),
  name = names(cds_span),
  score = ".",
  strand = strand(cds_span)
)

bed_span$chrom <- sub("^chrmt$", "chrM", bed_span$chrom, ignore.case = TRUE)

# 5. Export
write.table(
  bed_span, 
  "Compiled_gene_range/S_cerevisiae_CDS_spans.bed", 
  sep = "\t", 
  quote = FALSE, 
  row.names = FALSE, 
  col.names = FALSE
)
