# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/gff2CDS_exons_bed.R
# ---------------------------------------------------------------
library(rtracklayer)
library(data.table)

# 1. Import GFF3 and filter for CDS
gff <- import("Refs/saccharomyces_cerevisiae.20250226.gff", format = "gff3")
cds <- gff[gff$type == "CDS"]
dt <- as.data.table(cds)

# 2. Extract primary Parent ID cleanly per row
dt[, primary_parent := sapply(Parent, function(x) x[1])]
dt[, gene_id := gsub("(_mRNA|_id[0-9]+|_CDS).*", "", primary_parent)]

# 3. Order exons according to transcription direction
dt[, exon_num := if (strand[1] == "-") frank(-start, ties.method = "first") 
                 else frank(start, ties.method = "first"), 
   by = gene_id]

# 4. Format feature names and BED coordinates
dt[, total_exons := .N, by = gene_id]
dt[, feature_name := ifelse(total_exons > 1, paste0(gene_id, "_cds", exon_num), gene_id)]
dt[, bed_start := start - 1]

# 5. Build final BED output table (explicitly assigning score as character ".")
bed_exons <- dt[, .(
  chrom = seqnames, 
  bed_start = bed_start, 
  end = end, 
  name = feature_name, 
  score = ".", 
  strand = strand
)]

bed_exons[, chrom := sub("^chrmt$", "chrM", chrom, ignore.case = TRUE)]

# Sort by chromosome and start position
setorder(bed_exons, chrom, bed_start)

# Export
fwrite(bed_exons, "Compiled_gene_range/S_cerevisiae_CDS_exons.bed", sep = "\t", col.names = FALSE)
