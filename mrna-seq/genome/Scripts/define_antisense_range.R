# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/genome/Scripts/define_antisense_range.R
# ---------------------------------------------------------------
library(data.table)
a <- fread("Compiled_gene_range/combined_gene_tx_density_PROseq_filtered.bed", header=F)
setorder(a, V1, V2, V3)
a <- a[, size:=V3-V2]

b <- fread("Pelechano_2013_PMID_23615609/longest_full-ORF_transcripts_ypd.bed", header=F)

#expand gene range
m <- merge(a, b, by=c("V1","V4", "V6"), all.x=TRUE)
m[!is.na(V2.y), `:=`(
  V2.x = pmin(V2.x, V2.y),
  V3.x = pmax(V3.x, V3.y)
)]

m <- m[, .(V1, V2=V2.x, V3=V3.x, V4, V5=V5.x, V6, size)]

# 1. Create columns for the 'neighbors' to avoid complex indexing
# This looks at the row before and the row after within each chromosome
m[, `:=`(
  prev_V3 = shift(V3, n=1, type="lag"),
  next_V2 = shift(V2, n=1, type="lead"),
  prev_V6 = shift(V6, n=1, type="lag"),
  next_V6 = shift(V6, n=1, type="lead")
), by = V1]

am <- copy(m)

# Your 20bp Divergent Buffer logic (if current is - and previous is +)
am[V6 == "-" & prev_V6 == "+" & !is.na(prev_V3), V2 := pmax(V2, prev_V3 + 20)]

# Your 20bp Convergent Buffer logic (if current is + and next is -)
am[V6 == "+" & next_V6 == "-" & !is.na(next_V2), V3 := pmin(V3, next_V2 - 20)]

# 3. Filter for length (keeping only segments >= 100bp)
am <- am[(V3 - V2) >= 100]

am[, V6 := ifelse(V6 == "+", "-", "+")]
am <- am[, .(chr = V1, start = V2, end=V3, gene=V4, tx=V5, strand = V6, gene_size = size)]
fwrite(am,  "Compiled_gene_range/combined_gene_tx_density_PROseq_filtered_antisense.tsv",  sep="\t", quote=F, col.names=T)

#end
