# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/sigTSS_TTS_amend1.R
# ---------------------------------------------------------------
library(data.table)

# 1. Load Data
known <- fread("Compiled_gene_range/GSE39128_sigTSS_TTS_ypd.bed")
cand <- fread("Refs/gene_Park_NAR_2014/gene_TSS_TTS.bed")

all <- fread("Compiled_gene_range/S_cerevisiae_CDS_spans.bed")
all <- all[!(V1 == "chrM"),]
dub <- fread("Refs/yeast_dubious_ORFs", sep=",")
all <- all[!(V4 %in% dub$name),]



# 2. Identify and Patch Uncertain ORFs
# Use %in% directly inside the DT brackets
uncertain <- all[!(V4 %in% known$V4)]

# Merge with the candidate (Park) dataset
# suffixes help distinguish between the original (x) and the patch (y)
merged <- merge(uncertain, cand, all.x = TRUE, by = "V4")
merged <- merged[!is.na(V2.y),]

# 4. Cleanup and Combine
# Rebuild the standard BED structure from the merged results
merged_final <- merged[, .(V1 = V1.y, V2 = V2.y, V3 = V3.y, V4 = V4, V5 = ".", V6 = V6.x)]

# Combine the original 'known' high-confidence genes with the newly patched ones
refined <- rbind(known, merged_final)

# 5. Sort by Chromosome and Start Position (Standard BED requirement)
setorder(refined, V1, V2)

# 6. Export
fwrite(refined, "Compiled_gene_range/sigTSS_TTS_amend1.bed", 
       sep = "\t", col.names = FALSE, quote = FALSE)
