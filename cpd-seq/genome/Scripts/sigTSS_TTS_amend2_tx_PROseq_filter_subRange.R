# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/sigTSS_TTS_amend2_tx_PROseq_filter_subRange.R
# ---------------------------------------------------------------
library(data.table)
gene <- fread("Compiled_gene_range/sigTSS_TTS_amend2_tx_PROseq.bed")
gene <- gene[V5 > 0.01,]

UpDown200 <- gene[, .(V1, V2 = V2-200, V3 = V3+200, V4, V5, V6)]
fwrite(UpDown200, "Compiled_gene_range/gene_UpDown200.bed", sep="\t", col.names=F)

TSS_200up_600down <- gene[, .(V1, V2 = ifelse(V6=="+", V2-200, V3-600), V3 = ifelse(V6=="+", V2+600, V3+200), V4, V5, V6)]
fwrite(TSS_200up_600down, "Compiled_gene_range/TSS_200up_600down.bed", sep="\t", col.names=F)
