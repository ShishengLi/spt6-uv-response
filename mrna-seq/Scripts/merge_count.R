# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/merge_count.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
#merge_count.R
library(data.table)

args <- commandArgs(trailingOnly = TRUE)

IN  <- args[1:(length(args)-1)] 
OUT <- args[length(args)] # The last argument is the output path

#IN <- c("Results/CountInFeature/sense_UTR/N_01.tsv", "Results/CountInFeature/sense_UTR/N_02.tsv", "Results/CountInFeature/sense_UTR/N_03.tsv")

data <- fread(IN[[1]])
name1 <- basename(IN[[1]])
name1 <- sub('.tsv','', name1) #replace string '.tsv' with nothing 
setnames(data, "score", name1)

for (i in 2:length(IN)) 
{
name <- basename(IN[[i]])
name <- sub('.tsv','', name)
x <- fread(IN[[i]])
setnames(x, "score", name)
data <- merge(data, x, by = "gene", all=TRUE) 
}

for (col in names(data)) {
  set(data, which(is.na(data[[col]])), col, 0)
}

fwrite(data, OUT, sep="\t", col.names=TRUE)
