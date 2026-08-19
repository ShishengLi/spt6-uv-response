# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/genome/Scripts/dyad_in_silentSubtelCore.R
# ---------------------------------------------------------------
library(data.table)

DYAD <- "Refs/dyad.bed"
RX <- "Refs/silentSubtelCore.bed"

# 1. Load Data

dyad <- fread(DYAD, col.names = c("chr", "start", "end", "dyad_score", "dyad_ratio", "strand"))
rX <- fread(RX, col.names = c("chr", "start", "end", "name", "length", "strand"))

# 2. Key the tables for foverlaps
setkey(dyad, chr, start, end)
setkey(rX, chr, start, end)

# 3. Perform the overlap
hits <- foverlaps(dyad, rX, by.x = c("chr", "start", "end"), 
                  by.y = c("chr", "start", "end"), type = "within", nomatch = NULL)

out <- hits[, .(chr, start=i.start, end=i.end, telo=name, dyad_score, strand, dyad_ratio)]

fwrite(out, "Nucleosomes/dyad_in_silentSubtelCore.bed", sep = "\t", col.names = TRUE)

out_up_down <- out[, .(chr, start=start-90, end=end+90, telo, dyad_score, strand, dyad_ratio)]

fwrite(out_up_down, "Nucleosomes/dyad_in_silentSubtelCore_UpDown90.bed", sep = "\t", col.names = TRUE)
