# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/gsea_comparison_summary.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript
library(data.table)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript gsea_comparison_summary.R <csv_files_comma_separated> <labels_comma_separated> <output_csv>", call. = FALSE)
}

file_paths <- unlist(strsplit(args[1], ","))
labels     <- unlist(strsplit(args[2], ","))
output_csv <- args[3]

dt_list <- list()
for (i in seq_along(file_paths)) {
  if (file.exists(file_paths[i])) {
    temp_dt <- fread(file_paths[i])
    if (nrow(temp_dt) > 0) {
      temp_dt[, Timepoint := labels[i]]
      dt_list[[i]] <- temp_dt
    }
  }
}

if (length(dt_list) == 0) {
  fwrite(data.table(Description = character(), Message = "No data"), output_csv)
  quit(save = "no", status = 0)
}

merged_dt <- rbindlist(dt_list, fill = TRUE)
fwrite(merged_dt, output_csv)
