# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   GW-CPD-seq/GW_Scripts/merge2excel.R
# ---------------------------------------------------------------
#!/usr/bin/env Rscript

library(data.table)
library(openxlsx)

args <- commandArgs(trailingOnly = TRUE)
output_file <- args[1]
input_files <- args[-1]

# Ensure the output directory exists
dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)

wb <- createWorkbook()

for (file in input_files) {
  # Get clean sheet name from file name
  sheet_name <- tools::file_path_sans_ext(basename(file))
  
  # Excel sheet names cannot exceed 31 characters. 
  # If it's too long, we take the last 31 chars instead of the first 31,
  # because biological sample suffixes (e.g., _rep1, _0.5h) are usually at the end.
  if (nchar(sheet_name) > 31) {
    sheet_name <- substr(sheet_name, nchar(sheet_name) - 30, nchar(sheet_name))
  }
  
  # Excel tab names also cannot contain characters like /, \, ?, *, :, [ or ]
  sheet_name <- gsub("[/\\\\\\?\\*\\:\\[\\]]", "_", sheet_name)
  
  # Safety Check: Skip if file doesn't exist or is completely empty (0 bytes)
  if (!file.exists(file) || file.info(file)$size == 0) {
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, data.frame(Warning = "TSV file was empty or missing."))
    next
  }
  
  # Use tryCatch to protect against any unexpected file formatting errors
  tryCatch({
    # fread auto-detects tab-delimiters flawlessly 
    data <- fread(file)
    
    addWorksheet(wb, sheet_name)
    if (nrow(data) == 0) {
      writeData(wb, sheet_name, data.frame(Warning = "TSV contained headers but 0 data rows."))
    } else {
      writeData(wb, sheet_name, data)
    }
  }, error = function(e) {
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, data.frame(Error = paste("Failed to read TSV:", e$message)))
  })
}

saveWorkbook(wb, output_file, overwrite = TRUE)
cat("Successfully merged all TSVs into Excel summary:", output_file, "\n")
