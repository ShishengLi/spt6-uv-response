# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/Scripts/merge2excel.R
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
  # Get sheet name (max 31 characters allowed by Excel)
  sheet_name <- tools::file_path_sans_ext(basename(file))
  if (nchar(sheet_name) > 31) {
    sheet_name <- substr(sheet_name, 1, 31)
  }
  
  # Safety Check: Skip if file doesn't exist or is completely empty (0 bytes)
  if (!file.exists(file) || file.info(file)$size == 0) {
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, data.frame(Warning = "File was empty or missing."))
    next
  }
  
  # Use tryCatch to protect against any unexpected file formatting errors
  tryCatch({
    # fread is highly optimized and handles whitespace/corrupted rows safely
    data <- fread(file)
    
    addWorksheet(wb, sheet_name)
    if (nrow(data) == 0) {
      writeData(wb, sheet_name, data.frame(Warning = "File contained headers but 0 data rows."))
    } else {
      writeData(wb, sheet_name, data)
    }
  }, error = function(e) {
    # If a file is completely unreadable, log the error to Excel instead of breaking the pipeline
    addWorksheet(wb, sheet_name)
    writeData(wb, sheet_name, data.frame(Error = paste("Failed to read file:", e$message)))
  })
}

saveWorkbook(wb, output_file, overwrite = TRUE)
cat("Successfully created merged Excel file:", output_file, "\n")
