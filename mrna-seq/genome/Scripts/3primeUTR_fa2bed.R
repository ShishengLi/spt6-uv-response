# ---------------------------------------------------------------
# Original filename in the authors' project tree:
#   mRNA-seq/genome/Scripts/3primeUTR_fa2bed.R
# ---------------------------------------------------------------
library(dplyr)
library(stringr)
library(readr)

# 1. Print warnings immediately as they occur
options(warn = 1)

# 2. Read FASTA headers
fasta_lines <- read_lines("Refs/SGD_all_ORFs_3prime_UTRs.fsa")
headers <- fasta_lines[startsWith(fasta_lines, ">")]

# ------------------------------------------------------------------------------
# DIAGNOSTIC CHECK: Print the headers causing NAs or warnings
# ------------------------------------------------------------------------------
check_start <- str_extract(headers, "(?<=:)[0-9]+(?=-)")
check_end   <- str_extract(headers, "(?<=-)[0-9]+(?=\\s|$)")

bad_start_idx <- which(is.na(check_start))
bad_end_idx   <- which(is.na(check_end))
bad_indices   <- unique(c(bad_start_idx, bad_end_idx))

cat("\n--- Total headers parsed:", length(headers), "---\n")
cat("--- Found", length(bad_indices), "problematic headers causing warnings: ---\n\n")

if (length(bad_indices) > 0) {
  print(headers[bad_indices])
}
cat("\n----------------------------------------------------------------------\n\n")

# 2. Extract fields using targeted regex passes
utrs <- tibble(header = headers) %>%
  mutate(
    Chr    = str_extract(header, "(?<=chr)[A-Za-z0-9_]+(?=:)"),
    Start  = suppressWarnings(as.integer(str_extract(header, "(?<=:)[0-9]+(?=-)"))),
    End    = suppressWarnings(as.integer(str_extract(header, "(?<=-)[0-9]+(?=\\s|$)"))),
    Strand = str_extract(header, "(?<=strand=)[+-]"),
    Name   = str_extract(header, "(?<=UTRs_3950_)[^\\s_]+(?=_three_prime)"),
    Symbol = str_extract(header, "(?<=UTRs_3950_)[^\\s_]+(?=_id)"),
    Symbol = if_else(is.na(Symbol), Name, Symbol),
    Score  = "."
  ) %>%
  # Remove headers that lacked coordinate or metadata information
  filter(!is.na(Chr), !is.na(Start), !is.na(End), !is.na(Symbol), !is.na(Strand)) %>%
  select(Chr, Start, End, Name, Score, Strand, Symbol) %>%
  arrange(Chr, Start, End)

# 3. Save master 3' UTR BED file
write_tsv(utrs, "Compiled_gene_range/SGD_all_ORFs_3prime_UTRs.bed", col_names = FALSE)

# 4. Filter longest 3' UTR per gene symbol based on explicit length (End - Start)
utrs_span <- utrs %>%
  mutate(Size = End - Start) %>%
  group_by(Symbol) %>%
  slice_max(Size, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(Name = Symbol) %>%
  select(Chr, Start, End, Name, Score, Strand, Symbol) %>%
  arrange(Chr, Start, End)

write_tsv(utrs_span, "Compiled_gene_range/SGD_all_ORFs_3prime_UTRs_span.bed", col_names = FALSE)

# 5. Calculate window offsets (-200 up, +50 down relative to 3' UTR direction)
utrs_offset <- utrs_span %>%
  mutate(
    raw_start = if_else(Strand == "+", Start - 200, Start - 50),
    start     = pmax(1, raw_start), # Prevent 1-based start coordinates from going <= 0
    end       = if_else(Strand == "+", End + 50, End + 200)
  ) %>%
  select(chr = Chr, start, end, gene = Symbol, strand = Strand) %>%
  arrange(chr, start)

write_tsv(utrs_offset, "Compiled_gene_range/3prime_UTRs_200up_50down.tsv", col_names = TRUE)
