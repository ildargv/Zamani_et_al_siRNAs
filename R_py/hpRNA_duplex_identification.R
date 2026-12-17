library(tidyverse)
library(Biostrings)
library(rtracklayer)

# Script to find regions of perfect complementarity inside hpRNA sequences

args <- commandArgs(trailingOnly = TRUE)
fasta_file <- args[1]

# Load FASTA file of hpRNA sequences
hpRNA_seqs <- readDNAStringSet(fasta_file)

# Extract coordinates after "::" in FASTA headers (expects chr:start-end, BED style: 0-based start, end exclusive)
hpRNA_coords <- str_extract(names(hpRNA_seqs), "(?<=::).+")

# Parse chr, start, end from "chr:start-end"
m <- stringr::str_match(hpRNA_coords, "^([^:]+):(\\d+)-(\\d+)$")
hpRNA_coords_df <- tibble(
  hpRNA_id = names(hpRNA_seqs),
  chr = m[, 2],
  start = as.integer(m[, 3]),  # BED start (0-based)
  end = as.integer(m[, 4])     # BED end (exclusive)
)

if (any(is.na(hpRNA_coords_df$chr) | is.na(hpRNA_coords_df$start) | is.na(hpRNA_coords_df$end))) {
  bad <- hpRNA_coords_df %>% filter(is.na(chr) | is.na(start) | is.na(end)) %>% pull(hpRNA_id)
  rlang::abort(paste0(
    "Failed to parse coords for these FASTA headers (expected '...::chr:start-end'): ",
    paste(bad, collapse = ", ")
  ))
}

# Find ALL maximal perfect duplexes (exact matches) >= min_len between seq and its reverse-complement
# Convert perfect duplex location in hpRNA back to genomic coordinates
find_maximal_duplexes <- function(sequence, min_len = 25) {
  seq_5p <- DNAString(sequence)
  n <- length(seq_5p)
  if (n < min_len) return(NULL)

  seq_3rc <- reverseComplement(seq_5p)

  x <- strsplit(as.character(seq_5p), "", fixed = TRUE)[[1]]
  y <- strsplit(as.character(seq_3rc), "", fixed = TRUE)[[1]]

  hits <- vector("list", 0)
  k <- 0L

  # shift s: y[j] aligned to x[i] where i = j + s
  for (s in (-(n - 1L)):(n - 1L)) {
    i_start <- max(1L, 1L + s)
    i_end <- min(n, n + s)
    if (i_start > i_end) next

    j_start <- i_start - s
    j_end <- i_end - s

    eq <- x[i_start:i_end] == y[j_start:j_end]
    r <- rle(eq)
    if (!any(r$values)) next

    ends <- cumsum(r$lengths)
    starts <- ends - r$lengths + 1L

    good <- which(r$values & r$lengths >= min_len)
    if (length(good) == 0) next

    for (idx in good) {
      run_start <- starts[idx]
      run_end <- ends[idx]
      len <- r$lengths[idx]

      start_5 <- i_start + run_start - 1L
      end_5 <- i_start + run_end - 1L

      start_3rc <- j_start + run_start - 1L
      end_3rc <- j_start + run_end - 1L

      k <- k + 1L
      hits[[k]] <- tibble(
        start_5p_idx = start_5,
        end_5p_idx = end_5,
        start_3rc_idx = start_3rc,
        end_3rc_idx = end_3rc,
        match_len = len
      )
    }
  }

  if (k == 0L) NULL else bind_rows(hits)
}


results_df <- purrr::imap_dfr(hpRNA_seqs, function(seq, id) {
  df <- find_maximal_duplexes(seq, min_len = 25)
  if (is.null(df)) return(NULL)
  mutate(df, hpRNA_id = id, seq_len = length(DNAString(seq)))
}) %>%
  left_join(hpRNA_coords_df, by = "hpRNA_id") %>%
  mutate(expected_len = end - start) # BED length

# Validate BED interval length matches sequence length
bad_len <- results_df %>%
  filter(!is.na(expected_len) & !is.na(seq_len) & expected_len != seq_len) %>%
  distinct(hpRNA_id, chr, start, end, expected_len, seq_len)

if (nrow(bad_len) > 0) {
  rlang::abort(paste0(
    "FASTA header coords are BED style (0-based, end exclusive), but interval length != sequence length for some records.\n",
    "Examples:\n",
    paste(utils::capture.output(print(utils::head(bad_len, 10))), collapse = "\n")
  ))
}

results_df <- results_df %>%
  # Map rc indices back onto original sequence indices (1..seq_len)
  mutate(
    start_3p_idx = seq_len - end_3rc_idx + 1L,
    end_3p_idx   = seq_len - start_3rc_idx + 1L
  ) %>%
  # Remove reciprocal duplicates
  mutate(
    keep_5p_first = (start_5p_idx < start_3p_idx) |
      (start_5p_idx == start_3p_idx & end_5p_idx <= end_3p_idx),
    a_start_idx = if_else(keep_5p_first, start_5p_idx, start_3p_idx),
    a_end_idx   = if_else(keep_5p_first, end_5p_idx,   end_3p_idx),
    b_start_idx = if_else(keep_5p_first, start_3p_idx, start_5p_idx),
    b_end_idx   = if_else(keep_5p_first, end_3p_idx,   end_5p_idx)
  ) %>%
  distinct(hpRNA_id, chr, a_start_idx, a_end_idx, b_start_idx, b_end_idx, match_len, .keep_all = TRUE) %>%
  # Convert 1-based inclusive indices [s,e] to BED coords [start+(s-1), start+e)
  mutate(
    start_5p_bed = start + (start_5p_idx - 1L),
    end_5p_bed   = start + end_5p_idx,
    start_3p_bed = start + (start_3p_idx - 1L),
    end_3p_bed   = start + end_3p_idx,
    length_fraction = match_len / seq_len
  ) %>%
  select(hpRNA_id, chr, start, end, start_5p_bed, end_5p_bed, start_3p_bed, end_3p_bed, match_len, length_fraction)

# Write results (TSV with BED-style coordinates)
out_file <- sub("\\.fa(sta)?$", "", fasta_file, ignore.case = TRUE)
write_tsv(results_df, paste0(out_file, "_hpRNA_duplexes.tsv"))

# Output as a bedpe file for visualization (one entry per duplex arm)
bedpe_df <- results_df %>%
  mutate(chr2 = chr) %>%
  select(chr, start_5p_bed, end_5p_bed, chr2, start_3p_bed, end_3p_bed, hpRNA_id, match_len, length_fraction)
write_tsv(bedpe_df, paste0(out_file, "_hpRNA_duplexes.bedpe"), col_names = FALSE)


#Output bed file of all intervals with perfect complementarity
df_5p <- results_df %>%
  select(chr, start_5p_bed, end_5p_bed, hpRNA_id, match_len, length_fraction) %>%
  dplyr::rename(start = start_5p_bed, end = end_5p_bed) %>%
  mutate(arm = "5p")

df_3p <- results_df %>%
  select(chr, start_3p_bed, end_3p_bed, hpRNA_id, match_len, length_fraction) %>%
  dplyr::rename(start = start_3p_bed, end = end_3p_bed) %>%
  mutate(arm = "3p")

bed_df <- bind_rows(df_5p, df_3p)

write_tsv(bed_df, paste0(out_file, "_hpRNA_duplexes.bed"))




