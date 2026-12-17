library(tidyverse)

args <- commandArgs(trailingOnly = TRUE)

#Script to identify duplexes in smallRNA-seq data and compare expression levels between strands
#Approach:
# For each small RNA 5' end in realbed 2 file, identify the corresponding 5' end 19nt away on the opposite strand and add the columns to that row
# If no corresponding 5' end is found, assign a count of 0 to the opposite strand (NA for all other columns)

realbed2_file <- args[1]
output_file <- gsub(".realbed2", ".duplexes.tsv", realbed2_file)
realbed2 <- read_tsv(realbed2_file, col_names = FALSE)
    colnames(realbed2) <- c("chr", "start", "end", "rpm","sites", "strand","sequence")

head(realbed2)

# Collapse to unique 5' ends by summing rpm / sites for each unique combination of chr, start, and strand
realbed2_pos <- realbed2 %>%
filter(strand == "+") %>%
mutate(rpm_adj = rpm / sites) %>%
  group_by(chr, start, strand) %>%
    mutate(end = start + 1) %>%
  summarise(rpm_adj = sum(rpm_adj), end = first(end), sequence = first(sequence), .groups = "drop") %>%
    select(chr, start, end, rpm_adj, strand, sequence)

realbed2_neg <- realbed2 %>%
filter(strand == "-") %>%
mutate(rpm_adj = rpm / sites) %>%
  group_by(chr, end, strand) %>%
    mutate(start = end - 1) %>%
  summarise(rpm_adj = sum(rpm_adj), start = first(start), sequence = first(sequence), .groups = "drop") %>%
    select(chr, start, end, rpm_adj, strand, sequence)



#Identify duplexes
duplexes <- realbed2_pos %>% 
    mutate(
        strand_rev = "-",
        end_rev = start + 19
    ) %>%
  full_join(realbed2_neg, by = c("chr", "end_rev" = "end", "strand_rev" = "strand"), suffix = c("", "_rev")) %>%
  select(chr, start, end, rpm_adj, strand, sequence, start_rev, end_rev, rpm_adj_rev, strand_rev, sequence_rev) %>%
  replace_na(list(rpm_adj = 0, sequence = NA, rpm_adj_rev = 0, sequence_rev = NA)) %>%
  mutate(rpm_ratio = rpm_adj / (rpm_adj + rpm_adj_rev))

write_tsv(duplexes, output_file)

