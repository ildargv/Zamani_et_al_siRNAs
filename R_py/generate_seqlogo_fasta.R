suppressPackageStartupMessages({
    library(tidyverse)
    library(ggseqlogo)
    library(Biostrings)
})

args <- commandArgs(trailingOnly = TRUE)

#Script to generate seqlogo from siRNA duplex fasta files

fasta_file <- args[1]
output_file_species <- gsub(".fa", ".seqlogo.species.1nt.pdf", fasta_file)
output_file_reads <- gsub(".fa", ".seqlogo.reads.1nt.pdf", fasta_file)


#Read in fasta file
fasta <- readDNAStringSet(fasta_file)
fasta_df <- tibble(name = names(fasta), sequence = as.character(fasta)) %>%
separate(col = name, into= c("reads", "location"), sep = "::") %>%
mutate(sequence = toupper(sequence)) %>%
mutate(reads = as.numeric(reads), sequence = gsub("T","U", sequence))

nucleotide_freq <- fasta_df %>%
    mutate(sequence = substr(sequence, 1, 1)) %>%
    group_by(sequence) %>%
    summarise(count = n(), .groups = "drop") %>%
    mutate(frequency = count / sum(count)) %>%
    arrange(frequency) %>% # Sorted ascending to match ggseqlogo!
    mutate(y_center = cumsum(frequency) - (frequency / 2))

#Plot species based seqlogo
p <- ggplot() +
    geom_logo(substr(fasta_df$sequence, 1, 1), method = "prob", seq_type = "rna") +
    # Note: added \\. to your gsub so it only removes the extension, not the letters "fa" inside file names!
    ggtitle(paste0("Nucleotide Frequency (Species based) in ", gsub("\\.fa", "", fasta_file))) +
    theme_logo() +
    theme(plot.title = element_text(hjust = 0.5)) +
    geom_text(
        data = nucleotide_freq, 
        aes(x = 1.48, y = y_center, label = paste0(sequence, ": ", round(frequency*100, 2), "%")), 
        hjust = 0, size = 4.5, fontface = "bold"
    ) +
    coord_cartesian(xlim = c(0.5, 2.0))
ggsave(output_file_species,p,width = 8, height = 6)

#Plot reads based seqlogo
seq_len <- 1

# 1. Tidy organization into long format weighted counts
pwm_tidy <- fasta_df %>%
  mutate(sequence = substr(sequence, 1, seq_len)) %>%
  mutate(char_list = strsplit(sequence, "")) %>%
  unnest_wider(char_list, names_sep = "_") %>%
  pivot_longer(
    cols = starts_with("char_list_"), 
    names_to = "position", 
    values_to = "nucleotide",
    names_prefix = "char_list_"
  ) %>%
  mutate(position = as.numeric(position)) %>%
  group_by(position, nucleotide) %>%
  summarise(weighted_count = sum(reads), .groups = "drop_last") %>%
  mutate(probability = weighted_count / sum(weighted_count)) %>%
  ungroup()

# 2. Calculate the text label coordinates
pos1_data <- pwm_tidy %>%
  # Ensure all 4 nucleotides exist so the math doesn't break on missing letters
  complete(nucleotide = c("A", "C", "G", "U"), fill = list(probability = 0)) %>%
  # Sort ascending to match ggseqlogo's bottom-to-top stacking!
  arrange(probability) %>%
  mutate(y_center = cumsum(probability) - (probability / 2)) %>%
  filter(probability > 0)

# 3. Build the matrix
pwm_matrix <- pwm_tidy %>%
  select(position, nucleotide, probability) %>%
  pivot_wider(names_from = position, values_from = probability, values_fill = 0) %>%
  tibble::column_to_rownames(var = "nucleotide") %>%
  as.matrix()

pwm_matrix <- cbind(pwm_matrix, "2" = rep(0, 4))

# 4. Plot with text layer
p <- ggplot() +
    geom_logo(pwm_matrix, method = "prob", seq_type = "rna") +
    geom_text(
        data = pos1_data, 
        aes(x = 1.48, y = y_center, label = paste0(nucleotide, ": ", round(probability * 100, 2), "%")), 
        hjust = 0, size = 4.5, fontface = "bold"
    ) +
    # Expand xlim to 2.0 to show text. Since the dummy column is 0, nothing draws at x=2!
    coord_cartesian(xlim = c(0.5, 2.0)) + 
    scale_x_continuous(breaks = 1) +      
    ggtitle(paste0("Nucleotide Frequency (RPM Weighted) in ", gsub("\\.fa", "", fasta_file))) +
    theme_logo() +
    theme(plot.title = element_text(hjust = 0.5))

ggsave(output_file_reads,p,width = 8,height = 6)

