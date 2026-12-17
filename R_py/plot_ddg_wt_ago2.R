suppressPackageStartupMessages({
    library(tidyverse)
    library(ggseqlogo)
    library(Biostrings)
})


#Script to plot ddG vs wt/ago2 ratio for cisNAT duplexes and hpRNA duplexes
args <- commandArgs(trailingOnly = TRUE)
fasta_file <- args[1]
k_mer_dg_file <- args[2]

ddg_4mers <- read_tsv(k_mer_dg_file, col_names = c("k_mer", "dG"))

#Read in fasta file
fasta <- readDNAStringSet(fasta_file)
fasta_df <- tibble(name = names(fasta), sequence = as.character(fasta)) %>%
separate(col = name, into= c("reads", "location"), sep = "::") %>%
separate(col = reads, into = c("wt_ago2_plus", "wt_ago2_minus", "duplex_coords"), sep = ";") %>%
separate(col = "location", into = c("location", "strand"), sep = "\\(") %>%
mutate(strand = gsub(")", "", strand)) %>%
mutate(sequence = toupper(sequence)) %>%
mutate(wt_ago2_plus = as.numeric(wt_ago2_plus), wt_ago2_minus = as.numeric(wt_ago2_minus), sequence = gsub("T","U", sequence))

#Match ddG values with fasta data
fasta_dG <- fasta_df %>%
    mutate(k_mer = substr(sequence, 1, 4)) %>%
    left_join(ddg_4mers, by = "k_mer")

#Split data into plus and minus strands and rejoin by matching duplex_coords
plus_strand <- fasta_dG %>%
    filter(strand == "+") %>%
    select(duplex_coords, wt_ago2_plus, dG)

minus_strand <- fasta_dG %>%
    filter(strand == "-") %>%
    select(duplex_coords, wt_ago2_minus, dG)

ddG_plot_data <- plus_strand %>%
    inner_join(minus_strand, by = "duplex_coords", suffix = c("_plus", "_minus")) %>%
    select(duplex_coords, wt_ago2_plus, wt_ago2_minus, dG_plus, dG_minus) %>%
    mutate(ddG = dG_plus - dG_minus)



#Plot ddG vs wt/ago2 ratio with points colored by ddG
p <- ggplot(ddG_plot_data, aes(x = wt_ago2_plus, y = wt_ago2_minus, color = ddG)) +
    geom_point() +
    scale_color_gradient2(low = "blue", mid = "darkgrey", high = "red", midpoint = 0) +
    scale_x_log10() +
    scale_y_log10() +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "red") +
    ggtitle(gsub(".fa", "", fasta_file)) +
    xlab("Fold Change in 5' Strand (WT / ago2)") +
    ylab("Fold Change in 3' Strand (WT / ago2)") +
        theme_minimal() +
    theme(axis.text = element_text(size = 12),
    axis.text.x = element_text(),
    axis.text.y = element_text(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "black", size = 0.25),
    axis.ticks = element_line(colour = "black", size = 0.25),
    axis.ticks.length = unit(-5, "pt"))

ggsave(paste0(gsub(".fa", "", fasta_file), "_ddG_plot.pdf"), p, width = 8, height = 6)