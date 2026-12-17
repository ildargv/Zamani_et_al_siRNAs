library(tidyverse)
library(GenomicRanges)


args <- commandArgs(trailingOnly = TRUE)

#Script to compare duplex expression levels between strands in cisNAT data

duplexes_file <- args[1]
output_file <- gsub(".duplexes.tsv", ".cisNAT_duplexes.tsv", duplexes_file)
output_histogram <- gsub(".duplexes.tsv", ".cisNAT_duplexes_histogram.pdf", duplexes_file)
output_scatter <- gsub(".duplexes.tsv", ".cisNAT_duplexes_scatter.pdf", duplexes_file)
duplexes <- read_tsv(duplexes_file)

cisNAT_file <- args[2]
cisNAT <- read_tsv(cisNAT_file, col_names = FALSE)


org <- args[3]

#Rename columns and calculate fold change for dcr2/wt

dmel_cisNAT <- cisNAT %>%
    select(chr = X5, start = X6, end = X7, X36, X37, X34, X35) %>%
    mutate(fold_change = (X36 + X37)/ (X34 + X35)) %>%
    #Filter dcr2/wt fold change < 0.1
    filter(fold_change < 0.1) %>%
    select(chr, start, end)

dsim_cisNAT <- cisNAT %>%
    select(chr = X47, start = X48, end = X49, X78, X79, X76, X77) %>%
    mutate(fold_change = (X78 + X79)/ (X76 + X77)) %>%
    #Filter dcr2/wt fold change < 0.1
    filter(fold_change < 0.1) %>%
    select(chr, start, end)


#Note: Dsim chromosome names are different (e.g. Dsim_X vs ChrX)

#Convert to genomic ranges
dmel_cisNAT_gr <- GRanges(
    seqnames = dmel_cisNAT$chr,
    ranges = IRanges(start = dmel_cisNAT$start, end = dmel_cisNAT$end)
)

dsim_cisNAT_gr <- GRanges(
    seqnames = dsim_cisNAT$chr,
    ranges = IRanges(start = dsim_cisNAT$start, end = dsim_cisNAT$end)
)

duplexes <- duplexes %>%
    mutate(start = ifelse(!is.na(start), start, end_rev - 19),
           end = ifelse(!is.na(end_rev), end_rev, start + 19))

duplexes_gr <- GRanges(
    seqnames = duplexes$chr,
    ranges = IRanges(start = duplexes$start, end = duplexes$end)
)

if(org == "dmel"){
    cisNAT_gr <- dmel_cisNAT_gr
} else if(org == "dsim"){
    cisNAT_gr <- dsim_cisNAT_gr
} else {
    stop("Invalid organism specified. Please use 'dmel' or 'dsim'.")
}
#Find siRNA duplexes overlapping cisNAT regions
overlaps <- findOverlaps(duplexes_gr, cisNAT_gr)
cisNAT_duplexes <- duplexes[queryHits(overlaps), ] %>%
    #mutate(start = start - 1) %>%
    mutate(cisNAT_overlap = TRUE) %>%
    filter(cisNAT_overlap == TRUE) %>%
    filter(rpm_adj > 1 | rpm_adj_rev > 1)

write_tsv(cisNAT_duplexes, output_file)

#Histogram of strand ratios for cisNAT duplexes
histogram <- cisNAT_duplexes %>%
ggplot(aes(x = rpm_ratio)) +
    geom_histogram(bins = 20) +
    ggtitle(paste0("cisNAT Duplexes in ", sub("\\..*", "", duplexes_file))) +
    xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
    ylab("Count") +
    theme_minimal()

ggsave(output_histogram, histogram, width = 8, height = 6)

#Scatterplot of positive vs negative strand expression for cisNAT duplexes
scatter <- cisNAT_duplexes %>%
filter(rpm_adj > 0 & rpm_adj_rev > 0) %>%
ggplot(aes(x = rpm_adj, y = rpm_adj_rev)) +
    geom_point(alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
    ggtitle(paste0("cisNAT Duplexes in ", sub("\\..*", "", duplexes_file))) +
    scale_x_log10() +
    scale_y_log10() +
    xlab("Duplex Positive Strand RPM") +
    ylab("Duplex Negative Strand RPM") +
    theme_minimal()

ggsave(output_scatter, scatter, width = 8, height = 6)
