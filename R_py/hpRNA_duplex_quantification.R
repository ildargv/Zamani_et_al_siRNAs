library(tidyverse)
library(GenomicRanges)

args <- commandArgs(trailingOnly = TRUE)

#Script to compare duplex expression levels between strands in hpRNA data
duplexes_file <- args[1]
output_file <- gsub(".duplexes.tsv", ".hpRNA_duplexes.tsv", duplexes_file)
output_histogram <- gsub(".duplexes.tsv", ".hpRNA_duplexes_histogram.pdf", duplexes_file)
output_scatter <- gsub(".duplexes.tsv", ".hpRNA_duplexes_scatter.pdf", duplexes_file)

duplexes <- read_tsv(duplexes_file)

org <- args[2]
hpRNA_file <- ifelse(org == "dmel", "Dmel_known_hairpins.bed", "Dsim_hpRNAs_sequence_hpRNA_duplexes.bed")

hpRNA <- read_tsv(hpRNA_file, col_names = TRUE) %>%
    mutate(start = as.integer(start), end = as.integer(end))

head(hpRNA)
#Don't need to name extra columns since we will only be using chr, start, and end



#Filter siRNAs that overlap with the duplex hpRNA regions
#Convert to GRanges for overlaps
hpRNA_gr <- GRanges(
    seqnames = hpRNA$chr,
    ranges = IRanges(start = hpRNA$start, end = hpRNA$end)
)
duplexes <- duplexes %>%
    mutate(start = ifelse(!is.na(start), start, end_rev - 19),
           end = ifelse(!is.na(end_rev), end_rev, start + 19))

duplexes_gr <- GRanges(
    seqnames = duplexes$chr,
    ranges = IRanges(start = duplexes$start, end = duplexes$end)
)
#Find Overlaps between duplexes and hpRNA regions
overlaps <- findOverlaps(duplexes_gr, hpRNA_gr, type = "within")
print(paste0("Number of siRNAs overlapping hpRNA duplex regions: ", length(unique(queryHits(overlaps)))))
hpRNA_duplexes <- duplexes[queryHits(overlaps), ] %>%
    mutate(hpRNA_overlap = TRUE) %>%
    mutate(hpRNA_id = hpRNA$hpRNA_id[subjectHits(overlaps)],
           hpRNA_chr = hpRNA$chr[subjectHits(overlaps)],
           hpRNA_start = hpRNA$start[subjectHits(overlaps)],
           hpRNA_end = hpRNA$end[subjectHits(overlaps)]) %>%
    filter(hpRNA_overlap == TRUE) %>%
    filter(rpm_adj > 1 | rpm_adj_rev > 1) %>%
    distinct(chr, start, end, .keep_all = TRUE)

write_tsv(hpRNA_duplexes, output_file)

#Histogram of strand ratios for cisNAT duplexes
histogram <- hpRNA_duplexes %>%
ggplot(aes(x = rpm_ratio)) +
    geom_histogram(bins = 20) +
     ggtitle(paste0("hpRNA Duplexes in ", sub("\\..*", "", duplexes_file))) +
     xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
     ylab("Count") +
     theme_minimal()

ggsave(output_histogram, histogram, width = 8, height = 6)

 #Scatterplot of positive vs negative strand expression for hpRNA duplexes
 scatter <- hpRNA_duplexes %>%
 filter(rpm_adj > 0 & rpm_adj_rev > 0) %>%
 ggplot(aes(x = rpm_adj, y = rpm_adj_rev)) +
     geom_point(alpha = 0.5) +
     geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
     ggtitle(paste0("hpRNA Duplexes in ", sub("\\..*", "", duplexes_file))) +
     scale_x_log10() +
     scale_y_log10() +
     xlab("Duplex Positive Strand RPM") +
     ylab("Duplex Negative Strand RPM") +
     theme_minimal()

ggsave(output_scatter, scatter, width = 8, height = 6)
