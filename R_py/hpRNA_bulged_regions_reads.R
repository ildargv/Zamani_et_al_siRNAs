suppressPackageStartupMessages({
    library(tidyverse)
    #library(ggseqlogo)
    #library(Biostrings)
})


args <- commandArgs(trailingOnly = TRUE)

outfile1 <- args[1]
outfile2 <- args[2]

#Script to merge sRNA replicates and rpm
wt_hpRNA_realbed2_files <- list.files(pattern = "^wXD1.*hpRNA_non_complementary.realbed2")
ago2_hpRNA_realbed2_files <- list.files(pattern = "^ago2.*hpRNA_non_complementary.realbed2")

print("WT hpRNA realbed2 files:")
print(wt_hpRNA_realbed2_files)
wt_hpRNA_realbed2_list <- lapply(wt_hpRNA_realbed2_files, read_tsv,col_names = FALSE)
names(wt_hpRNA_realbed2_list) <- gsub(".hpRNA_non_complementary.realbed2", "", wt_hpRNA_realbed2_files)

print("ago2 hpRNA realbed2 files:")
print(ago2_hpRNA_realbed2_files)
ago2_hpRNA_realbed2_list <- lapply(ago2_hpRNA_realbed2_files, read_tsv,col_names = FALSE)
names(ago2_hpRNA_realbed2_list) <- gsub(".hpRNA_non_complementary.realbed2", "", ago2_hpRNA_realbed2_files)

#Name all dataframe columns as chr,start,end,rpm,sites,strand,sequence
process_bed_dataframe <- function(df) {
    colnames(df) <- c("chr", "start", "end", "rpm", "sites", "strand", "sequence")
    df <- mutate(df, rpm_adj = rpm / sites)
    plus <- df %>%
    filter(strand == "+") %>%
    group_by(chr, start, strand) %>%
    summarise(rpm_adj = sum(rpm_adj), sequence = first(sequence), .groups = "drop") %>%
    mutate(end = start + 21)

    minus <- df %>%
    filter(strand == "-") %>%
    group_by(chr, end, strand) %>%
    summarise(rpm_adj = sum(rpm_adj), sequence = first(sequence), .groups = "drop") %>%
    mutate(start = end - 21)
    return(bind_rows(plus, minus))
}
wt_hpRNA_realbed2_list <- lapply(wt_hpRNA_realbed2_list, process_bed_dataframe)
ago2_hpRNA_realbed2_list <- lapply(ago2_hpRNA_realbed2_list, process_bed_dataframe)

print("Files loaded and siRNAs collapsed to 5' ends")


#combine the dataframe in each list by chr, start, end and add _rep1, _rep2, etc. to the end of the columns
wt_hpRNA_realbed2 <- wt_hpRNA_realbed2_list %>%
    purrr::reduce(inner_join, by = c("chr", "start", "end", "strand"), suffix = c("_rep1", "_rep2")) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE)) %>%
    mutate(score = NA) %>%
    select(chr, start, end, rpm_adj_avg, score, strand,sequence_rep1) %>%
    filter(rpm_adj_avg > 1) %>%
    arrange(chr, start)


ago2_hpRNA_realbed2 <- ago2_hpRNA_realbed2_list %>%
    purrr::reduce(inner_join, by = c("chr", "start", "end", "strand"), suffix = c("_rep1", "_rep2")) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE)) %>%
    mutate(score = NA) %>%
    select(chr, start, end, rpm_adj_avg, score, strand,sequence_rep1) %>%
    filter(rpm_adj_avg > 1) %>%
    arrange(chr, start)

head(wt_hpRNA_realbed2)
head(ago2_hpRNA_realbed2)

#Export
write_tsv(wt_hpRNA_realbed2, outfile1, col_names = FALSE)
write_tsv(ago2_hpRNA_realbed2, outfile2, col_names = FALSE)

