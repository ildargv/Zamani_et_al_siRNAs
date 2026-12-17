library(tidyverse)
#library(GenomicRanges)


#Script for making figures for hpRNA sRNA quantification results
#Input: output from hpRNA_duplex_quantification.R (*hpRNA_duplexes.tsv)
getwd()

#Load all *hpRNA_duplexes.tsv files as separate data frames
wt_ago2_strand_plot_name <- "hpRNA_duplex_strand_expression_wt_ago2.pdf"

wt_hpRNA_duplex_files <- list.files(pattern = "wXD1.*hpRNA_duplexes.tsv")
print("WT hpRNA duplex files:")
print(wt_hpRNA_duplex_files)
wt_hpRNA_duplexes_list <- lapply(wt_hpRNA_duplex_files, read_tsv)
names(wt_hpRNA_duplexes_list) <- gsub(".hpRNA_duplexes.tsv", "", wt_hpRNA_duplex_files)

dcr2_hpRNA_duplex_files <- list.files(pattern = "dcr2.*hpRNA_duplexes.tsv")
print("dcr2 hpRNA duplex files:")
print(dcr2_hpRNA_duplex_files)
dcr2_hpRNA_duplexes_list <- lapply(dcr2_hpRNA_duplex_files, read_tsv)
names(dcr2_hpRNA_duplexes_list) <- gsub(".hpRNA_duplexes.tsv", "", dcr2_hpRNA_duplex_files)

ago2_hpRNA_duplex_files <- list.files(pattern = "ago2.*hpRNA_duplexes.tsv")
print("ago2 hpRNA duplex files:")
print(ago2_hpRNA_duplex_files)
ago2_hpRNA_duplexes_list <- lapply(ago2_hpRNA_duplex_files, read_tsv)
names(ago2_hpRNA_duplexes_list) <- gsub(".hpRNA_duplexes.tsv", "", ago2_hpRNA_duplex_files)

print("Loaded hpRNA duplex quantification files:")
print(names(wt_hpRNA_duplexes_list))
print(names(dcr2_hpRNA_duplexes_list))
print(names(ago2_hpRNA_duplexes_list))

# #combine the dataframe in each list by chr, start, end and add _rep1, _rep2, etc. to the end of the columns
wt_hpRNA_duplexes <- wt_hpRNA_duplexes_list %>%
    reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    replace_na(list(rpm_adj_rep1 = 0, rpm_adj_rep2 = 0, rpm_adj_rev_rep1 = 0, rpm_adj_rev_rep2 = 0)) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, rpm_adj_avg, rpm_adj_rev_avg)
dcr2_hpRNA_duplexes <- dcr2_hpRNA_duplexes_list %>%
    reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    replace_na(list(rpm_adj_rep1 = 0, rpm_adj_rep2 = 0, rpm_adj_rev_rep1 = 0, rpm_adj_rev_rep2 = 0)) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, rpm_adj_avg, rpm_adj_rev_avg)
ago2_hpRNA_duplexes <- ago2_hpRNA_duplexes_list %>%
    reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    replace_na(list(rpm_adj_rep1 = 0, rpm_adj_rep2 = 0, rpm_adj_rev_rep1 = 0, rpm_adj_rev_rep2 = 0)) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, rpm_adj_avg, rpm_adj_rev_avg)


# # wt vs ago comparison

# #Combine wt and ago2 data frames by chr, start, end and add _wt and _ago2 to the end of the columns
wt_ago2_hpRNA_duplexes <- wt_hpRNA_duplexes %>%
    inner_join(ago2_hpRNA_duplexes, by = c("chr", "start", "end"), suffix = c("_wt", "_ago2")) %>%
    mutate(rpm_adj_avg_wt = ifelse(rpm_adj_avg_wt == 0, 0.1, rpm_adj_avg_wt),
           rpm_adj_rev_avg_wt = ifelse(rpm_adj_rev_avg_wt == 0, 0.1, rpm_adj_rev_avg_wt),
           rpm_adj_avg_ago2 = ifelse(rpm_adj_avg_ago2 == 0, 0.1, rpm_adj_avg_ago2),
           rpm_adj_rev_avg_ago2 = ifelse(rpm_adj_rev_avg_ago2 == 0, 0.1, rpm_adj_rev_avg_ago2)) %>%
    replace_na(list(rpm_adj_avg_wt = 0.1, rpm_adj_rev_avg_wt = 0.1, rpm_adj_avg_ago2 = 0.1, rpm_adj_rev_avg_ago2 = 0.1)) %>%
    mutate(wt_ago_fc_5p = rpm_adj_avg_wt/rpm_adj_avg_ago2,
           wt_ago_fc_3p = rpm_adj_rev_avg_wt/rpm_adj_rev_avg_ago2)

wt_ago2_hpRNA_duplexes_sample <- wt_ago2_hpRNA_duplexes %>%
    sample_n(1000)


p <- ggplot(wt_ago2_hpRNA_duplexes_sample, aes(x = wt_ago_fc_5p, y = wt_ago_fc_3p)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "red") +
    geom_point() +
    scale_x_log10() +
    scale_y_log10() +
    ggtitle("hpRNA Duplexes: WT vs ago2") +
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



ggsave(wt_ago2_strand_plot_name, p, width = 8, height = 6)

print("Saved plot to file:")
print(wt_ago2_strand_plot_name)



#wt/ago density plot of 5' vs 3' rpm for cisnat duplexes

wt_cisNAT_duplex_files <- list.files(pattern = "wXD1.*cisNAT_duplexes.tsv")
#wt_cisNAT_duplex_files <- list.files(pattern = "ago2_het.*cisNAT_duplexes.tsv")
print("WT cisNAT duplex files:")
print(wt_cisNAT_duplex_files)
wt_cisNAT_duplexes_list <- lapply(wt_cisNAT_duplex_files, read_tsv)
names(wt_cisNAT_duplexes_list) <- gsub(".cisNAT_duplexes.tsv", "", wt_cisNAT_duplex_files)

# dcr2_cisNAT_duplex_files <- list.files(pattern = "dcr2.*cisNAT_duplexes.tsv")
# print("dcr2 cisNAT duplex files:")
# print(dcr2_cisNAT_duplex_files)
# dcr2_cisNAT_duplexes_list <- lapply(dcr2_cisNAT_duplex_files, read_tsv)
# names(dcr2_cisNAT_duplexes_list) <- gsub(".cisNAT_duplexes.tsv", "", dcr2_cisNAT_duplex_files)
ago2_cisNAT_duplex_files <- list.files(pattern = "ago2.*cisNAT_duplexes.tsv")
#ago2_cisNAT_duplex_files <- list.files(pattern = "ago2_Dmel.*cisNAT_duplexes.tsv")
print("ago2 cisNAT duplex files:")
print(ago2_cisNAT_duplex_files)
ago2_cisNAT_duplexes_list <- lapply(ago2_cisNAT_duplex_files, read_tsv)
names(ago2_cisNAT_duplexes_list) <- gsub(".cisNAT_duplexes.tsv", "", ago2_cisNAT_duplex_files)

print("Loaded cisNAT duplex quantification files:")
print(names(wt_cisNAT_duplexes_list))
#print(names(dcr2_cisNAT_duplexes_list))
print(names(ago2_cisNAT_duplexes_list))


#combine the dataframe in each list by chr, start, end and add _rep1, _rep2, etc. to the end of the columns
wt_cisNAT_duplexes <- wt_cisNAT_duplexes_list %>%
    reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    replace_na(list(rpm_adj_rep1 = 0, rpm_adj_rep2 = 0, rpm_adj_rev_rep1 = 0, rpm_adj_rev_rep2 = 0)) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, rpm_adj_avg, rpm_adj_rev_avg)
# dcr2_cisNAT_duplexes <- dcr2_cisNAT_duplexes_list %>%
#     reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%

#     mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
#            rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
#     select(chr, start, end, rpm_adj_avg, rpm_adj_rev_avg)
ago2_cisNAT_duplexes <- ago2_cisNAT_duplexes_list %>%
    reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    replace_na(list(rpm_adj_rep1 = 0, rpm_adj_rep2 = 0, rpm_adj_rev_rep1 = 0, rpm_adj_rev_rep2 = 0)) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, rpm_adj_avg, rpm_adj_rev_avg)


#combine wt and ago2
wt_ago2_cisNAT_duplexes <- wt_cisNAT_duplexes %>%
    inner_join(ago2_cisNAT_duplexes, by = c("chr", "start", "end"), suffix = c("_wt", "_ago2")) %>%
    #replace 0 with 0.1 to avoid infinite fold change values
    mutate(rpm_adj_avg_wt = ifelse(rpm_adj_avg_wt == 0, 0.1, rpm_adj_avg_wt),
           rpm_adj_rev_avg_wt = ifelse(rpm_adj_rev_avg_wt == 0, 0.1, rpm_adj_rev_avg_wt),
           rpm_adj_avg_ago2 = ifelse(rpm_adj_avg_ago2 == 0, 0.1, rpm_adj_avg_ago2),
           rpm_adj_rev_avg_ago2 = ifelse(rpm_adj_rev_avg_ago2 == 0, 0.1, rpm_adj_rev_avg_ago2)) %>%
    replace_na(list(rpm_adj_avg_wt = 0.1, rpm_adj_rev_avg_wt = 0.1, rpm_adj_avg_ago2 = 0.1, rpm_adj_rev_avg_ago2 = 0.1)) %>%
    mutate(wt_ago_fc_5p = rpm_adj_avg_wt/rpm_adj_avg_ago2,
           wt_ago_fc_3p = rpm_adj_rev_avg_wt/rpm_adj_rev_avg_ago2)

wt_ago2_cisNAT_duplexes_sample <- wt_ago2_cisNAT_duplexes %>%
    sample_n(1000)

p <- ggplot(wt_ago2_cisNAT_duplexes_sample, aes(x = wt_ago_fc_5p, y = wt_ago_fc_3p)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "red") +
    geom_point() +
    scale_x_log10() +
    scale_y_log10() +
    ggtitle("cisNAT Duplexes: WT vs ago2") +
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

ggsave("cisNAT_duplex_strand_expression_wt_ago2.pdf", p, width = 8, height = 6)


