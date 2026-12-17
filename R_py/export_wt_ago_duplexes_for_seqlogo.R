suppressPackageStartupMessages({
    library(tidyverse)
    #library(ggseqlogo)
})


#Script to export duplexes from ago2 and wt samples

args <- commandArgs(trailingOnly = TRUE)
org <- args[1]

# ## cisNAT -------------------------------------------------------------------------------------------------

#Load combined wt vs ago2 cisNAT duplexes file

if(org == "dsim") {
    wt_cisNAT_duplex_files <- list.files(pattern = "^wXD1.*cisNAT_duplexes.tsv")
    ago2_cisNAT_duplex_files <- list.files(pattern = "^ago2.*cisNAT_duplexes.tsv")
} else if (org == "dmel") {
    wt_cisNAT_duplex_files <- list.files(pattern = "^ago2_het.*cisNAT_duplexes.tsv")
    ago2_cisNAT_duplex_files <- list.files(pattern = "^ago2.*cisNAT_duplexes.tsv")
} else {
    stop("Invalid organism specified. Please use 'dmel' or 'dsim'.")
}

print("WT cisNAT duplex files:")
print(wt_cisNAT_duplex_files)
wt_cisNAT_duplexes_list <- lapply(wt_cisNAT_duplex_files, read_tsv)
names(wt_cisNAT_duplexes_list) <- gsub(".cisNAT_duplexes.tsv", "", wt_cisNAT_duplex_files)

print("ago2 cisNAT duplex files:")
print(ago2_cisNAT_duplex_files)
ago2_cisNAT_duplexes_list <- lapply(ago2_cisNAT_duplex_files, read_tsv)
names(ago2_cisNAT_duplexes_list) <- gsub(".cisNAT_duplexes.tsv", "", ago2_cisNAT_duplex_files)


#combine the dataframe in each list by chr, start, end and add _rep1, _rep2, etc. to the end of the columns
wt_cisNAT_duplexes <- wt_cisNAT_duplexes_list %>%
    purrr::reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, sequence_rep1, sequence_rev_rep1,rpm_adj_avg, rpm_adj_rev_avg)


ago2_cisNAT_duplexes <- ago2_cisNAT_duplexes_list %>%
    purrr::reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, sequence_rep1, sequence_rev_rep1, rpm_adj_avg, rpm_adj_rev_avg)

head(wt_cisNAT_duplexes)
head(ago2_cisNAT_duplexes)

wt_ago2_cisNAT_duplexes <- wt_cisNAT_duplexes %>%
    inner_join(ago2_cisNAT_duplexes, by = c("chr", "start", "end"), suffix = c("_wt", "_ago2")) %>%
    mutate(wt_ago_fc_5p = rpm_adj_avg_wt/rpm_adj_avg_ago2,
           wt_ago_fc_3p = rpm_adj_rev_avg_wt/rpm_adj_rev_avg_ago2,
           sequence = gsub("T","U",sequence_rep1_wt),
           sequence_rev = gsub("T","U",sequence_rev_rep1_wt))
file_name <- paste0(org,"_wt_ago2_cisNAT_duplexes.tsv")
write_tsv(wt_ago2_cisNAT_duplexes, file_name)


#All duplex 

wt_ago2_cisNAT_duplexes_all_plus_bed <- wt_ago2_cisNAT_duplexes %>%
    filter(rpm_adj_avg_ago2 > 1) %>%
    select(chr,start,end,name = rpm_adj_avg_ago2) %>%
    mutate(strand = "+", score = NA,
    end = end + 2) %>%
    select(chr,start,end,name,score,strand)

wt_ago2_cisNAT_duplexes_all_minus_bed <- wt_ago2_cisNAT_duplexes %>%
    filter(rpm_adj_rev_avg_ago2 > 1) %>%
    select(chr,start,end,name = rpm_adj_rev_avg_ago2) %>%
    mutate(strand = "-", score = NA,
    start = start - 2) %>%
    select(chr,start,end,name,score,strand)

wt_ago2_cisNAT_duplexes_all_bed <- rbind(wt_ago2_cisNAT_duplexes_all_plus_bed, wt_ago2_cisNAT_duplexes_all_minus_bed)
file_name_all_duplexes_bed <- paste0(org, "_wt_ago2_ago2_thresh_cisNAT_duplexes.bed")
write_tsv(wt_ago2_cisNAT_duplexes_all_bed, file_name_all_duplexes_bed, col_names = FALSE)

#Guide strand

guide_5p_strand <- wt_ago2_cisNAT_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "guide" & strand_3p_label == "passenger") %>%
    rename(name = rpm_adj_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "+", score = NA,
    end = end + 2) %>%
    select(chr,start,end,name,score,strand)

guide_3p_strand <- wt_ago2_cisNAT_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "passenger" & strand_3p_label == "guide") %>%
    rename(name = rpm_adj_rev_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "-", score = NA,
    start = start - 2) %>%
    select(chr,start,end,name,score,strand)

guide_strand <- rbind(guide_5p_strand, guide_3p_strand) %>%
    arrange(chr,start)

#Passenger strand

passenger_5p_strand <- wt_ago2_cisNAT_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "passenger" & strand_3p_label == "guide") %>%
    rename(name = rpm_adj_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "+", score = NA,
    end = end + 2) %>%
    select(chr,start,end,name,score,strand)

passenger_3p_strand <- wt_ago2_cisNAT_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "guide" & strand_3p_label == "passenger") %>%
    rename(name = rpm_adj_rev_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "-", score = NA,
    start = start - 2) %>%
    select(chr,start,end,name,score,strand)

    passenger_strand <- rbind(passenger_5p_strand, passenger_3p_strand) %>%
    arrange(chr,start)

    guide_strand_file_name <- paste0(org,"_wt_ago2_ago2_thresh_cisNAT_guide_strand.bed")
    passenger_strand_file_name <- paste0(org,"_wt_ago2_ago2_thresh_cisNAT_passenger_strand.bed")
    write_tsv(guide_strand, guide_strand_file_name, col_names = FALSE)
    write_tsv(passenger_strand,passenger_strand_file_name, col_names = FALSE)



## hpRNA -------------------------------------------------------------------------------------------------

#For Dsim
if (org == "dsim") {
    wt_hpRNA_duplex_files <- list.files(pattern = "^wXD1.*hpRNA_duplexes.tsv")


    ago2_hpRNA_duplex_files <- list.files(pattern = "^ago2.*hpRNA_duplexes.tsv")

} else if (org == "dmel") {
    #Exit if dmel since we don't have the same hpRNA duplex quantification files for dmel
    stop("This script is only for Dsim since we don't have the same hpRNA duplex data")

}
print("WT hpRNA duplex files:")
print(wt_hpRNA_duplex_files)
wt_hpRNA_duplexes_list <- lapply(wt_hpRNA_duplex_files, read_tsv)
names(wt_hpRNA_duplexes_list) <- gsub(".hpRNA_duplexes.tsv", "", wt_hpRNA_duplex_files)
print("ago2 hpRNA duplex files:")
print(ago2_hpRNA_duplex_files)
ago2_hpRNA_duplexes_list <- lapply(ago2_hpRNA_duplex_files, read_tsv)
names(ago2_hpRNA_duplexes_list) <- gsub(".hpRNA_duplexes.tsv", "", ago2_hpRNA_duplex_files)

# #combine the dataframe in each list by chr, start, end and add _rep1, _rep2, etc. to the end of the columns
wt_hpRNA_duplexes <- wt_hpRNA_duplexes_list %>%


    purrr::reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, sequence_rep1, sequence_rev_rep1, rpm_adj_avg, rpm_adj_rev_avg)
    head(wt_hpRNA_duplexes)
    print(nrow(wt_hpRNA_duplexes))
ago2_hpRNA_duplexes <- ago2_hpRNA_duplexes_list %>%

    purrr::reduce(inner_join, by = c("chr", "start", "end"), suffix = c("_rep1", "_rep2")) %>%
    mutate(rpm_adj_avg = rowMeans(select(., rpm_adj_rep1, rpm_adj_rep2), na.rm = TRUE),
           rpm_adj_rev_avg = rowMeans(select(., rpm_adj_rev_rep1, rpm_adj_rev_rep2), na.rm = TRUE)) %>%
    select(chr, start, end, sequence_rep1, sequence_rev_rep1, rpm_adj_avg, rpm_adj_rev_avg)
    head(ago2_hpRNA_duplexes)
    print(nrow(ago2_hpRNA_duplexes))

# #Combine wt and ago2 data frames by chr, start, end and add _wt and _ago2 to the end of the columns
wt_ago2_hpRNA_duplexes <- wt_hpRNA_duplexes %>%
    inner_join(ago2_hpRNA_duplexes, by = c("chr", "start", "end"), suffix = c("_wt", "_ago2")) %>%
    mutate(wt_ago_fc_5p = rpm_adj_avg_wt/rpm_adj_avg_ago2,
           wt_ago_fc_3p = rpm_adj_rev_avg_wt/rpm_adj_rev_avg_ago2,
           sequence = gsub("T","U",sequence_rep1_wt),
            sequence_rev = gsub("T","U",sequence_rev_rep1_wt))
file_name <- paste0(org,"_wt_ago2_hpRNA_duplexes.tsv")
write_tsv(wt_ago2_hpRNA_duplexes, file_name)

#All duplex 

wt_ago2_hpRNA_duplexes_all_plus_bed <- wt_ago2_hpRNA_duplexes %>%
    filter(rpm_adj_avg_ago2 > 1) %>%
    select(chr,start,end,name = rpm_adj_avg_ago2) %>%
    mutate(strand = "+", score = NA,
    end = end + 2) %>%
    select(chr,start,end,name,score,strand)

wt_ago2_hpRNA_duplexes_all_minus_bed <- wt_ago2_hpRNA_duplexes %>%
    filter(rpm_adj_rev_avg_ago2 > 1) %>%
    select(chr,start,end,name = rpm_adj_rev_avg_ago2) %>%
    mutate(strand = "-", score = NA,
    start = start - 2) %>%
    select(chr,start,end,name,score,strand)

wt_ago2_hpRNA_duplexes_all_bed <- rbind(wt_ago2_hpRNA_duplexes_all_plus_bed, wt_ago2_hpRNA_duplexes_all_minus_bed)
file_name_all_duplexes_bed <- paste0(org, "_wt_ago2_ago2_thresh_hpRNA_duplexes.bed")
write_tsv(wt_ago2_hpRNA_duplexes_all_bed, file_name_all_duplexes_bed, col_names = FALSE)

#Guide strand

guide_5p_strand <- wt_ago2_hpRNA_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "guide" & strand_3p_label == "passenger") %>%
    rename(name = rpm_adj_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "+", score = NA,
    end = end + 2) %>%
    select(chr,start,end,name,score,strand)

guide_3p_strand <- wt_ago2_hpRNA_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "passenger" & strand_3p_label == "guide") %>%
    rename(name = rpm_adj_rev_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "-", score = NA,
    start = start - 2) %>%
    select(chr,start,end,name,score,strand)

guide_strand <- rbind(guide_5p_strand, guide_3p_strand) %>%
    arrange(chr,start)

#Passenger strand

passenger_5p_strand <- wt_ago2_hpRNA_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "passenger" & strand_3p_label == "guide") %>%
    rename(name = rpm_adj_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "+", score = NA,
    end = end + 2) %>%
    select(chr,start,end,name,score,strand)

passenger_3p_strand <- wt_ago2_hpRNA_duplexes %>%
    mutate(strand_5p_label = ifelse(wt_ago_fc_5p < 0.1, "passenger", "guide"),
            strand_3p_label = ifelse(wt_ago_fc_3p < 0.1,"passenger","guide")) %>%
    filter(strand_5p_label == "guide" & strand_3p_label == "passenger") %>%
    rename(name = rpm_adj_rev_avg_ago2) %>%
    filter(name > 1) %>%
    mutate(strand = "-", score = NA,
    start = start - 2) %>%
    select(chr,start,end,name,score,strand)

    passenger_strand <- rbind(passenger_5p_strand, passenger_3p_strand) %>%
    arrange(chr,start)

    guide_strand_file_name <- paste0(org,"_wt_ago2_ago2_thresh_hpRNA_guide_strand.bed")
    passenger_strand_file_name <- paste0(org,"_wt_ago2_thresh_hpRNA_passenger_strand.bed")
    write_tsv(guide_strand, guide_strand_file_name, col_names = FALSE)
    write_tsv(passenger_strand,passenger_strand_file_name, col_names = FALSE)