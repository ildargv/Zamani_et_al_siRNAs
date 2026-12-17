suppressPackageStartupMessages({
    library(tidyverse)
})

#Can run with sbatch -c4 -t1:00:00 --mem=32G --account=torch_pr_129_general --wrap="module load r/4.5.1; Rscript $HOME/scripts/cisNAT/histogram_script_dsim.R"
#Load duplexes for each sample

wt_hpRNA_duplex_files <- list.files(pattern = "^wXD1.*hpRNA_duplexes\\.tsv")
ago2_hpRNA_duplex_files <- list.files(pattern = "^ago2.*hpRNA_duplexes\\.tsv")

print("WT hpRNA duplex files:")
print(wt_hpRNA_duplex_files)
wt_hpRNA_duplexes_list <- lapply(wt_hpRNA_duplex_files, read_tsv)
names(wt_hpRNA_duplexes_list) <- gsub(".hpRNA_duplexes.tsv", "", wt_hpRNA_duplex_files)
print("ago2 hpRNA duplex files:")
print(ago2_hpRNA_duplex_files)
ago2_hpRNA_duplexes_list <- lapply(ago2_hpRNA_duplex_files, read_tsv)
names(ago2_hpRNA_duplexes_list) <- gsub(".hpRNA_duplexes.tsv", "", ago2_hpRNA_duplex_files)

#Get number of rows in wt rep 1 and ago 2 rep 2 (selected because they have correct sequencing depth)
wt_hpRNA_duplexes_rows <- nrow(wt_hpRNA_duplexes_list[[1]])
ago2_hpRNA_duplexes_rows <- nrow(ago2_hpRNA_duplexes_list[[2]])
print(paste0("Number of hpRNA duplexes in WT rep 1: ", wt_hpRNA_duplexes_rows))
print(paste0("Number of hpRNA duplexes in ago2 rep 2: ", ago2_hpRNA_duplexes_rows))

#Find lowest number of duplexes in any sample
min_duplexes <- min(c(wt_hpRNA_duplexes_rows, ago2_hpRNA_duplexes_rows))
print(paste0("Minimum number of hpRNA duplexes in any sample: ", min_duplexes))

#Sample min_duplexes number of duplexes from each sample for comparison
set.seed(123)
wt_hpRNA_duplexes_sample <- wt_hpRNA_duplexes_list[[1]] %>% sample_n(min_duplexes)
ago2_hpRNA_duplexes_sample <- ago2_hpRNA_duplexes_list[[2]] %>% sample_n(min_duplexes)

#Histograms from each sample

    sample_name <- names(wt_hpRNA_duplexes_list)[1]
    sample_df <- wt_hpRNA_duplexes_sample
    p <- ggplot(sample_df, aes(x = rpm_ratio)) +
        geom_histogram(bins = 20) +
        ggtitle(paste0("hpRNA Duplexes in ", sub("\\..*", "", sample_name))) +
        xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
        ylab("Count") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_hpRNA_histogram.pdf"), p, width = 8, height = 6)



    sample_name <- names(ago2_hpRNA_duplexes_list)[2]
    sample_df <- ago2_hpRNA_duplexes_sample
    p <- ggplot(sample_df,aes(x=rpm_ratio)) +
        geom_histogram(bins=20) +
        ggtitle(paste0("hpRNA Duplexes in ", sub("\\..*", "", sample_name))) +
        xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
        ylab("Count") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_hpRNA_histogram.pdf"), p, width = 8, height = 6)



#Scatterplots from each sample

    sample_name <- names(wt_hpRNA_duplexes_list)[1]
    sample_df <- wt_hpRNA_duplexes_sample %>%
        filter(rpm_adj > 0 & rpm_adj_rev > 0)
    p <- ggplot(sample_df, aes(x = rpm_adj, y = rpm_adj_rev)) +
        geom_point(alpha = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
        ggtitle(paste0("hpRNA Duplexes in ", sub("\\..*", "", sample_name))) +
        scale_x_log10() +
        scale_y_log10() +
        xlab("Duplex Positive Strand RPM") +
        ylab("Duplex Negative Strand RPM") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_hpRNA_scatter.pdf"), p, width = 8, height = 6)



    sample_name <- names(ago2_hpRNA_duplexes_list)[2]
    sample_df <- ago2_hpRNA_duplexes_sample %>%
        filter(rpm_adj > 0 & rpm_adj_rev > 0)
    p <- ggplot(sample_df, aes(x = rpm_adj, y = rpm_adj_rev)) +
        geom_point(alpha = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
        ggtitle(paste0("hpRNA Duplexes in ", sub("\\..*", "", sample_name))) +
        scale_x_log10() +
        scale_y_log10() +
        xlab("Duplex Positive Strand RPM") +
        ylab("Duplex Negative Strand RPM") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_hpRNA_scatter.pdf"), p, width = 8, height = 6)



#cisNAT
wt_cisNAT_duplex_files <- list.files(pattern = "wXD1.*cisNAT_duplexes\\.tsv")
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
ago2_cisNAT_duplex_files <- list.files(pattern = "^ago2.*cisNAT_duplexes\\.tsv")
#ago2_cisNAT_duplex_files <- list.files(pattern = "ago2_Dmel.*cisNAT_duplexes.tsv")
print("ago2 cisNAT duplex files:")
print(ago2_cisNAT_duplex_files)
ago2_cisNAT_duplexes_list <- lapply(ago2_cisNAT_duplex_files, read_tsv)
names(ago2_cisNAT_duplexes_list) <- gsub(".cisNAT_duplexes.tsv", "", ago2_cisNAT_duplex_files)

print("Loaded cisNAT duplex quantification files:")
print(names(wt_cisNAT_duplexes_list))
#print(names(dcr2_cisNAT_duplexes_list))
print(names(ago2_cisNAT_duplexes_list))

#Get number of rows in each dataframe
wt_cisNAT_duplexes_rows <- nrow(wt_cisNAT_duplexes_list[[1]])
ago2_cisNAT_duplexes_rows <- nrow(ago2_cisNAT_duplexes_list[[2]])
print("Number of cisNAT duplexes in WT samples:")
print(wt_cisNAT_duplexes_rows)
print("Number of cisNAT duplexes in ago2 samples:")
print(ago2_cisNAT_duplexes_rows)

#Find lowest number of duplexes in any sample
min_duplexes <- min(c(wt_cisNAT_duplexes_rows, ago2_cisNAT_duplexes_rows))
print(paste0("Minimum number of cisNAT duplexes in any sample: ", min_duplexes))

#Sample min_duplexes number of duplexes from each sample for comparison
set.seed(123)
wt_cisNAT_duplexes_sample <- wt_cisNAT_duplexes_list[[1]] %>% sample_n(min_duplexes)
ago2_cisNAT_duplexes_sample <- ago2_cisNAT_duplexes_list[[2]] %>% sample_n(min_duplexes)

#Plot Histograms for each sample

    sample_name <- names(wt_cisNAT_duplexes_list)[1]
    sample_df <- wt_cisNAT_duplexes_sample
    p <- ggplot(sample_df, aes(x = rpm_ratio)) +
        geom_histogram(bins = 20) +
        ggtitle(paste0("cisNAT Duplexes in ", sub("\\..*", "", sample_name))) +
        xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
        ylab("Count") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_cisNAT_histogram.pdf"), p, width = 8, height = 6)



    sample_name <- names(ago2_cisNAT_duplexes_list)[2]
    sample_df <- ago2_cisNAT_duplexes_sample
    p <- ggplot(sample_df, aes(x = rpm_ratio)) +
        geom_histogram(bins = 20) +
        ggtitle(paste0("cisNAT Duplexes in ", sub("\\..*", "", sample_name))) +
        xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
        ylab("Count") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_cisNAT_histogram.pdf"), p, width = 8, height = 6)


#Plot scatterplots for each sample

    sample_name <- names(wt_cisNAT_duplexes_list)[1]
    sample_df <- wt_cisNAT_duplexes_sample %>%
        filter(rpm_adj > 0 & rpm_adj_rev > 0)
    p <- ggplot(sample_df, aes(x = rpm_adj, y = rpm_adj_rev)) +
        geom_point(alpha = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
        ggtitle(paste0("cisNAT Duplexes in ", sub("\\..*", "", sample_name))) +
        scale_x_log10() +
        scale_y_log10() +
        xlab("Duplex Positive Strand RPM") +
        ylab("Duplex Negative Strand RPM") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_cisNAT_scatter.pdf"), p, width = 8, height = 6)



    sample_name <- names(ago2_cisNAT_duplexes_list)[2]
    sample_df <- ago2_cisNAT_duplexes_sample %>%
        filter(rpm_adj > 0 & rpm_adj_rev > 0)
    p <- ggplot(sample_df, aes(x = rpm_adj, y = rpm_adj_rev)) +
        geom_point(alpha = 0.5) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
        ggtitle(paste0("cisNAT Duplexes in ", sub("\\..*", "", sample_name))) +
        scale_x_log10() +
        scale_y_log10() +
        xlab("Duplex Positive Strand RPM") +
        ylab("Duplex Negative Strand RPM") +
        theme_minimal()
    ggsave(paste0(sample_name, "_sampled_cisNAT_scatter.pdf"), p, width = 8, height = 6)
