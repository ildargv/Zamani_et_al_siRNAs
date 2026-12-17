suppressPackageStartupMessages({
    library(tidyverse)
})

#Can run with sbatch -c4 -t1:00:00 --mem=32G --account=torch_pr_129_general --wrap="module load r/4.5.1; Rscript $HOME/scripts/cisNAT/histogram_script_dmel.R"
#Load duplexes for each sample

#cisNAT only ---------------------------------------------------------------------------

ago2_het_cisNAT_duplex_file <- "ago2_het_Dmel_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.2024.cisNAT_duplexes.tsv"
ago2_mut_cisNAT_duplex_file <- "ago2_Dmel_rep2.trimmed.fa.x_filter_1mm.p20.bed2.rpm.2024.cisNAT_duplexes.tsv"

ago2_mut_cisNAT_duplexes <- read_tsv(ago2_mut_cisNAT_duplex_file)
ago2_het_cisNAT_duplexes <- read_tsv(ago2_het_cisNAT_duplex_file)

#Get number of rows
min_duplexes <- min(c(nrow(ago2_het_cisNAT_duplexes), nrow(ago2_mut_cisNAT_duplexes)))
print(paste0("Minimum number of cisNAT duplexes in any sample: ", min_duplexes))

#Downsample
set.seed(123)
ago2_het_cisNAT_duplexes_sample <- ago2_het_cisNAT_duplexes %>% sample_n(min_duplexes)
ago2_mut_cisNAT_duplexes_sample <- ago2_mut_cisNAT_duplexes %>% sample_n(min_duplexes)

#Histograms
plot_name <- "ago2_het_Dmel_rep2_sampled_cisNAT_histogram.pdf"
p <- ggplot(ago2_het_cisNAT_duplexes_sample, aes(x = rpm_ratio)) +
    geom_histogram(bins = 20) +
    ggtitle("cisNAT Duplexes in ago2_het_Dmel_rep2") +
    xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
    ylab("Count") +
    theme_minimal()
ggsave(plot_name, p, width = 8, height = 6)

plot_name <- "ago2_Dmel_rep2_sampled_cisNAT_histogram.pdf"
p <- ggplot(ago2_mut_cisNAT_duplexes_sample, aes(x = rpm_ratio)) +
    geom_histogram(bins = 20) +
    ggtitle("cisNAT Duplexes in ago2_Dmel_rep2") +
    xlab("Duplex Strand Ratio (Positive Strand RPM / Total RPM)") +
    ylab("Count") +
    theme_minimal()
ggsave(plot_name, p, width = 8, height = 6)

#Scatterplots
plot_name <- "ago2_het_Dmel_rep2_sampled_cisNAT_scatter.pdf"
p <- ggplot(ago2_het_cisNAT_duplexes_sample %>% filter(rpm_adj > 0 & rpm_adj_rev > 0), aes(x = rpm_adj, y = rpm_adj_rev)) +
    geom_point(alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
    ggtitle("cisNAT Duplexes in ago2_het_Dmel_rep2") +
    scale_x_log10() +
    scale_y_log10() +
    xlab("Duplex Positive Strand RPM") +
    ylab("Duplex Negative Strand RPM") +
    theme_minimal()
ggsave(plot_name, p, width = 8, height = 6)

plot_name <- "ago2_Dmel_rep2_sampled_cisNAT_scatter.pdf"
p <- ggplot(ago2_mut_cisNAT_duplexes_sample %>% filter(rpm_adj > 0 & rpm_adj_rev > 0), aes(x = rpm_adj, y = rpm_adj_rev)) +
    geom_point(alpha = 0.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
    ggtitle("cisNAT Duplexes in ago2_Dmel_rep2") +
    scale_x_log10() +
    scale_y_log10() +
    xlab("Duplex Positive Strand RPM") +
    ylab("Duplex Negative Strand RPM") +
    theme_minimal()
ggsave(plot_name, p, width = 8, height = 6)



