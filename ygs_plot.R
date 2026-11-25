## Initialization
# Clear environment
rm(list = ls())
# Load required packages
suppressPackageStartupMessages(library(tidyverse))

## Script variables
# YGS output columns defined in Carvalho and Clark (2013) supplement:
# https://genome.cshlp.org/content/genome/suppl/2013/09/24/gr.156034.113.DC1/virCAF12_scafs_classification.pdf
ygs_cols <- c(
  GI = "Window ID",
  NUM = "n",
  MAX_K = "Ungapped Window Length (bp)",
  K = "Total Distinct k-mers",
  UK = "Unmatched k-mers",
  SC_K = "Single-Copy k-mers",
  SC_UK = "Single-Copy Unmatched k-mers",
  P_SC_UK = "Percent Single-Copy Unmatched k-mers",
  VSC_K = "Validated Single-Copy k-mers",
  VSC_UK = "Validated Single-Copy Unmatched k-mers",
  P_VSC_UK = "Percent Validated Single-Copy Unmatched k-mers"
)

## Input
# Only take command line input if not running interactively
min_long_bp <- 1e6 # cutoff length for chromosomes vs. contigs
if (interactive()) {
  # Set working directory
  wd <- "/scratch2/kdeweese/corteva_genome"
  setwd(wd)
  # YGS results directory
  # ygs_out <- "sdr_id_results/ygs_sdr_results/corteva_v2_ha/target_U"
  ygs_out <- "sdr_id_results/ygs_sdr_results/japonica_li2025/target_U"
  # Output directory
  outdir <- "s-latissima-genome-v2"
} else {
  line_args <- commandArgs(trailingOnly = T)
  ygs_out <- line_args[1]
  outdir <- line_args[2]
}
# Locate final results file
if (dir.exists(ygs_out)) {
  ygs_res_file <- list.files(ygs_out, pattern = "\\.final_result$", full.names = T)
}


## Output
# Include the target in filenames when results are in a target_U/target_V directory.
input_name <- basename(ygs_out)
genome_base <- if (str_detect(input_name, "^target_")) {
  paste(basename(dirname(ygs_out)), input_name, sep = "_")
} else {
  tools::file_path_sans_ext(input_name)
}
ygs_all_plot_file <- paste0("ygs_all_", genome_base, ".png") # plot image file
ygs_cand_plot_file <- paste0("ygs_candidate_", genome_base, ".png") # plot image file
if (dir.exists(outdir)) {
  outdir <- file.path(outdir, "figures")
  dir.create(outdir, showWarnings = F, recursive = T)
  ygs_all_plot_file <- file.path(outdir, ygs_all_plot_file)
  ygs_cand_plot_file <- file.path(outdir, ygs_cand_plot_file)
}


## Analysis
lines <- trimws(readLines(ygs_res_file))
first_row <- grep("^>", lines)[1]
lines <- paste(c(lines[first_row - 1], grep("^>", lines, value = T)),
               collapse = "\n")
ygs_df <- read_table(lines, na = ".", show_col_types = F) %>%
  rename_with(~ ygs_cols[.x]) %>% # add detailed column names
  relocate(n) %>% # move n column to first
  # Parse window IDs
  separate_wider_delim(`Window ID`, delim = ":",
                       names = c("Chr", "Coordinates"), cols_remove = F) %>%
  separate_wider_delim(Coordinates, delim = "-", names = c("Start", "End")) %>%
  mutate(Start = as.numeric(Start),
         End = as.numeric(End),
         Chr = gsub("^>|_sliding$", "", Chr),
         Chr = factor(Chr, levels = unique(Chr))) %>%
  mutate(n_Chr = cur_group_id(), .by = Chr, .before = Chr) %>%
  mutate(`Ungapped Chr Length (bp)` = sum(`Ungapped Window Length (bp)`,
                                          na.rm = T),
         .by = Chr, .after = `Ungapped Window Length (bp)`) %>%
  mutate(Chr = factor(Chr, levels = unique(Chr))) %>%
  arrange(Chr, Start)
# Choose candidate sex chromosome(s)
ygs_cands <- ygs_df %>%
  summarize(n = n(),
            mean_YGS = sum(`Percent Validated Single-Copy Unmatched k-mers`,
                            na.rm = T)/n,
            .by = Chr) %>%
  filter(mean_YGS == max(mean_YGS, na.rm = T))
filt_ygs_df <- ygs_df %>%
  filter(Chr %in% ygs_cands$Chr)
# Title for sex chromosome candidate plot
if (length(ygs_cands$Chr) == 1) {
  cand_ttl <- "Candidate sex chromosome"
} else {
  cand_ttl <- "Candidate sex chromosomes"
}


## Plots
# Plot windows as line segments faceted by chromosome
p_all <- ggplot(ygs_df,
       aes(x = Start,
           y = `Percent Validated Single-Copy Unmatched k-mers`,
           color = `Percent Validated Single-Copy Unmatched k-mers`)) +
  geom_segment(aes(xend = End,
                   yend = `Percent Validated Single-Copy Unmatched k-mers`),
               linewidth = 1) +
  facet_wrap(vars(Chr), scale = "free_x") +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(limits = c(0, 100)) +
  scale_color_gradient(low = "black", high = "red", name = "%") +
  theme_bw()
# Plot for candidate sex chr only
p_cand <- ggplot(filt_ygs_df,
       aes(x = Start,
           y = `Percent Validated Single-Copy Unmatched k-mers`,
           color = `Percent Validated Single-Copy Unmatched k-mers`)) +
  geom_segment(aes(xend = End,
                   yend = `Percent Validated Single-Copy Unmatched k-mers`),
               linewidth = 1) +
  facet_wrap(vars(Chr), scale = "free_x") +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(limits = c(0, 100)) +
  scale_color_gradient(low = "black", high = "red", name = "%") +
  labs(title = cand_ttl) +
  theme_bw()

# Save plots
ggsave(ygs_all_plot_file, p_all, dpi = 300, width = 11, height = 8)
ggsave(ygs_cand_plot_file, p_cand, dpi = 300, width = 7, height = 5)
cat("Plots saved to:", "\n")
cat(ygs_all_plot_file, "\n")
cat(ygs_cand_plot_file, "\n")

