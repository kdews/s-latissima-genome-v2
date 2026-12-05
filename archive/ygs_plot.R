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
min_long_bp <- 1e6 # cutoff length for chromosomes vs. contigs

## Functions
out_path <- function(outdir, prefix, out_base, ext = "png") {
  if (is.null(out_base)) {
    file.path(outdir, paste0(prefix, ".", ext))
  } else {
    file.path(outdir, paste0(prefix, "_", out_base, ".", ext))
  }
}
window_plot <- function(df, title, ncol = NULL, nrow = NULL) {
  ggplot(df, aes(x = Start,
                 y = `Percent Validated Single-Copy Unmatched k-mers`,
                 color = `Percent Validated Single-Copy Unmatched k-mers`)) +
    geom_segment(aes(xend = End,
                     yend = `Percent Validated Single-Copy Unmatched k-mers`),
                 linewidth = 1, na.rm = T) +
    facet_wrap(vars(Chr), scales = "free_x", ncol = ncol, nrow = nrow) +
    scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
    scale_y_continuous(name = "Validated single-copy unmatched k-mers (%)",
                       limits = c(0, 100)) +
    scale_color_gradient(low = "black", high = "red", limits = c(0, 100), name = "%") +
    labs(title = title) +
    theme_bw()
}
save_plot <- function(plot, outdir, prefix, out_base, width, height) {
  path <- out_path(outdir, prefix, out_base)
  ggsave(path, plot, dpi = 300, width = width, height = height, limitsize = F)
  message("Saved: ", path)
}
save_plot_pages <- function(df, title, outdir, prefix, out_base,
                            width = 11, height = 10, ncol = 4, nrow = 5) {
  chr_ids <- unique(df$Chr)
  chr_pages <- split(chr_ids, ceiling(seq_along(chr_ids) / (ncol * nrow)))
  path <- out_path(outdir, prefix, out_base, "pdf")
  pdf(path, width = width, height = height, onefile = T)
  on.exit(dev.off())
  for (i in seq_along(chr_pages)) {
    page_df <- df %>% filter(Chr %in% chr_pages[[i]])
    p_page <- window_plot(page_df, title, ncol = ncol, nrow = nrow) +
      labs(subtitle = paste("Page", i, "of", length(chr_pages)))
    print(p_page)
  }
  message("Saved: ", path)
}

## Input
# Only take command line input if not running interactively
if (interactive()) {
  # Set working directory
  wd <- "/scratch2/kdeweese/corteva_genome"
  setwd(wd)
  # YGS results directory
  ygs_out <- "sdr_id_results/ygs_sdr_results/corteva_v2_ha/target_U"
  # ygs_out <- "sdr_id_results/ygs_sdr_results/skinny_kelp/target_V"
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
} else {
  stop("YGS results directory (", ygs_out, ") does not exist")
}
target_str <- basename(ygs_out) # parse 'target_U/V'
genome_base <- basename(dirname(ygs_out)) # parse genome label
# Locate FASTA index file (.fai) for genome
fai_file <- file.path("assemblies", paste0(genome_base, ".fa.fai"))

## Output
out_base <- paste(genome_base, target_str, sep = "_") # name with 'genome_target'
# Create 'figures' output directory
outdir <- file.path(outdir, "figures")
dir.create(outdir, showWarnings = F, recursive = T)

## Analysis
# Read YGS results table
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
# Classify whole sequences before filtering any windows
sequence_lengths <- ygs_df %>%
  summarize(Sequence_Length_bp = max(End), .by = Chr)
if (!is.null(fai_file) && file.exists(fai_file)) {
  message("Using FASTA index file: ", fai_file, "\n")
  # Match original FASTA IDs exactly
  fai <- read_tsv(fai_file, col_names = F, show_col_types = F) %>%
    transmute(Chr = as.character(X1), Sequence_Length_bp = as.numeric(X2))
  sequence_lengths <- sequence_lengths %>%
    rename(Last_Window_End = Sequence_Length_bp) %>%
    left_join(fai, by = "Chr")
  if (anyNA(sequence_lengths$Sequence_Length_bp) ||
      any(sequence_lengths$Sequence_Length_bp < sequence_lengths$Last_Window_End)) {
    stop("FASTA index IDs/lengths do not match the YGS windows.")
  }
  sequence_lengths <- select(sequence_lengths, -Last_Window_End)
} else {
  message("Using max(End) as sequence length, no assembly FASTA index found.",
          "\n")
}
ygs_df <- ygs_df %>%
  left_join(sequence_lengths, by = "Chr") %>%
  mutate(Sequence_Class = if_else(Sequence_Length_bp > min_long_bp, "Long", "Short"))
# Keep the original mean-window score for candidate selection, excluding missing
# Report pooled YGS value that weights large windows higher
sequence_summary <- ygs_df %>%
  mutate(valid_counts = is.finite(`Validated Single-Copy k-mers`) &
           is.finite(`Validated Single-Copy Unmatched k-mers`)) %>%
  summarize(Sequence_Length_bp = first(Sequence_Length_bp),
            Sequence_Class = first(Sequence_Class),
            n = n(),
            n_scored = sum(!is.na(`Percent Validated Single-Copy Unmatched k-mers`)),
            mean_YGS = if (n_scored > 0) {
              mean(`Percent Validated Single-Copy Unmatched k-mers`, na.rm = T)
            } else NA_real_,
            n_pooled = sum(valid_counts),
            Validated_kmers = sum(`Validated Single-Copy k-mers`[valid_counts]),
            Unmatched_validated_kmers = sum(
              `Validated Single-Copy Unmatched k-mers`[valid_counts]),
            .by = Chr) %>%
  mutate(pooled_YGS = if_else(Validated_kmers > 0,
                              100 * Unmatched_validated_kmers / Validated_kmers,
                              NA_real_))
# No short sequence is discarded or automatically called SDR
ygs_cands <- sequence_summary %>%
  filter(Sequence_Class == "Long", is.finite(mean_YGS)) %>%
  slice_max(mean_YGS, n = 1, with_ties = T)
filt_ygs_df <- ygs_df %>% filter(Chr %in% ygs_cands$Chr)
short_summary <- sequence_summary %>% filter(Sequence_Class == "Short")
# Save tables of YGS results
write_tsv(ygs_df, out_path(ygs_out, "ygs_windows", NULL, "tsv"))
write_tsv(sequence_summary,
          out_path(ygs_out, "ygs_sequence_summary", NULL, "tsv"))

## Plots
cutoff_label <- paste0(format(min_long_bp * 1e-6, trim = T), " Mb")
long_df <- ygs_df %>% filter(Sequence_Class == "Long")
if (nrow(long_df) > 0) {
  save_plot_pages(long_df, paste0("Long sequences (> ", cutoff_label, ")"),
                  outdir, "ygs_all", out_base)
} else {
  message("No sequences longer than ", cutoff_label,
          "; skipping long-sequence plot.")
}
if (nrow(filt_ygs_df) > 0) {
  p_cand <- window_plot(filt_ygs_df,
                        "Candidate long sequences by highest mean window YGS")
  save_plot(p_cand, outdir, "ygs_candidate", out_base, 
            7, max(5, 1.6 * ceiling(nrow(ygs_cands) / 3)))
} else {
  message("No scored long sequences; skipping candidate plot.")
}
if (nrow(short_summary) > 0) {
  # One point per short sequence; k-mer counts show how much evidence supports its score
  p_contigs <- ggplot(short_summary,
                      aes(x = Sequence_Length_bp*1e-3, y = pooled_YGS,
                          size = Validated_kmers, color = pooled_YGS)) +
    geom_point(alpha = 0.7, na.rm = T) +
    scale_x_log10(name = "Sequence length (kb) log scale",
                  labels = scales::label_comma()) +
    scale_y_continuous(name = "Pooled validated single-copy unmatched k-mers (%)",
                       limits = c(0, 100)) +
    scale_size_area(max_size = 7, name = "Validated single-copy k-mers") +
    scale_color_gradient(low = "black", high = "red", limits = c(0, 100),
                         name = "%") +
    labs(title = paste0("Short sequences (<= ", cutoff_label, ")"),
         subtitle = "One point per sequence; IDs and scores in the sequence summary TSV",
         caption = paste(sum(short_summary$Validated_kmers == 0),
                         "sequences have no usable validated single-copy k-mers and no pooled score.")) +
    theme_bw()
  save_plot(p_contigs, outdir, "ygs_contigs", out_base, 9, 6)
} else {
  message("No short sequences; skipping contig plot.")
}
