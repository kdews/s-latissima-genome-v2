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
# Usage: Rscript ygs_plot.R <YGS directory or window TSV> <output directory> [min_long_bp] [genome.fai]
# Long/short are size classes, not evidence of chromosome/scaffold status.
# Use an assembly .fai for exact lengths; otherwise max(End) requires all windows.
min_long_bp <- 1e6
fai_file <- NULL
if (interactive()) {
  wd <- "/scratch2/kdeweese/corteva_genome"
  setwd(wd)
  ygs_out <- "sdr_id_results/ygs_sdr_results/japonica_li2025/target_U"
  outdir <- "s-latissima-genome-v2"
} else {
  line_args <- commandArgs(trailingOnly = TRUE)
  if (length(line_args) < 2 || length(line_args) > 4) {
    stop("Usage: Rscript ygs_plot.R <YGS directory or window TSV> <output directory> [min_long_bp] [genome.fai]")
  }
  ygs_out <- line_args[1]
  outdir <- line_args[2]
  if (length(line_args) >= 3) min_long_bp <- as.numeric(line_args[3])
  if (length(line_args) >= 4) fai_file <- line_args[4]
}
stopifnot(length(min_long_bp) == 1, is.finite(min_long_bp), min_long_bp > 0)
if (dir.exists(ygs_out)) {
  ygs_res_file <- list.files(ygs_out, pattern = "\\.final_result$", full.names = TRUE)
} else {
  ygs_res_file <- ygs_out
}
if (length(ygs_res_file) != 1 || !file.exists(ygs_res_file)) {
  stop("Provide one YGS .final_result file, a directory containing exactly one, or a parsed window TSV.")
}

## Output
# Include the target in filenames when results are in a target_U/target_V directory.
input_name <- basename(ygs_out)
genome_base <- if (str_detect(input_name, "^target_")) {
  paste(basename(dirname(ygs_out)), input_name, sep = "_")
} else {
  tools::file_path_sans_ext(input_name)
}
outdir <- file.path(outdir, "figures")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
plot_path <- function(prefix, ext = "png") {
  file.path(outdir, paste0(prefix, "_", genome_base, ".", ext))
}

## Parse windows
lines <- trimws(readLines(ygs_res_file))
if (any(str_detect(lines, "^>"))) {
  first_row <- which(str_detect(lines, "^>"))[1]
  if (first_row == 1) stop("YGS results are missing their column header.")
  result_text <- paste(c(lines[first_row - 1], lines[str_detect(lines, "^>")]),
                       collapse = "\n")
  ygs_df <- read_table(I(result_text), na = c(".", "NA"), show_col_types = FALSE) %>%
    rename_with(~ unname(ygs_cols[.x])) %>%
    relocate(n) %>%
    extract(`Window ID`, into = c("Chr", "Start", "End"),
            regex = "^>(.*):([0-9]+)-([0-9]+)$", remove = FALSE, convert = TRUE) %>%
    mutate(Chr = str_remove(Chr, "_sliding$"))
} else {
  # A window table such as test2.tsv; the sequence summary test.tsv lacks coordinates.
  ygs_df <- read_tsv(ygs_res_file, na = c(".", "NA"), show_col_types = FALSE)
}
required_cols <- c("Chr", "Start", "End", "Validated Single-Copy k-mers",
                   "Validated Single-Copy Unmatched k-mers",
                   "Percent Validated Single-Copy Unmatched k-mers")
if (!all(required_cols %in% names(ygs_df))) {
  stop("Input must contain window coordinates and YGS counts; a sequence mean summary is insufficient.")
}
if (nrow(ygs_df) == 0 || anyNA(ygs_df[c("Chr", "Start", "End")]) ||
    any(!is.finite(ygs_df$Start) | !is.finite(ygs_df$End) |
        ygs_df$Start < 1 | ygs_df$End < ygs_df$Start)) {
  stop("No windows or invalid sequence IDs/window coordinates.")
}
ygs_df <- ygs_df %>%
  mutate(Chr = factor(Chr, levels = unique(Chr))) %>%
  arrange(Chr, Start)

## Classify whole sequences before filtering any windows
sequence_lengths <- ygs_df %>%
  summarize(Sequence_Length_bp = max(End), .by = Chr)
if (!is.null(fai_file)) {
  # Match original FASTA IDs exactly, independent of naming conventions.
  fai <- read_tsv(fai_file, col_names = FALSE, show_col_types = FALSE) %>%
    transmute(Chr = as.character(X1), Sequence_Length_bp = as.numeric(X2))
  if (anyDuplicated(fai$Chr) || anyNA(fai) ||
      any(!is.finite(fai$Sequence_Length_bp) | fai$Sequence_Length_bp <= 0)) {
    stop("FASTA index must have unique IDs and positive lengths.")
  }
  sequence_lengths <- sequence_lengths %>%
    rename(Last_Window_End = Sequence_Length_bp) %>%
    left_join(fai, by = "Chr")
  if (anyNA(sequence_lengths$Sequence_Length_bp) ||
      any(sequence_lengths$Sequence_Length_bp < sequence_lengths$Last_Window_End)) {
    stop("FASTA index IDs/lengths do not match the YGS windows.")
  }
  sequence_lengths <- select(sequence_lengths, -Last_Window_End)
} else {
  message("Using max(End) as sequence length: supply complete windows or an assembly .fai.")
}
# Drop previous annotations when reusing an exported window table.
ygs_df <- ygs_df %>%
  select(-any_of(c("Sequence_Length_bp", "Sequence_Class", "Length_Source"))) %>%
  left_join(sequence_lengths, by = "Chr") %>%
  mutate(Sequence_Class = if_else(Sequence_Length_bp > min_long_bp, "Long", "Short"),
         Length_Source = if (is.null(fai_file)) "max_window_end" else "fai")

# Keep the original mean-window score for candidate selection, excluding missing values.
# Also report a pooled score so tiny windows do not receive equal weight to large ones.
# Summing counts assumes non-overlapping windows, as in the current YGS workflow.
sequence_summary <- ygs_df %>%
  mutate(valid_counts = is.finite(`Validated Single-Copy k-mers`) &
           is.finite(`Validated Single-Copy Unmatched k-mers`)) %>%
  summarize(Sequence_Length_bp = first(Sequence_Length_bp),
            Sequence_Class = first(Sequence_Class),
            Length_Source = first(Length_Source),
            n = n(),
            n_scored = sum(!is.na(`Percent Validated Single-Copy Unmatched k-mers`)),
            mean_YGS = if (n_scored > 0) {
              mean(`Percent Validated Single-Copy Unmatched k-mers`, na.rm = TRUE)
            } else NA_real_,
            n_pooled = sum(valid_counts),
            Validated_kmers = sum(`Validated Single-Copy k-mers`[valid_counts]),
            Unmatched_validated_kmers = sum(
              `Validated Single-Copy Unmatched k-mers`[valid_counts]),
            .by = Chr) %>%
  mutate(pooled_YGS = if_else(Validated_kmers > 0,
                              100 * Unmatched_validated_kmers / Validated_kmers,
                              NA_real_))
# No short sequence is discarded or automatically called an SDR.
ygs_cands <- sequence_summary %>%
  filter(Sequence_Class == "Long", is.finite(mean_YGS)) %>%
  slice_max(mean_YGS, n = 1, with_ties = TRUE)
filt_ygs_df <- ygs_df %>% filter(Chr %in% ygs_cands$Chr)
short_summary <- sequence_summary %>% filter(Sequence_Class == "Short")
write_tsv(sequence_summary, plot_path("ygs_sequence_summary", "tsv"))
write_tsv(ygs_df, plot_path("ygs_windows", "tsv"))

## Plots
cutoff_label <- paste0(format(min_long_bp * 1e-6, trim = TRUE), " Mb")
window_plot <- function(df, title) {
  ggplot(df, aes(x = Start,
                 y = `Percent Validated Single-Copy Unmatched k-mers`,
                 color = `Percent Validated Single-Copy Unmatched k-mers`)) +
    geom_segment(aes(xend = End,
                     yend = `Percent Validated Single-Copy Unmatched k-mers`),
                 linewidth = 1, na.rm = TRUE) +
    facet_wrap(vars(Chr), scales = "free_x") +
    scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
    scale_y_continuous(name = "Validated single-copy unmatched k-mers (%)",
                       limits = c(0, 100)) +
    scale_color_gradient(low = "black", high = "red", limits = c(0, 100), name = "%") +
    labs(title = title) +
    theme_bw()
}
save_plot <- function(plot, prefix, width, height) {
  path <- plot_path(prefix)
  ggsave(path, plot, dpi = 300, width = width, height = height, limitsize = FALSE)
  message("Saved: ", path)
}
long_df <- ygs_df %>% filter(Sequence_Class == "Long")
if (nrow(long_df) > 0) {
  p_all <- window_plot(long_df, paste0("Long sequences (> ", cutoff_label, ")"))
  save_plot(p_all, "ygs_all", 11, max(8, 1.6 * ceiling(n_distinct(long_df$Chr) / 4)))
} else {
  message("No sequences longer than ", cutoff_label, "; skipping long-sequence plot.")
}
if (nrow(filt_ygs_df) > 0) {
  p_cand <- window_plot(filt_ygs_df, "Candidate long sequences by highest mean window YGS")
  save_plot(p_cand, "ygs_candidate", 7, max(5, 1.6 * ceiling(nrow(ygs_cands) / 3)))
} else {
  message("No scored long sequences; skipping candidate plot.")
}
if (nrow(short_summary) > 0) {
  # One point per short sequence; k-mer counts show how much evidence supports its score.
  p_contigs <- ggplot(short_summary,
                      aes(x = Sequence_Length_bp, y = pooled_YGS,
                          size = Validated_kmers, color = pooled_YGS)) +
    geom_point(alpha = 0.7, na.rm = TRUE) +
    scale_x_log10(name = "Sequence length (bp; log scale)", labels = scales::label_comma()) +
    scale_y_continuous(name = "Pooled validated single-copy unmatched k-mers (%)",
                       limits = c(0, 100)) +
    scale_size_area(max_size = 7, name = "Validated single-copy k-mers") +
    scale_color_gradient(low = "black", high = "red", limits = c(0, 100), name = "%") +
    labs(title = paste0("Short sequences (<= ", cutoff_label, ")"),
         subtitle = "One point per sequence; IDs and scores in the sequence summary TSV",
         caption = paste(sum(short_summary$Validated_kmers == 0),
                         "sequences have no usable validated single-copy k-mers and no pooled score.")) +
    theme_bw()
  save_plot(p_contigs, "ygs_contigs", 9, 6)
} else {
  message("No short sequences; skipping contig plot.")
}
