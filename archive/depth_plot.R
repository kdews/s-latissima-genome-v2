## Initialization
# Clear environment
rm(list = ls())
# Load required packages
suppressPackageStartupMessages(library(tidyverse))

## Script variables
depth_cols <- c("Chr", "Start", "End", "Mean_Depth")
min_long_bp <- 1e6 # cutoff length for chromosomes vs. contigs

## Functions
save_plot_pages <- function(plot, filename, width = 11, height = 10,
                            ncol = 4, nrow = 5) {
  chr_ids <- unique(plot$data$Chr)
  chr_pages <- split(chr_ids, ceiling(seq_along(chr_ids) / (ncol * nrow)))
  pdf(filename, width = width, height = height, onefile = T)
  on.exit(dev.off())
  for (i in seq_along(chr_pages)) {
    page_df <- plot$data %>% filter(Chr %in% chr_pages[[i]])
    p_page <- (plot %+% page_df) +
      facet_wrap(vars(Chr), scales = "free_x", ncol = ncol, nrow = nrow) +
      labs(subtitle = paste("Page", i, "of", length(chr_pages)))
    print(p_page)
  }
  message("Saved: ", filename)
}

## Input
# Only take command line input if not running interactively
if (interactive()) {
  # Set working directory
  wd <- "/scratch2/kdeweese/corteva_genome"
  setwd(wd)
  # Depth results directory
  # depth_out <- "sdr_id_results/depth_sdr_results/corteva_v2_ha"
  # depth_out <- "sdr_id_results/depth_sdr_results/japonica_li2025"
  depth_out <- "sdr_id_results/depth_sdr_results/skinny_kelp"
  # depth_out <- "sdr_id_results/depth_sdr_results/corteva_v2_polished"
  # Output directory
  outdir <- "s-latissima-genome-v2"
} else {
  line_args <- commandArgs(trailingOnly = T)
  depth_out <- line_args[1]
  outdir <- line_args[2]
}
asm_file <- file.path(depth_out, "assembly_metadata.tsv") # assembly metadata
mos_dir <- file.path(depth_out, "mosdepth") # mosdepth results dir
samples_file <- file.path(depth_out, "samples.tsv") # samples table
# Locate regions BED files
regions_bed_files <- list.files(mos_dir, pattern = ".regions.bed.gz$",
                                full.names = T)

genome_base <- basename(depth_out) # parse genome name from results directory
# Locate FASTA index file (.fai) for genome
fai_file <- file.path("assemblies", paste0(genome_base, ".fa.fai"))

## Output
depth_all_plot_file <- paste0("depth_all_", genome_base, ".pdf")
depth_cand_plot_file <- paste0("depth_candidate_", genome_base, ".png")
depth_diff_all_plot_file <- paste0("depth_diff_all_", genome_base, ".pdf")
depth_log2_all_plot_file <- paste0("depth_log2_all_", genome_base, ".pdf")
depth_log2_cand_plot_file <- paste0("depth_log2_candidate_", genome_base, ".png")
if (!dir.exists(outdir)) dir.create(outdir, recursive = T)
if (dir.exists(outdir)) {
  outdir <- file.path(outdir, "figures")
  dir.create(outdir, showWarnings = F, recursive = T)
  depth_all_plot_file <- file.path(outdir, depth_all_plot_file)
  depth_cand_plot_file <- file.path(outdir, depth_cand_plot_file)
  depth_diff_all_plot_file <- file.path(outdir, depth_diff_all_plot_file)
  depth_log2_all_plot_file <- file.path(outdir, depth_log2_all_plot_file)
  depth_log2_cand_plot_file <- file.path(outdir, depth_log2_cand_plot_file)
}


## Analysis
asm_df <- read_tsv(asm_file) # assembly metadata
asm_sex <- unique(asm_df$Sex)
if (length(asm_sex) != 1 || is.na(asm_sex) || !asm_sex %in% c("U", "V", "UV")) {
  stop("Assembly metadata must specify one Sex value: U, V or UV")
}
# Positive values indicate bias toward the assembly sex for U/V assemblies
bias_sign <- if (asm_sex == "V") -1 else 1
bias_label <- if (asm_sex == "V") "Male vs. female" else "Female vs. male"
bias_sex <- if (asm_sex == "V") "male" else "female"
bias_note <- if (asm_sex == "UV") {
  "Positive = female bias; negative = male bias"
} else {
  paste0("Assembly sex: ", asm_sex, "; positive = ", bias_sex, " bias")
}
sample_df <- read_tsv(samples_file) # sample sex information
if (!all(c("female", "male") %in% sample_df$Sex)) {
  stop("Sample metadata must include both female and male samples")
}
# Read depth results table
depth_df <- read_tsv(regions_bed_files, col_names = depth_cols,
                     id = "Sample") %>%
  mutate(Sample = gsub(".regions.bed.gz$", "", basename(Sample)),
         Chr = factor(Chr, levels = unique(Chr)),
         n_Chr = as.integer(Chr),
         Midpoint = (Start + End) / 2,
         Window_Length = End - Start) %>%
  left_join(sample_df) %>%
  # Normalize per sample by genome-wide mean depth
  mutate(Sample_Genome_Mean = weighted.mean(Mean_Depth, w = Window_Length,
                                            na.rm = T),
         Normalized_Depth = Mean_Depth / Sample_Genome_Mean,
         .by = Sample)
# Classify whole sequences before filtering any windows
sequence_lengths <- depth_df %>%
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
    stop("FASTA index IDs/lengths do not match the windows.")
  }
  sequence_lengths <- select(sequence_lengths, -Last_Window_End)
} else {
  message("Using max(End) as sequence length, no assembly FASTA index found.",
          "\n")
}
depth_df <- depth_df %>%
  left_join(sequence_lengths, by = "Chr") %>%
  mutate(Sequence_Class = if_else(Sequence_Length_bp > min_long_bp, "Long", "Short"))

# Normalize per sex by genome-wide mean depth
sex_df <- depth_df %>%
  summarize(Mean_Normalized_Depth = mean(Normalized_Depth, na.rm = T),
            SE_Normalized_Depth = sd(Normalized_Depth, na.rm = T) /
              sqrt(sum(!is.na(Normalized_Depth))),
            n = n_distinct(Sample),
            .by = c(Sex, n_Chr, Chr, Start, End, Midpoint,
                    Sequence_Length_bp, Sequence_Class))
# Calculate sex-based difference in depth per window
bias_df <- sex_df %>%
  summarize(Male_Mean_Depth = mean(Mean_Normalized_Depth[Sex == "male"], na.rm = T),
            Female_Mean_Depth = mean(Mean_Normalized_Depth[Sex == "female"], na.rm = T),
            Sex_Biased_Difference = bias_sign * (Female_Mean_Depth - Male_Mean_Depth),
            Log2_Sex_Ratio = bias_sign * log2((Female_Mean_Depth + 0.05) /
                                                (Male_Mean_Depth + 0.05)),
            .by = c(n_Chr, Chr, Start, End, Midpoint, Sequence_Length_bp,
                    Sequence_Class)
  )
# Summarize every sequence and retain short contigs separately
sequence_summary <- bias_df %>%
  summarize(Sequence_Length_bp = first(Sequence_Length_bp),
            Sequence_Class = first(Sequence_Class),
            n = n(),
            n_scored = sum(is.finite(Log2_Sex_Ratio)),
            mean_bias = if (n_scored > 0) {
              mean(Log2_Sex_Ratio[is.finite(Log2_Sex_Ratio)])
            } else NA_real_,
            Male_Mean_Depth = weighted.mean(Male_Mean_Depth, End - Start, na.rm = T),
            Female_Mean_Depth = weighted.mean(Female_Mean_Depth, End - Start, na.rm = T),
            .by = c(n_Chr, Chr)) %>%
  mutate(Sex_Biased_Difference = bias_sign * (Female_Mean_Depth - Male_Mean_Depth),
         Log2_Sex_Ratio = bias_sign * log2((Female_Mean_Depth + 0.05) /
                                             (Male_Mean_Depth + 0.05)),
         Assembly_Sex = asm_sex,
         Bias_Direction = bias_note)
# Choose candidate long sequences using the assembly-oriented mean window bias
# UV assemblies retain female/male signs and select the strongest bias in either direction
depth_cands <- sequence_summary %>%
  filter(Sequence_Class == "Long", is.finite(mean_bias)) %>%
  mutate(candidate_bias = if (asm_sex == "UV") abs(mean_bias) else mean_bias) %>%
  slice_max(candidate_bias, n = 1, with_ties = T)
short_summary <- sequence_summary %>% filter(Sequence_Class == "Short")
write_tsv(bias_df %>% mutate(Assembly_Sex = asm_sex, Bias_Direction = bias_note),
          file.path(depth_out, "depth_windows.tsv"))
write_tsv(sequence_summary, file.path(depth_out, "depth_sequence_summary.tsv"))
# Filter dataframes
filt_sex_df <- sex_df %>%
  filter(Chr %in% depth_cands$Chr)
filt_bias_df <- bias_df %>%
  filter(Chr %in% depth_cands$Chr)
# Title for sex chromosome candidate plot
if (length(depth_cands$Chr) == 1) {
  cand_ttl <- "Candidate sex chromosome"
} else {
  cand_ttl <- "Candidate sex chromosomes"
}


## Plots
cutoff_label <- paste0(format(min_long_bp * 1e-6, trim = T), " Mb")
long_sex_df <- sex_df %>% filter(Sequence_Class == "Long")
long_bias_df <- bias_df %>% filter(Sequence_Class == "Long")
# Plot normalized female and male mean read depth over windows
p_depth_all <- ggplot(long_sex_df,
                      aes(x = Midpoint, y = Mean_Normalized_Depth,
                          color = Sex)) +
  geom_line(linewidth = 0.3) +
  facet_wrap(vars(Chr), scale = "free_x") +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = "Normalized mean depth per 100-kb window",
                     limits = c(0, 5))
# Plot difference between female and male mean read depth over windows
p_depth_diff_all <- ggplot(long_bias_df,
                           aes(x = Midpoint, y = Sex_Biased_Difference)) +
  geom_line(linewidth = 0.3) +
  facet_wrap(vars(Chr), scale = "free_x") +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = str_wrap(
    paste(bias_label, "difference in normalized mean read depth per 100-kb window"),
    width = 45),
    limits = c(-3, 3))
# Plot log2 ratio between female and male mean read depth over windows
p_log2ratio_all <- ggplot(long_bias_df,
                          aes(x = Midpoint, y = Log2_Sex_Ratio,
                              color = Log2_Sex_Ratio)) +
  geom_point(size = 0.3) +
  facet_wrap(vars(Chr), scale = "free_x") +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = str_wrap(
    paste(bias_label, "log2 ratio of normalized mean read depth per 100-kb window"),
    width = 45)) +
  scale_color_gradient2(name = str_wrap(paste(bias_sex, "log2 ratio"), width = 10),
                        high = "red", mid = "black", low = "blue")
# Plot for candidate chr normalized female and male mean read depth over windows
p_depth_cand <- ggplot(filt_sex_df, aes(x = Midpoint,
                                        y = Mean_Normalized_Depth,
                                        color = Sex)) +
  geom_line(linewidth = 0.3, show.legend = F) +
  facet_grid(cols = vars(Chr), rows = vars(Sex), scale = "free_x") +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = "Normalized mean depth per 100-kb window",
                     limits = c(0, 5))
# Plot for candidate chr log2 ratio between female and male mean read depth over windows
p_log2ratio_cand <- ggplot(filt_bias_df,
                           aes(x = Midpoint, y = Log2_Sex_Ratio,
                               color = Log2_Sex_Ratio)) +
  geom_point(size = 0.3) +
  facet_wrap(vars(Chr), scale = "free_x") +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = str_wrap(
    paste(bias_label, "log2 ratio of normalized mean read depth per 100-kb window"),
    width = 45)) +
  scale_color_gradient2(name = str_wrap(paste(bias_sex, "log2 ratio"), width = 10),
                        high = "red", mid = "black", low = "blue")

# Save plots
if (nrow(long_bias_df) > 0) {
  all_ttl <- paste0("Long sequences (> ", cutoff_label, ")")
  p_depth_all <- p_depth_all + labs(title = all_ttl, caption = bias_note)
  p_depth_diff_all <- p_depth_diff_all + labs(title = all_ttl, caption = bias_note)
  p_log2ratio_all <- p_log2ratio_all + labs(title = all_ttl, caption = bias_note)
  save_plot_pages(p_depth_all, depth_all_plot_file)
  save_plot_pages(p_depth_diff_all, depth_diff_all_plot_file)
  save_plot_pages(p_log2ratio_all, depth_log2_all_plot_file)
} else {
  message("No sequences longer than ", cutoff_label, "; skipping long-sequence plots")
}
if (nrow(depth_cands) > 0) {
  p_depth_cand <- p_depth_cand + labs(title = cand_ttl, caption = bias_note)
  p_log2ratio_cand <- p_log2ratio_cand + labs(title = cand_ttl, caption = bias_note)
  ggsave(depth_cand_plot_file, p_depth_cand, dpi = 300, width = 7, height = 5)
  ggsave(depth_log2_cand_plot_file, p_log2ratio_cand, dpi = 300, width = 7, height = 5)
} else {
  message("No scored long sequences; skipping candidate plots")
}
if (nrow(short_summary) > 0) {
  p_depth_contigs <- ggplot(short_summary,
                            aes(x = Sequence_Length_bp*1e-3, y = Log2_Sex_Ratio,
                                color = Log2_Sex_Ratio)) +
    geom_hline(yintercept = 0, color = "grey70") +
    geom_point(size = 1, alpha = 0.7, na.rm = T) +
    scale_x_log10(name = "Sequence length (kb) log scale",
                  labels = scales::label_comma()) +
    scale_y_continuous(name = str_wrap(
      paste(bias_label, "log2 ratio of normalized mean read depth"), width = 45)) +
    scale_color_gradient2(name = str_wrap(paste(bias_sex, "log2 ratio"), width = 10),
                          high = "red", mid = "black", low = "blue") +
    labs(title = paste0("Short sequences (<= ", cutoff_label, ")"),
         subtitle = "One point per sequence; depths weighted by window length",
         caption = bias_note)
  depth_contigs_plot_file <- file.path(outdir, paste0("depth_contigs_", genome_base, ".png"))
  ggsave(depth_contigs_plot_file, p_depth_contigs, dpi = 300, width = 9, height = 6)
} else {
  message("No short sequences; skipping contig plot")
}
