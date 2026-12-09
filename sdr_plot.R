## Initialization
# Clear environment
rm(list = ls())
# Load required packages
suppressPackageStartupMessages(library(tidyverse))
if (packageVersion("dplyr") < "1.1.1") stop("dplyr >= 1.1.1 is required")
if (!requireNamespace("DNAcopy", quietly = T)) stop("Install the Bioconductor package DNAcopy")


## Script variables
min_long_bp <- 1e6 # cutoff length for Long vs. Short sequences
min_evaluable_fraction <- 0.8 # usable depth coverage required when comparing unequal windows
min_scored_windows <- 2 # minimum support for ranking an above-background segment
segmentation_alpha <- 0.01 # sensitivity of CBS change-point detection, not an effect-size cutoff
segmentation_permutations <- 10000
segmentation_seed <- 1 # reproducible CBS permutations
max_candidates <- 5 # maximum number of scaffolds in the candidate PDF
pseudocount <- 0.05 # default pseudocount
shade_min_log2_shift <- 1 # depth shading: minimum segment median above background (1 = two-fold)
shade_min_ygs_shift <- 8 # YGS shading: minimum percentage points above background
shade_max_gap_bp <- 1e6 # merge elevated segments separated by no more than this much scored sequence
shade_min_bp <- 1e6 # minimum shaded length (half the sequence length if shorter)
shade_min_fraction <- 0.5 # minimum fraction of scored sequence in a box that is in elevated segments


## Functions
out_path <- function(outdir, prefix, out_base, ext = "png") {
  file.path(outdir, paste0(prefix, "_", out_base, ".", ext))
}
check_windows <- function(df) {
  if (nrow(df) == 0 || anyNA(df[c("Chr", "Start", "End")]) ||
      any(!is.finite(df$Start) | !is.finite(df$End) |
          df$Start < 0 | df$End <= df$Start)) {
    stop("Missing or invalid window coordinates")
  }
  bad <- df %>% arrange(Chr, Start, End) %>%
    summarize(Overlap = any(Start < lag(cummax(End), default = -Inf)), .by = Chr)
  if (any(bad$Overlap)) stop("Windows must be non-overlapping within each sequence")
  invisible(df)
}
read_ygs <- function(ygs_out) {
  files <- list.files(ygs_out, pattern = "\\.final_result$", full.names = T)
  if (length(files) != 1) stop("YGS directory must contain exactly one .final_result file")
  lines <- trimws(readLines(files))
  rows <- which(str_detect(lines, "^>"))
  if (length(rows) == 0 || rows[1] == 1) stop("YGS table or header is missing")
  txt <- paste(c(lines[rows[1] - 1], lines[rows]), collapse = "\n")
  df <- read_table(I(txt), na = c(".", "NA"), show_col_types = F) %>%
    extract(GI, c("Chr", "Start", "End"),
            regex = "^>(.*):([0-9]+)-([0-9]+)$", remove = F) %>%
    mutate(Chr = str_remove(Chr, "_sliding$"), Start = as.numeric(Start) - 1,
           End = as.numeric(End),
           YGS = if_else(is.finite(VSC_K) & VSC_K > 0 & is.finite(VSC_UK),
                         as.numeric(P_VSC_UK), NA_real_))
  # Convert YGS 1-based inclusive coordinates to the BED convention used by mosdepth
  check_windows(df)
  if (any(df$VSC_UK > df$VSC_K | df$VSC_UK < 0 | df$VSC_K < 0, na.rm = T)) {
    stop("Invalid validated k-mer counts")
  }
  df
}
read_depth <- function(depth_out) {
  sample_df <- read_tsv(file.path(depth_out, "samples.tsv"),
                        col_types = cols(Sample = col_character(), Sex = col_character()))
  if (!all(c("Sample", "Sex") %in% names(sample_df)) ||
      anyDuplicated(sample_df$Sample) ||
      anyNA(sample_df[c("Sample", "Sex")]) ||
      !all(sample_df$Sex %in% c("female", "male"))) {
    stop("samples.tsv must contain unique Sample IDs and female/male Sex values")
  }
  files <- list.files(file.path(depth_out, "mosdepth"),
                      pattern = "\\.regions.bed.gz$", full.names = T)
  if (length(files) == 0) stop("No mosdepth regions BED files found")
  df <- read_tsv(files, col_names = c("Chr", "Start", "End", "Mean_Depth"),
                 id = "Sample", col_types = cols(Chr = col_character(), Start = col_double(),
                                                 End = col_double(), Mean_Depth = col_double())) %>%
    mutate(Sample = str_remove(basename(Sample), "\\.regions.bed.gz$"))
  if (any(!is.finite(df$Mean_Depth) | df$Mean_Depth < 0)) stop("Invalid read depths")
  if (any(!unique(df$Sample) %in% sample_df$Sample)) stop("BED sample IDs missing from samples.tsv")
  df <- df %>% left_join(sample_df %>% select(Sample, Sex), by = "Sample")
  if (!all(c("female", "male") %in% df$Sex)) stop("Depth files must include both sexes")
  walk(split(df, df$Sample), check_windows)
  # A common window grid prevents unequal sample representation within a window
  grids <- df %>% count(Chr, Start, End)
  if (any(grids$n != n_distinct(df$Sample))) stop("All depth samples must have the same window grid")
  df <- df %>% mutate(Window_Length = End - Start,
                      # Sample_Genome_Mean = weighted.mean(Mean_Depth, Window_Length),
                      Sample_Genome_Median = weighted_median(Mean_Depth, Window_Length),
                      .by = Sample)
  if (any(df$Sample_Genome_Median <= 0)) stop("A sample has zero genome-wide depth")
  df %>% mutate(Normalized_Depth = Mean_Depth / Sample_Genome_Median)
}
compare_windows <- function(ygs_df, bias_df, bias_sign, pseudocount) {
  overlaps <- ygs_df %>% select(Chr, Start, End) %>%
    inner_join(bias_df %>% select(Chr, Start, End, Female_Mean_Depth, Male_Mean_Depth),
               by = join_by(Chr, x$Start < y$End, x$End > y$Start),
               suffix = c("_YGS", "_Depth"), relationship = "many-to-many") %>%
    mutate(Overlap_bp = pmin(End_YGS, End_Depth) - pmax(Start_YGS, Start_Depth)) %>%
    filter(is.finite(Female_Mean_Depth), is.finite(Male_Mean_Depth),
           Female_Mean_Depth + Male_Mean_Depth > 0) %>%
    summarize(Depth_Covered_bp = sum(Overlap_bp),
              Female_Mean_Depth = weighted.mean(Female_Mean_Depth, Overlap_bp),
              Male_Mean_Depth = weighted.mean(Male_Mean_Depth, Overlap_bp),
              .by = c(Chr, Start_YGS, End_YGS)) %>%
    rename(Start = Start_YGS, End = End_YGS) %>%
    mutate(Depth_Coverage_Fraction = Depth_Covered_bp / (End - Start),
           Log2_Sex_Ratio = if_else(Depth_Coverage_Fraction >= min_evaluable_fraction,
                                    bias_sign * log2((Female_Mean_Depth + pseudocount) /
                                                       (Male_Mean_Depth + pseudocount)), NA_real_))
  ygs_df %>% left_join(overlaps, by = c("Chr", "Start", "End"))
}
# Use physical window lengths when estimating the center of each segment
weighted_median <- function(x, w) {
  keep <- is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]
  w <- w[keep]
  if (length(x) == 0) return(NA_real_)
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  halfway <- sum(w) / 2
  idx <- which(cumsum(w) >= halfway)[1]
  if (cumsum(w)[idx] == halfway && idx < length(x)) {
    return(mean(x[c(idx, idx + 1)]))
  }
  x[idx]
}
score_regions <- function(df, method) {
  background_df <- df %>% filter(Sequence_Class == "Long", is.finite(Score))
  if (nrow(background_df) == 0) {
    background_df <- df %>% filter(is.finite(Score))
    message(method, ": no scored Long sequences; using all scored sequences for background")
  }
  background <- if (nrow(background_df) > 0) median(background_df$Score) else NA_real_
  spread <- if (nrow(background_df) > 0) mad(background_df$Score) else NA_real_
  noise <- spread
  noise_source <- "Background MAD"
  # Rounded or nearly constant backgrounds can have zero MAD
  if (!is.finite(noise) || noise <= 0) {
    differences <- background_df %>% arrange(Chr, Start) %>%
      mutate(Difference = if_else(Start == lag(End), Score - lag(Score), NA_real_),
             .by = Chr) %>% pull(Difference)
    differences <- differences[is.finite(differences)]
    estimates <- c(mad(differences) / sqrt(2), sd(differences) / sqrt(2),
                   sd(background_df$Score), sd(df$Score[is.finite(df$Score)]))
    sources <- c("Adjacent-difference MAD", "Adjacent-difference SD", "Background SD", "All-score SD")
    usable <- which(is.finite(estimates) & estimates > 0)
    if (length(usable) > 0) {
      noise <- estimates[usable[1]]
      noise_source <- sources[usable[1]]
    } else {
      noise <- NA_real_
      noise_source <- "Unavailable: no score variation"
    }
  }
  settings <- tibble(Method = method, Background = background, MAD = spread,
                     Noise = noise, Noise_Source = noise_source,
                     CBS_Alpha = segmentation_alpha, CBS_Permutations = segmentation_permutations,
                     CBS_Seed = segmentation_seed, Min_Scored_Windows = min_scored_windows,
                     Allow_Single_Window = method == "YGS")
  segments <- tibble(Chr = character(), Method = character(), Start = double(), End = double(),
                     N_Windows = integer(), Above_Background_Windows = integer(),
                     Single_Window_YGS = logical(),
                     Evaluable_bp = double(), Above_Background_bp = double(),
                     Mean_Score = double(), Median_Score = double(),
                     Mean_Excess = double(), Median_Shift = double(),
                     Standardized_Shift = double(), Consistency = double(),
                     Shift_Score = double())
  for (chr in unique(df$Chr)) {
    # Missing windows and coordinate gaps break segments rather than being bridged
    x <- df %>% filter(Chr == chr, is.finite(Score)) %>% arrange(Start) %>%
      mutate(Block = cumsum(Start > lag(End, default = -Inf)))
    if (nrow(x) == 0) next
    for (block in unique(x$Block)) {
      z <- x %>% filter(Block == block) %>% mutate(Window_Length = End - Start)
      z$Segment <- 1L
      if (nrow(z) >= 2 * min_scored_windows && n_distinct(z$Score) > 1) {
        cna <- DNAcopy::CNA(z$Score - background, chrom = rep(1, nrow(z)),
                            maploc = (z$Start + z$End) / 2,
                            data.type = "logratio", presorted = T)
        fit <- DNAcopy::segment(cna, alpha = segmentation_alpha,
                                nperm = segmentation_permutations, min.width = 2, verbose = 0)
        # segRows indexes the input windows, preserving their full BED boundaries
        counts <- fit$segRows[[2]] - fit$segRows[[1]] + 1L
        if (sum(counts) != nrow(z)) stop("CBS segment boundaries do not match input windows")
        z$Segment <- rep(seq_along(counts), counts)
      }
      result <- z %>%
        summarize(Start = min(Start), End = max(End),
                  N_Windows = n(),
                  Above_Background_Windows = sum(Score > background),
                  Evaluable_bp = sum(Window_Length),
                  Above_Background_bp = sum(Window_Length[Score > background]),
                  Mean_Score = weighted.mean(Score, Window_Length),
                  Median_Score = weighted_median(Score, Window_Length),
                  .by = Segment) %>%
        mutate(Chr = chr, Method = method,
               Single_Window_YGS = method == "YGS" & nrow(x) == 1 & N_Windows == 1,
               Mean_Excess = Mean_Score - background,
               Median_Shift = Median_Score - background,
               Standardized_Shift = Median_Shift / noise,
               Consistency = if_else(N_Windows > 1,
                                     Above_Background_bp / Evaluable_bp, NA_real_),
               # Single windows are ranked by elevation and length without a persistence estimate
               # The Mb unit scales the score and does not impose a minimum region length
               Shift_Score = pmax(Standardized_Shift, 0) *
                 sqrt(Evaluable_bp / 1e6) * replace_na(Consistency, 1)) %>%
        select(-Segment)
      segments <- bind_rows(segments, result)
    }
  }
  # These are ranked elevations for review, not significance calls against a fixed cutoff
  regions <- segments %>%
    filter(Single_Window_YGS | (N_Windows >= min_scored_windows &
                                  Above_Background_Windows >= min_scored_windows),
           is.finite(Shift_Score), Median_Shift > 0)
  list(regions = regions, segments = segments, settings = settings)
}
# Display only: keep clearly elevated segments and merge nearby ones into broad boxes
# Unscored stretches are bridged: only scored windows count toward gaps and fractions
shade_regions <- function(segment_df, scored_df, min_shift, sequence_lengths) {
  scored_bp <- function(chr, from, to) {
    inside <- scored_df$Chr == chr & scored_df$Start >= from & scored_df$End <= to
    sum(scored_df$End[inside] - scored_df$Start[inside])
  }
  segment_df %>%
    filter(Median_Shift >= min_shift) %>%
    arrange(Chr, Start) %>%
    mutate(Previous_End = lag(cummax(End)), .by = Chr) %>%
    mutate(Gap_bp = purrr::pmap_dbl(list(Chr, Previous_End, Start), function(chr, from, to) {
      if (is.na(from)) Inf else scored_bp(chr, from, to)
    })) %>%
    mutate(Group = cumsum(Gap_bp > shade_max_gap_bp), .by = Chr) %>%
    summarize(Elevated_bp = sum(End - Start), Start = min(Start), End = max(End),
              .by = c(Chr, Group)) %>%
    mutate(Scored_bp = purrr::pmap_dbl(list(Chr, Start, End), scored_bp)) %>%
    left_join(sequence_lengths, by = "Chr") %>%
    filter(End - Start >= pmin(shade_min_bp, 0.5 * Sequence_Length_bp),
           Elevated_bp / Scored_bp >= shade_min_fraction)
}
# Restrict region annotations to the chromosomes in the current plot/page.
sdr_region_layer <- function(region_df) {
  force(region_df)
  geom_rect(
    data = function(df) semi_join(region_df, distinct(df, Chr), by = "Chr"),
    aes(xmin = Start, xmax = End, ymin = -Inf, ymax = Inf),
    inherit.aes = F, fill = "grey70", color = NA, alpha = 0.3,
    show.legend = F
  )
}
save_plot_pages <- function(plot, filename, chr_ids = unique(plot$data$Chr),
                            width = 11, height = 10, ncol = 4, nrow = 5) {
  if (length(chr_ids) == 0) return(invisible(NULL))
  chr_pages <- split(chr_ids, ceiling(seq_along(chr_ids) / (ncol * nrow)))
  pdf(filename, width = width, height = height, onefile = T)
  on.exit(dev.off())
  for (i in seq_along(chr_pages)) {
    page_df <- plot$data %>% filter(Chr %in% chr_pages[[i]]) %>%
      mutate(Chr = factor(Chr, levels = chr_pages[[i]]))
    p_page <- (plot + page_df) +
      facet_wrap(vars(Chr), scales = "free_x", ncol = ncol, nrow = nrow, drop = F) +
      labs(subtitle = paste("Page", i, "of", length(chr_pages)))
    print(p_page)
  }
  message("Saved: ", filename)
}
save_candidate_pages <- function(candidates, ygs_df, bias_df, sex_df,
                                 ygs_plot, depth_plot, index_plot, normalized_plot, filename) {
  if (nrow(candidates) == 0) return(invisible(NULL))
  pdf(filename, width = 11, height = 13, onefile = T)
  on.exit(dev.off())
  for (i in seq_len(nrow(candidates))) {
    chr <- candidates$Chr[i]
    title <- paste(chr, candidates$Evidence[i], sep = " | ")
    datasets <- list(filter(ygs_df, Chr == chr), filter(bias_df, Chr == chr), filter(bias_df, Chr == chr),
                     filter(sex_df, Chr == chr))
    plots <- list(ygs_plot, depth_plot, index_plot, normalized_plot)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(4, 1)))
    for (j in 1:4) {
      score_col <- c("YGS", "Log2_Sex_Ratio", "Sex_Bias_Index", "Mean_Normalized_Depth")[j]
      usable <- any(is.finite(datasets[[j]][[score_col]]))
      p <- (plots[[j]] + datasets[[j]]) +
        coord_cartesian(xlim = c(0, candidates$Sequence_Length_bp[i])) +
        labs(title = if (j == 1) title else NULL,
             subtitle = if (!usable) {
               "No usable results for this method"
             } else if (j == 1 && sum(is.finite(datasets[[j]]$YGS)) == 1) {
               "Single-window YGS; persistence across windows cannot be assessed"
             } else NULL)
      print(p, newpage = F, vp = grid::viewport(layout.pos.row = j, layout.pos.col = 1))
    }
    grid::popViewport()
  }
  message("Saved: ", filename)
}


## Input
if (interactive()) {
  wd <- "/scratch2/kdeweese/corteva_genome"
  setwd(wd)
  genome_base <- "skinny_kelp"
  target_str <- "target_V"
  # genome_base <- "corteva_v2_final"
  # target_str <- "target_U"
  ygs_out <- file.path("sdr_id_results/ygs_sdr_results", genome_base, target_str)
  depth_out <- file.path("sdr_id_results/depth_sdr_results", genome_base)
  outdir <- "s-latissima-genome-v2"
} else {
  line_args <- commandArgs(trailingOnly = T)
  if (!(length(line_args) %in% 3:4)) {
    stop("Usage: Rscript sdr_plot.R <ygs_out> <depth_out> <outdir>")
  }
  ygs_out <- sub("/+$", "", line_args[1])
  depth_out <- sub("/+$", "", line_args[2])
  outdir <- line_args[3]
  genome_base <- basename(depth_out)
  target_str <- basename(ygs_out)
}
fai_file <- file.path("assemblies", paste0(genome_base, ".fa.fai"))
if (!dir.exists(ygs_out) || !dir.exists(depth_out)) stop("Both results directories must exist")
if (basename(dirname(ygs_out)) != genome_base) stop("YGS and depth assembly labels do not match")
if (!target_str %in% c("target_U", "target_V")) stop("YGS directory must be target_U or target_V")
asm_df <- read_tsv(file.path(depth_out, "assembly_metadata.tsv"),
                   show_col_types = F)
asm_sex <- unique(asm_df$Sex)
if (length(asm_sex) != 1 || is.na(asm_sex) || !asm_sex %in% c("U", "V", "UV")) {
  stop("Assembly metadata must specify one Sex value: U, V or UV")
}
target_sex <- str_remove(target_str, "target_")
if (asm_sex != "UV" && target_sex != asm_sex) stop("YGS target and assembly Sex do not match")
bias_sign <- if (target_sex == "V") -1 else 1
bias_sex <- if (target_sex == "V") "male" else "female"
bias_label <- if (target_sex == "V") "Male / female" else "Female / male"
bias_note <- paste0("Assembly sex: ", asm_sex, "; target: ", target_sex,
                    "; positive = ", bias_sex, " bias")
out_base <- paste(genome_base, target_str, sep = "_")
figures_dir <- file.path(outdir, "figures", "sdr_plots")
tables_dir <- file.path("sdr_id_results", out_base)
dir.create(figures_dir, showWarnings = F, recursive = T)
dir.create(tables_dir, showWarnings = F, recursive = T)


## Read and normalize results
ygs_df <- read_ygs(ygs_out)
depth_df <- read_depth(depth_out)
# Retain sequence IDs present in either method, including Short sequences
sequence_lengths <- bind_rows(select(ygs_df, Chr, End), select(depth_df, Chr, End)) %>%
  summarize(Last_Window_End = max(End), .by = Chr)
if (file.exists(fai_file)) {
  fai <- read_tsv(fai_file, col_names = F,
                  col_types = cols(X1 = col_character(), X2 = col_double())) %>%
    transmute(Chr = as.character(X1), Sequence_Length_bp = as.numeric(X2))
  if (anyDuplicated(fai$Chr) || anyNA(fai) || any(!is.finite(fai$Sequence_Length_bp))) {
    stop("Invalid FASTA index IDs or lengths")
  }
  sequence_lengths <- sequence_lengths %>% left_join(fai, by = "Chr")
  if (anyNA(sequence_lengths$Sequence_Length_bp) ||
      any(sequence_lengths$Sequence_Length_bp < sequence_lengths$Last_Window_End)) {
    stop("FASTA index IDs/lengths do not match the windows")
  }
} else {
  if (!interactive() && length(line_args) == 4) stop("Requested FASTA index does not exist")
  message("Using max(End) across both methods for lengths; complete windows are required")
  sequence_lengths <- sequence_lengths %>% mutate(Sequence_Length_bp = Last_Window_End)
}
sequence_lengths <- sequence_lengths %>%
  mutate(Sequence_Class = if_else(Sequence_Length_bp > min_long_bp, "Long", "Short")) %>%
  select(-Last_Window_End)
if (length(intersect(ygs_df$Chr, depth_df$Chr)) == 0) stop("No sequence IDs match between methods")
ygs_df <- left_join(ygs_df, sequence_lengths, by = "Chr")
depth_df <- left_join(depth_df, sequence_lengths, by = "Chr")
sex_df <- depth_df %>%
  summarize(Mean_Normalized_Depth = mean(Normalized_Depth),
            SE_Normalized_Depth = sd(Normalized_Depth) / sqrt(n()),
            n = n(), .by = c(Chr, Start, End, Sex))
bias_df <- sex_df %>%
  summarize(Female_Mean_Depth = mean(Mean_Normalized_Depth[Sex == "female"]),
            Male_Mean_Depth = mean(Mean_Normalized_Depth[Sex == "male"]),
            .by = c(Chr, Start, End)) %>%
  # mutate(Log2_Sex_Ratio = if_else(Female_Mean_Depth + Male_Mean_Depth > 0,
  mutate(Log2_Sex_Ratio = if_else(Female_Mean_Depth + Male_Mean_Depth >= 0.2,
                                  bias_sign * log2((Female_Mean_Depth + pseudocount) /
                                                     (Male_Mean_Depth + pseudocount)), NA_real_),
         # Bounded from -1 to 1 without a pseudocount; same sign and depth filter as the log2 ratio
         Sex_Bias_Index = if_else(Female_Mean_Depth + Male_Mean_Depth >= 0.2,
                                  bias_sign * (Female_Mean_Depth - Male_Mean_Depth) /
                                    (Female_Mean_Depth + Male_Mean_Depth), NA_real_),
         Midpoint = (Start + End) / 2) %>%
  left_join(sequence_lengths, by = "Chr")
sex_df <- sex_df %>% mutate(Midpoint = (Start + End) / 2) %>%
  left_join(sequence_lengths, by = "Chr")


## Compare positions using overlap rather than equating window sizes
comparison_windows <- compare_windows(ygs_df, bias_df, bias_sign, pseudocount)


## Detect sustained regions independently in each method
set.seed(segmentation_seed)
ygs_scan <- score_regions(ygs_df %>% mutate(Score = YGS), "YGS")
depth_scan <- score_regions(bias_df %>% mutate(Score = Log2_Sex_Ratio), "Depth")
segments <- bind_rows(ygs_scan$segments, depth_scan$segments)
regions <- bind_rows(ygs_scan$regions, depth_scan$regions)
settings <- bind_rows(ygs_scan$settings, depth_scan$settings) %>%
  mutate(Min_Long_bp = min_long_bp, Pseudocount = pseudocount,
         Min_Overlap_Coverage = min_evaluable_fraction)
ygs_summary <- ygs_df %>%
  mutate(Valid_Counts = is.finite(VSC_K) & is.finite(VSC_UK)) %>%
  summarize(YGS_Windows = n(), YGS_Scored_Windows = sum(is.finite(YGS)),
            YGS_Mean = if (any(is.finite(YGS))) mean(YGS[is.finite(YGS)]) else NA_real_,
            Validated_kmers = sum(VSC_K[Valid_Counts]),
            Unmatched_validated_kmers = sum(VSC_UK[Valid_Counts]), .by = Chr) %>%
  mutate(YGS_Pooled = if_else(Validated_kmers > 0,
                              100 * Unmatched_validated_kmers / Validated_kmers, NA_real_))
depth_summary <- bias_df %>%
  summarize(Depth_Windows = n(), Depth_Scored_Windows = sum(is.finite(Log2_Sex_Ratio)),
            Depth_Mean_Bias = if (any(is.finite(Log2_Sex_Ratio))) {
              mean(Log2_Sex_Ratio[is.finite(Log2_Sex_Ratio)])
            } else NA_real_,
            Female_Mean_Depth = weighted.mean(Female_Mean_Depth, End - Start),
            Male_Mean_Depth = weighted.mean(Male_Mean_Depth, End - Start), .by = Chr) %>%
  mutate(Depth_Pooled_Bias = if_else(Female_Mean_Depth + Male_Mean_Depth > 0,
                                     bias_sign * log2((Female_Mean_Depth + pseudocount) /
                                                        (Male_Mean_Depth + pseudocount)), NA_real_))
support <- regions %>%
  summarize(Region_bp = sum(End - Start), Max_Region_bp = max(End - Start),
            Region_Excess = max(Median_Shift),
            Region_Signal = max(Shift_Score), .by = c(Chr, Method)) %>%
  pivot_wider(names_from = Method, values_from = c(Region_bp, Max_Region_bp, Region_Excess, Region_Signal),
              names_glue = "{Method}_{.value}")
# Preserve a stable schema even when one or both methods detect no regions
for (method in c("YGS", "Depth")) {
  for (metric in c("Region_bp", "Max_Region_bp", "Region_Excess", "Region_Signal")) {
    name <- paste(method, metric, sep = "_")
    if (!name %in% names(support)) support[[name]] <- numeric(nrow(support))
  }
}
concordance <- regions %>% filter(Method == "YGS") %>% select(Chr, Start, End) %>%
  inner_join(regions %>% filter(Method == "Depth") %>% select(Chr, Start, End),
             by = join_by(Chr, x$Start < y$End, x$End > y$Start),
             suffix = c("_YGS", "_Depth"), relationship = "many-to-many") %>%
  summarize(Concordant_Region_bp = sum(pmin(End_YGS, End_Depth) - pmax(Start_YGS, Start_Depth)),
            .by = Chr)
sequence_summary <- sequence_lengths %>%
  left_join(ygs_summary, by = "Chr") %>% left_join(depth_summary, by = "Chr") %>%
  left_join(support, by = "Chr") %>% left_join(concordance, by = "Chr") %>%
  mutate(across(matches("_(Region_bp|Max_Region_bp|Region_Excess|Region_Signal)$"), ~ replace_na(.x, 0)),
         Concordant_Region_bp = replace_na(Concordant_Region_bp, 0),
         YGS_Candidate = YGS_Region_bp > 0, Depth_Candidate = Depth_Region_bp > 0,
         YGS_Status = case_when(is.na(YGS_Windows) ~ "Missing",
                                YGS_Scored_Windows == 1 ~ "Single-window",
                                YGS_Scored_Windows < min_scored_windows ~ "Insufficient windows",
                                T ~ "Scored"),
         Depth_Status = case_when(is.na(Depth_Windows) ~ "Missing",
                                  Depth_Scored_Windows < min_scored_windows ~ "Insufficient windows",
                                  T ~ "Scored"),
         Evidence = case_when(
           YGS_Candidate & Depth_Candidate & Concordant_Region_bp > 0 ~ "Both",
           YGS_Candidate & Depth_Candidate ~ "Both, separate regions",
           YGS_Candidate & Depth_Status != "Scored" ~ "YGS, depth unassessed",
           Depth_Candidate & !YGS_Status %in% c("Scored", "Single-window") ~ "Depth, YGS unassessed",
           YGS_Candidate ~ "YGS only", Depth_Candidate ~ "Depth only",
           !YGS_Status %in% c("Scored", "Single-window") & Depth_Status != "Scored" ~ "Insufficient data",
           T ~ "No ranked elevation"),
         Evidence = if_else(YGS_Status == "Single-window",
                            paste(Evidence, "Single-window YGS", sep = "; "), Evidence),
         Candidate = YGS_Candidate | Depth_Candidate,
         # Combine the strongest background-relative segment score from each method
         Candidate_Score = YGS_Region_Signal + Depth_Region_Signal,
         Assembly_Sex = asm_sex, Target_Sex = target_sex)
candidates <- sequence_summary %>% filter(Candidate) %>%
  arrange(desc(Candidate_Score), Chr) %>% mutate(Candidate_Rank = row_number())
selected <- candidates %>% slice_head(n = max_candidates)
sequence_summary <- sequence_summary %>%
  left_join(select(candidates, Chr, Candidate_Rank), by = "Chr") %>%
  mutate(Selected_For_Plot = Chr %in% selected$Chr)


## Tables use 0-based half-open coordinates throughout
write_tsv(ygs_df, file.path(tables_dir, "ygs_windows.tsv"))
write_tsv(bias_df, file.path(tables_dir, "depth_windows.tsv"))
write_tsv(comparison_windows, file.path(tables_dir, "comparison_windows.tsv"))
write_tsv(sequence_summary, file.path(tables_dir, "sequence_summary.tsv"))
write_tsv(candidates, file.path(tables_dir, "candidates.tsv"))
write_tsv(regions, file.path(tables_dir, "candidate_regions.tsv"))
write_tsv(segments, file.path(tables_dir, "segments.tsv"))
write_tsv(settings, file.path(tables_dir, "selection_settings.tsv"))


## Plots
cutoff_label <- paste0(format(min_long_bp * 1e-6, trim = T), " Mb")
all_title <- paste0("Long sequences (> ", cutoff_label, ")")
ratio_limit <- max(1, abs(bias_df$Log2_Sex_Ratio[is.finite(bias_df$Log2_Sex_Ratio)]))
ratio_limits <- c(-ratio_limit, ratio_limit)
# All segments are used so that short pieces between unscored windows are not lost
ygs_shade <- shade_regions(ygs_scan$segments, filter(ygs_df, is.finite(YGS)),
                           shade_min_ygs_shift, sequence_lengths)
depth_shade <- shade_regions(depth_scan$segments, filter(bias_df, is.finite(Log2_Sex_Ratio)),
                             shade_min_log2_shift, sequence_lengths)
p_ygs <- ggplot(ygs_df, aes(x = Start, y = YGS, color = YGS)) +
  sdr_region_layer(ygs_shade) +
  geom_segment(aes(xend = End, yend = YGS), linewidth = 1, na.rm = T) +
  geom_hline(yintercept = ygs_scan$settings$Background, color = "grey60", na.rm = T) +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = "Validated single-copy unmatched k-mers (%)", limits = c(0, 100)) +
  scale_color_gradient(low = "black", high = "red", limits = c(0, 100), name = "%") +
  theme_bw()
p_log2ratio <- ggplot(bias_df, aes(x = Midpoint, y = Log2_Sex_Ratio, color = Log2_Sex_Ratio)) +
  sdr_region_layer(depth_shade) +
  geom_hline(yintercept = depth_scan$settings$Background, color = "grey60", na.rm = T) +
  geom_point(size = 0.3, na.rm = T) +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = str_wrap(paste0("log2(", bias_label, ") normalized depth"), 35),
                     limits = ratio_limits) +
  scale_color_gradient2(name = str_wrap(paste(bias_sex, "log2 ratio"), 10),
                        high = "red", mid = "black", low = "blue", limits = ratio_limits) +
  labs(caption = bias_note) + theme_bw()
index_formula <- if (target_sex == "V") "(male - female)" else "(female - male)"
p_bias_index <- ggplot(bias_df, aes(x = Midpoint, y = Sex_Bias_Index, color = Sex_Bias_Index)) +
  sdr_region_layer(depth_shade) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_point(size = 0.3, na.rm = T) +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = str_wrap(paste0("Sex bias index ", index_formula, " / (female + male)"), 35),
                     limits = c(-1, 1)) +
  scale_color_gradient2(name = str_wrap(paste(bias_sex, "bias index"), 10),
                        high = "red", mid = "black", low = "blue", limits = c(-1, 1)) +
  labs(caption = bias_note) + theme_bw()
p_depth <- ggplot(sex_df, aes(x = Midpoint, y = Mean_Normalized_Depth, color = Sex)) +
  sdr_region_layer(depth_shade) +
  # geom_line(linewidth = 0.3, na.rm = T) +
  geom_point(size = 0.3, na.rm = T) +
  scale_x_continuous(name = "Position (Mb)", labels = ~ .x * 1e-6) +
  scale_y_continuous(name = "Normalized mean read depth", limits = c(0, 5)) +
  scale_color_manual(values = c(female = "#F8766D", male = "#00BFC4"), drop = F) +
  labs(caption = bias_note) + theme_bw()
long_ids <- sequence_lengths %>% filter(Sequence_Class == "Long") %>% pull(Chr)
# The same IDs occupy the same page and facet positions in all four PDFs
for (prefix in c("ygs_all", "depth_all", "depth_log2_all", "depth_bias_index_all")) {
  p <- switch(prefix, ygs_all = p_ygs, depth_all = p_depth,
              depth_log2_all = p_log2ratio, depth_bias_index_all = p_bias_index)
  save_plot_pages(p + labs(title = all_title), out_path(figures_dir, prefix, out_base, "pdf"),
                  chr_ids = long_ids)
}
save_candidate_pages(selected, ygs_df, bias_df, sex_df, p_ygs, p_log2ratio, p_bias_index, p_depth,
                     out_path(figures_dir, "sdr_candidates", out_base, "pdf"))
# Review all Short sequences independently of candidate status
short_ygs <- sequence_summary %>% filter(Sequence_Class == "Short", is.finite(YGS_Pooled))
if (nrow(short_ygs) > 0) {
  p_contigs <- ggplot(short_ygs, aes(x = Sequence_Length_bp*1e-3, y = YGS_Pooled,
                                     size = Validated_kmers, color = YGS_Pooled)) +
    geom_point(aes(shape = YGS_Candidate), alpha = 0.7) +
    scale_shape_manual(name = "Candidate", values = c(`FALSE` = 16, `TRUE` = 17),
                       labels = c(`FALSE` = "No", `TRUE` = "Yes")) +
    scale_x_log10(name = "Sequence length (kb) log scale", labels = scales::label_comma()) +
    scale_y_continuous(name = "Pooled validated single-copy unmatched k-mers (%)", limits = c(0, 100)) +
    scale_size_area(max_size = 7, name = "Validated single-copy k-mers") +
    scale_color_gradient(low = "black", high = "red", limits = c(0, 100), name = "%") +
    labs(title = paste0("Short sequences (<= ", cutoff_label, ")")) + theme_bw()
  ggsave(out_path(figures_dir, "ygs_contigs", out_base), p_contigs, dpi = 300, width = 9, height = 6)
}
short_depth <- sequence_summary %>% filter(Sequence_Class == "Short", is.finite(Depth_Pooled_Bias))
if (nrow(short_depth) > 0) {
  p_depth_contigs <- ggplot(short_depth, aes(x = Sequence_Length_bp*1e-3, y = Depth_Pooled_Bias,
                                             color = Depth_Pooled_Bias)) +
    geom_point(aes(shape = Depth_Candidate), alpha = 0.7) +
    scale_shape_manual(name = "Candidate", values = c(`FALSE` = 16, `TRUE` = 17),
                       labels = c(`FALSE` = "No", `TRUE` = "Yes")) +
    scale_x_log10(name = "Sequence length (kb) log scale", labels = scales::label_comma()) +
    scale_y_continuous(name = paste0("log2(", bias_label, ") pooled normalized depth"), limits = ratio_limits) +
    scale_color_gradient2(high = "red", mid = "black", low = "blue", limits = ratio_limits,
                          name = str_wrap(paste(bias_sex, "log2 ratio"), 10)) +
    labs(title = paste0("Short sequences (<= ", cutoff_label, ")"), caption = bias_note) + theme_bw()
  ggsave(out_path(figures_dir, "depth_contigs", out_base), p_depth_contigs, dpi = 300, width = 9, height = 6)
}
message(nrow(candidates), " sequences with above-background segments; ",
        nrow(selected), " selected for plotting")
message("Tables: ", tables_dir)
