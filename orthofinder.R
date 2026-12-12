## Initialization
# Clear environment
rm(list = ls())
# Required packages
# BiocManager::install("rtracklayer")
# BiocManager::install("ComplexHeatmap")
suppressPackageStartupMessages({
  library(rtracklayer)
  library(tidyverse)
  library(ggpubr)
  library(ComplexHeatmap)
})

## Functions
# Import GFF3s
import_gff3 <- function(label) {
  # rename any "start" attribute, which clashes with the start column
  lines <- readLines(file.path("annotations", paste0(label, ".gff3"))) %>%
    sub("(^|;)start=", "\\1complete_start=", .)
  tmp <- tempfile(fileext = ".gff3")
  on.exit(unlink(tmp))
  writeLines(lines, tmp)
  readGFF(tmp, version = 3) %>%
    as.data.frame() %>%
    as_tibble() %>%
    select(where(~ !all(is.na(.x)))) %>%
    mutate(across(where(is.list), ~ {
      .x[lengths(.x) == 0L] <- list(NA_character_)
      stringi::stri_join_list(.x, sep = ",")
    }),
    across(where(is.character), ~ str_replace(.x, '^"(.*)"$', "\\1")),
    across(where(is.factor), as.character))
}

## Input
if (interactive()) {
  wd <- "/scratch2/kdeweese/corteva_genome"
  setwd(wd)
  # Path to results from OrthoFinder run
  res_dir <- "orthofinder_results/OrthoFinder/Results_Dec07_1"
  # Output directory
  outdir <- "s-latissima-genome-v2"
} else {
  line_args <- commandArgs(trailingOnly = T)
  res_dir <- line_args[1]
  outdir <- line_args[2]
}
# OrthoFinder Orthogroups.tsv file
ortho_tsv <- file.path(res_dir, "Orthogroups", "Orthogroups.tsv")
# OrthoFinder species ID file
label_file <- file.path(res_dir, "WorkingDirectory", "SpeciesIDs.txt")
# NCBI Ectocarpus GFF3 used to recover products from legacy locus tags
ncbi_gff <- "GCA_000310025.1.gff3"
stopifnot(file.exists(ortho_tsv, label_file, ncbi_gff), dir.exists(outdir))


## Import data
# Parse OrthoFinder labels to remove FASTA extensions
labels <- read_lines(label_file) %>%
  str_remove("^\\d+:\\s*") %>%
  basename() %>%
  str_remove("\\.prot\\.faa$")
# Import GFF3s as dataframes
gffs <- labels %>%
  set_names() %>%
  map(import_gff3) %>%
  list_rbind(names_to = "Label") %>%
  mutate(.row = row_number())
# Read NCBI products and collect distinct descriptions per locus tag
ncbi_products <- readGFF(ncbi_gff, version = 3, columns = "type",
                         tags = c("locus_tag", "product")) %>%
  as.data.frame() %>%
  as_tibble() %>%
  mutate(across(c(locus_tag, product), ~ na_if(str_trim(.x), ""))) %>%
  filter(type == "mRNA", !is.na(locus_tag), !is.na(product)) %>%
  distinct(locus_tag, product) %>%
  summarise(NCBI_Product = str_c(product, collapse = "; "), .by = locus_tag)
# Match individual Ectocarpus aliases to exact NCBI locus tags
ecto_products <- gffs %>%
  filter(Label == "ectocarpus_liu2024", !is.na(Alias), Alias != "") %>%
  select(.row, Alias) %>%
  separate_longer_delim(Alias, ",") %>%
  mutate(Alias = str_trim(Alias)) %>%
  inner_join(ncbi_products, by = c("Alias" = "locus_tag"),
             relationship = "many-to-one") %>%
  summarise(NCBI_Product = str_c(unique(NCBI_Product), collapse = "; "),
            .by = .row)
# Retain all original features and use NCBI products as a fallback
gffs <- gffs %>%
  left_join(ecto_products, by = ".row", relationship = "one-to-one") %>%
  mutate(across(c(product, product_name, description, NCBI_Product),
                ~ na_if(str_trim(.x), "")),
         Product = coalesce(product, product_name, description, NCBI_Product))

# Standardize product-like fields and retain "Alias" column
genes <- gffs %>% # protein products on "gene" rows
  filter(type == "gene") %>%
  distinct(Label, Gene_ID = ID, Gene_Product = Product)
transcripts <- gffs %>% # protein products on "mRNA/transcript" rows
  filter(type %in% c("mRNA", "transcript")) %>%
  distinct(Label, ID, Gene_ID = Parent, source, Product, start, end) %>%
  left_join(genes, by = c("Label", "Gene_ID"), relationship = "many-to-one") %>%
  mutate(Product = coalesce(Product, Gene_Product))
# Members of orthogroups with any EsV-1-7 annotation, one row per gene
esv_pattern <- regex("\\bEsV-1-7\\b", ignore_case = T)
uninf_pattern <- regex("^(hypothetical|expressed|uncharacterized|partial) protein$",
                       ignore_case = T)
prod_df <- read_tsv(ortho_tsv, show_col_types = F) %>%
  rename_with(~ str_remove(.x, "\\.prot$"), -Orthogroup) %>%
  pivot_longer(-Orthogroup, names_to = "Label", values_to = "ID") %>%
  separate_longer_delim(ID, ",") %>%
  mutate(ID = str_trim(ID)) %>%
  filter(!is.na(ID), ID != "") %>%
  left_join(transcripts, by = c("Label", "ID"), relationship = "many-to-one") %>%
  mutate(EsV = str_detect(coalesce(Product, ""), esv_pattern)) %>%
  filter(any(EsV), .by = Orthogroup) %>%
  mutate(gene_key = coalesce(Gene_ID, sub("\\.\\d+$", "", ID)),
         Product = str_squish(Product)) %>%
  # keep one isoform: EsV hit first, then any product, then longest
  arrange(!EsV, is.na(Product), desc(end - start)) %>%
  distinct(Label, gene_key, .keep_all = T) %>%
  # Remove genomes with no protein product information
  filter(!all(is.na(Product)), .by = Label) %>%
  mutate(Category = case_when(
    EsV & source %in% "manual" ~ "EsV-1-7 manual",
    EsV ~ "EsV-1-7",
    is.na(Product) | str_detect(Product, uninf_pattern) ~ "Uninformative",
    T ~ Product))

# Plot ordering and colors
others <- prod_df %>%
  filter(!Category %in% c("EsV-1-7 manual", "EsV-1-7", "Uninformative")) %>%
  count(Category, sort = T) %>%
  pull(Category)
palette <- c("#D55E00", "#009E73", "#CC79A7", "#E69F00",
             "#56B4E9", "#F0E442", "#000000")
stopifnot(length(others) <= length(palette))
cols <- c("EsV-1-7 manual" = "#08306B",
          "EsV-1-7" = "#0072B2",
          setNames(palette[seq_along(others)], others),
          "Uninformative" = "grey80")
og_levels <- prod_df %>% count(Orthogroup, sort = T) %>% pull(Orthogroup)
manual_only <- prod_df %>%
  summarise(keep = any(Category == "EsV-1-7 manual") &
              !any(Category == "EsV-1-7"), .by = Orthogroup) %>%
  filter(keep) %>%
  pull(Orthogroup)
group_levels <- c("Only manual EsV-1-7", "Automated EsV-1-7 annotation")
plot_df <- prod_df %>%
  mutate(Group = factor(if_else(Orthogroup %in% manual_only,
                                group_levels[1], group_levels[2]), group_levels),
         Orthogroup = factor(Orthogroup, og_levels),
         Category = factor(Category, names(cols)))
# Plot bar graph of orthogroups
# Gene counts
p_count <- ggplot(plot_df, aes(Orthogroup, fill = Category)) +
  geom_bar(position = "stack") +
  scale_fill_manual(values = cols, name = NULL) +
  facet_grid(Label ~ Group, scales = "free_x", space = "free_x") +
  guides(fill = guide_legend(ncol = 3)) +
  labs(x = NULL, y = "Genes") +
  theme_pubr(legend = "bottom", base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
# Gene proportion
p_prop <- ggplot(plot_df, aes(Orthogroup, fill = Category)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = cols, name = NULL) +
  facet_grid(Label ~ Group, scales = "free_x", space = "free_x") +
  guides(fill = guide_legend(ncol = 3)) +
  labs(x = NULL, y = "Proportion of genes") +
  theme_pubr(legend = "bottom", base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))

ggplot(plot_df, aes(x = Label, fill = Category)) +
  geom_bar(position = "stack") +
  scale_fill_manual(values = cols, name = NULL) +
  facet_wrap(~ Group, scales = "free_x", space = "free_x") +
  guides(fill = guide_legend(ncol = 3)) +
  labs(x = NULL, y = "Genes") +
  theme_pubr(legend = "bottom", base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))

# Heatmap
counts <- plot_df %>%
  mutate(gene_key = coalesce(Gene_ID, sub("\\.\\d+$", "", ID))) %>%
  group_by(Orthogroup, Label, gene_key) %>%
  summarise(annot = any(EsV), .groups = "drop") %>%
  count(Orthogroup, Label) %>%
  complete(Orthogroup, Label = unique(plot_df$Label), fill = list(n = 0))
# cluster orthogroups on log counts
mat <- counts %>%
  mutate(v = log2(n + 1)) %>%
  select(Orthogroup, Label, v) %>%
  pivot_wider(names_from = Label, values_from = v) %>%
  tibble::column_to_rownames("Orthogroup") %>%
  as.matrix()
og_order <- rownames(mat)[hclust(dist(mat), method = "average")$order]
p_heat <- counts %>%
  mutate(Orthogroup = factor(Orthogroup, og_order)) %>%
  ggplot(aes(Label, Orthogroup, fill = log2(n + 1))) +
  geom_tile() +
  geom_text(aes(label = n, color = log2(n + 1) > max(log2(n + 1)) / 2),
            size = 2.5, show.legend = FALSE) +
  scale_color_manual(values = c(`FALSE` = "white", `TRUE` = "black")) +
  scale_fill_viridis_c(name = "log2(genes + 1)") +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())
p_heat

# one row per orthogroup x genome: gene count + proportion EsV-1-7 (manual or homology)
summ <- plot_df %>%
  group_by(Group, Orthogroup, Label) %>%
  summarise(n = n(), prop_esv = mean(EsV), .groups = "drop")
# order orthogroups by total gene count across genomes
og_order <- summ %>%
  group_by(Orthogroup) %>%
  summarise(tot = sum(n)) %>%
  arrange(desc(tot)) %>%
  pull(Orthogroup)
summ <- summ %>%
  mutate(Orthogroup = factor(Orthogroup, levels = og_order))
ggplot(summ, aes(Orthogroup, Label, fill = prop_esv)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = n), size = 1.8) +   # gene count
  facet_grid(. ~ Group, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "grey85", high = "#08306B", limits = c(0, 1),
                      name = "Proportion\nEsV-1-7") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5),
        axis.title  = element_blank(),
        strip.background = element_rect(fill = "grey95"))

bubble_df <- plot_df %>%
  summarise(
    n_genes = n_distinct(gene_key),
    n_esv = n_distinct(gene_key[EsV %in% TRUE]),
    .by = c(Group, Orthogroup, Label)
  ) %>%
  mutate(
    prop_esv = n_esv / n_genes,
    Label = factor(Label, levels = rev(sort(unique(Label)))),
    Group = factor(Group, levels = c(
      "Only manual EsV-1-7",
      "Automated EsV-1-7 annotation"
    ))
  )
p_esv_bubbles <- ggplot(bubble_df, aes(Orthogroup, Label)) +
  geom_point(
    aes(size = n_genes, fill = prop_esv),
    shape = 21, colour = "grey40", stroke = 0.2
  ) +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +
  scale_size_area(
    name = "Total genes", max_size = 8,
    breaks = c(1, 5, 10, 25, 50)
  ) +
  scale_fill_gradient(
    name = "EsV-1-7 proportion",
    low = "grey95", high = "#007FAE",
    limits = c(0, 1), labels = scales::label_percent()
  ) +
  labs(x = "Orthogroup", y = NULL) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
    panel.grid.minor = element_blank()
  )
p_esv_bubbles

# Save plots
if (interactive()) {
  print(p_count)
  print(p_prop)
} else {
  ggsave(file.path(outdir, "esv_manual_only_count.pdf"), p_count,
         width = 18, height = 10)
  ggsave(file.path(outdir, "esv_manual_only_proportion.pdf"), p_prop,
         width = 18, height = 10)
}

sets <- prod_df %>%
  filter(Label != "roscoff_v1") %>%
  distinct(Label, Orthogroup) %>%
  with(split(Orthogroup, Label))
m <- make_comb_mat(sets)
draw(UpSet(m,
           comb_order = order(-comb_size(m)),
           top_annotation = upset_top_annotation(m, add_numbers = T),
           right_annotation = upset_right_annotation(m, add_numbers = T)))
