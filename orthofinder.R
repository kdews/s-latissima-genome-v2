## Initialization
# Clear environment
rm(list = ls())
# Required packages
suppressPackageStartupMessages(library(tidyverse, quietly = T, warn.conflicts = F))
library(ape)
library(gridExtra, quietly = T, warn.conflicts = F)
library(ggpubr, quietly = T)
# BiocManager::install("rtracklayer")
library(rtracklayer, quietly = T)


## Functions
# Checks existence of file or directory and errors if FALSE
checkPath <- function(test_path) {
  if (file.exists(test_path)) {
    return(TRUE)
  } else {
    stop(paste0("Cannot follow path (", test_path, ")."))
  }
}
# Parse JGI protein IDs
parseJGI <- function(x) {
  if (grepl("\\|", x)) {
    protein_ID <- unlist(strsplit(x, "\\|"))[3]
  } else {
    protein_ID <- gsub("\\..*", "", x)
  }
  return(protein_ID)
}
# Fix any attribute keys that are "start"
fix_gff_attr <- function(gff_file) {
  fix_gff <- readLines(gff_file)
  fix_gff <- sub("(^|;)start=", "\\1complete_start=", fix_gff)
  return(fix_gff)
}
# Use temporary file to import modified lines as GFF
import_gff3 <- function(mylab, spc_df) {
  gff_file <- spc_df %>%
    filter(Label == mylab) %>%
    pull(Annotation)
  lines <- fix_gff_attr(gff_file)
  tmp <- tempfile(fileext = ".gff3")
  on.exit(unlink(tmp))
  writeLines(lines, tmp)
  # gff3 <- import.gff3(tmp)
  # return(gff3)
  readGFF(tmp, version = 3) %>%
    as.data.frame() %>%
    as_tibble() %>%
    select(where(~ !all(is.na(.x)))) %>%
    mutate(across(where(is.list), ~ map_chr(.x, ~ paste(.x, collapse = ","))),
           across(where(is.character), ~ str_replace(.x, '^"(.*)"$', "\\1")),
           across(where(is.factor), as.character))
    # filter(type == "gene")
}


## Input
if (interactive()) {
  wd <- "/scratch2/kdeweese/corteva_genome"
  setwd(wd)
  # Input genome TSV
  in_tsv <- "s-latissima-genome-v2/genomes_metadata.tsv"
  # Directory containing input protein FASTAs for OrthoFinder
  ortho_dir <- "orthofinder_results"
  # Path to results from OrthoFinder run
  res_dir <- "orthofinder_results/OrthoFinder/Results_Dec07_1"
  # Label with EsV-1-7 annotations
  esv_label <- "roscoff_v2"
  # Output directory
  outdir <- "s-latissima-genome-v2"
} else {
  line_args <- commandArgs(trailingOnly = T)
  in_tsv <- line_args[1]
  ortho_dir <- line_args[2]
  res_dir <- line_args[3]
  esv_label <- line_args[4]
  outdir <- line_args[5]
}
# OrthoFinder species ID file
spc_id_file <- file.path(res_dir, "WorkingDirectory", "SpeciesIDs.txt")


## Import data
# Read OrthoFinder species IDs
checkPath(spc_id_file)
spc_df <- read_lines(spc_id_file) %>%
  str_remove("^\\d+:\\s*") %>%
  tibble("Protein" = .) %>%
  # Parse labels without FASTA extensions
  mutate(Label = basename(Protein),
         Label = gsub("\\.prot\\.faa$", "", Label),
         .before = Protein)
# Read genome metadata table
checkPath(in_tsv)
genome_tab <- read.table(in_tsv, sep = "\t", header = T, fill = NA,
                         comment.char = "", check.names = F)
colnames(genome_tab) <- gsub("#| ", "", colnames(genome_tab))
spc_df <- left_join(spc_df, genome_tab) %>%
  mutate(Annotation = file.path("annotations", paste0(Label, ".gff3")),
         .after = Label)
# Read Orthogroups.tsv result
ortho_tsv <- file.path(res_dir, "Orthogroups", "Orthogroups.tsv")
checkPath(ortho_tsv)
orthos <- read_tsv(ortho_tsv)
colnames(orthos) <- str_remove(colnames(orthos), "\\.prot$")
# Pivot to one row per ortholog
orthos <- orthos %>%
  pivot_longer(-Orthogroup, names_to = "Species", values_to = "Gene") %>%
  separate_longer_delim(Gene, delim = ",") %>%
  mutate(Gene = str_trim(Gene)) %>%
  filter(!is.na(Gene), Gene != "") %>%
  mutate(.row = row_number(), .by = c(Orthogroup, Species)) %>%
  pivot_wider(names_from = Species, values_from = Gene) %>%
  select(-.row)
# Import GFF3s as dataframes
gff_list <- sapply(spc_df$Label, import_gff3, spc_df, simplify = F)
# Get orthologs from species with EsV-1-7 annotations
esv_gff <- gff_list[[esv_label]] %>%
  filter(grepl("EsV-1-7", description, ignore.case = T))
esv_df <- orthos %>%
  left_join(select(esv_gff, c(ID, description)), .,
            by = c("ID" = esv_label)) %>%
  mutate(lindell_v1 = paste0("gene_", str_split_i(lindell_v1, "_", 2))) %>%
  left_join(gff_list[["lindell_v1"]] %>%
              select(ID, product_name),
            by = c("lindell_v1" = "ID")) %>%
  left_join(gff_list[["japonica_li2025"]] %>%
              select(ID, product),
            by = c("japonica_li2025" = "ID"))
sapply(gff_list, function(y) y %>%
         select(where(~ any(str_detect(as.character(.x), "EsV"), na.rm = T))) %>%
         filter(if_any(everything(), ~ grepl("EsV", .x))))

# Keep only ID and protein product columns

map(gff_list, ~ .x %>%
      select(ID, where(~ any(str_detect(as.character(.x), "domain"),
                             na.rm = T))))
