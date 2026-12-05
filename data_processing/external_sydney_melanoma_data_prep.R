library(tidyverse)
library(Biostrings)
prefix = "data_processing/shortbred_analysis/"


#Simpson et al. Nat Med 2022 (OpACIN-neo; EGA EGAD00001010028), the 38 Australian patients with a shotgun metagenome, one shortbred output per sample
#reads are paired-end; R1 and R2 were concatenated into one file before shortbred, as in the Snakefile (see shortbred_analysis/shortbred_run_on_folder_sydney.sh)
sydney <- list.files("data/sydney_shortbred_results/", pattern = "_butyrate.txt", full.names = TRUE) %>%
  map_dfr(function(f) read.delim(f) %>% mutate(sample_id = gsub("_butyrate.txt", "", basename(f))))
#pathological response per patient, from Supplementary Table 13 of Simpson et al.
sydney_clinical <- read.delim("data/sydney_melanoma_clinical.tsv")

#every patient has a shortbred result, and every result reports the same marker families
stopifnot(nrow(sydney_clinical) == 38, setequal(unique(sydney$sample_id), sydney_clinical$sample_id),
          length(unique(table(sydney$sample_id))) == 1)


# Function to read FASTA file and process headers
process_fasta_headers <- function(fasta_file) {
  # Read the FASTA file
  fasta_data <- readDNAStringSet(fasta_file)

  # Extract headers
  headers <- names(fasta_data)

  # Split headers and store in a data frame
  split_headers <- strsplit(headers, " ", fixed = TRUE)
  header_df <- data.frame(
    gene_family_id = sapply(split_headers, `[`, 1),
    gene_info = sapply(split_headers, function(x) paste(x[-1], collapse = " ")),
    stringsAsFactors = FALSE
  )

  return(header_df)
}


# Replace with the path to the FASTA file
fasta_file_path <- paste0(prefix, "butyrate_pw_genes_aa_seqs.fa")

# Process the FASTA file
result_df <- process_fasta_headers(fasta_file_path)

pyruvate <- readxl::read_xlsx(paste0(prefix, "genelist.xlsx"), sheet = 1)
glutarate <- readxl::read_xlsx(paste0(prefix, "genelist.xlsx"), sheet = 2)
fouraminobutyrate <- readxl::read_xlsx(paste0(prefix, "genelist.xlsx"), sheet = 3)
lysine <- readxl::read_xlsx(paste0(prefix, "genelist.xlsx"), sheet = 4)

l_pyruvate <- unlist(pyruvate[,1:10], use.names=F)
l_pyruvate <- l_pyruvate[which(!is.na(l_pyruvate))]


l_glutarate <- unlist(glutarate[,1:7], use.names=F)
l_glutarate <- l_glutarate[which(!is.na(l_glutarate))]

l_fouraminobutyrate <- unlist(fouraminobutyrate[,1:3], use.names=F)
l_fouraminobutyrate <- l_fouraminobutyrate[which(!is.na(l_fouraminobutyrate))]

l_lysine <- unlist(lysine[,1:8], use.names=F)
l_lysine <- l_lysine[which(!is.na(l_lysine))]


genelist <- data.frame(rbind(cbind(l_pyruvate, "pyruvate"),
                             cbind(l_glutarate, "gluatarate"),
                             cbind(l_fouraminobutyrate, "fouraminobutyrate"),
                             cbind(l_lysine, "lysine")))
genelist <- genelist %>%
  rename("l_pyruvate" = "gene_family_id","V2" = "gene_path_true") %>%
  mutate(gene_family_id = as.numeric(gene_family_id))


result_df <- result_df %>%
  mutate(gene_family_id = as.numeric(gene_family_id)) %>%
  left_join(genelist)


named_sydney <- sydney %>%
  left_join(result_df, by=c("Family"="gene_family_id"))

genename_sydney <- named_sydney %>%
  mutate(gene_name = if_else(grepl("^[^(\\[]", gene_info), # If string doesn't start with ( or [
                             sub("\\s*\\[.*", "", gene_info), # Remove starting from [
                             gene_info)) %>%
  mutate(gene_name = if_else(grepl("^\\(", gene_name), # If cleaned string starts with (
                             sub("^\\(.*?\\)\\s*", "", gene_name), # Remove the first ()
                             gene_name)) %>%
  mutate(gene_name = sub("\\s*\\(.*", "", gene_name)) %>% # Finally, remove starting from
  mutate(gene_name = sub("\\s*[\\[\\(].*", "", gene_name)) %>%
  group_by(sample_id, gene_path_true) %>%
  dplyr::filter(gene_path_true != "other" & !is.na(gene_path_true)) %>%
  dplyr::summarise(total_count = sum(Count)) %>%
  ungroup() %>%
  pivot_wider(id_cols= sample_id, names_from=gene_path_true, values_from=total_count)


#response: pathological response, NR / R
external_sydney_melanoma <- sydney_clinical %>%
  left_join(genename_sydney, by = "sample_id") %>%
  mutate(response = factor(response, levels = c("NR", "R")),
         response01 = as.integer(response == "R"),
         log_acoa = log(pyruvate)) %>%
  select(sample_id, response, response01, pyruvate, gluatarate, fouraminobutyrate, lysine, log_acoa)

stopifnot(!anyNA(external_sydney_melanoma$pyruvate))



write_rds(external_sydney_melanoma, "data/external_sydney_melanoma_metadata.rds")
