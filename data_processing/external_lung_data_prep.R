library(tidyverse)
library(Biostrings)
prefix = "data_processing/shortbred_analysis/"

get_mode <- function(x) {
  ux <- unique(na.omit(x))
  ux[which.max(tabulate(match(x, ux)))]
}


#Derosa et al. Cell 2024 NSCLC cohort (PRJNA1023797), one shortbred output per sample
#reads are single-end (library_layout SINGLE in the ENA run table), so shortbred was run on that single read file
lung <- list.files("data/derosa_shortbred_results/", pattern = "_butyrate.txt", full.names = TRUE) %>%
  map_dfr(function(f) read.delim(f) %>% mutate(sample_id = gsub("_butyrate.txt", "", basename(f))))
#ENA run table for PRJNA1023797 (run -> patient alias)
d_runs <- read.delim("data/derosa_ena_run_table.tsv")
#published clinical table, DS1_oncology_clinical_data_DiscValid.csv from github.com/valerioiebba/TOPOSCORE (commit 46932188)
d_clin <- read.csv("data/derosa_clinical_data.csv", check.names = FALSE)

lung_clinical <- d_runs %>%
  left_join(d_clin, by=c("sample_alias"="Group"))

#every run matches one patient
stopifnot(nrow(lung_clinical) == 499, !anyNA(lung_clinical$Cohort), !any(duplicated(lung_clinical$sample_alias)))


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


# Replace with the path to your FASTA file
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


named_lung <- lung %>%
  left_join(result_df, by=c("Family"="gene_family_id"))

genename_lung <- named_lung %>%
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


#covariates coded as in the mixed solid tumor cohort; blank cells and "NaN" are missing
external_lung <- lung_clinical %>%
  left_join(genename_lung, by=c("run_accession"="sample_id")) %>%
  mutate(across(c(ECOGPS, BMI, Smoking, Histology), ~ na_if(na_if(trimws(as.character(.x)), ""), "NaN")),
         cohort = Cohort,
         age10 = Age/10,
         ecog = suppressWarnings(as.numeric(ECOGPS)),
         bmi = suppressWarnings(as.numeric(BMI)),
         smoking_status = case_when(
           tolower(Smoking) == "never" ~ "Never",
           tolower(Smoking) %in% c("former", "current", "smoker") ~ "Current or Former",
           TRUE ~ NA_character_
         ),
         histology = case_when(
           is.na(Histology) ~ NA_character_,
           grepl("adeno", tolower(Histology)) ~ "adeno",
           grepl("squam", tolower(Histology)) ~ "squamous",
           TRUE ~ "other"
         ),
         log_acoa = log(pyruvate),
         med_p = cut(pyruvate, quantile(pyruvate, probs=seq(0,1,0.5)), c("Below Median", "Above Median"), include.lowest = TRUE),
         tt_os_months = OS,
         event_os = Death,
         tt_pfs_months = PFS,
         pfs_event = PD,
         #missing ecog and smoking imputed to the modal value, missing bmi to the median
         imputed_ecog = ifelse(is.na(ecog), get_mode(ecog), ecog),
         imputed_bmi = ifelse(is.na(bmi), median(bmi, na.rm=T), bmi),
         imputed_smoking_status = factor(ifelse(is.na(smoking_status), get_mode(smoking_status), smoking_status),
                                         levels = c("Never", "Current or Former")),
         histology = factor(histology, levels = c("adeno", "squamous", "other"))) %>%
  select(run_accession, cohort, age10, ecog, imputed_ecog, bmi, imputed_bmi, smoking_status, imputed_smoking_status, histology,
         tt_os_months, event_os, tt_pfs_months, pfs_event, pyruvate, gluatarate, fouraminobutyrate, lysine, log_acoa, med_p) %>%
  arrange(med_p)



write_rds(external_lung, "data/external_lung_metadata.rds")
