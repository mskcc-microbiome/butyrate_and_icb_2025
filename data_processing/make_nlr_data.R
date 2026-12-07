library(tidyverse)

labs_raw <- readxl::read_xlsx("data/io_cohort_clinical_pull_10_13_2026_powerbi.xlsx", sheet = "Labs (hem-coag)") %>% janitor::clean_names()
cleaned_clinical_data <- readRDS("data/updated_clinical_data.rds") %>%
  mutate(mrn = as.character(mrn))

nlr_raw <- labs_raw %>%
  filter(subtest_name %in% c("Lymphocytes", "Neutrophils", "Neutrophil"),
         unit_measure == "10*3/uL") %>%
  mutate(subtest_name = ifelse(subtest_name == "Neutrophil", "Neutrophils", subtest_name),
         performed_date = as.Date(performed_date)) %>%
  select(mrn, performed_date, subtest_name, result_value, unit_measure)


nlr_calculated <- nlr_raw %>%
  group_by(mrn, performed_date) %>%
  summarise(
    has_neutrophil = any(subtest_name == "Neutrophils"),
    has_lymphocyte = any(subtest_name == "Lymphocytes"),
    neutrophil = result_value[subtest_name == "Neutrophils"][1],
    lymphocyte = result_value[subtest_name == "Lymphocytes"][1],
    .groups = "drop"
  ) %>%
  filter(has_neutrophil & has_lymphocyte) %>%
  mutate(nlr = neutrophil / lymphocyte)

nlr_baseline <- nlr_calculated %>%
  left_join(cleaned_clinical_data %>% select(mrn, c1d1, id_int), by = "mrn") %>%
  filter(performed_date <= c1d1) %>%                          # on or before c1d1
  mutate(days_before = as.numeric(c1d1 - performed_date)) %>%
  group_by(mrn) %>%
  slice_min(days_before, with_ties = FALSE) %>%               # closest to c1d1
  ungroup() %>%
  filter(days_before <= 28) %>% #filter for NLR within 28 days of treatment start
  select(id_int, nlr)

saveRDS(nlr_baseline, file = "data/cleaned_data/nlr_baseline.rds")
