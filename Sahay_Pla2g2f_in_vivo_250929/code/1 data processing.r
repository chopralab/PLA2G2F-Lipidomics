# clean environment
rm(list=ls())

# import packages
library(dplyr)
library(tidyverse)
library(readxl)
library(writexl)
library(ggplot2)
library(reshape2)

# set WD
getwd()
setwd("")

# read in raw & processed data
data_coltypes = c(rep("text", 6), "numeric", "numeric", "text", "text", 
                 rep("numeric", 4), "text", rep("numeric", 13))
length(data_coltypes)
raw_df <- read_xls("./data/20220613_Cinzia.xls", col_types = data_coltypes)
dim(raw_df) # 3607x28
head(raw_df)

# if a lipid only has NaN or 0 intensity in the samples, remove it from the data
## PC(O-35:0) is the problematic one!!!
colnames(raw_df) # ion intensity are in columns 16:28

remove_nan_zero_rows <- function(df) {
    # Ensure the data is numeric by converting to a matrix
    numeric_cols <- 17:28
    df_numeric <- df[, numeric_cols]
    # Check for NaN or 0 in numeric columns
    df_cleaned <- df[rowSums(sapply(df[, numeric_cols], function(x) is.nan(x) | x == 0)) < ncol(df_numeric)-1, ]
    return(df_cleaned)
}

raw_df_cleaned <- remove_nan_zero_rows(raw_df)

dim(raw_df_cleaned) # 3606x28
filter(raw_df, LipidMolec == "PC(O-35:0)") %>% select(LipidMolec, blank:K3)
filter(raw_df_cleaned, LipidMolec == "PC(O-35:0)") %>% select(LipidMolec, blank:K3) # removed! :D

# get lipid IDs from data
IDs <- raw_df_cleaned %>% 
    select(LipidMolec:TotalGrade) 
dim(IDs) # dim = 3606 15
IDs_unique <- IDs %>% 
    distinct(LipidMolec, .keep_all = TRUE) 
dim(IDs_unique) # dim = 1493 15

# convert remaining NaN to 0
data_noNA <- raw_df_cleaned %>%
    mutate_if(is.numeric, function(x) replace(x, is.nan(x), 0)) # replace NaN values with 0
dim(data_noNA) #3606x28
head(data_noNA)

# sum lipids with identical formulas
# these were assigned different RT times by the software due to broad peaks
new_df <- data_noNA %>% 
    group_by(LipidMolec) %>%
    transmute(Z1_sum = sum(Z1), Z2_sum = sum(Z2), Z3_sum = sum(Z3), Z4_sum = sum(Z4), Z5_sum = sum(Z5), 
              O1_sum = sum(O1), O2_sum = sum(O2), O3_sum = sum(O3), O4_sum = sum(O4),
              K1_sum = sum(K1), K2_sum = sum(K2), K3_sum = sum(K3), blank_sum = sum(blank)) %>%
    distinct(LipidMolec, .keep_all = TRUE) %>%
    ungroup()

colnames(new_df) # replace colnames
colnames(new_df) <- c("LipidMolec", "Z1", "Z2", "Z3", "Z4", "Z5", "O1", "O2", "O3", "O4", "K1", "K2", "K3", "blank")
head(new_df)

# merge IDs back to data
results <- merge(IDs_unique, new_df, by = "LipidMolec") %>%
  dplyr::rename(lipid = 'LipidMolec', type= 'ClassKey')
results_AB <- filter(results, TotalGrade != "C")

dim(results) # 1492 unique lipids
dim(results_AB) # 736 grade A&B lipids

filter(results, str_detect(lipid, "D7")) # standards were not removed yet

# write results
file_outpath = "./data/cleaned/"
dir.create(path = file_outpath, F)

# results <- filter(results, !str_detect(LipidMolec, "D7")) # remove standards
# results_AB <- filter(results_AB, !str_detect(LipidMolec, "D7"))

write_csv(results, paste0(file_outpath, "Pla2g2f_all_lipids.csv"))
write_csv(results_AB, paste0(file_outpath, "Pla2g2f_AB_lipids.csv"))

# see breakdown of number of lipid species detected
functions_filepath = "./code/functions/"
source(paste0(functions_filepath, "lipid breakdown.r")) # load functions

plots_outpath = "./plots/overview/"
dir.create(path = plots_outpath, F)

breakdown_lipids2(results, "All Lipids")
ggsave(paste0(plots_outpath, "all lipids.pdf"), width = 10, height = 10)
ggsave(paste0(plots_outpath, "all lipids.png"), width = 10, height = 10)

breakdown_lipids2(results_AB, "Grade A & B Lipids")
ggsave(paste0(plots_outpath, "grade AB.pdf"), width = 10, height = 10)
ggsave(paste0(plots_outpath, "grade AB.png"), width = 10, height = 10)

# QC bar plot before normalization
## These bar plots show total ion intensity from each class in a stack for each sampmle
## If sample was preweighed/measured before analysis, expect similar total ion intensity across samples
## If samples are similar in nature (e.g. same tissue type), expect similar distribution of lipid classes

# lipid colors
## color palette was generated using https://medialab.github.io/iwanthue/
results$type[results$type == "Ch-D7"] <- "Ch" # remove hyphen

lipid_classes <- unique(results$type)
lipid_classes
length(lipid_classes) # need 27 colors for all lipids

lipid_colors_dict <- c(Cer = "#cba737", CerPE = "#9858cc",  Ch = "#c244a8", #Ch_D7 = "#65bc3f",
                       ChE = "#4ac26f", CL = "#d6417f", DG = "#a2b937", FA = "#5e72dd",
                       GM1 = "#4a8a30", GM2 = "#da7fd6", GM3 = "#7e862b", Hex1Cer = "#5a63a9",
                       Hex2Cer = "#e0812e", LPC = "#4f9ed5", LPE = "#d64340", LPG = "#3abec8",
                       LPI = "#a8562c", LPS = "#58c3a1", MG = "#975088", PA = "#7bb26f",
                       PC = "#ab95da", PE = "#5c6c2c", PG = "#e484a0", PI= "#34805b",
                       PS = "#a94b59", SM = "#b7b367", SPH = "#e1946d", TG = "#927131")

lipid_colors <- lipid_colors_dict[lipid_classes]
lipid_colors # all lipid classes assigned a color
length(lipid_colors) == length(lipid_classes)

out_filepath = "./plots/QC/"
dir.create(out_filepath, F)

source(paste0(functions_filepath, "QC plot functions.r")) # load functions for QC plots

results %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot all lipids cleaned.pdf"), width = 10, height = 10)

results_AB %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot grade AB lipids cleaned.pdf"), width = 10, height = 10)

# save data without internal standards
# remove internal standards labeled with D7:(s)
results_noSI <- filter(results, !str_detect(lipid, "D7"))
results_noSI_AB <- filter(results_AB, !str_detect(lipid, "D7"))

dim(results_noSI) # 1477 unique lipids, excluding SI
dim(results_noSI_AB) # 723 grade A&B lipids

# subtract blank from all samples
blank <- results_noSI$blank

blk_subtracted <- results_noSI %>%
  mutate(across(where(is.numeric), ~ .x - blank)) %>% # blank subtraction
  mutate(across(where(is.numeric), ~ ifelse(.x < 0, 0, .x))) # convert anything below 0 to 0
blk_subtracted_AB <- filter(blk_subtracted, TotalGrade != "C")

head(select(blk_subtracted, lipid, type, O1, Z1, K1, blank))

# write results
file_outpath = "./data/cleaned/"
dir.create(path = file_outpath, F)

write_csv(blk_subtracted, paste0(file_outpath, "Pla2g2f_all_lipids_-blk.csv"))
write_csv(blk_subtracted_AB, paste0(file_outpath, "Pla2g2f_AB_lipids_-blk.csv"))

# # write results
# file_outpath = "./data/cleaned/"
# dir.create(path = file_outpath, F)

# write_csv(results_noSI, paste0(file_outpath, "Pla2g2f_all_lipids_noSI.csv"))
# write_csv(results_noSI_AB, paste0(file_outpath, "Pla2g2f_AB_lipids_noSI.csv"))

# QC bar plot after removing SI without normalization
out_filepath = "./plots/QC/"
dir.create(out_filepath, F)

results_noSI %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot all lipids noSI.pdf"), width = 10, height = 10)

results_noSI_AB %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot grade AB lipids noSI.pdf"), width = 10, height = 10)

# notmalize lipid intensity to internal standards
# First, create a lookup table of standards
results$lipid[str_detect(results$lipid, "D7")] # 15 lipid standards, but PC(15:0_18:1)+D7:(s), PC(18:1_15:0)+D7:(s), PC(33:1)+D7:(s) are the same lipid, so only using one of them for normalization

standards <- tribble(
  ~lipid,                          ~reference_std,           ~type,
  "ChE(18:1)+D7:(s)",              "ChE(18:1)+D7:(s)",      "ChE",
  "Ch-D7()",                       "Ch-D7()",               "Ch",
  "DG(15:0_18:1)+D7:(s)",          "DG(33:1)+D7:(s)",       "DG",
  "LPC(18:1)+D7:(s)",              "LPC(18:1)+D7:(s)",      "LPC",
  "LPE(18:1)+D7:(s)",              "LPE(18:1)+D7:(s)",      "LPE",
  "PA(15:0_18:1)+D7:(s)",          "PA(33:1)+D7:(s)",       "PA",
  "PC(33:1)+D7:(s)",               "PC(33:1)+D7:(s)",       "PC",
  "PE(15:0_18:1)+D7:(s)",          "PE(33:1)+D7:(s)",       "PE",
  "PG(15:0_18:1)+D7:(s)",          "PG(33:1)+D7:(s)",       "PG",
  "PI(15:0_18:1)+D7:(s)",          "PI(33:1)+D7:(s)",       "PI",
  "PS(15:0_18:1)+D7:(s)",          "PS(33:1)+D7:(s)",       "PS",
  "TG(15:0_15:0_18:1)+D7:(s)",     "TG(48:1)+D7:(s)",       "TG"
)

# some standards were not detected across all samples, so they were not used in normalization (e.g. Ch-D7)
colnames(results)
counts_cols <- c(16:28)
id_cols <- c(1:15)

valid_standards <- results %>%
  filter(lipid %in% standards$lipid) %>%
  pivot_longer(all_of(counts_cols), names_to = "sample_id", values_to = "intensity") %>%
  group_by(lipid) %>%
  summarize(detected_in_all = all(!is.na(intensity) & intensity > 0)) %>%
  filter(detected_in_all) %>%
  pull(lipid)

final_standards <- filter(results, lipid %in% valid_standards) %>% select(lipid, type)
final_standards

# Normalize each lipid by dividing its intensity by the intensity of the standard of the same class
spike_factor <- 100000 # assume IS spiked at 100000x 

normalized <- results %>%
  pivot_longer(all_of(counts_cols), names_to = "sample_id", values_to = "intensity") %>%
  group_by(sample_id, type) %>%
  mutate(
    std_intensity = ifelse(type %in% final_standards$type,
                           intensity[lipid %in% final_standards$lipid],
                           NA),
    norm_intensity = ifelse(!is.na(std_intensity) & std_intensity != 0,
                            intensity / std_intensity * spike_factor, # assume IS spiked at 10000x
                            intensity)   # keep original if no standard, or standard was not detected
  ) %>%
  ungroup() %>% 
  pivot_wider(all_of(id_cols), names_from = sample_id, values_from = norm_intensity)

normalized_AB <- filter(normalized, TotalGrade != "C")

# inspect standard intensity
filter(normalized, lipid %in% standards$lipid) %>% select(lipid, type, Z1, O1, K1, blank) 

# QC bar plot after normalization
out_filepath = "./plots/QC/"
dir.create(out_filepath, F)

normalized %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot all lipids normalized.pdf"), width = 10, height = 10)

normalized_AB %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot grade AB lipids normalized.pdf"), width = 10, height = 10)

# remove internal standards labeled with D7:(s)
normalized <- filter(normalized, !str_detect(lipid, "D7"))
normalized_AB <- filter(normalized_AB, !str_detect(lipid, "D7"))

head(filter(normalized, type == "Ch"))

dim(normalized) # 1477 unique lipids
dim(normalized_AB) # 723 grade A&B lipids

# write results
file_outpath = "./data/cleaned/"
dir.create(path = file_outpath, F)

write_csv(normalized, paste0(file_outpath, "Pla2g2f_all_lipids_normalized.csv"))
write_csv(normalized_AB, paste0(file_outpath, "Pla2g2f_AB_lipids_normalized.csv"))

# subtract blank from all samples
blank <- normalized$blank

blk_subtracted <- normalized %>%
  mutate(across(where(is.numeric), ~ .x - blank)) %>% # blank subtraction
  mutate(across(where(is.numeric), ~ ifelse(.x < 0, 0, .x))) # convert anything below 0 to 0
blk_subtracted_AB <- filter(blk_subtracted, TotalGrade != "C")

head(select(blk_subtracted, lipid, type, O1, Z1, K1, blank))

# write results
file_outpath = "./data/cleaned/"
dir.create(path = file_outpath, F)

write_csv(blk_subtracted, paste0(file_outpath, "Pla2g2f_all_lipids_normalized-blk.csv"))
write_csv(blk_subtracted_AB, paste0(file_outpath, "Pla2g2f_AB_lipids_normalized-blk.csv"))

# QC bar plot after blank subtraction
out_filepath = "./plots/QC/"
dir.create(out_filepath, F)

blk_subtracted %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot all lipids normalized-blk.pdf"), width = 10, height = 10)

blk_subtracted_AB %>%
  select(lipid, type, all_of(16:28)) %>%
  QC_plot(lipid_colors_dict)
ggsave(filename = paste0(out_filepath, "QC bar plot grade AB lipids normalized-blk.pdf"), width = 10, height = 10)
