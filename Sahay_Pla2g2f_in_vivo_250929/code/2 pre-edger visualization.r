# This code visualizes lipidomics data before statistical analysis
# clean environment
rm(list=ls())

# import packages
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(ggridges)
library(pheatmap)
library(reshape2)
library(plotly)
library(viridis)

# Get package versions
get_package_version <- function(package_name) {
  package_version <- as.character(packageVersion(package_name))
  return(package_version)
}
packages <- c("dplyr", "tidyverse", "ggplot2", "ggrepel", "ggridges", "pheatmap", "reshape2", "plotly", "viridis")
package_versions <- sapply(packages, get_package_version)
print(package_versions)

# read in pre-edger data
# ruilin copy and pasted normalized ion intensities into the dataframes
file_path = "./data/cleaned/"

read_lipids <- function(file_path, filename) {
    data<- read_csv(paste0(file_path, filename), show_col_types = FALSE) %>%
   #  dplyr::rename(lipid = 'LipidMolec', type= 'ClassKey') %>%
    mutate_if(is.numeric, function(x) replace(x, is.nan(x), 0)) # replace NaN values with 0
}

data_AB <- read_lipids(file_path, "Pla2g2f_AB_lipids_-blk.csv") %>% select(lipid, type, blank, Z1:K3)
data_AB_norm <- read_lipids(file_path, "Pla2g2f_AB_lipids_normalized-blk.csv") %>% select(lipid, type, blank, Z1:K3)

head(data_AB)
anyDuplicated(data_AB$lipid) # check for duplicated lipids
table(data_AB$type) # breakdown of lipid classes

# specify where ion intensity values are in the dataframe, excluding blank
colnames(data_AB)

counts_expr = 4:15

# output folder
out_filepath = "./plots/"
dir.create(out_filepath, F)

# functions folder
functions_filepath = "./code/functions/"

# lipid colors
## color palette was generated using https://medialab.github.io/iwanthue/
lipid_classes <- unique(data_AB$type)
lipid_classes
length(lipid_classes) # need 18 colors for all lipids

lipid_colors_dict <- c(Cer = "#cba737", CerPE = "#9858cc", Ch_D7 = "#65bc3f", Ch = "#c244a8",
                       ChE = "#4ac26f", CL = "#d6417f", DG = "#a2b937", FA = "#5e72dd",
                       GM1 = "#4a8a30", GM2 = "#da7fd6", GM3 = "#7e862b", Hex1Cer = "#5a63a9",
                       Hex2Cer = "#e0812e", LPC = "#4f9ed5", LPE = "#d64340", LPG = "#3abec8",
                       LPI = "#a8562c", LPS = "#58c3a1", MG = "#975088", PA = "#7bb26f",
                       PC = "#ab95da", PE = "#5c6c2c", PG = "#e484a0", PI= "#34805b",
                       PS = "#a94b59", SM = "#b7b367", SPH = "#e1946d", TG = "#927131")

lipid_colors <- lipid_colors_dict[lipid_classes]
lipid_colors
length(lipid_colors) == length(lipid_classes)

### groups for visualization
grp_color_dict <- c("WT" = "black", 
                    "Pla2g2f OE" = "#53B3CB", 
                    "Pla2g2f KO" = "#359566")
grp_color_dict
grp_levels <- c("WT",
                "Pla2g2f OE", 
                "Pla2g2f KO") # make sure groups are shown in this order

# bar plots for QC
## These bar plots show total ion intensity from each class in a stack for each sampmle
## If sample was preweighed/measured before analysis, expect similar total ion intensity across samples
## If samples are similar in nature (e.g. same tissue type), expect similar distribution of lipid classes
## already ran during pre-processing

# out_filepath = "./plots/QC/"
# dir.create(out_filepath, F)

# source(paste0(functions_filepath, "QC plot functions.r")) # load functions for QC plots

# QC_plot(data_AB, lipid_colors_dict)
# ggsave(filename = paste0(out_filepath, "QC bar plot for all samples.pdf"), width = 10, height = 10)
# ggsave(filename = paste0(out_filepath, "QC bar plot for all samples.png"), width = 10, height = 10)

# dotplots for QC
# for each lipid class, examine if the ion intensity is 10 or more folds higher than blank
# skipped because most lipid classes look well above blank

# for (i in 1:length(expr_list)) {
#    data <- data_list[[i]] %>%
#       select(-"logFC",-"logCPM",-"LR",-"PValue",-"FDR")
#    expr_title <- expr_list[[i]]
#       for (j in lipid_classes) {
#       QC_plot2(data, j)
#       ggsave(filename = paste0(out_filepath, "QC dotplot for ", expr_title, " ", j, ".pdf"), width = 10, height = 10)
#    }
# }

# Output some data for visualizations
out_filepath = "./data/for visualization/"
dir.create(out_filepath, F)

out_filepath = "./data/for visualization_norm/"
dir.create(out_filepath, F)

# Output the total ion intensity for each lipid class
out_filepath = "./data/for visualization/sum per class/"
dir.create(out_filepath, F)

expr_sums <- list()
cols <- counts_expr
results <- data_AB %>%
   select(lipid, type, all_of(cols), blank)
lipid_classes <- unique(results$type)

for(j in lipid_classes){
   sums <- filter(results, type == j) %>% select(-lipid, -type) %>% colSums()
   expr_sums[[j]] <- sums
}
   
write.csv(expr_sums, file = paste0(out_filepath, "total ion intensity per class.csv"))

# Output the average ion intensity for each lipid class
out_filepath = "./data/for visualization/average ion intensity per class/"
dir.create(out_filepath, F)

expr_means <- list()
results <- data_AB %>%
   select(lipid, type, all_of(cols), blank)
   
lipid_classes <- unique(results$type)

for(j in lipid_classes){
   means <- filter(results, type == j) %>% select(-lipid, -type) %>% colMeans()
   expr_means[[j]] <- means
}
   
write.csv(expr_means, file = paste0(out_filepath, "avg ion intensity per class.csv"))

# Extract acyl chain & double bond information for all data
source("code/functions/FA visualizations.r") # load functions for acyl chain analysis & visualization

out_filepath = "./data/for visualization/with chain length & saturation/"
dir.create(out_filepath, F)

data_AB$double_bonds <- sapply(data_AB$lipid, extract_double_bonds)

data_AB$saturation <- "SFA"
data_AB$saturation[data_AB$double_bonds >=2] <- "PUFA"
data_AB$saturation[data_AB$double_bonds == 1] <- "MUFA"

data_AB$chain_length <- sapply(data_AB$lipid, extract_chain_length)

write.csv(data_AB, file = paste0(out_filepath, "data AB.csv"))

# output blank subtracted data for visualizations
## this data is already blank subtracted\
# out_filepath = "./data/for visualization/with chain length & saturation/blank subtracted/"
# dir.create(out_filepath, F)

# results <- data_AB %>%
#    select(lipid, type, chain_length, double_bonds, saturation, all_of(counts_expr), blank)
# write.csv(results, file = paste0(out_filepath, "blank subtracted data.csv"))

# Calculate average & total ion intensity per group for each lipid type & saturation (e.g. FA-SFA, FA-PUFA, FA-MUFA)
# Example calculation for total ion intensity:
#         AS_WT1 SFA PC = SFA PC1 + SFA PC2 + SFA PC3...
# Example calculation for average ion intensity:
#         AS_WT1 SFA PC = (SFA PC1 + SFA PC2 + SFA PC3...)/number of PC species

out_filepath = "./data/for visualization/total ion intensity x saturation/"
dir.create(out_filepath, F)

cols <- counts_expr

results <- data_AB %>%
   pivot_longer(cols = c(all_of(cols)), 
                names_to = "group", 
                values_to = "intensity") %>%
   group_by(type, saturation, group) %>%
   summarise(total_intensity = sum(intensity)) %>%
   pivot_wider(
      names_from = "group",
      values_from = "total_intensity"
   )

write.csv(results, file = paste0(out_filepath, "total ion intensity x saturation.csv"))

out_filepath = "./data/for visualization/average ion intensity x saturation/"
dir.create(out_filepath, F)

results <- data_AB %>%
   pivot_longer(cols = c(all_of(cols)), 
                names_to = "group", 
                values_to = "intensity") %>%
   group_by(type, saturation, group) %>%
   summarise(avg_intensity = mean(intensity)) %>%
   pivot_wider(
      names_from = "group",
      values_from = "avg_intensity"
   )

write.csv(results, file = paste0(out_filepath, "average ion intensity x saturation.csv"))

# Calculate average & total fatty acid ion intensity by length
out_filepath = "./data/for visualization/FA saturation x length/"
dir.create(out_filepath, F)

data_FA <- data_AB %>% filter(type == "FA")

data_FA$FA_type = sapply(data_FA$lipid, classify_fa)

results <- data_FA %>%
   mutate(FA_type = factor(FA_type, levels = c("Short", "Medium", "Long", "Very Long", "Ultra Long")), ordered = TRUE) %>%
   pivot_longer(cols = c(all_of(cols)), 
                names_to = "group", 
                values_to = "intensity") %>%
   group_by(FA_type, group)
   
results1 <- results %>%
   summarise(avg_intensity = mean(intensity)) %>%
   pivot_wider(
      names_from = "group",
      values_from = "avg_intensity"
   )

write.csv(results1, file = paste0(out_filepath, "avg intensity per FA length - blank.csv"))

results2 <- results %>%
   summarise(total_intensity = sum(intensity)) %>%
   pivot_wider(
      names_from = "group",
      values_from = "total_intensity"
   )

write.csv(results2, file = paste0(out_filepath, "total intensity per FA length - blank.csv"))

# Visualize average & total ion intensity per group
# Should still use prism for publication figures. This is just to take a look.
# You can use data from total/average ion intensity per subclass folder, generated from above section.
out_filepath = "./plots/bar/"
dir.create(out_filepath, F)

out_filepath = "./plots/bar/total x saturation/"
dir.create(out_filepath, F)
  
for(j in lipid_classes){
   plot_total_x_saturation(data_AB, j, cols, grp_color_dict)
   ggsave(filename = paste0(out_filepath, j, " total.pdf"), width = 10, height = 10)
}

# visualize average
# usually looks the same as total
out_filepath = "./plots/bar/average x saturation/"
dir.create(out_filepath, F)

for(j in lipid_classes){
   plot_avg_x_saturation(data_AB, j, cols, grp_color_dict)
   ggsave(filename = paste0(out_filepath, j, " avg.pdf"), width = 10, height = 10)
}

# Facet plot the average & total ion intensity of FFA saturation vs length
out_filepath = "./plots/bar/FA facets/"
dir.create(out_filepath, F)

data_AB$FA_type = sapply(data_AB$lipid, classify_fa)

for(j in lipid_classes){
   plot_length_x_saturation(data_AB, j, cols, grp_color_dict)     
   ggsave(filename = paste0(out_filepath, j, " total.pdf"), width = 10, height = 10) 
}


# Export average & total FA intensity per sample
# out_filepath = "./data/FA saturation x length/"
# dir.create(out_filepath, F)

# for(i in 1:length(expr_list)){
#    expr <- expr_list[i]
#    data <- data_list1[[i]] %>% filter(type == "FA")
#    cols <- 8:(length(colnames(data))-6) # location of ion intensity in data

#    data$FA_type = sapply(data$lipid, classify_fa)
   
#    blank <- data$Blank

#    data <- data %>%
#       mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ .x - blank)) %>%
#       mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ ifelse(.x < 0, 0, .x))) 
   
#    results_total <- data %>%
#       pivot_longer(cols = c(all_of(cols)), 
#                    names_to = "group", 
#                    values_to = "intensity") %>%
#       group_by(FA_type, saturation, group) %>%
#       summarise(total_intensity = sum(intensity)) %>%
#       pivot_wider(
#          names_from = "group",
#          values_from = "total_intensity"
#       )
    
#    results_avg <- data %>%
#       pivot_longer(cols = c(all_of(cols)), 
#                    names_to = "group", 
#                    values_to = "intensity") %>%
#       group_by(FA_type, saturation, group) %>%
#       summarise(average_intensity = mean(intensity)) %>%
#       pivot_wider(
#          names_from = "group",
#          values_from = "average_intensity"
#       )

#    write.csv(results_total, file = paste0(out_filepath, i, " ", expr, " total intensity per FA subclass.csv"))
#    write.csv(results_avg, file = paste0(out_filepath, i, " ", expr, " avg intensity per FA subclass.csv"))
# }


# # FA acyl chain length line plots
# They did not detect fatty acids :(

# out_filepath = "./plots/line/"
# dir.create(out_filepath, F)

# data_FA <- filter(data_AB, type == "FA")
# blank_FA <- data_FA$blank

# table(data_AB$type)
# data_FA <- data_FA %>%
#       mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ .x - blank)) %>%
#       mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ ifelse(.x < 0, 0, .x))) 
   
# data_FA %>%
#    pivot_longer(cols = c(all_of(cols)), # calculate average per sample
#                 names_to = "group", 
#                 values_to = "intensity") %>%
#    group_by(chain_length, group) %>%
#    summarise(avg_intensity = mean(intensity)) %>%
#    mutate(genotype = case_when( # calculate average per genotype
#                      str_detect(group, "Z")  ~ "WT",
#                      str_detect(group, "O") ~ "Pla2g2f OE", 
#                      str_detect(group, "K") ~ "Pla2g2f KO")) %>%
#       group_by(chain_length, genotype) %>%
#       summarise(average_avg = mean(avg_intensity)) %>%
#       mutate(genotype = factor(genotype, levels = c("WT", "Sptlc1 KO"))) %>%
#       ggplot() +
#       geom_line(aes(x = chain_length, y = average_avg, color = genotype)) +
#       theme_classic(base_size = 20) +
#       scale_color_manual(values = grp_color_dict) +
#       theme(aspect.ratio = 1) +
#       xlab("Acyl Chain Length") +
#       ylab("Average Intensity")
      
# ggsave(paste0(out_filepath, i, " ", expr, " FA chain length.pdf"), width = 10, height = 10)

# Calculate unsaturation index for 
# - glycerophospholipids: PC, PE, PG, PI, PS, CAR
# - glycerolipids: TAG, DAG
# - fatty acid: FA
# - sphingolipids: Cer, SM
# - sterol: CE
# unsaturation index = sum(number of double bonds * intensity)/sum(intensity) for each lipid in the sample

out_filepath = "./data/for visualization/unsaturation index/"
dir.create(out_filepath, F)

results <- data_AB %>%
   pivot_longer(cols = c(all_of(cols)), 
                names_to = "group", 
                values_to = "intensity") %>%
   group_by(type, group) %>%
   summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
             sum_intensity = sum(intensity, na.rm = TRUE),
             unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) # calculate intensity weighted unsaturation index

write.csv(results, file = paste0(out_filepath, "unsaturation index all lipids.csv"))

table(data_AB$type)

lipid_category_map <- c(
  "PC" = "Phospholipid",
  "PE" = "Phospholipid", 
  "PG" = "Phospholipid",
  "PI" = "Phospholipid",
  "PS" = "Phospholipid",
  "PA" = "Phospholipid",
#   "CAR" = "Phospholipid",

  "LPC" = "Lysophospholipid",
  "LPE" = "Lysophospholipid", 
#   "LPG" = "Lysophospholipid",
  "LPI" = "Lysophospholipid",
#   "LPS" = "Lysophospholipid",

  "TG" = "Glycerolipid", 
  "DG" = "Glycerolipid",
  "MG" = "Glycerolipid",

  "Cer" = "Sphingolipid",
  "Hex1Cer" = "Sphingolipid",
  "Hex2Cer" = "Sphingolipid",
  "SM" = "Sphingolipid",

  "Ch" = "Sterol",
  "Ch-D7" = "Sterol",
  "ChE" = "Sterol"
#   "FA" = "Fatty Acid"
)

lipid_category_map[lipid_classes]

lipid_category_map[unique(data_AB$type)]

results <- data_AB %>%
   pivot_longer(cols = c(all_of(cols)), 
                names_to = "group", 
                values_to = "intensity") %>%
   mutate(category = lipid_category_map[type]) %>% 
   group_by(category, group) %>%
   summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
             sum_intensity = sum(intensity, na.rm = TRUE),
             unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) # calculate intensity weighted unsaturation index

write.csv(results, file = paste0(out_filepath, "unsaturation index grouped lipids.csv"))

# visualize unsaturation index
out_filepath = "./plots/boxplots/"
dir.create(out_filepath, F)

results <- data_AB %>%
   pivot_longer(cols = c(all_of(cols)), 
                names_to = "group", 
                values_to = "intensity") %>%
   mutate(category = lipid_category_map[type]) %>% 
   group_by(category, group) %>%
   summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
             sum_intensity = sum(intensity, na.rm = TRUE),
             unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) %>% # calculate intensity weighted unsaturation index
   mutate(genotype = case_when( # calculate average per genotype
             str_detect(group, "Z")  ~ "WT",
             str_detect(group, "O") ~ "Pla2g2f OE",
             str_detect(group, "K") ~ "Pla2g2f KO")) %>%
   mutate(genotype = factor(genotype, levels = grp_levels))

results %>%
   ggplot(aes(x=genotype, y=unsaturation_index, fill=genotype)) +
      geom_boxplot() +
      scale_fill_manual(values = grp_color_dict) +
      geom_jitter(color = "black", size=0.4, alpha=0.9) +
      theme_classic(base_size = 20) +
      theme(legend.position="none", axis.text.x = element_text(angle = 90)) +
      ggtitle(paste0("Unsaturation Index for All 3 Groups")) +
      xlab("") +
      ylab("Unsaturation Index") +
      facet_grid(. ~ category)

ggsave(file = paste0(out_filepath, "unsaturation index.pdf"), width = 10, height = 10)

# unsaturation index for all lipid types (no grouping)
results <- data_AB %>%
   pivot_longer(cols = c(all_of(cols)), 
                names_to = "group", 
                values_to = "intensity") %>%
   group_by(type, group) %>%
   summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
             sum_intensity = sum(intensity, na.rm = TRUE),
             unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) %>% # calculate intensity weighted unsaturation index
   mutate(genotype = case_when( # calculate average per genotype
             str_detect(group, "Z")  ~ "WT",
             str_detect(group, "O") ~ "Pla2g2f OE",
             str_detect(group, "K") ~ "Pla2g2f KO")) %>%
   mutate(genotype = factor(genotype, levels = grp_levels))

results %>%
   ggplot(aes(x=genotype, y=unsaturation_index, fill=genotype)) +
      geom_boxplot() +
      scale_fill_manual(values = grp_color_dict) +
      geom_jitter(color = "black", size=0.4, alpha=0.9) +
      theme_classic(base_size = 20) +
      theme(legend.position="none", axis.text.x = element_text(angle = 90)) +
      ggtitle(paste0("Unsaturation Index for All 3 Groups")) +
      xlab("") +
      ylab("Unsaturation Index") +
      facet_wrap( ~ type, ncol = 5, nrow = 5)

ggsave(file = paste0(out_filepath, "unsaturation index all lipids.pdf"), width = 10, height = 10)
