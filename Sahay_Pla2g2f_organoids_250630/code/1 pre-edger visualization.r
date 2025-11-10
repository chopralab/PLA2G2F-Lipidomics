# This code visualizes lipidomics data in the following ways
## 1. Principal component analysis of variation between samples
## 2. Ridge Plots
## 3. Scatter plot
## 4. Scree plot
## 5. QC Bar plot
## 6. Bar plot per class
## 7. Heatmaps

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
analyzed_filepath = "./data/pre-edger/"
analyzed_file_list = list.files(path=analyzed_filepath, pattern=".csv", all.files=FALSE, full.names=FALSE)
analyzed_file_list

expr_list <- str_sub(analyzed_file_list, 1, -5)
expr_list

data_list <- list()
for (i in 1:length(expr_list)) {
   data <- read_csv(paste0(analyzed_filepath, analyzed_file_list[[i]]), show_col_types = FALSE)
   data$lipid <- make.unique(as.character(data$lipid))
   names(data)[grepl("blank", names(data), ignore.case = TRUE)] <- "blank"
   data_list[[paste0("result_expr", i)]] <- data
}

anyDuplicated(data_list[[1]]$lipid) # check for duplicated lipids
table(data_list[[1]]$type) # breakdown of lipid classes
sapply(data_list, dim)
head(data_list[[1]])

# specify where ion intensity values are in the dataframe, excluding blank
colnames(data_list[[1]])
colnames(data_list[[2]])
colnames(data_list[[3]])
sapply(data_list, dim)

counts_expr1 = 3:20 
counts_expr2 = 3:14
counts_expr3 = 3:14
counts_list <- list(counts_expr1, counts_expr2, counts_expr3)

# output folder
out_filepath = "./plots/"
dir.create(out_filepath, F)

# functions folder
functions_filepath = "./code/functions/"

# lipid colors
## color palette was generated using https://medialab.github.io/iwanthue/
lipid_classes <- unique(data_list[[1]]$type)
lipid_classes
length(lipid_classes) # need 12 colors for all lipids

lipid_colors_dict <- c(TAG = "#cd9d47", FA = "#7d66d0", PC = "#78b542", PS = "#c653bc",
                       CAR = "#51aa77", CE = "#d03c6f", DAG = "#4cbcd1", SM = "#c85b37",
                       PI = "#6985c9", Cer = "#767b35", PE = "#b76da8", PG = "#c66973")
lipid_colors <- lipid_colors_dict[lipid_classes]
lipid_colors
length(lipid_colors) == length(lipid_classes)

### groups for visualization
grp_color_dict <- c("#845ec2","#f3c5ff","#4c705f","#00c9a7","#c2c8b5","#f0d3a0","#c88488")
names(grp_color_dict) <- c("cell organoid mCherry",
                           "cell organoid PLA", 
                           "media iMGL mCherry", 
                           "media iMGL OA", 
                           "media iMGL PLA", 
                           "media organoid mCherry", 
                           "media organoid PLA")
grp_color_dict
grp_levels <- c("cell organoid mCherry",
                "cell organoid PLA", 
                "media iMGL OA", 
                "media iMGL mCherry",                 
                "media iMGL PLA", 
                "media organoid mCherry", 
                "media organoid PLA") # make sure control is always shown before mCherry treatment/PLA overexpression

# bar plots for QC
## These bar plots show total ion intensity from each class in a stack for each sampmle
## If sample was preweighed/measured before analysis, expect similar total ion intensity across samples
## If samples are similar in nature (e.g. same tissue type), expect similar distribution of lipid classes

out_filepath = "./plots/QC/"
dir.create(out_filepath, F)

source(paste0(functions_filepath, "QC plot functions.r")) # load functions for QC plots

for (i in 1:length(expr_list)) {
   data <- data_list[[i]]
   expr_title <- expr_list[[i]]
   
   # Save the plot with specified size
   QC_plot(data, lipid_colors_dict)
   ggsave(filename = paste0(out_filepath, "QC bar plot for ", expr_title, " .pdf"), width = 10, height = 10)
}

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

# Output the total ion intensity for each lipid class
out_filepath = "./data/total ion intensity per class/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr_sums <- list()
   expr <- expr_list[i]
   data <- data_list[[i]]
   cols <- counts_list[[i]]

   blank <- data$blank
   results <- data %>%
      select(lipid, type, all_of(cols), blank) %>%
      mutate(across(where(is.numeric), ~ .x - blank)) %>% # blank subtraction
      mutate(across(where(is.numeric), ~ ifelse(.x < 0, 0, .x))) %>% # convert anything below 0 to 0
      mutate(type = case_when(
        str_detect(lipid, "LPC") ~ "LPC",
        str_detect(lipid, "LPE") ~ "LPE",
        str_detect(lipid, "LPI") ~ "LPI",
        str_detect(lipid, "LPG") ~ "LPG",
        str_detect(lipid, "LPS") ~ "LPS",
        TRUE ~ type # Use the original 'type' value if no match
    ))

   lipid_classes <- unique(results$type)

   for(j in lipid_classes){
      sums <- filter(results, type == j) %>% select(-lipid, -type) %>% colSums()
      expr_sums[[j]] <- sums
   }
   
   write.csv(expr_sums, file = paste0(out_filepath, i, " ", expr, " total ion intensity per class.csv"))
}

# Output the average ion intensity for each lipid class
out_filepath = "./data/average ion intensity per class/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr_means <- list()
   expr <- expr_list[i]
   data <- data_list[[i]]
   cols <- counts_list[[i]]

   blank <- data$blank
   results <- data %>%
      select(lipid, type, all_of(cols), blank) %>%
      mutate(across(where(is.numeric), ~ .x - blank)) %>% # blank subtraction
      mutate(across(where(is.numeric), ~ ifelse(.x < 0, 0, .x)))  %>% # convert anything below 0 to 0
      mutate(type = case_when(
        str_detect(lipid, "LPC") ~ "LPC",
        str_detect(lipid, "LPE") ~ "LPE",
        str_detect(lipid, "LPI") ~ "LPI",
        str_detect(lipid, "LPG") ~ "LPG",
        str_detect(lipid, "LPS") ~ "LPS",
        TRUE ~ type # Use the original 'type' value if no match
    ))

   lipid_classes <- unique(results$type)

   for(j in lipid_classes){
      means <- filter(results, type == j) %>% select(-lipid, -type) %>% colMeans()
      expr_means[[j]] <- means
   }
   
   write.csv(expr_means, file = paste0(out_filepath, i, " ", expr, " avg ion intensity per class.csv"))
}


# Extract acyl chain & double bond information for all data
source("code/functions/FA visualizations.r") # load functions for acyl chain analysis & visualization

out_filepath = "./data/with chain length & saturation/"
dir.create(out_filepath, F)

data_list1 <- list()
for(i in 1:length(expr_list)){
  expr <- expr_list[i]
  data <- data_list[[i]]

  data$double_bonds <- sapply(data$lipid, extract_double_bonds)

  data$saturation <- "SFA"
  data$saturation[data$double_bonds >=2] <- "PUFA"
  data$saturation[data$double_bonds == 1] <- "MUFA"
  
  data$chain_length <- sapply(data$lipid, extract_chain_length)

  data <- data %>% 
      mutate(type = case_when(
        str_detect(lipid, "LPC") ~ "LPC",
        str_detect(lipid, "LPE") ~ "LPE",
        str_detect(lipid, "LPI") ~ "LPI",
        str_detect(lipid, "LPG") ~ "LPG",
        str_detect(lipid, "LPS") ~ "LPS",
        TRUE ~ type # Use the original 'type' value if no match
    ))

  data_list1[[expr]] <- data
  write.csv(data, file = paste0(out_filepath, i, " ", expr, " data.csv"))
}

sapply(data_list1, dim)
sapply(data_list1, colnames)
any(is.na(data_list1))
colnames(data_list1[[1]])[counts_expr]
head(select(data_list1[[1]], lipid, double_bonds, saturation, chain_length)) # check assignments

# output blank subtracted data for visualizations
out_filepath = "./data/with chain length & saturation/blank subtracted/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]]
   cols <- counts_list[[i]]

   blank <- data$blank
   results <- data %>%
      select(lipid, type, chain_length, double_bonds, saturation, all_of(cols), blank) %>%
      mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ .x - blank)) %>% # blank subtraction
      mutate(across(where(is.numeric), ~ ifelse(.x < 0, 0, .x))) # convert anything below 0 to 0
   
   write.csv(results, file = paste0(out_filepath, i, " ", expr, " blank subtracted data.csv"))
}

# Calculate average & total ion intensity per group for each lipid type & saturation (e.g. FA-SFA, FA-PUFA, FA-MUFA)
# Example calculation for total ion intensity:
#         AS_WT1 SFA PC = SFA PC1 + SFA PC2 + SFA PC3...
# Example calculation for average ion intensity:
#         AS_WT1 SFA PC = (SFA PC1 + SFA PC2 + SFA PC3...)/number of PC species

out_filepath = "./data/total ion intensity x saturation/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   results <- data %>%
      mutate(across(where(is.numeric), ~ .x - blank)) %>%
      mutate(across(where(is.numeric), ~ ifelse(.x < 0, 0, .x)))
   
   results <- results %>%
      pivot_longer(cols = c(all_of(cols)), 
                   names_to = "group", 
                   values_to = "intensity") %>%
      group_by(type, saturation, group) %>%
      summarise(total_intensity = sum(intensity)) %>%
      pivot_wider(
         names_from = "group",
         values_from = "total_intensity"
      )

   write.csv(results, file = paste0(out_filepath, i, " ", expr, " total ion intensity x saturation.csv"))
}

out_filepath = "./data/average ion intensity x saturation/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   results <- data %>%
      mutate(across(where(is.numeric), ~ .x - blank)) %>%
      mutate(across(where(is.numeric), ~ ifelse(.x < 0, 0, .x))) %>% 
      mutate(type = case_when(
        str_detect(lipid, "LPC") ~ "LPC",
        str_detect(lipid, "LPE") ~ "LPE",
        str_detect(lipid, "LPI") ~ "LPI",
        str_detect(lipid, "LPG") ~ "LPG",
        str_detect(lipid, "LPS") ~ "LPS",
        TRUE ~ type # Use the original 'type' value if no match
    ))

    results <- results %>%
      pivot_longer(cols = c(all_of(cols)), 
                   names_to = "group", 
                   values_to = "intensity") %>%
      group_by(type, saturation, group) %>%
      summarise(avg_intensity = mean(intensity)) %>%
      pivot_wider(
         names_from = "group",
         values_from = "avg_intensity"
      )

   write.csv(results, file = paste0(out_filepath, i, " ", expr, " average ion intensity x saturation.csv"))
}

# Calculate average & total fatty acid ion intensity by length
out_filepath = "./data/FA saturation x length/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]] %>% filter(type == "FA")
   cols <- counts_list[[i]] # location of ion intensity in data

   data$FA_type = sapply(data$lipid, classify_fa)
   blank <- data$blank

   results <- data %>%
      mutate(FA_type = factor(FA_type, levels = c("Short", "Medium", "Long", "Very Long", "Ultra Long")), ordered = TRUE) %>%
      mutate(across(where(is.numeric) & !matches("Blank"), ~ .x - blank)) %>%
      mutate(across(where(is.numeric) & !matches("Blank"), ~ ifelse(.x < 0, 0, .x))) %>%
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

   write.csv(results1, file = paste0(out_filepath, i, " ", expr, " avg intensity per FA length - blank.csv"))

   results2 <- results %>%
      summarise(total_intensity = sum(intensity)) %>%
      pivot_wider(
         names_from = "group",
         values_from = "total_intensity"
      )

   write.csv(results2, file = paste0(out_filepath, i, " ", expr, " total intensity per FA length - blank.csv"))
}

# Visualize average & total ion intensity per group
# Should still use prism for publication figures. This is just to take a look.
# You can use data from total/average ion intensity per subclass folder, generated from above section.
out_filepath = "./plots/bar/"
dir.create(out_filepath, F)
out_filepath = "./plots/bar/total x saturation/"
dir.create(out_filepath, F)

for (i in seq_along(data_list)) {
   data <- data_list1[[i]]
   expr <- expr_list[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   results <- data %>%
      mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ .x - blank)) %>%
      mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ ifelse(.x < 0, 0, .x))) 
   
   lipid_classes <- unique(results$type)

   for(j in lipid_classes){
      plot_total_x_saturation(results, j, cols, grp_color_dict)
      ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " total.pdf"), width = 10, height = 10)
   }
}

# visualize average
# usually looks the same as total
out_filepath = "./plots/bar/average x saturation/"
dir.create(out_filepath, F)

for (i in seq_along(data_list)) {
   data <- data_list1[[i]]
   expr <- expr_list[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   results <- data %>%
      mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ .x - blank)) %>%
      mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ ifelse(.x < 0, 0, .x))) 
   
   for(j in lipid_classes){
      plot_avg_x_saturation(results, j, cols, grp_color_dict)
      ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " avg.pdf"), width = 10, height = 10)
   }
}

# Facet plot the average & total ion intensity of FFA saturation vs length

out_filepath = "./plots/bar/FA facets/"
dir.create(out_filepath, F)

selected_lipid_classes <- c("FA", "LPC", "LPE", "LPI", "LPG", "LPS", "Cer")

for (i in seq_along(data_list)) { # total
   data <- data_list1[[i]] 
   expr <- expr_list[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   data$FA_type = sapply(data$lipid, classify_fa)
   
   blank <- data$blank

   results <- data %>%
      mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ .x - blank)) %>%
      mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ ifelse(.x < 0, 0, .x))) 

   for(j in selected_lipid_classes){
      plot_length_x_saturation(results, j, cols, grp_color_dict)     
      ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " total.pdf"), width = 10, height = 10)
   }   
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
# out_filepath = "./plots/line/"
# dir.create(out_filepath, F)

# for (i in seq_along(expr_list)){
#    data <- data_list1[[i]] %>% filter(type == "FA")
#    expr <- expr_list[[i]]
#    cols <- 8:(length(colnames(data))-6) # location of ion intensity in data
   
#    blank <- data$Blank

#    data <- data %>%
#       mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ .x - blank)) %>%
#       mutate(across(where(is.numeric) & !matches("double_bonds") & !matches("chain_length"), ~ ifelse(.x < 0, 0, .x))) 
   
#    data %>%
#       select(-mean1, -mean2) %>%
#       pivot_longer(cols = c(all_of(cols)), # calculate average per sample
#                    names_to = "group", 
#                    values_to = "intensity") %>%
#       group_by(chain_length, group) %>%
#       summarise(avg_intensity = mean(intensity)) %>%
#       mutate(genotype = case_when( # calculate average per genotype
#              str_detect(group, "C")  ~ "WT",
#           str_detect(group, "KO") ~ "Sptlc1 KO")) %>%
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
      
#       ggsave(paste0(out_filepath, i, " ", expr, " FA chain length.pdf"), width = 10, height = 10)
# }

# Calculate unsaturation index for 
# - glycerophospholipids: PC, PE, PG, PI, PS, CAR
# - glycerolipids: TAG, DAG
# - fatty acid: FA
# - sphingolipids: Cer, SM
# - sterol: CE
# unsaturation index = sum(number of double bonds * intensity)/sum(intensity) for each lipid in the sample

out_filepath = "./data/unsaturation index/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   data <- data %>%
      mutate(across(all_of(cols), ~ .x - blank)) %>% # blank subtraction
      mutate(across(all_of(cols), ~ ifelse(.x < 0, 0, .x))) # convert anything below 0 to 0
   
   results <- data %>%
      pivot_longer(cols = c(all_of(cols)), 
                   names_to = "group", 
                   values_to = "intensity") %>%
      group_by(type, group) %>%
      summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
                sum_intensity = sum(intensity, na.rm = TRUE),
                unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) # calculate intensity weighted unsaturation index

   write.csv(results, file = paste0(out_filepath, i, " ", expr, " unsaturation index all lipids.csv"))
}

lipid_category_map <- c(
  "PC" = "Phospholipid",
  "PE" = "Phospholipid", 
  "PG" = "Phospholipid",
  "PI" = "Phospholipid",
  "PS" = "Phospholipid",
  "CAR" = "Phospholipid",

  "LPC" = "Lysophospholipid",
  "LPE" = "Lysophospholipid", 
  "LPG" = "Lysophospholipid",
  "LPI" = "Lysophospholipid",
  "LPS" = "Lysophospholipid",

  "TAG" = "Glycerolipid", 
  "DAG" = "Glycerolipid",

  "Cer" = "Sphingolipid",
  "SM" = "Sphingolipid",

  "CE" = "Sterol lipid",

  "FA" = "Fatty Acid"
)
lipid_category_map[lipid_classes]

lipid_category_map[unique(data_list1[[1]]$type)]

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   data <- data %>%
      mutate(across(all_of(cols), ~ .x - blank)) %>% # blank subtraction
      mutate(across(all_of(cols), ~ ifelse(.x < 0, 0, .x))) # convert anything below 0 to 0
   
   results <- data %>%
      pivot_longer(cols = c(all_of(cols)), 
                   names_to = "group", 
                   values_to = "intensity") %>%
      mutate(category = lipid_category_map[type]) %>% 
      group_by(category, group) %>%
      summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
                sum_intensity = sum(intensity, na.rm = TRUE),
                unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) # calculate intensity weighted unsaturation index

   write.csv(results, file = paste0(out_filepath, i, " ", expr, " unsaturation index grouped lipids.csv"))
}

# visualize unsaturation index
out_filepath = "./plots/boxplots/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   data <- data %>%
      mutate(across(all_of(cols), ~ .x - blank)) %>% # blank subtraction
      mutate(across(all_of(cols), ~ ifelse(.x < 0, 0, .x))) # convert anything below 0 to 0
   
   results <- data %>%
      pivot_longer(cols = c(all_of(cols)), 
                   names_to = "group", 
                   values_to = "intensity") %>%
      mutate(category = lipid_category_map[type]) %>% 
      group_by(category, group) %>%
      summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
                sum_intensity = sum(intensity, na.rm = TRUE),
                unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) %>% # calculate intensity weighted unsaturation index
      mutate(genotype = case_when( # calculate average per genotype
             str_detect(group, "1[A-F]")  ~ "media iMGL OA",
             str_detect(group, "2[A-F]") ~ "media organoid PLA",
             str_detect(group, "3[A-F]") ~ "media organoid mCherry", 
             str_detect(group, "4[A-F]") ~ "media iMGL mCherry", 
             str_detect(group, "5[A-F]") ~ "media iMGL PLA", 
             str_detect(group, "2[G-L]") ~ "cell organoid PLA", 
             str_detect(group, "3[G-L]") ~ "cell organoid mCherry")) %>%
      mutate(genotype = factor(genotype, levels = c("media iMGL OA", "media iMGL mCherry", "media iMGL PLA", 
                                                    "media organoid mCherry", "media organoid PLA", 
                                                    "cell organoid mCherry", "cell organoid PLA")))

   results %>%
      ggplot(aes(x=genotype, y=unsaturation_index, fill=genotype)) +
         geom_boxplot() +
         scale_fill_manual(values = grp_color_dict) +
         geom_jitter(color = "black", size=0.4, alpha=0.9) +
         theme_classic(base_size = 20) +
         theme(legend.position="none", axis.text.x = element_text(angle = 90)) +
         ggtitle(paste0("Unsaturation Index for ", expr)) +
         xlab("") +
         ylab("Unsaturation Index") +
         facet_grid(. ~ category)

   ggsave(file = paste0(out_filepath, i, " ", expr, " unsaturation index.pdf"), width = 10, height = 10)
}

# unsaturation index for all lipid types (no grouping)
out_filepath = "./plots/boxplots/"
dir.create(out_filepath, F)

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   data <- data_list1[[i]]
   cols <- counts_list[[i]] # location of ion intensity in data

   blank <- data$blank

   data <- data %>%
      mutate(across(all_of(cols), ~ .x - blank)) %>% # blank subtraction
      mutate(across(all_of(cols), ~ ifelse(.x < 0, 0, .x))) # convert anything below 0 to 0
   
   results <- data %>%
      pivot_longer(cols = c(all_of(cols)), 
                   names_to = "group", 
                   values_to = "intensity") %>%
      group_by(type, group) %>%
      summarise(sum_intensity_x_saturation = sum(intensity * double_bonds, na.rm = TRUE), 
                sum_intensity = sum(intensity, na.rm = TRUE),
                unsaturation_index = ifelse(sum_intensity == 0, 0, sum_intensity_x_saturation / sum_intensity)) %>% # calculate intensity weighted unsaturation index
      mutate(genotype = case_when( # calculate average per genotype
             str_detect(group, "1[A-F]")  ~ "media iMGL OA",
             str_detect(group, "2[A-F]") ~ "media organoid PLA",
             str_detect(group, "3[A-F]") ~ "media organoid mCherry", 
             str_detect(group, "4[A-F]") ~ "media iMGL mCherry", 
             str_detect(group, "5[A-F]") ~ "media iMGL PLA", 
             str_detect(group, "2[G-L]") ~ "cell organoid PLA", 
             str_detect(group, "3[G-L]") ~ "cell organoid mCherry")) %>%
      mutate(genotype = factor(genotype, levels = c("media iMGL OA", "media iMGL mCherry", "media iMGL PLA", 
                                                    "media organoid mCherry", "media organoid PLA", 
                                                    "cell organoid mCherry", "cell organoid PLA")))

   results %>%
      ggplot(aes(x=genotype, y=unsaturation_index, fill=genotype)) +
         geom_boxplot() +
         scale_fill_manual(values = grp_color_dict) +
         geom_jitter(color = "black", size=0.4, alpha=0.9) +
         theme_classic(base_size = 20) +
         theme(legend.position="none", axis.text.x = element_text(angle = 90)) +
         ggtitle(paste0("Unsaturation Index for ", expr)) +
         xlab("") +
         ylab("Unsaturation Index") +
         facet_wrap( ~ type, ncol = 5, nrow = 5)

   ggsave(file = paste0(out_filepath, i, " ", expr, " unsaturation index all lipids.pdf"), width = 10, height = 10)
}

# barplot for normalized intensity

# bar plots for each class
## bar plots show normalized average intensity of each lipid
## After average is calculated for each group, lipids are normalized by dividing over the larger group
source("./code/functions/normalized bar plots.r")

out_filepath = "./plots/bar/normalized intensity/"
dir.create(out_filepath, F)

colnames(data_list[[1]])
imgl_data <- data_list[[1]]
imgl_data$mean1 <- rowMeans(imgl_data[9:14]) # mCherry = mean1
imgl_data$mean2 <- rowMeans(imgl_data[15:20]) # PLA2 = mean2

grp_color_dict
grp_levels
normal_bar_plots(imgl_data, title = "iMGL media PLA vs mCherry", grp_colors = c("#f0d3a0", "#c2c8b5"))

# some lipid classes have too many lipids, so their names get squished on the x-axis
# these can be fixed by changing the font size of the text in a figure editor (e.g. Affinity Designer)
# not a great visualization, I like heatmaps better!
