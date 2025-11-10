# This code performs EdgeR analysis for pre-processed data.
## EdgeR is a form of differential expression analysis which uses a generalized linear model (GLM). 
## The GLM uses a negative binomial distribution to model lipid ion count data (or mRNA count data) accounting for the technical and biological variability. 

# References
citation("edgeR")

## Pre-processing is required to ensure there is no duplicate lipid entries in the input data and remove NaN/NA values. 

# This code generates output files that look like this: KO_vs_WT.csv
## Columns in this output file include:
### lipid: lipid name in this general format: Headgroup(sn1/sn2/sn3)
### type: lipid type (abbreviations can be found in the supplement materials: ________), 
### mean1 & mean2: mean ion intensity for the two groups (Group1: Pla2g2f cKO, Group2: WT)
### logFC: Log2 transformed fold change of Group1 (Pla2g2f cKO) over Group2 (WT)
### logCPM: Log2 transformed average expression of the lipid species across all samples
### LR: likelihood ratio test statistic
### PValue: nominal p-value derived from qualsi-likelihood ratio test without multiple testing correction
### FDR: false discovery rate calculated using the Benjamini–Hochberg method
### Z1_sum, Z2_sum...K3_sum: ion intensity values detected in each sample (Z1, Z2... K3)

# clean environment
rm(list=ls())

# import packages
library(dplyr)
library(readxl)
library(edgeR)
library(tidyverse)

# Function to get package version
get_package_version <- function(package_name) {
  package_version <- as.character(packageVersion(package_name))
  return(package_version)
}
packages <- c("dplyr", "readxl", "edgeR", "tidyverse")
package_versions <- sapply(packages, get_package_version)
print(package_versions)

# set WD
getwd()
setwd("")

# functions folder
functions_filepath = "./code/functions/"
source(paste0(functions_filepath, "edger.r")) # load functions for EdgeR analysis

# read in pre-processed data
# read in analyzed data 
analyzed_filepath = "./data/pre-edger/"
analyzed_file_list = list.files(path=analyzed_filepath, pattern=".csv", all.files=FALSE, full.names=FALSE)
analyzed_file_list

expr_list <- str_sub(analyzed_file_list, 1, -5)
expr_list

# all data have been analyzed using CLAW
# just re-running EdgeR analysis for orgnoid media, without sample 3A

data <- read_csv(paste0(analyzed_filepath, analyzed_file_list[[3]]), show_col_types = FALSE) %>%
        select(-"3A")
data$lipid <- make.unique(as.character(data$lipid))
names(data)[grepl("blank", names(data), ignore.case = TRUE)] <- "blank"

anyDuplicated(data$lipid) # check for duplicated lipids
table(data$type) # breakdown of lipid classes
head(data)
colnames(data)

# set EdgeR groups
blank_name = "blank" # column name for blank

pair1 <- c("PLA", "mCherry")

lipid_cols <- c(1,2)

gr1_name = pair1[1]
gr1_length = sum(grepl("2", colnames(data))) # PLA = samples 2A-F
gr1 = rep(gr1_name, gr1_length)
gr1

gr2_name = pair1[2]
gr2_length = sum(grepl("3", colnames(data))) # mCherry = samples 3B-F
gr2 = rep(gr2_name, gr2_length)
gr2
    
counts_expr = c(grep("2", colnames(data)), 
                grep("3", colnames(data)), 
                grep(blank_name, colnames(data), ignore.case = TRUE))
    
title = paste0(gr1_name, " vs ", gr2_name)
x = paste0(gr1_name, " - ", gr2_name)

groups_expr = c(gr1, gr2, blank_name) %>% 
              factor(levels = c(blank_name, gr1_name, gr2_name)) 
design_expr = model.matrix(~groups_expr) 
colnames(design_expr) = c("Intercept", gr1_name, gr2_name) 
contrast_expr = makeContrasts(x, levels = groups_expr)

groups_expr
design_expr
contrast_expr

results <- data %>% # pairwise comparisons
           perform_raw_analysis(counts_expr, lipid_cols, groups_expr, design_expr) %>%
           calculate_significance(design_expr, contrast_expr) %>%
           topTags(5000) %>%
           as.data.frame() %>%
           remove_rownames()    

head(results)

# merge results with ion intensity data and export
# output file path
out_filepath = "./data/ruilins_edger_results/"
dir.create(path = out_filepath, F)

data <- data %>% select(-type)
merged_results <- merge(results, data, by = "lipid") 
colnames(merged_results)
head(merged_results)

write.csv(merged_results, file = paste0(out_filepath, title, ".csv"), row.names = FALSE)


print("Mission Accomplished!")
