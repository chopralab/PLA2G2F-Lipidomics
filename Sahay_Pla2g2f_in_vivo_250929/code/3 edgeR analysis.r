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

# read in pre-processed data
file_path = "./data/cleaned/" # make sure filtered data are in this folder
file_list = list.files(path=file_path, pattern=NULL, all.files=FALSE, full.names=FALSE)
file_list

read_lipids <- function(file_path, filename) {
    data<- read_csv(paste0(file_path, filename), show_col_types = FALSE) %>%
    # dplyr::rename(lipid = 'LipidMolec', type= 'ClassKey') %>%
    mutate_if(is.numeric, function(x) replace(x, is.nan(x), 0)) # replace NaN values with 0
}

data_all <- read_lipids(file_path, "Pla2g2f_all_lipids_noSI.csv") %>% select(lipid, type, blank, Z1:K3)
data_AB <- read_lipids(file_path, "Pla2g2f_AB_lipids_noSI.csv") %>% select(lipid, type, blank, Z1:K3)

# colnames(data_all)
# head(data_all)
# dim(data_all)
# colnames(data_AB)
# head(data_AB)
# dim(data_AB)

# set experiments
expr1 <- "KO vs WT"
expr2 <- "OE vs WT"
expr3 <- "OE vs KO"
expr4 <- "KO vs WT A&B"
expr5 <- "OE vs WT A&B"
expr6 <- "OE vs KO A&B"
expr_list <- c(expr1, expr2, expr3, expr4, expr5, expr6)

# create a list of data for looping through analysis
data_list <- list(data_all, data_all, data_all, data_AB, data_AB, data_AB)

# set EdgeR groups
blank_name = "blank" # column name for blank

gr1_name = "KO" # group1: Pla2g2f cKO samples
gr1_length = 3 
gr1 = rep(gr1_name, gr1_length)
gr2_name = "WT" # group2: WT samples
gr2_length = 5 
gr2 = rep(gr2_name, gr2_length)
gr3_name = "OE" # group3: Pla2g2f OE samples
gr3_length = 4
gr3 = rep(gr3_name, gr3_length)

## for experiment design 1, comparing Pla2g2f cKO vs WT
## this applies to expr 1&4, comparing cKO vs WT all lipids or grade A&B lipids

groups_expr1 = c(gr1, gr2, blank_name) %>% # create factor from groups
              factor(levels = c(blank_name, gr1_name, gr2_name)) 
design_expr1 = model.matrix(~groups_expr1) # create design matrix with experimental groups as column names
colnames(design_expr1) = c("Intercept", gr1_name, gr2_name) 
contrast_expr1 = makeContrasts( # create contrast to compare Pla2g2f KO vs WT
    H = KO - WT, 
    levels = groups_expr1
)

## for experiment 2, comparing Pla2g2f OE vs WT
## this applies to expr 2&5

groups_expr2 = c(gr3, gr2, blank_name) %>% # create factor from groups
              factor(levels = c(blank_name, gr3_name, gr2_name)) 
design_expr2 = model.matrix(~groups_expr2) # create design matrix with experimental groups as column names
colnames(design_expr2) = c("Intercept", gr3_name, gr2_name) 
contrast_expr2 = makeContrasts( # create contrast to compare Pla2g2f KO vs WT
    H = OE - WT, 
    levels = groups_expr2
)

## for experiment 3 comparing Pla2g2f OE vs KO
## this applies to expr 3&6

groups_expr3 = c(gr3, gr1, blank_name) %>% # create factor from groups
              factor(levels = c(blank_name, gr3_name, gr1_name)) 
design_expr3 = model.matrix(~groups_expr3) # create design matrix with experimental groups as column names
colnames(design_expr3) = c("Intercept", gr3_name, gr1_name) 
contrast_expr3 = makeContrasts( # create contrast to compare Pla2g2f KO vs WT
    H = OE - KO, 
    levels = groups_expr3
)

# functions folder
functions_filepath = "./code/functions/"
source(paste0(functions_filepath, "edger.r")) # load functions for EdgeR analysis

# perform EdgeR analysis
colnames(data_all)
lipid_cols = c(1,2) # where lipid names & types are in the raw data frame
counts_expr1 = c(3, 13:15, 4:8) # where ion intensities are in the raw data frame for exper 1&4
counts_expr2 = c(3, 9:12, 4:8) # where ion intensities are in the raw data frame for exper 2&5
counts_expr3 = c(3, 9:12, 13:15) # where ion intensities are in the raw data frame for exper 3&6

# using a loop since there are many comparisons
counts_expr_list <- list(counts_expr1, counts_expr2, counts_expr3, counts_expr1, counts_expr2, counts_expr3) 
groups_expr_list <- list(groups_expr1, groups_expr2, groups_expr3, groups_expr1, groups_expr2, groups_expr3) 
design_expr_list <- list(design_expr1, design_expr2, design_expr3, design_expr1, design_expr2, design_expr3) 
contrast_expr_list <- list(contrast_expr1, contrast_expr2, contrast_expr3, contrast_expr1, contrast_expr2, contrast_expr3)

sapply(counts_expr_list, length) == sapply(groups_expr_list, length) # check the length of count columns is equal to the length of groups

# Initialize an empty list to store the results
results_list <- list()

# Loop through each combination of counts_expr, groups_expr, and design_expr
for (i in 1:length(expr_list)) {
  
  # Extract the expressions for the current iteration
  counts_expr <- counts_expr_list[[i]]  # Use [[i]] to extract the vector from the list
  groups_expr <- groups_expr_list[[i]]
  design_expr <- design_expr_list[[i]]
  contrast_expr <- contrast_expr_list[[i]]

  # Perform the analysis and store the result in the list
  if(i <= 3) {
    expr_results <- data_all %>% # use all lipids
    perform_raw_analysis(counts_expr, lipid_cols, groups_expr, design_expr) %>%
    calculate_significance(design_expr, contrast_expr) %>%
    topTags(5000) %>%
    as.data.frame() %>%
    remove_rownames()
  }

  else {
    expr_results <- data_AB %>% # use AB lipids
    perform_raw_analysis(counts_expr, lipid_cols, groups_expr, design_expr) %>%
    calculate_significance(design_expr, contrast_expr) %>%
    topTags(5000) %>%
    as.data.frame() %>%
    remove_rownames()
  }
    
  # Add the results to the list with a meaningful name
  results_list[[paste0("result_expr", i)]] <- expr_results
}

head(results_list[[1]]) # preview results
sapply(results_list, dim)

# merge results with ion intensity data
merged_list <- list()

for (i in 1:length(expr_list)) {
  counts_expr <- counts_expr_list[[i]]
  result_df <- results_list[[i]] 
  if(i <= 3) { 
    data <- data_all
  }
  else {
     data <- data_AB
  }

  # Merge the result with the lipid name & types
  merged_df <- merge(result_df, data[,c(1, counts_expr)], by = "lipid") 
  merged_list[[paste0("result_expr", i)]] <- merged_df
}

head(merged_list[[1]])
sapply(merged_list, dim)

# output file path
out_filepath = "./data/edger_results/"
dir.create(path = out_filepath, F)

# add group mean to merged results 
## this function calculate means for 2 groups and add them to the dataframe
add_means <- function(data, g1, g2){ 
  g1_loc <- grep(g1, colnames(data), ignore.case = FALSE) 
  g2_loc <- grep(g2, colnames(data), ignore.case = FALSE)

  data <- data %>%
    mutate(mean1 = rowMeans(select(., all_of(g1_loc))),
           mean2 = rowMeans(select(., all_of(g2_loc)))) # calculate row means for each group
}

# output full result tables
for (i in 1:length(expr_list)) {
  df_name <- paste0("result_expr", i)
  data <- merged_list[[i]]

  if (i == 1 || i == 4) { # groups = K & Z for expr 1 & 4
    result_df <- add_means(data, "K", "Z")
  }
  else if (i == 2 || i == 5) { # groups = O & Z for expr 2 & 5
    result_df <- add_means(data, "O", "Z")
  }
  else if( i == 3 || i == 6) { # groups = O & K for expr 3 & 6
    result_df <- add_means(data, "O", "K")
  }

  assign(df_name, result_df)
  write.csv(result_df, file = paste0(out_filepath, i, " ", expr_list[[i]], '.csv'), row.names=FALSE)
}

# save FDR<0.1 lipids list
out_filepath = "./data/edger_results/FDR0.1 lipids/"
dir.create(path = out_filepath, F)

for (i in 1:length(expr_list)) {
  data <- merged_list[[i]]
  expr <- expr_list[[i]]

  FDR_lipids <- data %>%
    filter(FDR<0.1) 
  results_df <- table(FDR_lipids$type) %>% as.data.frame()
  colnames(results_df) <- c("Lipid Class", "Number of Species")

  write.csv(results_df, file = paste0(out_filepath, i, " ", expr_list[[i]], " FDR0.1 lipids", '.csv'), row.names = FALSE)
}




# repeat for normalized data
data_all <- read_lipids(file_path, "Pla2g2f_all_lipids_normalized.csv") %>% select(lipid, type, blank, Z1:K3)
data_AB <- read_lipids(file_path, "Pla2g2f_AB_lipids_normalized.csv") %>% select(lipid, type, blank, Z1:K3)

# Initialize an empty list to store the results
results_list <- list()

# Loop through each combination of counts_expr, groups_expr, and design_expr
for (i in 1:length(expr_list)) {
  
  # Extract the expressions for the current iteration
  counts_expr <- counts_expr_list[[i]]  # Use [[i]] to extract the vector from the list
  groups_expr <- groups_expr_list[[i]]
  design_expr <- design_expr_list[[i]]
  contrast_expr <- contrast_expr_list[[i]]

  # Perform the analysis and store the result in the list
  if(i <= 3) {
    expr_results <- data_all %>% # use all lipids
    perform_raw_analysis(counts_expr, lipid_cols, groups_expr, design_expr) %>%
    calculate_significance(design_expr, contrast_expr) %>%
    topTags(5000) %>%
    as.data.frame() %>%
    remove_rownames()
  }

  else {
    expr_results <- data_AB %>% # use AB lipids
    perform_raw_analysis(counts_expr, lipid_cols, groups_expr, design_expr) %>%
    calculate_significance(design_expr, contrast_expr) %>%
    topTags(5000) %>%
    as.data.frame() %>%
    remove_rownames()
  }
    
  # Add the results to the list with a meaningful name
  results_list[[paste0("result_expr", i)]] <- expr_results
}

# merge results with ion intensity data
merged_list <- list()

for (i in 1:length(expr_list)) {
  counts_expr <- counts_expr_list[[i]]
  result_df <- results_list[[i]] 
  if(i <= 3) { 
    data <- data_all
  }
  else {
     data <- data_AB
  }

  # Merge the result with the lipid name & types
  merged_df <- merge(result_df, data[,c(1, counts_expr)], by = "lipid") 
  merged_list[[paste0("result_expr", i)]] <- merged_df
}

out_filepath = "./data/edger_results/normalized data/"
dir.create(path = out_filepath, F)

# output full result tables
for (i in 1:length(expr_list)) {
  df_name <- paste0("result_expr", i)
  data <- merged_list[[i]]

  if (i == 1 || i == 4) { # groups = K & Z for expr 1 & 4
    result_df <- add_means(data, "K", "Z")
  }
  else if (i == 2 || i == 5) { # groups = O & Z for expr 2 & 5
    result_df <- add_means(data, "O", "Z")
  }
  else if( i == 3 || i == 6) { # groups = O & K for expr 3 & 6
    result_df <- add_means(data, "O", "K")
  }

  assign(df_name, result_df)
  write.csv(result_df, file = paste0(out_filepath, i, " ", expr_list[[i]], '.csv'), row.names=FALSE)
}

# save FDR<0.1 lipids list
out_filepath = "./data/edger_results/normalized data/FDR0.1 lipids/"
dir.create(path = out_filepath, F)

for (i in 1:length(expr_list)) {
  data <- merged_list[[i]]
  expr <- expr_list[[i]]

  FDR_lipids <- data %>%
    filter(FDR<0.1) 
  results_df <- table(FDR_lipids$type) %>% as.data.frame()
  colnames(results_df) <- c("Lipid Class", "Number of Species")

  write.csv(results_df, file = paste0(out_filepath, i, " ", expr_list[[i]], " FDR0.1 lipids", '.csv'), row.names = FALSE)
}


print("Mission Accomplished!")

