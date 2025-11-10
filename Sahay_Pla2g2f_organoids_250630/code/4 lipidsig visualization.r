# This code visualizes results from LipidSig (https://lipidsig.bioinfomics.org/Network/?Reactome) "Lipid-related gene enrichment analysis"

# clean environment
rm(list=ls())

# import packages
library(dplyr)
library(tidyverse)
library(ggplot2)

# Get package versions
get_package_version <- function(package_name) {
  package_version <- as.character(packageVersion(package_name))
  return(package_version)
}
packages <- c("dplyr", "tidyverse", "ggplot2")
package_versions <- sapply(packages, get_package_version)
print(package_versions)

# set WD
getwd()
setwd("")

# read in BIOPAN/LIGER analysis results
filepath = "./lipidsig 250812/"
filelist = list.files(path=filepath, pattern=".csv", all.files=FALSE, full.names=FALSE)
filelist

expr_list <- str_sub(filelist, 1, -12)
expr_list

data_list <- list()

for(i in 1:length(expr_list)){
   data <- read_csv(paste0(filepath, filelist[[i]]), show_col_types = FALSE) %>%
         rename(pathway = "Pathway", 
                lipid_gene_number = "Lipid gene number", 
                pathway_gene_number = "Pathway gene number",
                logP = "-Log10(p-value)", 
                genes = "Lipid gene symbol")

    data_list[[expr_list[i]]] <- data
}

head(data_list[[1]])
names(data_list)

# make bubble plots
source("./code/functions/bubbleplot functions.r")

out_filepath = "./plots/lipidsig/"
dir.create(path = out_filepath, F, recursive = TRUE)

for(i in 1:length(expr_list)){
   data <- data_list[[i]] 
   expr <- expr_list[i]
     
   make_bubbles(data, expr, n=10)
   ggsave(filename = paste0(out_filepath, expr, ".pdf"), width = 10, height = 10)
}

# selected pathways
data_list[[1]] %>%
    arrange(desc(logP)) %>%
    slice(c(1:5, 8:11)) %>%
    make_bubbles(expr_list[1], n=7)
ggsave(filename = paste0(out_filepath, expr_list[1], " ruilin select.pdf"), width = 10, height = 10)

data_list[[2]] %>%
    arrange(desc(logP)) %>%
    slice(c(1, 2, 4:8)) %>%
    make_bubbles(expr_list[2], n=7)
ggsave(filename = paste0(out_filepath, expr_list[2], " ruilin select.pdf"), width = 10, height = 10)
