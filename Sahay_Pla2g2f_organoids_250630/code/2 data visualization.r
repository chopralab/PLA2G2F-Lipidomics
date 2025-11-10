# This code visualizes lipidomics data in the following ways
## 1. Principal component analysis of variation between samples
## 2. Ridge Plots
## 3. Scatter plot
## 4. Scree plot
## 5. QC Bar plot
## 6. Heatmaps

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
library(viridis)
library(plotly)
library(stringr)

# Get package versions
get_package_version <- function(package_name) {
  package_version <- as.character(packageVersion(package_name))
  return(package_version)
}
packages <- c("dplyr", "tidyverse", "ggplot2", "ggrepel", "ggridges", "pheatmap", "reshape2", "viridis", "plotly")
package_versions <- sapply(packages, get_package_version)
print(package_versions)

Sys.setenv(RSTUDIO_PANDOC = "C:/Program Files/pandoc")
rmarkdown::pandoc_version() # check if pandoc is in the environment
rmarkdown::find_pandoc()

# set WD
getwd()
setwd("")

# read in analyzed data 
analyzed_filepath = "./data/"
analyzed_file_list = list.files(path=analyzed_filepath, pattern="full.csv", all.files=FALSE, full.names=FALSE)
analyzed_file_list

expr_list <- str_sub(analyzed_file_list, 1, -10)
expr_list

data_list <- list()
for (i in 1:length(expr_list)) {
   data <- read_csv(paste0(analyzed_filepath, analyzed_file_list[[i]]), show_col_types = FALSE) %>%
           select(-"Length1", -"Length2", -"Title_1", -"Title_2")
   data$lipid <- make.unique(as.character(data$lipid))
   names(data)[grepl("blank", names(data), ignore.case = TRUE)] <- "blank"
   data_list[[paste0("result_expr", i)]] <- data
}

# adding organoid media data without 3A to analysis
analyzed_filepath = "./data/ruilins_edger_results/"
analyzed_file_list = list.files(path = analyzed_filepath, pattern = ".csv", all.files = FALSE, full.names = FALSE)
analyzed_file_list

expr12 <- "media organoid PLA vs media organoid mCherry -3A"
expr_list <- append(expr_list, expr12)
expr_list

media_data_n3A <- read_csv(paste0(analyzed_filepath, analyzed_file_list[[1]]), show_col_types = FALSE)
media_data_n3A$lipid <- make.unique(as.character(media_data_n3A$lipid))
names(media_data_n3A)[grepl("blank", names(media_data_n3A), ignore.case = TRUE)] <- "blank"
data_list[[paste0("result_expr", 12)]] <- media_data_n3A

anyDuplicated(data_list[[1]]$lipid) # check for duplicated lipids
table(data_list[[1]]$type) # breakdown of lipid classes
sapply(data_list, dim)
head(data_list[[1]])
colnames(data_list[[1]])

# create another data table for 3 groups of iMGL data
# imgl_data1 <- data_list[[5]] %>% select(lipid, type, logFC, FDR, all_of(8:19)) %>%
#                               rename(logFC1 = logFC, FDR1 = FDR) %>% # OA vs mCherry data
#                               mutate(logFC1 = -logFC1) # flip the direction because connor used OA first
# imgl_data2 <- data_list[[6]] %>% select(lipid, logFC, FDR, all_of(14:19)) %>%
#                               rename(logFC2 = logFC, FDR2 = FDR) %>% # OA vs PLA2 data
#                               mutate(logFC2 = -logFC2) # flip the direction because connor used OA first
# imgl_data3 <- data_list[[7]] %>% select(lipid, logFC, FDR, blank) %>%
#                               rename(logFC3 = logFC, FDR3 = FDR) # PLA vs mCherry data
# imgl_data <- reduce(list(imgl_data1, imgl_data2, imgl_data3), ~merge(.x, .y, by = "lipid")) 
# imgl_data_sig <- filter(imgl_data, FDR1 < 0.1 | FDR2 < 0.1 | FDR3 < 0.1)
# imgl_grp <- c(rep("media iMGL OA", 6), rep("media iMGL mCherry", 6), rep("media iMGL PLA", 6))

# head(imgl_data)
# write.csv(imgl_data, file = "./data/media iMGL 3 groups full.csv")
# write.csv(imgl_data_sig, file = "./data/media iMGL 3 groups FDR01.csv")

# specify where ion intensity values are in the dataframe, excluding blank
sapply(data_list, dim)
colnames(data_list[[1]])
# colnames(data_list[[12]]) # last expr is different, 1 less sample

counts_expr1 = 8:19
counts_expr12 = 8:18
counts_list <- list(counts_expr1, counts_expr1, counts_expr1, 
                    counts_expr1, counts_expr1, counts_expr1, 
                    counts_expr1, counts_expr1, counts_expr1, 
                    counts_expr1, counts_expr1, counts_expr12)

### groups for visualization
grp1 <- str_sub(str_split_fixed(expr_list, "vs", 2)[,1], 1, -2)
grp2 <- str_sub(str_split_fixed(expr_list, "vs", 2)[,2], 2, -1)

num_replications <- 6
grp_list <- mapply(function(g1, g2, n_reps) {
  # Repeat g1 'n_reps' times, then repeat g2 'n_reps' times
  # and combine them into a single vector
  c(rep(g1, n_reps), rep(g2, n_reps))
}, grp1, grp2, MoreArgs = list(n_reps = num_replications), SIMPLIFY = FALSE)
grp_list
length(grp_list) == length(expr_list)

# need to adjust grp length
names(grp_list) <- 1:12
grp_list[[12]] <- c(rep("media organoid PLA", 6), rep("media organoid mCherry", 5))
grp_list

grp_color_dict <- c("#845ec2","#f3c5ff","#4c705f","#00c9a7","#c2c8b5","#f0d3a0","#c88488","#f0d3a0")
names(grp_color_dict) <- unique(c(grp1, grp2))
grp_color_dict

grp_levels <- c("cell organoid mCherry",
                "cell organoid PLA", 
                "media iMGL OA", 
                "media iMGL mCherry",                 
                "media iMGL PLA", 
                "media organoid mCherry", 
                "media organoid mCherry - 3A", 
                "media organoid PLA") # make sure control is always shown before mCherry treatment/PLA overexpression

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

# PCA
source("./code/functions/PCA plot functions.r") # load functions for PCA analysis & visualization

## make scree plots
out_filepath = "./plots/scree/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]
   counts <- counts_list[[i]]

   data %>% # Scree plot with all lipids
    calculate_pc(counts) %>%
    make_scree_plot(paste0("Scree plot for ", title))    
    ggsave(filename = paste0(out_filepath, i, " Scree plot for ", title, ".pdf"), width = 10, height = 10)

   filter(data, FDR<0.1) %>% # Scree plot with FDR<0.1 cut off
    calculate_pc(counts) %>%
    make_scree_plot(paste0("Scree plot for ", title, " (FDR<0.1)"))    
    ggsave(filename = paste0(out_filepath, i, " Scree plot for ", title, " FDR_0.1.pdf"), width = 10, height = 10)
}

## make PCA plot
## Calculate the pca results
pca_results_list <- list()
for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]
   counts <- counts_list[[i]]
   # calculate principal component for each experiment
   pca_results <- calculate_pc(data, counts)
   # Add the results to the list with a meaningful name
   pca_results_list[[paste0("result_expr", i)]] <- pca_results
}

## PCA visualization
out_filepath = "./plots/pca/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   pca_results <- pca_results_list[[i]]
   groups <- grp_list[[i]]

   make_pca_plot(pca_results, groups, grp_color_dict, title)
   ggsave(filename = paste0(out_filepath, i, " PCA for ", title, ".pdf"), width = 10, height = 10)
}

## repeat for lipids with FDR<0.1
pca_results_list_FDR <- list()
for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]] %>%
    filter(FDR<0.1)
   counts <- counts_list[[i]]
   # calculate principal component for each experiment
   pca_results <- calculate_pc(data, counts)
   # Add the results to the list with a meaningful name
   pca_results_list_FDR[[paste0("result_expr", i)]] <- pca_results
}

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   pca_results <- pca_results_list_FDR[[i]]
   groups <- grp_list[[i]]

   make_pca_plot(pca_results, groups, grp_color_dict, title)
   ggsave(filename = paste0(out_filepath, i, " PCA for ", title, " FDR_0.1.pdf"), width = 10, height = 10)
}

## make PCA plot for all 3 iMGL groups
imgl_pca_results <- calculate_pc(imgl_data, c(5:16, 19:24))
imgl_pca_results_fdr <- calculate_pc(imgl_data_sig, c(5:16, 19:24))

make_pca_plot(imgl_pca_results, imgl_grp, grp_color_dict, "PCA for media iMGL 3 groups")
ggsave(filename = paste0(out_filepath, "13 PCA for media iMGL 3 groups.pdf"), width = 10, height = 10)
make_pca_plot(imgl_pca_results_fdr, imgl_grp, grp_color_dict, "PCA for media iMGL 3 groups FDR<0.1")
ggsave(filename = paste0(out_filepath, "13 PCA for media iMGL 3 groups FDR_0.1.pdf"), width = 10, height = 10)

## facet PCA plots
## not that useful, I like 3D better
# out_filepath <- "plots/pca/facets/"
# dir.create(out_filepath, F)

# for (i in 1:length(expr_list)) {
#    title <- expr_list[i]
#    pca_results <- pca_results_list[[i]]
#    pca_results_fdr <- pca_results_list_FDR[[i]] 
#    group <- grp_list[[i]]

#    make_facet_pca_plot(pca_results, group, grp_color_dict, out_filepath, title, i)
#    make_facet_pca_plot(pca_results_fdr, group, grp_color_dict, out_filepath, paste0(title, " FDR_0.1"), i)
# }
# make_facet_pca_plot(imgl_pca_results, imgl_grp, grp_color_dict, out_filepath, "PCA for media iMGL 3 groups", "")
# make_facet_pca_plot(imgl_pca_results_fdr, imgl_grp, grp_color_dict, out_filepath, "PCA for media iMGL 3 groups FDR_0.1", "")

## 3D pca plots
out_filepath <- "plots/pca/3D/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   pca_results <- pca_results_list[[i]]
   pca_results_fdr <- pca_results_list_FDR[[i]]
   group <- grp_list[[i]]

   make_3d_pca_plot(pca_results, group, grp_color_dict, out_filepath, title, i)
   make_3d_pca_plot(pca_results_fdr, group, grp_color_dict, out_filepath, paste0(title, " FDR_0.1"), i)
}

make_3d_pca_plot(imgl_pca_results, imgl_grp, grp_color_dict, out_filepath, "13 PCA for media iMGL 3 groups", 13)
make_3d_pca_plot(imgl_pca_results_fdr, imgl_grp, grp_color_dict, out_filepath, "13 PCA for media iMGL 3 groups FDR_0.1", 13)

# Ridgeplots  
## Ridgeplot shows fold change as a density distribution of lipids for each class
## x-axis is Log2(Fold change KO vs WT)
## y-axis is number of lipids (not to scale as different lipid classes has different total number of lipids)
## Density distribution cannot be generated for lipid classes with <3 lipids

source("./code/functions/ridgeplot functions.r") # load functions for ridge plots

out_filepath = "./plots/ridgeplots/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]

   ridge_plot(data, title, lipid_colors_dict) # Ridgeplot for all lipids in each experiment
   ggsave(paste0(out_filepath, i, " Ridge plot for ", title, ".pdf"), width = 10, height = 10)
   filter(data, FDR<0.1) %>% ridge_plot(title, lipid_colors_dict) # Ridgeplot for lipids with FDR<0.1 for each experiment
   ggsave(paste0(out_filepath, i, " Ridge plot for ", title, " FDR_0.1.pdf"), width = 10, height = 10)
}

# Heatmaps
source("./code/functions/heatmaps functions.r") # load functions for heatmaps

## calculate z scores for heatmaps
heatmap_results_list <- list()
heatmap_results_list_FDR <- list()

for (i in 1:length(expr_list)) {
   data <- data_list[[i]]
   counts <- counts_list[[i]]
   # calculate heatmap statistics for each experiment
   heatmap_results <- calculate_z_scores(data, cols = counts)
   heatmap_results_FDR <- calculate_z_scores(data, FDR_cutoff = 0.1, cols = counts)
   # Add the results to the list with a meaningful name
   heatmap_results_list[[expr_list[i]]] <- heatmap_results
   heatmap_results_list_FDR[[expr_list[i]]] <- heatmap_results_FDR
}

imgl_heatmap_data <- calculate_z_scores(imgl_data, cols = c(5:16, 19:24))
imgl_heatmap_data_fdr <- calculate_z_scores(imgl_data_sig, cols = c(5:16, 19:24))
rownames(imgl_heatmap_data) <- imgl_heatmap_data$lipid
rownames(imgl_heatmap_data_fdr) <- imgl_heatmap_data_fdr$lipid

## check if heatmap data has NaN or NA values
sapply(heatmap_results_list, check_nan_values)
sum(is.na(heatmap_results_list[[1]]))

sapply(heatmap_results_list, dim) 
sapply(heatmap_results_list_FDR, dim) 

head(heatmap_results_list[[1]])
head(heatmap_results_list_FDR[[1]])

## make heatmaps
## heatmaps with no clustering
out_filepath = "./plots/heatmaps/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- heatmap_results_list[[i]] %>% 
      mutate(type = factor(type, levels = lipid_classes)) %>%
      arrange(type)
   data_fdr <- heatmap_results_list_FDR[[i]]  %>% 
      mutate(type = factor(type, levels = lipid_classes)) %>%
      arrange(type)

   grp <- grp_list[[i]]   
   grp_colors <- grp_color_dict[grp]

   rownames(data) <- data$lipid
   rownames(data_fdr) <- data_fdr$lipid

   make_heatmap(data, title, grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
   make_heatmap(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
}
make_heatmap(imgl_heatmap_data, "iMGL 3 groups", imgl_grp, grp_color_dict[unique(imgl_grp)], lipid_colors_dict, path = paste0(out_filepath, 13, " "))
make_heatmap(imgl_heatmap_data_fdr, "iMGL 3 groups FDR01", imgl_grp, grp_color_dict[unique(imgl_grp)], lipid_colors_dict, path = paste0(out_filepath, 13, " "))

# try another color
out_filepath = "./plots/heatmaps/another color/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- heatmap_results_list[[i]]
   data_fdr <- heatmap_results_list_FDR[[i]]  
   grp <- grp_list[[i]]

   rownames(data) <- data$lipid
   rownames(data_fdr) <- data_fdr$lipid

   make_heatmap6(data, title, grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
   make_heatmap6(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
}

## make heatmaps with clustering for lipids
## Gaurav does not like this
# out_filepath <- "plots/heatmaps/cluster rows/"
# dir.create(out_filepath, F)

# for (i in 1:length(expr_list)) {
#    title <- expr_list[i]
#    data <- heatmap_results_list[[i]] %>% 
#       mutate(type = factor(type, levels = lipid_classes)) %>%
#       arrange(type)
#    data_fdr <- heatmap_results_list_FDR[[i]]  %>% 
#       mutate(type = factor(type, levels = lipid_classes)) %>%
#       arrange(type)

#    grp <- grp_list[[i]]   
#    grp_colors <- grp_color_dict[unique(grp)]

#    rownames(data) <- data$lipid
#    rownames(data_fdr) <- data_fdr$lipid

#    make_heatmap2(data, title, grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
#    make_heatmap2(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
# }

## make heatmap for iMGL 3 groups
# head(imgl_data)

# make_heatmap2(imgl_heatmap_data, "iMGL 3 groups", imgl_grp, grp_color_dict[unique(imgl_grp)], lipid_colors_dict, path = out_filepath)
# make_heatmap2(imgl_heatmap_data_fdr, "iMGL 3 groups FDR01", imgl_grp, grp_color_dict[unique(imgl_grp)], lipid_colors_dict, path = out_filepath)

# make heatmaps with blank subtraction
# tried blank subtraction - doesn't make a difference to z-scores!
# heatmap_results_list1 <- list()
# heatmap_results_list_FDR1 <- list()
# for (i in 1:length(expr_list)) {
#    data <- data_list[[i]]
#    counts <- counts_list[[i]]
#    # calculate heatmap statistics for each experiment
#    heatmap_results <- calculate_z_scores1(data, cols = counts)
#    heatmap_results_FDR <- calculate_z_scores1(data, FDR_cutoff = 0.1, cols = counts)
#    # Add the results to the list with a meaningful name
#    heatmap_results_list1[[expr_list[i]]] <- heatmap_results
#    heatmap_results_list_FDR1[[expr_list[i]]] <- heatmap_results_FDR
# }
# out_filepath <- "plots/heatmaps/cluster rows - blank/"
# dir.create(out_filepath, F)

# for (i in 1:length(expr_list)) {
#    title <- expr_list[i]
#    grp <- grp_list[[i]]
#    data <- heatmap_results_list1[[i]]
#    data_fdr <- heatmap_results_list_FDR1[[i]] 
#    grp_colors <- grp_color_dict[grp]

#    rownames(data) <- data$lipid
#    rownames(data_fdr) <- data_fdr$lipid

#    make_heatmap2(data, title, grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
#    make_heatmap2(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
# }

# make heatmaps for each individual lipid class, with clustering
# not useful unless an entire class is changed
# out_filepath <- "plots/heatmaps/per class/"
# dir.create(out_filepath, F)

# table(data_list[[1]]$type)
# dim(data_list[[1]])

# for (i in 1:length(expr_list)) {
#    grp = grp_list[[i]]
#    data = heatmap_results_list[[i]]
#    rownames(data) <- data$lipid
#    for(j in lipid_classes) {
#       title = paste0(expr_list[i], " ", j)
#       data_j = filter(data, type == j)
#       if(dim(data_j)[1] < 50) {
#          make_heatmap5(data_j, title, grp, grp_color_dict, lipid_colors_dict, row = TRUE, path = paste0(out_filepath, i, " "))
#       } else {
#          make_heatmap5(data_j, title, grp, grp_color_dict, lipid_colors_dict, row = FALSE, path = paste0(out_filepath, i, " "))
#       }
#    }
# }

## calculate log2(Fold Change Over Blank) for heatmaps
heatmap_FC_list <- list()
heatmap_FC_list_FDR <- list()
for (i in 1:length(expr_list)) {
   data <- data_list[[i]]
   counts <- counts_list[[i]]
   # calculate heatmap statistics for each experiment
   heatmap_FC <- calculate_log2FC(data, cols = counts)
   heatmap_FC_FDR <- calculate_log2FC(data, FDR_cutoff = 0.1, cols = counts)
   # Add the results to the list with a meaningful name
   heatmap_FC_list[[paste0("result_expr", i)]] <- heatmap_FC
   heatmap_FC_list_FDR[[paste0("results_expr", i)]] <- heatmap_FC_FDR
}

sapply(heatmap_FC_list, dim)
head(heatmap_FC_list[[1]])
head(heatmap_FC_list_FDR[[1]])

## make heatmaps of logFC values
out_filepath <- "plots/heatmaps/logFC/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- heatmap_results_list[[i]] %>% 
      mutate(type = factor(type, levels = lipid_classes)) %>%
      arrange(type)
   data_fdr <- heatmap_results_list_FDR[[i]]  %>% 
      mutate(type = factor(type, levels = lipid_classes)) %>%
      arrange(type)

   grp <- grp_list[[i]]   
   grp_colors <- grp_color_dict[grp]

   rownames(data) <- data$lipid
   rownames(data_fdr) <- data_fdr$lipid

   make_heatmap3(data, title, grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
   make_heatmap3(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
}

# These plots are not very useful/informative
# ## Heatmap by genotype
# ### Total ion itensity per genotype
# out_filepath <- "plots/heatmaps/genotype total/"
# dir.create(out_filepath, F)

# add_sum <- function(data, g1, g2){ 
#   g1_loc <- grep(g1, colnames(data), ignore.case = FALSE)
#   g2_loc <- grep(g2, colnames(data), ignore.case = FALSE)

#   grp_dict <- c(C = "WT", K = "KO")

#   data <- data %>%
#     mutate(sum1 = rowSums(select(., all_of(g1_loc))),
#            sum2 = rowSums(select(., all_of(g2_loc)))) %>% # calculate row sums for each group
#     mutate(sum1 = log10(sum1), sum2 = log10(sum2)) %>% # transform total ion intensity by log10 to highlight changes
#     dplyr::rename(!!grp_dict[g1] := sum1, !!grp_dict[g2] := sum2)

#   return(data)
# }

# colnames(data_list[[1]])

# sum_genotype_list <- list()
# sum_genotype_fdr_list <- list()
# for(i in 1:length(expr_list)){
#   data <- data_list[[i]]
#   data_fdr <- filter(data, FDR<0.1)
#   result_df <- add_sum(data, "K", "C") %>% 
#                select(lipid, type, KO, WT) 
#   result_df_fdr <- add_sum(data_fdr, "K", "C") %>% 
#                      select(lipid, type, KO, WT)
  
#   sum_genotype_list[[paste0("results_expr", i)]] <- as.data.frame(result_df)
#   sum_genotype_fdr_list[[paste0("results_expr", i)]] <- as.data.frame(result_df_fdr)
# }
# head(sum_genotype_list[[1]])

# for (i in 1:length(expr_list)) {
#    title <- expr_list[i]
#    grp <- unique(grp_list[[i]])
#    data <- sum_genotype_list[[i]]
#    data_fdr <- sum_genotype_fdr_list[[i]] 

#    rownames(data) <- data$lipid
#    rownames(data_fdr) <- data_fdr$lipid

#    make_heatmap4(data, title, grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
#    make_heatmap4(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
# }

# ## Heatmap by genotype
# ### Average ion intensity per genotype
# out_filepath <- "plots/heatmaps/genotype average/"
# dir.create(out_filepath, F)

# for (i in 1:length(expr_list)) {
#    data <- data_list[[i]] %>% 
#            select(lipid, type, FDR, mean1, mean2)%>%
#            mutate(mean1 = log10(mean1), mean2 = log10(mean2)) 
#    data <- dplyr::rename(data, "KO" = mean1, "WT" = mean2)
#    title <- expr_list[i]
#    grp <- unique(grp_list[[i]])
#    data$type[data$type == "Ch-D7"] = "Ch_D7"
#    data_fdr <- filter(data, FDR<0.1) %>% select(-FDR) %>% as.data.frame
#    data <- select(data, -FDR) %>% as.data.frame
#    rownames(data) <- data$lipid
#    rownames(data_fdr) <- data_fdr$lipid
#    make_heatmap4(data, title, grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
#    make_heatmap4(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_colors, lipid_colors_dict, path = paste0(out_filepath, i, " "))
# }

dev.off()
graphics.off()

# scatter plot
## scatterplot shows the average intensity of lipids detected in WT vs. Pla2g2fKO samples
## x-axis is Log10 transformed fold-change of WT/Blank
## y-axis is Log10 transformed fold-change of Pla2g2fKO/Blank
## colored dots are lipids with FDR < 0.1, and they are colored based on fold-change of Pla2g2fKO/WT

source("./code/functions/scatterplot functions.r") # load functions for scatterplots

out_filepath = "./plots/scatter/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]
   counts_expr <- counts_list[[i]]

   grp1_cols <- counts_expr[1:6]
   grp2_cols <- tail(counts_expr, -6)
   data$mean1 <- rowMeans(data[grp1_cols])
   data$mean2 <- rowMeans(data[grp2_cols])

   make_scatter(data, title, 10)
   ggsave(filename = paste0(out_filepath, i, " Scatter plot for ", title, ".pdf"), width = 10, height = 10)
}

# volcano plot
out_filepath = "./plots/volcano/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]
   make_volcano(data, title, FDR_cutoff = 0.1, n = 5)
   ggsave(filename = paste0(out_filepath, i, " volcano plot for ", title, ".pdf"), width = 10, height = 10)
}


## composition analysis
## saturation vs chain length, bubble size is -log(FDR), color is fold-change

# Extract acyl chain & double bond information for all data
source("code/functions/FA visualizations.r") # load functions for acyl chain analysis & visualization

expr_list
selected_expr_list <- expr_list[c(2, 7, 11)]
selected_expr_list

data_list1 <- list()
for(i in c(2, 7, 11, 12)){
  expr <- expr_list[i]
  data <- data_list[[i]]

  data$double_bonds <- sapply(data$lipid, extract_double_bonds)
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
}

names(data_list1)
head(data_list1[[1]])
unique(data_list1[[1]]$type)

lipid_classes <- unique(data_list1[[1]]$type)

out_filepath = "./plots/composition/"
dir.create(out_filepath, F)

for(i in 1:length(data_list1)) {
   data_i <- data_list1[[i]]
   title <- names(data_list1)[i]

   for(j in lipid_classes){
      data_j = filter(data_i, type == j)
      db <- unlist(data_j$double_bonds)

      color_limits <- max(abs(data_j$logFC))
      custom_colors <- viridis(3)

      data_j %>%
         ggplot(aes(x=chain_length, y=double_bonds, size=-log10(FDR), color = logFC)) +
         geom_point(alpha=0.5) +
         scale_size(range = c(1, 10), name="-Log10(FDR)") +
         theme_bw(base_size = 30) +
         ylab("Number of Double Bonds") +
         xlab("Number of Carbon Atoms") +
         scale_y_continuous(breaks = seq(min(db), max(db), by = 2)) +
         theme(legend.position = "right", 
               panel.grid.major = element_line(color = "#dbdbdb", size = 0.5), 
               panel.grid.minor = element_line(color = "#dbdbdb", size = 0.5), 
               aspect.ratio = 1) +
         scale_color_gradient2(
           low = custom_colors[1],   # Color for negative values
           mid = custom_colors[2],   # Color for zero
           high = custom_colors[3],  # Color for positive values
           midpoint = 0,             # This explicitly sets 0 as the midpoint color
           limits = c(-color_limits, color_limits),    # Ensures scale covers full range symmetrically
           name = "LogFC"            # Change legend title if desired
         )

      ggsave(filename = paste0(out_filepath, i, " Composition for ", j, " in ", title, ".pdf"), width = 10, height = 10)
   }
}


out_filepath = "./plots/bar/composition_no_FDR/"
dir.create(out_filepath, F)

for(i in 1:length(data_list1)) {
   data_i <- data_list1[[i]]
   title <- names(data_list1)[i]

   for(j in lipid_classes){
      data_j = filter(data_i, type == j)
      db <- unlist(data_j$double_bonds)

      color_limits <- max(abs(data_j$logFC))
      custom_colors <- viridis(3)

      data_j %>%
         ggplot(aes(x=chain_length, y=double_bonds, color = logFC)) +
         geom_point(alpha=0.5, size = 10) +
         theme_bw(base_size = 30) +
         ylab("Number of Double Bonds") +
         xlab("Number of Carbon Atoms") +
         scale_y_continuous(breaks = seq(min(db), max(db), by = 2)) +
         theme(legend.position = "right", 
               panel.grid.major = element_line(color = "#dbdbdb", size = 0.5), 
               panel.grid.minor = element_line(color = "#dbdbdb", size = 0.5), 
               aspect.ratio = 1) +
         scale_color_gradient2(
           low = custom_colors[1],   # Color for negative values
           mid = custom_colors[2],   # Color for zero
           high = custom_colors[3],  # Color for positive values
           midpoint = 0,             # This explicitly sets 0 as the midpoint color
           limits = c(-color_limits, color_limits),    # Ensures scale covers full range symmetrically
           name = "LogFC"            # Change legend title if desired
         )

      ggsave(filename = paste0(out_filepath, i, " Composition for ", j, " in ", title, ".pdf"), width = 10, height = 10)
   }
}



# scatter plot to visualize lipid export in neuronal organoids
# X-axis: log2(fold change in mCherry organoid media/cell)
# Y-axis: log2(fold change in PLA organoid media/cell)

org_export <- read.csv("./data/organoid data 4 groups.csv")%>%
              select(-c(15:39)) 
colnames(org_export)

org_cells <- data_list[[2]] %>% select(-c(2:5, 7:20))
org_media <- data_list[[11]] %>% select(-c(2:5, 7:20))

org_data <- merge(org_cells, org_media, by = "lipid")
org_data$sig <- (org_data$FDR.x < 0.1 | org_data$FDR.y < 0.1)
org_data <- select(org_data, lipid, sig)

org_export <- merge(org_export, org_data, by = "lipid")
org_export$mCherry_ratio_mean <- rowMeans(org_export[c(3:8)])
org_export$PLA_ratio_mean <- rowMeans(org_export[c(9:14)])

head(org_export)
colnames(org_export)

org_export_sig <- filter(org_export, sig == TRUE)

dim(org_export_sig)

org_export %>%
   ggplot(aes(x = log2(mCherry_ratio_mean), y = log2(PLA_ratio_mean))) +
   geom_point(color = "grey") + # plot all points in grey
   geom_point(data = org_export_sig, aes(color = type)) + # plot FDR<0.1 points in LogFC color
   # geom_text_repel(data=head(org_data_sig, 5),
   #                      aes(label=lipid),  
   #                      size=5,
   #                      nudge_y = 0.2,    
   #                      nudge_x = 0.2) +
   theme_classic(base_size = 20) +
   scale_color_manual(values = lipid_colors_dict) +
   theme(aspect.ratio = 1) +
   xlab("Log2(mCherry Export Ratio)") +
   ylab("Log2(PLA2 Export Ratio)") +
   facet_wrap(~type)

ggsave("./plots/scatter/organoid export ratio.pdf", width = 10, height = 10)

# heatmaps for export ratio
source("./code/functions/heatmaps functions.r")

org_data_zsc <- org_export_sig %>%
   calculate_z_scores(cols = c(3:14)) %>%
   arrange(type)
rownames(org_data_zsc) <- org_data_zsc$lipid
head(org_data_zsc)

org_grp <- c(rep("media organoid mCherry", 6), rep("media organoid PLA", 6))
grp_color_dict

org_data_zsc %>% 
   make_heatmap("organoid export ratio", 
                org_grp, 
                grp_color_dict[unique(org_grp)], 
                lipid_colors_dict[unique(org_export_sig$type)], 
                path = "./plots/heatmaps/")
