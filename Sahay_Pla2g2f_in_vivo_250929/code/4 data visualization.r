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

# set WD
getwd()
setwd("")

# read in analyzed data
analyzed_filepath = "./data/edgeR_results/"
analyzed_file_list = list.files(path=analyzed_filepath, pattern=".csv", all.files=FALSE, full.names=FALSE)
expr_list <- str_sub(analyzed_file_list, 3, -5)
expr_list

data_list <- list()
for (i in 1:length(expr_list)) {
   data <- read_csv(paste0(analyzed_filepath, analyzed_file_list[[i]]), show_col_types = FALSE)
   data$type[data$type == "Ch-D7"] = "Ch_D7"
   data$lipid <- make.unique(as.character(data$lipid))
   data_list[[expr_list[[i]]]] <- data
}
anyDuplicated(data_list[[1]]$lipid) # check for duplicated lipids
table(data_list[[1]]$type)

write.csv(table(data_list[[1]]$type), file = "./data/all lipids detected.csv", row.names = FALSE)
write.csv(table(data_list[[4]]$type), file = "./data/grade AB lipids detected.csv", row.names = FALSE)

sapply(data_list, dim)
head(data_list[[1]])
names(data_list)

# specify where ion intensity values are in the dataframe, excluding blank
colnames(data_list[[1]])
colnames(data_list[[2]])
colnames(data_list[[3]])

counts_expr1 = 9:16
counts_expr2 = 9:17
counts_expr3 = 9:15
counts_list <- list(counts_expr1, counts_expr2, counts_expr3, counts_expr1, counts_expr2, counts_expr3)

# output folder
out_filepath = "./plots/"
dir.create(out_filepath, F)

# functions folder
functions_filepath = "./code/functions/"

# lipid colors
## color palette was generated using https://medialab.github.io/iwanthue/
lipid_classes <- unique(data_list[[1]]$type)
lipid_classes
length(lipid_classes) # need 27 colors for all lipids
lipid_colors_dict <- c(Cer = "#cba737", CerPE = "#9858cc", Ch = "#c244a8", # Ch_D7 = "#65bc3f", 
                       ChE = "#4ac26f", CL = "#d6417f", DG = "#a2b937", FA = "#5e72dd",
                       GM1 = "#4a8a30", GM2 = "#da7fd6", GM3 = "#7e862b", Hex1Cer = "#5a63a9",
                       Hex2Cer = "#e0812e", LPC = "#4f9ed5", LPE = "#d64340", LPG = "#3abec8",
                       LPI = "#a8562c", LPS = "#58c3a1", MG = "#975088", PA = "#7bb26f",
                       PC = "#ab95da", PE = "#5c6c2c", PG = "#e484a0", PI= "#34805b",
                       PS = "#a94b59", SM = "#b7b367", SPH = "#e1946d", TG = "#927131")
lipid_colors <- lipid_colors_dict[lipid_classes]
lipid_colors
length(lipid_colors) == length(lipid_classes)

## groups for visualization
grp_expr1 = c(rep("Pla2g2f KO", 3), rep("WT", 5))
grp_expr2 = c(rep("Pla2g2f OE", 4), rep("WT", 5))
grp_expr3 = c(rep("Pla2g2f OE", 4), rep("Pla2g2f KO", 3))
grp_list <- list(grp_expr1, grp_expr2, grp_expr3, grp_expr1, grp_expr2, grp_expr3)

grp_color_dict <- c("WT" = "black", 
                    "Pla2g2f OE" = "#53B3CB", 
                    "Pla2g2f KO" = "#359566")

# PCA
source(paste0(functions_filepath, "PCA plot functions.r")) # load functions for PCA analysis & visualization

## where to save the pca plots
out_filepath = "./plots/pca/"
dir.create(out_filepath, F)

## calculate principal component

out_filepath = "./plots/pca/scree/"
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
### 2D PCA plots
out_filepath = "./plots/pca/"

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

# ## PCA for 3 groups
# # create another data table for 3 groups of data
# data1 <- data_list[[4]] %>% select(lipid, type, logFC, FDR, all_of(9:16)) %>%
#                             rename(logFC1 = logFC, FDR1 = FDR)  # KO vs WT data
# data2 <- data_list[[5]] %>% select(lipid, logFC, FDR, all_of(9:12), blank) %>%
#                               rename(logFC2 = logFC, FDR2 = FDR) # OE vs WT data

# data_all_grp <- reduce(list(data1, data2), ~merge(.x, .y, by = "lipid"))
# data_all_grp <- data_all_grp %>% 
#    select(lipid, type, logFC1, FDR1, logFC2, FDR2, Z1, Z2, Z3, Z4, Z5, O1, O2, O3, O4, K1, K2, K3, blank)
# data_sig <- filter(data_all_grp, FDR1 < 0.1 | FDR2 < 0.1)
# all_grp <- c(rep("WT", 5), rep("Pla2g2f OE", 4), rep("Pla2g2f KO", 3))

# write.csv(data_all_grp, file = "./data/grade AB 3 groups full.csv", row.names = FALSE)
# write.csv(data_sig, file = "./data/grade AB 3 groups FDR01.csv", row.names = FALSE)

# # calculate PCA results 
# colnames(data_all_grp)

# pca_results_all <- calculate_pc(data_all_grp, 7:18)
# make_pca_plot(pca_results_all, all_grp, grp_color_dict, "All 3 Groups")
# ggsave(filename = paste0(out_filepath, 7, " PCA for all 3 groups.pdf"), width = 10, height = 10)

# pca_results_fdr <- calculate_pc(data_sig, 7:18)
# make_pca_plot(pca_results_fdr, all_grp, grp_color_dict, "All 3 Groups (FDR<0.1)")
# ggsave(filename = paste0(out_filepath, 7, " PCA for all 3 groups FDR01.pdf"), width = 10, height = 10)

# make_3d_pca_plot(pca_results_all, all_grp, grp_color_dict, out_filepath, "all 3 groups", 7)
# make_3d_pca_plot(pca_results_fdr, all_grp, grp_color_dict, out_filepath, "all 3 groups FDR01", 7)

# Ridgeplots  
## Ridgeplot shows fold change as a density distribution of lipids for each class
## x-axis is Log2(Fold change KO vs WT)
## y-axis is number of lipids (not to scale as different lipid classes has different total number of lipids)
## Density distribution cannot be generated for lipid classes with <3 lipids
source(paste0(functions_filepath, "ridgeplot functions.r")) # load functions for ridge plots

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
source(paste0(functions_filepath, "heatmaps functions.r")) # load functions for heatmaps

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
   heatmap_results_list[[paste0("result_expr", i)]] <- heatmap_results
   heatmap_results_list_FDR[[paste0("results_expr", i)]] <- heatmap_results_FDR
}

sapply(heatmap_results_list, dim) 
head(heatmap_results_list[[1]])
dim(heatmap_results_list_FDR[[1]]) 
head(heatmap_results_list_FDR[[1]])

## make heatmaps
out_filepath = "./plots/heatmaps/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- heatmap_results_list[[i]]
   data_fdr <- heatmap_results_list_FDR[[i]]  
   grp <- grp_list[[i]]

   rownames(data) <- data$lipid
   rownames(data_fdr) <- data_fdr$lipid

   make_heatmap(data, title, grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
   make_heatmap(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
}

# heatmap_results_all_grp <- calculate_z_scores(data_all_grp, cols = c(7:18))
# heatmap_results_fdr <- calculate_z_scores(data_sig, cols = c(7:18))

# rownames(heatmap_results_all_grp) <- heatmap_results_all_grp$lipid
# rownames(heatmap_results_fdr) <- heatmap_results_fdr$lipid

# make_heatmap(heatmap_results_all_grp, "all 3 groups", all_grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, 7, " "))
# make_heatmap(heatmap_results_fdr, "all 3 groups FDR01", all_grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, 7, " "))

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

# make_heatmap6(heatmap_results_all_grp, "all 3 groups", all_grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, 7, " "))
# make_heatmap6(heatmap_results_fdr, "all 3 groups FDR01", all_grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, 7, " "))

# cluster by rows
out_filepath = "./plots/heatmaps/cluster rows/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- heatmap_results_list[[i]]
   data_fdr <- heatmap_results_list_FDR[[i]]  
   grp <- grp_list[[i]]

   rownames(data) <- data$lipid
   rownames(data_fdr) <- data_fdr$lipid

   make_heatmap2(data, title, grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
   make_heatmap2(data_fdr, paste0(title, "_FDR_0.1"), grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
}

dev.off()

# make separate heatmaps for each lipid class
# assign lipid categories
lipid_category_map <- read.csv("./data/lipid category map.csv")
lipid_category_map

lipid_cate <- unique(lipid_category_map$category)
lipid_cate

for (i in 1:length(expr_list)) {
   heatmap_results_list[[i]] <- heatmap_results_list[[i]] %>%
      left_join(lipid_category_map, by = "type")
   heatmap_results_list_FDR[[i]] <- heatmap_results_list_FDR[[i]]  %>%
      left_join(lipid_category_map, by = "type")
}

table(heatmap_results_list[[1]]$category)
table(heatmap_results_list[[4]]$category)

out_filepath = "./plots/heatmaps/per class/"
dir.create(out_filepath, F)

for (i in seq_along(expr_list)) {
   title <- expr_list[i]
   data <- heatmap_results_list[[i]]
   data_fdr <- heatmap_results_list_FDR[[i]]  
   grp <- grp_list[[i]]

   for(j in lipid_cate){
      plot_data <- filter(data, category == j) %>%
         select(-category)
      plot_data_fdr <- filter(data_fdr, category == j) %>%
         select(-category)

      if (nrow(plot_data) != 0) {
         rownames(plot_data) <- plot_data$lipid
         make_heatmap6(plot_data, paste0(title, " ", j), grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
         }
      
      if (nrow(plot_data_fdr) != 0) {
         rownames(plot_data_fdr) <- plot_data_fdr$lipid
         make_heatmap6(plot_data_fdr, paste0(title, "_FDR_0.1", j), grp, grp_color_dict, lipid_colors_dict, path = paste0(out_filepath, i, " "))
         }
   }
}

# scatter plot
## scatterplot shows the average intensity of lipids detected in WT vs. Pla2g2fKO samples
## x-axis is Log10 transformed fold-change of WT/Blank
## y-axis is Log10 transformed fold-change of Pla2g2fKO/Blank
## colored dots are lipids with FDR < 0.1, and they are colored based on fold-change of Pla2g2fKO/WT

source(paste0(functions_filepath, "scatterplot functions.r")) # load functions for scatterplots

out_filepath = "./plots/scatter/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]
   make_scatter(data, title, 14)
   ggsave(filename = paste0(out_filepath, i, " Scatter plot for ", title, ".pdf"), width = 10, height = 10)
}

# volcano plot
out_filepath = "./plots/volcano/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]
   make_volcano(data, title, 0.1, 10)
   ggsave(filename = paste0(out_filepath, i, " Volcano plot for ", title, ".pdf"), width = 10, height = 10)
}

# bar plots for each class
## bar plots show normalized average intensity of each lipid
## After average is calculated for each group, lipids are normalized by dividing over the larger group
out_filepath = "./plots/bar/normalized intensity/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   title <- expr_list[i]
   data <- data_list[[i]]

   bar_data <- data[c("mean1","mean2")] %>% 
    apply(1, function(x)(x/max(x))) %>% # range normalization by dividing over the maximum
    t() %>%
    as_tibble() %>%
    mutate(lipid = data$lipid,
            type = data$type) %>%
    as.data.frame() %>%
    melt(id = c("lipid", "type"))

   for (lipid_class in lipid_classes) {
   bar_data %>%
        filter(type == lipid_class) %>%
        ggplot(aes(x = lipid, y = value, fill = variable)) +
        geom_col(position = "dodge") +
        xlab("") +
        ylab("Normalized Intensity") +
        ggtitle(paste0("Normalized intensity for ", lipid_class)) +
        theme_classic(base_size = 20) +
        theme(axis.text.x = element_text(angle = 90)) +
        scale_fill_manual(values = c("#4E4E4E", "#53B3CB"))
    # readline(prompt="Press [enter] to proceed")
    ggsave(filename = paste0(out_filepath, i, " Normalized intensity for ", lipid_class, " in ", title, ".pdf"), width = 10, height = 10)
   }
}

# some lipid classes have too many lipids, so their names get squished on the x-axis
# these can be fixed by changing the font size of the text in a figure editor (e.g. Affinity Designer)

# Acyl chain length & double bond composition plots
# Extract acyl chain & double bond information for all data
# source("code/functions/FA visualizations.r") # load functions for acyl chain analysis & visualization

# expr_list
# selected_expr_list <- expr_list[c(4, 5, 6)]
# selected_expr_list

# data_list1 <- list()
# for(i in c(4, 5, 6)){
#   expr <- expr_list[i]
#   data <- data_list[[i]]

#   data$double_bonds <- sapply(data$lipid, extract_double_bonds)
#   data$chain_length <- sapply(data$lipid, extract_chain_length)

#   data_list1[[expr]] <- data
# }

# names(data_list1)
# head(data_list1[[1]])
# unique(data_list1[[1]]$type)

# lipid_classes <- unique(data_list1[[1]]$type)

# out_filepath = "./plots/composition/"
# dir.create(out_filepath, F)

# for(i in 1:length(data_list1)) {
#    data_i <- data_list1[[i]]
#    title <- names(data_list1)[i]

#    for(j in lipid_classes){
#       data_j = filter(data_i, type == j)
#       db <- unlist(data_j$double_bonds)

#       color_limits <- max(abs(data_j$logFC))
#       custom_colors <- viridis(3)

#       data_j %>%
#          ggplot(aes(x=chain_length, y=double_bonds, size=-log10(FDR), color = logFC)) +
#          geom_point(alpha=0.5) +
#          scale_size(range = c(1, 10), name="-Log10(FDR)") +
#          theme_bw(base_size = 30) +
#          ylab("Number of Double Bonds") +
#          xlab("Number of Carbon Atoms") +
#          scale_y_continuous(breaks = seq(min(db), max(db), by = 2)) +
#          theme(legend.position = "right", 
#                panel.grid.major = element_line(color = "#dbdbdb", size = 0.5), 
#                panel.grid.minor = element_line(color = "#dbdbdb", size = 0.5), 
#                aspect.ratio = 1) +
#          scale_color_gradient2(
#            low = custom_colors[1],   # Color for negative values
#            mid = custom_colors[2],   # Color for zero
#            high = custom_colors[3],  # Color for positive values
#            midpoint = 0,             # This explicitly sets 0 as the midpoint color
#            limits = c(-color_limits, color_limits),    # Ensures scale covers full range symmetrically
#            name = "LogFC"            # Change legend title if desired
#          )

#       ggsave(filename = paste0(out_filepath, i, " Composition for ", j, " in ", title, ".pdf"), width = 10, height = 10)
#    }
# }
