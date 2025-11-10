# This code visualizes lipidomics data in the following ways
## 1. Principal component analysis of variation between samples
## 2. Heat plots of total ion intensity & Log2(fold change over blank) for each genotype

# clean environment
rm(list=ls())

# import packages
library(dplyr)
library(tidyverse)
library(ggplot2)
library(viridis)
library(circlize)

# Get package versions
get_package_version <- function(package_name) {
  package_version <- as.character(packageVersion(package_name))
  return(package_version)
}
packages <- c("dplyr", "tidyverse", "ggplot2", "viridis", "circlize")
package_versions <- sapply(packages, get_package_version)
print(package_versions)

# set WD
getwd()
setwd("")

# LIGER plots
## read in LIGER data
liger_filepath = "./liger 250701/"
FA_files = list.files(path = paste0(liger_filepath, "FA_output/"), pattern = "csv")[c(2,5,6,7,11)]
matchedpairs_files = list.files(path = paste0(liger_filepath, "matched_ttest/"), pattern = "csv")[c(2,5,6,7,11)]
sum_files = list.files(path = paste0(liger_filepath, "sum/"), pattern = "csv")[c(2,5,6,7,11)]

FA_files
matchedpairs_files
sum_files

expr_list <- str_sub(FA_files, 1, -10)
expr_list

FA_rxn_list <- list()
matched_rxn_list <- list()
sum_rxn_list <- list()
for(i in 1:length(expr_list)){
   FA_data <- read_csv(paste0(liger_filepath, "FA_output/", FA_files[[i]]), show_col_types = FALSE) %>%
         rename(reaction = "Reaction", 
                gene_code = "Gene Code", 
                gene = "Gene",
                lipid1 = "Lipid 1", 
                lipid2 = "Lipid 2",
                tts = "T-Statistic", 
                pval = "P-Value", 
                zsc = "Z-Score") %>%
         mutate(rxn = paste0(lipid1, " -> ", lipid2)) %>%
         distinct(reaction, .keep_all = TRUE)

   matched_data <- read_csv(paste0(liger_filepath, "matched_ttest/", matchedpairs_files[[i]]), show_col_types = FALSE) %>%
         rename(match1 = "Match 1", match2 = "Match 2",
                lipid1 = "Lipid 1", lipid2 = "Lipid 2", 
                number = "Number", 
                gene = "Gene", 
                reaction = "Reaction", 
                tts = "T-Statistic", pval = "P-Value", zsc = "Z-Score") %>%
         mutate(rxn = paste0(match1, " -> ", match2)) %>%
         distinct(rxn, .keep_all = TRUE)
   matched_data$lipid1 <- str_replace_all(matched_data$lipid1, 
                                  c("P-PC" = "P_PC", 
                                    "O-LPC" = "O_LPC", 
                                    "P-LPC" = "P_LPC",
                                    "O-DG" = "O_DG", 
                                    "O-PC" = "O_PC", 
                                    "P-PE" = "P_PE", 
                                    "O-PE" = "O_PE")
                                    )
   matched_data$lipid2 <- str_replace_all(matched_data$lipid2, 
                                  c("P-PC" = "P_PC", 
                                    "O-LPC" = "O_LPC", 
                                    "P-LPC" = "P_LPC",
                                    "O-DG" = "O_DG", 
                                    "O-PC" = "O_PC", 
                                    "P-PE" = "P_PE", 
                                    "O-PE" = "O_PE"))

   sum_data <- read_csv(paste0(liger_filepath, "sum/", sum_files[[i]]), show_col_types = FALSE) %>%
         rename(gene = "Gene", 
                reaction = "Reaction",
                lipid1 = "Lipid 1", lipid2 = "Lipid 2",
                tts = "T-Statistic", pval = "P-Value", zsc = "Z-Score") %>%
         mutate(rxn = paste0(lipid1, " -> ", lipid2))
   sum_data$lipid2 <- str_replace_all(sum_data$lipid2, 
                                  c("P-PC" = "P_PC", 
                                    "O-LPC" = "O_LPC", 
                                    "O-DG" = "O_DG", 
                                    "O-PC" = "O_PC", 
                                    "P-PE" = "P_PE", 
                                    "O-PE" = "O_PE"))

   FA_rxn_list[[expr_list[i]]] <- FA_data 
   matched_rxn_list[[expr_list[i]]] <- matched_data
   sum_rxn_list[[expr_list[i]]] <- sum_data
}

sapply(FA_rxn_list, dim)
sapply(matched_rxn_list, dim)
sapply(sum_rxn_list, dim)

## bar plots
source("./code/functions/liger visual.r")

out_filepath = "./plots/liger/FA conversions/"
dir.create(path = out_filepath, F, recursive = TRUE)

### FA conversion reactions
### Some reactions are assigned by chatGPT, so need to differentiate them from BIOPAN database
for(i in 1:length(expr_list)){
   FA_data <- FA_rxn_list[[i]] %>%
              mutate(chatGPT = str_detect(gene, "chatgpt")) 
   FA_data$zsc[FA_data$tts < 0] <- -1*FA_data$zsc[FA_data$tts < 0]
   title01 <- paste0("LIGER Predicted FA Reactions ", expr_list[i], " P<0.1")
   title005 <- paste0("LIGER Predicted FA Reactions ", expr_list[i], " P<0.05")
   
   make_liger_bar1(FA_data, title01, p_cutoff = 0.1)
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p01.pdf"), width = 10, height = 10)
   make_liger_bar1(FA_data, title005, p_cutoff = 0.05)
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p005.pdf"), width = 10, height = 10)
   make_liger_bar1(filter(FA_data, chatGPT == FALSE), title01, p_cutoff = 0.1) # no chatGPT reactions
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p01 noGPT.pdf"), width = 10, height = 10)
   make_liger_bar1(filter(FA_data, chatGPT == FALSE), title01, p_cutoff = 0.05) # no chatGPT reactions
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p005 noGPT.pdf"), width = 10, height = 10)
}

### matched pairs of lipid conversion reactions
### there are many reactions in this category, first look at the breakdown

out_filepath = "./plots/liger/matched pair conversions/"
dir.create(path = out_filepath, F)

for(i in 1:length(expr_list)){
   matched_data <- matched_rxn_list[[i]] %>% 
                   filter(pval < 0.01)
   expr <- expr_list[i]
   lipid_substrate <- table(matched_data$lipid1[matched_data$tts > 0]) %>% as.data.frame()
   lipid_prod <- table(matched_data$lipid2[matched_data$tts > 0]) %>% as.data.frame()

   filename <- paste0(out_filepath, i, " matched pairs breakdown P001.csv")
   write("Lipid Substrates", file = filename)
   write_csv(lipid_substrate, file = filename, append = TRUE)
   write("------", file = filename, append = TRUE)
   write("Lipid Products", file = filename, append = TRUE)
   write_csv(lipid_prod, file = filename, append = TRUE)
}

### matched reactions
#### need additional lipid colors
lipid_classes <- unique(matched_rxn_list[[1]]$lipid2)
lipid_classes

length(lipid_classes) # need 21 colors for all lipids
lipid_colors_dict <- c(TG = "#cd9d47", P_LPC = "#7d66d0", 
                       PC = "#78b542", PS = "#c653bc",
                       # CAR = "#51aa77", CE = "#d03c6f", 
                       DG = "#4cbcd1", SM = "#c85b37",
                       PI = "#6985c9", Cer = "#767b35", 
                       PE = "#b76da8", PG = "#c66973", 
                       LPC = "#d83d53", LPG = "#4dc369",
                       LPS = "#904685", LPI = "#3e832d",
                       P_PC = "#ca95e2", LPE = "#abb046",
                       O_LPC = "#e888b0", O_DG = "#377c53",
                       O_PC = "#d84b29", P_PE = "#98642a",
                       Cer1P = "#9e4547", O_PE = "#e09366")

lipid_colors <- lipid_colors_dict[lipid_classes]
lipid_colors
length(lipid_colors) == length(lipid_classes)

#### Create chord diagrams
out_filepath = "./plots/liger/chord/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   data <- matched_rxn_list[[i]] %>% filter(pval < 0.05, tts > 0)
   expt <- expr_list[[i]]

   # keep only type information
   chord_data <- select(data, lipid1, lipid2)

   # create & save chord diagrams   
   pdf(paste0(out_filepath, expt, " chord.pdf"), width = 10, height = 10)
   chordDiagram(chord_data, 
               grid.col = lipid_colors_dict, 
               transparency = 0.5,
               directional = 1,
               direction.type = c("arrows", "diffHeight"),
               diffHeight  = -0.02,
               annotationTrack = "grid",
               annotationTrackHeight = c(0.05, 0.1),
               link.arr.type = "big.arrow",
               link.sort = TRUE,
               link.largest.ontop = TRUE)

   circos.trackPlotRegion(
      track.index = 1,
      bg.border = NA,
      panel.fun = function(x, y) {
         xlim = get.cell.meta.data("xlim")
         sector.index = get.cell.meta.data("sector.index")

         # Add names to the sector.
         circos.text(
            x = mean(xlim),
            y = 3.2,
            labels = sector.index,
            facing = "bending",
            cex = 3.5
            )
      }
)

dev.off()
}


for (i in 1:length(expr_list)) { # there are too many TAG & DAG conversions, focus on the remaining
   data <- matched_rxn_list[[i]] %>% 
           filter(pval < 0.05, tts > 0, !(lipid1 %in% c("TG", "DG") | lipid2 %in% c("TG", "DG")))
   expt <- expr_list[[i]]

   # keep only type information
   chord_data <- select(data, lipid1, lipid2)

   # create & save chord diagrams   
   pdf(paste0(out_filepath, expt, " no TGDG chord.pdf"), width = 10, height = 10)
   chordDiagram(chord_data, 
               grid.col = lipid_colors_dict, 
               transparency = 0.5,
               directional = 1,
               direction.type = c("arrows", "diffHeight"),
               diffHeight  = -0.02,
               annotationTrack = "grid",
               annotationTrackHeight = c(0.05, 0.1),
               link.arr.type = "big.arrow",
               link.sort = TRUE,
               link.largest.ontop = TRUE)

   circos.trackPlotRegion(
      track.index = 1,
      bg.border = NA,
      panel.fun = function(x, y) {
         xlim = get.cell.meta.data("xlim")
         sector.index = get.cell.meta.data("sector.index")

         # Add names to the sector.
         circos.text(
            x = mean(xlim),
            y = 3.2,
            labels = sector.index,
            facing = "bending",
            cex = 3.5
            )
      }
)

dev.off()
}


#### make bar plots for matched reactions
out_filepath = "./plots/liger/matched pair conversions/"
dir.create(out_filepath, F)

grep("gpt", matched_rxn_list[[1]]$gene, ignore.case = TRUE) # no use of chatGPT detected in this table

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   for(j in lipid_classes){
      matched_data <- matched_rxn_list[[i]] %>% filter(lipid2 == j, pval < 0.01)
      lipid_color <- lipid_colors_dict[j]
      if(dim(matched_data)[1] > 0){
         title <- paste0("LIGER Predicted Lipid Reactions into ", j, " (P<0.01)")
         matched_data$zsc[matched_data$tts < 0] <- -1*matched_data$zsc[matched_data$tts < 0]
         make_liger_bar2(matched_data, title, lipid_color)
         ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " reactions p001.pdf"), width = 10, height = 10)
      }
   }
}

#### some lipid classes have less matched lipids, use a different cutoff
lipid_classes
selected_lipid_classes <- c("PG", "PS", "PC", "PE")
for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   for(j in selected_lipid_classes){
      matched_data <- matched_rxn_list[[i]] %>% filter(lipid2 == j, pval < 0.05, str_detect(lipid1, "L")) # only look for lysophospholipid conversions
      lipid_color <- lipid_colors_dict[j]
      if(dim(matched_data)[1] > 0){
         title <- paste0("LIGER Predicted Lipid Reactions into ", j, " (P<0.05)")
         matched_data$zsc[matched_data$tts < 0] <- -1*matched_data$zsc[matched_data$tts < 0]
         make_liger_bar2(matched_data, title, lipid_color)
         ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " reactions p005.pdf"), width = 10, height = 10)
      }
   }
}

# ## boxplot to show all matched reactions
# ### not the best visual... 
# for (i in 1:length(expr_list)) {
#    data <- matched_rxn_list[[i]]
#    title = paste0(expr_list[i], "Matched Reactions Overview")

#    data %>% 
#       ggplot(aes(x = lipid2, y = tts, color = lipid2)) +
#       geom_boxplot(outlier.shape = NA) +  # Avoids clutter from outliers
#       geom_beeswarm(cex = 0.5, aes(alpha = -log10(pval))) +
#       xlab("Lipid Product") +
#       ylab("T-Statistic") +
#       ggtitle(title) +
#       scale_color_manual(values = lipid_colors_dict) +
#       theme_classic(base_size = 20) +
#       theme(aspect.ratio = 1, 
#             axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black")) +
#       guides(color = "none", 
#              alpha = guide_legend(position = "right")) 

#    ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " overview.pdf"), width = 10, height = 10)
# }

## bubble plot to show class sum conversions
out_filepath = "./plots/liger/class sum conversions/"
dir.create(path = out_filepath, F)

for(i in 1:length(expr_list)){
   data = sum_rxn_list[[i]] 
   # print(data)
   data$zsc[data$tts < 0] <- -1*data$zsc[data$tts < 0]
   data %>% 
        mutate(logP = -log10(pval), 
               pval_01 = case_when(pval < 0.1 ~ TRUE, 
                                   pval >= 0.1 ~ FALSE)) %>%
        arrange(zsc) %>%
        mutate(rxn = factor(rxn, rxn)) %>%
        ggplot(aes(x=zsc, y=rxn, color = pval_01, size = -log10(pval))) +
        geom_point(alpha = 0.5) +
        scale_size(range = c(5, 20), name="-Log10(P-Value)") +
        scale_color_manual(values = c("TRUE" = "#FFF275", "FALSE" = "#22ADFB"), name = "P < 0.1") +
        theme_minimal(base_size = 20) +
        ylab("Enriched Lipid Reactions") +
        xlab("Z-Score") +
        theme(aspect.ratio = 1, legend.position = "right") +
        ggtitle(paste0("LIGER Class Conversions ", expr_list[i]))

   ggsave(file = paste0(out_filepath, i, " ", expr_list[i], " all reactions.pdf"), width = 10, height = 10)
}

### many reactions are repeated (forward + reverse)

sum_rxn_list[[1]]$rxn
repeated_rxn <- c("TG -> DG", "PS -> PE", "PE -> LPE", "PS -> LPS", "PG -> LPG", "PI -> LPI", 
                  "PC -> LPC", "Cer1P -> Cer", "SM -> Cer", "O-PC -> O-LPC")
             
for(i in seq_along(expr_list)){
   data <- sum_rxn_list[[i]] %>% 
      filter(!rxn %in% repeated_rxn & !grepl("^O-PC -> O-LPC$", rxn, fixed = TRUE)) %>%
      mutate(pval_01 = case_when(pval < 0.1 ~ TRUE, 
                                 pval >= 0.1 ~ FALSE), 
             zsc = case_when(tts < 0 ~ -1*zsc, 
                            tts >=0 ~ zsc)) %>%
      arrange(zsc) %>%
      mutate(rxn = factor(rxn, rxn))

   p <- data %>% 
        ggplot(aes(x=zsc, y=rxn, color = pval_01)) +
        geom_point(size = 10, alpha = 0.8) +
        scale_color_manual(values = c("black", "#00b4d8")) +
        theme_bw(base_size = 20) +
        ylab("Lipid Reactions") +
        xlab("Z-Score") +
        theme(aspect.ratio = 1, 
              legend.position = "right", 
              panel.grid.minor = element_blank()) + 
        ggtitle(paste0("LIGER Class Conversions ", expr_list[i]))

   ggsave(p, file = paste0(out_filepath, i, " ", expr_list[i], " all forward reactions.pdf"), width = 10, height = 10)
}

dev.off()
graphics.off()



## check on LIGER analysis for organoid cells without 3A

# LIGER plots
## read in LIGER data
liger_filepath = "./liger 250910/"
FA_files = list.files(path = paste0(liger_filepath, "FA_output/"), pattern = "csv")
matchedpairs_files = list.files(path = paste0(liger_filepath, "matched_ttest/"), pattern = "csv")
sum_files = list.files(path = paste0(liger_filepath, "sum/"), pattern = "csv")

FA_files
matchedpairs_files
sum_files

expr_list <- str_sub(FA_files, 1, -10)
expr_list

FA_rxn_list <- list()
matched_rxn_list <- list()
sum_rxn_list <- list()
for(i in 1:length(expr_list)){
   FA_data <- read_csv(paste0(liger_filepath, "FA_output/", FA_files[[i]]), show_col_types = FALSE) %>%
         rename(reaction = "Reaction", 
                gene_code = "Gene Code", 
                gene = "Gene",
                lipid1 = "Lipid 1", 
                lipid2 = "Lipid 2",
                tts = "T-Statistic", 
                pval = "P-Value", 
                zsc = "Z-Score") %>%
         mutate(rxn = paste0(lipid1, " -> ", lipid2)) %>%
         distinct(reaction, .keep_all = TRUE)

   matched_data <- read_csv(paste0(liger_filepath, "matched_ttest/", matchedpairs_files[[i]]), show_col_types = FALSE) %>%
         rename(match1 = "Match 1", match2 = "Match 2",
                lipid1 = "Lipid 1", lipid2 = "Lipid 2", 
                number = "Number", 
                gene = "Gene", 
                reaction = "Reaction", 
                tts = "T-Statistic", pval = "P-Value", zsc = "Z-Score") %>%
         mutate(rxn = paste0(match1, " -> ", match2)) %>%
         distinct(rxn, .keep_all = TRUE)
   matched_data$lipid1 <- str_replace_all(matched_data$lipid1, 
                                  c("P-PC" = "P_PC", 
                                    "O-LPC" = "O_LPC", 
                                    "P-LPC" = "P_LPC",
                                    "O-DG" = "O_DG", 
                                    "O-PC" = "O_PC", 
                                    "P-PE" = "P_PE", 
                                    "O-PE" = "O_PE")
                                    )
   matched_data$lipid2 <- str_replace_all(matched_data$lipid2, 
                                  c("P-PC" = "P_PC", 
                                    "O-LPC" = "O_LPC", 
                                    "P-LPC" = "P_LPC",
                                    "O-DG" = "O_DG", 
                                    "O-PC" = "O_PC", 
                                    "P-PE" = "P_PE", 
                                    "O-PE" = "O_PE"))

   sum_data <- read_csv(paste0(liger_filepath, "sum/", sum_files[[i]]), show_col_types = FALSE) %>%
         rename(gene = "Gene", 
                reaction = "Reaction",
                lipid1 = "Lipid 1", lipid2 = "Lipid 2",
                tts = "T-Statistic", pval = "P-Value", zsc = "Z-Score") %>%
         mutate(rxn = paste0(lipid1, " -> ", lipid2))
   sum_data$lipid2 <- str_replace_all(sum_data$lipid2, 
                                  c("P-PC" = "P_PC", 
                                    "O-LPC" = "O_LPC", 
                                    "O-DG" = "O_DG", 
                                    "O-PC" = "O_PC", 
                                    "P-PE" = "P_PE", 
                                    "O-PE" = "O_PE"))

   FA_rxn_list[[expr_list[i]]] <- FA_data 
   matched_rxn_list[[expr_list[i]]] <- matched_data
   sum_rxn_list[[expr_list[i]]] <- sum_data
}

sapply(FA_rxn_list, dim)
sapply(matched_rxn_list, dim)
sapply(sum_rxn_list, dim)

## bar plots
source("./code/functions/liger visual.r")

out_filepath = "./plots/liger/FA conversions/2 media organoid PLA vs mCherry no 3A/"
dir.create(path = out_filepath, F, recursive = TRUE)

### FA conversion reactions
### Some reactions are assigned by chatGPT, so need to differentiate them from BIOPAN database
for(i in 1:length(expr_list)){
   FA_data <- FA_rxn_list[[i]] %>%
              mutate(chatGPT = str_detect(gene, "chatgpt")) 
   FA_data$zsc[FA_data$tts < 0] <- -1*FA_data$zsc
   title01 <- paste0("LIGER Predicted FA Reactions ", expr_list[i], " P<0.1")
   title005 <- paste0("LIGER Predicted FA Reactions ", expr_list[i], " P<0.05")
   
   make_liger_bar1(FA_data, title01, p_cutoff = 0.1)
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p01.pdf"), width = 10, height = 10)
   make_liger_bar1(FA_data, title005, p_cutoff = 0.05)
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p005.pdf"), width = 10, height = 10)
   make_liger_bar1(filter(FA_data, chatGPT == FALSE), title01, p_cutoff = 0.1) # no chatGPT reactions
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p01 noGPT.pdf"), width = 10, height = 10)
   make_liger_bar1(filter(FA_data, chatGPT == FALSE), title01, p_cutoff = 0.05) # no chatGPT reactions
   ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p005 noGPT.pdf"), width = 10, height = 10)
}

### matched pairs of lipid conversion reactions
### there are many reactions in this category, first look at the breakdown

out_filepath = "./plots/liger/matched pair conversions/2 media organoid PLA vs mCherry no 3A/"
dir.create(path = out_filepath, F)

for(i in 1:length(expr_list)){
   matched_data <- matched_rxn_list[[i]] %>% 
                   filter(pval < 0.01)
   expr <- expr_list[i]
   lipid_substrate <- table(matched_data$lipid1[matched_data$tts > 0]) %>% as.data.frame()
   lipid_prod <- table(matched_data$lipid2[matched_data$tts > 0]) %>% as.data.frame()

   filename <- paste0(out_filepath, i, " matched pairs breakdown P001.csv")
   write("Lipid Substrates", file = filename)
   write_csv(lipid_substrate, file = filename, append = TRUE)
   write("------", file = filename, append = TRUE)
   write("Lipid Products", file = filename, append = TRUE)
   write_csv(lipid_prod, file = filename, append = TRUE)
}

### matched reactions
#### need additional lipid colors
lipid_classes <- unique(matched_rxn_list[[1]]$lipid2)
lipid_classes

length(lipid_classes) # need 21 colors for all lipids
lipid_colors_dict <- c(TG = "#cd9d47", P_LPC = "#7d66d0", 
                       PC = "#78b542", PS = "#c653bc",
                       # CAR = "#51aa77", CE = "#d03c6f", 
                       DG = "#4cbcd1", SM = "#c85b37",
                       PI = "#6985c9", Cer = "#767b35", 
                       PE = "#b76da8", PG = "#c66973", 
                       LPC = "#d83d53", LPG = "#4dc369",
                       LPS = "#904685", LPI = "#3e832d",
                       P_PC = "#ca95e2", LPE = "#abb046",
                       O_LPC = "#e888b0", O_DG = "#377c53",
                       O_PC = "#d84b29", P_PE = "#98642a",
                       Cer1P = "#9e4547", O_PE = "#e09366")

lipid_colors <- lipid_colors_dict[lipid_classes]
lipid_colors
length(lipid_colors) == length(lipid_classes)

#### Create chord diagrams
out_filepath = "./plots/liger/chord/2 media organoid PLA vs mCherry no 3A/"
dir.create(out_filepath, F)

for (i in 1:length(expr_list)) {
   data <- matched_rxn_list[[i]] %>% filter(pval < 0.05, tts > 0)
   expt <- expr_list[[i]]

   # keep only type information
   chord_data <- select(data, lipid1, lipid2)

   # create & save chord diagrams   
   pdf(paste0(out_filepath, expt, " chord.pdf"), width = 10, height = 10)
   chordDiagram(chord_data, 
               grid.col = lipid_colors_dict, 
               transparency = 0.5,
               directional = 1,
               direction.type = c("arrows", "diffHeight"),
               diffHeight  = -0.02,
               annotationTrack = "grid",
               annotationTrackHeight = c(0.05, 0.1),
               link.arr.type = "big.arrow",
               link.sort = TRUE,
               link.largest.ontop = TRUE)

   circos.trackPlotRegion(
      track.index = 1,
      bg.border = NA,
      panel.fun = function(x, y) {
         xlim = get.cell.meta.data("xlim")
         sector.index = get.cell.meta.data("sector.index")

         # Add names to the sector.
         circos.text(
            x = mean(xlim),
            y = 3.2,
            labels = sector.index,
            facing = "bending",
            cex = 3.5
            )
      }
)

dev.off()
}


for (i in 1:length(expr_list)) { # there are too many TAG & DAG conversions, focus on the remaining
   data <- matched_rxn_list[[i]] %>% 
           filter(pval < 0.05, tts > 0, !(lipid1 %in% c("TG", "DG") | lipid2 %in% c("TG", "DG")))
   expt <- expr_list[[i]]

   # keep only type information
   chord_data <- select(data, lipid1, lipid2)

   # create & save chord diagrams   
   pdf(paste0(out_filepath, expt, " no TGDG chord.pdf"), width = 10, height = 10)
   chordDiagram(chord_data, 
               grid.col = lipid_colors_dict, 
               transparency = 0.5,
               directional = 1,
               direction.type = c("arrows", "diffHeight"),
               diffHeight  = -0.02,
               annotationTrack = "grid",
               annotationTrackHeight = c(0.05, 0.1),
               link.arr.type = "big.arrow",
               link.sort = TRUE,
               link.largest.ontop = TRUE)

   circos.trackPlotRegion(
      track.index = 1,
      bg.border = NA,
      panel.fun = function(x, y) {
         xlim = get.cell.meta.data("xlim")
         sector.index = get.cell.meta.data("sector.index")

         # Add names to the sector.
         circos.text(
            x = mean(xlim),
            y = 3.2,
            labels = sector.index,
            facing = "bending",
            cex = 3.5
            )
      }
)

dev.off()
}


#### make bar plots for matched reactions
out_filepath = "./plots/liger/matched pair conversions/2 media organoid PLA vs mCherry no 3A/"
dir.create(out_filepath, F)

grep("gpt", matched_rxn_list[[1]]$gene, ignore.case = TRUE) # no use of chatGPT detected in this table

for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   for(j in lipid_classes){
      matched_data <- matched_rxn_list[[i]] %>% filter(lipid2 == j, pval < 0.01)
      lipid_color <- lipid_colors_dict[j]
      if(dim(matched_data)[1] > 0){
         title <- paste0("LIGER Predicted Lipid Reactions into ", j, " (P<0.01)")
         matched_data$zsc[matched_data$tts < 0] <- -1*matched_data$zsc
         make_liger_bar2(matched_data, title, lipid_color)
         ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " reactions p001.pdf"), width = 10, height = 10)
      }
   }
}

#### some lipid classes have less matched lipids, use a different cutoff
lipid_classes
selected_lipid_classes <- c("PG", "PS", "PC", "PE")
for(i in 1:length(expr_list)){
   expr <- expr_list[i]
   for(j in selected_lipid_classes){
      matched_data <- matched_rxn_list[[i]] %>% filter(lipid2 == j, pval < 0.05, str_detect(lipid1, "L")) # only look for lysophospholipid conversions
      lipid_color <- lipid_colors_dict[j]
      if(dim(matched_data)[1] > 0){
         title <- paste0("LIGER Predicted Lipid Reactions into ", j, " (P<0.05)")
         matched_data$zsc[matched_data$tts < 0] <- -1*matched_data$zsc
         make_liger_bar2(matched_data, title, lipid_color)
         ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " reactions p005.pdf"), width = 10, height = 10)
      }
   }
}

# ## boxplot to show all matched reactions
# ### not the best visual... 
# for (i in 1:length(expr_list)) {
#    data <- matched_rxn_list[[i]]
#    title = paste0(expr_list[i], "Matched Reactions Overview")

#    data %>% 
#       ggplot(aes(x = lipid2, y = tts, color = lipid2)) +
#       geom_boxplot(outlier.shape = NA) +  # Avoids clutter from outliers
#       geom_beeswarm(cex = 0.5, aes(alpha = -log10(pval))) +
#       xlab("Lipid Product") +
#       ylab("T-Statistic") +
#       ggtitle(title) +
#       scale_color_manual(values = lipid_colors_dict) +
#       theme_classic(base_size = 20) +
#       theme(aspect.ratio = 1, 
#             axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, color = "black")) +
#       guides(color = "none", 
#              alpha = guide_legend(position = "right")) 

#    ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " overview.pdf"), width = 10, height = 10)
# }

## bubble plot to show class sum conversions
out_filepath = "./plots/liger/class sum conversions/2 media organoid PLA vs mCherry no 3A/"
dir.create(path = out_filepath, F)

for(i in 1:length(expr_list)){
   data = sum_rxn_list[[i]] 
   # print(data)
   data$zsc[data$tts < 0] <- -1*data$zsc[data$tts < 0]
   data %>% 
        mutate(logP = -log10(pval), 
               pval_01 = case_when(pval < 0.1 ~ TRUE, 
                                   pval >= 0.1 ~ FALSE)) %>%
        arrange(zsc) %>%
        mutate(rxn = factor(rxn, rxn)) %>%
        ggplot(aes(x=zsc, y=rxn, color = pval_01, size = -log10(pval))) +
        geom_point(alpha = 0.5) +
        scale_size(range = c(5, 20), name="-Log10(P-Value)") +
        scale_color_manual(values = c("TRUE" = "#FFF275", "FALSE" = "#22ADFB"), name = "P < 0.1") +
        theme_minimal(base_size = 20) +
        ylab("Enriched Lipid Reactions") +
        xlab("Z-Score") +
        theme(aspect.ratio = 1, legend.position = "right") +
        ggtitle(paste0("LIGER Class Conversions ", expr_list[i]))

   ggsave(file = paste0(out_filepath, i, " ", expr_list[i], " all reactions.pdf"), width = 10, height = 10)
}

### many reactions are repeated (forward + reverse)

sum_rxn_list[[1]]$rxn
repeated_rxn <- c("TG -> DG", "PS -> PE", "PE -> LPE", "PS -> LPS", "PG -> LPG", "PI -> LPI", 
                  "PC -> LPC", "Cer1P -> Cer", "SM -> Cer", "O-PC -> O-LPC")
             
for(i in seq_along(expr_list)){
   data <- sum_rxn_list[[i]] %>% 
      filter(!rxn %in% repeated_rxn & !grepl("^O-PC -> O-LPC$", rxn, fixed = TRUE)) %>%
      mutate(pval_01 = case_when(pval < 0.1 ~ TRUE, 
                                 pval >= 0.1 ~ FALSE), 
            zsc = case_when(tts < 0 ~ -1*zsc, 
                            tts >=0 ~ zsc)) %>%
      arrange(zsc) %>%
      mutate(rxn = factor(rxn, rxn))

   p <- data %>% 
        ggplot(aes(x=zsc, y=rxn, color = pval_01)) +
        geom_point(size = 10, alpha = 0.8) +
        scale_color_manual(values = c("black", "#00b4d8")) +
        theme_bw(base_size = 20) +
        ylab("Lipid Reactions") +
        xlab("Z-Score") +
        theme(aspect.ratio = 1, 
              legend.position = "right", 
              panel.grid.minor = element_blank()) + 
        ggtitle(paste0("LIGER Class Conversions ", expr_list[i]))

   ggsave(p, file = paste0(out_filepath, i, " ", expr_list[i], " all forward reactions.pdf"), width = 10, height = 10)
}

dev.off()
graphics.off()

