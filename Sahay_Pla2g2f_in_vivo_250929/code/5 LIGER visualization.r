
# This code visualizes results from BIOPAN/LIGER lipid pathway enrichment analysis in the following ways
## 1. Bubble plots for class level changes
## 2. Bar plots for matched pairs of lipid conversion reactions
## 3. Chord diagrams for matched pairs of lipid conversion reactions

# clean environment
rm(list=ls())

# import packages
library(dplyr)
library(tidyverse)
library(ggplot2)
library(circlize)

# Get package versions
get_package_version <- function(package_name) {
  package_version <- as.character(packageVersion(package_name))
  return(package_version)
}
packages <- c("dplyr", "tidyverse", "ggplot2", "circlize")
package_versions <- sapply(packages, get_package_version)
print(package_versions)

# set WD
getwd()
setwd("")

# read in BIOPAN/LIGER analysis results
FA_filepath = "./LIGER_10_19_25/FA_output/"
FA_filelist = list.files(path=FA_filepath, pattern=".csv", all.files=FALSE, full.names=FALSE)
FA_filelist

matched_filepath = "./LIGER_10_19_25/matched_ttest/"
matched_filelist = list.files(path = matched_filepath, pattern = ".csv", all.files = FALSE, full.names = FALSE)
matched_filelist

sum_filepath = "./LIGER_10_19_25/sum/"
sum_filelist = list.files(path = sum_filepath, pattern = ".csv", all.files = FALSE, full.names = FALSE)
sum_filelist

expr_list <- str_sub(FA_filelist, 17, -10)
expr_list

# no fatty acid detected with grade A or B
# match(FA_filelist, matched_filelist)
# match(FA_filelist, sum_filelist)

# FA_datalist <- list()
# for (i in 1:length(expr_list)) {
#    FA_data <- read_csv(paste0(FA_filepath, FA_filelist[[i]]), show_col_types = FALSE) %>%
#          rename(reaction = "Reaction", 
#                 gene_code = "Gene Code", 
#                 gene = "Gene",
#                 lipid1 = "Lipid 1", 
#                 lipid2 = "Lipid 2",
#                 tts = "T-Statistic", 
#                 pval = "P-Value", 
#                 zsc = "Z-Score") %>%
#          mutate(rxn = paste0(lipid1, " -> ", lipid2)) %>%
#          distinct(reaction, .keep_all = TRUE)

#    FA_datalist[[expr_list[i]]] <- FA_data 
# }

# colnames(FA_datalist[[1]])


## bar plots
source(paste0("./code/functions/liger visual.r"))

out_filepath = "./plots/liger/"
dir.create(path = out_filepath, F)

# ### FA conversion reactions
# ### Some reactions are assigned by chatGPT, so need to differentiate them from BIOPAN database
# for(i in seq_along(expr_list)){
#    FA_data <- FA_datalist[[i]] %>%
#               mutate(chatGPT = str_detect(gene, "chatgpt")) 
#    FA_data$zsc[FA_data$tts < 0] = -1*FA_data$zsc[FA_data$tts < 0]
#    title01 <- paste0("LIGER Predicted FA Reactions ", expr_list[i], " P<0.1")
#   #  title005 <- paste0("LIGER Predicted FA Reactions ", expr_list[i], " P<0.05")
   
#   #  make_liger_bar1(FA_data, title01, p_cutoff = 0.1)
#   #  ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p01.pdf"), width = 10, height = 10)
#   #  make_liger_bar1(FA_data, title005, p_cutoff = 0.05)
#   #  ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p005.pdf"), width = 10, height = 10)
#    make_liger_bar1(filter(FA_data, chatGPT == FALSE), title01, p_cutoff = 0.1) # no chatGPT reactions
#    ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " p01.pdf"), width = 10, height = 10)
#   #  make_liger_bar1(filter(FA_data, chatGPT == FALSE), title01, p_cutoff = 0.05) # no chatGPT reactions
#   #  ggsave(filename = paste0(out_filepath, i, " ", expr_list[i], " FA reactions p005.pdf"), width = 10, height = 10)
# }


# matched pairs of lipid conversion reactions
# read in data
matched_datalist <- list()
for (i in 1:length(expr_list)) {
   matched_data <- read_csv(paste0(matched_filepath, matched_filelist[[i]]), show_col_types = FALSE)  %>%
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
                                    "O-PE" = "O_PE"))
   matched_data$lipid2 <- str_replace_all(matched_data$lipid2, 
                                  c("P-PC" = "P_PC", 
                                    "O-LPC" = "O_LPC", 
                                    "P-LPC" = "P_LPC",
                                    "O-DG" = "O_DG", 
                                    "O-PC" = "O_PC", 
                                    "P-PE" = "P_PE", 
                                    "O-PE" = "O_PE"))

   matched_datalist[[expr_list[i]]] <- matched_data
}

### matched pairs of lipid conversion reactions
### there are many reactions in this category, first look at the breakdown
out_filepath = "./plots/liger/matched pair conversions/"
dir.create(path = out_filepath, F)

for(i in 1:length(expr_list)){
   matched_data <- matched_datalist[[i]] %>% 
                   filter(pval < 0.01)
   expr <- expr_list[i]
   lipid_substrate <- table(matched_data$lipid1) %>% as.data.frame()
   lipid_prod <- table(matched_data$lipid2) %>% as.data.frame()

   filename <- paste0(out_filepath, i, " matched pairs breakdown P001.csv")
   write("Lipid Substrates", file = filename)
   write_csv(lipid_substrate, file = filename, append = TRUE)
   write("------", file = filename, append = TRUE)
   write("Lipid Products", file = filename, append = TRUE)
   write_csv(lipid_prod, file = filename, append = TRUE)
}

### matched reactions
#### need additional lipid colors
unique(matched_datalist[[1]]$lipid2)
unique(matched_datalist[[4]]$lipid2)
lipid_classes <- unique(matched_datalist[[1]]$lipid2)

length(lipid_classes) # need 17 colors for all lipids
lipid_colors_dict <- c(TG = "#cd9d47", PA = "#7d66d0", 
                       PC = "#78b542", PS = "#c653bc",
                       # CAR = "#51aa77", CE = "#d03c6f", 
                       DG = "#4cbcd1", SM = "#c85b37",
                       PI = "#6985c9", Cer = "#767b35", 
                       PE = "#b76da8", PG = "#c66973", 
                       LPC = "#d83d53", LPG = "#4dc369",
                       LPS = "#904685", LPI = "#3e832d",
                       P_PC = "#ca95e2", LPE = "#abb046",
                       O_LPC = "#e888b0", # O_DG = "#377c53",
                       O_PC = "#d84b29", P_PE = "#98642a",
                       Cer1P = "#9e4547", O_PE = "#e09366", 
                       P_LPC = "#377c53")

lipid_colors <- lipid_colors_dict[lipid_classes]
lipid_colors
length(lipid_colors) == length(lipid_classes)


#### Create chord diagrams
out_filepath = "./plots/liger/chord/"
dir.create(out_filepath, F)

expr_list
for (i in seq_along(expr_list)) {
   data <- matched_datalist[[i]] %>% filter(pval < 0.05, tts > 0)
   expt <- expr_list[i]

   # keep only type information
   chord_data <- select(data, lipid1, lipid2)

   # create & save chord diagrams   
   pdf(paste0(out_filepath, i, " ", expt, " chord.pdf"), width = 10, height = 10)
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

out_filepath = "./plots/liger/chord no TG DG/"  # there are too many TAG & DAG conversions, focus on the remaining
dir.create(out_filepath, F)

for (i in seq_along(expr_list)) {
   data <- matched_datalist[[i]] %>% 
           filter(pval < 0.05, tts > 0, !(lipid1 %in% c("TG", "DG") | lipid2 %in% c("TG", "DG")))
   expt <- expr_list[[i]]

   # keep only type information
   chord_data <- select(data, lipid1, lipid2)

   # create & save chord diagrams   
   pdf(paste0(out_filepath,  i, " ", expt, " no TGDG chord.pdf"), width = 10, height = 10)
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

grep("gpt", matched_datalist[[1]]$gene, ignore.case = TRUE) # no use of chatGPT detected in this table

for(i in seq_along(expr_list)){
   expr <- expr_list[i]
   for(j in lipid_classes){
      matched_data <- matched_datalist[[i]] %>% filter(lipid2 == j, pval < 0.01)
      lipid_color <- lipid_colors_dict[j]

      if(dim(matched_data)[1] > 0){
         title <- paste0("LIGER Predicted Lipid Reactions into ", j, " (P<0.01)")
         matched_data$zsc[matched_data$tts < 0] <- -1*matched_data$zsc
         make_liger_bar2(matched_data, title, lipid_color)
         ggsave(filename = paste0(out_filepath, i, " ", expr, " ", j, " reactions p001.pdf"), width = 10, height = 10)
      }
   }
}

# read in sum reactions

sum_datalist <- list()
for (i in 1:length(expr_list)) {
   sum_data <- read_csv(paste0(sum_filepath, sum_filelist[[i]]), show_col_types = FALSE) %>%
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

   sum_datalist[[expr_list[i]]] <- sum_data
}


# bubble plot for lipid sum reactions
out_filepath = "./plots/liger/class sum conversions/"
dir.create(path = out_filepath, F)

### many reactions are repeated (forward + reverse)
# for(i in selected_expr){
#    data = sum_datalist[[i]] 
#    # print(data)
#    data$zsc[data$tts < 0] <- -1*data$zsc
#    data %>% 
#         mutate(logP = -log10(pval), 
#                pval_01 = case_when(pval < 0.1 ~ TRUE, 
#                                    pval >= 0.1 ~ FALSE)) %>%
#         arrange(zsc) %>%
#         mutate(rxn = factor(rxn, rxn)) %>%
#         ggplot(aes(x=zsc, y=rxn, color = pval_01, size = -log10(pval))) +
#         geom_point(alpha = 0.5) +
#         scale_size(range = c(5, 20), name="-Log10(P-Value)") +
#         scale_color_manual(values = c("TRUE" = "#FFF275", "FALSE" = "#22ADFB"), name = "P < 0.1") +
#         theme_minimal(base_size = 20) +
#         ylab("Enriched Lipid Reactions") +
#         xlab("Z-Score") +
#         theme(aspect.ratio = 1, legend.position = "right") +
#         ggtitle(paste0("LIGER Class Conversions ", expr_list[i]))

#    ggsave(file = paste0(out_filepath, i, " ", expr_list[i], " all reactions.pdf"), width = 10, height = 10)
# }

sum_datalist[[1]]$rxn
repeated_rxn <- c("TG -> DG", "PS -> PE", "PE -> LPE", "PS -> LPS", "PG -> LPG", "PI -> LPI", 
                  "PC -> LPC", "Cer1P -> Cer", "SM -> Cer", "O-PC -> O-LPC")
                  
for(i in seq_along(expr_list)){
   data <- sum_datalist[[i]] %>% 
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

out_filepath = "./plots/liger/class sum conversions/pval continuous/"
dir.create(path = out_filepath, F)

for(i in seq_along(expr_list)){
   data <- sum_datalist[[i]] %>% 
      filter(!rxn %in% repeated_rxn & !grepl("^O-PC -> O-LPC$", rxn, fixed = TRUE)) %>%
      mutate(zsc = case_when(tts < 0 ~ -1*zsc, 
                             tts >=0 ~ zsc)) %>%
      arrange(zsc) %>%
      mutate(rxn = factor(rxn, rxn))

   p <- data %>% 
        ggplot(aes(x=zsc, y=rxn, color = pval)) +
        geom_point(size = 10, alpha = 0.8) +
        # scale_color_gradient(low = "#00b4d8", high = "black", limits = c(0, 1))+
        scale_color_gradientn(colors = c("#00b4d8", "#00b4d8", "black"),
                      values = scales::rescale(c(0, 0.1, 1)), # Map 0.1 to blue, 1 to black
                      breaks = c(0.1, 1),
                      limits = c(0, 1)) +
        theme_bw(base_size = 20) +
        ylab("Lipid Reactions") +
        xlab("Z-Score") +
        theme(aspect.ratio = 1, 
              legend.position = "right", 
              panel.grid.minor = element_blank()) + 
        ggtitle(paste0("LIGER Class Conversions ", expr_list[i]))

   ggsave(p, file = paste0(out_filepath, i, " ", expr_list[i], " all forward reactions.pdf"), width = 10, height = 10)
}

# try adding GKO and DKO zsc up
# bad idea
# out_filepath = "./plots/liger/class sum conversions/GKO+DKO/"
# dir.create(path = out_filepath, F)

# selected_data <- sum_datalist[selected_expr]

# combine_zsc <- function(data1, data2){
#    data1 <- data1 %>%
#             mutate(zsc = case_when(tts < 0 ~ -1*zsc, 
#                                    tts >=0 ~ zsc)) %>%
#             select(rxn, zsc)
#    data2 <- data2 %>%
#             mutate(zsc = case_when(tts < 0 ~ -1*zsc, 
#                                    tts >=0 ~ zsc)) %>%
#             select(rxn, zsc)
#    results <- merge(data1, data2, by = "rxn")%>%
#               mutate(zsc = zsc.x + zsc.y) %>%
#               select(-zsc.x, -zsc.y)
#    return(results)
# }

# as_sum <- combine_zsc(selected_data[[1]], selected_data[[3]])
# acm_sum <- combine_zsc(selected_data[[7]], selected_data[[9]])
# mg_sum <- combine_zsc(selected_data[[4]], selected_data[[6]])
# mcm_sum <- combine_zsc(selected_data[[10]], selected_data[[12]])

# sum_datalist1 <- list(as_sum, acm_sum, mg_sum, mcm_sum)
# for(i in seq_along(sum_datalist1)){
#    data = sum_datalist1[[i]] %>% 
#           filter(!rxn %in% repeated_rxn & !grepl("^O-PC -> O-LPC$", rxn, fixed = TRUE)) %>%
#           arrange(zsc) %>%
#           mutate(rxn = factor(rxn, rxn))

#    p <- data %>% 
#         ggplot(aes(x=zsc, y=rxn, color = zsc)) +
#         geom_point(size = 10, alpha = 0.8) +
#         scale_color_viridis_c() +
#         theme_bw(base_size = 20) +
#         ylab("Lipid Reactions") +
#         xlab("Z-Score") +
#         theme(aspect.ratio = 1, 
#               legend.position = "right", 
#               panel.grid.minor = element_blank()) + 
#         ggtitle(paste0("LIGER Class Conversions ", expr_list[i]))

#    ggsave(p, file = paste0(out_filepath, i, " ", expr_list[i], " all forward reactions.pdf"), width = 10, height = 10)
# }

# try visualizing zsc in both GKOvWT and DKOvWT
out_filepath = "./plots/liger/class sum conversions/3 groups/"
dir.create(path = out_filepath, F)

selected_data <- sum_datalist[selected_expr]

combine_zsc <- function(data1, data2){
   data1 <- data1 %>%
            mutate(zsc1 = case_when(tts < 0 ~ -1*zsc, 
                                   tts >=0 ~ zsc)) %>%
            select(rxn, zsc1)
   data2 <- data2 %>%
            mutate(zsc2 = case_when(tts < 0 ~ -1*zsc, 
                                   tts >=0 ~ zsc)) %>%
            select(rxn, zsc2, gene)
   results <- merge(data1, data2, by = "rxn")
   return(results)
}

as_sum <- combine_zsc(selected_data[[1]], selected_data[[3]])
acm_sum <- combine_zsc(selected_data[[7]], selected_data[[9]])
mg_sum <- combine_zsc(selected_data[[4]], selected_data[[6]])
mcm_sum <- combine_zsc(selected_data[[10]], selected_data[[12]])

sum_datalist1 <- list(as_sum, acm_sum, mg_sum, mcm_sum)
expr_list <- list("astrocyte", "ACM", "microglia", "MCM")

for(i in seq_along(sum_datalist1)){
   expr <- expr_list[i]
   data = sum_datalist1[[i]] %>% 
          filter(!rxn %in% repeated_rxn & !grepl("^O-PC -> O-LPC$", rxn, fixed = TRUE)) %>%
          arrange(zsc1) %>%
          mutate(rxn = factor(rxn, rxn))

   write.csv(data, file = paste0(out_filepath, i, " ", expr, ".csv"))
}


dev.off()
graphics.off()
