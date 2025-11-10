# Functions to visualize LIGER output (LIGER version 20250316)

make_liger_bar1 <- function(data, title, p_cutoff){
    data <- filter(data, pval < p_cutoff)
            
    data_sig <- arrange(data, zsc) %>%
                mutate(rxn =factor(rxn, levels=unique(rxn))) %>%
                ggplot() + 
                geom_col(aes(x = rxn, y = zsc, fill = chatGPT), position = "dodge") +
                coord_flip() +
                theme_classic(base_size = 20) +
                scale_fill_manual(values = c("TRUE" = "#FFF275", "FALSE" = "#22ADFB")) +
                theme(aspect.ratio = 1) +
                xlab("Reactions") +
                ylab("Z-Score") +
                ggtitle(title)
}

make_liger_bar2 <- function(data, title, lipid_color){
    data <- # mutate(data, active = case_when(tts > 0 ~ TRUE, 
            #                           tts < 0 ~ FALSE)) %>%
            arrange(data, zsc) %>%
            mutate(rxn = factor(rxn, levels=unique(rxn))) 

    data %>%
        ggplot() + 
        geom_col(aes(x = reorder(rxn, zsc), y = zsc), fill = lipid_color, alpha = 0.8) + # , fill = active)) +
        coord_flip() +
        theme_classic(base_size = 20) +
    #   scale_fill_manual(values = c("#E63946", "#457B9D")) +
        theme(aspect.ratio = 1) +
        xlab("Reactions") +
        ylab("Z-Score") +
        ggtitle(title)
}
