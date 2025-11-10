# Function to make scatterplots

make_scatter <- function(data, title, n){
    data_sig <- filter(data, FDR<0.1) %>% arrange(FDR)
    plot <- data %>%
        ggplot(aes(x = log10(mean1), y = log10(mean2))) +
        geom_point(color = "grey") + # plot all points in grey
        geom_point(data = data_sig, aes(color = logFC)) + # plot FDR<0.1 points in LogFC color
        geom_text_repel(data=head(data_sig, n),
                        aes(label=lipid),  
                        size=5,
                        nudge_y = 0.2,    
                        nudge_x = 0.2) +
        xlab("Log10(KO/Blank)") +
        ylab("Log10(WT/Blank)") +
        ggtitle(paste0("Scatter plot for ", title)) +
        theme_classic(base_size = 30) +
        theme(aspect.ratio = 1) +
        scale_color_gradient2(
            low = "#00aaff",   # negative values
            high = "#ff0040",  # positive values
            midpoint = 0,      # force symmetry around 0
            limits = c(-max(abs(data$logFC)), max(abs(data$logFC)))) # symmetric range)
    plot
}

make_volcano <- function(data, title, FDR_cutoff = 0.1, n = 5){
    data_nonsig <- data %>%
        filter(FDR >= FDR_cutoff) %>%
        arrange(FDR)
    data_sig <- data %>%
        filter(FDR < FDR_cutoff) %>%
        mutate(fc_direction = case_when(logFC > 0 ~ "Up", 
                                        logFC < 0 ~ "Down")) %>%
        arrange(FDR)
        
    plot <- data %>%
        ggplot(aes(x = logFC, y = -log10(FDR))) +
        geom_point(color = "grey", size = 5, alpha = 0.5) +
        geom_point(data = data_sig, aes(color = fc_direction), size = 5, alpha = 0.5) +
        geom_text_repel(data = head(data_sig, n), 
                        aes(label = lipid), 
                        size = 5, 
                        nudge_y = 0.2,
                        nudge_x = 0.2) +
        xlab("log2(fold-change)") +
        ylab("-log10(FDR)") +
        ggtitle(paste0("Scatter plot for ", title)) +
        theme_classic(base_size = 20) +
        theme(aspect.ratio = 1, panel.grid.major = element_blank()) +
        scale_color_manual(values = c("Up" = "#ff0040", "Down" = "#00aaff", "No Change (FDR<0.1)" = "grey"))

    plot
}
