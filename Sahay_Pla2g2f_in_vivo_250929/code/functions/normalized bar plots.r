# functions to create bar plots for normalized intensity of each lipid
# average is calculated for each group, lipids are normalized by dividing over the larger group

normal_bar_plots <- function(bar_data, title, grp_colors = c("#4E4E4E", "#53B3CB")){
    bar_data <- imgl_data[c("mean1","mean2")] %>% 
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
        scale_fill_manual(values = grp_colors)
        
    ggsave(filename = paste0(out_filepath, title, " ", lipid_class, ".pdf"), width = 10, height = 10)
   }
}
