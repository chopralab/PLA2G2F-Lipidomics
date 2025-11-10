# functions for making bubble plots from pathway enrichment analyses results

make_bubbles <- function(data, title, n=10){
    data %>%   
        arrange(desc(logP)) %>%
        head(n) %>%
        arrange(logP) %>%
        mutate(pathway = str_sub(pathway, 1, 30)) %>%
        mutate(pathway = factor(pathway, pathway)) %>%
        ggplot(aes(x=logP, y=pathway, size=lipid_gene_number)) +
        geom_point(alpha=0.5, color = "#30BCED") +
        scale_size(range = c(5, 20), name="Number of matched genes") +
        theme_bw(base_size = 30) +
        ylab("Enriched Pathways") +
        xlab("-Log10(P-value)") +
        theme(aspect.ratio = 1.5, legend.position = "bottom") +
        ggtitle(title)
}

make_bubbles2 <- function(data, title){
    data %>% 
        mutate(logP = -log10(pval)) %>%
        arrange(logP) %>%
        mutate(rxn = factor(rxn, rxn)) %>%
        ggplot(aes(x=logP, y=rxn, size=zsc)) +
        geom_point(alpha=0.5, color = "#30BCED") +
        scale_size(range = c(5, 20), name="Z-Score") +
        theme_minimal(base_size = 20) +
        ylab("Enriched Lipid Reactions") +
        xlab("-Log10(P-value)") +
        theme(aspect.ratio = 2) +
        ggtitle(title)
}