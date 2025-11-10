# Code for functions used to create PCA plots

# Calculate principal components
calculate_pc <- function(data, counts_col) {
    numerical_data <- t(data[,counts_col]) # transpose data so that row contain observations/groups, column contains variables
    numerical_data <- numerical_data[, apply(numerical_data, 2, function(x) any(x != x[1]))] # remove columns with identical values
    prcomp(numerical_data, center = TRUE, scale = TRUE) # returns PCA results
}

# Scree plot
make_scree_plot <- function(pca, title) {
    variance = pca$sdev^2 / sum(pca$sdev^2) # calculate total variance experienced by each pc
    as.data.frame(variance) %>%  # convert vector to tibble for plotting 
        mutate(PC = 1:length(variance)) %>%
        ggplot() + 
        geom_col(aes(x = PC, y = variance), fill = "white", color = "black")+
        xlab("Principal Component") + 
        ylab("Variance") +
        ggtitle(title) +
        ylim(0, 1) + 
        theme_classic(base_size = 20) +
        theme(aspect.ratio = 1)
}

# 2D PCA plot
make_pca_plot <- function(pca_result, groups, grp_colors, title) {
    pca_scores <- as.data.frame(pca_result$x) # get dataframe from pca results
    plot_data <- data.frame(PC1 = pca_scores$PC1,
                            PC2 = pca_scores$PC2,
                            group = groups, 
                            sample = str_sub(rownames(pca_scores), 1, 3))
    plot_data %>%
        ggplot(aes(x = PC1, y = PC2, color = group, fill = group)) +
        geom_point(size = 14) +
        # geom_text_repel(aes(label = sample), size = 10) +
        stat_ellipse(level = 0.95, geom = "polygon", alpha = 0.2)  +
        theme_classic(base_size = 20) +
        labs(color = "group") +
        ggtitle(paste0("PCA for ", title)) +
        scale_color_manual(values = grp_colors) +
        scale_fill_manual(values = grp_colors) +
        xlab(paste0("PC1: ", round((pca_result$sdev[1]^2 / sum(pca_result$sdev^2)) * 100, 2), "% variance")) +
        ylab(paste0("PC2: ", round((pca_result$sdev[2]^2 / sum(pca_result$sdev^2)) * 100, 2), "% variance")) +
        theme(aspect.ratio = 1)
}

# Create a facet PCA plot with plotly
make_facet_pca_plot <- function(pca_result, groups, grp_colors, out_filepath, title, i) {
    explained_variance_ratio <- summary(pca_result)[["importance"]]['Proportion of Variance',]
    explained_variance_ratio <- 100 * explained_variance_ratio
    components <- as.data.frame(pca_result$x)
    components <- cbind(components, groups)
    
    axis = list(showline=FALSE,
            zeroline=FALSE,
            gridcolor='#ffff',
            ticklen=4,
            titlefont=list(size=13))

    fig <- components %>%
    plot_ly()  %>%
    add_trace(
        type = 'splom',
        dimensions = list(
        list(label=paste('PC 1 (',toString(round(explained_variance_ratio[1],1)),'%)',sep = ''), values=~PC1),
        list(label=paste('PC 2 (',toString(round(explained_variance_ratio[2],1)),'%)',sep = ''), values=~PC2),
        list(label=paste('PC 3 (',toString(round(explained_variance_ratio[3],1)),'%)',sep = ''), values=~PC3),
        list(label=paste('PC 4 (',toString(round(explained_variance_ratio[4],1)),'%)',sep = ''), values=~PC4)
        ),
        color = groups, colors = grp_colors) %>%
    style(diagonal = list(visible = FALSE)) %>%
    layout(
        legend=list(title=list(text='color')),
        hovermode='closest',
        dragmode= 'select',
        plot_bgcolor='rgba(240,240,240, 0.95)',
        xaxis=list(domain=NULL, showline=F, zeroline=F, gridcolor='#ffff', ticklen=4),
        yaxis=list(domain=NULL, showline=F, zeroline=F, gridcolor='#ffff', ticklen=4),
        xaxis2=axis,
        xaxis3=axis,
        xaxis4=axis,
        yaxis2=axis,
        yaxis3=axis,
        yaxis4=axis
    )
    # fig
    htmlwidgets::saveWidget(fig, file = paste0(out_filepath, i, " facet PCA for ", title, ".html"))
}

# Create a 3D PCA plot with plotly
make_3d_pca_plot <- function(pca_result, groups, grp_colors, out_filepath, title, i) {
    components <- as.data.frame(pca_result$x)
    components <- cbind(components, groups)

    tot_explained_variance_ratio <- summary(pca_result)[["importance"]]['Proportion of Variance',]
    tot_explained_variance_ratio <- 100 * sum(tot_explained_variance_ratio[1:3])
    explained_variance_ratio <- summary(pca_result)[["importance"]]['Proportion of Variance',]
    explained_variance_ratio <- 100 * explained_variance_ratio
    
    axx = list(title = paste('PC 1 (',toString(round(explained_variance_ratio[1],1)),'%)',sep = ''), nticks = 0)
    axy = list(title = paste('PC 2 (',toString(round(explained_variance_ratio[2],1)),'%)',sep = ''), nticks = 0)
    axz = list(title = paste('PC 3 (',toString(round(explained_variance_ratio[3],1)),'%)',sep = ''), nticks = 0)
        
    
    components$labels <- rownames(components)  # or any vector of labels you want
   
    fig <- plot_ly(components, x = ~PC1, y = ~PC2, z = ~PC3, 
                   color = groups, 
                   colors = grp_colors,
                   text = ~labels, 
                   hoverinfo = "text", 
                   marker = list(size = 20)) %>%
           add_markers()
    fig <- fig %>%
           layout(title = paste0(title, " Total Explained Variable = ", tot_explained_variance_ratio, "%"), 
                  scene = list(bgcolor = "white", 
                          xaxis = axx, 
                          yaxis = axy, 
                          zaxis = axz, 
                          aspectmode='manual',
                          aspectratio = list(x=1, y=1, z=1), 
                          font = list(color = "black", size = 12)), 
                          legend = list(size = 20))
    # fig
    htmlwidgets::saveWidget(fig, file = paste0(out_filepath, i, " 3D PCA for ", title, ".html"))
}
