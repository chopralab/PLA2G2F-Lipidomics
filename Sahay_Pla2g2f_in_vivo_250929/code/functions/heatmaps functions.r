# Heatmaps

## calculate z scores for heatmaps
calculate_z_scores <- function(data, FDR_cutoff=0, cols) {
    if (FDR_cutoff==0) {
       data <- data 
    } else {
       data <- filter(data, FDR<FDR_cutoff) # filter for FDR < cutoff value
    }    

    result <- data %>%
       column_to_rownames('lipid') %>%
       select(cols-1) %>% 
       apply(1, scale) %>% # scale function calculates z-scores using (x - mean(x)) / sd(x)
       t() %>%
       as.data.frame() %>%
       rownames_to_column(var = "lipid")

    # cleaning up the result
    colnames(result) <- c("lipid", colnames(data[cols]))
    merged_result <- data %>%
        select(c(lipid, type)) %>%
        merge(result, by = "lipid") %>%
        arrange(type)

    return(merged_result)
}

## calculate z score with scaling by columns
## not very interesting because all plots look the same :/
calculate_z_scores2 <- function(data, FDR_cutoff=0, cols) {
    if (FDR_cutoff==0) {
       data <- data 
    } else {
       data <- filter(data, FDR<FDR_cutoff) # filter for FDR < cutoff value
    }    

    result <- data %>%
       column_to_rownames('lipid') %>%
       select(cols-1) %>% 
       apply(2, scale) %>% # scale function calculates z-scores using (x - mean(x)) / sd(x)
       as.data.frame()

    # cleaning up the result
    merged_result <- data %>%
        select(c(1,2)) %>%
        cbind(result) %>%
        arrange(type)
        
    return(merged_result)
}

## calculate Log2 fold change
calculate_log2FC <- function(data, FDR_cutoff=0, cols) {
    if (FDR_cutoff==0) {
       data <- data 
    } else {
       data <- filter(data, FDR<FDR_cutoff) # filter for FDR < cutoff value
    }    

    blk <- data$blank # get blank values
    blk[blk == 0 | is.nan(blk)] <- 1 # assign blank value if lipid was undetected in blank
    blk <- log2(blk)

    result <- data %>%
        select(lipid, type, all_of(cols)) %>%
        mutate(across(where(is.numeric), ~ ifelse(. > 0, log2(.), 0))) %>%
        mutate(across(where(is.numeric), ~ . - blk)) %>%
        arrange(type) %>%
        as.data.frame

    return(result)
}


## make heatmaps
### default heatmaps
make_heatmap <- function(data, title, grp, grp_colors, lipid_colors, path){
   color_palette <- colorRampPalette(c(viridis(3)))(100)
   sample_ann <- data.frame(Group = grp, row.names = colnames(data)[-c(1,2)])
   lipid_ann <- data.frame(Class = data$type, row.names = data$lipid)
   ann_colors <- list(Class = lipid_colors,    
                      Group = grp_colors)

    pheatmap(data[-c(1,2)], 
    color = color_palette, 
    cluster_rows = FALSE, 
    cluster_cols = FALSE, 
    show_colnames = FALSE, 
    show_rownames = FALSE,
    border_color = NA, 
    fontsize = 10,
    legend_breaks = -2:2,
    annotation_row = lipid_ann, 
    annotation_col = sample_ann, 
    annotation_colors = ann_colors,
    main = paste0("Heatmap for ", title), 
    filename = paste0(path, "Heatmap for ", title, ".pdf"))
}

### heatmaps with clustering in rows
make_heatmap2 <- function(data, title, grp, grp_colors, lipid_colors, path){ 
    color_palette <- colorRampPalette(c("#08415c", "white", "#cc2936"))(100)
    sample_ann <- data.frame(Group = grp, row.names = colnames(data)[-c(1,2)])
    lipid_ann <- data.frame(Class = data$type, row.names = data$lipid)
    ann_colors <- list(Class = lipid_colors,    
                       Group = grp_colors)

#     max_val <- max(as.matrix(data[-c(1,2)]), na.rm = TRUE)
#     min_val <- min(as.matrix(data[-c(1,2)]), na.rm = TRUE)
#     breaks <- c(seq(min_val, 0, length.out = 49), 
#                 seq(0.00000001, max_val, length.out = 50))
#     color_palette <- colorRampPalette(c("#21918c", "#440154", "#FDE725"))(100)

    pheatmap(data[-c(1,2)], 
    color = color_palette, 
    cluster_rows = TRUE, 
    cluster_cols = FALSE, 
    clustering_distance_rows = "euclidean",
    treeheight_row = 50,
    show_colnames = FALSE, 
    show_rownames = FALSE, 
    border_color = NA, 
    fontsize = 10,
    legend_breaks = -2:2,
    annotation_row = lipid_ann, 
    annotation_col = sample_ann, 
    annotation_colors = ann_colors,
    main = paste0("Heatmap for ", title), 
    filename = paste0(path, "Heatmap for ", title, ".pdf"))
}

### heatmaps with larger/automatic breaks, clustering, and scaled by rows (for logFC)
make_heatmap3 <- function(data, title, grp, grp_colors, lipid_colors, path){   
    color_palette <- colorRampPalette(c(viridis(3)))(100)
    sample_ann <- data.frame(Group = grp, row.names = colnames(data)[-c(1,2)])
    lipid_ann <- data.frame(Class = data$type, row.names = data$lipid)
    ann_colors <- list(Class = lipid_colors,    
                       Group = grp_colors)

    pheatmap(data[-c(1,2)], 
    scale = "row",
    color = color_palette, 
    clustering_method = "ward",
    cluster_rows = TRUE, 
    cluster_cols = FALSE, 
    show_colnames = FALSE, 
    show_rownames = FALSE, 
    border_color = NA, 
    fontsize = 10,
    # legend_breaks = -2:2,
    annotation_row = lipid_ann, 
    annotation_col = sample_ann, 
    annotation_colors = ann_colors,
    main = paste0("Heatmap for ", title), 
    filename = paste0(path, "Heatmap for ", title, ".pdf"))
}

### heatmaps with rownames and automatic breaks
make_heatmap4 <- function(data, title, grp, grp_colors, lipid_colors, path){ 
    color_palette <- colorRampPalette(c("blue", "white", "red"))(100)
    sample_ann <- data.frame(Group = grp, row.names = colnames(data)[-c(1,2)])
    lipid_ann <- data.frame(Class = data$type, row.names = data$lipid)
    ann_colors <- list(Class = lipid_colors,    
                       Group = grp_colors)

    pheatmap(data[-c(1,2)], 
    color = color_palette, 
    scale = "column",
    cluster_rows = FALSE, 
    cluster_cols = FALSE, 
    show_colnames = FALSE, 
    show_rownames = FALSE, 
    border_color = NA, 
    fontsize = 10,
    legend_breaks = -2:2,
    annotation_row = lipid_ann, 
    annotation_col = sample_ann, 
    annotation_colors = ann_colors,
    main = paste0("Heatmap for ", title), 
    filename = paste0(path, "Heatmap for ", title, ".pdf"))
}

# make heatmap with clustering for each class of lipids
make_heatmap5 <- function(data, title, grp, grp_colors, lipid_colors, path, row = FALSE){ 
    color_palette <- colorRampPalette(c(viridis(3)))(100)
    sample_ann <- data.frame(Group = grp, row.names = colnames(data)[-c(1,2)])
    lipid_ann <- data.frame(Class = data$type, row.names = data$lipid)
    ann_colors <- list(Class = lipid_colors, Group = grp_colors)

    # print(ann_colors)
    # print(names(lipid_colors))
    # print(names(grp_colors))

    pheatmap(data[-c(1,2)], 
    color = color_palette, 
    cluster_rows = TRUE, 
    cluster_cols = FALSE, 
    clustering_distance_rows = "euclidean",
    treeheight_row = 50,
    show_colnames = FALSE, 
    show_rownames = row, 
    border_color = NA, 
    fontsize = 10,
    legend_breaks = -2:2,
    annotation_row = lipid_ann, 
    legend_title = "Z-Score",
    annotation_col = sample_ann, 
    annotation_colors = ann_colors,
    main = paste0("Heatmap for ", title), 
    filename = paste0(path, "Heatmap for ", title, ".pdf"))
}

# make heatmaps with different colors
make_heatmap6 <- function(data, title, grp, grp_colors, lipid_colors, path){
   color_palette <- colorRampPalette(c("#08415c", "white", "#cc2936"))(100)

   sample_ann <- data.frame(Group = grp, row.names = colnames(data)[-c(1,2)])
   lipid_ann <- data.frame(Class = data$type, row.names = data$lipid)
   ann_colors <- list(Class = lipid_colors,    
                      Group = grp_colors)

    pheatmap(data[-c(1,2)], 
    color = color_palette, 
    cluster_rows = FALSE, 
    cluster_cols = FALSE, 
    show_colnames = FALSE, 
    show_rownames = FALSE,
    border_color = NA, 
    fontsize = 10,
    legend_breaks = -2:2,
    annotation_row = lipid_ann, 
    annotation_col = sample_ann, 
    annotation_colors = ann_colors,
    main = paste0("Heatmap for ", title), 
    filename = paste0(path, "Heatmap for ", title, ".pdf"))
}

## scaling doesn't like constant rows or columns
## function to check if there are constant rows or columns in dataframe
check_constant <- function(df) {
  # Function to check if all elements in a row/column are identical
  is_constant <- function(x) length(unique(na.omit(x))) == 1
  
  # Check constant columns
  constant_cols <- sapply(df, is_constant)
  constant_col_names <- names(df)[constant_cols]
  
  # Check constant rows
  constant_rows <- apply(df, 1, is_constant)
  constant_row_indices <- which(constant_rows)
  
  # Return a list summarizing constant rows/columns
  list(
    constant_columns = constant_col_names,
    constant_rows = constant_row_indices,
    has_constant_columns = any(constant_cols),
    has_constant_rows = any(constant_rows)
  )
}

## I kept getting NaN values from scale function
## function to check where NaN values are coming from
check_nan_values <- function(df) {
  # Identify NaN values
  nan_locs <- which(is.na(as.matrix(df)), arr.ind = TRUE)
  
  # Extract row and column names
  row_names <- rownames(df)[nan_locs[, 1]]
  col_names <- colnames(df)[nan_locs[, 2]]
  
  # Create a summary dataframe with locations
  nan_summary <- data.frame(
    row = row_names,
    column = col_names,
    stringsAsFactors = FALSE
  )
  
  # Return a list summarizing NaN locations
  list(
    total_nans = nrow(nan_summary),
    nan_locations = nan_summary
  )
}