# functions to extract FA chain length and saturation level
# previous versions of the functions

# extract_chain_length <- function(lipid){
#   pattern <- regexec("..\\((\\d+):(\\d+)\\)", lipid)
#   matches <- unlist(regmatches(lipid, pattern))[2]
#   return(as.numeric(matches))
# }

# extract_double_bonds <- function(lipid){
#   pattern <- regexec("..\\((\\d+):(\\d+)\\)", lipid)
#   matches <- unlist(regmatches(lipid, pattern))[3]
#   return(as.numeric(matches))
# }

extract_chain_length <- function(lipid) {
  # 1. Extract content within the main parentheses, e.g., "O-12:1", "d18:2/18:1"
  paren_match <- regexec("\\(([^)]+)\\)", lipid)
  paren_content <- unlist(regmatches(lipid, paren_match))[2]
  # print(paren_content)

  # 2. Find all individual chain notations (e.g., "12:1", "d18:2", "18:1")
  #    Pattern: optional prefix (d, O, P, t) followed by numbers, optional colon and numbers.
  #    This captures '12:1', 'd18:2', 'O-16:0', '18:0', 'd18'
  chain_pattern <- "[dOtP]?-?\\d+(?::\\d+)?"
  chain_strings <- unlist(regmatches(paren_content, gregexpr(chain_pattern, paren_content)))
  # print(chain_strings)

  total_chain_length <- 0
  for (s in chain_strings) {
    s_cleaned <- gsub("^(d|t|O-|P-)", "", s) # e.g., "12:1", "18:2(4E,6E)", "46:3"
    # print(s_cleaned)

    parts <- strsplit(s_cleaned, ":")[[1]]

    if (length(parts) >= 1 && !grepl("[a-zA-Z]", parts[1])) { # Handles both "X:Y" and "X" formats
      total_chain_length <- total_chain_length + as.numeric(parts[1]) # THIS IS THE KEY!

    }
  }
  return(total_chain_length)
}


extract_double_bonds <- function(lipid) {
  # 1. Extract content within the main parentheses, e.g., "O-12:1", "d18:2/18:1"
  paren_match <- regexec("\\(([^)]+)\\)", lipid)
  paren_content <- unlist(regmatches(lipid, paren_match))[2]

  # 2. Find all individual chain notations (e.g., "12:1", "d18:2", "18:1")
  #    Pattern: optional prefix (d, O, P, t) followed by numbers, optional colon and numbers.
  #    This captures '12:1', 'd18:2', 'O-16:0', '18:0', 'd18'
  chain_pattern <- "[dOtP]?-?\\d+(?::\\d+)?"
  chain_strings <- unlist(regmatches(paren_content, gregexpr(chain_pattern, paren_content)))

  total_double_bonds <- 0
  for (s in chain_strings) {
    # Remove lipid specific prefixes (d, O-, P-, t-)
    s_cleaned <- gsub("^[dOtP]?-", "", s)

    # Split into chain length and double bonds
    parts <- strsplit(s_cleaned, ":")[[1]]

    if (length(parts) == 2) {
      # If format is X:Y, add Y (double bonds)
      total_double_bonds <- total_double_bonds + as.numeric(parts[2])
    }
    # If length is 1 (e.g., "18"), it means X:0, so 0 double bonds; no action needed on total_double_bonds
  }
  return(total_double_bonds)
}

# extract_chain_length <- function(lipid) {
#   # 1. Handle commas: Take only the part before the first comma.
#   if (str_detect(lipid, ",")) {
#     lipid_to_process <- str_split(lipid, ",", simplify = TRUE)[1]
#   } else {
#     lipid_to_process <- lipid
#   }
#   # print(lipid_to_process)

#   # 2. Determine the core string segment containing the lipid chains.
#   # Extract content within the outermost parentheses if present.
#   # If no main parentheses are found, use the entire lipid_to_process string.
#   main_paren_content_match <- str_match(lipid_to_process, "\\((.*)\\)")
#   # print(main_paren_content_match)

#   search_string <- ""
#   if (!is.na(main_paren_content_match[1, 2])) {
#     search_string <- main_paren_content_match[1, 2]
#   } else {
#     search_string <- lipid_to_process
#   }
#   # print(search_string)

#   # 3. Remove content within ALL nested parentheses.
#   # This uses a loop to repeatedly remove the innermost parentheses until none are left.
#   while (grepl("\\(.*\\)", search_string)) {
#     search_string <- gsub("\\(.*\\)", "", search_string)
#   }
#   # print(search_string)

#   # 4. Find all individual chain notations within the cleaned search_string.
#   # It looks for:
#   #   - An optional lipid prefix (d, O, P, t followed by optional hyphen)
#   #   - Followed by one or more digits (the chain length, captured)
#   #   - Optionally, a colon followed by one or more digits (the double bonds part, non-captured)
#   chain_length_pattern <- "[dOtP]?-?(\\d+)(?::\\d+)?"

#   # Find all matches and extract the captured groups (the chain lengths)
#   matches_matrix <- str_match_all(search_string, chain_length_pattern)[[1]]

#   total_chain_length <- 0
#   # Check if any chain lengths were found
#   if (nrow(matches_matrix) > 0) {
#     # The captured chain length numbers are in the second column (index 2)
#     outer_chain_length_strings <- matches_matrix[, 2]

#     # Convert to numeric and sum them up
#     valid_lengths <-
#       as.numeric(outer_chain_length_strings[outer_chain_length_strings != ""])
#     if (length(valid_lengths) > 0) {
#       total_chain_length <- sum(valid_lengths)
#     }
#   }

#   return(total_chain_length)
# }

# # --- Test Cases ---
# print(extract_chain_length("22:3 Stigmasteryl ester")) # Expected: 22
# print(extract_chain_length("PC(16:0/18:1)")) # Expected: 34
# print(extract_chain_length("PG(O-16:0/22:6)")) # Expected: 38
# print(extract_chain_length("LPC(18:0)")) # Expected: 18
# print(extract_chain_length("Cer(d18:1/24:0)")) # Expected: 42 (18+24)
# print(extract_chain_length("Cer(t20:0/26:0(2OH))")) # Expected: 46
# print(extract_chain_length("TG(16:0_18:1_20:4)")) # Expected: 54 (16+18+20)
# print(extract_chain_length("LipidX(12)")) # Expected: 12
# print(extract_chain_length("SomeOtherLipid(t18:0)")) # Expected: 18
# print(extract_chain_length("UnknownLipid(no-number)")) # Expected: 0
# print(extract_chain_length("18:3 Cholesteryl ester, 16:2 Stigmasteryl ester, 16:3 Sitosteryl ester")) # Expected: 18


# extract_double_bonds <- function(lipid) {
#   total_double_bonds <- 0

#   # Step 1: If there's a comma, take only the part before the first comma.
#   if (str_detect(lipid, ",")) {
#     lipid_processed <- str_split(lipid, ",", simplify = TRUE)[1]
#   } else {
#     lipid_processed <- lipid
#   }

#   # Step 2: Define a pattern to find numbers following a colon, anywhere in the processed string.
#   # This pattern looks for a colon followed by one or more digits.
#   # The parentheses create a capturing group around the digits.
#   colon_double_bond_pattern <- ":(\\d+)"

#   # Use str_match_all to find all matches and capture groups
#   # It returns a matrix where the first column is the full match,
#   # and subsequent columns are the captured groups.
#   matches_matrix <- str_match_all(lipid_processed, colon_double_bond_pattern)[[1]]

#   # Check if any matches were found
#   if (nrow(matches_matrix) > 0) {
#     # The captured numbers are in the second column (index 2) of the matrix
#     double_bond_strings <- matches_matrix[, 2]

#     # Convert to numeric and sum them up
#     total_double_bonds <- sum(as.numeric(double_bond_strings))
#   }

#   return(total_double_bonds)
# }

# Original test cases
# extract_double_bonds("PC(18:1/18:1)")      # Should be 2 (1 + 1)
# extract_double_bonds("TG(O-16:0/18:1/20:4)") # Should be 5 (0 + 1 + 4)
# extract_double_bonds("PE(P-18:0/22:6)")    # Should be 6 (0 + 6)
# extract_double_bonds("LPC(18:2)")         # Should be 2
# extract_double_bonds("LPS(d18:1/20:4)")   # Should be 5 (1 + 4)
# extract_double_bonds("22:3 Stigmasteryl ester") # Should be 3
# extract_double_bonds("Cer(t20:0/26:0(2OH))") # Should be 0
# extract_double_bonds("18:3 Cholesteryl ester, 16:2 Stigmasteryl ester, 16:3 Sitosteryl ester") # Should be 3

classify_fa <- function(fa_string) {
  carbons <- extract_chain_length(fa_string)
  if (all(is.na(carbons)) || length(carbons) == 0) return(NA)
  c_min <- min(carbons, na.rm = TRUE)
  if (c_min < 6) return("Short")
  else if (c_min <= 12) return("Medium")
  else if (c_min <= 21) return("Long")
  else if (c_min <= 29) return("Very Long")
  else return("Ultra Long")
}

# visualize total lipid intensity, faceted by saturation
plot_total_x_saturation <- function(data, lipid_class, cols, grp_colors){
    data %>%
        filter(type == j) %>%
        pivot_longer(cols = c(all_of(cols)), 
                     names_to = "group", 
                     values_to = "intensity") %>%
        group_by(saturation, group) %>%
        summarise(total_intensity = sum(intensity)) %>%
        mutate(treatment = case_when( # calculate average per genotype
          str_detect(group, "1[A-F]")  ~ "media iMGL OA",
          str_detect(group, "2[A-F]") ~ "media organoid PLA", 
          str_detect(group, "3[A-F]") ~ "media organoid mCherry", 
          str_detect(group, "4[A-F]") ~ "media iMGL mCherry", 
          str_detect(group, "5[A-F]") ~ "media iMGL PLA", 
          str_detect(group, "2[G-L]") ~ "cell organoid PLA", 
          str_detect(group, "3[G-L]") ~ "cell organoid mCherry")) %>%
        group_by(saturation, treatment) %>%
        summarise(average_total = mean(total_intensity)) %>%
        mutate(saturation = factor(saturation, levels = c("SFA", "MUFA", "PUFA")), 
               treatment = factor(treatment, levels = grp_levels)) %>%
        ggplot() +
        geom_col(aes(x = treatment, y = average_total, fill = treatment)) +
        theme_classic(base_size = 20) +
        scale_fill_manual(values = grp_color_dict) +
        theme(aspect.ratio = 1) +
        xlab("") +
        ylab("Average Intensity") +
        facet_grid(.~saturation)+
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
}

# visualize average lipid intensity, faceted by saturation
plot_avg_x_saturation <- function(data, lipid_class, cols, grp_colors){
    data %>%
        filter(type == j) %>%
        pivot_longer(cols = c(all_of(cols)), 
                     names_to = "group", 
                     values_to = "intensity") %>%
        group_by(saturation, group) %>%
        summarise(total_intensity = sum(intensity)) %>%
        mutate(treatment = case_when( # calculate average per genotype
          str_detect(group, "1[A-F]")  ~ "media iMGL OA",
          str_detect(group, "2[A-F]") ~ "media organoid PLA", 
          str_detect(group, "3[A-F]") ~ "media organoid mCherry", 
          str_detect(group, "4[A-F]") ~ "media iMGL mCherry", 
          str_detect(group, "5[A-F]") ~ "media iMGL PLA", 
          str_detect(group, "2[G-L]") ~ "cell organoid PLA", 
          str_detect(group, "3[G-L]") ~ "cell organoid mCherry")) %>%
        group_by(saturation, treatment) %>%
        summarise(average_avg = mean(avg_intensity)) %>%
        mutate(saturation = factor(saturation, levels = c("SFA", "MUFA", "PUFA")), 
               treatment = factor(treatment, levels = grp_levels)) %>%
        ggplot() +
        geom_col(aes(x = treatment, y = average_avg, fill = treatment)) +
        theme_classic(base_size = 20) +
        scale_fill_manual(values = grp_color_dict) +
        theme(aspect.ratio = 1) +
        xlab("") +
        ylab("Average Intensity") +
        facet_grid(.~saturation) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
}

# visualize total lipid intensity, faceted by saturation
plot_length_x_saturation <- function(data, lipid_class, cols, grp_colors){
    data %>%
        filter(type == j) %>%
        pivot_longer(cols = c(all_of(cols)), 
                     names_to = "group", 
                     values_to = "intensity") %>%
        group_by(FA_type, saturation, group) %>%
        summarise(total_intensity = sum(intensity)) %>%
        mutate(treatment = case_when( # calculate average per genotype
          str_detect(group, "1[A-F]")  ~ "media iMGL OA",
          str_detect(group, "2[A-F]") ~ "media organoid PLA", 
          str_detect(group, "3[A-F]") ~ "media organoid mCherry", 
          str_detect(group, "4[A-F]") ~ "media iMGL mCherry", 
          str_detect(group, "5[A-F]") ~ "media iMGL PLA", 
          str_detect(group, "2[G-L]") ~ "cell organoid PLA", 
          str_detect(group, "3[G-L]") ~ "cell organoid mCherry")) %>%
        group_by(FA_type, saturation, treatment) %>%
        summarise(average_total = mean(total_intensity)) %>%
        mutate(saturation = factor(saturation, levels = c("SFA", "MUFA", "PUFA")), 
               treatment = factor(treatment, levels = grp_levels), 
               FA_type = factor(FA_type, levels = c("Short", "Medium", "Long", "Very Long", "Ultra Long"))) %>%
        ggplot() +
        geom_col(aes(x = treatment, y = average_total, fill = treatment)) +
        theme_classic(base_size = 20) +
        scale_fill_manual(values = grp_color_dict) +
        theme(aspect.ratio = 1, axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
        xlab("") +
        ylab("Average Intensity") +
        facet_grid(FA_type ~ saturation)
}

# visualize lipid length
make_line_plot <- function(data){
    data %>%
        pivot_longer(cols = c("G1_mean", "G2_mean"), 
                     names_to = "group",
                     values_to = "intensity") %>%
    group_by(acyl_length, group) %>%
    summarise(total_intensity = sum(intensity)) %>%
    ggplot() +
    geom_line(aes(x = acyl_length, y = total_intensity, color = group)) +
    theme_classic(base_size = 20) +
    scale_color_manual(values = grp_color_dict) +
    theme(aspect.ratio = 1) +
    xlab("Acyl Chain Length") +
    ylab("Intensity")
}




# heatmap for structure 
# x = number of double bonds
# y = length of acyl chain
make_struc_heatmap <- function(data){
    data %>%
        select(acyl_length, double_bonds, WT) %>%
        ggplot(aes(x = double_bonds, y = acyl_length, fill = WT)) +
        geom_tile(color = "white") +
        scale_fill_viridis_c(option = "plasma", breaks = c(1e7, 2e7, 3e7, 4e7, 5e7)) +
        labs(
            title = "FA Profile in WT Sample",
            x = "Acyl Chain Length",
            y = "Number of Double Bonds",
            fill = "Abundance"
        ) +
        theme_minimal()
}

# heatmap for tructure, colored by logFC
make_struc_heatmap_FC <- function(data){
    color_palette <- colorRampPalette(c("cyan", "black", "yellow"))(100)

    data %>%
        select(acyl_length, double_bonds, logFC) %>%
        ggplot(aes(x = double_bonds, y = acyl_length, fill = logFC)) +
        geom_tile(color = "white") +
        # scale_fill_viridis_c(option = "plasma", breaks = c(-2, 0, 2)) +
        scale_fill_gradientn(colors = color_palette)+
        labs(x = "Number of Double Bonds",
             y = "Acyl Chain Length",
             fill = "Log2(Fold Change)"
        ) +
        theme_linedraw(base_size = 20) +
        theme(panel.grid.major = element_blank(),
              panel.grid.minor = element_blank())
}
