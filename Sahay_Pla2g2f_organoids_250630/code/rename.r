# Connor's names are too long!
# Run this to shorten file names


# clean environment
rm(list=ls())

# import packages
library(dplyr)
library(tidyverse)

# List all files in a folder
file_list <- list.files(path = "./liger 250701/FA_output/", pattern = ".csv")
file_list

# Example filename
old_name <- file_list

# Define a helper function to clean each part of a file name
clean_part <- function(part) {
    sample_type <- case_when(
        str_detect(part, "(?i)cells") ~ "cell",
        str_detect(part, "(?i)media") ~ "media"
    )

    cell_type <- case_when(
        str_detect(part, "(?i)organoid") ~ "organoid", 
        str_detect(part, "(?i)iMGL") ~ "iMGL"
    )

    treatment <- case_when(
        str_detect(part, "(?i)mCherry") ~ "mCherry", 
        str_detect(part, "(?i)PLA") ~ "PLA", 
        str_detect(part, "(?i)OA") ~ "OA"
    )

    new_name <- paste(sample_type, cell_type, treatment, sep = " ")
    return(new_name)
}

# Define a function to convert complex filenames to simplified ones
simplify_filename <- function(filename) {
  # Extract the comparison groups from the string
  parts <- unlist(str_split_fixed(filename, "vs", 2))

  # Clean both parts
  group1 <- clean_part(parts[1])
  group2 <- clean_part(parts[2])
  # group2 <- str_replace(group2, "(?i)Astro_super_blank_", "")
  # group2 <- str_replace(group2, "(?i)Astro_pel_blank_", "")
  # group2 <- str_replace(group2, "(?i)micro_pel_blank_", "")
  # group2 <- str_replace(group2, "(?i)micro_super_blank_", "")
  # group2 <- clean_part(group2)

  file_type <- case_when(
        str_detect(filename, "full") ~ " full",
        str_detect(filename, "summary") ~ " summary",
        TRUE ~ ""
    )

  # norm <- case_when(
  #       str_detect(filename, "No_Normal") ~ "no norm ",
  #       TRUE ~ ""
  #   )

  # Combine into simplified comparison string
  paste0(group1, " vs ", group2, file_type)
  # paste0(norm, group1, " vs ", group2, file_type)

}

# Test function
new_name <- sapply(old_name, simplify_filename)
grep("NA", new_name)

log <- tibble(original = old_name, new = new_name)
anyDuplicated(log$new)
duplicated(log$new)

write.csv(log, file = "./data/names_change.csv")

# Loop through and rename
file_list <- list.files(path = "./liger 250701/sum/", pattern = ".csv", full.names = TRUE)

for (i in seq_along(file_list)) {
  file = file_list[i]
  base_name <- basename(file)
  new_name <- simplify_filename(base_name)
  new_path <- file.path(dirname(file), paste0(new_name, ".csv"))  # or any extension
  file.rename(file, new_path)
}
