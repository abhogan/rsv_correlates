# read in row_ids from general_ab, general_older, infants_ab, maternal_ab and create a vector of all the row_ids. Then create a filtered version of dat_ab_raw and save it in the raw_data folder

# immunogenicity data

  # read in row_ids from general_ab, general_older, infants_ab, maternal_ab
  general_ab <- read_csv("temp/general_ab.csv")
  general_older <- read_csv("temp/general_older.csv")
  infants_ab <- read_csv("temp/infants_ab.csv")
  maternal_ab <- read_csv("temp/maternal_ab.csv")
  child_ab <- read_csv("temp/child_ab.csv")

  # create a vector of all the row_ids
  all_row_ids <- c(general_ab$Row_id, general_older$Row_id, infants_ab$Row_id, maternal_ab$Row_id, child_ab$Row_id)

  # create a filtered version of dat_ab_raw
  filtered_dat_ab_raw <- dat_ab_raw %>%
    filter(Row_id %in% all_row_ids)

  # save the filtered version in the raw_data folder
  saveRDS(filtered_dat_ab_raw, "raw_data/dat_ab_raw.rds")

# study numbers
saveRDS(study_numbers, "raw_data/study_numbers.rds")

# efficacy data
eff_infant <- read_csv("temp/efficacy_child.csv")
eff_older <- read_csv("temp/efficacy_adult.csv")

# create a vector of all the row_ids
all_row_ids <- c(eff_infant$Row_id, eff_older$Row_id)

# create a filtered version of dat_ab_raw
filtered_dat_eff <- dat_efficacy_raw %>%
  filter(Row_id %in% all_row_ids)

# save the filtered version in the raw_data folder
saveRDS(filtered_dat_eff, "raw_data/dat_eff_raw.rds")
