# read in efficacy data
dat_efficacy <- read_csv("data/olderadult_efficacy_cleaned_pooled.csv")

# read in pooled antibody fold-rise data
dat_ab <- readRDS("data/olderadult_antibody_rise_pooled_neuts_correlates.rds")

## link to efficacy data
out_summarised <- left_join(dat_efficacy, dat_ab)
saveRDS(out_summarised, "data/adults_efficacy_antibody_data.rds")
