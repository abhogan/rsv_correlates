# read in efficacy data
dat_efficacy <- read_csv("data/olderadult_efficacy_cleaned_pooled.csv")

# read in pooled antibody fold-rise data
dat_ab <- readRDS("data/olderadult_antibody_rise_pooled_IgG.rds")

## link to efficacy data
out_summarised <- left_join(dat_efficacy, dat_ab)
saveRDS(out_summarised, "data/adults_efficacy_antibody_data_IgG.rds")

ggplot(data = out_summarised, aes(x = (rel_value), y = log(RR), color = Pharma)) +
  geom_point() +
  geom_errorbar(aes(ymin = (RR_lower), ymax = (RR_upper)), width = 0.2) +
  labs(x = "IgG fold-rise", y = "log RR", col = "Drug") +
  #theme_minimal() +
  theme(legend.position = "bottom") +
  facet_wrap(~Classification) +
  # show x-axis on log10 scale
  scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(1,10^2.7)) +
  scale_color_manual(values = drug_cols, labels = drug_labels_adults_2)
