infants_efficacy <- read_csv("data/infantchild_efficacy_cleaned.csv")
infants_ab <- readRDS("data/infant_antibody_rise_pooled_IgG.rds")

# join data
y_hosp <- left_join(infants_efficacy, infants_ab, relationship = "many-to-many") %>%
  mutate(Name = paste0(Pharma, " ", Drug))%>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE", "HOSPITALISED")))

#  severe if it exists, otherwise hospitalised
# this means we have symptomatic, moderate, severe- and for Nirsevimab, use the hospitalised as severe
y_severe <- y_hosp %>%
  filter(Classification %in% c("SYMPTOMATIC", "MODERATE", "SEVERE") | (Classification == "HOSPITALISED" & Pharma == "AstraZeneca and Sanofi")) %>%
  mutate(Classification = if_else(Classification == "HOSPITALISED", "SEVERE", Classification)) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE"))) %>%
  # filter out Clesrovimab, Abrysvo as no IgG data
  filter(!(Drug %in% c("Clesrovimab", "Abrysvo")))

saveRDS(y_severe, "data/ab_efficacy_for_analysis_IgG.rds")
write_csv(y_severe, "data/ab_efficacy_for_analysis_IgG.csv")

ggplot(data = y_severe, aes(x = (rel_value), y = log(RR), color = Drug)) +
  geom_point() +
  geom_errorbar(aes(ymin = (RR_lower), ymax = (RR_upper)), width = 0.2) +
  labs(x = "IgG fold-rise", y = "log RR") +
  #theme_minimal() +
  theme(legend.position = "bottom") +
  facet_wrap(~Classification) +
  # truncate y-axis at 0 and 100
  #scale_y_continuous(limits = c(0, 100))
  scale_x_log10(breaks = c(0,0.01,0.1,1,10, 100, 10000, 100000), limits = c(1,10^2.7)) +
  scale_color_manual(values = drug_cols, labels = drug_labels_infants_3)

