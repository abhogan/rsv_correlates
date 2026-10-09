infants_efficacy <- read_csv("data/infantchild_efficacy_cleaned.csv")
infants_ab <- readRDS("data/infant_antibody_rise_pooled_neuts.rds")

# join data
y_hosp <- left_join(infants_efficacy, infants_ab, relationship = "many-to-many") %>%
  mutate(Name = paste0(Pharma, " ", Drug))%>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE", "HOSPITALISED")))

#  severe if it exists, otherwise hospitalised
# this means we have symptomatic, moderate, severe- and for Nirsevimab, use the hospitalised as severe
y_severe <- y_hosp %>%
  filter(Classification %in% c("SYMPTOMATIC", "MODERATE", "SEVERE") | (Classification == "HOSPITALISED" & Pharma == "AstraZeneca and Sanofi")) %>%
  mutate(Classification = if_else(Classification == "HOSPITALISED", "SEVERE", Classification)) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE")))

saveRDS(y_severe, "data/ab_efficacy_for_analysis.rds")
write_csv(y_severe, "data/ab_efficacy_for_analysis.csv")

########################################
# infants "option 1" - alternative for measuring fold-rise (i.e. maternal fold-rise at administration in maternal vacc group)

infants_ab_o1 <- readRDS("data/infant_antibody_rise_pooled_neuts_option1.rds")

# join data
y_hosp_o1 <- left_join(infants_efficacy, infants_ab_o1, relationship = "many-to-many") %>%
  mutate(Name = paste0(Pharma, " ", Drug))%>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE", "HOSPITALISED")))

#  severe if it exists, otherwise hospitalised
# this means we have symptomatic, moderate, severe- and for Nirsevimab, use the hospitalised as severe
y_severe_o1 <- y_hosp_o1 %>%
  filter(Classification %in% c("SYMPTOMATIC", "MODERATE", "SEVERE") | (Classification == "HOSPITALISED" & Pharma == "AstraZeneca and Sanofi")) %>%
  mutate(Classification = if_else(Classification == "HOSPITALISED", "SEVERE", Classification)) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE")))

saveRDS(y_severe_o1, "data/ab_efficacy_for_analysis_option1.rds")
write_csv(y_severe_o1, "data/ab_efficacy_for_analysis_option1.csv")
