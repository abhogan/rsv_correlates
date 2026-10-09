# read in the fitted parameters
inf1 <- read_csv("results/model_fits/INFANTS_fitted_correlates_models.csv") %>%
  mutate(assay= "neuts")

inf2 <- read_csv("results/model_fits/INFANTS_fitted_correlates_models_IgG.csv") %>%
  mutate(assay= "IgG")

inf <- rbind(inf1, inf2) %>%
  filter(model_number == "Model 2",
         is.na(immune_measure) == T) %>%
  select(assay, slope1, slope1_ub, slope1_lb, slope2, slope2_ub, slope2_lb, slope3, slope3_ub, slope3_lb, Age_group)

infa <- inf %>%
  select(assay, Age_group, slope1, slope1_ub, slope1_lb) %>%
  rename(
    slope = slope1,
    slope_ub = slope1_ub,
    slope_lb = slope1_lb
  ) %>%
  mutate(type = "symptomatic")


infb <- inf %>%
  select(assay, Age_group, slope2, slope2_ub, slope2_lb) %>%
  rename(
    slope = slope2,
    slope_ub = slope2_ub,
    slope_lb = slope2_lb
  ) %>%
  mutate(type = "moderate")


infc <- inf %>%
  select(assay, Age_group, slope3, slope3_ub, slope3_lb) %>%
  rename(
    slope = slope3,
    slope_ub = slope3_ub,
    slope_lb = slope3_lb
  ) %>%
  mutate(type = "severe")


inf_out <- rbind(infa, infb, infc) %>%
  mutate(type = factor(type, levels = c("symptomatic", "moderate", "severe")))

p <- ggplot(data = inf_out, aes(x = type, y = slope, col = assay)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = slope_lb, ymax = slope_ub), width = 0.2, position = position_dodge(width = 0.5)) +
  facet_wrap(~Age_group) +
  theme_bw() +
  labs(x = "Disease severity", y = "Estimated slope") +
  scale_color_manual(values = c("neuts" = "blue", "IgG" = "red")) +
  theme(legend.title=element_blank()) +
  theme_minimal()



# read in the fitted parameters
inf1 <- read_csv("results/model_fits/OLDERADULTS_fitted_correlates_models.csv") %>%
  mutate(assay= "neuts")

inf2 <- read_csv("results/model_fits/OLDERADULTS_fitted_correlates_models_IgG.csv") %>%
  mutate(assay= "IgG")

inf <- rbind(inf1, inf2) %>%
  filter(model_number == "Model 2"
        ) %>%
  select(assay, slope1, slope1_ub, slope1_lb, slope2, slope2_ub, slope2_lb, slope3, slope3_ub, slope3_lb, Age_group)

infa <- inf %>%
  select(assay, Age_group, slope1, slope1_ub, slope1_lb) %>%
  rename(
    slope = slope1,
    slope_ub = slope1_ub,
    slope_lb = slope1_lb
  ) %>%
  mutate(type = "1 symptom")


infb <- inf %>%
  select(assay, Age_group, slope2, slope2_ub, slope2_lb) %>%
  rename(
    slope = slope2,
    slope_ub = slope2_ub,
    slope_lb = slope2_lb
  ) %>%
  mutate(type = "2 symptoms")


infc <- inf %>%
  select(assay, Age_group, slope3, slope3_ub, slope3_lb) %>%
  rename(
    slope = slope3,
    slope_ub = slope3_ub,
    slope_lb = slope3_lb
  ) %>%
  mutate(type = "3 symptoms")


inf_out <- rbind(infa, infb, infc) %>%
  mutate(type = factor(type, levels = c("1 symptom", "2 symptoms", "3 symptoms")))

q <- ggplot(data = inf_out, aes(x = type, y = slope, col = assay)) +
  geom_point(position = position_dodge(width = 0.5), size = 3) +
  geom_errorbar(aes(ymin = slope_lb, ymax = slope_ub), width = 0.2, position = position_dodge(width = 0.5)) +
  facet_wrap(~Age_group) +
  theme_bw() +
  labs(x = "Disease severity", y = "Estimated slope") +
  scale_color_manual(values = c("neuts" = "blue", "IgG" = "red")) +
  theme(legend.title=element_blank()) +
  theme_minimal()

ggarrange(p, q)
