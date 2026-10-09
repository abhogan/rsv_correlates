
### INFANTS ###

IgG<- readRDS("data/ab_efficacy_for_analysis_IgG.rds") %>%
  select(Pharma, Drug, Drug_group_2, Dose_name, Age_class, Classification, Reference_num_at_risk, Reference_num_events, Intervention_num_at_risk, Intervention_num_events, RR, RR_SE, RR_upper, RR_lower, Efficacy, Eff_upper, Eff_lower, Drug_dose, Drug_dose_type, Year, N, rel_value, Ab_upper, Ab_lower) %>%
  rename(rel_value_IgG = rel_value,
         Ab_upper_IgG = Ab_upper,
         Ab_lower_IgG = Ab_lower)


neuts <- readRDS("data/ab_efficacy_for_analysis.rds") %>%
  select(Pharma, Drug, Drug_group_2, Dose_name, Age_class, Classification, Reference_num_at_risk, Reference_num_events, Intervention_num_at_risk, Intervention_num_events, RR, RR_SE, RR_upper, RR_lower, Efficacy, Eff_upper, Eff_lower, Drug_dose, Drug_dose_type, Year, N, rel_value, Ab_upper, Ab_lower) %>%
  rename(rel_value_neuts = rel_value,
         Ab_upper_neuts = Ab_upper,
         Ab_lower_neuts = Ab_lower)

out <- inner_join(IgG, neuts)

maxab <- 10^2.5 # upper limit x-axis antibody scale
minab <- 0.8

dat_RR <- escalc(measure="RR",
                 ai=Intervention_num_events,
                 bi=Intervention_num_at_risk-Intervention_num_events,
                 ci=Reference_num_events,
                 di=Reference_num_at_risk-Reference_num_events,
                 data=out) %>%
  mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE"))) %>%
  mutate(log10Ab_neuts = log10(rel_value_neuts))%>%
  mutate(log10Ab_IgG = log10(rel_value_IgG))

mod2_REML_neuts <- rma.mv(yi,
                    vi,
                    mods = ~   1 + log10Ab_neuts:Classification,
                    method = 'REML',
                    random = ~ (1|Drug),
                    data = dat_RR)

mod2_REML_IgG <- rma.mv(yi,
                          vi,
                          mods = ~   1 + log10Ab_IgG:Classification,
                          method = 'REML',
                          random = ~ (1|Drug),
                          data = dat_RR)

model_out <- NULL # store model outputs

AIC(mod2_REML_IgG)
AIC(mod2_REML_neuts)

temp <- data.frame(assay = "IgG",
                   model = "vary slope",
                   immune_measure = option,
                   intercept = mod2_REML_IgG$beta[1,1],
                   intercept_lb = mod2_REML_IgG$ci.lb[1],
                   intercept_ub = mod2_REML_IgG$ci.ub[1],
                   slope = NA,
                   slope_lb = NA,
                   slope_ub = NA,
                   slope1 = mod2_REML_IgG$beta[2,1],
                   slope2 = mod2_REML_IgG$beta[3,1],
                   slope3 = mod2_REML_IgG$beta[4,1],
                   slope1_lb = mod2_REML_IgG$ci.lb[2],
                   slope1_ub = mod2_REML_IgG$ci.ub[2],
                   slope2_lb = mod2_REML_IgG$ci.lb[3],
                   slope2_ub = mod2_REML_IgG$ci.ub[3],
                   slope3_lb = mod2_REML_IgG$ci.lb[4],
                   slope3_ub = mod2_REML_IgG$ci.ub[4])

model_out <- rbind(model_out, temp)

temp <- data.frame(assay = "neuts",
                   model = "vary slope",
                   immune_measure = option,
                   intercept = mod2_REML_neuts$beta[1,1],
                   intercept_lb = mod2_REML_neuts$ci.lb[1],
                   intercept_ub = mod2_REML_neuts$ci.ub[1],
                   slope = NA,
                   slope_lb = NA,
                   slope_ub = NA,
                   slope1 = mod2_REML_neuts$beta[2,1],
                   slope2 = mod2_REML_neuts$beta[3,1],
                   slope3 = mod2_REML_neuts$beta[4,1],
                   slope1_lb = mod2_REML_neuts$ci.lb[2],
                   slope1_ub = mod2_REML_neuts$ci.ub[2],
                   slope2_lb = mod2_REML_neuts$ci.lb[3],
                   slope2_ub = mod2_REML_neuts$ci.ub[3],
                   slope3_lb = mod2_REML_neuts$ci.lb[4],
                   slope3_ub = mod2_REML_neuts$ci.ub[4])

model_out <- rbind(model_out, temp) %>%
  select(assay, slope1, slope1_ub, slope1_lb, slope2, slope2_ub, slope2_lb, slope3, slope3_ub, slope3_lb) %>%
  mutate(Age_group = "infants")

infa <- model_out %>%
  select(assay, Age_group, slope1, slope1_ub, slope1_lb) %>%
  rename(
    slope = slope1,
    slope_ub = slope1_ub,
    slope_lb = slope1_lb
  ) %>%
  mutate(type = "symptomatic")


infb <- model_out %>%
  select(assay, Age_group, slope2, slope2_ub, slope2_lb) %>%
  rename(
    slope = slope2,
    slope_ub = slope2_ub,
    slope_lb = slope2_lb
  ) %>%
  mutate(type = "moderate")


infc <- model_out %>%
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
  labs(x = "disease severity", y = "estimated slope") +
  scale_color_manual(values = c("neuts" = "blue", "IgG" = "red")) +
  theme(legend.title=element_blank()) +
  theme_minimal()
p


### ADULTS ###

IgG<- readRDS("data/adults_efficacy_antibody_data_IgG.rds") %>%
  select(Pharma, Drug, Drug_group_2, Age_class, Classification, Reference_num_at_risk, Reference_num_events, Intervention_num_at_risk, Intervention_num_events, RR, RR_SE, RR_upper, RR_lower, Efficacy, Eff_upper, Eff_lower, rel_value, Ab_upper, Ab_lower) %>%
  rename(rel_value_IgG = rel_value,
         Ab_upper_IgG = Ab_upper,
         Ab_lower_IgG = Ab_lower)


neuts <- readRDS("data/adults_efficacy_antibody_data.rds") %>%
  select(Pharma, Drug, Drug_group_2, Age_class, Classification, Reference_num_at_risk, Reference_num_events, Intervention_num_at_risk, Intervention_num_events, RR, RR_SE, RR_upper, RR_lower, Efficacy, Eff_upper, Eff_lower, rel_value, Ab_upper, Ab_lower) %>%
  rename(rel_value_neuts = rel_value,
         Ab_upper_neuts = Ab_upper,
         Ab_lower_neuts = Ab_lower)

out <- inner_join(IgG, neuts)

maxab <- 10^2.5 # upper limit x-axis antibody scale
minab <- 0.8

dat_RR <- escalc(measure="RR",
                 ai=Intervention_num_events,
                 bi=Intervention_num_at_risk-Intervention_num_events,
                 ci=Reference_num_events,
                 di=Reference_num_at_risk-Reference_num_events,
                 data=out) %>%
  mutate(Classification = factor(Classification, levels = c("1 SYMPTOM", "2 SYMPTOMS", "3 SYMPTOMS"))) %>%
  mutate(log10Ab_neuts = log10(rel_value_neuts))%>%
  mutate(log10Ab_IgG = log10(rel_value_IgG))

mod2_REML_neuts <- rma.mv(yi,
                          vi,
                          mods = ~   1 + log10Ab_neuts:Classification,
                          method = 'REML',
                          random = ~ (1|Drug),
                          data = dat_RR)

mod2_REML_IgG <- rma.mv(yi,
                        vi,
                        mods = ~   1 + log10Ab_IgG:Classification,
                        method = 'REML',
                        random = ~ (1|Drug),
                        data = dat_RR)

model_out <- NULL # store model outputs

AIC(mod2_REML_IgG)
AIC(mod2_REML_neuts)

temp <- data.frame(assay = "IgG",
                   model = "vary slope",
                   immune_measure = option,
                   intercept = mod2_REML_IgG$beta[1,1],
                   intercept_lb = mod2_REML_IgG$ci.lb[1],
                   intercept_ub = mod2_REML_IgG$ci.ub[1],
                   slope = NA,
                   slope_lb = NA,
                   slope_ub = NA,
                   slope1 = mod2_REML_IgG$beta[2,1],
                   slope2 = mod2_REML_IgG$beta[3,1],
                   slope3 = mod2_REML_IgG$beta[4,1],
                   slope1_lb = mod2_REML_IgG$ci.lb[2],
                   slope1_ub = mod2_REML_IgG$ci.ub[2],
                   slope2_lb = mod2_REML_IgG$ci.lb[3],
                   slope2_ub = mod2_REML_IgG$ci.ub[3],
                   slope3_lb = mod2_REML_IgG$ci.lb[4],
                   slope3_ub = mod2_REML_IgG$ci.ub[4])

model_out <- rbind(model_out, temp)

temp <- data.frame(assay = "neuts",
                   model = "vary slope",
                   immune_measure = option,
                   intercept = mod2_REML_neuts$beta[1,1],
                   intercept_lb = mod2_REML_neuts$ci.lb[1],
                   intercept_ub = mod2_REML_neuts$ci.ub[1],
                   slope = NA,
                   slope_lb = NA,
                   slope_ub = NA,
                   slope1 = mod2_REML_neuts$beta[2,1],
                   slope2 = mod2_REML_neuts$beta[3,1],
                   slope3 = mod2_REML_neuts$beta[4,1],
                   slope1_lb = mod2_REML_neuts$ci.lb[2],
                   slope1_ub = mod2_REML_neuts$ci.ub[2],
                   slope2_lb = mod2_REML_neuts$ci.lb[3],
                   slope2_ub = mod2_REML_neuts$ci.ub[3],
                   slope3_lb = mod2_REML_neuts$ci.lb[4],
                   slope3_ub = mod2_REML_neuts$ci.ub[4])

model_out <- rbind(model_out, temp) %>%
  select(assay, slope1, slope1_ub, slope1_lb, slope2, slope2_ub, slope2_lb, slope3, slope3_ub, slope3_lb) %>%
  mutate(Age_group = "older adults")

infa <- model_out %>%
  select(assay, Age_group, slope1, slope1_ub, slope1_lb) %>%
  rename(
    slope = slope1,
    slope_ub = slope1_ub,
    slope_lb = slope1_lb
  ) %>%
  mutate(type = "1 symptom")


infb <- model_out %>%
  select(assay, Age_group, slope2, slope2_ub, slope2_lb) %>%
  rename(
    slope = slope2,
    slope_ub = slope2_ub,
    slope_lb = slope2_lb
  ) %>%
  mutate(type = "2 symptoms")


infc <- model_out %>%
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
  labs(x = "disease severity", y = "estimated slope") +
  scale_color_manual(values = c("neuts" = "blue", "IgG" = "red")) +
  theme(legend.title=element_blank()) +
  theme_minimal()
q

ggarrange(p, q, common.legend = TRUE)

