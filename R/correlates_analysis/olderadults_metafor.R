out_summarised <- readRDS("data/adults_efficacy_antibody_data.rds")

##########################################################################################
# METAFOR ANALYSIS
maxab <- 10^2.5 # upper limit x-axis antibody scale
model_out <- NULL # store model outputs
sev_levels <- c("1 symptom", "2 symptoms", "3 symptoms")

dat_RR <- escalc(measure="RR",
                 ai=Intervention_num_events,
                 bi=Intervention_num_at_risk-Intervention_num_events,
                 ci=Reference_num_events,
                 di=Reference_num_at_risk-Reference_num_events,
                 data=out_summarised) %>%
  mutate(log10Ab = log10(rel_value)) %>%
  mutate(Classification = factor(tolower(Classification), levels = sev_levels)) %>%
  arrange(Classification)

saveRDS(dat_RR, "models/adults_metafor_mod_datRR.rds")

#################################################################
# Fit models using metafor
#################################################################
# Model 1: Single intercept and slope

mod1_REML <- rma.mv(yi,
                  vi,
                  mods = ~ log10Ab,
                  method = 'REML',
                  random = ~ (1|Pharma),
                  data = dat_RR)

temp <- data.frame(model_number = "Model 1",
                   model = "single slope and int",
                   immune_measure = "main",
                   intercept = mod1_REML$beta[1,1],
                   intercept_lb = mod1_REML$ci.lb[1],
                   intercept_ub = mod1_REML$ci.ub[1],
                   slope = mod1_REML$beta[2,1],
                   slope_lb = mod1_REML$ci.lb[2],
                   slope_ub = mod1_REML$ci.ub[2],
                   slope1 = NA,
                   slope2 = NA,
                   slope3 = NA,
                   slope1_lb = NA,
                   slope1_ub = NA,
                   slope2_lb = NA,
                   slope2_ub = NA,
                   slope3_lb = NA,
                   slope3_ub = NA)

model_out <- rbind(model_out, temp)

saveRDS(mod1_REML, "models/adults_mod1_singleslope_singleint_REML.rds")

####################################################

# FE of classification on slope, single fitted intercept

mod2_REML <- rma.mv(yi,
               vi,
               mods = ~  1 + log10Ab:Classification,
               method = 'REML',
               random = ~ (1|Pharma),
               data = dat_RR)

temp <- data.frame(model_number = "Model 2",
                   model = "vary slope",
                   immune_measure = "main",
                   intercept = mod2_REML$beta[1,1],
                   intercept_lb = mod2_REML$ci.lb[1],
                   intercept_ub = mod2_REML$ci.ub[1],
                   slope = NA,
                   slope_lb = NA,
                   slope_ub = NA,
                   slope1 = mod2_REML$beta[2,1],
                   slope2 = mod2_REML$beta[3,1],
                   slope3 = mod2_REML$beta[4,1],
                   slope1_lb = mod2_REML$ci.lb[2],
                   slope1_ub = mod2_REML$ci.ub[2],
                   slope2_lb = mod2_REML$ci.lb[3],
                   slope2_ub = mod2_REML$ci.ub[3],
                   slope3_lb = mod2_REML$ci.lb[4],
                   slope3_ub = mod2_REML$ci.ub[4])

model_out <- rbind(model_out, temp)

saveRDS(mod2_REML, "models/adults_mod2_varyslope_REML.rds")

# Wald test
dat_RR_temp <- dat_RR %>%
  mutate(Classification = factor(Classification, levels = c("1 symptom", "2 symptoms", "3 symptoms")))

mod2_REML <- rma.mv(yi,
                    vi,
                    mods = ~   log10Ab + log10Ab:Classification,
                    method = 'REML',
                    # test = 't',
                    random = ~ (1|Drug),
                    data = dat_RR_temp)

anova(mod2_REML, btt = c(3,4))

dat_RR_temp <- dat_RR %>%
  mutate(Classification = factor(Classification, levels = c("2 symptoms", "1 symptom", "3 symptoms")))

mod2_REML <- rma.mv(yi,
                    vi,
                    mods = ~   log10Ab + log10Ab:Classification,
                    method = 'REML',
                    # test = 't',
                    random = ~ (1|Drug),
                    data = dat_RR_temp)

anova(mod2_REML, btt = c(3,4))

dat_RR_temp <- dat_RR %>%
  mutate(Classification = factor(Classification, levels = c("3 symptoms", "2 symptoms", "1 symptom")))

mod2_REML <- rma.mv(yi,
                    vi,
                    mods = ~   log10Ab + log10Ab:Classification,
                    method = 'REML',
                    # test = 't',
                    random = ~ (1|Drug),
                    data = dat_RR_temp)

anova(mod2_REML, btt = c(3,4))

###########################################################
rownames(model_out) <- c()
model_out$Age_group <- "adults"
write_csv(model_out, "results/model_fits/OLDERADULTS_fitted_correlates_models.csv")
