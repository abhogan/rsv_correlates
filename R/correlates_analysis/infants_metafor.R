# analyse combined immunogenicity data and efficacy data in infant population group

model_out <- NULL # store model outputs
maxab <- 10^2.5 # upper limit x-axis antibody scale
minab <- 0.8

# for both the main method of measuring the fold rise, and additionally as relative to the value at time 0
for (option in c("", "_option1")){
#for (option in c("")){
  # read in data
  dat_raw <- readRDS(paste0("data/ab_efficacy_for_analysis", option, ".rds")) %>%
    select(Pharma, Drug,Drug_dose, Dose_simple, Age_class, Classification, OR, OR_SE, OR_upper, OR_lower, RR, RR_SE, RR_upper, RR_lower, Efficacy, Eff_upper, Eff_lower, rel_value, Ab_lower, Ab_upper,  Name, contains("num_events"), contains("num_at_risk"))
  saveRDS(dat_raw, paste0("data/infants_RR_data_for_model_fit", option, ".rds"))

  ###################################################################
  # METAFOR ANALYSIS

  # first step is to obtain the effect size (log relative risk, or log-odds ratio) and corresponding sampling variance for each measure. This is yi and vi respectively.
  dat_RR <- escalc(measure="RR",
                   ai=Intervention_num_events,
                   bi=Intervention_num_at_risk-Intervention_num_events,
                   ci=Reference_num_events,
                   di=Reference_num_at_risk-Reference_num_events,
                   data=dat_raw) %>%
    mutate(Classification = factor(Classification, levels = c("SYMPTOMATIC", "MODERATE", "SEVERE"))) %>%
    mutate(log10Ab = log10(rel_value))

  saveRDS(dat_RR, paste0("models/infants_metafor_mod", option, "_datRR.rds"))

  #################################################################
  # Fit models using metafor

  #################################################################
  # Model 1: Single intercept and slope

  mod1_REML <- rma.mv(yi,
                 vi,
                 mods = ~  log10Ab,
                 method = 'REML',
                 random = ~ (1|Drug),
                 data = dat_RR)

  temp <- data.frame(model_number = "Model 1",
                     model = "single slope and int",
                     immune_measure = option,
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

  saveRDS(mod1_REML, paste0("models/infants", option, "_mod1_singleslope_singleint_REML.rds"))

  #################################################################
  # FE of classification on slope, single fitted intercept

  mod2_REML <- rma.mv(yi,
                 vi,
                 mods = ~   1 + log10Ab:Classification,
                 method = 'REML',
                 random = ~ (1|Drug),
                 data = dat_RR)


  saveRDS(mod2_REML, paste0("models/infants", option, "_mod2_varyslope_REML.rds"))

  mod2_REML_temp <- rma.mv(yi,
                      vi,
                      mods = ~   log10Ab + log10Ab:Classification,
                      method = 'REML',
                      random = ~ (1|Drug),
                      data = dat_RR)
  anova(mod2_REML_temp, btt = c(3,4))


  temp <- data.frame(model_number = "Model 2",
                     model = "vary slope",
                     immune_measure = option,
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


}

rownames(model_out) <- c()
model_out$Age_group <- "infants"

write_csv(model_out, "results/model_fits/INFANTS_fitted_correlates_models.csv")

############################################################################
# compare point estimates for different methods of calculation of fold-rise
estimates <- model_out %>%
  filter(model_number == "Model 2") %>%
  mutate(slope1 = paste0(round(slope1, 2), " (", round(slope1_lb,2), ", ", round(slope1_ub, 2), ")")) %>%
  mutate(slope2 = paste0(round(slope2, 2), " (", round(slope2_lb,2), ", ", round(slope2_ub, 2), ")")) %>%
  mutate(slope3 = paste0(round(slope3, 2), " (", round(slope3_lb,2), ", ", round(slope3_ub, 2), ")")) %>%
  mutate(intercept= paste0(round(intercept, 2), " (", round(intercept_lb,2), ", ", round(intercept_ub, 2), ")")) %>%
  select(immune_measure, slope1, slope2, slope3, intercept) %>%
  pivot_longer(cols = c(slope1, slope2, slope3, intercept)) %>%
  mutate(immune_measure = if_else(immune_measure == "", "main", "option1")) %>%
  pivot_wider(names_from = immune_measure, values_from = value)

write_csv(estimates, "results/model_fits/INFANTS_compare_foldrise_calculation_method.csv")
