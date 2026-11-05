# all adult immunogenicity studies
adult_studies <- study_numbers %>%
  # replace VAX with R in Study_number %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  filter(Type == "immunogenicity",
         Adult_study == "Y",
         Measured_in == "general adults") %>%
  select(Study_number)
adult_studies <- adult_studies$Study_number

dat <- dat_ab_raw %>%
  mutate(Study_number = str_replace(Study_number, "VAX", "R")) %>%
  filter(Study_number %in% adult_studies) %>%
  select(
    Study_number,
    First_author,
    Pharma,
    Drug,
    Drug_tested,
    Dose_simple,
    Drug_group,
    Drug_group_2,
    Drug_group_3,
    Subjects,
    Age_class,
    Scale,
    Assay_variant,
    Ab_type_group,
    Ab_type_group_2,
    Time_d,
    Time_rel_to,
    Treatment_group,
    Dose_group,
    Dose_name,
    Value,
    Placebo_value,
    Placebo_value_t0,
    Strain_group,
    Row_id,
    Time0_row_id,
    Placebo_row_id,
    Value_lower,
    Value_upper,
    Data_checked
  ) %>%
  rename(Study_number_ab = Study_number) %>%
  filter(Ab_type_group != "IgA") %>%
  filter(Age_class %in% c("general adults")) %>%
  # for R02, only require 120 dose group
  filter((Study_number_ab == "R02" & Dose_simple %in% c(0, 120)) | Study_number_ab != "R02") %>%
  # For R24, only want IgG and full-term group (as R93 replaces neuts data)
  filter((Study_number_ab == "R24" & Ab_type_group == "IgG" & Dose_group %in% c(0,2)) | Study_number_ab != "R24") %>%
  # for R40, only require dose group that was not combined with SIIV
  filter((Study_number_ab == "R40" & Dose_group %in% c(0,6)) | Study_number_ab != "R40") %>%
  # keep times 0, 30 for R48
  filter((Study_number_ab == "R48" & Time_d %in% c(0,30)) | Study_number_ab != "R48") %>%
  # only want adjuvanted dose for R52
  #filter((Study_number_ab == "R52" & Dose_group %in% c(0,2) ) | Study_number_ab != "R52") %>%
  # for R67, only want Ad26.RSV.preF-RSV preF protein formulation in which efficacy measured
  filter((Study_number_ab == "R67" & Drug_tested %in% c("placebo", "Ad26.RSV.preF-RSV preF protein")) | Study_number_ab != "R67") %>%
  mutate(Drug = if_else(Drug == "Ad26.RSV.preF and Ad26.RSV.preF-RSV preF protein", "Ad26.RSV.preF-RSV preF protein", Drug)) %>%
  # for R32 IgG, only require day 0 and day 14 (multiple timepoints reported)
  filter((Study_number_ab == "R32" & Time_d %in% c(0,14) & Ab_type_group == "IgG") | !(Study_number_ab == "R32" & Ab_type_group == "IgG")) %>%
  # for R94, only want combined A/B assay rather than A and B separately (both were reported)
  filter((Study_number_ab == "R94" & Assay_variant == "combined A/B") | Study_number_ab != "R94") %>%
  # for R39, don't need "active placebo" group
  filter(!(Study_number_ab == "R39" & Row_id %in% c(670:672, 682:684))) %>%
  # For R39, only require 2 high dose group
  filter((Study_number_ab == "R39" & Dose_name == "high 2 doses" & Time_d %in% c(0,60)) | (Study_number_ab == "R39" & Treatment_group == "placebo" & Time_d %in% c(0,60)) | Study_number_ab != "R39") %>%
  # rename products
  mutate(Drug = if_else(Drug == "RSVPreF3", "Arexvy", Drug)) %>%
  mutate(Drug = if_else(Drug == "RSVpreF", "Abrysvo", Drug)) %>%
  mutate(Drug = if_else(Drug == "mRNA-1345", "mRESVIA", Drug)) %>%
  mutate(Drug = if_else(Drug == "RSV fusion (F) protein nanoparticle vaccine", "ResVax", Drug)) %>%
  mutate(Drug_dose = Drug) %>%
  mutate(Drug_dose = if_else((Drug == "ChAd155-RSV" & Dose_name == "medium 1 dose"),
                             paste0(Drug, " (medium 1 dose)"),
                             if_else((Drug == "ChAd155-RSV" & Dose_name == "high 2 doses"),
                                     paste0(Drug, " (high 2 doses)"),
                                     Drug))) %>%
  mutate(Drug_dose_type = paste0(Drug_dose, " (", Drug_group_2, ")")) %>%
  mutate(Drug_dose_type = if_else(Drug_dose_type == "ChAd155-RSV (high 2 doses) (child vaccine)", "ChAd155-RSV (infant/child vaccine)\n   Dose: 5×10\u00B9\u2070 viral particles, 2 doses", if_else(Drug_dose_type == "ChAd155-RSV (medium 1 dose) (child vaccine)", "ChAd155-RSV (infant/child vaccine)\n   Dose: 1.5×10\u00B9\u2070 viral particles, 1 dose", Drug_dose_type))) %>%
  # allocate groups
  mutate(Group = paste0(Study_number_ab, Age_class, Treatment_group, Dose_group, Ab_type_group)) %>%
  mutate(Group = if_else(is.na(Ab_type_group_2),
                         Group,
                         paste0(Group, Ab_type_group_2))) %>%
  mutate(Time_d = as.numeric(Time_d),
         Subjects = as.numeric(Subjects),
         Placebo_value_t0 = as.numeric(Placebo_value_t0),
         Placebo_value = as.numeric(Placebo_value),
         Dose_simple = as.character(Dose_simple))%>%
  filter(Time_d <= 200) %>%
  mutate(Treatment_group_label = factor(Treatment_group, levels = c("drug", "placebo"), labels = c("immunised", "placebo")))

dat <- transform_to_log10(dat)

# calculate relative to placebo at t0
dat$rel_placebo_t0_log10 <- dat$value_log10 - dat$placebo_value_t0_log10

dat_general <- dat

#write_csv(select(dat_general, Row_id), "general_ab.csv")

###################################################################
# fold rise relative to time 0
dat_sub_0 <- filter(dat_general, Time_d %in% c(0,1), Treatment_group == "drug") %>%
  select(Row_id, value_log10, Value_lower, Value_upper, Study_number_ab) %>%
  rename(value_t0_log10 = value_log10,
         Value_lower_t0 = (Value_lower),
         Value_upper_t0 = (Value_upper),
         Time0_row_id = Row_id) %>%
  mutate(Time0_row_id = suppressWarnings(as.numeric(Time0_row_id)))

# fold rise relative to placebo
dat_sub_placebo <- filter(dat_general, Treatment_group == "placebo") %>%
  select(Row_id, value_log10, Value_lower, Value_upper, Study_number_ab) %>%
  rename(value_placebo_log10 = value_log10,
         Value_lower_placebo = (Value_lower),
         Value_upper_placebo = (Value_upper),
         Placebo_row_id = Row_id) %>%
  mutate(Placebo_row_id = suppressWarnings(as.numeric(Placebo_row_id)))

###################################################################
# combine data on fold rise relative to placebo and time0
dat_foldrise <- dat_general %>%
  filter(Time_d != 0, Time_d != 1, Time_d <= 60, Treatment_group != "placebo") %>%
  mutate(Time0_row_id = as.numeric(Time0_row_id),
         Placebo_row_id = suppressWarnings(as.numeric(Placebo_row_id)),
         Dose_simple = as.numeric(Dose_simple)) %>%
  select(Row_id,
         Study_number_ab,
         Group,
         First_author,
         Pharma,
         Drug,
         Drug_dose,
         Drug_dose_type,
         Drug_group_2,
         Drug_tested,
         Dose_simple,
         Subjects,
         Age_class,
         Ab_type_group,
         Ab_type_group_2,
         Time_d,
         Dose_group,
         Dose_name,
         Placebo_value,
         Row_id,
         Time0_row_id,
         Placebo_row_id,
         Value_lower,
         Value_upper,
         value_log10,
         placebo_value_log10) %>%
  left_join(dat_sub_0) %>%
  left_join(dat_sub_placebo) %>%
  # calculate fold rise either relative to placebo, or relative to time 0 if no placebo value
  mutate(fold_rise_rel_placebo_log10 = if_else(!is.na(placebo_value_log10), value_log10 - placebo_value_log10, value_log10 - value_t0_log10),
         Value_lower = as.numeric(Value_lower),
         Value_upper = as.numeric(Value_upper)) %>%
  # retain maximum value
  group_by(Study_number_ab, Group, Dose_simple, Drug_dose, Drug_dose_type) %>%
  #filter(fold_rise_rel_placebo_log10 == max(fold_rise_rel_placebo_log10, na.rm = T)) %>%
  filter(Time_d>=6) %>%
  filter(Time_d == min(Time_d)) %>%
  ungroup() %>%
  # rename
  mutate(rel_value = fold_rise_rel_placebo_log10) %>%
  # if placebo exists, use upper and lower bounds of placebo, else use upper and lower bounds of value at t0
  mutate(Value_lower_placebo_temp = if_else(!is.na(placebo_value_log10), Value_lower_placebo, Value_lower_t0),
         Value_upper_placebo_temp = if_else(!is.na(placebo_value_log10), Value_upper_placebo, Value_upper_t0),
         Value_placebo_temp = if_else(!is.na(placebo_value_log10), placebo_value_log10, value_t0_log10))%>%
  select(Row_id, Study_number_ab, First_author, Pharma, Drug, Dose_name, Dose_simple, Drug_dose, Drug_dose_type, Drug_group_2, Drug_tested, Dose_simple, Ab_type_group, Ab_type_group_2, Subjects, Time_d, value_log10, value_t0_log10, rel_value, Value_placebo_temp, Value_lower_placebo_temp, Value_upper_placebo_temp, Value_lower, Value_upper, Dose_group) %>%
  # convert to log scale
  # mutate(Value_lower_placebo_temp = log10(as.numeric(Value_lower_placebo_temp)),
  #        Value_upper_placebo_temp = log10(as.numeric(Value_upper_placebo_temp)),
  #        Value_lower = log10(Value_lower),
  #        Value_upper = log10(Value_upper)) %>%
  # calculate upper and lower bounds on fold rise of Ab titre
  mutate(placebo_sd = (Value_upper_placebo_temp - Value_placebo_temp)/1.96,
         Value_sd = (Value_upper - value_log10)/1.96,
         placebo_var = placebo_sd^2,
         Value_var = Value_sd^2,
         Total_var = (placebo_var + Value_var),
         Total_sd = sqrt(Total_var),
         Mean = rel_value,
         lower = Mean-1.96*Total_sd,
         upper = Mean+1.96*Total_sd,
         var = Total_var) %>%
  select(-c(placebo_sd, Value_sd, placebo_var, Value_var, Total_var, Total_sd, Mean, Value_placebo_temp, Value_lower_placebo_temp, Value_upper_placebo_temp))

saveRDS(dat_foldrise, "R/generate_rise_data/temp/generaladults_antibody_rise.rds")

###################################################################

# summarise over A and B
dat_foldrise_summarised <- dat_foldrise %>%
  select(Study_number_ab, First_author, Pharma, Drug, Drug_dose, Drug_dose_type, Ab_type_group, Dose_simple, Subjects, lower, upper, rel_value, var) %>%
  group_by(Study_number_ab, First_author, Pharma, Drug, Drug_dose, Drug_dose_type, , Dose_simple, Ab_type_group) %>%
  mutate(weights = Subjects/sum(Subjects)) %>%
  summarise(rel_value = weighted.mean(rel_value, Subjects),
            var = sum(weights^2*var), # using var(w_1X + w_2Y) = w_1^2Var(X) + w_2^2Var(Y)
            sd = sqrt(var),
            Subjects = mean(Subjects)) %>%
  ungroup() %>%
  mutate(Ab_lower = rel_value-1.96*sd,
         Ab_upper = rel_value+1.96*sd)%>%
  arrange(desc(Ab_type_group), Drug, First_author)

# save the data to generate the pooled values for the forest plots
saveRDS(dat_foldrise_summarised, "R/generate_rise_data/temp/generaladult_antibody_rise_summarised.rds")

#####################################################################

# filter to neuts for forest plot and correlates pooled values
dat_foldrise_correlates <- dat_foldrise_summarised %>%
  filter(Ab_type_group == "neutralising")

# include pooled values if dataset filtered to each drug
pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL
drug_name <- unique(dat_foldrise_correlates$Drug_dose_type)

for (i in c(1,3,6)){
  dr <- drug_name[i]
  mod_out <- rma.mv(rel_value,
                    var,
                    mods = ~  1,
                    random = ~ 1 | Study_number_ab,
                    method = 'REML',
                    data = filter(dat_foldrise_correlates, Drug_dose_type == dr))

  temp <- data.frame(Drug_dose_type = dr,
                     rel_value = 10^mod_out$beta[,1],
                     Ab_upper = 10^mod_out$ci.ub,
                     Ab_lower = 10^mod_out$ci.lb)
  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Drug_dose_type = dr,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Drug_dose_type = dr,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

for (i in c(2,4,5)){
  dr <- drug_name[i]
  temp <- filter(dat_foldrise_correlates, Drug_dose_type == dr) %>%
    select(Drug_dose_type, rel_value, Ab_upper, Ab_lower) %>%
    mutate(rel_value = 10^rel_value,
           Ab_upper = 10^Ab_upper,
           Ab_lower = 10^Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}


pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/generaladult_antibody_rise_pooled_neuts.rds")

###################################################################

# filter to IgG for forest plot pooled values
dat_foldrise_pooled <- dat_foldrise_summarised %>%
  filter(Ab_type_group == "IgG")

# include pooled values if dataset filtered to each drug
pooled_results <- NULL
isquared <- NULL
sigma2 <- NULL
drug_name <- unique(dat_foldrise_pooled$Drug_dose_type)

for (i in c(1,3)){
  dr <- drug_name[i]
  mod_out <- rma.mv(rel_value,
                    var,
                    mods = ~  1,
                    random = ~ 1 | Study_number_ab,
                    method = 'REML',
                    data = filter(dat_foldrise_pooled, Drug_dose_type == dr))

  temp <- data.frame(Drug_dose_type = dr,
                     rel_value = 10^mod_out$beta[,1],
                     Ab_upper = 10^mod_out$ci.ub,
                     Ab_lower = 10^mod_out$ci.lb)
  pooled_results <- rbind(pooled_results, temp)
  temp2 <- data.frame(Drug_dose_type = dr,
                      isquared =  calc.i2(mod_out))
  isquared <- rbind(isquared, temp2)
  sigma2 <- rbind(sigma2, data.frame(Drug_dose_type = dr,
                                     sigma2 = round(mod_out$sigma2, 3)))
}

for (i in c(2,4,5,6)){
  dr <- drug_name[i]
  temp <- filter(dat_foldrise_pooled, Drug_dose_type == dr) %>%
    select(Drug_dose_type, rel_value, Ab_upper, Ab_lower) %>%
    mutate(rel_value = 10^rel_value,
           Ab_upper = 10^Ab_upper,
           Ab_lower = 10^Ab_lower)

  pooled_results <- rbind(pooled_results, temp)
}

pooled_results_out <- pooled_results %>%
  left_join(isquared) %>%
  left_join(sigma2)

rownames(pooled_results_out) <- NULL

saveRDS(pooled_results_out, "data/generaladult_antibody_rise_pooled_IgG.rds")
